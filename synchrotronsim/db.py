# -*- coding: utf-8 -*-
"""Единый слой доступа к БД SynchrotronSim (`workspace/tables`, `;`-CSV) — шаг 1 docs/LIBRARY_ARCHITECTURE.md.

Формат таблиц НЕ меняется: Repository читает те же файлы, что `matrix_tracker`, `beam_injection`, `fb_config`
и C++, и собирает из них объекты `synchrotronsim.model`. Отличия от прежних загрузчиков:
  * пути — от корня проекта, а не от текущей папки (скрипт работает из любой папки);
  * `overlay` — папка возмущённой машины (ансамбль ошибок `errors.py`): ЛЮБАЯ таблица, которая в ней есть,
    перекрывает основную (как у C++; прежний Python подменял только lattice_configs и связность);
  * чтение по ИМЕНИ столбца, заголовок с BOM допускается;
  * таблица кэшируется по (путь, время изменения, размер) — повторное чтение без разбора.

    db = Repository()                       # корень проекта по умолчанию
    m = db.machine(26)                      # Machine: строки решётки, магниты, устройства, экраны, …
    m.elements.kind, m.elements.mat_G       # столбцы numpy (только чтение)
    m.fingerprint                           # sha256 содержимого — ключ кэшей и паспорт прогона
"""
from __future__ import annotations

import csv
import math
import os
from collections import OrderedDict
from typing import Dict, List, Optional, Sequence

import numpy as np

from .model import (ApertureRule, BpmSpec, Cavity, DeviceType, ElementGroup, ElementTable, ErrorSigma, FieldMapRef,
                    InstanceTable, Machine, MachineMeta, MultipoleTable, PulsedKicker, Screen)

SKEW_COLUMNS = ("mat_Bs", "mat_Gs", "mat_Ss", "mat_Os")   # скью порядков 0..3 в lattice_configs (необязательные)

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class Table:
    """Сырой `;`-CSV: заголовок + строки-строки. Доступ по имени столбца; отсутствующий столбец — пустые ячейки."""

    def __init__(self, path: str, header: List[str], rows: List[List[str]]):
        self.path, self.header, self.rows = path, header, rows
        self.index = {c: i for i, c in enumerate(header)}

    def __len__(self):
        return len(self.rows)

    def has(self, col: str) -> bool:
        return col in self.index

    def cell(self, row: Sequence[str], col: str) -> str:
        i = self.index.get(col)
        return row[i] if i is not None and i < len(row) else ""

    def column(self, col: str) -> List[str]:
        i = self.index.get(col)
        if i is None:
            return [""] * len(self.rows)
        return [r[i] if i < len(r) else "" for r in self.rows]

    def where(self, col: str, value) -> List[List[str]]:
        i = self.index.get(col)
        if i is None:
            return []
        v = str(value)
        return [r for r in self.rows if i < len(r) and r[i] == v]

    def dicts(self, rows=None) -> List[Dict[str, str]]:
        return [{c: (r[i] if i < len(r) else "") for c, i in self.index.items()} for r in (self.rows if rows is None else rows)]


_MISSING = ("", "-")                                   # «не задано» в таблицах (arg_val у элементов без карты — «-»)


def _f(s: str, default=math.nan) -> float:
    """Число из ячейки: пусто или «-» ⇒ default (NaN — «не задано»)."""
    s = (s or "").strip()
    return default if s in _MISSING else float(s)


def _i(s: str, default=0) -> int:
    s = (s or "").strip()
    return int(float(s)) if s else default


def _b(s: str) -> bool:
    return (s or "").strip().lower() in ("1", "true", "yes", "да")


def _vec(t: Table, r, cols) -> tuple:
    return tuple(_f(t.cell(r, c), 0.0) for c in cols)


class Repository:
    """Доступ к таблицам БД и сборка объектов модели.

    root    — корень проекта (с `workspace/tables`) или сама рабочая папка (с `tables/`); None — корень проекта.
    overlay — рабочая папка возмущённой машины (с `tables/`): её таблицы перекрывают основные.
    """
    _cache: Dict[str, tuple] = {}                      # путь → (mtime_ns, size, Table) — общий на процесс
    # Overlay (возмущённые машины ансамблей) — в отдельных ОГРАНИЧЕННЫХ кэшах: у каждой машины своя временная
    # папка, и безразмерный кэш по пути рос на ~25 МБ на машину (2026-11-26: ансамбль 1500 машин в 12 процессах
    # исчерпал ОЗУ). Основные таблицы кэшируются как прежде.
    _ov_cache: "OrderedDict[str, tuple]" = OrderedDict()
    OV_TABLES_MAX = 12                                 # файлов overlay (≈ 1–2 машины × таблицы)

    def __init__(self, root: Optional[str] = None, overlay: Optional[str] = None):
        root = os.path.abspath(root or PROJECT_ROOT)
        ws = root if os.path.isdir(os.path.join(root, "tables")) else os.path.join(root, "workspace")
        self.workspace = ws
        self.tables_dir = os.path.join(ws, "tables")
        if not os.path.isdir(self.tables_dir):
            raise FileNotFoundError(f"нет папки таблиц {self.tables_dir}")
        self.overlay_dir = None
        if overlay:
            ov = os.path.abspath(overlay)
            ov_tb = os.path.join(ov, "tables") if os.path.isdir(os.path.join(ov, "tables")) else ov
            if not os.path.isdir(ov_tb):
                raise FileNotFoundError(f"нет папки таблиц overlay {ov_tb}")
            self.overlay_dir = ov_tb

    # ------------------------------------------------------------------------------------------ таблицы
    def path(self, name: str) -> str:
        """Путь к таблице с учётом overlay (`name` — без или с `.csv`)."""
        fn = name if name.endswith(".csv") else name + ".csv"
        if self.overlay_dir and os.path.exists(os.path.join(self.overlay_dir, fn)):
            return os.path.join(self.overlay_dir, fn)
        return os.path.join(self.tables_dir, fn)

    def exists(self, name: str) -> bool:
        return os.path.exists(self.path(name))

    def table(self, name: str, required: bool = True) -> Table:
        p = self.path(name)
        if not os.path.exists(p):
            if required:
                raise FileNotFoundError(f"нет таблицы {p}")
            return Table(p, [], [])
        st = os.stat(p)
        ov = bool(self.overlay_dir) and os.path.dirname(p) == self.overlay_dir
        cache = self._ov_cache if ov else self._cache
        hit = cache.get(p)
        if hit and hit[0] == st.st_mtime_ns and hit[1] == st.st_size:
            if ov:
                cache.move_to_end(p)
            return hit[2]
        with open(p, encoding="utf-8-sig", newline="") as fh:
            rd = csv.reader(fh, delimiter=";")
            header = next(rd, [])
            rows = [r for r in rd if r and any(c.strip() for c in r)]
        t = Table(p, [h.strip() for h in header], rows)
        cache[p] = (st.st_mtime_ns, st.st_size, t)
        if ov:
            cache.move_to_end(p)
            while len(cache) > self.OV_TABLES_MAX:
                cache.popitem(last=False)
        return t

    def lattices(self) -> List[int]:
        """Номера решёток в lattice_configs (по возрастанию)."""
        return sorted({int(v) for v in self.table("lattice_configs").column("lattice_id") if v.strip()})

    # ------------------------------------------------------------------------------------------ устройства
    def device_library(self) -> Dict[str, DeviceType]:
        hw = self.table("hardware_library")
        tr = self.table("element_transforms", required=False)
        fm = self.table("field_maps", required=False)
        trd = {tr.cell(r, "device_type_id"): r for r in tr.rows}
        maps: Dict[str, list] = {}
        for r in fm.rows:
            maps.setdefault(fm.cell(r, "device_type_id"), []).append(FieldMapRef(
                map_id=fm.cell(r, "map_id"), element=fm.cell(r, "element"), winding=fm.cell(r, "winding"),
                amp_turns=_f(fm.cell(r, "amp_turns")), current_a=fm.cell(r, "current_a"),
                excitation=fm.cell(r, "excitation"), split=fm.cell(r, "split"), grid=fm.cell(r, "grid"),
                material_curve=fm.cell(r, "material_curve"), raw_path=fm.cell(r, "raw_path"),
                bin_path=fm.cell(r, "bin_path"), source_fld=fm.cell(r, "source_fld"), note=fm.cell(r, "note")))
        out = {}
        for r in hw.rows:
            dev = hw.cell(r, "device_type_id")
            t = trd.get(dev)
            c = hw.cell
            out[dev] = DeviceType(
                device_type_id=dev, active=_b(c(r, "Active")), field_type=c(r, "field_type"),
                kind=tr.cell(t, "kind") if t else "", active_coeffs=tr.cell(t, "active_coeffs") if t else "",
                n_slices=_i(tr.cell(t, "n_slices")) if t else 0,
                eff_length=_f(c(r, "eff_length"), 0.0), nominal_arg=_f(c(r, "nominal_arg")),
                field_direction=_f(c(r, "field_direction"), 1.0), correct_coeff=_f(c(r, "correct_coeff"), 1.0),
                edge_ff=_f(c(r, "edge_ff"), 0.0), edge_delta=_f(c(r, "edge_delta")),
                use_symmetry=_b(c(r, "use_symmetry")), synthetic=_b(c(r, "synthetic")),
                scaled_from=c(r, "scaled_from"), map_raw_path=c(r, "map_raw_path"),
                map_bin_path=c(r, "map_bin_path"), stl_path=c(r, "stl_path"),
                turns_per_coil=_f(c(r, "turns_per_coil")), num_coils=_f(c(r, "num_coils")),
                total_turns=_f(c(r, "total_turns")), nominal_current=_f(c(r, "nominal_current_a")),
                rot_x=math.radians(_f(c(r, "rot_x_deg"), 0.0)), rot_y=math.radians(_f(c(r, "rot_y_deg"), 0.0)),
                rot_z=math.radians(_f(c(r, "rot_z_deg"), 0.0)),
                notes=tr.cell(t, "notes") if t else "", maps=tuple(maps.get(dev, ())))
        return out

    def error_model(self) -> Dict[str, ErrorSigma]:
        """Допуски по типу магнита (`element_errors`); field_pct (проценты) → доля."""
        t = self.table("element_errors", required=False)
        out = {}
        for r in t.rows:
            k = t.cell(r, "kind").strip()
            if k:
                out[k] = ErrorSigma(kind=k, **{c: _f(t.cell(r, c), 0.0) for c in
                                               ("dx", "dy", "dz", "dyaw", "dpitch", "droll")},
                                    field_rel=_f(t.cell(r, "field_pct"), 0.0) / 100.0)
        return out

    # ------------------------------------------------------------------------------------------ установка
    _MACHINE_TABLES = ("lattice_configs", "element_connectivity", "hardware_library", "element_transforms",
                       "field_maps", "element_groups", "rf_cavities", "pulsed_kickers", "bpm_config", "screens",
                       "apertures", "multipoles", "machines", "element_params", "kick_maps", "undulator_types")
    _machines: Dict[tuple, tuple] = {}                 # (папки, решётка) → (подпись таблиц, Machine) — на процесс
    _ov_machines: "OrderedDict[tuple, tuple]" = OrderedDict()   # то же для overlay — ограниченно (см. _ov_cache)
    OV_MACHINES_MAX = 2

    def _machine_cache(self):
        """(кэш машин, предел записей или None — без предела): основные таблицы — без предела, overlay — LRU."""
        return (self._ov_machines, self.OV_MACHINES_MAX) if self.overlay_dir else (self._machines, None)

    def _signature(self, lat: int) -> tuple:
        from .machines import LATTICE_INFO
        sig = []
        for name in self._MACHINE_TABLES:
            p = self.path(name)
            try:
                st = os.stat(p); sig.append((p, st.st_mtime_ns, st.st_size))
            except FileNotFoundError:
                sig.append((p, None, None))
        return tuple(sig) + (repr(LATTICE_INFO.get(lat)),)

    def machine(self, lattice_id: int) -> Machine:
        """Установка по номеру решётки. Machine неизменяема, поэтому кэшируется на процесс: повторный вызов
        отдаёт тот же объект, пока не изменились файлы таблиц (время изменения, размер)."""
        lat = int(lattice_id)
        key = (self.tables_dir, self.overlay_dir, lat)
        sig = self._signature(lat)
        cache, limit = self._machine_cache()
        hit = cache.get(key)
        if hit and hit[0] == sig:
            if limit:
                cache.move_to_end(key)
            return hit[1]
        m = self._build_machine(lat)
        cache[key] = (sig, m)
        if limit:
            cache.move_to_end(key)
            while len(cache) > limit:
                cache.popitem(last=False)
        return m

    def _build_machine(self, lattice_id: int) -> Machine:
        lat = str(int(lattice_id))
        lc = self.table("lattice_configs")
        cn = self.table("element_connectivity")
        conf = {lc.cell(r, "instance_id"): r for r in lc.where("lattice_id", lat)}
        if not conf:
            raise KeyError(f"решётки {lat} нет в {lc.path}")
        cn_rows = cn.where("lattice_id", lat)
        order = [cn.cell(r, "instance_id") for r in cn_rows]
        order.sort(key=int)                                       # порядок обхода — instance_id как целое
        check_connectivity(lat, order, {cn.cell(r, "instance_id"): (cn.cell(r, "prev_instance_id").strip(),
                                                                    cn.cell(r, "next_instance_id").strip())
                                        for r in cn_rows}, cn.path)
        missing = [i for i in order if i not in conf]
        if missing:
            raise ValueError(f"решётка {lat}: в element_connectivity есть instance_id без строки lattice_configs: "
                             f"{missing[:5]}{'…' if len(missing) > 5 else ''}")
        rows = [conf[i] for i in order]
        inst = self._instances(lc, rows)
        devices_all = self.device_library()
        elements = self._elements(lc, rows, inst, devices_all)
        used = {d: devices_all[d] for d in dict.fromkeys(inst.device_type.tolist()) if d in devices_all}
        return Machine(
            lattice_id=int(lat), instances=inst, elements=elements, devices=used,
            groups=self._groups(lat), cavities=self._cavities(lat), kickers=self._kickers(lat),
            bpms=self._bpms(lat), screens=self._screens(lat), meta=self._meta(int(lat)),
            apertures=self._apertures(lat), multipoles=self._multipoles(lc, rows, lat),
            tilts=self._tilts(lc, rows), params=self._params(lat, rows, lc), kickmaps=self._kickmaps(lat, conf),
            undulator_types=self._undulator_types(lat),
            source=self.overlay_dir or self.tables_dir)

    def _undulator_types(self, lat: str):
        """Типы ондуляторов (необязательная таблица `undulator_types`: lattice_id;type_id;period_m;n_periods;B0_ref_T;
        gap_ref_mm;energy_mev;gap_mm;gap_B0_T;group_ids — закон зазора таблицей: числа через пробел, пусто —
        экспонента; group_ids — группы und_NN через «|»). Нет таблицы/строк ⇒ () (общая модель undulator_sr.P)."""
        from .model import UndulatorTypeSpec, check_gap_table
        t = self.table("undulator_types", required=False)
        out = []
        for r in t.where("lattice_id", lat):
            tid = t.cell(r, "type_id").strip()
            arr = lambda c: tuple(float(v) for v in (t.cell(r, c) or "").split())
            gs, bs = arr("gap_mm"), arr("gap_B0_T")
            if gs or bs:
                gs, bs = check_gap_table((gs, bs), f"{t.path}: тип {tid}: ")
            e = (t.cell(r, "energy_mev") or "").strip()
            out.append(UndulatorTypeSpec(tid, float(t.cell(r, "period_m")), int(float(t.cell(r, "n_periods"))),
                                         float(t.cell(r, "B0_ref_T")), float(t.cell(r, "gap_ref_mm")),
                                         float(e) if e else None, gs, bs,
                                         tuple(s for s in (t.cell(r, "group_ids") or "").split("|") if s)))
        return tuple(out)

    def _kickmaps(self, lat: str, conf):
        """Кик-карты ИД (необязательная таблица `kick_maps`: lattice_id;instance_id;length_m;nslice;x_m;y_m;kx_T2m2;
        ky_T2m2;kx1_Tm;ky1_Tm — массивы числами через пробел, таблицы по строкам y). Нет таблицы/строк ⇒ ()."""
        from .model import KickMapSpec
        t = self.table("kick_maps", required=False)
        out = []
        for r in t.where("lattice_id", lat):
            iid = t.cell(r, "instance_id").strip()
            if iid not in conf:
                raise ValueError(f"{t.path}: instance_id {iid} нет в решётке {lat}")
            arr = lambda c: tuple(float(v) for v in (t.cell(r, c) or "").split())
            sp = KickMapSpec(iid, float(t.cell(r, "length_m")), int(float(t.cell(r, "nslice") or 1)),
                             arr("x_m"), arr("y_m"), arr("kx_T2m2"), arr("ky_T2m2"), arr("kx1_Tm"), arr("ky1_Tm"))
            n = len(sp.x) * len(sp.y)
            if len(sp.kx) != n or len(sp.ky) != n or (sp.kx1 and len(sp.kx1) != n) or (sp.ky1 and len(sp.ky1) != n):
                raise ValueError(f"{t.path}: кик-карта {iid} — таблицы не nx·ny")
            sp.kickmap()                                  # проверка осей (возрастание)
            out.append(sp)
        return tuple(out)

    def _params(self, lat: str, rows, lc: Table):
        """Параметры элементов (необязательная таблица `element_params`: lattice_id;instance_id;key;value): по
        обмоткам в порядке обхода, у обмотки — в порядке файла. Нет таблицы/строк ⇒ None."""
        from .model import ParamTable
        t = self.table("element_params", required=False)
        by: Dict[str, list] = {}
        for r in t.where("lattice_id", lat):
            by.setdefault(t.cell(r, "instance_id").strip(), []).append(
                (t.cell(r, "key").strip(), float(t.cell(r, "value").strip().replace(",", "."))))
        if not by:
            return None
        ids, keys, vals = [], [], []
        for r in rows:
            iid = lc.cell(r, "instance_id")
            for k, v in by.pop(iid, ()):
                ids.append(iid); keys.append(k); vals.append(v)
        if by:
            raise ValueError(f"{t.path}: instance_id {sorted(by)[:5]} нет в решётке {lat}")
        return ParamTable(instance_id=np.array(ids, dtype=object), key=np.array(keys, dtype=object),
                          value=np.array(vals, float))

    @staticmethod
    def _tilts(lc: Table, rows):
        """Проектный крен обмоток (необязательный столбец `tilt`, рад) или None — нет столбца."""
        if "tilt" not in lc.header:
            return None
        t = np.array([_f(lc.cell(r, "tilt")) for r in rows], dtype=float)
        return np.where(np.isfinite(t), t, 0.0)

    @staticmethod
    def _instances(lc: Table, rows) -> InstanceTable:
        c = lc.cell
        S = lambda col: np.array([c(r, col) for r in rows], dtype=object)
        F = lambda col: np.array([_f(c(r, col)) for r in rows], dtype=float)
        return InstanceTable(
            instance_id=S("instance_id"), device_type=S("device_type_id"), kind=S("kind"),
            x=F("x"), y=F("y"), z=F("z"), yaw=F("yaw"), pitch=F("pitch"), roll=F("roll"),
            arg_val=F("arg_val"), correct_coeff=F("correct_coeff"),
            mat_B=F("mat_B"), mat_G=F("mat_G"), mat_Gv=F("mat_Gv"), mat_S=F("mat_S"), mat_O=F("mat_O"),
            eff_length=F("eff_length"), n_slices=np.array([_i(c(r, "n_slices")) for r in rows], dtype=np.int64),
            edge1=F("edge1"), edge2=F("edge2"), lf1=F("lf1"), lf2=F("lf2"))

    @staticmethod
    def _elements(lc: Table, rows, inst: InstanceTable, devices: Dict[str, DeviceType]) -> ElementTable:
        """Склейка обмоток: подряд идущие строки с ОДИНАКОВЫМИ СТРОКАМИ x, y, z и совместимым видом (пустой kind —
        как у соседа; разные непустые — разные магниты: BPM и корректор нулевой длины в одной точке) — как build_line
        и C++. Числа — теми же операциями и в том же порядке, что matrix_tracker.Magnet (бит-в-бит)."""
        c = lc.cell
        cols = {k: [] for k in ElementTable._COLUMNS}
        n = len(rows); i = 0
        while i < n:
            r0 = rows[i]; key = (c(r0, "x"), c(r0, "y"), c(r0, "z")); j = i + 1
            kk = (c(r0, "kind") or "").strip()
            while j < n and (c(rows[j], "x"), c(rows[j], "y"), c(rows[j], "z")) == key:
                kn = (c(rows[j], "kind") or "").strip()
                if kn and kk and kn != kk:
                    break
                kk = kk or kn
                j += 1
            dev = c(r0, "device_type_id"); dt = devices.get(dev)
            B = G = Gv = S = O = 0.0
            for r in rows[i:j]:                                   # суммы — как Magnet.__init__
                B += float(c(r, "mat_B") or 0); G += float(c(r, "mat_G") or 0)
                Gv += float(c(r, "mat_Gv") or c(r, "mat_G") or 0)
                S += float(c(r, "mat_S") or 0); O += float(c(r, "mat_O") or 0)
            cols["instance_id"].append(c(r0, "instance_id")); cols["device_type"].append(dev)
            cols["kind"].append(c(r0, "kind") or (dt.kind if dt else "") or "")
            for k in ("x", "y", "z"):
                cols[k].append(float(c(r0, k)))
            cols["yaw"].append(float(c(r0, "yaw")))
            cols["pitch"].append(float(c(r0, "pitch") or 0.0)); cols["roll"].append(float(c(r0, "roll") or 0.0))
            cols["eff_length"].append(float(c(r0, "eff_length") or (dt.eff_length if dt else 0.0) or 0.0))
            cols["n_slices"].append(_i(c(r0, "n_slices")) or (dt.n_slices if dt else 0) or 0)
            cols["mat_B"].append(B); cols["mat_G"].append(G); cols["mat_Gv"].append(Gv)
            cols["mat_S"].append(S); cols["mat_O"].append(O)
            for k in ("edge1", "edge2", "lf1", "lf2"):
                cols[k].append(float(c(r0, k) or 0.0))
            cols["member_start"].append(i); cols["member_count"].append(j - i)
            i = j
        obj = ("instance_id", "device_type", "kind")
        ints = ("n_slices", "member_start", "member_count")
        return ElementTable(**{k: np.array(v, dtype=object if k in obj else np.int64 if k in ints else float)
                               for k, v in cols.items()})

    def _groups(self, lat: str):
        t = self.table("element_groups", required=False)
        return tuple(ElementGroup(group_id=t.cell(r, "group_id"), kind=t.cell(r, "kind"),
                                  pivot=_vec(t, r, ("pivot_x", "pivot_y", "pivot_z")),
                                  yaw=_f(t.cell(r, "yaw"), 0.0), pitch=_f(t.cell(r, "pitch"), 0.0),
                                  roll=_f(t.cell(r, "roll"), 0.0),
                                  instance_ids=tuple(s for s in t.cell(r, "instance_ids").split("|") if s))
                     for r in t.where("lattice_id", lat))

    def _cavities(self, lat: str):
        """Пустая доля напряжения ⇒ 1/N (как C++ readCavities и beam_injection.load_cavities)."""
        t = self.table("rf_cavities", required=False)
        rows = t.where("lattice_id", lat)
        opt = lambda r, c: _f(t.cell(r, c), None) if (t.cell(r, c) or "").strip() not in ("", "-") else None
        return tuple(Cavity(cavity_id=t.cell(r, "cavity_id"), point=_vec(t, r, ("x", "y", "z")),
                            normal=_vec(t, r, ("nx", "ny", "nz")),
                            volt_share=_f(t.cell(r, "volt_share"), 1.0 / len(rows)),
                            note=t.cell(r, "note"), volt_mv=opt(r, "volt_mv"), phase_deg=opt(r, "phase_deg"),
                            harmonic=opt(r, "harmonic"), crab_deg=opt(r, "crab_deg")) for r in rows)

    def _apertures(self, lat: str):
        """Камеры (`apertures`): мм → м; проверки — synchrotronsim.apertures.check_rules (как C++ readApertures)."""
        from .apertures import check_rules
        t = self.table("apertures", required=False)
        return check_rules(tuple(ApertureRule(match=t.cell(r, "match").strip(),
                                              shape=(t.cell(r, "shape") or "").strip().lower(),
                                              ax=_f(t.cell(r, "ax_mm"), 0.0) * 1e-3, ay=_f(t.cell(r, "ay_mm"), 0.0) * 1e-3,
                                              dx=_f(t.cell(r, "dx_mm"), 0.0) * 1e-3, dy=_f(t.cell(r, "dy_mm"), 0.0) * 1e-3,
                                              note=t.cell(r, "note"))
                                 for r in t.where("lattice_id", lat)), lat)

    def _multipoles(self, lc: Table, rows, lat: str) -> Optional[MultipoleTable]:
        """Мультиполи сверх mat_*: скью-столбцы mat_Bs/Gs/Ss/Os (порядки 0..3) + таблица `multipoles`
        (lattice_id;instance_id;order;normal;skew). По обмоткам в порядке обхода, у обмотки — столбцы, затем строки
        таблицы в порядке файла (= readLineSpec C++); нулевые пропускаются. Нет ни одного ⇒ None."""
        num = lambda v: 0.0 if (v or "").strip() in _MISSING else float(v.strip().replace(",", "."))
        t = self.table("multipoles", required=False)
        by: Dict[str, list] = {}
        for r in t.where("lattice_id", lat):
            so = t.cell(r, "order").strip()
            if not so.isdigit():
                raise ValueError(f"{t.path}: порядок «{so}» у {t.cell(r, 'instance_id')} (целое ≥ 0)")
            by.setdefault(t.cell(r, "instance_id").strip(), []).append(
                (int(so), num(t.cell(r, "normal")), num(t.cell(r, "skew"))))
        cols = [c for c in SKEW_COLUMNS if lc.has(c)]
        ids, ords, nn, ss = [], [], [], []
        for r in rows:
            iid = lc.cell(r, "instance_id")
            for c in cols:
                v = num(lc.cell(r, c))
                if v != 0.0:
                    ids.append(iid); ords.append(SKEW_COLUMNS.index(c)); nn.append(0.0); ss.append(v)
            for n, a, b in by.pop(iid, ()):
                if a != 0.0 or b != 0.0:
                    ids.append(iid); ords.append(n); nn.append(a); ss.append(b)
        if by:
            raise ValueError(f"{t.path}: instance_id {sorted(by)[:5]} нет в решётке {lat}")
        if not ids:
            return None
        return MultipoleTable(instance_id=np.array(ids, dtype=object), order=np.array(ords, dtype=np.int64),
                              normal=np.array(nn, float), skew=np.array(ss, float))

    def _kickers(self, lat: str):
        t = self.table("pulsed_kickers", required=False)
        return tuple(PulsedKicker(kicker_id=t.cell(r, "kicker_id"), point=_vec(t, r, ("x", "y", "z")),
                                  normal=_vec(t, r, ("nx", "ny", "nz")), shape=t.cell(r, "shape"),
                                  duration=_f(t.cell(r, "duration_s")), rise=_f(t.cell(r, "rise_s")),
                                  note=t.cell(r, "note")) for r in t.where("lattice_id", lat))

    def _bpms(self, lat: str):
        t = self.table("bpm_config", required=False)
        return tuple(BpmSpec(sensor_id=t.cell(r, "id_sensor"),
                             **{k: _f(t.cell(r, k), d) for k, d in (("dx", 0.0), ("dy", 0.0), ("tilt", 0.0),
                                                                    ("gain_x", 1.0), ("gain_y", 1.0),
                                                                    ("setpoint_x", 0.0), ("setpoint_y", 0.0))})
                     for r in t.where("lattice_id", lat))

    def _screens(self, lat: str):
        t = self.table("screens", required=False)
        mm, mrad = 1e-3, 1e-3
        out = []
        for r in t.where("lattice_id", lat):
            g = lambda col, d=0.0: _f(t.cell(r, col), d)
            out.append(Screen(
                screen_id=t.cell(r, "screen_id"), source_ref=t.cell(r, "source_ref"),
                source_kind=t.cell(r, "source_kind"), center=_vec(t, r, ("cx", "cy", "cz")),
                normal=_vec(t, r, ("nx", "ny", "nz")), u=_vec(t, r, ("ux", "uy", "uz")),
                v=_vec(t, r, ("vx", "vy", "vz")), width=g("width_mm") * mm, height=g("height_mm") * mm,
                mode=t.cell(r, "mode"), dist=g("dist_m"), extract=g("extract_mrad") * mrad,
                los_h=g("los_h_mrad") * mrad, los_v=g("los_v_mrad") * mrad, tilt_h=g("tilt_h_mrad") * mrad,
                tilt_v=g("tilt_v_mrad") * mrad, roll=g("roll_mrad") * mrad, offset=g("offset_m")))
        return tuple(out)

    def _meta(self, lat: int) -> Optional[MachineMeta]:
        """Паспорт: строка таблицы `machines` (с учётом overlay), иначе встроенный (synchrotronsim.machines)."""
        from .machines import LATTICE_INFO, info_from_row
        t = self.table("machines", required=False)
        rows = t.where("lattice_id", str(int(lat)))
        if rows:
            return _meta_from_info(info_from_row(lambda c, r=rows[0]: t.cell(r, c)))
        inf = LATTICE_INFO.get(lat)
        if not inf:
            return None
        return _meta_from_info(inf)


def check_connectivity(lat, order: Sequence[str], links: Dict[str, tuple], where: str = "element_connectivity"):
    """Порядок обхода — instance_id как целое (единственный источник); prev/next связности, если заданы, обязаны
    с ним совпадать (у кольца последний ссылается на первый, у линии — пусто). Расхождение — ошибка: иначе таблица
    молча описывала бы другую решётку, чем трекают ядра (docs/LIBRARY_ARCHITECTURE.md §7.2)."""
    n = len(order)
    for k, iid in enumerate(order):
        prv, nxt = links.get(iid, ("", ""))
        if nxt and nxt != order[(k + 1) % n]:
            raise ValueError(f"решётка {lat}: у {iid} next_instance_id = {nxt}, а по порядку instance_id следующий — "
                             f"{order[(k + 1) % n]} ({where})")
        if prv and prv != order[k - 1]:
            raise ValueError(f"решётка {lat}: у {iid} prev_instance_id = {prv}, а по порядку instance_id предыдущий — "
                             f"{order[k - 1]} ({where})")


def _meta_from_info(inf) -> Optional[MachineMeta]:
    if not inf:
        return None
    volt, harm = inf["rf"]
    opt = lambda k: None if inf.get(k) in (None, "") else float(inf[k])
    return MachineMeta(label=inf["label"], design_energy_mev=float(inf["energy_mev"]),
                       rf_volt_mv=float(volt), rf_harmonic=int(harm), superperiods=int(inf["superperiods"]),
                       start_m=opt("start_m"), finish_m=opt("finish_m"), finish_roll=opt("finish_roll"),
                       particle=inf.get("particle") or None)          # частица пучка; нет — электрон


class MemoryRepository(Repository):
    """Repository над таблицами В ПАМЯТИ (срезы ревизий хранилища, synchrotronsim.tableset): тот же разбор, что из
    CSV, без файлов. tables — {имя: {"header": [...], "rows": [[...]]}}; passport — {lattice_id: паспорт} (как в
    LATTICE_INFO; паспорт хранится в ревизии — не зависит от кода machines.py); label — уникальная метка
    содержимого (ключ кэша машин, источник Machine.source)."""
    # Машины из памяти — в своём ОГРАНИЧЕННОМ кэше (LRU): метка у каждого содержимого своя, и общий кэш рос на
    # машину за каждую решётку скана/подгонки (Lattice.machine) и каждую ревизию хранилища.
    _mem_machines: "OrderedDict[tuple, tuple]" = OrderedDict()
    MEM_MACHINES_MAX = 16

    def _machine_cache(self):
        return self._mem_machines, self.MEM_MACHINES_MAX

    def __init__(self, tables: Dict[str, dict], passport: Optional[Dict[int, dict]] = None, label: str = "memory"):
        self.workspace = None
        self.tables_dir = label
        self.overlay_dir = None
        self._mem = {}
        for name, t in tables.items():
            rows = [list(r) for r in t.get("rows", []) if r and any(c.strip() for c in r)]
            self._mem[name] = Table(f"{label}/{name}.csv", [h.strip() for h in t.get("header", [])], rows)
        self._passport = dict(passport or {})

    def path(self, name: str) -> str:
        return f"{self.tables_dir}/{name if name.endswith('.csv') else name + '.csv'}"

    def exists(self, name: str) -> bool:
        return (name[:-4] if name.endswith(".csv") else name) in self._mem

    def table(self, name: str, required: bool = True) -> Table:
        key = name[:-4] if name.endswith(".csv") else name
        if key in self._mem:
            return self._mem[key]
        if required:
            raise FileNotFoundError(f"нет таблицы {key} в {self.tables_dir}")
        return Table(self.path(name), [], [])

    def _signature(self, lat: int) -> tuple:
        return ("memory", self.tables_dir, repr(self._passport.get(lat)))

    def _meta(self, lat: int) -> Optional[MachineMeta]:
        return _meta_from_info(self._passport.get(int(lat)))


def open_db(root: Optional[str] = None, overlay: Optional[str] = None) -> Repository:
    """Короткая форма `Repository(root, overlay)`."""
    return Repository(root, overlay)
