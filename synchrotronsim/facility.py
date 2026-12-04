# -*- coding: utf-8 -*-
"""Установка из независимых объектов: чистая решётка + ондуляторы + резонаторы + экраны + неточности.

    from synchrotronsim import lattice as lt
    fac = lt.Facility(lt.Lattice.load("sila26.ssmachine"),
                      undulators=lt.UndulatorSet.load("placements.csv", "cpmu18.lte"),
                      cavities=lt.CavitySet.load("cavities.csv", "rf350.lte"),
                      screens=lt.ScreenSet.load("screens.csv"),
                      errors=lt.Errors({"quad": {"dx": 10e-6}, "SP05.QF1A": {"dx": 50e-6, "exact": True}}, seed=7),
                      name="СИЛА-26")
    model = lt.Model(nsl=10, radiation="mean", slices={"SP05.QF1A": 40})  # КАК считать (модель расчёта)
    ring = fac.ring(model)                          # ВЧ из резонаторов (синхронная фаза по U0), ошибки, зазоры
    fac2 = fac.replace(undulators=fac.undulators.edit("U05", on=False))   # другой вариант — та же решётка
    fac.save("passport/", models={"fast": model}); fac = lt.Facility.load("passport/")   # паспорт набором файлов
    model = lt.Model.load("passport/models/fast.json")

Установка (ЧТО за машина) и модель расчёта (КАК её считать: срезы, порядок, излучение, зерно, грани, камеры) —
разные объекты: Facility модель не хранит, кольцо — Facility.ring(model).

Части не зависят друг от друга и от порядка передачи: все места устройств ищутся по ЧИСТОЙ решётке
(Lattice.with_devices одним вызовом), экраны добавляются к собранной. Части считаются неизменными: правка — новая
часть и Facility.replace (сборка кэшируется по содержимому частей).

НЕТОЧНОСТИ (Errors) — допуски на трёх уровнях и зерно; разыгрываются при сборке кольца (Facility.ring) на собранной
решётке. Уровни (более конкретный перекрывает общий ЦЕЛИКОМ): адрес элемента (SP05.QF1A, SP05.BPM.3; ондулятор — по
имени из манифеста, U05) → тип (QF1A; тип ондулятора CPMU18) → шаблон (Q*, SP05.*: по типам и адресам; у
ондуляторов — по имени и типу) → вид (quad, dipole, dq, sext, oct, kicker, monitor, …; undulator — все ондуляторы) →
«*» (вся установка, кроме датчиков и меток). Значения — СКО гаусса, обрезанного на ±cutoff·σ; с "exact": True —
точные (сдвинуть SP05.QF1A ровно на dx = 50 мкм). Число у элемента зависит только от зерна и его адреса (свой
генератор [seed, crc32(адрес)]), поэтому ошибки магнитов те же при любой расстановке устройств. Полюса ондуляторов
своих ошибок не получают: ондулятор — одно жёсткое устройство (сдвиг и поворот вокруг его центра, field — δ поля всех
полюсов). Опоры: ключ "girder" (как MachineVariant.random). Наложение на кольцо — MachineVariant (живые команды ядра).

СИСТЕМА КООРДИНАТ записи ("frame"): "local" (по умолчанию) — dx, dy, dz, dyaw, dpitch, droll в НОМИНАЛЬНОЙ рамке
элемента (ось A — вдоль пучка, U — поперечная горизонтальная, наружу кольца = +x ядра, V — поперечная вертикальная,
+y ядра; рыскание вокруг V, тангаж вокруг U — положительный опускает ось, крен вокруг A; порядок MachineVariant);
"global" — dX, dY, dZ (м) и rX, rY, rZ (рад) в системе зала (оси x, y, z решётки и Lattice.survey; Z — вверх):
сдвиг центра на вектор (dX, dY, dZ) и поворот вокруг центра на вектор поворота ω = (rX, rY, rZ) (ось ω/|ω|, угол |ω|,
правый винт). Перевод в рамку элемента по его номинальной позе (_global_to_local): dx = D·U, dy = D·V, dz = D·A;
новая тройка R(ω)·(A, U, V) раскладывается в (dyaw, dpitch, droll) — в первом порядке dyaw = ω·V, dpitch = ω·U,
droll = ω·A. СКО global разыгрываются в системе зала (тем же генератором) и затем переводятся; ондулятор — как целое
(рамка устройства от входа первого полюса до выхода последнего). Смешивать ключи двух систем в одной записи нельзя.
Таблица измерений (геодезия) — Errors.load_survey / save_survey: точные значения по адресам (CSV «;»).
"""
from __future__ import annotations

import fnmatch
import io
import json
import math
import os
import re
import zlib
from typing import Dict, List, Optional, Sequence

import numpy as np

from .lattice import (_CAV_KEYS, _UND_KEYS, CavityType, Lattice, Screen, UndulatorType, _norm_row, _orthonormal,
                      read_cavity_placements, read_placements, read_screens, write_cavity_placements, write_placements,
                      write_screens)

FORMAT = "synchrotronsim.facility/1"
ERR_FORMAT = "synchrotronsim.errors/1"
_ERR_KEYS = ("dx", "dy", "dz", "dyaw", "dpitch", "droll", "field")
_GLOB_KEYS = ("dX", "dY", "dZ", "rX", "rY", "rZ", "field")       # та же позиция, что _ERR_KEYS (порядок розыгрыша)
_FRAME_KEYS = {"local": _ERR_KEYS, "global": _GLOB_KEYS}


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_\-]", "_", str(name)) or "type"


def _types_dict(types, cls, what: str) -> Dict[str, object]:
    """Типы устройств: объект, путь к файлу устройства .lte, их список или {имя: тип} → {имя: тип}."""
    if types is None:
        return {}
    if isinstance(types, (cls, str, os.PathLike)):
        types = [types]
    if isinstance(types, dict):
        types = list(types.values())
    out = {}
    for t in types:
        if isinstance(t, (str, os.PathLike)):
            t = cls.from_lte(os.fspath(t))
        if not isinstance(t, cls):
            raise TypeError(f"{what}: тип — {cls.__name__} или путь к его .lte, а не {type(t).__name__}")
        if t.name in out and out[t.name] is not t:
            raise ValueError(f"{what}: два разных типа с именем {t.name}")
        out[t.name] = t
    return out


def _num_or_center(v, who):
    if v is None:
        return None
    if isinstance(v, str):
        if v.strip().lower() in ("center", "центр"):
            return "center"
        raise ValueError(f"{who}: сдвиг {v!r} — число (м) или center")
    return float(v)


# ================================================================================================ части установки
class _DeviceSet:
    _keys: dict = {}
    _what = ""
    _type_cls = object

    def __init__(self, types, placements=()):
        self.types = _types_dict(types, self._type_cls, self._what)
        self.placements = [self._row(p) for p in placements]
        names = [p["name"] for p in self.placements]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            raise ValueError(f"{self._what}: имена повторяются: {', '.join(dup)}")
        miss = sorted({p["type"] for p in self.placements} - set(self.types))
        if miss:
            raise ValueError(f"{self._what}: типы {', '.join(miss)} не заданы (есть: {', '.join(self.types) or '—'})")

    def _row(self, p) -> dict:
        raise NotImplementedError

    @property
    def names(self) -> List[str]:
        return [p["name"] for p in self.placements]

    def active(self) -> List[dict]:
        """Записи с on = 1 (то, что ставится в решётку)."""
        return [dict(p) for p in self.placements if p["on"]]

    def __len__(self):
        return len(self.active())

    def edit(self, name: str, **fields):
        """Новый набор, где у записи name поля заменены (имена колонок манифеста тоже: gap_mm, offset_m, volt_mv…);
        on=False — снять устройство. Тот же набор не меняется."""
        rows = [dict(p) for p in self.placements]
        hit = [k for k, p in enumerate(rows) if p["name"] == name]
        if not hit:
            raise ValueError(f"{self._what}: нет записи {name!r} (есть: {', '.join(self.names)})")
        fixed = _norm_row(dict(fields), self._keys, self._what)
        rows[hit[0]].update(fixed)
        return type(self)(self.types, rows)

    def _save_types(self, folder: str, energy_mev: Optional[float] = None) -> List[str]:
        out = []
        for t in self.types.values():
            kw = {}
            if energy_mev is not None and getattr(t, "poles", 0) is None:   # «жёсткий край»: полюса — при энергии
                kw["energy_mev"] = float(energy_mev)                         # решётки (вставка без пересчёта углов)
            out.append(t.to_lte(os.path.join(folder, _safe(t.name) + ".lte"), **kw))
        return out

    def __repr__(self):
        from collections import Counter
        c = Counter(p["type"] for p in self.placements if p["on"])
        off = sum(1 for p in self.placements if not p["on"])
        return (f"{type(self).__name__}({self._what}: {len(self)} — " + (", ".join(f"{t} ×{n}" for t, n in c.items())
                or "нет") + (f"; снято {off}" if off else "") + f"; типы {', '.join(self.types) or '—'})")

    def _key(self):
        return (type(self).__name__, repr(self.placements), sorted((k, repr(v)) for k, v in self.types.items()))


class UndulatorSet(_DeviceSet):
    """Ондуляторы установки: типы (UndulatorType; {имя: тип}) + расстановка — записи манифеста
    {name, type, straight, offset ("center" | м от входа промежутка), gap (мм; None — опорный зазор типа), on}
    (read_placements; принимаются и имена колонок offset_m, gap_mm). Места — по чистой решётке (Lattice.straights,
    адрес дрейфа, start)."""
    _keys, _what, _type_cls = _UND_KEYS, "ондуляторы", UndulatorType

    def _row(self, p) -> dict:
        r = _norm_row(p, _UND_KEYS, "ондулятор")
        for k in ("name", "type", "straight"):
            if not str(r.get(k, "")).strip():
                raise ValueError(f"ондулятор {r.get('name', '?')}: не задано {k}")
        off = _num_or_center(r.get("offset", "center"), r["name"])
        return dict(name=str(r["name"]).strip(), type=str(r["type"]).strip(), straight=str(r["straight"]).strip(),
                    offset="center" if off is None else off,
                    gap=None if r.get("gap") is None else float(r["gap"]), on=bool(r.get("on", True)))

    @classmethod
    def load(cls, manifest: str, types) -> "UndulatorSet":
        """Из манифеста CSV (read_placements) и типов (UndulatorType, путь к .lte, список)."""
        return cls(types, read_placements(os.fspath(manifest)))

    def save(self, manifest: str, with_types: bool = True, energy_mev: Optional[float] = None) -> List[str]:
        """Манифест CSV (write_placements; «;», десятичная запятая) и, при with_types, файлы типов <имя>.lte рядом.
        energy_mev — энергия, при которой записать полюса типа «жёсткий край» (энергия решётки: после файла тип —
        явная решётка полюсов, и при той же энергии элементы бит в бит); явные решётки — при своей. Возврат путей
        [манифест, типы…]."""
        out = [write_placements(os.fspath(manifest), self.placements, header=["ондуляторы установки (UndulatorSet)"])]
        if with_types:
            out += self._save_types(os.path.dirname(os.path.abspath(os.fspath(manifest))), energy_mev)
        return out


class CavitySet(_DeviceSet):
    """Резонаторы установки: типы (CavityType) + расстановка — записи манифеста {name, type, at (start | id
    промежутка | адрес дрейфа), offset (None — по умолчанию места | "center" | м), volt (МВ; None — у типа), phase
    (° — свои параметры; None — доля общего ВЧ), on} (read_cavity_placements)."""
    _keys, _what, _type_cls = _CAV_KEYS, "резонаторы", CavityType

    def _row(self, p) -> dict:
        r = _norm_row(p, _CAV_KEYS, "резонатор")
        for k in ("name", "type"):
            if not str(r.get(k, "")).strip():
                raise ValueError(f"резонатор {r.get('name', '?')}: не задано {k}")
        at = r.get("at")
        return dict(name=str(r["name"]).strip(), type=str(r["type"]).strip(),
                    at="start" if at is None or str(at).strip() == "" else str(at).strip(),
                    offset=_num_or_center(r.get("offset"), r["name"]),
                    volt=None if r.get("volt") is None else float(r["volt"]),
                    phase=None if r.get("phase") is None else float(r["phase"]), on=bool(r.get("on", True)))

    @classmethod
    def load(cls, manifest: str, types) -> "CavitySet":
        """Из манифеста CSV (read_cavity_placements) и типов (CavityType, путь к .lte, список)."""
        return cls(types, read_cavity_placements(os.fspath(manifest)))

    def save(self, manifest: str, with_types: bool = True) -> List[str]:
        """Манифест CSV (write_cavity_placements) и, при with_types, файлы типов <имя>.lte рядом."""
        out = [write_cavity_placements(os.fspath(manifest), self.placements,
                                       header=["резонаторы установки (CavitySet)"])]
        if with_types:
            out += self._save_types(os.path.dirname(os.path.abspath(os.fspath(manifest))))
        return out


class ScreenSet:
    """Фотонные экраны установки: список Screen (имена не повторяются)."""

    def __init__(self, screens=()):
        self.screens = list(screens)
        for s in self.screens:
            if not isinstance(s, Screen):
                raise TypeError(f"экран — lt.Screen, а не {type(s).__name__}")
        names = [s.name for s in self.screens]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            raise ValueError(f"экраны с одинаковыми именами: {', '.join(dup)}")

    @classmethod
    def load(cls, path: str) -> "ScreenSet":
        return cls(read_screens(os.fspath(path)))

    def save(self, path: str) -> str:
        return write_screens(os.fspath(path), self.screens, header=["фотонные экраны установки (ScreenSet)"])

    def __len__(self):
        return len(self.screens)

    def __iter__(self):
        return iter(self.screens)

    def __repr__(self):
        from collections import Counter
        c = Counter(s.mode for s in self.screens)
        return f"ScreenSet({len(self.screens)} экранов: " + (", ".join(f"{m} {n}" for m, n in c.items()) or "—") + ")"

    def _key(self):
        return ("ScreenSet", [repr(s) for s in self.screens])


# ================================================================================================ неточности
class Errors:
    """Неточности установки: допуски {селектор: {dx, dy, dz (м), dyaw, dpitch, droll (рад), field (отн.)
    [, "exact": True]}} + зерно seed + обрезка cutoff (в σ). Запись с "frame": "global" — dX, dY, dZ (м), rX, rY, rZ
    (рад) в системе зала (шапка модуля). Селекторы и порядок — в шапке модуля; "girder": {"dx": σ, "dy": σ} — опоры.
    Разыгрываются на собранной решётке установки (realize) при Facility.ring. Геодезия — load_survey/save_survey."""

    def __init__(self, tolerances: dict, seed: Optional[int] = None, cutoff: float = 2.5, note: str = ""):
        tol = {}
        for sel, spec in dict(tolerances).items():
            sel = str(sel).strip()
            spec = dict(spec or {})
            fr = str(spec.pop("frame", "local")).strip().lower()
            if fr not in _FRAME_KEYS:
                raise ValueError(f"неточности {sel}: frame {fr!r} — local (рамка элемента) или global (система зала)")
            if sel == "girder" and fr != "local":
                raise ValueError("неточности girder: только в рамке опоры (frame local)")
            other = _FRAME_KEYS["global" if fr == "local" else "local"]
            mixed = sorted(k for k in spec if k in other and k != "field")
            if mixed and sel != "girder":
                raise ValueError(f"неточности {sel}: ключи {mixed} — другой системы координат; запись frame={fr} "
                                 f"принимает {list(_FRAME_KEYS[fr])} (смешивать local и global в одной записи нельзя; "
                                 f"разные записи — можно)")
            allowed = ("dx", "dy") if sel == "girder" else _FRAME_KEYS[fr] + ("exact",)
            bad = sorted(set(spec) - set(allowed))
            if bad:
                raise ValueError(f"неточности {sel}: неизвестные ключи {bad}; есть {list(allowed)}")
            if sel == "girder" and spec.get("exact"):
                raise ValueError("неточности girder: только СКО (exact не поддержан)")
            tol[sel] = {k: (bool(v) if k == "exact" else float(v)) for k, v in spec.items()}
            if fr == "global":                                      # local — без ключа (прежние файлы и _key)
                tol[sel]["frame"] = "global"
        drawn = any(any(v for k, v in s.items() if k not in ("exact", "frame")) and not s.get("exact")
                    for s in tol.values())
        if drawn and seed is None:
            raise ValueError("неточности: заданы СКО — нужно зерно seed (повторяемость розыгрыша)")
        if not cutoff > 0:
            raise ValueError("неточности: cutoff > 0")
        self.tolerances, self.seed, self.cutoff, self.note = tol, (None if seed is None else int(seed)), float(cutoff), note

    def replace(self, tolerances=None, seed=None, cutoff=None) -> "Errors":
        """Копия с другими допусками / зерном / обрезкой (другая машина ансамбля — replace(seed=…))."""
        return Errors(self.tolerances if tolerances is None else tolerances, self.seed if seed is None else seed,
                      self.cutoff if cutoff is None else cutoff, self.note)

    def __repr__(self):
        return f"Errors({len(self.tolerances)} селекторов: {', '.join(self.tolerances) or '—'}; seed {self.seed})"

    def _key(self):
        return ("Errors", sorted((k, sorted(v.items())) for k, v in self.tolerances.items()), self.seed, self.cutoff)

    # ---- файл
    def to_dict(self) -> dict:
        return {"format": ERR_FORMAT, "seed": self.seed, "cutoff": self.cutoff, "note": self.note,
                "tolerances": self.tolerances}

    @classmethod
    def from_dict(cls, d: dict) -> "Errors":
        if not str(d.get("format", "")).startswith("synchrotronsim.errors/"):
            raise ValueError("не неточности установки SynchrotronSim (format synchrotronsim.errors/…)")
        return cls(d["tolerances"], d.get("seed"), d.get("cutoff", 2.5), d.get("note", ""))

    def save(self, path: str, lattice: Optional[Lattice] = None) -> str:
        """JSON: допуски, зерно, обрезка; с lattice (собранная решётка установки, Facility.build()) — ещё и
        разыгранные значения по адресам ("realized", для чтения: при загрузке пересчитываются из допусков и зерна)."""
        d = self.to_dict()
        if lattice is not None:
            d["realized"] = self.table(lattice)
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with io.open(path, "w", encoding="utf-8") as f:
            json.dump(d, f, ensure_ascii=False, indent=1)
        return path

    @classmethod
    def load(cls, path: str) -> "Errors":
        with io.open(path, encoding="utf-8") as f:
            return cls.from_dict(json.load(f))

    # ---- таблица измерений (геодезия)
    @classmethod
    def load_survey(cls, path: str, tolerances: Optional[dict] = None, seed: Optional[int] = None,
                    cutoff: float = 2.5, frame: Optional[str] = None, note: str = "") -> "Errors":
        """Неточности из таблицы измерений: точные значения по адресам ("exact": True) + допуски tolerances (СКО и
        прочие записи для остальных элементов; seed — их зерно). CSV «;», десятичная запятая или точка, строки с
        «#» — комментарии; м и рад. Система — по заголовку:
          address;dX;dY;dZ;rX;rY;rZ[;field]           — global (система зала, шапка модуля);
          address;dx;dy;dz;dyaw;dpitch;droll[;field]  — local (номинальная рамка элемента).
        frame — необязательная проверка заголовка. Пустая ячейка — 0. Адрес, заданный и таблицей, и tolerances, —
        ValueError (что главнее — решает пользователь, а не порядок)."""
        import csv
        with io.open(path, encoding="utf-8-sig") as fh:
            rows = [r for r in csv.reader(fh, delimiter=";") if r and r[0].strip() and not r[0].lstrip().startswith("#")]
        if not rows:
            raise ValueError(f"{path}: пустая таблица измерений (нужен заголовок address;dX;…)")
        head = [h.strip() for h in rows[0]]
        found = [f for f, ks in _FRAME_KEYS.items() if all(k in head for k in ks[:6])]
        if head[0].lower() != "address" or len(found) != 1:
            raise ValueError(f"{path}: заголовок address;dX;dY;dZ;rX;rY;rZ[;field] (global) или "
                             f"address;dx;dy;dz;dyaw;dpitch;droll[;field] (local), а не {';'.join(head)}")
        fr = found[0]
        if frame is not None and str(frame).strip().lower() != fr:
            raise ValueError(f"{path}: таблица в системе {fr}, а ожидалась {frame}")
        keys = _FRAME_KEYS[fr]
        bad = [h for h in head[1:] if h and h not in keys]
        if bad:
            raise ValueError(f"{path}: лишние колонки {bad}; есть address;{';'.join(keys)}")
        meas = {}
        for r in rows[1:]:
            d = {h: (r[i].strip() if i < len(r) else "") for i, h in enumerate(head)}
            a = d["address"]
            if a in meas:
                raise ValueError(f"{path}: адрес {a} дважды")
            spec = {k: float(d[k].replace(",", ".")) for k in keys if d.get(k)}
            spec = {k: x for k, x in spec.items() if x}
            spec["exact"] = True
            if fr == "global":
                spec["frame"] = "global"
            meas[a] = spec
        tol = dict(tolerances or {})
        both = sorted(set(meas) & set(tol))
        if both:
            raise ValueError(f"{path}: адреса {both} заданы и таблицей измерений, и допусками")
        tol.update(meas)
        return cls(tol, seed, cutoff, note)

    def save_survey(self, path: str, frame: Optional[str] = None) -> str:
        """Таблица измерений (обратное load_survey): точные записи ("exact") системы frame — по строке на селектор
        (address), колонки системы (+ field, если есть), «;», десятичная запятая, м и рад. frame=None — система
        единственная среди точных записей (обе — ValueError). Записи СКО в таблицу не входят (они — в save)."""
        ex = {s: sp for s, sp in self.tolerances.items() if sp.get("exact")}
        frs = sorted({sp.get("frame", "local") for sp in ex.values()})
        if frame is None:
            if len(frs) > 1:
                raise ValueError("save_survey: точные записи в двух системах — укажите frame='local' или 'global'")
            frame = frs[0] if frs else "global"
        fr = str(frame).strip().lower()
        if fr not in _FRAME_KEYS:
            raise ValueError(f"save_survey: frame {frame!r} — local или global")
        ex = {s: sp for s, sp in ex.items() if sp.get("frame", "local") == fr}
        keys = list(_FRAME_KEYS[fr][:6]) + (["field"] if any(sp.get("field") for sp in ex.values()) else [])
        num = lambda v: repr(float(v)).replace(".", ",") if v else "0"
        unit = ("система зала: сдвиг dX dY dZ, м; поворот rX rY rZ (вектор поворота вокруг центра), рад"
                if fr == "global" else "рамка элемента: dx dy dz, м; dyaw dpitch droll, рад")
        lines = [f"# неточности установки — измерения ({unit}; field — отн.)", "address;" + ";".join(keys)]
        lines += [";".join([s] + [num(sp.get(k, 0.0)) for k in keys]) for s, sp in ex.items()]
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(lines) + "\n")
        return path

    # ---- розыгрыш
    def _value(self, spec, rng_key) -> List[float]:
        """Поза (6) и поле: точные значения или гаусс с обрезкой — свой генератор на элемент [seed, crc32(адрес)].
        Значения — в системе записи (frame global — dX…rZ зала; перевод в рамку элемента — у вызывающего)."""
        keys = _FRAME_KEYS[spec.get("frame", "local")]
        if spec.get("exact"):
            return [float(spec.get(k, 0.0)) for k in keys]
        rng = np.random.default_rng([int(self.seed or 0), zlib.crc32(rng_key.encode("utf-8"))])
        out = []
        for k in keys:
            s = float(spec.get(k, 0.0))
            v = 0.0
            if s:
                while True:
                    x = rng.standard_normal()
                    if abs(x) <= self.cutoff:
                        v = float(x * s)
                        break
            out.append(v)
        return out

    def _resolve(self, addr: str, dev: str, kind: str, names: Sequence[str] = ()):
        """Спецификация элемента по уровням: адрес → тип → шаблон (длиннейший) → вид → «*». names — имена для
        шаблонов (адрес, тип; у ондулятора — имя и тип). Возврат (селектор, спец) или (None, None)."""
        T = self.tolerances
        if addr in T:
            return addr, T[addr]
        if dev in T:
            return dev, T[dev]
        pats = [p for p in T if p not in ("*", "girder") and any(ch in p for ch in "*?[")
                and any(fnmatch.fnmatchcase(n, p) for n in (addr, dev, *names))]
        if pats:
            p = sorted(pats, key=len)[-1]
            return p, T[p]
        if kind in T:
            return kind, T[kind]
        if "*" in T and kind not in ("monitor", "marker"):
            return "*", T["*"]
        return None, None

    def realize(self, lattice: Lattice, lattice_id: int = 900, machine=None):
        """Розыгрыш на собранной решётке установки → MachineVariant (instance_id машины lattice.machine(), адреса —
        для чтения; поза — в номинальной рамке элемента, записи global уже переведены); его apply(ring) кладёт
        ошибки в ядро. Селектор-адрес, которого нет, — ValueError."""
        return self._realize(lattice, lattice_id, machine)[0]

    def _realize(self, lattice: Lattice, lattice_id: int = 900, machine=None):
        """(MachineVariant, {ондулятор: поза устройства в его рамке (6) + field}) — realize и table."""
        import errors as _er
        import matrix_tracker as mt
        from .machines import girders_of
        from .variant import MachineVariant
        M = machine if machine is not None else lattice.machine(lattice_id)
        E = M.elements
        amap = lattice.instance_addresses()                         # iid → адрес
        ks = [k for k, e in enumerate(lattice.elements) if e.kind not in ("drift", "cavity", "srot")]
        el_of = {str(i): lattice.elements[k] for i, k in enumerate(ks, 1)}
        unds = {u["name"]: u for u in getattr(lattice, "undulators", []) or []}
        A_all = set(amap.values())
        for sel in self.tolerances:                                 # адрес-опечатка не должна пропасть молча
            if "." in sel and not any(ch in sel for ch in "*?[") and sel not in A_all:
                raise ValueError(f"неточности: адреса {sel!r} в решётке {lattice.name} нет (пример: SP05.QF1A)")
        used = set()
        ids, pose, fld, adr = [], [], [], []

        def put(j, p, f, a):
            if not any(p) and not f:
                return
            for iid in M.instances.instance_id[E.members(j)]:
                ids.append(str(iid)); pose.append(list(p)); fld.append(float(f)); adr.append(amap.get(str(iid), a))

        gsig = self.tolerances.get("girder")
        gmove = {}
        if gsig:
            gmove = MachineVariant._girder_moves(M, girders_of(M), gsig,
                                                 np.random.default_rng([int(self.seed or 0), 0x6172]), self.cutoff)
        poles: Dict[str, List[int]] = {}
        for j in range(len(E)):
            iid0 = str(M.instances.instance_id[E.members(j)][0])
            e = el_of[iid0]
            if e.group and e.group in unds:                         # полюс ондулятора — устройство целиком ниже
                poles.setdefault(e.group, []).append(j)
                continue
            a = amap[iid0]
            sel, spec = self._resolve(a, str(E.device_type[j]), str(E.kind[j]))
            v = self._value(spec, a) if spec else [0.0] * 7
            if spec and spec.get("frame") == "global" and any(v[:6]):    # зал → номинальная рамка элемента
                v[:6] = _global_to_local(v[:6], *mt.frame(float(E.yaw[j]), float(E.pitch[j]), float(E.roll[j])))
            if sel:
                used.add(sel)
            p, f = v[:6], v[6]
            if j in gmove:
                p = MachineVariant._compose(E, j, gmove[j], p)
            put(j, p, f, a)
        dev = {}
        for name, js in poles.items():                              # ондулятор — жёсткое устройство
            u = unds[name]
            sel, spec = self._resolve(name, u["type"], "undulator")
            if not spec:
                continue
            used.add(sel)
            v = self._value(spec, name)
            if not any(v):
                continue
            if spec.get("frame") == "global" and any(v[:6]):        # зал → рамка устройства (вокруг его центра)
                v[:6] = _global_to_local(v[:6], *_device_frame(E, js, mt)[1:])
            dev[name] = v
            for j, p in zip(js, _rigid_poses(E, js, v[:6], mt, _er)):
                put(j, p, v[6], name)
        for sel in self.tolerances:
            if sel not in used and sel not in ("girder", "*") and not (sel in unds):
                import warnings
                warnings.warn(f"неточности: селектор {sel!r} не задел ни одного элемента решётки {lattice.name}",
                              stacklevel=2)
        meta = {"tolerances": self.tolerances, "cutoff": self.cutoff, "source": "facility.Errors"}
        return MachineVariant(int(M.lattice_id), self.seed, ids, np.asarray(pose, float).reshape(-1, 6),
                              np.asarray(fld, float), note=self.note, meta=meta, addresses=adr), dev

    def table(self, lattice: Lattice, lattice_id: int = 900) -> Dict[str, dict]:
        """Разыгранные значения по адресам (первая обмотка магнита; ондулятор — по имени, поза центра, field):
        {адрес: {dx…field}} только ненулевые, в рамке элемента (записи global — переведённые)."""
        v, dev = self._realize(lattice, lattice_id)
        unds = getattr(lattice, "undulators", []) or []
        names = {u["name"] for u in unds}
        amap = lattice.instance_addresses()
        ks = [k for k, e in enumerate(lattice.elements) if e.kind not in ("drift", "cavity", "srot")]
        pole = {amap[str(i)] for i, k in enumerate(ks, 1) if lattice.elements[k].group in names}
        out = {}
        for a, p, f in zip(v.addresses, v.pose, v.field):
            if a in out or a in pole:
                continue
            d = {k: float(x) for k, x in zip(_ERR_KEYS, list(p) + [f]) if x}
            if d:
                out[a] = d
        for u in unds:                                              # ондулятор: значения устройства (не полюсов)
            d = {k: float(x) for k, x in zip(_ERR_KEYS, dev.get(u["name"], ())) if x}
            if d:
                out[u["name"]] = d
        return out


def _global_to_local(g, a, u, v) -> List[float]:
    """Поза в системе зала (dX, dY, dZ, rX, rY, rZ) → поза в номинальной рамке (a — вдоль пучка, u, v — поперечные;
    соглашение mt.frame) (dx, dy, dz, dyaw, dpitch, droll) — та, что ложится командами ядра DX…DROLL.
    Сдвиг — проекции: dx = D·u, dy = D·v, dz = D·a. Поворот — вектор ω = (rX, rY, rZ) вокруг центра (ось ω/|ω|,
    угол |ω|): новая тройка R(ω)·(a, u) раскладывается в рыскание вокруг v, тангаж вокруг u, крен вокруг оси (порядок
    MachineVariant) точно; в первом порядке dyaw = ω·v, dpitch = ω·u, droll = ω·a."""
    import errors as er
    a, u, v = (np.asarray(x, float) for x in (a, u, v))
    D = np.asarray(g[:3], float)
    w = np.asarray(g[3:6], float)
    out = [float(D @ u), float(D @ v), float(D @ a)]
    ang = float(np.linalg.norm(w))
    if ang == 0.0:
        return out + [0.0, 0.0, 0.0]
    n = w / ang
    B = np.vstack([a, u, v])                                        # координаты в номинальной тройке (ось, u, v)
    return out + [float(x) for x in er._angles_from_frame(B @ er._rotate(a, n, ang), B @ er._rotate(u, n, ang))]


def _device_frame(E, js, mt):
    """Центр и тройка (A, U, V) ондулятора как целого: от входа первого полюса js[0] до выхода последнего; U — по
    поперечной первого полюса."""
    fr = lambda j: [np.asarray(x, float) for x in mt.frame(float(E.yaw[j]), float(E.pitch[j]), float(E.roll[j]))]
    cen = lambda j: np.array([float(E.x[j]), float(E.y[j]), float(E.z[j])])
    a_f, u_f, _ = fr(js[0]); a_l = fr(js[-1])[0]
    p_in = cen(js[0]) - 0.5 * float(E.eff_length[js[0]]) * a_f
    p_out = cen(js[-1]) + 0.5 * float(E.eff_length[js[-1]]) * a_l
    A, U, V = _orthonormal(p_out - p_in, u_f)
    return 0.5 * (p_in + p_out), A, U, V


def _rigid_poses(E, js, p, mt, er):
    """Позы полюсов (в их номинальных рамках) при жёстком смещении ондулятора: сдвиг (dx, dy, dz) в рамке
    устройства и поворот вокруг его центра (рыскание вокруг v, тангаж вокруг u, крен вокруг оси — порядок
    MachineVariant). Центр и ось устройства — _device_frame."""
    dx, dy, dz, dyaw, dpitch, droll = p
    fr = lambda j: [np.asarray(x, float) for x in mt.frame(float(E.yaw[j]), float(E.pitch[j]), float(E.roll[j]))]
    cen = lambda j: np.array([float(E.x[j]), float(E.y[j]), float(E.z[j])])
    C, A, U, V = _device_frame(E, js, mt)
    A1, U1, V1 = A, U, V
    if dyaw:
        A1, U1 = er._rotate(A1, V1, dyaw), er._rotate(U1, V1, dyaw)
    if dpitch:
        A1, V1 = er._rotate(A1, U1, dpitch), er._rotate(V1, U1, dpitch)
    if droll:
        U1, V1 = er._rotate(U1, A1, droll), er._rotate(V1, A1, droll)
    B0 = np.vstack([A, U, V])
    R = lambda w: (B0 @ w) @ np.vstack([A1, U1, V1])               # w в рамке устройства → повёрнутая рамка
    d = dx * U + dy * V + dz * A
    out = []
    for j in js:
        a0, u0, v0 = fr(j)
        c0 = cen(j)
        c1 = C + d + R(c0 - C)
        a1, u1 = R(a0), R(u0)
        Bp = np.vstack([a0, u0, v0])
        ry, rp, rr = er._angles_from_frame(Bp @ a1, Bp @ u1)
        dv = c1 - c0
        out.append([float(dv @ u0), float(dv @ v0), float(dv @ a0), float(ry), float(rp), float(rr)])
    return out


# ================================================================================================ модель расчёта
MODEL_FORMAT = "synchrotronsim.model/1"
_MODEL_FIELDS = ("nsl", "order", "slices", "radiation", "seed", "edge_order", "apertures", "rf", "rf_delta")
RF_MODELS = ("sine", "ideal", "off")                                # модель ВЧ (как mt.RF_TYPES: none → off)


def _pos_int(v, who, allowed=None) -> int:
    if isinstance(v, bool) or not isinstance(v, (int, np.integer)) and not (isinstance(v, float) and v.is_integer()):
        raise TypeError(f"Model: {who} — целое число, а не {v!r}")
    v = int(v)
    if allowed is not None and v not in allowed:
        raise ValueError(f"Model: {who} — одно из {allowed}, а не {v}")
    if v < 1:
        raise ValueError(f"Model: {who} ≥ 1, а не {v}")
    return v


class Model:
    """Модель расчёта — КАК считать (установка Facility — ЧТО считать). Неизменяемый объект:
      nsl        — срезов сектор/кик-тела у каждого магнита (больше — точнее и медленнее);
      order      — порядок симплектической схемы Йошиды: 2, 4, 6;
      slices     — свои срезы {ключ: n}; ключ — адрес экземпляра (SP05.QF1A; ондулятор — по имени, U05: все его
                   полюса), тип (QF1A), шаблон fnmatch по адресам и типам (Q*, SP05.*), вид (quad, dipole, dq, sext,
                   oct, kicker, …). Приоритет — адрес → тип → шаблон (длиннейший) → вид, как у Errors; остальным — nsl.
                   Решётку не правит: тип — срезы ядра по типу (nsl_dev), адрес/шаблон/вид — срезы отдельных
                   элементов кольца (CppRing nsl_el). Адреса (ключ с «.» без шаблона), которого нет, — ValueError;
                   тип/вид/шаблон, не задевший ни одного элемента, — предупреждение (модель годится и для другой
                   установки);
      radiation  — излучение: off | mean | quantum;
      seed       — зерно квантового шума (None — зерно ядра по умолчанию);
      edge_order — грани изгибов: 1 (линза, как elegant) | 2 (+ TRANSPORT 2-го порядка);
      apertures  — учитывать камеры установки (потери частиц на стенках): True | False;
      rf         — модель ВЧ: "sine" — синусоидальные резонаторы установки (CavitySet: V, h; синхронная фаза — по U0;
                   у установки без резонаторов ВЧ нет); "ideal" — идеальный: после резонатора у частицы δ = rf_delta,
                   какой бы она ни прилетела (затухание без синхротронных колебаний; места — резонаторы установки,
                   нет их — конец оборота); "off" — без ВЧ;
      rf_delta   — δ после идеального резонатора (только rf="ideal"; 0 — проектная энергия).
    Не модель: геометрия камер, резонаторы (место, V, h), ондуляторы, неточности — установка (Facility); импульсные
    кикеры (kickers), модуляция ВЧ (rf_mod), рабочая точка ВЧ иная, чем у резонаторов (rf=dict) — опыт (аргументы
    Facility.ring).
    replace(**поля) — другая модель; save(json) / Model.load(json)."""
    __slots__ = _MODEL_FIELDS

    def __init__(self, nsl: int = 40, order: int = 4, slices: Optional[dict] = None, radiation: str = "off",
                 seed: Optional[int] = None, edge_order: int = 1, apertures: bool = True, rf: str = "sine",
                 rf_delta: float = 0.0):
        from .modes import RADIATION
        sl = {}
        for k, n in dict(slices or {}).items():
            k = str(k).strip()
            if not k:
                raise ValueError("Model: пустой ключ срезов")
            if k == "*":
                raise ValueError("Model: срезы всех магнитов — поле nsl, а не slices={'*': …}")
            sl[k] = _pos_int(n, f"срезы {k}")
        rad = str(radiation).strip().lower()
        if rad not in RADIATION:
            raise ValueError(f"Model: radiation — {' | '.join(RADIATION)}, а не {radiation!r}")
        if not isinstance(apertures, (bool, np.bool_)):
            raise TypeError(f"Model: apertures — True | False (камеры — часть установки), а не {apertures!r}")
        rfm = str(rf).strip().lower()
        rfm = "off" if rfm == "none" else rfm
        if rfm not in RF_MODELS:
            raise ValueError(f"Model: rf — {' | '.join(RF_MODELS)}, а не {rf!r}")
        if isinstance(rf_delta, bool) or not math.isfinite(float(rf_delta)):
            raise ValueError(f"Model: rf_delta — конечное число, а не {rf_delta!r}")
        if float(rf_delta) != 0.0 and rfm != "ideal":
            raise ValueError("Model: rf_delta — только у идеального ВЧ (rf='ideal')")
        put = lambda k, v: object.__setattr__(self, k, v)
        put("nsl", _pos_int(nsl, "nsl"))
        put("order", _pos_int(order, "order", (2, 4, 6)))
        put("slices", sl)
        put("radiation", rad)
        put("seed", None if seed is None else int(seed))
        put("edge_order", _pos_int(edge_order, "edge_order", (1, 2)))
        put("apertures", bool(apertures))
        put("rf", rfm)
        put("rf_delta", float(rf_delta))

    def __setattr__(self, k, v):
        raise AttributeError("Model неизменяема — Model.replace(**поля)")

    def __getattribute__(self, k):
        v = object.__getattribute__(self, k)
        return dict(v) if k == "slices" else v                      # копия: правка не трогает модель

    def to_dict(self) -> dict:
        return {k: getattr(self, k) for k in _MODEL_FIELDS}

    def replace(self, **fields) -> "Model":
        """Новая модель с заменёнными полями (nsl, order, slices, radiation, seed, edge_order, apertures, rf,
        rf_delta)."""
        bad = sorted(set(fields) - set(_MODEL_FIELDS))
        if bad:
            raise TypeError(f"Model.replace: нет полей {bad}; есть {list(_MODEL_FIELDS)}")
        d = self.to_dict()
        d.update(fields)
        return Model(**d)

    def __eq__(self, other):
        return isinstance(other, Model) and self.to_dict() == other.to_dict()

    def __reduce__(self):                                           # copy/pickle: через конструктор
        return (Model, tuple(getattr(self, k) for k in _MODEL_FIELDS))

    def __hash__(self):
        d = self.to_dict()
        d["slices"] = tuple(sorted(d["slices"].items()))
        return hash(tuple(d.items()))

    def __repr__(self):
        sl = ", ".join(f"{k}: {n}" for k, n in self.slices.items())
        return (f"Model(nsl={self.nsl}, order={self.order}, slices={{{sl}}}, radiation={self.radiation!r}, "
                f"seed={self.seed}, edge_order={self.edge_order}, apertures={self.apertures}, rf={self.rf!r}"
                + (f", rf_delta={self.rf_delta!r}" if self.rf == "ideal" else "") + ")")

    # ---- файл
    def save(self, path: str) -> str:
        """JSON модели (format synchrotronsim.model/1). Возврат пути."""
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with io.open(path, "w", encoding="utf-8") as f:
            json.dump({"format": MODEL_FORMAT, **self.to_dict()}, f, ensure_ascii=False, indent=1)
        return path

    @classmethod
    def load(cls, path: str) -> "Model":
        with io.open(os.fspath(path), encoding="utf-8") as f:
            d = json.load(f)
        if not str(d.pop("format", "")).startswith("synchrotronsim.model/"):
            raise ValueError(f"{path}: не модель расчёта SynchrotronSim (format synchrotronsim.model/…)")
        bad = sorted(set(d) - set(_MODEL_FIELDS))
        if bad:
            raise ValueError(f"{path}: неизвестные поля модели {bad}")
        return cls(**d)

    # ---- срезы на собранной решётке
    def resolve_slices(self, lattice: Lattice, machine) -> Dict[str, dict]:
        """Срезы модели на собранной решётке установки и её Machine: {"nsl_dev": {тип: n}, "nsl_el": {j: n}}
        (j — номер элемента ядра). Тип — целиком срезами по типу; элементы, выбранные адресом/шаблоном/видом, —
        поэлементно (адрес перекрывает и тип)."""
        S = self.slices
        if not S:
            return {"nsl_dev": {}, "nsl_el": {}}
        E = machine.elements
        amap = lattice.instance_addresses()
        el_of = {str(i): e for i, e in enumerate(lattice.magnets(), 1)}
        unds = {u["name"] for u in getattr(lattice, "undulators", []) or []}
        A_all = set(amap.values())
        for k in S:
            if "." in k and not any(ch in k for ch in "*?[") and k not in A_all:
                raise ValueError(f"Model: адреса {k!r} в решётке {lattice.name} нет (пример: SP05.QF1A)")
        pats = [k for k in S if any(ch in k for ch in "*?[")]
        used, dev_n, el_n = set(), {}, {}
        for j in range(len(E)):
            iids = [str(i) for i in machine.instances.instance_id[E.members(j)]]
            addrs = [amap[i] for i in iids if i in amap]
            grp = getattr(el_of.get(iids[0]), "group", "") or ""
            dev, kind = str(E.device_type[j]), str(E.kind[j])
            hit = next((a for a in addrs if a in S), None)
            if hit is None and grp in unds and grp in S:
                hit = grp
            if hit is None and dev in S:                            # тип — срезами ядра по типу (nsl_dev)
                dev_n[dev] = S[dev]
                used.add(dev)
                continue
            if hit is None:
                pm = [p for p in pats if any(fnmatch.fnmatchcase(n, p) for n in (*addrs, dev, grp) if n)]
                hit = sorted(pm, key=len)[-1] if pm else (kind if kind in S else None)
            if hit is not None:
                el_n[j] = S[hit]
                used.add(hit)
        left = [k for k in S if k not in used]
        if left:
            import warnings
            warnings.warn(f"Model: ключи срезов {left} не задели ни одного элемента решётки {lattice.name}",
                          stacklevel=3)
        return {"nsl_dev": dev_n, "nsl_el": el_n}


def _model_of(model, legacy: dict, who: str) -> Model:
    """Модель из аргумента model или из устаревших nsl/order/radiation/seed/nsl_dev (смешивать нельзя)."""
    if isinstance(model, (int, np.integer)) and not isinstance(model, bool):   # прежний позиционный nsl
        if legacy.get("nsl") is not None:
            raise TypeError(f"{who}: nsl задан дважды")
        legacy["nsl"], model = int(model), None
    given = {k: v for k, v in legacy.items() if v is not None}
    if model is not None:
        if not isinstance(model, Model):
            raise TypeError(f"{who}: model — lt.Model(…), а не {type(model).__name__}")
        if given:
            raise TypeError(f"{who}: модель задана — {sorted(given)} задаются в ней (Model.replace)")
        return model
    return Model(nsl=given.get("nsl", 40), order=given.get("order", 4), slices=given.get("nsl_dev"),
                 radiation=given.get("radiation", "off"), seed=given.get("seed"))


# ================================================================================================ установка
class Facility:
    """Установка: чистая решётка (Lattice) + UndulatorSet + CavitySet + ScreenSet + Errors (все, кроме решётки,
    необязательны) и имя. build() — решётка с устройствами и экранами, machine() — её Machine, ring() — кольцо ядра
    для трекинга (единственный рекомендуемый путь «установка → кольцо»), replace() — другой вариант, save/load —
    паспорт установки набором файлов."""

    def __init__(self, lattice: Lattice, undulators: Optional[UndulatorSet] = None,
                 cavities: Optional[CavitySet] = None, screens: Optional[ScreenSet] = None,
                 errors: Optional[Errors] = None, name: str = "", min_length: float = 1.0):
        for v, cls, what in ((lattice, Lattice, "lattice"), (undulators, UndulatorSet, "undulators"),
                             (cavities, CavitySet, "cavities"), (screens, ScreenSet, "screens"),
                             (errors, Errors, "errors")):
            if v is not None and not isinstance(v, cls):
                hint = {"lattice": "Lattice.load(путь)", "undulators": "UndulatorSet.load(манифест, типы)",
                        "cavities": "CavitySet.load(манифест, типы)", "screens": "ScreenSet.load(csv)",
                        "errors": "Errors(допуски, seed)"}[what]
                raise TypeError(f"Facility: {what} — {cls.__name__} ({hint}), а не {type(v).__name__}")
        if lattice is None:
            raise TypeError("Facility: нужна решётка (Lattice.load(путь))")
        self.lattice, self.undulators, self.cavities = lattice, undulators, cavities
        self.screens, self.errors = screens, errors
        self.name = str(name or lattice.name)
        self.min_length = float(min_length)
        self._cache = {}

    def replace(self, **parts) -> "Facility":
        """Новая установка с заменёнными частями (lattice, undulators, cavities, screens, errors, name,
        min_length); None — убрать часть. Исходная не меняется."""
        cur = dict(lattice=self.lattice, undulators=self.undulators, cavities=self.cavities, screens=self.screens,
                   errors=self.errors, name=self.name, min_length=self.min_length)
        bad = sorted(set(parts) - set(cur))
        if bad:
            raise TypeError(f"Facility.replace: нет частей {bad}; есть {sorted(cur)}")
        cur.update(parts)
        return Facility(**cur)

    def _key(self):
        return (self.lattice._signature(), self.min_length,
                *(p._key() if p is not None else None for p in (self.undulators, self.cavities, self.screens)))

    def build(self) -> Lattice:
        """Решётка установки: устройства на местах по чистой решётке (Lattice.with_devices одним вызовом) +
        экраны. Кэш по содержимому частей; результат не править на месте — правьте части и replace()."""
        k = self._key()
        if self._cache.get("key") != k:
            types = []
            if self.undulators is not None:
                types += list(self.undulators.types.values())
            if self.cavities is not None:
                types += list(self.cavities.types.values())
            lat = self.lattice.with_devices(
                undulators=self.undulators.active() if self.undulators is not None else None,
                cavities=self.cavities.active() if self.cavities is not None else None,
                types=types, min_length=self.min_length)
            if self.screens is not None and len(self.screens):
                lat.add_screens(list(self.screens.screens))
            self._cache = {"key": k, "lattice": lat}
        return self._cache["lattice"]

    def machine(self, lattice_id: int = 900):
        """Machine собранной решётки (кэш)."""
        lat = self.build()
        mk = ("machine", int(lattice_id))
        if mk not in self._cache:
            self._cache[mk] = lat.machine(int(lattice_id))
        return self._cache[mk]

    def variant(self, lattice_id: int = 900):
        """Разыгранные неточности (MachineVariant на machine(lattice_id)) или None без errors."""
        if self.errors is None:
            return None
        return self.errors.realize(self.build(), lattice_id, machine=self.machine(lattice_id))

    # ---- модель расчёта на этой установке
    def _model_args(self, model: Model, lattice_id: int) -> dict:
        """Аргументы CppRing интегратора модели: nsl, order, срезы по типам (nsl_dev) и по элементам (nsl_el),
        грани (edge_order). Кэш разрешения срезов — по содержимому частей."""
        args = dict(nsl=model.nsl, order=model.order)
        if model.slices:
            ck = ("slices", int(lattice_id), tuple(model.slices.items()))
            if ck not in self._cache:                               # build() — до записи (сборка сбрасывает кэш)
                lat, M = self.build(), self.machine(lattice_id)
                self._cache[ck] = model.resolve_slices(lat, M)
            r = self._cache[ck]
            if r["nsl_dev"]:
                args["nsl_dev"] = dict(r["nsl_dev"])
            if r["nsl_el"]:
                args["nsl_el"] = dict(r["nsl_el"])
        if model.edge_order != 1:
            args["edge_order"] = model.edge_order
        return args

    # ---- ВЧ
    def rf_settings(self, model: Optional[Model] = None, order: Optional[int] = None, nsl_dev=None,
                    lattice_id: int = 900, nsl: Optional[int] = None) -> dict:
        """ВЧ установки при модели расчёта model (lt.Model; None — Model()): напряжение (Σ долей общего ВЧ, МВ) и
        кратность — из резонаторов; синхронная фаза — по потере энергии на СИ за оборот U0
        (ring_matrix.radiation_integrals проектного кольца модели с зазорами ондуляторов из манифеста, без
        неточностей) за вычетом прибавки резонаторов со своими параметрами |q|·V·sin φ: выше перехода (η > 0)
        φs = 180° − asin(s), ниже — asin(s), s = (U0 − прибавка)/(|q|·V). Возврат {volt_mv, harmonic, phase_deg,
        U0, eta, alphac, rad} (rad — все интегралы излучения этого кольца: εx, σδ, αc, затухания — для пучка).
        Напряжения не хватает — ValueError. Устаревшее: nsl (и число первым аргументом), order, nsl_dev вместо
        model — работают как прежде."""
        import ring_matrix as rm
        from . import energy as en
        from .passport import ring_of
        model = _model_of(model, dict(nsl=nsl, order=order, nsl_dev=nsl_dev), "Facility.rf_settings")
        lat = self.build()
        if not lat.rf:
            raise ValueError(f"{self.name}: нет общего ВЧ (резонаторов-долей) — задайте CavitySet или rf=dict(…)")
        V, h = float(lat.rf[0]), float(lat.rf[1])
        M = self.machine(lattice_id)
        r0 = ring_of(M, **self._model_args(model, lattice_id))
        try:
            if getattr(lat, "undulators", None):
                lat.set_undulator_gaps(r0)
            rad = rm.radiation_integrals(r0)
        finally:
            r0.close()
        P = lat.particle
        q = abs(float(P.charge))
        add = sum(q * float(c.volt_mv) * math.sin(math.radians(float(c.phase_deg or 0.0)))
                  for c in M.cavities if c.own and c.crab_deg is None and c.volt_mv is not None)
        U0 = float(rad["U0"])
        eta = float(rad["alphac"]) - 1.0 / float(en.gamma(lat.energy_mev, P)) ** 2
        s = (U0 - add) / (q * V)
        if not abs(s) < 1.0:
            raise ValueError(f"{self.name}: напряжения ВЧ не хватает: U0 = {U0:.6g} МэВ (с учётом своих резонаторов "
                             f"{U0 - add:.6g}), |q|·V = {q * V:.6g} МэВ")
        if eta == 0.0:
            raise ValueError(f"{self.name}: η = 0 (критическая энергия) — синхронной фазы нет")
        ph = 180.0 - math.degrees(math.asin(s)) if eta > 0 else math.degrees(math.asin(s))
        return dict(volt_mv=V, harmonic=h, phase_deg=ph, U0=U0, eta=eta, alphac=float(rad["alphac"]), rad=dict(rad))

    def ring(self, model: Optional[Model] = None, rf=None, lattice_id: int = 900, *, nsl: Optional[int] = None,
             order: Optional[int] = None, radiation: Optional[str] = None, seed: Optional[int] = None,
             nsl_dev: Optional[dict] = None, **kw):
        """Кольцо ядра (CppRing) для трекинга: установка + модель расчёта model (lt.Model: срезы, порядок, свои
        срезы slices, излучение, зерно, грани, камеры, модель ВЧ; None — Model()). ВЧ — по модели: rf="sine" —
        резонаторы установки (V, h из CavitySet, синхронная фаза — rf_settings; нет резонаторов — без ВЧ),
        "ideal" — идеальный, "off" — без ВЧ. Аргумент rf — рабочая точка ВЧ опыта при rf="sine":
        dict(volt_mv, harmonic[, phase_deg]) вместо резонаторов (нет phase_deg — синхронная по этому V). Неточности
        (errors) разыгрываются и накладываются базовыми возмущениями, зазоры ондуляторов — из манифеста (зазоры —
        транзит ядра: apply_perturb/RESET их снимает). kw — аргументы опыта CppRing (kickers, rf_mod).
        Устаревшее: nsl (и число первым аргументом), order, radiation, seed, nsl_dev вместо model и rf = None |
        True | False (по резонаторам, если есть | обязательно по ним | без ВЧ) — работают как прежде; вместе с
        моделью — TypeError."""
        from .passport import ring_of
        given = isinstance(model, Model)
        model = _model_of(model, dict(nsl=nsl, order=order, radiation=radiation, seed=seed, nsl_dev=nsl_dev),
                          "Facility.ring")
        if not given and "edge_order" in kw:                        # устаревший путь: грани — аргументом CppRing
            model = model.replace(edge_order=kw.pop("edge_order"))
        own = sorted(k for k in kw if k in ("sr", "isr", "edge_order", "nsl_el") or (given and k == "apertures"))
        if own:
            raise TypeError(f"Facility.ring: {own} — поля модели расчёта (lt.Model: radiation, edge_order, slices, "
                            f"apertures; явные камеры — ring.set_apertures)")
        if given and isinstance(rf, bool):
            raise TypeError("Facility.ring: ВЧ вкл./выкл. — модель расчёта: Model(rf='sine' | 'ideal' | 'off')")
        if given and rf is not None and model.rf != "sine":
            raise TypeError(f"Facility.ring: рабочая точка rf=dict — только у Model(rf='sine'), а не {model.rf!r}")
        lat = self.build()
        M = self.machine(lattice_id)
        if model.rf == "off":
            rf = False
        elif model.rf == "ideal":                                   # идеальный ВЧ: на резонаторах установки (нет их —
            V, h = lat.rf if lat.rf else (0.0, 1)                   # в плоскости наблюдения) δ ← rf_delta
            rf = dict(volt_mv=float(V), harmonic=float(h), phase_deg=0.0, ideal_delta=float(model.rf_delta))
        if rf is None:
            rf = bool(lat.rf)
        if rf is True:
            st = self.rf_settings(model, lattice_id=lattice_id)
            rf = dict(volt_mv=st["volt_mv"], harmonic=st["harmonic"], phase_deg=st["phase_deg"])
        elif isinstance(rf, dict):
            rf = dict(rf)
            if rf.get("phase_deg") is None:
                old = lat.rf
                lat.rf = (float(rf["volt_mv"]), int(round(float(rf["harmonic"]))))
                try:
                    rf["phase_deg"] = self.rf_settings(model, lattice_id=lattice_id)["phase_deg"]
                finally:
                    lat.rf = old
        elif rf is False:
            rf = None
        else:
            raise TypeError("Facility.ring: rf — None | True | False | dict(volt_mv, harmonic[, phase_deg])")
        args = dict(self._model_args(model, lattice_id), radiation=model.radiation, rf=rf)
        if model.seed is not None:
            args["seed"] = int(model.seed)
        if not model.apertures:
            args["apertures"] = None
        ring = ring_of(M, **args, **kw)
        if self.errors is not None:
            self.errors.realize(lat, lattice_id, machine=M).apply(ring)
        if getattr(lat, "undulators", None):
            lat.set_undulator_gaps(ring)
        return ring

    # ---- паспорт установки
    def save(self, folder: str, models: Optional[Dict[str, Model]] = None) -> str:
        """Паспорт установки в папку: lattice.ssmachine (чистая решётка; загруженная из документа и не менявшаяся —
        тот же документ), undulators/placements.csv + типы <имя>.lte, cavities/cavities.csv + типы, screens.csv,
        errors.json (допуски, зерно и разыгранные значения по адресам) и оглавление facility.json. models —
        модели расчёта, с которыми считали ({имя: Model}): models/<имя>.json и ссылки в оглавлении (установка их не
        хранит; читать — Model.load). Возврат пути к facility.json."""
        from .documents import save_machine
        from .model import particle_json
        models = dict(models or {})
        for k, m in models.items():
            if not isinstance(m, Model):
                raise TypeError(f"Facility.save: модель {k!r} — lt.Model, а не {type(m).__name__}")
        os.makedirs(folder, exist_ok=True)
        lat = self.lattice
        src = getattr(lat, "_source_doc", None)
        lp = os.path.join(folder, "lattice.ssmachine")
        if src is not None and src[1] == lat._signature():
            save_machine(src[0], lp)
        else:
            lat.save(lp)
        toc = {"format": FORMAT, "name": self.name, "energy_mev": lat.energy_mev,
               "particle": particle_json(lat._particle) or "electron", "min_length": self.min_length,
               "lattice": "lattice.ssmachine"}
        rel = lambda p: os.path.relpath(p, folder).replace(os.sep, "/")
        if self.undulators is not None:
            ps = self.undulators.save(os.path.join(folder, "undulators", "placements.csv"), energy_mev=lat.energy_mev)
            toc["undulators"] = {"placements": rel(ps[0]), "types": [rel(p) for p in ps[1:]]}
        if self.cavities is not None:
            ps = self.cavities.save(os.path.join(folder, "cavities", "cavities.csv"))
            toc["cavities"] = {"placements": rel(ps[0]), "types": [rel(p) for p in ps[1:]]}
        if self.screens is not None:
            toc["screens"] = rel(self.screens.save(os.path.join(folder, "screens.csv")))
        if self.errors is not None:
            toc["errors"] = rel(self.errors.save(os.path.join(folder, "errors.json"), lattice=self.build()))
        if models:
            names = [_safe(k) for k in models]
            if len(set(names)) != len(names):
                raise ValueError(f"Facility.save: имена моделей {list(models)} совпадают после очистки для файлов")
            toc["models"] = {str(k): rel(m.save(os.path.join(folder, "models", _safe(k) + ".json")))
                             for k, m in models.items()}
        b = self.build()
        toc["summary"] = {"elements": len(b.elements), "circumference_m": b.length,
                          "undulators": len(getattr(b, "undulators", []) or []), "cavities": len(b.cavities),
                          "screens": len(b.screens), "rf": list(b.rf) if b.rf else None}
        p = os.path.join(folder, "facility.json")
        with io.open(p, "w", encoding="utf-8") as f:
            json.dump(toc, f, ensure_ascii=False, indent=1)
        return p

    @classmethod
    def load(cls, path: str) -> "Facility":
        """Установка из паспорта: папка или её facility.json."""
        p = os.fspath(path)
        if os.path.isdir(p):
            p = os.path.join(p, "facility.json")
        with io.open(p, encoding="utf-8") as f:
            toc = json.load(f)
        if not str(toc.get("format", "")).startswith("synchrotronsim.facility/"):
            raise ValueError(f"{p}: не паспорт установки (format synchrotronsim.facility/…)")
        base = os.path.dirname(os.path.abspath(p))
        at = lambda r: os.path.join(base, *str(r).split("/"))
        part = toc.get("particle")
        lat = Lattice.load(at(toc["lattice"]), energy_mev=toc.get("energy_mev"),
                           particle=None if part in (None, "electron") else part)
        u = toc.get("undulators")
        c = toc.get("cavities")
        return cls(lat,
                   undulators=UndulatorSet.load(at(u["placements"]), [at(t) for t in u["types"]]) if u else None,
                   cavities=CavitySet.load(at(c["placements"]), [at(t) for t in c["types"]]) if c else None,
                   screens=ScreenSet.load(at(toc["screens"])) if toc.get("screens") else None,
                   errors=Errors.load(at(toc["errors"])) if toc.get("errors") else None,
                   name=toc.get("name", ""), min_length=float(toc.get("min_length", 1.0)))

    def __repr__(self):
        lat = self.lattice
        bits = [f"решётка {lat.name} ({len(lat.elements)} эл., C = {lat.length:.6g} м)"]
        for what, p in (("ондуляторы", self.undulators), ("резонаторы", self.cavities), ("экраны", self.screens),
                        ("неточности", self.errors)):
            if p is not None:
                bits.append(f"{what}: {p!r}")
        return f"Facility({self.name!r}: " + "; ".join(bits) + ")"
