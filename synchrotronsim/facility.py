# -*- coding: utf-8 -*-
"""Установка из независимых объектов: чистая решётка + ондуляторы + резонаторы + экраны + неточности.

    from synchrotronsim import lattice as lt
    fac = lt.Facility(lt.Lattice.load("sila26.ssmachine"),
                      undulators=lt.UndulatorSet([lt.UndulatorGroup(lt.UndulatorType.from_lte("cpmu18.lte"),
                                                                     lt.UndulatorGroup.read_places("placements_cpmu18.csv"))]),
                      cavities=lt.CavitySet([lt.CavityGroup(lt.CavityType.from_lte("rf350.lte"),
                                                            lt.CavityGroup.read_places("cavities_rf350.csv"))]),
                      screens=lt.ScreenSet.load("screens.csv"),
                      errors=lt.Errors({"quad": {"dx": 10e-6}, "SP05.QF1A": {"dx": 50e-6, "exact": True}}, seed=7),
                      name="СИЛА-26")
    model = lt.Model(nsl=10, radiation="mean", slices={"SP05.QF1A": 40})  # КАК считать (модель расчёта)
    ring = fac.ring(model)                          # ВЧ из резонаторов (синхронная фаза по U0), ошибки, зазоры
    fac2 = fac.replace(undulators=fac.undulators.edit("U05", on=False))   # другой вариант — та же решётка
    fac.save("passport/", models={"fast": model}); fac = lt.Facility.load("passport/")   # паспорт набором файлов
    model = lt.Model.load("passport/models/fast.json")
    fac3 = fac.replace(start=lt.StartPlane("SP21.DR_01.1", offset=0.0))   # старт пучка в другом месте
    beam = lt.Beam.equilibrium(fac3, model.replace(radiation="quantum"), n=1000)   # равновесный пучок у старта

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
Таблица измерений (геодезия) — Errors.read_survey (чтение) / save_survey: точные значения по адресам (CSV «;»);
неточности с ней — Errors(допуски, seed, survey=Errors.read_survey(путь)).
ДАТЧИКИ: вид "monitor" (СКО) и адрес "SP05.BPM.3" (exact) задают сдвиг/крен датчика, «*» их не трогает;
Facility.monitor_poses() — позы, bpm_reading(центр, поза) — показание в рамке датчика.
РЕЗОНАТОРЫ (тонкие: толчок в точке резонатора вдоль его оси): селекторы — имя из манифеста (RF1; уровень адреса) →
тип (RF350) → шаблон (RF*: по имени и типу) → вид "cavity" (все резонаторы); «*» резонаторы НЕ задевает (как
датчики). Рамка резонатора — точка и нормаль rf_cavities (A — нормаль, U, V — как у плоскости ядра: U горизонтальна,
V = A × U; global переводится в неё). Действуют: dz — резонатор на dz дальше по ходу (фаза выставлена по номинальному
месту ⇒ ошибка фазы 360°·h·dz/C), dyaw/dpitch — ось повёрнута (энергия ×n_a, удар Δp⊥ = Δδ·n⊥/n_a), field —
V·(1 + field); dx, dy, droll хранятся (table, файл), но у тонкого резонатора не действуют (предупреждение).
Идеальный резонатор (δ ← delta): поворот оси — удар от Δδ = delta − δ_до, dz и field на δ не влияют. Краб-резонатор
— не цель неточностей (имя краба селектором — ValueError, тип/шаблон/вид его пропускают). Резонаторов в решётке нет —
селекторы не задевают ничего (предупреждение). В ядро — CppRing.set_cavity_error (MachineVariant.cavities).

ПЛОСКОСТЬ СТАРТА — StartPlane (s = 0 кольца; места — по чистой решётке; см. класс), ПУЧОК — synchrotronsim.beam.Beam;
всё — в паспорте установки (start, beams/). Приводов (источников питания) у установки нет: как меняются параметры —
модель внешних систем (актёр; готовая модель источника — synchrotronsim.supply.SupplyModel).
"""
from __future__ import annotations

import fnmatch
import io
import json
import math
import os
import re
import zlib
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .lattice import (_CAV_KEYS, _DEV_KEYS, _UND_KEYS, CavityType, DeviceType, Lattice, Screen, UndulatorType,
                      _norm_row, _orthonormal, cavity_mode, _read_cavity_placements, _read_device_placements,
                      _read_placements, _read_screens, _write_cavity_placements, _write_device_placements,
                      _write_placements, _write_screens)

FORMAT = "synchrotronsim.facility/1"
ERR_FORMAT = "synchrotronsim.errors/1"
_ERR_KEYS = ("dx", "dy", "dz", "dyaw", "dpitch", "droll", "field")
_GLOB_KEYS = ("dX", "dY", "dZ", "rX", "rY", "rZ", "field")       # та же позиция, что _ERR_KEYS (порядок розыгрыша)
_FRAME_KEYS = {"local": _ERR_KEYS, "global": _GLOB_KEYS}


def _safe(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_\-]", "_", str(name)) or "type"


def _num_or_center(v, who):
    if v is None:
        return None
    if isinstance(v, str):
        if v.strip().lower() in ("center", "центр"):
            return "center"
        raise ValueError(f"{who}: сдвиг {v!r} — число (м) или center")
    return float(v)


# ================================================================================================ части установки
class _DeviceGroup:
    """Устройства ОДНОГО типа: тип + места (записи манифеста; колонки type нет — тип у группы один)."""
    _keys: dict = {}
    _what = ""
    _one = ""
    _type_cls = object

    def __init__(self, device_type, placements=()):
        g = type(self).__name__
        if not isinstance(device_type, self._type_cls):
            raise TypeError(f"{g}: тип — объект {self._type_cls.__name__} (файл типа читается отдельно: "
                            f"{self._type_cls.__name__}.from_lte(путь)), а не {type(device_type).__name__}")
        self.type = device_type
        if isinstance(placements, (str, os.PathLike)):
            raise TypeError(f"{g}: места — список записей (манифест читается отдельно: {g}.read_places(путь)), "
                            f"а не путь")
        rows = []
        for p in placements:
            p = dict(p)
            tp = p.get("type")
            if tp not in (None, "") and str(tp).strip() != self.type.name:
                raise ValueError(f"{self._what} {self.type.name}: у записи {p.get('name', '?')} тип {tp!r} — в группе "
                                 f"один тип ({self.type.name}); устройства другого типа — своя группа")
            p["type"] = self.type.name
            rows.append(self._row(p))
        names = [p["name"] for p in rows]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            raise ValueError(f"{self._what} {self.type.name}: имена повторяются: {', '.join(dup)}")
        self.placements = rows

    def _row(self, p) -> dict:
        raise NotImplementedError

    @classmethod
    def read_places(cls, path: str) -> List[dict]:
        """Места из манифеста группы (CSV «;», без колонки type; формат — у save) — список записей для конструктора
        группы: places = UndulatorGroup.read_places(путь); group = UndulatorGroup(тип, places)."""
        return cls._read(os.fspath(path))

    @property
    def names(self) -> List[str]:
        return [p["name"] for p in self.placements]

    def active(self) -> List[dict]:
        """Записи с on = 1 (то, что ставится в решётку)."""
        return [dict(p) for p in self.placements if p["on"]]

    def __len__(self):
        return len(self.active())

    def _rows_without_type(self) -> List[dict]:
        return [{k: v for k, v in p.items() if k != "type"} for p in self.placements]

    def _hits(self, name: str) -> List[int]:
        return [k for k, p in enumerate(self.placements) if fnmatch.fnmatchcase(p["name"], str(name))]

    def edit(self, name: str, **fields):
        """Новая группа, где у записей name (имя или шаблон fnmatch: "*" — все) поля заменены (имена колонок манифеста
        тоже: gap_mm, offset_m, volt_mv, phase_deg…); on=False — снять устройство (запись остаётся). Тип не меняется:
        устройство другого типа — remove здесь и add в группу того типа."""
        fixed = _norm_row(dict(fields), self._keys, self._what)
        if "type" in fixed and fixed["type"] != self.type.name:
            raise ValueError(f"{self._what}: тип у группы один ({self.type.name}) — устройство другого типа переносится "
                             f"в его группу (remove здесь, add там)")
        hit = self._hits(name)
        if not hit:
            raise ValueError(f"{self._what} {self.type.name}: нет записи {name!r} (есть: {', '.join(self.names) or '—'})")
        rows = self._rows_without_type()
        for k in hit:
            rows[k].update({k2: v for k2, v in fixed.items() if k2 != "type"})
        return type(self)(self.type, rows)

    def add(self, **row):
        """Новая группа с ещё одним устройством этого типа (поля — как у манифеста: name, место, …)."""
        return type(self)(self.type, self._rows_without_type() + [row])

    def remove(self, name: str):
        """Новая группа без устройств name (имя или шаблон fnmatch)."""
        drop = set(self._hits(name))
        if not drop:
            raise ValueError(f"{self._what} {self.type.name}: нет записи {name!r}")
        return type(self)(self.type, [p for k, p in enumerate(self._rows_without_type()) if k not in drop])

    def save(self, manifest: str) -> str:
        """Манифест мест группы (CSV «;», десятичная запятая, без колонки type). Тип — своим файлом (type.to_lte).
        Возврат пути."""
        return self._write(os.fspath(manifest), self._rows_without_type(),
                           header=[f"{self._what} типа {self.type.name} — места ({type(self).__name__})"])

    def __repr__(self):
        off = sum(1 for p in self.placements if not p["on"])
        return (f"{type(self).__name__}({self.type.name}: {len(self)} — {', '.join(p['name'] for p in self.active()[:4])}"
                f"{'…' if len(self) > 4 else ''}" + (f"; снято {off}" if off else "") + ")")

    def _key(self):
        sig = getattr(self.type, "_sig", None)               # DeviceType: repr — сводка, отпечаток — содержимое
        return (type(self).__name__, repr(self.placements), sig() if sig is not None else repr(self.type))


class _DeviceSet:
    """Все устройства установки одного рода — список групп (группа = тип + места)."""
    _group_cls = _DeviceGroup
    _what = ""

    def __init__(self, groups=(), *legacy):
        if legacy or isinstance(groups, (dict, self._group_cls._type_cls, str, os.PathLike)):
            raise TypeError(f"{type(self).__name__}: набор собирается из групп — {type(self).__name__}([{self._group_cls.__name__}"
                            f"(тип, места), …]); прежний вид ({type(self).__name__}(типы, места), .load(манифест, "
                            f"типы)) убран")
        if isinstance(groups, _DeviceGroup):
            groups = [groups]
        groups = list(groups)
        for g in groups:
            if not isinstance(g, self._group_cls):
                raise TypeError(f"{type(self).__name__}: элементы — {self._group_cls.__name__}(тип, места), а не "
                                f"{type(g).__name__}")
        tnames = [g.type.name for g in groups]
        dup_t = sorted({n for n in tnames if tnames.count(n) > 1})
        if dup_t:
            raise ValueError(f"{self._what}: тип {', '.join(dup_t)} в нескольких группах — места одного типа — одна группа")
        names = [n for g in groups for n in g.names]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            raise ValueError(f"{self._what}: имена повторяются в разных группах: {', '.join(dup)}")
        self.groups = groups

    @property
    def types(self) -> dict:
        """{имя типа: тип} — по группам."""
        return {g.type.name: g.type for g in self.groups}

    @property
    def placements(self) -> List[dict]:
        """Записи всех групп (с именем типа) по порядку групп."""
        return [dict(p) for g in self.groups for p in g.placements]

    @property
    def names(self) -> List[str]:
        return [p["name"] for p in self.placements]

    def active(self) -> List[dict]:
        """Записи с on = 1 (то, что ставится в решётку)."""
        return [p for p in self.placements if p["on"]]

    def __len__(self):
        return len(self.active())

    def group(self, type_name: str):
        """Группа типа type_name."""
        for g in self.groups:
            if g.type.name == type_name:
                return g
        raise ValueError(f"{self._what}: нет группы типа {type_name!r} (есть: {', '.join(self.types) or '—'})")

    def add(self, group):
        """Новый набор с ещё одной группой (тип + места)."""
        return type(self)(self.groups + [group])

    def edit(self, name: str, **fields):
        """Новый набор, где у устройств name (имя или шаблон fnmatch, по всем группам) поля заменены; on=False — снять."""
        hit = [g for g in self.groups if g._hits(name)]
        if not hit:
            raise ValueError(f"{self._what}: нет записи {name!r} (есть: {', '.join(self.names) or '—'})")
        return type(self)([g.edit(name, **fields) if g in hit else g for g in self.groups])

    def remove(self, name: str):
        """Новый набор без устройств name (имя или шаблон fnmatch, по всем группам)."""
        hit = [g for g in self.groups if g._hits(name)]
        if not hit:
            raise ValueError(f"{self._what}: нет записи {name!r}")
        return type(self)([g.remove(name) if g in hit else g for g in self.groups])

    def save(self, folder: str, energy_mev: Optional[float] = None) -> List[Tuple[str, str]]:
        """Каждая группа — файл типа <тип>.lte и манифест мест <тип>.csv в папке folder. energy_mev — энергия, при
        которой записать полюса ондулятора «жёсткий край» (энергия решётки). Возврат [(тип, манифест)…]."""
        out = []
        for g in self.groups:
            kw = {}
            if energy_mev is not None and getattr(g.type, "poles", 0) is None:
                kw["energy_mev"] = float(energy_mev)
            tp = g.type.to_lte(os.path.join(os.fspath(folder), _safe(g.type.name) + ".lte"), **kw)
            mp = g.save(os.path.join(os.fspath(folder), _safe(g.type.name) + ".csv"))
            out.append((tp, mp))
        return out

    def __repr__(self):
        from collections import Counter
        c = Counter(p["type"] for p in self.placements if p["on"])
        off = sum(1 for p in self.placements if not p["on"])
        return (f"{type(self).__name__}({self._what}: {len(self)} — " + (", ".join(f"{t} ×{n}" for t, n in c.items())
                or "нет") + (f"; снято {off}" if off else "") + f"; типы {', '.join(self.types) or '—'})")

    def _key(self):
        return (type(self).__name__, tuple(g._key() for g in self.groups))


class UndulatorGroup(_DeviceGroup):
    """Ондуляторы ОДНОГО типа: тип (объект UndulatorType) + места — список записей {name, at (адрес дрейфа-ориентира чистой
    решётки | start), offset (центр устройства в м от входа ориентира | "center" — середина дрейфа), gap (мм; None —
    опорный зазор типа), on}; устройство может заходить в соседние дрейфы того же пустого участка (Lattice.with_devices).
    Файлы читаются отдельно: тип — UndulatorType.from_lte(путь), места — UndulatorGroup.read_places(манифест CSV
    name;at;offset_m;gap_mm;on). Инструменты (новая группа): add(запись), remove(имя), edit(имя, gap_mm=…);
    save(манифест).

        cpmu = lt.UndulatorType.from_lte("workspace/lte/cpmu18.lte")
        cpmu_places = lt.UndulatorGroup.read_places("workspace/lte/placements_cpmu18.csv")
        cpmu_group = lt.UndulatorGroup(cpmu, cpmu_places)
        undulators = lt.UndulatorSet([cpmu_group])"""
    _keys, _what, _type_cls = _UND_KEYS, "ондуляторы", UndulatorType
    _read = staticmethod(_read_placements)
    _write = staticmethod(_write_placements)

    def _row(self, p) -> dict:
        r = _norm_row(p, _UND_KEYS, "ондулятор")
        for k in ("name", "at"):
            if not str(r.get(k, "")).strip():
                raise ValueError(f"ондулятор {r.get('name', '?')}: не задано {k}")
        off = _num_or_center(r.get("offset", "center"), r["name"])
        return dict(name=str(r["name"]).strip(), type=str(r["type"]).strip(), at=str(r["at"]).strip(),
                    offset="center" if off is None else off,
                    gap=None if r.get("gap") is None else float(r["gap"]), on=bool(r.get("on", True)))


class UndulatorSet(_DeviceSet):
    """Ондуляторы установки — список групп UndulatorGroup (группа = тип + места; типов сколько угодно, тип — одна
    группа; имена ондуляторов не повторяются во всём наборе). types / placements — по всем группам; group(тип);
    инструменты (новый набор): add(группа), edit(имя, gap_mm=… | on=False), remove(имя); save(папка) — тип и
    манифест каждой группы.

        undulators = lt.UndulatorSet([cpmu_group])
        undulators = undulators.add(ivu_group)               # ещё один тип"""
    _group_cls, _what = UndulatorGroup, "ондуляторы"


class CavityGroup(_DeviceGroup):
    """Резонаторы ОДНОГО типа: тип (объект CavityType: длина, частота, напряжение, kind — настоящий "sine" или
    идеальный "ideal" с delta, не действующие при этом kind аргументы хранятся) + места — список записей {name, at
    (адрес дрейфа-ориентира | start), offset (None — по умолчанию места | "center" | м от входа ориентира), volt (МВ;
    None — у типа), phase (° — свои параметры; None — доля общего ВЧ), on}. Файлы читаются отдельно: тип —
    CavityType.from_lte(путь), места — CavityGroup.read_places(манифест CSV name;at;offset_m;volt_mv;phase_deg;on).
    Инструменты (новая группа): add, remove, edit(имя, volt_mv=…); save(манифест)."""
    _keys, _what, _type_cls = _CAV_KEYS, "резонаторы", CavityType
    _read = staticmethod(_read_cavity_placements)
    _write = staticmethod(_write_cavity_placements)

    def _row(self, p) -> dict:
        r = _norm_row(p, _CAV_KEYS, "резонатор")
        if not str(r.get("name", "")).strip():
            raise ValueError(f"резонатор {r.get('name', '?')}: не задано name")
        at = r.get("at")
        return dict(name=str(r["name"]).strip(), type=str(r["type"]).strip(),
                    at="start" if at is None or str(at).strip() == "" else str(at).strip(),
                    offset=_num_or_center(r.get("offset"), r["name"]),
                    volt=None if r.get("volt") is None else float(r["volt"]),
                    phase=None if r.get("phase") is None else float(r["phase"]), on=bool(r.get("on", True)))


class CavitySet(_DeviceSet):
    """Резонаторы установки — ВСЁ о ВЧ: список групп CavityGroup (группа = тип + места). Инструменты (новый набор):
    add(группа), edit(имя | шаблон, поля) — настройки, on=False — снять; remove(имя); save(папка). mode — режим ВЧ
    {kind: None | "sine" | "ideal", delta}: нет включённых резонаторов — ВЧ нет; ядро — один режим на кольцо.

        rf_group = lt.CavityGroup(lt.CavityType("RF350", harmonic=1296, volt_mv=8.0), [dict(name="RF1", at="start")])
        cavities = lt.CavitySet([rf_group])"""
    _group_cls, _what = CavityGroup, "резонаторы"

    def __init__(self, groups=(), *legacy):
        super().__init__(groups, *legacy)
        cavity_mode(self.placements, self.types)        # один режим ВЧ на кольцо; идеальный — без V и φ

    @property
    def mode(self) -> dict:
        """Режим ВЧ по включённым резонаторам: {"kind": None | "sine" | "ideal", "delta": δ после идеального}."""
        k, d = cavity_mode(self.placements, self.types)
        return {"kind": k, "delta": d}


class DeviceGroup(_DeviceGroup):
    """Устройства ОДНОГО типа из произвольных элементов: тип (объект DeviceType) + места — список записей {name (имя экземпляра —
    начало адресов его элементов: L1.QX), at (адрес дрейфа-ориентира чистой решётки | start), offset (центр
    устройства в м от входа ориентира | "center" — середина дрейфа; по умолчанию center), field (начальный множитель
    поля изгибов этого экземпляра; None — у типа), on}; устройство может заходить в соседние дрейфы того же пустого
    участка (Lattice.with_devices). Файлы читаются отдельно: тип — DeviceType.from_lte(свой файл типа) или
    DeviceType(имя, участок), места — DeviceGroup.read_places(манифест CSV name;at;offset_m;[field;]on).
    Инструменты (новая группа): add(запись), remove(имя), edit(имя | шаблон, field=…, offset=…); save(манифест).

        lens = lt.DeviceType.from_lte("workspace/lte/lens_q.lte")
        lens_group = lt.DeviceGroup(lens, [dict(name="L1", at="SP05.DR_03.1", offset=0.2)])
        devices = lt.DeviceSet([lens_group])"""
    _keys, _what, _type_cls = _DEV_KEYS, "устройства", DeviceType
    _read = staticmethod(_read_device_placements)
    _write = staticmethod(_write_device_placements)

    def _row(self, p) -> dict:
        r = _norm_row(p, _DEV_KEYS, "устройство")
        for k in ("name", "at"):
            if not str(r.get(k, "")).strip():
                raise ValueError(f"устройство {r.get('name', '?')}: не задано {k}")
        off = _num_or_center(r.get("offset", "center"), r["name"])
        fld = r.get("field")
        return dict(name=str(r["name"]).strip(), type=str(r["type"]).strip(), at=str(r["at"]).strip(),
                    offset="center" if off is None else off,
                    field=None if fld is None else float(fld), on=bool(r.get("on", True)))


class DeviceSet(_DeviceSet):
    """Устройства установки из произвольных элементов — список групп DeviceGroup (группа = тип + места; типов сколько
    угодно). Инструменты (новый набор): add(группа), edit(имя | шаблон, поля) — on=False снять; remove(имя);
    save(папка)."""
    _group_cls, _what = DeviceGroup, "устройства"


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
        return cls(_read_screens(os.fspath(path)))

    def with_sources(self, mapping: dict) -> "ScreenSet":
        """Новый набор, где у экранов источник заменён по словарю {старое имя: новое} (чего нет в словаре —
        остаётся). Нужно при переходе установки с ондуляторов-классов на вставки: имена источников меняются
        (U01 → U01I), а имена экранов и их геометрия — нет."""
        import dataclasses
        m = {str(k): str(v) for k, v in dict(mapping).items()}
        return type(self)([dataclasses.replace(s, source=m[s.source]) if s.source in m else s for s in self.screens])

    def save(self, path: str, header: Optional[Sequence[str]] = None) -> str:
        """Манифест экранов (CSV «;»; читается ScreenSet.load); header — строки комментария в шапке файла."""
        return _write_screens(os.fspath(path), self.screens,
                              header=list(header) if header else ["фотонные экраны установки (ScreenSet)"])

    def __len__(self):
        return len(self.screens)

    def __iter__(self):
        return iter(self.screens)

    @property
    def names(self) -> List[str]:
        return [s.name for s in self.screens]

    def add(self, *screens) -> "ScreenSet":
        """Новый набор с добавленными экранами (lt.Screen; имена не повторяются); исходный не меняется."""
        if not screens:
            raise ValueError("экраны: add — хотя бы один lt.Screen")
        return ScreenSet(self.screens + list(screens))

    def remove(self, name: str) -> "ScreenSet":
        """Новый набор без экранов name (имя или шаблон fnmatch: "SCR_U05", "SCR_SP01_*"); исходный не меняется."""
        drop = [s.name for s in self.screens if fnmatch.fnmatchcase(s.name, str(name))]
        if not drop:
            raise ValueError(f"экраны: нет экрана {name!r}")
        return ScreenSet([s for s in self.screens if s.name not in drop])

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
    Вставка DeviceType — жёсткое тело (как ондулятор): селектор по имени экземпляра ("U06I"), типу устройства, шаблону
    имён ("U0*I"), виду "device" или «*» сдвигает и поворачивает её ЦЕЛИКОМ вокруг центра (середина входа и выхода
    по опорной орбите) в рамке входа; поверх — свои ошибки элементов вставки ПОШТУЧНО: адрес ("U06I.QX"), тип
    элемента в машине ("LENS_QX") или шаблон по ним ("U06I.*") — элемент сначала на своём месте во вставке, затем
    вставка целиком (field — множители перемножаются). Вид элемента ("quad", "dipole") и «*» внутрь вставок не
    заходят: вставка — одно целое (её полюса и линзы не разбрасываются допусками кольца).
    Резонаторы — по имени из манифеста (RF1), типу (RF350), шаблону или виду "cavity"; «*» их не задевает (шапка
    модуля: действуют dz, dyaw, dpitch, field). Разыгрываются на собранной решётке установки (realize) при
    Facility.ring. Геодезия: survey — точные значения по адресам (Errors.read_survey(путь) — таблица измерений;
    адрес резонатора — его имя); адрес и в survey, и в допусках — ValueError (что главнее — решает пользователь).
    save_survey — запись таблицы."""

    def __init__(self, tolerances: dict, seed: Optional[int] = None, cutoff: float = 2.5, note: str = "",
                 survey: Optional[dict] = None, disturbances: Optional[dict] = None):
        tolerances = dict(tolerances or {})
        if survey:
            both = sorted(set(survey) & set(tolerances))
            if both:
                raise ValueError(f"неточности: адреса {both} заданы и таблицей измерений (survey), и допусками")
            tolerances.update({str(a): dict(sp, exact=True) for a, sp in dict(survey).items()})
        self.disturbances = self._prepare_disturbances(disturbances)  # временные шумы и вибрации для доски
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

    @staticmethod
    def _prepare_disturbances(disturbances) -> dict:
        """Приводит disturbances к виду {адрес: {имя: сигнал}}."""
        from .board import signal_from_spec

        out = {}
        for address, slots in dict(disturbances or {}).items():
            out[str(address)] = {}
            for name, value in dict(slots or {}).items():
                if isinstance(value, dict) and "type" in value:
                    out[str(address)][str(name)] = signal_from_spec(value)
                else:
                    out[str(address)][str(name)] = value
        return out

    def attach(self, board):
        """Навешивает временные шумы и вибрации из Errors на доску."""
        for address, slots in self.disturbances.items():
            for name, signal in slots.items():
                board.disturb(address, signal, name=name)
        return board

    def replace(self, tolerances=None, seed=None, cutoff=None) -> "Errors":
        """Копия с другими допусками / зерном / обрезкой (другая машина ансамбля — replace(seed=…))."""
        return Errors(self.tolerances if tolerances is None else tolerances, self.seed if seed is None else seed,
                      self.cutoff if cutoff is None else cutoff, self.note, disturbances=self.disturbances)

    def __repr__(self):
        return f"Errors({len(self.tolerances)} селекторов: {', '.join(self.tolerances) or '—'}; seed {self.seed})"

    def _key(self):
        return ("Errors", sorted((k, sorted(v.items())) for k, v in self.tolerances.items()), self.seed, self.cutoff)

    # ---- файл
    def to_dict(self) -> dict:
        from .board import signal_spec

        d = {"format": ERR_FORMAT, "seed": self.seed, "cutoff": self.cutoff, "note": self.note,
             "tolerances": self.tolerances}
        if self.disturbances:
            d["disturbances"] = {
                address: {
                    name: signal_spec(signal, f"возмущение {address} [{name}]")
                    for name, signal in slots.items()
                }
                for address, slots in self.disturbances.items()
            }
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "Errors":
        if not str(d.get("format", "")).startswith("synchrotronsim.errors/"):
            raise ValueError("не неточности установки SynchrotronSim (format synchrotronsim.errors/…)")
        return cls(d["tolerances"], d.get("seed"), d.get("cutoff", 2.5), d.get("note", ""),
                   disturbances=d.get("disturbances"))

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
    def read_survey(cls, path: str, frame: Optional[str] = None) -> Dict[str, dict]:
        """Таблица измерений (геодезия) → точные значения по адресам {адрес: {dx…, [frame]}} — для
        Errors(допуски, seed, survey=…). CSV «;», десятичная запятая или точка, строки с «#» — комментарии; м и рад.
        Система — по заголовку:
          address;dX;dY;dZ;rX;rY;rZ[;field]           — global (система зала, шапка модуля);
          address;dx;dy;dz;dyaw;dpitch;droll[;field]  — local (номинальная рамка элемента).
        frame — необязательная проверка заголовка. Пустая ячейка — 0."""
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
            if fr == "global":
                spec["frame"] = "global"
            meas[a] = spec
        return meas

    def save_survey(self, path: str, frame: Optional[str] = None) -> str:
        """Таблица измерений (обратное read_survey): точные записи ("exact") системы frame — по строке на селектор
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

    def _resolve(self, addr: str, dev: str, kind: str, names: Sequence[str] = (), inner: bool = False,
                 skip: Optional[str] = None):
        """Спецификация элемента по уровням: адрес → тип → шаблон (длиннейший) → вид → «*». names — имена для
        шаблонов (адрес, тип; у ондулятора — имя и тип). «*» не задевает датчики, метки и резонаторы. inner —
        элемент вставки: только адрес, тип, шаблон (вид и «*» — у вставки целиком); skip — селектор, уже взятый
        вставкой целиком (шаблон, совпавший и с её именем, второй раз поштучно не действует). Возврат (селектор,
        спец) или (None, None)."""
        T = self.tolerances
        if addr in T:
            return addr, T[addr]
        if dev in T:
            return dev, T[dev]
        pats = [p for p in T if p not in ("*", "girder") and p != skip and any(ch in p for ch in "*?[")
                and any(fnmatch.fnmatchcase(n, p) for n in (addr, dev, *names))]
        if pats:
            p = sorted(pats, key=len)[-1]
            return p, T[p]
        if inner:
            return None, None
        if kind in T:
            return kind, T[kind]
        if "*" in T and kind not in ("monitor", "marker", "cavity"):
            return "*", T["*"]
        return None, None

    def realize(self, lattice: Lattice, lattice_id: int = 900, machine=None):
        """Розыгрыш на собранной решётке установки → MachineVariant (instance_id машины lattice.machine(), адреса —
        для чтения; поза — в номинальной рамке элемента, записи global уже переведены; резонаторы — .cavities по
        имени, в рамке резонатора); его apply(ring) кладёт ошибки в ядро. Селектор-адрес, которого нет, — ValueError."""
        return self._realize(lattice, lattice_id, machine)[0]

    def _realize(self, lattice: Lattice, lattice_id: int = 900, machine=None):
        """(MachineVariant, {ондулятор | вставка: поза устройства в его рамке (6) + field}, {адрес элемента вставки:
        его своя ошибка (6 + field) — до движения вставки целиком}) — realize и table."""
        import warnings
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
        cavs = list(getattr(M, "cavities", ()) or ())
        A_all = set(amap.values()) | {str(c.cavity_id) for c in cavs}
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
        devs: Dict[str, List[int]] = {}
        for j in range(len(E)):
            iid0 = str(M.instances.instance_id[E.members(j)][0])
            e = el_of[iid0]
            if e.group and e.group in unds:                         # полюс ондулятора — устройство целиком ниже
                poles.setdefault(e.group, []).append(j)
                continue
            if getattr(e, "_device", None) is not None:             # элемент вставки — ниже, со вставкой
                devs.setdefault(str(e._device), []).append(j)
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
        own_tab: Dict[str, List[float]] = {}
        frames = lattice.device_frames() if devs else {}
        for name, js in devs.items():                               # вставка — жёсткое тело + свои ошибки элементов
            fr = frames[name]
            sel_d, spec_d = self._resolve(name, fr["type"], "device")
            vd = self._value(spec_d, name) if spec_d else [0.0] * 7
            if sel_d:
                used.add(sel_d)
            if spec_d and spec_d.get("frame") == "global" and any(vd[:6]):
                vd[:6] = _global_to_local(vd[:6], fr["A"], fr["U"], fr["V"])
            if any(vd):
                dev[name] = vd
            own, fo, adrs = [], [], []
            for j in js:
                a = amap[str(M.instances.instance_id[E.members(j)][0])]
                sel, spec = self._resolve(a, str(E.device_type[j]), str(E.kind[j]), inner=True, skip=sel_d)
                v = self._value(spec, a) if spec else [0.0] * 7
                if spec and spec.get("frame") == "global" and any(v[:6]):
                    v[:6] = _global_to_local(v[:6], *mt.frame(float(E.yaw[j]), float(E.pitch[j]), float(E.roll[j])))
                if sel:
                    used.add(sel)
                if any(v):
                    own_tab[a] = [float(x) for x in v]
                p = v[:6]
                if j in gmove:
                    p = MachineVariant._compose(E, j, gmove[j], p)
                own.append(p)
                fo.append(v[6])
                adrs.append(a)
            if any(vd[:6]):
                el = _nominal_frames(E, js, mt)
                tot = _rigid_compose(el, np.asarray(own, float)[:, :, None], np.asarray(vd[:6], float)[:, None],
                                     fr["C"], fr["A"], fr["U"], fr["V"])[:, :, 0]
            else:
                tot = own
            for j, p, f, a in zip(js, tot, fo, adrs):
                put(j, [float(x) for x in p], vd[6] + f + vd[6] * f, a)
        # резонаторы: по имени из манифеста (cavity_id машины), тип — из описи решётки или note «type=…»
        ctype = {str(c["name"]): str(c["type"]) for c in getattr(lattice, "cavities", []) or [] if c.get("type")}
        cerr, inert = {}, []
        for c in cavs:
            name = str(c.cavity_id)
            sel, spec = self._resolve(name, ctype.get(name) or _note_type(getattr(c, "note", "")), "cavity")
            if not spec:
                continue
            v = self._value(spec, name)
            if getattr(c, "crab_deg", None) is not None:            # краб: поза вне модели — не цель неточностей
                if sel == name and any(v):
                    raise ValueError(f"неточности {name}: краб-резонатор — неточности резонатора только у ускоряющих "
                                     f"(sine/ideal)")
                continue
            used.add(sel)
            if spec.get("frame") == "global" and any(v[:6]):        # зал → рамка резонатора (точка, нормаль)
                v[:6] = _global_to_local(v[:6], *_cavity_frame(c))
            if any(v):
                cerr[name] = [float(x) for x in v]
                if v[0] or v[1] or v[5]:
                    inert.append(name)
        if inert:
            warnings.warn(f"неточности резонаторов {', '.join(inert)}: dx, dy, droll у тонкого резонатора не действуют "
                          f"(поле поперёк однородно, ВЧ-фокусировка не учтена) — хранятся и видны в table(), в ядро "
                          f"идут dz, dyaw, dpitch, field", stacklevel=2)
        for sel in self.tolerances:
            if sel not in used and sel not in ("girder", "*") and not (sel in unds):
                warnings.warn(f"неточности: селектор {sel!r} не задел ни одного элемента решётки {lattice.name}",
                              stacklevel=2)
        meta = {"tolerances": self.tolerances, "cutoff": self.cutoff, "source": "facility.Errors"}
        return MachineVariant(int(M.lattice_id), self.seed, ids, np.asarray(pose, float).reshape(-1, 6),
                              np.asarray(fld, float), note=self.note, meta=meta, addresses=adr,
                              cavities=cerr or None), dev, own_tab

    def table(self, lattice: Lattice, lattice_id: int = 900) -> Dict[str, dict]:
        """Разыгранные значения по адресам (первая обмотка магнита; ондулятор и вставка — по имени, поза центра,
        field; элемент вставки — его своя ошибка, до движения вставки целиком; резонатор — по имени, в его рамке, и
        dx, dy, droll тоже — хранятся, хоть и не действуют): {адрес: {dx…field}} только ненулевые, в рамке элемента
        (записи global — переведённые)."""
        v, dev, own = self._realize(lattice, lattice_id)
        unds = getattr(lattice, "undulators", []) or []
        names = {u["name"] for u in unds}
        amap = lattice.instance_addresses()
        ks = [k for k, e in enumerate(lattice.elements) if e.kind not in ("drift", "cavity", "srot")]
        pole = {amap[str(i)] for i, k in enumerate(ks, 1)
                if lattice.elements[k].group in names or getattr(lattice.elements[k], "_device", None) is not None}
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
        for d0 in getattr(lattice, "devices", []) or []:            # вставка: целиком (по имени) и свои элементов
            d = {k: float(x) for k, x in zip(_ERR_KEYS, dev.get(str(d0["name"]), ())) if x}
            if d:
                out[str(d0["name"])] = d
        for a, vals in own.items():
            d = {k: float(x) for k, x in zip(_ERR_KEYS, vals) if x}
            if d:
                out[a] = d
        for name, vals in (v.cavities or {}).items():               # резонаторы — по имени
            d = {k: float(x) for k, x in zip(_ERR_KEYS, vals) if x}
            if d:
                out[name] = d
        return out


def _note_type(note) -> str:
    """Тип резонатора из note таблицы rf_cavities («type=RF350;L=0.5» — CavitySet); иначе ""."""
    for part in str(note or "").split(";"):
        k, _, val = part.partition("=")
        if k.strip() == "type" and val.strip():
            return val.strip()
    return ""


def _cavity_frame(c):
    """Тройка (A, U, V) резонатора — как у плоскости ядра (makePlane): A — нормаль rf_cavities, U = (−A_y, A_x, 0)
    нормированная (горизонтальная поперечная, +x ядра), V = A × U."""
    a = np.asarray(c.normal, float)
    a = a / np.linalg.norm(a)
    u = np.array([-a[1], a[0], 0.0])
    nu = float(np.linalg.norm(u))
    u = u / nu if nu > 1e-9 else np.array([0.0, 1.0, 0.0])
    return a, u, np.cross(a, u)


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


def _rot_v(vec, axis, ang):
    """Поворот векторов vec вокруг единичных осей axis на углы ang (Родригес по массивам: (T, 3), (T, 3), (T,))."""
    c, s = np.cos(ang)[:, None], np.sin(ang)[:, None]
    return vec * c + np.cross(axis, vec) * s + axis * np.sum(axis * vec, axis=1)[:, None] * (1.0 - c)


def _turn(a, u, v, yaw, pitch, roll):
    """Тройка (a, u, v) (каждый (T, 3)) после рыскания вокруг v, тангажа вокруг u, крена вокруг оси — каждый по уже
    повёрнутым осям (порядок MachineVariant, mt.frame)."""
    a, u = _rot_v(a, v, yaw), _rot_v(u, v, yaw)
    a, v = _rot_v(a, u, pitch), _rot_v(v, u, pitch)
    u, v = _rot_v(u, a, roll), _rot_v(v, a, roll)
    return a, u, v


def _angles_v(a, u):
    """(yaw, pitch, roll) по массивам тройки (ось a, поперечная u; (T, 3)) — как errors._angles_from_frame."""
    yaw = np.arctan2(a[:, 1], a[:, 0])
    pitch = -np.arcsin(np.clip(a[:, 2], -1.0, 1.0))
    cy, sy, cp, sp = np.cos(yaw), np.sin(yaw), np.cos(pitch), np.sin(pitch)
    uu = -u[:, 0] * sy + u[:, 1] * cy                               # u·u2, u2 = (−sin y, cos y, 0)
    uv = u[:, 0] * cy * sp + u[:, 1] * sy * sp + u[:, 2] * cp       # u·v2, v2 = (cos y sin p, sin y sin p, cos p)
    return yaw, pitch, np.arctan2(uv, uu)


def _nominal_frames(E, js, mt):
    """[(центр, ось, u, v)] номинальных рамок элементов ядра js (как mt.frame углов установки)."""
    out = []
    for j in js:
        a, u, v = (np.asarray(x, float) for x in mt.frame(float(E.yaw[j]), float(E.pitch[j]), float(E.roll[j])))
        out.append((np.array([float(E.x[j]), float(E.y[j]), float(E.z[j])]), a, u, v))
    return out


def _rigid_compose(el, own, dev, C, A, U, V):
    """Позы элементов (в их номинальных рамках, как команды ядра DX…DROLL) после ЖЁСТКОГО движения устройства поверх
    своих поз: el — [(центр, ось, u, v)] номинальных рамок элементов; own — (n, 6, T) свои позы (dx, dy, dz, dyaw,
    dpitch, droll в номинальной рамке элемента); dev — (6, T) поза устройства в его рамке (A, U, V) вокруг центра C
    (сдвиг dx·U + dy·V + dz·A, поворот рыскание вокруг V → тангаж вокруг U → крен вокруг оси, по повёрнутым осям).
    Элемент сначала на своём месте в устройстве, затем устройство целиком. Возврат (n, 6, T); T — обороты (вибрация
    устройства на доске) или 1 (неточность)."""
    own = np.asarray(own, float)
    dev = np.asarray(dev, float)
    T = dev.shape[1]
    C, A, U, V = (np.asarray(x, float) for x in (C, A, U, V))
    Bd = np.vstack([A, U, V])
    A1, U1, V1 = _turn(np.tile(A, (T, 1)), np.tile(U, (T, 1)), np.tile(V, (T, 1)), dev[3], dev[4], dev[5])
    d = dev[0][:, None] * U + dev[1][:, None] * V + dev[2][:, None] * A

    def R(w):                                                        # w (T, 3) в рамке устройства → повёрнутая рамка
        k = w @ Bd.T
        return k[:, 0:1] * A1 + k[:, 1:2] * U1 + k[:, 2:3] * V1

    out = np.empty((len(el), 6, T))
    for i, (c0, a0, u0, v0) in enumerate(el):
        o = np.broadcast_to(own[i], (6, T))
        ce = c0 + o[0][:, None] * u0 + o[1][:, None] * v0 + o[2][:, None] * a0
        ae, ue, _ = _turn(np.tile(a0, (T, 1)), np.tile(u0, (T, 1)), np.tile(v0, (T, 1)), o[3], o[4], o[5])
        c1 = C + d + R(ce - C)
        dv = c1 - c0
        B0 = np.vstack([a0, u0, v0])
        out[i, 0], out[i, 1], out[i, 2] = dv @ u0, dv @ v0, dv @ a0
        out[i, 3], out[i, 4], out[i, 5] = _angles_v(R(ae) @ B0.T, R(ue) @ B0.T)
    return out


def _set_from_toc(set_cls, rec, at):
    """Набор устройств из паспорта: список групп [{type, placements}] или прежний вид {placements, types} (общий
    манифест с колонкой type — делится на группы по типам)."""
    G = set_cls._group_cls
    T = G._type_cls
    if isinstance(rec, list):                              # чтение — явно: тип из своего файла, места из манифеста
        return set_cls([G(T.from_lte(at(g["type"])), G.read_places(at(g["placements"]))) for g in rec])
    types = {}
    for tp in rec["types"]:
        t = T.from_lte(at(tp))
        types[t.name] = t
    rows = G.read_places(at(rec["placements"]))
    return set_cls([G(t, [r for r in rows if r.get("type") == name]) for name, t in types.items()])


# ================================================================================================ модель расчёта
MODEL_FORMAT = "synchrotronsim.model/1"
_MODEL_FIELDS = ("nsl", "order", "slices", "radiation", "seed", "edge_order", "apertures")
_MODEL_RF_HINT = ("ВЧ — свойство резонаторов установки, а не модели расчёта: CavityType(kind='sine' | 'ideal', "
                  "delta=…) в CavitySet; без ВЧ — установка без резонаторов (facility.replace(cavities=None)) или "
                  "cavities.edit('*', on=False)")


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
                   полюса; устройство DeviceType — по имени экземпляра, L1: все его элементы), тип (QF1A), шаблон fnmatch по адресам и типам (Q*, SP05.*), вид (quad, dipole, dq, sext,
                   oct, kicker, …). Приоритет — адрес → тип → шаблон (длиннейший) → вид, как у Errors; остальным — nsl.
                   Решётку не правит: тип — срезы ядра по типу (nsl_dev), адрес/шаблон/вид — срезы отдельных
                   элементов кольца (CppRing nsl_el). Адреса (ключ с «.» без шаблона), которого нет, — ValueError;
                   тип/вид/шаблон, не задевший ни одного элемента, — предупреждение (модель годится и для другой
                   установки);
      radiation  — излучение: off | mean | quantum;
      seed       — зерно квантового шума (None — зерно ядра по умолчанию);
      edge_order — грани изгибов: 1 (линза, как elegant) | 2 (+ TRANSPORT 2-го порядка);
      apertures  — учитывать камеры установки (потери частиц на стенках): True | False.
    Не модель: геометрия камер, резонаторы (место, тип, V, φ, настоящий или идеальный — CavitySet), ондуляторы,
    неточности — установка (Facility); импульсные кикеры (kickers), модуляция ВЧ (rf_mod) — опыт (аргументы
    Facility.ring). Прежние поля rf/rf_delta (до 2026-12-05) — TypeError с подсказкой.
    replace(**поля) — другая модель; save(json) / Model.load(json)."""
    __slots__ = _MODEL_FIELDS

    def __init__(self, nsl: int = 40, order: int = 4, slices: Optional[dict] = None, radiation: str = "off",
                 seed: Optional[int] = None, edge_order: int = 1, apertures: bool = True, **legacy):
        from .modes import RADIATION
        if legacy:
            if set(legacy) & {"rf", "rf_delta"}:
                raise TypeError(f"Model: {_MODEL_RF_HINT}")
            raise TypeError(f"Model: неизвестные поля {sorted(legacy)}; есть {list(_MODEL_FIELDS)}")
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
        put = lambda k, v: object.__setattr__(self, k, v)
        put("nsl", _pos_int(nsl, "nsl"))
        put("order", _pos_int(order, "order", (2, 4, 6)))
        put("slices", sl)
        put("radiation", rad)
        put("seed", None if seed is None else int(seed))
        put("edge_order", _pos_int(edge_order, "edge_order", (1, 2)))
        put("apertures", bool(apertures))

    def __setattr__(self, k, v):
        raise AttributeError("Model неизменяема — Model.replace(**поля)")

    def __getattribute__(self, k):
        v = object.__getattribute__(self, k)
        return dict(v) if k == "slices" else v                      # копия: правка не трогает модель

    def to_dict(self) -> dict:
        return {k: getattr(self, k) for k in _MODEL_FIELDS}

    def replace(self, **fields) -> "Model":
        """Новая модель с заменёнными полями (nsl, order, slices, radiation, seed, edge_order, apertures)."""
        if set(fields) & {"rf", "rf_delta"}:
            raise TypeError(f"Model.replace: {_MODEL_RF_HINT}")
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
                f"seed={self.seed}, edge_order={self.edge_order}, apertures={self.apertures})")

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
        if "rf" in d or "rf_delta" in d:                            # файл до 2026-12-05: настоящий ВЧ — как теперь
            rf_old, d_old = str(d.pop("rf", "sine")), float(d.pop("rf_delta", 0.0) or 0.0)
            if rf_old != "sine" or d_old != 0.0:
                raise ValueError(f"{path}: модель ВЧ {rf_old!r} (rf_delta = {d_old:g}) в файле модели — {_MODEL_RF_HINT}")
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
            inst = getattr(el_of.get(iids[0]), "_device", None)
            if hit is None and inst is not None and inst in S:   # экземпляр устройства DeviceType — все его элементы
                hit = inst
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


# ================================================================================================ плоскость старта
START_SIDES = ("entry", "exit")


class StartPlane:
    """Плоскость старта пучка — s = 0 кольца установки (там пучок задаётся, там конец оборота и пооборотные
    координаты). Неизменяемый объект; место — по ЧИСТОЙ решётке установки:
      at="start"  — начало чистой решётки (s = 0 исходника) + offset (м по ходу пучка);
      at=адрес    — элемент чистой решётки (SP05.QF1A, SP05.BPM.3, дрейф SP02.DR_01.1, QF1A[12]): side="entry" (по
                    умолчанию) — его ВХОД, side="exit" — выход; + offset (м по ходу пучка, может быть
                    отрицательным); у дрейфа offset="center" — его середина;
      устаревшее: at="S05" — номер промежутка Lattice.straights(min_length): вход + offset или "center".
    Плоскость — только в пустом месте: внутри дрейфа (он режется на два) или на границе элементов; внутри магнита,
    полюсов ондулятора или резонатора ненулевой длины — ValueError. На границе, где стоят элементы нулевой длины
    (BPM, тонкий резонатор), адрес выбирает сторону сам (entry — перед элементом, exit — после), а s-место
    (start/промежуток + offset) ставит плоскость ПЕРЕД ними (они — в начале оборота).
    Facility(…, start=StartPlane(…)): собранная решётка — то же кольцо, начатое в плоскости (циклический сдвиг);
    адреса, имена ячеек, опоры, экраны, места устройств и неточности сохраняют смысл (адреса не меняются); тюны, εx,
    U0 — те же; s = 0 — плоскость, и плоскость наблюдения ядра — ровно в ней. Места устройств (S01…, at="start"
    резонатора) — по ЧИСТОЙ решётке: резонатор at="start" стоит в s = 0 исходника, где бы ни был старт.
    start=None (по умолчанию) — прежнее кольцо: элементы как в решётке, плоскость ядра — середина замыкающего
    промежутка (у решётки, начатой и законченной равными дрейфами, как СИЛА, это s = 0)."""
    __slots__ = ("at", "offset", "side")

    def __init__(self, at: str = "start", offset=0.0, side: str = "entry"):
        a = "start" if at is None or str(at).strip() == "" else str(at).strip()
        if isinstance(offset, str):
            if offset.strip().lower() not in ("center", "центр"):
                raise ValueError(f"StartPlane: offset {offset!r} — число (м) или 'center' (середина дрейфа)")
            off = "center"
        else:
            if isinstance(offset, bool) or not math.isfinite(float(offset)):
                raise ValueError(f"StartPlane: offset — конечное число (м), а не {offset!r}")
            off = float(offset)
        sd = str(side).strip().lower()
        if sd not in START_SIDES:
            raise ValueError(f"StartPlane: side — entry (вход элемента) | exit (выход), а не {side!r}")
        if a.lower() == "start":
            a = "start"
        put = lambda k, v: object.__setattr__(self, k, v)
        put("at", a)
        put("offset", off)
        put("side", sd)

    def __setattr__(self, k, v):
        raise AttributeError("StartPlane неизменяема — создайте новую")

    def to_dict(self) -> dict:
        return {"at": self.at, "offset": self.offset, "side": self.side}

    @classmethod
    def from_dict(cls, d) -> "StartPlane":
        if isinstance(d, StartPlane):
            return d
        if isinstance(d, str):
            return cls(d)
        return cls(d.get("at", "start"), d.get("offset", 0.0), d.get("side", "entry"))

    def _key(self):
        return ("StartPlane", self.at, self.offset, self.side)

    def __eq__(self, other):
        return isinstance(other, StartPlane) and self._key() == other._key()

    def __hash__(self):
        return hash(self._key())

    def __reduce__(self):
        return (StartPlane, (self.at, self.offset, self.side))

    def __repr__(self):
        bits = [repr(self.at)]
        if self.offset != 0.0:
            bits.append(f"offset={self.offset!r}")
        if self.side != "entry":
            bits.append(f"side={self.side!r}")
        return "StartPlane(" + ", ".join(bits) + ")"

    def locate(self, clean: Lattice, built: Optional[Lattice] = None, min_length: float = 1.0):
        """Где плоскость: (k, u, s) — индекс элемента собранной решётки built (None — сама clean), сдвиг u за его
        входом (u > 0 — внутри дрейфа) и s плоскости по чистой решётке, м. Место — по чистой решётке clean."""
        b = clean if built is None else built
        C = float(clean.length)
        tol = 1e-12 * max(1.0, C)
        els = b.elements
        s_b, acc = [], 0.0                                 # s входов элементов собранной решётки
        for e in els:
            s_b.append(acc)
            acc += e.L
        span = {}                                          # ондулятор — от входа первого полюса до выхода последнего
        for i, e in enumerate(els):                        # (дрейфы между полюсами — тоже внутри устройства)
            if e.group:
                a0 = span.get(e.group, (s_b[i], None))[0]
                span[e.group] = (a0, s_b[i] + e.L)

        def free(k, s):                                    # плоскость у входа элемента k: не внутри устройства
            for g, (a0, a1) in span.items():
                if a0 + tol < s < a1 - tol:
                    raise ValueError(f"StartPlane {self!r}: s = {s:.6f} м — внутри ондулятора {g} ({a0:.6f}…"
                                     f"{a1:.6f} м); плоскость — только в пустом месте (дрейф или граница элементов)")
            return k
        if self.at == "start":
            if self.offset == "center":
                raise ValueError("StartPlane('start'): offset='center' — только у дрейфа (адрес дрейфа)")
            s = float(self.offset)
        else:
            st = {d["id"]: d for d in clean.straights(min_length)}
            if self.at in st:
                d = st[self.at]
                off = d["length"] / 2.0 if self.offset == "center" else float(self.offset)
                s = float(d["s_start"]) + off
            else:
                try:
                    ks = clean.find(self.at)
                except ValueError:
                    raise ValueError(f"StartPlane: {self.at!r} — в чистой решётке нет элемента с таким адресом "
                                     f"(Lattice.addresses(); пустые участки — Lattice.straights()); start — "
                                     f"начало решётки") from None
                if len(ks) != 1:
                    raise ValueError(f"StartPlane: {self.at!r} — {len(ks)} элементов; нужен один (SP05.QF1A, "
                                     f"SP05.BPM.3, QF1A[12])")
                kc = ks[0]
                e = clean.elements[kc]
                s_in = float(sum(x.L for x in clean.elements[:kc]))
                if self.offset == "center":
                    if e.kind != "drift":
                        raise ValueError(f"StartPlane({self.at!r}): offset='center' — только у дрейфа, а это "
                                         f"{e.kind}; у магнита — side='entry'|'exit' и offset в метрах")
                    s = s_in + float(e.L) / 2.0
                else:
                    s = s_in + (float(e.L) if self.side == "exit" else 0.0) + float(self.offset)
                if self.offset == 0.0:                     # по адресу: сторона у элементов нулевой длины — его
                    A_b = b.addresses()                    # (дрейф собранной решётки — если адрес на том же месте:
                    if self.at in A_b:                     # устройства перенумеровывают дрейфы вне ячеек)
                        kb = A_b.index(self.at)
                        if abs(s_b[kb] - s_in) <= tol:
                            if self.side == "exit":
                                kb += 1
                            s = s % C if C > 0 else s
                            return free(kb % len(els), s), 0.0, s
        if C > 0:
            s = s % C
            if C - s <= tol:
                s = 0.0
        k = next((i for i, x in enumerate(s_b) if x >= s - tol), len(els))
        if k < len(els) and abs(s_b[k] - s) <= tol:
            return free(k, s), 0.0, s
        j = k - 1
        e = els[j]
        u = s - s_b[j]
        if e.kind == "drift" and 0.0 < u < e.L:
            return free(j, s), u, s
        what = (f"ондулятора {e.group}" if e.group else f"резонатора {getattr(e, '_cav_id', None) or e.name}"
                if e.kind == "cavity" else f"элемента {b.address(j)} ({e.kind})")
        raise ValueError(f"StartPlane {self!r}: s = {s:.6f} м — внутри {what} ({s_b[j]:.6f}…{s_b[j] + e.L:.6f} м); "
                         f"плоскость — только в пустом месте (дрейф или граница элементов)")


# ================================================================================================ датчики
def bpm_reading(center, pose):
    """Показание датчика положения: центр пучка в ОПОРНОЙ рамке у номинального места датчика → в его СОБСТВЕННОЙ
    рамке. center — (6,) или (…, 6): x, px, y, py, t, δ ядра (px, py — канонические, t — путь, м); pose — (dx, dy,
    dz, dyaw, dpitch, droll) датчика в номинальной рамке (неточности установки: Facility.monitor_poses()). Геометрия
    точная: прямая пучка (наклон p/|p|) пересекает плоскость датчика (сдвинута на (dx, dy, dz), повернута: рыскание
    вокруг V, тангаж вокруг U — положительный опускает ось, крен вокруг оси — порядок MachineVariant); в его рамке:
    x, y — точка пересечения, px, py — проекции импульса на оси датчика, t — плюс путь до плоскости, δ — та же.
    Это ровно то, что ядро пишет в строку сдвинутого датчика (track_elements / track_bpm): строка элемента — в ЕГО
    рамке. Поэтому функция — для центра в опорной рамке (датчики без своих ошибок в ядре, моменты по опорной
    рамке); к строке ядра с уже сдвинутым датчиком её второй раз не применять. Для центроида пучка: преобразование
    нелинейно лишь во втором порядке (px·dz, углы²) — показание по среднему = среднее показаний с точностью этих
    членов."""
    import errors as er
    c = np.asarray(center, float)
    shape = c.shape
    if shape[-1] != 6:
        raise ValueError(f"bpm_reading: center — 6 координат (x, px, y, py, t, δ), а не форма {shape}")
    z = c.reshape(-1, 6)
    dx, dy, dz, dyaw, dpitch, droll = (float(v) for v in np.asarray(pose, float).reshape(6))
    A = np.array([0.0, 0.0, 1.0])                                   # локальные оси: x — U, y — V, s — A
    U = np.array([1.0, 0.0, 0.0])
    V = np.array([0.0, 1.0, 0.0])
    A1, U1, V1 = A, U, V
    if dyaw:
        A1, U1 = er._rotate(A1, V1, dyaw), er._rotate(U1, V1, dyaw)
    if dpitch:
        A1, V1 = er._rotate(A1, U1, dpitch), er._rotate(V1, U1, dpitch)
    if droll:
        U1, V1 = er._rotate(U1, A1, droll), er._rotate(V1, A1, droll)
    Cs = dx * U + dy * V + dz * A
    x, px, y, py, t, d = (z[:, i] for i in range(6))
    p = 1.0 + d
    pz = np.sqrt(p * p - px * px - py * py)
    P = np.column_stack([x, y, np.zeros_like(x)])
    D = np.column_stack([px, py, pz]) / p[:, None]                  # единичное направление
    L = ((Cs - P) @ A1) / (D @ A1)                                  # путь до плоскости датчика
    Q = P + L[:, None] * D - Cs
    out = np.column_stack([Q @ U1, p * (D @ U1), Q @ V1, p * (D @ V1), t + L, d])
    return out.reshape(shape)


# ================================================================================================ установка
class Facility:
    """Установка: чистая решётка (Lattice) + UndulatorSet + CavitySet + ScreenSet + Errors + StartPlane (плоскость
    старта, s = 0 кольца) (все, кроме решётки, необязательны) и имя. build() — решётка с
    устройствами и экранами (со start — начатая в плоскости старта), machine() — её Machine, ring() — кольцо ядра
    для трекинга (единственный рекомендуемый путь «установка → кольцо»), replace() — другой вариант, save/load —
    паспорт установки набором файлов, monitor_poses() — позы датчиков из неточностей (показание — bpm_reading)."""

    def __init__(self, lattice: Lattice, undulators: Optional[UndulatorSet] = None,
                 cavities: Optional[CavitySet] = None, screens: Optional[ScreenSet] = None,
                 errors: Optional[Errors] = None, name: str = "", min_length: float = 1.0,
                 start: Optional[StartPlane] = None, devices: Optional["DeviceSet"] = None, **legacy):
        if "drives" in legacy:
            raise TypeError("Facility: приводов у установки больше нет (2026-12-07) — симулятор считает то, что дала "
                            "доска; модель источника — у актёра: lt.SupplyModel(slew=…, lag_tau=…), её отклик — "
                            "уставка доски board.request(адрес, ps.command(значение, t))")
        if legacy:
            raise TypeError(f"Facility: неизвестные части {sorted(legacy)}")
        for v, cls, what in ((lattice, Lattice, "lattice"), (undulators, UndulatorSet, "undulators"),
                             (cavities, CavitySet, "cavities"), (screens, ScreenSet, "screens"),
                             (devices, DeviceSet, "devices"),
                             (errors, Errors, "errors"), (start, StartPlane, "start")):
            if v is not None and not isinstance(v, cls):
                hint = {"lattice": "Lattice.load(путь)", "undulators": "UndulatorSet([UndulatorGroup(тип, места)])",
                        "cavities": "CavitySet([CavityGroup(тип, места)])", "screens": "ScreenSet.load(csv)",
                        "devices": "DeviceSet([DeviceGroup(тип, места)])",
                        "errors": "Errors(допуски, seed)", "start": "StartPlane('SP05.DR_01.1', offset='center')"}[what]
                raise TypeError(f"Facility: {what} — {cls.__name__} ({hint}), а не {type(v).__name__}")
        if lattice is None:
            raise TypeError("Facility: нужна решётка (Lattice.load(путь))")
        self.lattice, self.undulators, self.cavities = lattice, undulators, cavities
        self.devices = devices
        self.screens, self.errors = screens, errors
        self.start = start
        self.name = str(name or lattice.name)
        self.min_length = float(min_length)
        self._cache = {}

    def replace(self, **parts) -> "Facility":
        """Новая установка с заменёнными частями (lattice, undulators, cavities, devices, screens, errors, start,
        name, min_length); None — убрать часть. Исходная не меняется."""
        cur = dict(lattice=self.lattice, undulators=self.undulators, cavities=self.cavities, screens=self.screens,
                   errors=self.errors, start=self.start, name=self.name,
                   min_length=self.min_length, devices=self.devices)
        bad = sorted(set(parts) - set(cur))
        if bad:
            raise TypeError(f"Facility.replace: нет частей {bad}; есть {sorted(cur)}")
        cur.update(parts)
        return Facility(**cur)

    def _key(self):
        k = (self.lattice._signature(), self.min_length,
             *(p._key() if p is not None else None for p in (self.undulators, self.cavities, self.screens)))
        if self.devices is not None:                                # без устройств — ключ прежний
            k = k + (self.devices._key(),)
        return k if self.start is None else k + (self.start._key(),)    # без старта — ключ прежний

    def build(self) -> Lattice:
        """Решётка установки: устройства на местах по чистой решётке (Lattice.with_devices одним вызовом) +
        экраны; со start — то же кольцо, начатое в плоскости старта (StartPlane: циклический сдвиг, адреса прежние;
        .start_s — s плоскости по чистой решётке, м). Кэш по содержимому частей; результат не править на месте —
        правьте части и replace()."""
        k = self._key()
        if self._cache.get("key") != k:
            types = []
            if self.undulators is not None:
                types += list(self.undulators.types.values())
            if self.cavities is not None:
                types += list(self.cavities.types.values())
            if self.devices is not None:
                types += list(self.devices.types.values())
            lat = self.lattice.with_devices(
                undulators=self.undulators.active() if self.undulators is not None else None,
                cavities=self.cavities.active() if self.cavities is not None else None,
                devices=self.devices.active() if self.devices is not None else None,
                types=types, min_length=self.min_length)
            if self.screens is not None and len(self.screens):
                lat.add_screens(list(self.screens.screens))
            if self.start is not None:                              # плоскость — по чистой решётке
                kk, u, s = self.start.locate(self.lattice, lat, self.min_length)
                lat = lat._with_start(kk, u)
                lat.start_s = s
            self._cache = {"key": k, "lattice": lat}
        return self._cache["lattice"]

    def monitor_poses(self, lattice_id: int = 900) -> Dict[str, np.ndarray]:
        """Позы датчиков положения (kind monitor) из неточностей установки: {адрес: (dx, dy, dz, dyaw, dpitch,
        droll)} в номинальной рамке датчика (опора + свой сдвиг — как ложится в ядро); без неточностей — нули.
        Задаются в Errors видом "monitor" (СКО с зерном) или адресом "SP05.BPM.3" (exact); «*» датчики не задевает.
        Показание по центру пучка в опорной рамке — bpm_reading(center, pose)."""
        lat = self.build()
        A = lat.addresses()
        out = {A[k]: np.zeros(6) for k, e in enumerate(lat.elements) if e.kind == "monitor"}
        v = self.variant(lattice_id)
        if v is not None:
            seen = set()
            for a, p in zip(v.addresses, v.pose):
                if a in out and a not in seen:                       # обмотки одного места — одна поза
                    out[a] = np.asarray(p, float).copy()
                    seen.add(a)
        return out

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
    @property
    def rf_mode(self) -> dict:
        """Режим ВЧ установки по её резонаторам: {"kind": None | "sine" | "ideal", "delta": δ после идеального}."""
        return self.cavities.mode if self.cavities is not None else {"kind": None, "delta": 0.0}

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
        M = self.machine(lattice_id)
        own_only = not lat.rf and any(c.own and c.crab_deg is None for c in M.cavities)
        if not lat.rf and not own_only:
            raise ValueError(f"{self.name}: у установки нет резонаторов — задайте CavitySet")
        V, h = (0.0, None) if own_only else (float(lat.rf[0]), float(lat.rf[1]))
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
        if own_only:                                               # все резонаторы со своими V, φ: общего ВЧ нет
            return dict(volt_mv=0.0, harmonic=None, phase_deg=None, U0=U0, eta=eta, alphac=float(rad["alphac"]),
                        rad=dict(rad))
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
        if given and rf is not None:
            raise TypeError("Facility.ring: ВЧ — резонаторы установки (CavitySet: тип, V, φ, on), рабочие значения во "
                            "время опыта — доска (rf.volt, rf.<резонатор>.volt); аргумент rf — только у устаревшего "
                            "вызова без модели")
        if given and (self.lattice.rf or any(e.kind == "cavity" for e in self.lattice.elements)):
            raise ValueError(f"{self.name}: ВЧ в самой решётке (паспорт Lattice.rf или резонаторы из .lte) — у установки "
                             f"резонаторы задаются только CavitySet (иначе ВЧ задан дважды); уберите ВЧ из решётки")
        lat = self.build()
        M = self.machine(lattice_id)
        if given:
            mode = self.rf_mode
            if mode["kind"] is None:                                # нет включённых резонаторов — ВЧ нет
                rf = False
            elif mode["kind"] == "ideal":                           # идеальный ВЧ: на резонаторах δ ← delta
                rf = dict(volt_mv=0.0, harmonic=1.0, phase_deg=0.0, ideal_delta=float(mode["delta"]))
            elif not lat.rf:                                        # только резонаторы со своими V, φ, h
                h_own = next(float(c.harmonic) for c in M.cavities if c.own and c.harmonic)
                rf = dict(volt_mv=0.0, harmonic=h_own, phase_deg=0.0)
            else:
                rf = True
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
        if getattr(lat, "devices", None):                  # начальные множители поля изгибов устройств (BSCALE)
            lat.set_device_fields(ring)
            # Опись вставок на самом кольце: {экземпляр: [строки изгибов]}. Нужна движку отклика
            # (ручка device.<экземпляр>.field): в машине имён экземпляров нет, а js кольца — есть.
            try:
                ring.device_bends = lat.device_bends()
            except Exception:
                pass
        return ring

    # ---- паспорт установки
    def save(self, folder: str, models: Optional[Dict[str, Model]] = None, beams: Optional[dict] = None) -> str:
        """Паспорт установки в папку: lattice.ssmachine (чистая решётка; загруженная из документа и не менявшаяся —
        тот же документ), undulators/placements.csv + типы <имя>.lte, cavities/cavities.csv + типы, screens.csv,
        errors.json (допуски, зерно и разыгранные значения по адресам), плоскость старта
        (start — в оглавлении) и оглавление facility.json. models — модели расчёта, с которыми считали
        ({имя: Model}): models/<имя>.json; beams — описания пучков ({имя: Beam}): beams/<имя>.json (частицы —
        отдельно, Beam.save_particles); ссылки — в оглавлении (установка их не хранит; читать — Model.load,
        Beam.load). Возврат пути к facility.json."""
        from .beam import Beam
        from .documents import save_machine
        from .model import particle_json
        models = dict(models or {})
        for k, m in models.items():
            if not isinstance(m, Model):
                raise TypeError(f"Facility.save: модель {k!r} — lt.Model, а не {type(m).__name__}")
        beams = dict(beams or {})
        for k, bm in beams.items():
            if not isinstance(bm, Beam):
                raise TypeError(f"Facility.save: пучок {k!r} — lt.Beam, а не {type(bm).__name__}")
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
        if self.undulators is not None:                             # группа — файл типа и манифест мест
            ps = self.undulators.save(os.path.join(folder, "undulators"), energy_mev=lat.energy_mev)
            toc["undulators"] = [{"type": rel(t), "placements": rel(m)} for t, m in ps]
        if self.cavities is not None:
            ps = self.cavities.save(os.path.join(folder, "cavities"))
            toc["cavities"] = [{"type": rel(t), "placements": rel(m)} for t, m in ps]
        if self.devices is not None:
            ps = self.devices.save(os.path.join(folder, "devices"))
            toc["devices"] = [{"type": rel(t), "placements": rel(m)} for t, m in ps]
        if self.screens is not None:
            toc["screens"] = rel(self.screens.save(os.path.join(folder, "screens.csv")))
        if self.errors is not None:
            toc["errors"] = rel(self.errors.save(os.path.join(folder, "errors.json"), lattice=self.build()))
        if self.start is not None:
            toc["start"] = self.start.to_dict()
        for what, objs in (("models", models), ("beams", beams)):
            if objs:
                names = [_safe(k) for k in objs]
                if len(set(names)) != len(names):
                    raise ValueError(f"Facility.save: имена {what} {list(objs)} совпадают после очистки для файлов")
                toc[what] = {str(k): rel(m.save(os.path.join(folder, what, _safe(k) + ".json")))
                             for k, m in objs.items()}
        b = self.build()
        toc["summary"] = {"elements": len(b.elements), "circumference_m": b.length,
                          "undulators": len(getattr(b, "undulators", []) or []), "cavities": len(b.cavities),
                          "screens": len(b.screens), "rf": list(b.rf) if b.rf else None}
        if self.start is not None:
            toc["summary"]["start_s_m"] = float(b.start_s)          # плоскость по чистой решётке
        p = os.path.join(folder, "facility.json")
        with io.open(p, "w", encoding="utf-8") as f:
            json.dump(toc, f, ensure_ascii=False, indent=1)
        return p

    @classmethod
    def load(cls, path: str) -> "Facility":
        """Установка из паспорта: папка или её facility.json (модели и пучки паспорта — Model.load / Beam.load по
        путям models/<имя>.json, beams/<имя>.json). Прежний паспорт с приводами (drives.json) читается без них —
        предупреждение (приводы теперь — модель актёра, SupplyModel)."""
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
        lat = Lattice.load(at(toc["lattice"]))
        if toc.get("energy_mev") is not None and float(toc["energy_mev"]) != lat.energy_mev:
            raise ValueError(f"{p}: энергия паспорта {toc['energy_mev']!r} МэВ/c, а у решётки {lat.energy_mev!r}")
        if part not in (None, "electron"):
            from .model import particle_canon
            if particle_canon(part) != lat._particle:
                raise ValueError(f"{p}: частица паспорта {part!r}, а у решётки {lat.particle.name}")
        if toc.get("drives"):
            import warnings
            warnings.warn(f"{p}: приводы паспорта ({toc['drives']}) пропущены — у установки их больше нет; модель "
                          f"источника — у актёра (lt.SupplyModel)", stacklevel=2)
        u = toc.get("undulators")
        c = toc.get("cavities")
        d = toc.get("devices")
        return cls(lat, devices=_set_from_toc(DeviceSet, d, at) if d else None,
                   undulators=_set_from_toc(UndulatorSet, u, at) if u else None,
                   cavities=_set_from_toc(CavitySet, c, at) if c else None,
                   screens=ScreenSet.load(at(toc["screens"])) if toc.get("screens") else None,
                   errors=Errors.load(at(toc["errors"])) if toc.get("errors") else None,
                   start=StartPlane.from_dict(toc["start"]) if toc.get("start") else None,
                   name=toc.get("name", ""), min_length=float(toc.get("min_length", 1.0)))

    def __repr__(self):
        lat = self.lattice
        bits = [f"решётка {lat.name} ({len(lat.elements)} эл., C = {lat.length:.6g} м)"]
        if self.start is not None:
            bits.append(f"старт: {self.start!r}")
        for what, p in (("ондуляторы", self.undulators), ("резонаторы", self.cavities), ("устройства", self.devices),
                        ("экраны", self.screens),
                        ("неточности", self.errors)):
            if p is not None:
                bits.append(f"{what}: {p!r}")
        return f"Facility({self.name!r}: " + "; ".join(bits) + ")"
