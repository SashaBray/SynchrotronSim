# -*- coding: utf-8 -*-
"""Паспортные данные установок по номеру решётки: энергия, ВЧ (напряжение МВ, кратность), суперпериоды и
пределы проб амплитуды для паспорта.

ИСТОЧНИК — таблица БД `workspace/tables/machines.csv` (lattice_id;label;energy_mev;rf_volt_mv;rf_harmonic;
superperiods;x_probe_mm;y_probe_mm;d_probe_pct;loss_m[;start_m;finish_m;finish_roll;particle];
docs/LIBRARY_ARCHITECTURE.md §7.11; particle — частица пучка, пусто — электрон): строка решётки там главнее.
Ниже — встроенные значения (прежний facility_report.LATTICE_INFO) на случай БД без этой таблицы (чистая копия
репозитория). `LATTICE_INFO` — их слияние при импорте; модель (`synchrotronsim.db`) читает таблицу сама, с учётом
рабочей папки (overlay) и правок на ходу."""
import csv
import io
import os

_BUILTIN = {
    25: dict(label="СИЛА 2025.08.29", energy_mev=6000.0, rf=(8.0, 1296), superperiods=40,
             x_probe_mm=30.0, y_probe_mm=20.0, d_probe_pct=12.0, loss_m=0.05),
    26: dict(label="СИЛА 2026.06.11", energy_mev=6000.0, rf=(8.0, 1296), superperiods=40,
             x_probe_mm=30.0, y_probe_mm=20.0, d_probe_pct=12.0, loss_m=0.05),
    2:  dict(label="Сибирь", energy_mev=3000.0, rf=(2.5, 75), superperiods=6,
             # секступоли нулевые: устойчивость теряется только от кинематики, на ~0.4–0.5 м —
             # поэтому предел пробы амплитуды сотни мм, иначе карта выживания однотонная (всё выжило)
             x_probe_mm=600.0, y_probe_mm=800.0, d_probe_pct=15.0, loss_m=1.0),
    1:  dict(label="СИЛА (реш. 1)", energy_mev=6000.0, rf=(8.0, 1296), superperiods=40,
             x_probe_mm=30.0, y_probe_mm=20.0, d_probe_pct=12.0, loss_m=0.05),
}
COLUMNS = ("lattice_id", "label", "energy_mev", "rf_volt_mv", "rf_harmonic", "superperiods", "x_probe_mm",
           "y_probe_mm", "d_probe_pct", "loss_m", "start_m", "finish_m", "finish_roll", "particle")
_PROBES = ("x_probe_mm", "y_probe_mm", "d_probe_pct", "loss_m", "start_m", "finish_m",
           "finish_roll")                                                     # необязательные числа
# start_m/finish_m — открытая линия (порталы): старт перед первым магнитом, финиш за последним, м; пусто — кольцо;
# finish_roll — крен рамки финиша (плоскости поворота за последним магнитом), рад
# particle — частица пучка (synchrotronsim.particles): имя пресета («proton», «e+», …) или JSON
# {"name": …, "mass_mev": …, "charge": …[, "anomaly": …, "spin": …]}; пусто — электрон (паспорт и отпечаток прежние)


def particle_cell(p) -> str:
    """Частица паспорта → ячейка таблицы machines: "" (электрон), имя пресета или JSON словаря."""
    import json
    from .model import particle_json
    v = particle_json(p)
    return "" if v is None else (v if isinstance(v, str) else json.dumps(v, ensure_ascii=False, sort_keys=True))


def particle_of_cell(s):
    """Ячейка particle → значение паспорта: None (пусто/электрон), имя пресета или словарь (JSON)."""
    import json
    from .model import particle_json
    s = (s or "").strip()
    if not s:
        return None
    return particle_json(json.loads(s) if s.startswith("{") else s)


def info_from_row(get) -> dict:
    """Строка таблицы machines (get(столбец) → текст) → паспорт в виде LATTICE_INFO. Пустые пределы проб — нет ключа."""
    num = lambda s: float(str(s).strip().replace(",", "."))
    d = dict(label=get("label").strip(), energy_mev=num(get("energy_mev")),
             rf=(num(get("rf_volt_mv")), int(num(get("rf_harmonic")))), superperiods=int(num(get("superperiods"))))
    for k in _PROBES:
        v = (get(k) or "").strip()
        if v:
            d[k] = num(v)
    p = particle_of_cell(get("particle"))
    if p is not None:                                  # частица — только не электрон (паспорт прежний)
        d["particle"] = p
    return d


def table_path(root=None) -> str:
    root = root or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(root, "workspace", "tables", "machines.csv")


def load_table(path=None) -> dict:
    """{lattice_id: паспорт} из machines.csv; нет файла — {}."""
    path = path or table_path()
    if not os.path.exists(path):
        return {}
    out = {}
    with io.open(path, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter=";"):
            if (r.get("lattice_id") or "").strip():
                out[int(r["lattice_id"])] = info_from_row(lambda c, r=r: r.get(c) or "")
    return out


def write_table(info: dict, path=None) -> str:
    """Паспорта {lattice_id: …} в machines.csv (машинная таблица: «;», точка)."""
    path = path or table_path()
    with io.open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter=";")
        w.writerow(COLUMNS)
        for lat in sorted(info):
            d = info[lat]
            w.writerow([lat, d["label"], repr(float(d["energy_mev"])), repr(float(d["rf"][0])), int(d["rf"][1]),
                        int(d["superperiods"])] + [repr(float(d[k])) if k in d else "" for k in _PROBES]
                       + [particle_cell(d.get("particle"))])
    return path


LATTICE_INFO = {k: dict(v) for k, v in _BUILTIN.items()}
LATTICE_INFO.update(load_table())


# ---------------------------------------------------------------------------------------------- по объекту Machine
# Модель во время счёта берёт паспорт, группы и семейства ИЗ ДОКУМЕНТА МАШИНЫ (docs/DATA_PROTOCOL.md, этап 1),
# а не из таблиц и не из facility_report (его импорт тянул цепочку модулей, читающих таблицы при импорте).

def info_of(machine) -> dict:
    """Паспорт машины в прежнем виде `facility_report.info_of` (+ `_id`): label, energy_mev, rf=(МВ, кратность),
    superperiods; прочие ключи LATTICE_INFO (пределы проб паспорта) — если решётка там есть."""
    meta = getattr(machine, "meta", None)
    if meta is None:
        raise ValueError(f"у машины {getattr(machine, 'lattice_id', '?')} нет паспорта (энергия/ВЧ/суперпериоды) — "
                         f"добавьте его в synchrotronsim/machines.py LATTICE_INFO")
    inf = dict(LATTICE_INFO.get(int(machine.lattice_id), {}))
    inf.update(label=meta.label, energy_mev=float(meta.design_energy_mev),
               rf=(float(meta.rf_volt_mv), int(meta.rf_harmonic)), superperiods=int(meta.superperiods))
    for k in ("start_m", "finish_m"):                     # открытая линия — из паспорта документа
        v = getattr(meta, k, None)
        if v is not None:
            inf[k] = float(v)
    from .model import particle_json
    p = particle_json(getattr(meta, "particle", None))
    if p is not None:                                     # частица пучка (не электрон): имя пресета или словарь
        inf["particle"] = p
    else:
        inf.pop("particle", None)
    inf["_id"] = int(machine.lattice_id)
    return inf


SP_NAMING = {26: 10, 25: 10}       # имена SP<nn>.<тип>: у СИЛА — 10 суперячеек (не 40 ячеек паспорта)


def sp_count(lattice_id, machine=None) -> int:
    """Сколько «суперпериодов» в именах элементов SP<nn>.<тип> (кокпит, адреса, отклик): решётки БД — как прежде
    (СИЛА — 10, прочие — 10); машины конструктора и документы с иным номером — суперпериоды паспорта (по
    умолчанию 1: имена SP01.<тип>.<k>)."""
    lid = int(lattice_id)
    if lid in SP_NAMING:
        return SP_NAMING[lid]
    if lid in _BUILTIN or machine is None or getattr(machine, "meta", None) is None:
        return 10
    return max(1, int(machine.meta.superperiods))


def groups_of(machine, kind: str = "undulator") -> list:
    """Жёсткие группы машины вида kind (ондуляторы; пустой вид — ондулятор, как раньше; None — все) в прежнем виде
    `errors.load_groups`: [{group_id, lat, pivot, yaw, pitch, roll, insts}]."""
    import numpy as np
    return [dict(group_id=g.group_id, lat=str(machine.lattice_id), pivot=np.array(g.pivot, float),
                 yaw=float(g.yaw), pitch=float(g.pitch), roll=float(g.roll), insts=set(g.instance_ids))
            for g in machine.groups if kind is None or (str(g.kind or "undulator") == kind)]


def girders_of(machine) -> list:
    """Опоры машины (element_groups вида girder): [[instance_id, …], …] в порядке групп."""
    return [list(g.instance_ids) for g in machine.groups if str(g.kind) == "girder"]


def girders_by_gap(ring, min_gap: float = 0.3, skip=()) -> list:
    """Опоры без чертежей по промежуткам ЛЮБОЙ машины (по кольцу ядра: s_in/s_out): подряд идущие элементы без
    промежутка > min_gap — одна опора; skip (instance_id, напр. полюса ондуляторов) рвут опору. Возврат
    [[instance_id всех обмоток, …], …] — для MachineVariant.random(girders=…) и errors.perturbed_rows."""
    M = ring.machine
    E = M.elements
    s_in, s_out = list(ring.s_in), list(ring.s_out)
    skip = set(str(i) for i in skip)
    out, cur = [], []
    for j in range(len(E)):
        ids = [str(i) for i in M.instances.instance_id[E.members(j)]]
        if any(i in skip for i in ids):
            if cur:
                out.append(cur)
            cur = []
            continue
        if cur and s_in[j] - s_out[j - 1] > min_gap:
            out.append(cur)
            cur = []
        cur = cur + ids
    if cur:
        out.append(cur)
    return out


def family(dev: str) -> str:
    """Имя семейства магнита по типу устройства: срезаем префикс sila26_/s2_ и хвостовой индекс среза
    (_1.._5, _1A…). (Перенесено из facility_report._family — тот ссылается сюда.)"""
    import re
    base = dev.split("_", 1)[1] if dev.split("_", 1)[0].endswith(("26", "25", "s2", "2")) and "_" in dev else dev
    return re.sub(r"_(\d+[A-Z]?|[A-Z])$", "", base)
