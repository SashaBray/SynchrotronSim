# -*- coding: utf-8 -*-
"""Анализ ФОТОННЫХ ЭКРАНОВ — ЭТАП A: геометрия + мощность + АВТОПОИСК осветителей (без интерференции).

Для решётки (НОМИНАЛЬНОЙ или ВОЗМУЩЁННОЙ через --ws) и замороженных экранов (screens.csv):
  1) АВТОПОИСК. Какие ондуляторы РЕАЛЬНО светят на экран — тест видимости по конусу от ФАКТИЧЕСКОЙ
     геометрии источника (из lattice_configs ws). Привязка экрана к источнику — лишь стартовое зерно;
     экран берёт всех, чей конус его достаёт.
  2) МОЩНОСТЬ. Проекция угловой плотности мощности каждого осветителя на плоскость экрана и
     НЕКОГЕРЕНТНАЯ сумма по интенсивности → карта Вт/мм². (Гармоник тут нет — они на этапе B,
     когерентный интеграл поля по траектории.)
  3) ИТОГ. Пик Вт/мм², перехваченная мощность, смещение/размер центроида. Перекос машины (--ws)
     двигает ПЯТНО по неподвижному экрану — видно в центроиде.

ИСТОЧНИК СВЕТА (--source orbit, по умолчанию): свет летит по ЭЛЕКТРОНУ, поэтому точка и ось конуса ИД и
касательная веера диполя берутся по ЗАМКНУТОЙ ОРБИТЕ машины (electron_source.py: C++-ядро, рамки элементов
из таблиц ws; --correct — после SVD-коррекции орбиты). Плоскость колебаний ИД — по рамке железа (её задаёт
поле). Жёсткий наклон ондулятора электрон почти не поворачивает (нулевой интеграл поля) — пятно стоит;
пятно двигает угол орбиты от других ошибок. --source magnet — прежнее «свет по оси железа» (для сравнения).

МОДЕЛЬ ИЗЛУЧЕНИЯ (этап A). На устройство — ОДИН эмиттер (все полюса агрегированы). Угловая плотность
мощности — ТОЧНАЯ (по умолчанию, --model lienard): формула Льенара, усреднённая по периоду синусоиды
(undulator_sr.angular_power_table). Пятно вытянуто в плоскости колебаний (±K/γ) и уже поперёк (~1/γ), хвосты
степенные. Интерференция в мощность не входит (перераспределяет энергию по частотам, не по углам —
Парсеваль), поэтому кольца карт потока одной энергии (этап B) в тепловой карте законно отсутствуют.
--model gauss — прежний круглый гаусс σ_θ=√(P/2π·P') (для сравнения; форма и хвосты неверны).
ВЕЕРА ДИПОЛЕЙ (по умолчанию; --no-bends — выкл.): поворотное СИ диполей, чей веер достаёт ХОТЬ ЧАСТЬ экрана
(диполь перед прямолинейкой смотрит выходом вдоль оси ИД), складывается в ту же карту — модель bend_screen.
Полюса ИД из поиска диполей исключены (они уже в эмиттере ИД).
Зазор всех устройств задаётся --gap (как при вставке insert_undulators); позже — по инстансу.

РЕЖИМЫ СЧЁТА (--calc). fast (по умолчанию) — всё описанное выше: точечный эмиттер ИД с табличной угловой
мощностью и веера из точки отбора; ~1 с на экран. accurate — прямое интегрирование формулы Льенара по траектории
электрона (undulators/sr_trace.py): протяжённый источник, реальная структура полюсов ИД (концевые полюса),
мягкий край диполей по карте поля, свёртка с размером пучка; ~10–60 с на экран, --breakdown — вклад каждого
эффекта (--effects all,-beam … — выключить эффект). В точном режиме строка быстрого печатается для сравнения.

КАРТА НА СЕРИЮ ДЛЯ ДОСКИ (synchrotronsim: board.screen_map → series_power_map). Любой экран (привязанный к любому
объекту) — сумма всех источников, чей свет его достаёт: ондуляторы-класс (точечный эмиттер Льенара), вставки
DeviceType с изгибами (Льенар по траектории через полюса; при множителе поля — свёртка следов направлений с ядром
точки, insert_map; эталон — insert_map_trace), цепочки диполей (точные карты по траектории, кэш на экран); каждый
источник сдвигается и размывается по своему пучку серии.
СПЕКТР ТОЧКИ ЭКРАНА НА СЕРИЮ (series_point_spectrum; доска — board.screen_spectrum): по источнику экрана —
ондулятор-класс (гармоники по зазору, идеальная синусоида) или вставка DeviceType (по траектории её полюсов при
field с доски); по пучку серии, как карта: центр/угол у источника из averages, размытие — ковариацией изображения
пучка/D² и σδ (beam_end); без пучка — модельный undulator_sr.P. Диполь — сплошной спектр по траектории (статический).

ЗАПУСК
  py -3.14 undulators/screen_analysis.py --lattice 27 --gap 5
  py -3.14 undulators/screen_analysis.py --lattice 27 --calc accurate --breakdown   # точный режим + вклады
  py -3.14 undulators/screen_analysis.py --lattice 27 --ws <папка_возмущённой_машины>   # увод при перекосе
  py -3.14 undulators/screen_analysis.py --lattice 27 --model gauss --no-bends           # прежняя модель
"""
import os, sys, csv, math, argparse
sys.stdout.reconfigure(encoding="utf-8")
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
os.environ.setdefault("SS_SECTOR", "1")

import numpy as np
import matrix_tracker as mt
import undulator_sr as sr

TB = os.path.join("workspace", "tables")
EG = os.path.join(TB, "element_groups.csv")
SCR = os.path.join(TB, "screens.csv")
RESDIR = os.path.join("workspace", "results", "screens")
RADIATE = {"dipole", "dq"}                           # что светит (изгибы; полюса ИД — свой эмиттер)


def _unit(v):
    v = np.asarray(v, float); n = np.linalg.norm(v)
    return v / n if n else v


# ---- машина: номер решётки (таблицы, как раньше) ИЛИ документ synchrotronsim.model.Machine (docs/DATA_PROTOCOL.md:
# модель во время счёта берёт данные из документа и таблиц не открывает). Адаптеры отдают ТЕ ЖЕ структуры, что
# чтение таблиц: строки lattice_configs — строками (repr числа точно возвращает значение, «-0» — тоже), пусто — "".
_LC_COLS = ("lattice_id", "instance_id", "device_type_id", "x", "y", "z", "yaw", "pitch", "roll", "arg_val",
            "correct_coeff", "mat_B", "mat_G", "mat_S", "mat_O", "mat_Gv", "eff_length", "kind", "n_slices", "edge1",
            "edge2")
_LC_FIELD = {"device_type_id": "device_type"}
_M_ROWS = {}                   # отпечаток машины → (ci, byid)


def is_machine(x) -> bool:
    return hasattr(x, "instances") and hasattr(x, "fingerprint")


def lat_id(lattice) -> int:
    """Номер решётки: у документа машины — его lattice_id."""
    return int(lattice.lattice_id) if is_machine(lattice) else int(lattice)


def lat_key(lattice):
    """Ключ кэшей: номер решётки, у документа — (номер, отпечаток): разные ревизии не смешиваются."""
    return (int(lattice.lattice_id), lattice.fingerprint) if is_machine(lattice) else int(lattice)


def _cell(v):
    if isinstance(v, float) or isinstance(v, np.floating):
        return "" if v != v else repr(float(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return "" if v is None else str(v)


def machine_rows(m):
    """Строки lattice_configs машины в прежнем виде (ci, byid) — из документа, без таблиц."""
    hit = _M_ROWS.get(m.fingerprint)
    if hit is None:
        I = m.instances
        cols = [np.asarray(getattr(I, _LC_FIELD.get(c, c))) if c != "lattice_id" else None for c in _LC_COLS]
        lat = str(int(m.lattice_id))
        byid = {}
        for j in range(len(I)):
            row = [lat if a is None else _cell(a[j]) for a in cols]
            byid[row[1]] = row
        hit = _M_ROWS[m.fingerprint] = ({c: i for i, c in enumerate(_LC_COLS)}, byid)
    return hit


def machine_screen_rows(m):
    """Строки screens машины в табличных единицах (мм, мрад) — для прежних потребителей строк."""
    out = []
    for s in m.screens:
        r = {"lattice_id": str(int(m.lattice_id)), "screen_id": s.screen_id, "source_ref": s.source_ref,
             "source_kind": s.source_kind, "mode": s.mode, "dist_m": repr(float(s.dist)),
             "width_mm": repr(float(s.width) / 1e-3), "height_mm": repr(float(s.height) / 1e-3)}
        for k, v in (("c", s.center), ("n", s.normal), ("u", s.u), ("v", s.v)):
            for a, x in zip("xyz", v):
                r[k + a] = repr(float(x))
        for k in ("extract", "los_h", "los_v", "tilt_h", "tilt_v", "roll"):
            r[k + "_mrad"] = repr(float(getattr(s, k)) / 1e-3)
        out.append(r)
    return out


def machine_E(lattice) -> float:
    """Энергия пучка, ГэВ: у документа машины — её проектная (meta), иначе общая модель undulator_sr.P.E."""
    e = getattr(getattr(lattice, "meta", None), "design_energy_mev", None) if is_machine(lattice) else None
    return float(e) / 1e3 if e else float(sr.P.E)


def machine_particle(lattice):
    """Частица пучка машины/решётки (synchrotronsim.particles.Particle; None — электрон)."""
    p = getattr(lattice, "particle", None)
    if p is None and is_machine(lattice):
        try:
            p = lattice.particle
        except Exception:                                      # noqa: BLE001
            p = None
    return p


def particle_q_rel(particle) -> float:
    """|q|/e частицы (1 — электрон) — для мощности/потока (число частиц/с = I/(|q|e), мощность ∝ q²)."""
    from synchrotronsim import particles as _pt
    return abs(float(_pt.get(particle).charge))


def load_groups(lattice):
    """{group_id: set(instance_ids)} ОНДУЛЯТОРОВ решётки (или документа машины): группы вида undulator — у машины из
    конструктора есть и другие (супериоды cell, опоры girder, устройства device:…), их полюсами считать нельзя
    (иначе все диполи ячеек выпадают из вееров как «полюса ИД»)."""
    if is_machine(lattice):
        return {g.group_id: set(g.instance_ids) for g in lattice.groups if g.kind == "undulator"}
    out = {}
    for r in csv.DictReader(open(EG, encoding="utf-8-sig"), delimiter=";"):
        if r.get("lattice_id") == str(lattice) and r.get("kind", "undulator") == "undulator":
            out[r["group_id"]] = set(r["instance_ids"].split("|"))
    return out


def load_screens(lattice):
    if is_machine(lattice):
        return [dict(sid=s.screen_id, src=s.source_ref, C=np.array(s.center, float), n=np.array(s.normal, float),
                     u=np.array(s.u, float), v=np.array(s.v, float), w=float(s.width) / 1e-3,
                     h=float(s.height) / 1e-3, mode=s.mode, kind=s.source_kind, D=float(s.dist))
                for s in lattice.screens]
    if not os.path.exists(SCR):
        raise SystemExit(f"нет {SCR} — сначала разместите экраны (build_screens.py)")
    out = []
    for r in csv.DictReader(open(SCR, encoding="utf-8-sig"), delimiter=";"):
        if r.get("lattice_id") != str(lattice):
            continue
        g = lambda k: np.array([float(r[k + a]) for a in ("x", "y", "z")])
        out.append(dict(sid=r["screen_id"], src=r["source_ref"],
                        C=g("c"), n=g("n"), u=g("u"), v=g("v"),
                        w=float(r["width_mm"]), h=float(r["height_mm"]), mode=r["mode"]))
    return out


def load_lattice(lattice, ws):
    if is_machine(lattice):                                  # документ машины (возмущённая машина — свой документ)
        return machine_rows(lattice)
    path = os.path.join(ws, "tables", "lattice_configs.csv") if ws else os.path.join(TB, "lattice_configs.csv")
    rows = list(csv.reader(open(path, encoding="utf-8-sig"), delimiter=";"))
    ci = {c: i for i, c in enumerate(rows[0])}
    byid = {r[ci["instance_id"]]: r for r in rows[1:] if r and r[ci["lattice_id"]] == str(lattice)}
    return ci, byid


def emitter(insts, ci, byid):
    """Точка источника и ось устройства из ФАКТических строк полюсов (kind∈RADIATE)."""
    P, axis, _, _ = emitter_frame(insts, ci, byid)
    return P, axis


def emitter_frame(insts, ci, byid):
    """Точка источника и рамка устройства (ось, u — плоскость колебаний, v = ось×u) по ФАКТ. полюсам.
    u берётся из рамок полюсов (знак выровнен, ортогонализован к оси): крен устройства поворачивает эллипс."""
    cs, axes, us = [], [], []
    for iid in insts:
        r = byid.get(iid)
        if r is None or r[ci["kind"]].strip() not in RADIATE:
            continue
        C = np.array([float(r[ci[a]] or 0) for a in ("x", "y", "z")])
        ypr = (float(r[ci[c]] or 0) for c in ("yaw", "pitch", "roll"))
        ax, uh, _ = mt.frame(*ypr)
        cs.append(C); axes.append(np.asarray(ax, float)); us.append(np.asarray(uh, float))
    if not cs:
        return None, None, None, None
    axis = _unit(np.sum(axes, axis=0))
    u = sum(x if np.dot(x, us[0]) >= 0 else -x for x in us)
    u = _unit(u - np.dot(u, axis) * axis)
    return np.mean(cs, axis=0), axis, u, np.cross(axis, u)


def und_params(lattice, gid):
    """Параметры модели излучения ондулятора gid: тип ЭТОГО ондулятора, если документ машины несёт типы
    (конструктор, with_undulators), иначе общая модель undulator_sr.P; в копии подставляются энергия и частица
    решётки/машины (а не молчаливые 6 ГэВ и электрон)."""
    if is_machine(lattice) and getattr(lattice, "undulator_types", ()):
        p = lattice.undulator_params(gid)
        if p is not None:
            return p
    import types as _types
    p = _types.SimpleNamespace(**{k: getattr(sr.P, k) for k in vars(sr.P) if not k.startswith("_")})
    try:
        e = machine_E(lattice)
        p.E = float(e)
    except Exception:                                          # noqa: BLE001
        pass
    part = machine_particle(lattice)
    p.particle = part
    return p


def power_params(gap, p=None):
    p = sr.P if p is None else p
    B0 = sr.B0_of_gap(gap, p); K = sr.K_of_B0(B0, p)
    P_tot = sr.total_power_kW(B0, p) * 1e3                    # Вт
    Pd0 = sr.power_density_onaxis(B0, K, p) * 1e9            # кВт/мрад² → Вт/рад²
    sig = math.sqrt(P_tot / (2 * math.pi * Pd0))             # рад, эффективный конус (только модель gauss)
    return B0, K, P_tot, Pd0, sig


def make_emitters(groups, ci, byid, gap, model="lienard", et=None, p=None):
    """{gid: эмиттер} по фактической геометрии. Эмиттер — dict(P, axis, u, v, tab|Pd0+sig).
    et (electron_source.electron_track) — точка и ось берутся по ОРБИТЕ электрона, плоскость колебаний u —
    по рамке железа (поле задаёт плоскость, в которой качается электрон); без et — по рамке железа.
    p — параметры ондулятора (und_params; None — общая модель undulator_sr.P)."""
    p = sr.P if p is None else p
    B0, K, P_tot, Pd0, sig = power_params(gap, p)
    tab = sr.angular_power_cached(K, p) if model == "lienard" else None
    out = {}
    for gid, insts in groups.items():
        P, axis, u, v = emitter_frame(insts, ci, byid)
        if P is None:
            continue
        if et is not None:
            import electron_source as es
            Pe, de = es.device_source(et, insts)
            if Pe is not None:
                P, axis = Pe, de
                u = _unit(u - np.dot(u, axis) * axis); v = np.cross(axis, u)
        out[gid] = dict(gid=gid, P=P, axis=axis, u=u, v=v, tab=tab, Pd0=Pd0, sig=sig)
    return out


def find_illuminators(scr, emit, cone_cut=6.0):
    """Ондуляторы, чья угловая мощность достаёт ХОТЬ ЧАСТЬ экрана (по таблице Льенара или по cone_cut·σ)."""
    found = []
    for gid, em in emit.items():
        vec = scr["C"] - em["P"]; D = float(np.linalg.norm(vec)); dh = vec / D
        ca = float(np.dot(dh, em["axis"]))
        if ca <= 0:
            continue                                         # экран позади источника
        half = 0.5 * math.hypot(scr["w"], scr["h"]) / 1e3 / D
        if em["tab"] is not None:
            tx = abs(float(np.dot(dh, em["u"]))); ty = abs(float(np.dot(dh, em["v"])))
            ok = tx <= em["tab"]["tx"][-1] + half and ty <= em["tab"]["ty"][-1] + half
        else:
            ok = math.acos(max(-1.0, min(1.0, ca))) <= cone_cut * em["sig"] + half
        if ok:
            found.append(gid)
    return found


def find_bends(scr, ci, byid, exclude, E=None, et=None, particle=None):
    """Веера диполей, достающие экран (полюса ИД — exclude — не считаются: они в эмиттере ИД).
    et — веер по ОРБИТЕ электрона (смещение и поворот касательной в точке отбора), иначе по дуге железа."""
    import bend_screen as bs                                 # ленивый импорт: bend_screen импортирует этот модуль
    from synchrotronsim import energy as _en
    E = sr.P.E if E is None else E
    g = float(_en.gamma(float(E) * 1e3, particle))
    out = []
    for iid, r in byid.items():
        if iid in exclude:
            continue
        d = bs.dipole_arc(r, ci, E, particle)
        if d is None or not bs.reaches_screen(d, scr, g):
            continue
        em = bs.emitter_geom(d, scr["C"], g)
        if et is not None:
            import electron_source as es
            em = es.fan_on_orbit(em, et)
        out.append(em)
    return out


def _grid(scr, mesh):
    hw, hh = scr["w"] / 2e3, scr["h"] / 2e3                  # полуразмеры, м
    su = np.linspace(-hw, hw, mesh); sv = np.linspace(-hh, hh, mesh)
    UU, VV = np.meshgrid(su, sv, indexing="ij")
    cell = (2 * hw / (mesh - 1)) * (2 * hh / (mesh - 1))     # площадь ячейки, м²
    pts = (scr["C"][None, None, :] + UU[..., None] * scr["u"][None, None, :]
           + VV[..., None] * scr["v"][None, None, :])        # (m,m,3) глобальные точки
    return hw, hh, UU, VV, cell, pts


def footprint(scr, emitters, mesh, bends=None, E=None, I=None, particle=None):
    """Карта плотности мощности на плоскости экрана [Вт/мм²] + сводка. emitters — эмиттеры ИД (make_emitters),
    bends — веера диполей (find_bends) или None. Ондуляторы и диполи складываются по мощности."""
    hw, hh, UU, VV, cell, pts = _grid(scr, mesh)
    S = np.zeros((mesh, mesh))
    for em in emitters:
        d = pts - em["P"][None, None, :]
        D = np.linalg.norm(d, axis=2)
        dhat = d / D[..., None]
        ca = (dhat * em["axis"][None, None, :]).sum(2)
        if em["tab"] is not None:                            # точная угловая мощность (Льенар)
            tx = (dhat * em["u"][None, None, :]).sum(2); ty = (dhat * em["v"][None, None, :]).sum(2)
            dPdO = sr.angular_power(em["tab"], tx, ty)       # Вт/рад²
        else:                                                # прежний круглый гаусс
            theta = np.arccos(np.clip(ca, -1.0, 1.0))
            dPdO = em["Pd0"] * np.exp(-theta ** 2 / (2 * em["sig"] ** 2))
        cos_inc = np.abs((dhat * scr["n"][None, None, :]).sum(2))
        S += np.where(ca > 0, dPdO * cos_inc / D ** 2, 0.0)
    und_W = float(S.sum() * cell)
    bend_W = 0.0
    if bends:
        import bend_screen as bs
        from synchrotronsim import energy as _en
        E = sr.P.E if E is None else E; I = sr.P.I if I is None else I
        Sb = bs.footprint(scr, bends, float(_en.gamma(float(E) * 1e3, particle)), I, mesh)["S"] * 1e6   # Вт/мм² → Вт/м²
        bend_W = float(Sb.sum() * cell)
        S = S + Sb
    tot = float(S.sum() * cell)                              # Вт (перехвачено)
    wsum = float(S.sum()) or 1.0
    cu = float((S * UU).sum() / wsum) * 1e3                  # центроид, мм
    cv = float((S * VV).sum() / wsum) * 1e3
    ru = math.sqrt(max(0.0, float((S * (UU * 1e3 - cu) ** 2).sum() / wsum)))
    rv = math.sqrt(max(0.0, float((S * (VV * 1e3 - cv) ** 2).sum() / wsum)))
    return dict(S=S * 1e-6, extent=(-hw * 1e3, hw * 1e3, -hh * 1e3, hh * 1e3),  # S в Вт/мм²
                peak=float(S.max() * 1e-6), total=tot, und_W=und_W, bend_W=bend_W, n_bend=len(bends or []),
                cu=cu, cv=cv, ru=ru, rv=rv)


SCREEN_DEFAULT_DIST = 20.0     # м: экраны кокпита (client.scene3d, control.recorders) — у всех ондуляторов и линеек
SCREEN_DEFAULT_SIZE_MM = 50.0
BEND_LINE_MODULES = 5          # линейка продольно-градиентного диполя: модулей встык
BEND_SCREEN_MM = (100.0, 30.0)  # ширина × высота экрана у линейки (веер модуля №3 на 20 м ≈ 84 мм)
_LIVE = {}                     # (решётка, экран, веера) → таблицы, геометрия экрана, веера
_BEND_SCR = {}                 # (решётка, dist) → экраны у центральных модулей линеек


def _screen_rows(lattice=None):
    """Строки экранов: у документа машины — только её экраны; по номеру — вся таблица screens (все решётки)."""
    if lattice is not None and is_machine(lattice):
        return machine_screen_rows(lattice)
    p = SCR if os.path.exists(SCR) else None
    if p is None:
        return []
    with open(p, encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter=";"))


def bend_line_screens(lattice, dist=SCREEN_DEFAULT_DIST, ci=None, byid=None, groups=None, E=None):
    """Экраны у ЦЕНТРАЛЬНЫХ модулей (№3) линеек диполя из BEND_LINE_MODULES модулей встык (продольно-градиентный
    диполь: цепочки sr_trace.link_chains). Источник — центр дуги модуля №3, ось — касательная там (туда летит его
    СИ), экран поперёк на dist, u — горизонталь (плоскость веера). Имя SCR_DP<instance_id модуля>. Кэш по решётке."""
    key = (lat_key(lattice), float(dist))
    if key in _BEND_SCR:
        return _BEND_SCR[key]
    import sr_trace as st
    from build_screens import screen_frame
    if ci is None or byid is None:
        ci, byid = load_lattice(lattice, None)
    groups = load_groups(lattice) if groups is None else groups
    E = sr.P.E if E is None else E
    poles = set().union(*groups.values()) if groups else set()
    out, lines, rest = [], [], []
    for ch in st.link_chains(st.bend_modules(ci, byid, E, poles)):
        (lines if len(ch) == BEND_LINE_MODULES else rest).append(ch)
    lines = [(ch, ch[BEND_LINE_MODULES // 2]) for ch in lines]
    # линейка, разбитая вставкой (инжекция: крайний модуль через ~0,4 м): модули одного семейства с номерами
    # _1.._5 в типе устройства — центральный «_3» (номер — порядок в линейке)
    fam = {}
    for ch in rest:
        for m in ch:
            if m["kind"] == "dipole" and "_" in m["dev"] and m["dev"].rsplit("_", 1)[1].isdigit():
                fam.setdefault(m["dev"].rsplit("_", 1)[0], []).append(m)
    used = set()
    for pre, ms in fam.items():
        nums = sorted(int(m["dev"].rsplit("_", 1)[1]) for m in ms)
        if nums == list(range(1, BEND_LINE_MODULES + 1)):
            mid = next(m for m in ms if int(m["dev"].rsplit("_", 1)[1]) == BEND_LINE_MODULES // 2 + 1)
            lines.append((sorted(ms, key=lambda m: int(m["dev"].rsplit("_", 1)[1])), mid))
            used |= {m["iid"] for m in ms}
    # без номеров в имени (реш.27): куски одного типа, сложенные в BEND_LINE_MODULES, со вставкой короче модуля
    rest = [ch for ch in rest if not ({m["iid"] for m in ch} & used)]
    for i, a in enumerate(rest):
        for b in rest[i + 1:]:
            if len(a) + len(b) != BEND_LINE_MODULES or a[0]["dev"] != b[0]["dev"] or a[0]["kind"] != "dipole":
                continue
            Lmax = max(m["L"] for m in a + b)
            for first, second in ((a, b), (b, a)):
                if float(np.linalg.norm(second[0]["P_in"] - first[-1]["P_out"])) < Lmax:
                    line = first + second
                    lines.append((line, line[BEND_LINE_MODULES // 2]))
    for ch, m in lines:
        P = np.asarray(m["C"], float); t = _unit(m["axis"])
        n = -t; u, v = screen_frame(n)
        out.append(dict(sid=f"SCR_DP{m['iid']}", src=str(m["iid"]), C=P + float(dist) * t, n=n, u=u, v=v,
                        w=BEND_SCREEN_MM[0], h=BEND_SCREEN_MM[1], mode="bend", kind="bend", P=P, t=t,
                        dev=m["dev"], theta=float(m["theta0"]), ec=float(m["ec"]), D=float(dist),
                        line=[c["iid"] for c in ch]))
    _BEND_SCR[key] = out
    return out


def live_screen(lattice, screen_id, groups, ci, byid):
    """Геометрия экрана для живой карты (кокпит). Есть замороженная строка этой решётки — она; экран линейки
    диполя (SCR_DP…) — bend_line_screens; иначе экран ондулятора строится так же, как его рисует сцена кокпита:
    по оси ондулятора-источника (рамка железа) на dist_m строки с тем же screen_id из любой решётки (нет —
    SCREEN_DEFAULT_DIST), размер — из той же строки (нет — 50×50 мм), плоскость поперёк оси. None — не построить."""
    rows = _screen_rows(lattice)
    for r in rows:
        if r.get("lattice_id") == str(lat_id(lattice)) and r.get("screen_id") == screen_id:
            return next(s for s in load_screens(lattice) if s["sid"] == screen_id)
    if str(screen_id).startswith("SCR_DP"):
        return next((s for s in bend_line_screens(lattice, ci=ci, byid=byid, groups=groups) if s["sid"] == screen_id),
                    None)
    row = next((r for r in rows if r.get("screen_id") == screen_id), None)
    src = (row or {}).get("source_ref", "").strip() or (screen_id[4:] if screen_id.startswith("SCR_") else "")
    if (row or {}).get("mode") == "bend" or src not in groups:
        return None
    P, axis, _, _ = emitter_frame(groups[src], ci, byid)
    if P is None:
        return None
    f = lambda k, d: float((row or {}).get(k) or 0) or d
    from build_screens import screen_frame
    n = -axis; u, v = screen_frame(n)
    return dict(sid=screen_id, src=src, C=P + f("dist_m", SCREEN_DEFAULT_DIST) * axis, n=n, u=u, v=v,
                w=f("width_mm", SCREEN_DEFAULT_SIZE_MM), h=f("height_mm", SCREEN_DEFAULT_SIZE_MM), mode="axis")


def live_context(lattice, screen_id, bends=True):
    """Кэш живого экрана: таблицы машины, геометрия экрана, веера диполей, достающие экран. None — не построить."""
    key = (lat_key(lattice), str(screen_id), bool(bends))
    c = _LIVE.get(key)
    if c is None:
        ci, byid = load_lattice(lattice, None)
        groups = load_groups(lattice)
        scr = live_screen(lattice, screen_id, groups, ci, byid)
        if scr is None:
            return None
        poles = set().union(*groups.values()) if groups else set()
        part = machine_particle(lattice)
        c = dict(ci=ci, byid=byid, groups=groups, scr=scr, particle=part,
                 fans=find_bends(scr, ci, byid, poles, E=machine_E(lattice), particle=part) if bends else [])
        _LIVE[key] = c
    return c


def live_power_map(lattice, screen_id, gaps, mesh=121, default_gap=5.0, bends=True):
    """Карта ПЛОТНОСТИ МОЩНОСТИ (быстрый режим, Льенар) для живого кокпита: зазор КАЖДОГО ондулятора — из gaps
    {gid: мм} (нет — default_gap), источник — по рамке железа (номинальная машина), веера диполей — как в
    footprint. Возврат — dict footprint (S [Вт/мм²], extent, peak, total, und_W, bend_W, n_bend, центроид) +
    illuminators [(gid, зазор)], src, D, kind; None — экран не построить."""
    c = live_context(lattice, screen_id, bends)
    if c is None:
        return None
    scr = c["scr"]; ems, ill = [], []
    for gid, insts in c["groups"].items():
        gap = float(gaps.get(gid, default_gap))
        em = make_emitters({gid: insts}, c["ci"], c["byid"], gap, p=und_params(lattice, gid))
        if gid in em and find_illuminators(scr, em):
            ems.append(em[gid]); ill.append((gid, gap))
    fp = footprint(scr, ems, int(mesh), c["fans"], particle=c.get("particle"))
    if scr.get("mode") == "bend":
        D = float(scr["D"]) if scr.get("D") else None
    else:
        srcP = emitter_frame(c["groups"][scr["src"]], c["ci"], c["byid"])[0] if scr["src"] in c["groups"] else None
        D = float(np.linalg.norm(scr["C"] - srcP)) if srcP is not None else None
    fp.update(illuminators=ill, src=scr["src"], D=D, kind=scr.get("mode", "axis"))
    return fp


_FRAMES = {}                  # ключ решётки → {gid: (P, axis, u, v)} — рамки ондуляторов по железу (пересчёт ~1 с)


def device_frames(lattice, groups, ci, byid):
    """Рамки всех ондуляторов машины по железу {gid: (P, axis, u, v)} — один раз на машину (кэш): u, v — оси ядра x, y
    у источника (u — плоскость колебаний = поперечная горизонтальная, v = ось × u — вверх)."""
    key = lat_key(lattice)
    fr = _FRAMES.get(key)
    if fr is None:
        fr = {}
        for gid, insts in groups.items():
            P, axis, u, v = emitter_frame(insts, ci, byid)
            if P is not None:
                fr[gid] = (P, axis, u, v)
        _FRAMES[key] = fr
    return fr


def _on_screen(scr, axis, vec):
    """Смещение источника vec (глобальное, поперёк оси) → смещение пятна в осях экрана (du, dv), м: перенос вдоль
    направления света axis до плоскости экрана."""
    n = scr["n"]
    an = float(np.dot(axis, n))
    p = vec - (float(np.dot(vec, n)) / an) * axis if an else vec
    return float(np.dot(p, scr["u"])), float(np.dot(p, scr["v"]))


def gauss_blur(S, scr, C):
    """Свёртка карты S (mesh × mesh на экране scr) с гауссом ковариации C (2×2, м², в осях экрана u, v) — БПФ с
    запасом по краям (без заворота), точна и при σ меньше пикселя. Мощность, ушедшая за края экрана, теряется (как
    у настоящего экрана)."""
    C = np.asarray(C, float)
    if not np.any(C):
        return S
    m = S.shape[0]
    du = scr["w"] / 1e3 / (m - 1)
    dv = scr["h"] / 1e3 / (m - 1)
    pu = int(np.ceil(4.0 * np.sqrt(max(C[0, 0], 0.0)) / du)) + 1
    pv = int(np.ceil(4.0 * np.sqrt(max(C[1, 1], 0.0)) / dv)) + 1
    A = np.pad(S, ((pu, pu), (pv, pv)))
    ku = np.fft.fftfreq(A.shape[0], du)
    kv = np.fft.rfftfreq(A.shape[1], dv)
    KU, KV = np.meshgrid(ku, kv, indexing="ij")
    H = np.exp(-2.0 * np.pi ** 2 * (C[0, 0] * KU ** 2 + 2.0 * C[0, 1] * KU * KV + C[1, 1] * KV ** 2))
    B = np.fft.irfft2(np.fft.rfft2(A) * H, s=A.shape)
    return B[pu:pu + m, pv:pv + m]


def shift_map(S, scr, du, dv):
    """Сдвиг карты S на (du, dv), м, в осях экрана — линейная интерполяция; вне карты — 0."""
    if not du and not dv:
        return S
    m = S.shape[0]
    hu, hv = scr["w"] / 2e3, scr["h"] / 2e3
    gu, gv = np.linspace(-hu, hu, m), np.linspace(-hv, hv, m)
    A = np.array([np.interp(gu - du, gu, S[:, k], left=0.0, right=0.0) for k in range(m)]).T
    return np.array([np.interp(gv - dv, gv, A[i, :], left=0.0, right=0.0) for i in range(m)])


def _summary(S, scr, extra=None):
    """Сводка карты S [Вт/мм²]: пик, перехваченная мощность, центроид, СКО (как footprint)."""
    hw, hh, UU, VV, cell, _ = _grid(scr, S.shape[0])
    Sw = S * 1e6
    tot = float(Sw.sum() * cell)
    wsum = float(Sw.sum()) or 1.0
    cu = float((Sw * UU).sum() / wsum) * 1e3
    cv = float((Sw * VV).sum() / wsum) * 1e3
    ru = math.sqrt(max(0.0, float((Sw * (UU * 1e3 - cu) ** 2).sum() / wsum)))
    rv = math.sqrt(max(0.0, float((Sw * (VV * 1e3 - cv) ** 2).sum() / wsum)))
    out = dict(S=S, extent=(-hw * 1e3, hw * 1e3, -hh * 1e3, hh * 1e3), peak=float(S.max()), total=tot,
               cu=cu, cv=cv, ru=ru, rv=rv)
    out.update(extra or {})
    return out


_SERIES = {}                  # (решётка, экран, сетка) → источники экрана и их карты (кэш карты на серию)
_INS_KEEP = 16                # карт вставки на разные field в кэше экрана (рампа поля — новая карта на серию)


def series_context(lattice, screen_id, mesh=61, cull=40.0, profiles=None):
    """Всё для карты экрана на серию, что не зависит от серии (один раз на машину, экран и сетку): геометрия экрана,
    рамки ондуляторов-класса, вставки DeviceType с изгибами (полюса — модули траектории), цепочки диполей, достающие
    экран, — их ТОЧНЫЕ карты (Льенар по траектории: протяжённый источник, мягкий край по картам поля, sr_trace) с
    точкой отбора и рамкой модуля там. profiles — {источник (und_NN | экземпляр вставки): FieldProfile} — профиль
    поля источника; None — модель по умолчанию. None — экран не построить."""
    import sr_trace as st
    from synchrotronsim import energy as _en
    pkey = None
    if profiles:
        pkey = tuple(sorted((str(k), None if v is None else (v.kind, v.key())) for k, v in profiles.items()))
    key = (lat_key(lattice), str(screen_id), int(mesh), pkey)
    c = _SERIES.get(key)
    if c is not None:
        return c
    ci, byid = load_lattice(lattice, None)
    groups = load_groups(lattice)
    scr = live_screen(lattice, screen_id, groups, ci, byid)
    if scr is None:
        return None
    E = machine_E(lattice)
    particle = machine_particle(lattice)
    q_rel = particle_q_rel(particle)
    g, I = float(_en.gamma(float(E) * 1e3, particle)), sr.P.I
    profiles = dict(profiles or {})
    hw, hh, UU, VV, cell, pts3 = _grid(scr, int(mesh))
    pts = pts3.reshape(-1, 3)
    frames = device_frames(lattice, groups, ci, byid)
    ins = {}
    for gr in (lattice.groups if is_machine(lattice) else ()):       # вставки DeviceType с изгибами
        if not str(gr.kind).startswith("device:"):
            continue
        ids = {str(i) for i in gr.instance_ids}
        mods = sorted(st.bend_modules(ci, {i: byid[i] for i in ids if i in byid}, E, particle=particle),
                      key=lambda m: int(m["iid"]))
        if not mods:
            continue
        A, U, V = (np.asarray(w, float) for w in mt.frame(float(gr.yaw), float(gr.pitch), float(gr.roll)))
        ins[str(gr.group_id)] = dict(insts=ids, mods=mods, C=np.asarray(gr.pivot, float), A=A, U=U, V=V, maps={},
                                     profile=profiles.get(str(gr.group_id)))
    for gid, ids in groups.items():                                   # ондулятор-класс с профилем поля
        prof = profiles.get(str(gid))
        if prof is None or prof.kind == "hard_edge" or gid not in frames:
            continue
        mods = sorted(st.bend_modules(ci, {i: byid[i] for i in ids if i in byid}, E, particle=particle),
                      key=lambda m: int(m["iid"]))
        if not mods:
            continue
        P, axis, U, V = (np.asarray(w, float) for w in frames[gid])
        ins[str(gid)] = dict(insts=set(ids), mods=mods, C=P, A=axis, U=U, V=V, maps={}, profile=prof,
                             cls=str(gid))
    excl = dict(groups)                                  # полюса ондуляторов и изгибы вставок — свои источники
    excl.update({"device:" + k: d["insts"] for k, d in ins.items() if not d.get("cls")})
    ctx = st.make_context(lattice, None, None, 5.0, E=E, I=I, ci=ci, byid=byid, groups=excl, particle=particle)
    chains = []
    for ic in st._chain_candidates(ctx, scr, cull):
        tr = st._chain_trace(ctx, ic, True)
        m = st.cull_mask(tr, scr, g, cull)
        if not m.any():
            continue
        sub = dict(tr, **{k: tr[k][m] for k in ("r", "t", "acc", "dt")})
        point, tdir = st.extraction_point(sub, scr["C"])
        S = st.power_on_screen(sub, pts, scr["n"], g, I, charge=q_rel).reshape(int(mesh), int(mesh)) * 1e-6  # Вт/мм²
        mod = min(ctx["chains"][ic], key=lambda q: float(np.linalg.norm(np.asarray(q["C"]) - point)))
        r = byid[mod["iid"]]
        _, uh, vh = mt.frame(*(float(r[ci[k]] or 0) for k in ("yaw", "pitch", "roll")))
        chains.append(dict(name=tr["name"], S=S, iid=str(mod["iid"]), P=np.asarray(point, float),
                           t=np.asarray(tdir, float), u=np.asarray(uh, float), v=np.asarray(vh, float),
                           D=float(np.dot(scr["C"] - point, tdir))))
    c = dict(scr=scr, ci=ci, byid=byid, groups=groups, frames=frames, ins=ins,
             chains=chains, g=g, I=I, pts=pts, cell=cell, mesh=int(mesh), cull=float(cull),
             particle=particle, q_rel=q_rel)
    _SERIES[key] = c
    return c


def _insert_trace(c, inst, field):
    """Траектория электрона через изгибы вставки при множителе поля field: поле и кривизна ×field, профиль поля —
    из FieldProfile типа (hard_edge — как раньше; sine/table — гладкое поле по полюсам), грани неподвижны (как
    BSCALE ядра); старт — опорный вход первого изгиба (sr_trace.chain_trace)."""
    import sr_trace as st
    d = c["ins"][inst]
    f = float(field)
    mods = [dict(m, theta0=m["theta0"] * f, rho=m["rho"] / f) for m in d["mods"]]
    prof = d.get("profile")
    if prof is not None and prof.kind != "hard_edge":
        Cc = np.array([m["C"] for m in mods], float)
        s = (Cc - Cc[0]) @ np.asarray(d["A"], float)
        lam = 2.0 * float(s[-1] - s[0]) / (len(mods) - 1) if len(mods) > 1 else 0.0
        if lam > 0.0:
            profs = prof.module_profiles(mods, lam, d["C"], d["A"])
            if profs is not None:
                return st.chain_trace(mods, c["g"], None, fringe=True, profiles=profs)
    return st.chain_trace(mods, c["g"], None, fringe=False)


def insert_map_trace(c, inst, field):
    """ЭТАЛОН карты вставки (Вт/мм²): Льенар по траектории на каждый пиксель (ближняя зона, протяжённый источник,
    sr_trace.power_on_screen) — секунды на поле; для сверки insert_map. None — свет экран не достаёт."""
    import sr_trace as st
    if float(field) == 0.0:
        return None
    tr = _insert_trace(c, inst, field)
    m = st.cull_mask(tr, c["scr"], c["g"], c["cull"]) if len(tr["r"]) else np.zeros(0, bool)
    if not m.any():
        return None
    sub = dict(tr, **{k: tr[k][m] for k in ("r", "t", "acc", "dt")})
    return st.power_on_screen(sub, c["pts"], c["scr"]["n"], c["g"], c["I"], charge=c.get("q_rel", 1.0)).reshape(
        c["mesh"], c["mesh"]) * 1e-6


def _insert_setup(c, inst):
    """Один раз на экран и вставку: траектория при field = 1 в рамке вставки (углы θx, θy, смещения x, y, ускорения
    ax, ay, шаги dt), след оси на экране, якобиан сдвигов J и ядра Льенара точки в центре вставки, смотрящей вдоль
    оси, с единичным ускорением вдоль U, V и (U+V)/√2 — на сетке сдвигов ±(m−1) пикселя вокруг следа оси, СРЕДНИЕ
    ПО ПИКСЕЛЮ (подсетка: шаг ≤ четверти ширины картины точки 1/γ·D) — картина точки бывает уже пикселя, а
    свёртка с отсчётом в одной точке завысила бы мощность."""
    import sr_trace as st
    d = c["ins"][inst]
    if "setup" in d:
        return d["setup"]
    scr, m = c["scr"], c["mesh"]
    C, A, U, V = d["C"], d["A"], d["U"], d["V"]
    tr = _insert_trace(c, inst, 1.0)
    out = None
    an = float(np.dot(A, scr["n"]))
    if len(tr["r"]) and an:
        t, r, acc = tr["t"], tr["r"] - C, tr["acc"]
        ta = t @ A
        D = float(np.dot(scr["C"] - C, scr["n"]) / an)               # от центра вставки до плоскости экрана по оси
        u0, v0 = _on_screen(scr, A, C - scr["C"])                    # след оси на экране
        Ju, Jv = _on_screen(scr, A, U), _on_screen(scr, A, V)
        pu, pv = scr["w"] / 1e3 / (m - 1), scr["h"] / 1e3 / (m - 1)
        k = np.arange(-(m - 1), m)
        wpt = abs(D) / c["g"]                                        # ширина картины точки на экране, м
        nu, nv = (max(1, int(math.ceil(4.0 * p / wpt))) for p in (pu, pv))
        su = (np.arange(nu) + 0.5) / nu - 0.5                        # подсетка внутри пикселя
        sv = (np.arange(nv) + 0.5) / nv - 0.5
        QU, QV = np.meshgrid((k[:, None] + su[None, :]).ravel() * pu, (k[:, None] + sv[None, :]).ravel() * pv,
                             indexing="ij")
        pts = (scr["C"][None, None, :] + (u0 + QU)[..., None] * scr["u"][None, None, :]
               + (v0 + QV)[..., None] * scr["v"][None, None, :]).reshape(-1, 3)
        box = lambda G: G.reshape(2 * m - 1, nu, 2 * m - 1, nv).mean(axis=(1, 3))
        ax, ay = acc @ U, acc @ V
        ker = {}
        for name, vec, need in (("uu", U, True), ("vv", V, bool(np.any(ay))), ("pp", (U + V) / math.sqrt(2.0),
                                                                              bool(np.any(ax * ay)))):
            if need:
                one = dict(r=C[None, :], t=A[None, :], acc=vec[None, :], dt=np.ones(1))
                ker[name] = box(st.power_on_screen(one, pts, scr["n"], c["g"], c["I"],
                                                   charge=c.get("q_rel", 1.0)).reshape(
                    (2 * m - 1) * nu, (2 * m - 1) * nv))
        if "pp" in ker:                                              # смешанное: (2·G(U+V)/√2 − G_UU − G_VV)/2
            ker["uv"] = ker.pop("pp") - 0.5 * (ker["uu"] + ker["vv"])
        out = dict(tx=(t @ U) / ta, ty=(t @ V) / ta, x=r @ U, y=r @ V, ax=ax, ay=ay, dt=tr["dt"], D=D,
                   J=np.array([[Ju[0], Jv[0]], [Ju[1], Jv[1]]]), u0=u0, v0=v0, pu=pu, pv=pv, ker=ker)
    d["setup"] = out
    return out


def _fast_len(n):
    """Наименьшая длина ≥ n вида 2^a·3^b·5^c — быстрое БПФ."""
    best = None
    p2 = 1
    while p2 < 2 * n:
        p3 = p2
        while p3 < 2 * n:
            p5 = p3
            while p5 < n:
                p5 *= 5
            best = p5 if best is None or p5 < best else best
            p3 *= 3
        p2 *= 2
    return best


def _deposit(cu, cv, w, m):
    """Веса w в узлы (билинейно) сетки индексов центров [−(m−1), 2(m−1)] по обеим осям; дальше — ядро не достаёт."""
    n = 3 * m - 2
    H = np.zeros((n, n))
    iu, iv = np.floor(cu).astype(np.int64), np.floor(cv).astype(np.int64)
    fu, fv = cu - iu, cv - iv
    for du, dv, ww in ((0, 0, (1 - fu) * (1 - fv)), (1, 0, fu * (1 - fv)), (0, 1, (1 - fu) * fv), (1, 1, fu * fv)):
        a, b = iu + du + (m - 1), iv + dv + (m - 1)
        ok = (a >= 0) & (a < n) & (b >= 0) & (b < n)
        np.add.at(H, (a[ok], b[ok]), (w * ww)[ok])
    return H


def insert_map(c, inst, field):
    """Карта вставки inst на экране при множителе поля field (Вт/мм²) — БЫСТРО (мс на поле): траектория при field = 1
    один раз; при field углы и смещения траектории ×field, ускорения² ×field² (жёсткий край: кривизна ∝ полю) —
    карта = свёртка гистограммы следов направлений на экране с ядром Льенара точки (по квадратичной форме ускорения:
    U, V, смешанное). Приближение — источник точечный по длине вставки (свет из её центра; у ондулятора длиной L на
    расстоянии D поправка ~L/D к форме краёв), углы малы; значения — средние по пикселю (мощность пикселя / его
    площадь); сверка с эталоном insert_map_trace — тест. None — свет экран не достаёт (или поля нет)."""
    f = float(field)
    q = _insert_setup(c, inst)
    if q is None or f == 0.0:
        return None
    m = c["mesh"]
    hw, hh = c["scr"]["w"] / 2e3, c["scr"]["h"] / 2e3
    su, sv = q["J"] @ np.vstack([f * (q["x"] + q["D"] * q["tx"]), f * (q["y"] + q["D"] * q["ty"])])
    cu = (q["u0"] + su + hw) / q["pu"]                               # центры картин точек — в индексах пикселей
    cv = (q["v0"] + sv + hh) / q["pv"]
    n = _fast_len(5 * m - 4)                                          # линейная свёртка (3m−2) ⊛ (2m−1)
    if "kerF" not in q:
        q["kerF"] = {k: np.fft.rfft2(G, s=(n, n)) for k, G in q["ker"].items()}
    acc = None
    for name, w in (("uu", q["ax"] ** 2), ("vv", q["ay"] ** 2), ("uv", 2.0 * q["ax"] * q["ay"])):
        if name not in q["ker"]:
            continue
        H = _deposit(cu, cv, f * f * w * q["dt"], m)
        F = np.fft.rfft2(H, s=(n, n)) * q["kerF"][name]
        acc = F if acc is None else acc + F
    S = np.fft.irfft2(acc, s=(n, n))[2 * (m - 1):3 * (m - 1) + 1, 2 * (m - 1):3 * (m - 1) + 1].copy()
    S *= 1e-6                                                         # Вт/м² → Вт/мм²
    return S if np.any(S > 0) else None


def _beam_shift(S, scr, axis, u, v, st, D):
    """Карта источника S, сдвинутая центром и углом пучка серии у источника (изображение центра на экране
    x + D·x′, y + D·y′ вдоль осей источника u, v) и размытая его размером (ковариация изображения cxx, cyy, cxy)."""
    if st is None:
        return S
    vec = (st["x"] + D * st["xp"]) * u + (st["y"] + D * st["yp"]) * v
    S = shift_map(S, scr, *_on_screen(scr, axis, vec))
    if st.get("cxx") or st.get("cyy"):
        Ju, Jv = _on_screen(scr, axis, u), _on_screen(scr, axis, v)
        J = np.array([[Ju[0], Jv[0]], [Ju[1], Jv[1]]])
        Cb = np.array([[st["cxx"], st.get("cxy", 0.0)], [st.get("cxy", 0.0), st["cyy"]]])
        S = gauss_blur(S, scr, J @ Cb @ J.T)
    return S


def series_power_map(lattice, screen_id, gaps, fields=None, mesh=61, beam=None, default_gap=5.0, cull=40.0,
                     profiles=None):
    """Карта ПЛОТНОСТИ МОЩНОСТИ любого экрана на СЕРИЮ (доска): сумма всех источников, чей свет достаёт экран, —
      ондуляторы-класс: точечный эмиттер с угловой мощностью Льенара по их зазорам gaps {gid: мм};
      вставки DeviceType с изгибами: Льенар по траектории через их полюса при field из fields {экземпляр: f}
        (кэш по field);
      диполи (цепочки модулей): точные карты по траектории (мягкий край) — один раз на экран.
    beam(insts, D) → None (проектная орбита, точечный пучок) или dict(x, xp, y, yp — центр и угол пучка у источника в
    его осях, м и рад; cxx, cyy, cxy — ковариация изображения пучка на расстоянии D, м²): каждый источник сдвигается
    по СВОЕМУ пучку (ондулятор — поворот эмиттера, вставка и диполь — сдвиг карты на x + D·x′), ондуляторы и вставки
    размываются размером пучка (у диполей веер ≫ пучка — без размытия). Возврат — сводка (S Вт/мм², extent, peak,
    total, und_W — ондуляторы и вставки, bend_W, n_bend, cu, cv, ru, rv) + illuminators [(gid, зазор)], inserts
    [(экземпляр, field)], chains, D, kind, beam {источник: что взято у пучка}; None — экран не построить."""
    c = series_context(lattice, screen_id, mesh, cull, profiles=profiles)
    if c is None:
        return None
    scr = c["scr"]
    m = c["mesh"]
    S = np.zeros((m, m))
    ill, inl, used = [], [], {}
    for gid, (P, axis, u, v) in c["frames"].items():          # ондуляторы-класс
        gap = float(gaps.get(gid, default_gap))
        p = und_params(lattice, gid)
        din = c["ins"].get(gid)
        if din is not None and din.get("profile") is not None and din["profile"].kind != "hard_edge":
            # класс с профилем поля: как вставка — траектория по полюсам и профилю (амплитуда × масштаб зазора)
            F = float(sr.B0_of_gap(gap, p) / float(p.B0_ref))
            Si = insert_map(c, gid, F)
            if Si is None:
                continue
            D = float(np.dot(scr["C"] - din["C"], din["A"]))
            sb = beam(din["insts"], D) if beam is not None else None
            S += _beam_shift(Si, scr, din["A"], din["U"], din["V"], sb, D)
            ill.append((gid, gap))
            used[gid] = sb
            continue
        B0, K, P_tot, Pd0, sig = power_params(gap, p)
        em = dict(gid=gid, P=P, axis=axis, u=u, v=v, tab=sr.angular_power_cached(K, p), Pd0=Pd0, sig=sig)
        if not find_illuminators(scr, {gid: em}):
            continue
        D = float(np.linalg.norm(scr["C"] - P))
        st = beam(c["groups"][gid], D) if beam is not None else None
        if st is not None:                               # центр и угол пучка: сдвиг и поворот рамки эмиттера
            a2 = _unit(axis + st["xp"] * u + st["yp"] * v)
            u2 = _unit(u - np.dot(u, a2) * a2)
            em = dict(em, P=P + st["x"] * u + st["y"] * v, axis=a2, u=u2, v=np.cross(a2, u2))
        Si = footprint(scr, [em], m)["S"]
        if st is not None and (st.get("cxx") or st.get("cyy")):
            Ju, Jv = _on_screen(scr, em["axis"], u), _on_screen(scr, em["axis"], v)
            J = np.array([[Ju[0], Jv[0]], [Ju[1], Jv[1]]])
            Cb = np.array([[st["cxx"], st.get("cxy", 0.0)], [st.get("cxy", 0.0), st["cyy"]]])
            Si = gauss_blur(Si, scr, J @ Cb @ J.T)
        S += Si
        ill.append((gid, gap))
        used[gid] = st
    for inst, d in c["ins"].items():                      # вставки DeviceType с изгибами
        if d.get("cls"):                                  # ондулятор-класс с профилем — уже посчитан выше
            continue
        f = float((fields or {}).get(inst, 1.0))
        Si = insert_map(c, inst, f)
        if Si is None:
            continue
        D = float(np.dot(scr["C"] - d["C"], d["A"]))
        st = beam(d["insts"], D) if beam is not None else None
        S += _beam_shift(Si, scr, d["A"], d["U"], d["V"], st, D)
        inl.append((inst, f))
        used[inst] = st
    und_W = float(S.sum() * 1e6 * c["cell"])
    Sb = np.zeros((m, m))
    for ch in c["chains"]:                                # диполи: свой пучок у модуля отбора
        st = beam([ch["iid"]], ch["D"]) if beam is not None else None
        if st is not None:
            st = dict(st, cxx=0.0, cyy=0.0, cxy=0.0)
        Sb += _beam_shift(ch["S"], scr, ch["t"], ch["u"], ch["v"], st, ch["D"])
        used[ch["name"]] = st
    bend_W = float(Sb.sum() * 1e6 * c["cell"])
    S = S + Sb
    if scr["src"] in c["frames"]:
        D = float(np.linalg.norm(scr["C"] - c["frames"][scr["src"]][0]))
    else:
        D = float(scr["D"]) if scr.get("D") else None
    return _summary(S, scr, dict(und_W=und_W, bend_W=bend_W, n_bend=len(c["chains"]), illuminators=ill,
                                 inserts=inl, chains=[ch["name"] for ch in c["chains"]], src=scr["src"], D=D,
                                 kind=scr.get("mode", "axis"), beam=used))


# ─────────────────────────── спектр точки экрана по пучку серии ───────────────────────────
def _point_spectrum_source(c, lattice, gaps, fields):
    """Источник для спектра точки: scr["src"], а если экран привязан к дрейфу (src не группа источника) —
    ближайший ондулятор/вставка, чей свет достаёт экран. None — источник не найден."""
    src = str(c["scr"].get("src") or "")
    if src in c["frames"] or src in c["ins"]:
        return src
    key = (src,
           tuple(sorted((str(k), float(v)) for k, v in (gaps or {}).items())),
           tuple(sorted((str(k), float(v)) for k, v in (fields or {}).items())))
    cache = c.setdefault("_point_source_cache", {})
    if key in cache:
        return cache[key]
    scr = c["scr"]
    cands = []
    for gid in c["frames"]:                               # ондуляторы-класс, чей свет достаёт экран
        gap = float((gaps or {}).get(gid, 5.0))
        p = und_params(lattice, gid)
        em = make_emitters({gid: c["groups"][gid]}, c["ci"], c["byid"], gap, p=p)
        if gid in em and find_illuminators(scr, {gid: em[gid]}):
            P = c["frames"][gid][0]
            cands.append((float(np.linalg.norm(scr["C"] - P)), gid))
    for inst, d in c["ins"].items():                      # вставки DeviceType (класс с профилем — уже в frames)
        if inst in c["frames"] or d.get("cls"):
            continue
        f = float((fields or {}).get(inst, 1.0))
        if abs(f) < 1e-12:
            continue
        if insert_map(c, inst, f) is not None:
            P = np.asarray(d["C"], float)
            cands.append((float(np.linalg.norm(scr["C"] - P)), inst))
    out = min(cands)[1] if cands else None
    cache[key] = out
    return out


def _insert_spectrum_model(c, inst, field, g, E, ppp=64, per_period=32.0, particle=None):
    """Одноэлектронный спектр вставки DeviceType по траектории её полюсов при множителе field:
    (tr, scale, E1, K_eff, p) или None. Период и число периодов — из геометрии полюсов (плоский ондулятор:
    знаки изгибов чередуются), K_eff = γ·max|наклон|; шкала — калибровка идеальной траектории с теми же K_eff,
    λ_u, N (единица «сырого» интеграла), поэтому «пила» и концевые полюса остаются в форме спектра."""
    from types import SimpleNamespace
    from undulator_field import trajectory, calibrate
    d = c["ins"][inst]
    mods = d["mods"]
    if len(mods) < 4:
        return None
    signs = np.sign([float(m["theta0"]) for m in mods])
    if np.any(signs == 0.0) or np.any(signs[1:] * signs[:-1] >= 0.0):
        return None                                               # не плоский знакопеременный ондулятор
    Cc = np.array([m["C"] for m in mods], float)
    s = (Cc - Cc[0]) @ np.asarray(d["A"], float)
    n_poles = len(mods)
    lam_u = float(2.0 * (s[-1] - s[0]) / (n_poles - 1))
    N = int(n_poles // 2)
    if not (lam_u > 0.0 and N > 0):
        return None
    trc = _insert_trace(c, inst, field)
    if trc is None or not len(trc.get("r", ())) or "nstep" not in trc:
        return None
    Aaxis = np.asarray(d["A"], float)
    U = np.asarray(d["U"], float); V = np.asarray(d["V"], float)
    M = np.stack([U, V, Aaxis], axis=0)                           # строки — локальные оси (x — плоскость колебаний)
    T_all = np.asarray(trc["t_all"], float)
    K_eff = float(g * np.max(np.abs(T_all @ U)))
    if not (K_eff > 0.0):
        return None
    nstep, ds = int(trc["nstep"]), float(trc["ds"])
    stride = max(1, int(round((lam_u / ds) / float(per_period))))    # ~per_period точек на период
    idx = np.arange(0, nstep, stride)
    beta = math.sqrt(1.0 - 1.0 / g ** 2)
    dt1 = ds / (beta * 299792458.0)
    Rg = np.asarray(trc["r_all"], float)[idx] - np.asarray(d["C"], float)
    tr = dict(r=Rg @ M.T, beta=(T_all[idx] @ M.T) * beta,
              t=(idx + 0.5 * stride) * dt1, w=np.full(idx.size, stride * dt1), periodic=False,
              K=K_eff, gamma=g, N=N, lam_u=lam_u, L=lam_u * N)
    p = SimpleNamespace(**{k: getattr(sr.P, k) for k in vars(sr.P) if not k.startswith("_")})
    p.lam_u, p.N, p.L, p.E = lam_u, N, lam_u * N, float(E)         # E machine_E — ГэВ
    p.particle = particle
    scale, E1 = calibrate(trajectory(K_eff, lam_u, N, g, ppp), p)
    return tr, float(scale), float(E1), K_eff, p


def series_point_spectrum(lattice, screen_id, u_mm, v_mm, gaps, fields=None, beam=None, sigE=None,
                          n=600, ppp=64, mesh=31, nang=5, nsig=2.5, profiles=None):
    """Спектр в точке экрана (u, v мм) на СЕРИЮ — по ИСТОЧНИКУ экрана (ондулятор-класс или вставка DeviceType).

    Источник — scr["src"]: у ондулятора-класса зазор из gaps, у вставки множитель поля из fields (при field=1 —
    как в типе). Если задан beam(insts, D) → словарь пучка серии (x, xp, y, yp — центр и угол у источника,
    cxx, cyy, cxy — ковариация изображения пучка на расстоянии D; как в series_power_map): направление на точку
    берётся относительно СМЕЩЁННОГО и ПОВЁРНУТОГО по пучку источника, размытие — ковариацией пучка/D² и σδ
    (sigE; None — модельный p.sig_E). Без beam (или beam(...) → None) — модельный пучок, как раньше
    (undulator_sr.P: β, связь, σδ). Возврат dict(E_keV, flux, u_mm, v_mm, E1_keV, source, kind, live_beam,
    sxp, syp, sigE) или None — источник не ондулятор/вставка (тогда доска идёт прежним маршрутом ScreenRecorder)."""
    from undulator_field import trajectory, amplitude, calibrate, _dirs
    from screen_spectrum import energy_smear, beam_params
    c = series_context(lattice, screen_id, int(mesh), profiles=profiles)
    if c is None:
        return None
    scr = c["scr"]; g = float(c["g"]); E = machine_E(lattice)
    src = _point_spectrum_source(c, lattice, gaps, fields)
    ins_c = c["ins"].get(src) if src in c["frames"] else None
    if src in c["frames"] and ins_c is not None and ins_c.get("cls"):
        # ондулятор-класс с профилем поля: траектория по полюсам и профилю (амплитуда × масштаб зазора)
        P, axis, U, V = (np.asarray(ins_c[k], float) for k in ("C", "A", "U", "V"))
        insts = ins_c["insts"]
        p = und_params(lattice, src)
        gap = float((gaps or {}).get(src, 5.0))
        f = float(sr.B0_of_gap(gap, p) / float(p.B0_ref))
        if abs(f) < 1e-12:
            return None
        got = _insert_spectrum_model(c, src, f, g, E, ppp, particle=c.get("particle"))
        if got is None:
            return None
        tr, scale, E1, K_use, p = got
        kind = "undulator"
        D = float(np.dot(scr["C"] - ins_c["C"], ins_c["A"]))
    elif src in c["frames"]:
        P, axis, U, V = (np.asarray(w, float) for w in c["frames"][src])
        insts = c["groups"][src]
        p = und_params(lattice, src)
        gap = float((gaps or {}).get(src, 5.0))
        K_use = float(sr.K_of_B0(sr.B0_of_gap(gap, p), p))
        tr = trajectory(K_use, p.lam_u, p.N, sr.gamma(p), ppp)
        scale, E1 = calibrate(tr, p)
        kind = "undulator"
        D = float(np.linalg.norm(scr["C"] - P))
    else:
        ins = c["ins"].get(src)
        if ins is None:
            return None
        P, axis, U, V = (np.asarray(ins[k], float) for k in ("C", "A", "U", "V"))
        insts = ins["insts"]
        f = float((fields or {}).get(src, 1.0))
        if abs(f) < 1e-12:
            return None                                           # поле выключено — спектра нет
        got = _insert_spectrum_model(c, src, f, g, E, ppp, particle=c.get("particle"))
        if got is None:
            return None
        tr, scale, E1, K_use, p = got
        kind = "device"
        D = float(np.dot(scr["C"] - ins["C"], ins["A"]))
    st = beam(insts, D) if beam is not None else None
    if st is not None:
        P = P + float(st["x"]) * U + float(st["y"]) * V
        axis = _unit(axis + float(st["xp"]) * U + float(st["yp"]) * V)
        U = _unit(U - float(np.dot(U, axis)) * axis)
        V = np.cross(axis, U)
        cov = np.array([[st["cxx"], st["cxy"]], [st["cxy"], st["cyy"]]], float) / max(D * D, 1e-12)
        sE = float(sigE) if sigE is not None else float(p.sig_E)
    else:
        bp = beam_params(p, p.beta_x, p.beta_y, p.kappa, p.sig_E)
        cov = np.diag([bp["sxp"] ** 2, bp["syp"] ** 2])
        sE = float(bp["sigE"])
    Q = scr["C"] + (u_mm * 1e-3) * scr["u"] + (v_mm * 1e-3) * scr["v"]
    d = Q - P
    dn = float(d @ axis)
    if abs(dn) < 1e-9:
        return None
    thx, thy = float((d @ U) / dn), float((d @ V) / dn)
    gam = sr.gamma(p)
    k2 = 1.0 + 0.5 * K_use ** 2
    e_top = float(sr.harmonic_energy_keV(9, K_use, 0.0, p)) * 1.05
    Es = np.linspace(0.3 * E1, max(e_top, 1.5 * E1), int(n))
    offs = np.linspace(-nsig, nsig, int(nang))
    Z = np.array([(ax, ay) for ax in offs for ay in offs], float)
    w = np.exp(-0.5 * np.sum(Z * Z, axis=1))
    try:
        L = np.linalg.cholesky(cov + 1e-30 * np.eye(2))
    except np.linalg.LinAlgError:
        L = np.diag(np.sqrt(np.maximum(np.diag(cov), 0.0)))
    acc = np.zeros_like(Es)
    for wi, (dx, dy) in zip(w, Z @ L.T):
        tx, ty = thx - dx, thy - dy
        # выше энергии, где при этом угле номер гармоники > 9.45, интеграл не считаем (иначе «частокол»
        # из высоких гармоник при большом угле не разрешить конечным числом точек на период → алиасинг)
        sel = Es <= e_top * k2 / (k2 + (gam * tx) ** 2 + (gam * ty) ** 2)
        if np.any(sel):
            acc[sel] += wi * amplitude(tr, Es[sel], _dirs(tx, ty)[None, :])[0]
    flux = energy_smear(Es, acc / float(w.sum()) * scale, 2.0 * sE)
    return dict(E_keV=Es.tolist(), flux=np.asarray(flux, float).tolist(), u_mm=float(u_mm), v_mm=float(v_mm),
                E1_keV=float(E1), source=src, kind=kind, live_beam=bool(st is not None),
                sxp=float(np.sqrt(max(cov[0, 0], 0.0))), syp=float(np.sqrt(max(cov[1, 1], 0.0))),
                sigE=float(sE))


_TRACE_CTX = {}               # решётка → контекст sr_trace (модули, цепочки, кэш траекторий)
_BEND_TRACES = {}             # (решётка, экран) → траектории цепочек, достающих экран (отсеянные)
_BEND_VIEW = {}               # (решётка, экран, сетка, величина) → карта


def _bend_traces(lattice, scr, cull=40.0):
    """Траектории цепочек диполей (мягкий край по картам поля), достающих экран, — отсеянные под экран."""
    import sr_trace as st
    key = (lat_key(lattice), scr["sid"])
    if key not in _BEND_TRACES:
        lk = lat_key(lattice)
        if lk not in _TRACE_CTX:
            _TRACE_CTX[lk] = st.make_context(lattice if is_machine(lattice) else int(lattice), None, None, 5.0)
        ctx = _TRACE_CTX[lk]
        trs = []
        for ic in st._chain_candidates(ctx, scr, cull):
            tr = st._chain_trace(ctx, ic, True)
            m = st.cull_mask(tr, scr, ctx["g"], cull)
            if m.any():
                trs.append(dict(tr, **{k: tr[k][m] for k in ("r", "t", "acc", "dt")}))
        _BEND_TRACES[key] = (ctx, trs)
    return _BEND_TRACES[key]


def bend_view(lattice, screen_id, mesh=121, quantity="power"):
    """Карта экрана у ДИПОЛЯ для кокпита — по траектории электрона (точный режим sr_trace: протяжённый источник,
    мягкий край по картам поля), без стыков вееров быстрого режима. От живого состояния не зависит — считается
    один раз на (экран, сетка, величина). «power» — Вт/мм² (footprint_accurate, эффекты extended+fringe);
    «flux» — ф/с/мрад²/0.1%BW на ε_c центрального модуля. Возврат dict(S, extent, peak, [total, n_bend, cu, cv],
    ec, dev, D) или None."""
    key = (lat_key(lattice), str(screen_id), int(mesh), str(quantity))
    if key in _BEND_VIEW:
        return _BEND_VIEW[key]
    import sr_trace as st
    c = live_context(lattice, screen_id)
    if c is None or "bend" not in (c["scr"].get("mode"), c["scr"].get("kind")):
        return None
    scr = c["scr"]
    ctx, trs = _bend_traces(lattice, scr)
    ec0 = float(scr.get("ec") or (max(f["ec"] for f in c["fans"]) if c["fans"] else 0.0))
    if quantity == "power":
        fp = st.footprint_accurate(scr, ctx, "extended,fringe", int(mesh), undulators=False)
        res = dict(S=fp["S"], extent=fp["extent"], peak=fp["peak"], total=fp["total"], bend_W=fp["bend_W"],
                   und_W=0.0, n_bend=len(fp["chains"]), cu=fp["cu"], cv=fp["cv"])
    else:
        res = st.trace_flux_map(trs, scr, ec0, int(mesh))
    res.update(ec=ec0, dev=scr.get("dev", ""), D=scr.get("D"))
    _BEND_VIEW[key] = res
    return res


def bend_spectrum(lattice, screen_id, u_mm, v_mm, n=400):
    """Сплошной спектр в точке экрана у диполя по траектории (та же модель, что карта bend_view)."""
    import sr_trace as st
    c = live_context(lattice, screen_id)
    if c is None or "bend" not in (c["scr"].get("mode"), c["scr"].get("kind")):
        return None
    ctx, trs = _bend_traces(lattice, c["scr"])
    return st.trace_point_spectrum(trs, c["scr"], u_mm, v_mm, n)


def save_png(scr, fp, path, gap, calc="fast"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(4.4, 3.8))
    im = ax.imshow(fp["S"].T, origin="lower", extent=fp["extent"], aspect="equal", cmap="inferno")
    ax.plot(fp["cu"], fp["cv"], "+", color="cyan", ms=10, mew=1.5)
    ax.set_xlabel("u (горизонт.), мм"); ax.set_ylabel("v (верт.), мм")
    ax.set_title(f"{scr['sid']} ← {scr['src']}  (зазор {gap:g} мм, {'точный' if calc == 'accurate' else 'быстрый'})\n"
                 f"пик {fp['peak']:.1f} Вт/мм²,  перехвачено {fp['total']:.0f} Вт", fontsize=9)
    cb = fig.colorbar(im, ax=ax, shrink=0.85); cb.set_label("Вт/мм²", fontsize=8)
    fig.tight_layout(); fig.savefig(path, dpi=120); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="анализ фотонных экранов: автопоиск осветителей + мощность")
    ap.add_argument("--lattice", type=int, default=27)
    ap.add_argument("--ws", default=None, help="папка возмущённой машины (tables/lattice_configs.csv); иначе номинал")
    ap.add_argument("--gap", type=float, default=5.0, help="зазор всех ондуляторов, мм")
    ap.add_argument("--mesh", type=int, default=161, help="сетка экрана (точек на сторону)")
    ap.add_argument("--cone-cut", type=float, default=6.0, help="порог видимости в σ_θ конуса (только --model gauss)")
    ap.add_argument("--model", choices=["lienard", "gauss"], default="lienard",
                    help="угловая мощность ИД: точная (Льенар) или прежний круглый гаусс")
    ap.add_argument("--no-bends", action="store_true", help="не добавлять веера диполей")
    ap.add_argument("--source", choices=["orbit", "magnet"], default="orbit",
                    help="направление света: по замкнутой орбите электрона (физично) или по рамке железа (прежнее)")
    ap.add_argument("--correct", action="store_true", help="с --source orbit: сначала скорректировать орбиту (SVD)")
    ap.add_argument("--no-png", action="store_true")
    ap.add_argument("--calc", choices=["fast", "accurate"], default="fast",
                    help="fast — точечный эмиттер (как раньше); accurate — Льенар по траектории (sr_trace), медленно")
    ap.add_argument("--effects", default="all",
                    help="эффекты точного режима: all | none | список extended,poles,fringe,beam | all,-beam")
    ap.add_argument("--breakdown", action="store_true", help="точный режим: вклад каждого эффекта (счёт ×~3)")
    ap.add_argument("--ppp", type=int, default=64, help="точный режим: точек траектории на период ИД")
    ap.add_argument("--cull", type=float, default=40.0,
                    help="точный режим: отсев точек траектории, не достающих экран с запасом cull/γ (0 — без отсева)")
    ap.add_argument("--emit-x", type=float, default=sr.P.emit_x, help="точный режим: εx, м·рад (допущение)")
    ap.add_argument("--kappa", type=float, default=sr.P.kappa, help="точный режим: связь εy/εx (допущение)")
    ap.add_argument("--sigE", type=float, default=sr.P.sig_E, help="точный режим: σδ (допущение)")
    a = ap.parse_args()

    groups = load_groups(a.lattice)
    screens = load_screens(a.lattice)
    ci, byid = load_lattice(a.lattice, a.ws)
    B0, K, P_tot, Pd0, sig = power_params(a.gap)
    et = None
    if a.source == "orbit":
        import electron_source as es
        et = es.electron_track(a.lattice, a.ws, a.correct)
    emit = make_emitters(groups, ci, byid, a.gap, a.model, et)   # эмиттер на устройство
    poles = set().union(*groups.values()) if groups else set()

    ctx = None
    if a.calc == "accurate":
        import sr_trace as st
        st.parse_effects(a.effects)                              # проверка списка до долгого счёта
        ctx = st.make_context(a.lattice, a.ws, et, a.gap, ppp=a.ppp, ci=ci, byid=byid, groups=groups)

    os.makedirs(RESDIR, exist_ok=True)
    tag = "номинал" if not a.ws else os.path.basename(a.ws.rstrip("/\\"))
    print(f"решётка {a.lattice} [{tag}]: зазор {a.gap:g} мм → B0={B0:.3f} Т, K={K:.3f}; "
          f"устройство: P={P_tot:.0f} Вт, пик {Pd0/1e9:.1f} кВт/мрад²; модель ИД: {a.model}"
          + ("" if a.model == "lienard" else f" (σ_θ={sig*1e3:.3f} мрад)")
          + ("; веера диполей: выкл." if a.no_bends else "; веера диполей: вкл."))
    src_txt = ("по рамке железа" if et is None else
               f"по орбите электрона{' после коррекции' if et['corrected'] else ''} "
               f"(в рамках магнитов rms x={et['rms_x']*1e6:.2f}, y={et['rms_y']*1e6:.2f} мкм)")
    print(f"  источник света: {src_txt}")
    if ctx is not None:
        print(f"  режим: ТОЧНЫЙ (Льенар по траектории), эффекты {','.join(sorted(st.parse_effects(a.effects))) or '—'}; "
              f"εx={a.emit_x:.3g} м·рад, κ={a.kappa:g}, σδ={a.sigE:g} (допущения); ppp={a.ppp}, cull={a.cull:g}/γ")
    print(f"  экранов: {len(screens)}; эмиттеров-ондуляторов: {len(emit)}\n")
    hdr = ["lattice_id", "screen_id", "source_ref", "n_illum", "illuminators", "gap_mm",
           "peak_W_mm2", "total_W", "centroid_u_mm", "centroid_v_mm", "rms_u_mm", "rms_v_mm",
           "und_W", "bend_W", "n_bend", "model", "calc"]
    out_rows = []
    for scr in screens:
        found = find_illuminators(scr, emit, a.cone_cut)          # АВТОПОИСК: кто светит на этот экран
        bends = [] if a.no_bends else find_bends(scr, ci, byid, poles, et=et)
        emitters = [emit[g] for g in found]
        if not emitters and not bends and ctx is None:
            print(f"  {scr['sid']:12s} ← {scr['src']}: НЕТ осветителей (конус и веера мимо экрана)")
            out_rows.append([a.lattice, scr["sid"], scr["src"], 0, "", f"{a.gap:g}", 0, 0, 0, 0, 0, 0,
                             0, 0, 0, a.model, a.calc])
            continue
        fp = footprint(scr, emitters, a.mesh, bends)
        model = a.model
        if ctx is not None:                                      # быстрый — для сравнения, в CSV/PNG — точный
            fast = fp
            fp = st.footprint_accurate(scr, ctx, a.effects, a.mesh, a.cull, a.emit_x, a.kappa, a.sigE, a.breakdown)
            found = fp["illuminators"]; model = "lienard-trace"
        png = os.path.join(RESDIR, f"L{a.lattice}_{scr['sid']}{'' if not a.ws else '_pert'}"
                                   f"{'_acc' if ctx is not None else ''}.png")
        if not a.no_png:
            save_png(scr, fp, png, a.gap, a.calc)
        bend_txt = f" + {fp['n_bend']} диполь(ей) {fp['bend_W']:.0f} Вт" if fp["n_bend"] else ""
        print(f"  {scr['sid']:12s} ← {scr['src']}  осветит.: {','.join(found) or '—'}{bend_txt}  "
              f"пик {fp['peak']:7.1f} Вт/мм²  перехвач. {fp['total']:6.0f} Вт  "
              f"центроид ({fp['cu']:+.3f},{fp['cv']:+.3f}) мм  σ=({fp['ru']:.2f},{fp['rv']:.2f}) мм")
        if ctx is not None:
            print(f"      быстрый: пик {fast['peak']:7.2f} Вт/мм², перехв. {fast['total']:7.1f} Вт; " + st.compare_line(fast, fp))
            if fp.get("chains"):
                print(f"      цепочки диполей: {', '.join(fp['chains'])}")
            for line in st.breakdown_lines(fp):
                print(line)
        out_rows.append([a.lattice, scr["sid"], scr["src"], len(found), ",".join(found), f"{a.gap:g}",
                         f"{fp['peak']:.4f}", f"{fp['total']:.3f}", f"{fp['cu']:.5f}", f"{fp['cv']:.5f}",
                         f"{fp['ru']:.5f}", f"{fp['rv']:.5f}", f"{fp['und_W']:.3f}", f"{fp['bend_W']:.3f}",
                         fp["n_bend"], model, a.calc])

    rp = os.path.join(RESDIR, f"screen_readings_L{a.lattice}{'' if not a.ws else '_pert'}"
                              f"{'_acc' if ctx is not None else ''}.csv")
    with open(rp, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter=";"); w.writerow(hdr); w.writerows(out_rows)
    print(f"\n[OK] {rp}")
    if not a.no_png:
        print(f"[OK] карты PNG → {RESDIR}")


if __name__ == "__main__":
    main()
