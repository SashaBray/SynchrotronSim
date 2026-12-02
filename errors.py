# -*- coding: utf-8 -*-
"""Ошибки установки: рассогласование положения/ориентации магнитов и ошибки силы поля.

Ядро (C++ и Python) уже трекает решётку по геометрии x/y/z/yaw/pitch/roll (Tait–Bryan, pitch/roll —
установочные наклоны) и полям mat_* из lattice_configs. Значит смоделировать ошибки = сгенерировать
ВОЗМУЩЁННУЮ lattice_configs и стравить её ядру. Здесь:
  • load_tolerances — допуски (СКО) по типу магнита из workspace/tables/element_errors.csv;
  • perturbed_workspace — на заданном seed рисует гауссовы отклонения на КАЖДЫЙ экземпляр, сдвигает
    его в ЛОКАЛЬНОЙ рамке (u,v,axis), поворачивает, масштабирует поля, и пишет отдельную рабочую папку
    (tables/lattice_configs.csv + копии element_connectivity/particle_groups), путь которой передаётся
    в ring_cpp.CppRing(ws=...). Реальная БД не трогается.

Допуски задаются СКО (амплитуда): сдвиги dx/dy/dz [м], повороты dyaw/dpitch/droll [рад], ошибка поля
field_pct [%]. Распределение — гаусс с обрезкой по cutoff·σ. Ошибка поля — ОДИН множитель (1+δ) на
магнит (ошибка возбуждения: все мультиполи экземпляра меняются согласованно).
"""
import csv
import os
import shutil

import numpy as np

# СЕКТОРНАЯ модель обязательна (дуга диполей, бит-в-бит elegant/C++). matrix_tracker читает SS_SECTOR на
# импорте, поэтому выставляем ДО импорта — иначе включится боксовая модель (хорда) и геометрия разойдётся
# с C++-ядром (страж «геометрия разошлась»). То же делает ring_analysis.
os.environ.setdefault("SS_SECTOR", "1")
import matrix_tracker as mt                                   # frame(yaw,pitch,roll) — единый источник рамки

TB = os.path.join("workspace", "tables")
TOL_COLS = ("dx", "dy", "dz", "dyaw", "dpitch", "droll", "field_pct")
# колонки геометрии/полей в lattice_configs, которые возмущаем
_GEO = ("x", "y", "z", "yaw", "pitch", "roll")
_FIELD = ("mat_B", "mat_G", "mat_S", "mat_O", "mat_Gv") + tuple(mt.SKEW_COLUMNS)   # и скью-столбцы (если есть)
# таблицы рабочей папки, которые читает ядро (pipe берёт их из ws/tables, без отката на основную БД)
_WS_TABLES = ("element_connectivity.csv", "particle_groups.csv", "rf_cavities.csv", "pulsed_kickers.csv",
              "kicker_timing.csv", "apertures.csv", "multipoles.csv", "element_params.csv", "waveforms.csv",
              "rf_modulation.csv")


def load_tolerances(path=None):
    """Допуски по типу магнита: {kind: {dx, dy, dz, dyaw, dpitch, droll, field_pct}} (float, СИ/%)."""
    path = path or os.path.join(TB, "element_errors.csv")
    out = {}
    with open(path, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter=";"):
            k = (r.get("kind") or "").strip()
            if not k:
                continue
            out[k] = {c: float(r[c]) for c in TOL_COLS if r.get(c) not in (None, "")}
    return out


def _trunc_normal(rng, sigma, cutoff):
    """Одно гауссово число с СКО sigma, обрезанное на ±cutoff·sigma (0 при sigma=0)."""
    if not sigma:
        return 0.0
    while True:
        v = rng.normal(0.0, sigma)
        if abs(v) <= cutoff * sigma:
            return v


def _rotate(vec, axis, ang):
    """Поворот вектора vec вокруг единичной оси axis на угол ang (Родригес)."""
    import math
    vec = np.asarray(vec, float); axis = np.asarray(axis, float)
    c, s = math.cos(ang), math.sin(ang)
    return vec * c + np.cross(axis, vec) * s + axis * float(np.dot(axis, vec)) * (1.0 - c)


def _angles_from_frame(axis, uhat):
    """Глобальные (yaw, pitch, roll), согласованные с mt.frame, из ортонормальной тройки.
    Ось зависит только от yaw/pitch; roll берём по развороту uhat относительно бескреновой тройки."""
    import math
    yaw = math.atan2(axis[1], axis[0])
    pitch = -math.asin(max(-1.0, min(1.0, axis[2])))
    _, u2, v2 = mt.frame(yaw, pitch, 0.0)                       # бескреновая тройка тех же yaw/pitch
    roll = math.atan2(float(np.dot(uhat, v2)), float(np.dot(uhat, u2)))
    return yaw, pitch, roll


def _draw_element(rng, t, cutoff):
    """Случайные ошибки одного магнита (порядок розыгрыша неизменен: dx,dy,dz,dyaw,dpitch,droll,поле)."""
    d = {c: _trunc_normal(rng, t.get(c, 0), cutoff) for c in ("dx", "dy", "dz", "dyaw", "dpitch", "droll")}
    fpct = t.get("field_pct", 0)
    d["field"] = _trunc_normal(rng, fpct / 100.0, cutoff) if fpct else 0.0
    return d


def _ring_rows(rows, ci, lattice):
    """Индексы строк решётки lattice в порядке файла (= порядок кольца у импортированных решёток)."""
    li = ci["lattice_id"]
    return [k for k in range(1, len(rows)) if rows[k] and rows[k][li] == str(lattice)]


def _element_of(rows, ci, idx):
    """Номер ЭЛЕМЕНТА кольца для каждой строки idx (и вид элемента): подряд идущие строки в одной точке совместимого
    вида — обмотки одного магнита, ядро склеивает их в один элемент (matrix_tracker.build_line). У решётки без
    обмоток (реш. 26) элемент = строка."""
    elem, kinds = [], []
    p0 = None; k0 = ""
    for k in idx:
        r = rows[k]
        p = (r[ci["x"]], r[ci["y"]], r[ci["z"]]); kn = r[ci["kind"]].strip()
        if p0 is not None and p == p0 and (not kn or not k0 or kn == k0):
            k0 = k0 or kn; kinds[-1] = k0
        else:
            p0, k0 = p, kn; kinds.append(k0)
        elem.append(len(kinds) - 1)
    return elem, kinds


def _gaps(rows, ci, idx):
    """Промежуток [м] от конца строки idx[k] до начала idx[k+1] (по кругу): |центр−центр| − (L₁+L₂)/2."""
    P = np.array([[float(rows[k][ci[a]] or 0) for a in ("x", "y", "z")] for k in idx])
    L = np.array([float(rows[k][ci["eff_length"]] or 0) for k in idx])
    nxt = np.roll(np.arange(len(idx)), -1)
    return np.linalg.norm(P[nxt] - P, axis=1) - 0.5 * (L + L[nxt]), P, L


def _runs(breaks, n):
    """Связные отрезки 0..n−1 по кругу, разорванные после позиций k, где breaks[k] (последний ↔ первый — тоже)."""
    if not np.any(breaks):
        return [list(range(n))]
    start = int(np.argmax(breaks)) + 1                          # начинаем сразу после первого разрыва
    out, cur = [], []
    for j in range(n):
        k = (start + j) % n
        cur.append(k)
        if breaks[k]:
            out.append(cur); cur = []
    if cur:
        out.append(cur)
    return out


def _read_rows(path=None):
    with open(path or os.path.join(TB, "lattice_configs.csv"), encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f, delimiter=";"))


def magnet_bodies(lattice, min_gap=1e-3, skip=(), path=None):
    """Магнит из нескольких модулей (DL1A_1…5, DQ2C_1A/1B, SBM_1/2 …) = ОДНО тело: подряд идущие строки одного
    вида без промежутка (≤ min_gap). Возврат [[instance_id, …], …] — только многомодульные тела.
    skip — instance_id, не входящие ни в одно тело (полюса ондуляторов)."""
    rows = _read_rows(path)
    ci = {c: i for i, c in enumerate(rows[0])}
    idx = _ring_rows(rows, ci, lattice)
    g, _, _ = _gaps(rows, ci, idx)
    kind = [rows[k][ci["kind"]].strip() for k in idx]
    iid = [rows[k][ci["instance_id"]] for k in idx]
    n = len(idx); skip = set(skip)
    brk = np.array([g[j] > min_gap or kind[j] != kind[(j + 1) % n] or iid[j] in skip or iid[(j + 1) % n] in skip
                    for j in range(n)])
    return [[iid[j] for j in run] for run in _runs(brk, n) if len(run) > 1 and iid[run[0]] not in skip]


def girders_by_gap(lattice, min_gap=0.3, skip=(), path=None):
    """Опоры (girders) без чертежей — по промежуткам: подряд идущие строки решётки без промежутка > min_gap стоят
    на одной опоре. skip (полюса ондуляторов) рвут опору и на опоры не попадают. Возврат [[instance_id, …], …]
    в порядке кольца. Это ПРЕДПОЛОЖЕНИЕ о компоновке (реш. 26: 5 опор на ячейку при 0,3 м); точнее — таблица
    из КД."""
    rows = _read_rows(path)
    ci = {c: i for i, c in enumerate(rows[0])}
    idx = _ring_rows(rows, ci, lattice)
    g, _, _ = _gaps(rows, ci, idx)
    iid = [rows[k][ci["instance_id"]] for k in idx]
    n = len(idx); skip = set(skip)
    brk = np.array([g[j] > min_gap or iid[j] in skip or iid[(j + 1) % n] in skip for j in range(n)])
    return [[iid[j] for j in run] for run in _runs(brk, n) if iid[run[0]] not in skip]


def element_shifts(lattice, ws, path0=None):
    """ИСТИННЫЙ поперечный сдвиг центра каждого магнита решётки (опора + собственный) в НОМИНАЛЬНОЙ рамке
    элемента: (dx, dy) [м] по ЭЛЕМЕНТАМ кольца (обмотки одного магнита — одна запись, индекс = индекс ring.mags) —
    разность центров ws/tables/lattice_configs.csv и исходной таблицы, спроецированная на uhat/vhat. Для
    валидации и для предполагаемого BBA (diagnostics), не для инференса."""
    r0 = _read_rows(path0)
    r1 = _read_rows(os.path.join(ws, "tables", "lattice_configs.csv"))
    c0 = {c: i for i, c in enumerate(r0[0])}; c1 = {c: i for i, c in enumerate(r1[0])}
    k0, k1 = _ring_rows(r0, c0, lattice), _ring_rows(r1, c1, lattice)
    if len(k0) != len(k1):
        raise ValueError(f"element_shifts: решётка {lattice} — {len(k0)} строк в исходной таблице, {len(k1)} в {ws}")
    elem, _ = _element_of(r0, c0, k0)
    first = [n for n, e in enumerate(elem) if n == 0 or e != elem[n - 1]]   # первая строка каждого элемента
    k0, k1 = [k0[n] for n in first], [k1[n] for n in first]
    dx = np.zeros(len(k0)); dy = np.zeros(len(k0))
    for n, (a, b) in enumerate(zip(k0, k1)):
        p0 = np.array([float(r0[a][c0[q]] or 0) for q in ("x", "y", "z")])
        p1 = np.array([float(r1[b][c1[q]] or 0) for q in ("x", "y", "z")])
        _, uhat, vhat = (np.asarray(v, float) for v in mt.frame(*(float(r0[a][c0[q]] or 0)
                                                                  for q in ("yaw", "pitch", "roll"))))
        d = p1 - p0
        dx[n], dy[n] = float(d @ uhat), float(d @ vhat)
    return dx, dy


def _apply_girders(rows, ci, lattice, girders, tg, rng, cutoff):
    """Сдвиги опор: оба КОНЦА каждой опоры смещены случайно (σ = tg['dx'], tg['dy']), магниты на опоре — по прямой
    между концами (как Sajaev, PRAB 22, 040102), плюс согласованный наклон оси (рыскание/тангаж опоры).
    Сдвиг — в локальной рамке каждого магнита. Возврат истины [(n_членов, L, dxu, dyu, dxd, dyd)]."""
    pos = {rows[k][ci["instance_id"]]: k for k in _ring_rows(rows, ci, lattice)}
    truth = []
    for members in girders:
        ks = [pos[i] for i in members if i in pos]
        if not ks:
            continue
        P = np.array([[float(rows[k][ci[a]] or 0) for a in ("x", "y", "z")] for k in ks])
        L = np.array([float(rows[k][ci["eff_length"]] or 0) for k in ks])
        sc = 0.5 * L[0] + np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]   # центры вдоль опоры
        Lg = float(sc[-1] + 0.5 * L[-1])
        dxu, dyu, dxd, dyd = (_trunc_normal(rng, tg.get(c, 0), cutoff) for c in ("dx", "dy", "dx", "dy"))
        truth.append((len(ks), Lg, dxu, dyu, dxd, dyd))
        if Lg <= 0:
            continue
        thx, thy = (dxd - dxu) / Lg, (dyd - dyu) / Lg
        for k, s in zip(ks, sc):
            t = s / Lg
            dx, dy = dxu + (dxd - dxu) * t, dyu + (dyd - dyu) * t
            yaw, pitch, roll = (float(rows[k][ci[c]] or 0) for c in ("yaw", "pitch", "roll"))
            axis, uhat, vhat = (np.asarray(v, float) for v in mt.frame(yaw, pitch, roll))
            shift = dx * uhat + dy * vhat
            for a, d in zip(("x", "y", "z"), shift):
                rows[k][ci[a]] = repr(float(rows[k][ci[a]] or 0) + float(d))
            a2 = axis + thx * uhat + thy * vhat; a2 /= np.linalg.norm(a2)
            u2 = uhat - float(np.dot(uhat, a2)) * a2; u2 /= np.linalg.norm(u2)
            ny, npi, nro = _angles_from_frame(a2, u2)
            rows[k][ci["yaw"]] = repr(ny); rows[k][ci["pitch"]] = repr(npi); rows[k][ci["roll"]] = repr(nro)
    return truth


def perturbed_rows(lattice, seed, tol, cutoff=2.5, girders=None, bodies=None, skip=(), rows=None):
    """Розыгрыш одной случайной машины (seed) в памяти: (rows, truth, gtruth) — строки lattice_configs с
    наложенными ошибками (текст ячеек, как пишет perturbed_workspace), истина по магнитам решётки и по опорам.
    rows — исходные строки (по умолчанию — таблица БД). Смысл параметров — perturbed_workspace."""
    rng = np.random.default_rng(seed)
    if rows is None:
        src_lc = os.path.join(TB, "lattice_configs.csv")
        with open(src_lc, encoding="utf-8-sig", newline="") as f:
            rows = list(csv.reader(f, delimiter=";"))
    else:
        rows = [list(r) for r in rows]
    return _perturb_rows(rows, lattice, seed, tol, cutoff, girders, bodies, skip, rng)


def perturbed_workspace(lattice, seed, tol, out_dir, cutoff=2.5, girders=None, bodies=None, skip=()):
    """Записать возмущённую рабочую папку для одной случайной машины (seed). Возврат пути (для ws=...).

    tol — из load_tolerances. Для каждого магнита решётки с типом из tol: сдвиг в локальной рамке
    (dx·u+dy·v+dz·axis), добавка к yaw/pitch/roll, множитель поля (1+δ). Прочие строки — без изменений.

    Необязательно (без них — прежнее поведение бит-в-бит):
      girders — опоры [[instance_id, …], …] (girders_by_gap или таблица); σ концов — строка tol['girder']
        (dx, dy). Розыгрыш — отдельным потоком RNG, поэтому ошибки элементов того же seed не меняются;
        ошибки элементов накладываются ПОСЛЕ опоры (относительно сдвинутой опоры).
      bodies — многомодульные магниты [[instance_id, …], …] (magnet_bodies): один розыгрыш на тело,
        модули сдвигаются/поворачиваются/масштабируются согласованно; рыскание и тангаж тела — вокруг ЦЕНТРА
        тела (модуль смещается через плечо, излома между модулями нет); крен — у каждого модуля вокруг своей оси.
    Обмотки одного магнита (строки одного вида в одной точке — ядро склеивает их в один элемент) ВСЕГДА получают
    один розыгрыш; errors_truth.csv и element_shifts — по элементам кольца (idx = индекс ring.mags).
      skip — instance_id без собственных ошибок (полюса ондуляторов — у них свои жёсткие группы)."""
    rows, truth, gtruth = perturbed_rows(lattice, seed, tol, cutoff, girders, bodies, skip)
    _write_workspace(out_dir, rows, truth, gtruth, lattice)
    return out_dir


def _perturb_rows(rows, lattice, seed, tol, cutoff, girders, bodies, skip, rng):
    """Ядро розыгрыша (порядок RNG неизменен): ошибки опор, затем магнитов — в строках rows на месте."""
    hdr = rows[0]; ci = {c: i for i, c in enumerate(hdr)}
    li = ci["lattice_id"]; ki = ci["kind"]
    idx = _ring_rows(rows, ci, lattice)
    # обмотки одного магнита (строки одного вида в одной точке — один элемент ядра): один розыгрыш на элемент,
    # допуск — по виду элемента. Группы — по ИСХОДНЫМ строкам (до опор); у решётки без обмоток элемент = строка.
    elem, ekind = _element_of(rows, ci, idx)
    gtruth = None
    if girders and tol.get("girder"):
        gtruth = _apply_girders(rows, ci, lattice, girders, tol["girder"],
                                np.random.default_rng([int(seed), 0x6172]), cutoff)
    body_of = {}
    for b, members in enumerate(bodies or ()):
        for i in members:
            body_of[i] = b
    body_draw = {}
    skip = set(skip)
    body_c = {}                                               # центр тела (после опор): плечо рыскания/тангажа модулей
    pos = {rows[k][ci["instance_id"]]: k for k in idx}
    for b, members in enumerate(bodies or ()):
        ks = [pos[i] for i in members if i in pos]
        if len(ks) > 1:
            P = np.array([[float(rows[k][ci[a]] or 0) for a in ("x", "y", "z")] for k in ks])
            w = np.array([float(rows[k][ci["eff_length"]] or 0) for k in ks])
            body_c[b] = (P * w[:, None]).sum(0) / w.sum() if w.sum() > 0 else P.mean(0)
    truth = []                                                 # ИСТИНА по каждой строке решётки — только для валидации
    for n, k in enumerate(idx):
        r = rows[k]
        kind = r[ki].strip()
        rec = dict(kind=kind, dx=0.0, dy=0.0, dz=0.0, dyaw=0.0, dpitch=0.0, droll=0.0, field=0.0, elem=elem[n])
        truth.append(rec)                                      # запись на КАЖДУЮ строку решётки (нули, если без допуска)
        t = tol.get(kind or ekind[elem[n]])
        if not t or r[ci["instance_id"]] in skip:
            continue
        b = body_of.get(r[ci["instance_id"]])
        key = ("e", elem[n]) if b is None else ("b", b)        # обмотки элемента / модули тела: розыгрыш один
        d = body_draw.get(key)
        if d is None:
            d = body_draw[key] = _draw_element(rng, t, cutoff)
        # НОМИНАЛЬНАЯ орбитная рамка элемента (ось — вдоль пучка, uhat/vhat — поперечные)
        yaw, pitch, roll = (float(r[ci[c]] or 0) for c in ("yaw", "pitch", "roll"))
        axis, uhat, vhat = mt.frame(yaw, pitch, roll)
        # СДВИГ в локальной рамке: dx·uhat (попереч. гор.) + dy·vhat (попереч. верт.) + dz·axis (продольн.)
        dx, dy, dz = d["dx"], d["dy"], d["dz"]
        rec["dx"], rec["dy"], rec["dz"] = dx, dy, dz
        shift = dx * np.asarray(uhat) + dy * np.asarray(vhat) + dz * np.asarray(axis)
        # ОРИЕНТАЦИЯ: повороты в ЛОКАЛЬНОЙ рамке (рыскание вокруг vhat, тангаж вокруг uhat, крен вокруг оси),
        # скомпонованы с номинальной тройкой → извлекаем новые глобальные yaw/pitch/roll для симулятора.
        dyaw, dpitch, droll = d["dyaw"], d["dpitch"], d["droll"]
        rec["dyaw"], rec["dpitch"], rec["droll"] = dyaw, dpitch, droll
        if dyaw or dpitch or droll:
            ax, uu, vv = np.asarray(axis, float), np.asarray(uhat, float), np.asarray(vhat, float)
            if b in body_c and (dyaw or dpitch):               # модуль тела: поворот вокруг центра ТЕЛА — через плечо
                lev = np.array([float(r[ci[a]] or 0) for a in ("x", "y", "z")]) - body_c[b]
                lv = _rotate(lev, vv, dyaw) if dyaw else lev
                if dpitch:
                    lv = _rotate(lv, _rotate(uu, vv, dyaw) if dyaw else uu, dpitch)
                shift = shift + (lv - lev)
            if dyaw:
                ax, uu = _rotate(ax, vv, dyaw), _rotate(uu, vv, dyaw)
            if dpitch:
                ax, vv = _rotate(ax, uu, dpitch), _rotate(vv, uu, dpitch)
            if droll:
                uu, vv = _rotate(uu, ax, droll), _rotate(vv, ax, droll)
            ny, npi, nro = _angles_from_frame(ax, uu)
            r[ci["yaw"]] = repr(ny); r[ci["pitch"]] = repr(npi); r[ci["roll"]] = repr(nro)
        for a, s in zip(("x", "y", "z"), shift):
            r[ci[a]] = repr(float(r[ci[a]] or 0) + float(s))
        # поле: один множитель возбуждения на магнит
        if t.get("field_pct", 0):
            delta = d["field"]
            rec["field"] = delta
            gain = 1.0 + delta
            for c in _FIELD:
                if c in ci and r[ci[c]].strip() not in ("", "-", "0"):
                    r[ci[c]] = repr(float(r[ci[c]]) * gain)
    return rows, truth, gtruth


def _scaled_multipoles(src, dst, rows, truth, lattice):
    """multipoles.csv возмущённой машины: строки (lattice, instance_id) с ошибкой поля δ — normal и skew × (1 + δ)
    (тот же множитель возбуждения, что у mat_*). Без ошибок поля — False (файл копируется как есть)."""
    ci = {c: i for i, c in enumerate(rows[0])}
    gain = {rows[k][ci["instance_id"]]: 1.0 + rec["field"]
            for k, rec in zip(_ring_rows(rows, ci, lattice), truth) if rec["field"]}
    if not gain:
        return False
    with open(src, encoding="utf-8-sig", newline="") as f:
        mp = list(csv.reader(f, delimiter=";"))
    cm = {c: i for i, c in enumerate(mp[0])}
    for r in mp[1:]:
        if not r or r[cm["lattice_id"]].strip() != str(lattice):
            continue
        g = gain.get(r[cm["instance_id"]].strip())
        if g is None:
            continue
        for c in ("normal", "skew"):
            v = (r[cm[c]] if c in cm and cm[c] < len(r) else "").strip()
            if v not in ("", "-", "0"):
                r[cm[c]] = repr(float(v.replace(",", ".")) * g)
    with open(dst, "w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter=";").writerows(mp)
    return True


def _write_workspace(out_dir, rows, truth, gtruth, lattice=None):
    """Возмущённая рабочая папка: lattice_configs с ошибками + копии прочих таблиц + истина (для валидации).
    lattice — решётка розыгрыша: её мультиполи сверх mat_* (multipoles.csv) масштабируются ошибкой поля."""
    dst_tb = os.path.join(out_dir, "tables")
    os.makedirs(dst_tb, exist_ok=True)
    with open(os.path.join(dst_tb, "lattice_configs.csv"), "w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter=";").writerows(rows)
    for t2 in _WS_TABLES:
        if os.path.exists(os.path.join(TB, t2)):              # rf_cavities.csv может отсутствовать — нет резонаторов
            if t2 == "multipoles.csv" and lattice is not None and \
                    _scaled_multipoles(os.path.join(TB, t2), os.path.join(dst_tb, t2), rows, truth, lattice):
                continue
            shutil.copyfile(os.path.join(TB, t2), os.path.join(dst_tb, t2))
    wf = os.path.join(TB, "waveforms.csv")                    # отсчёты сигналов вида table (samples_file) — ядро ищет их в ws/tables
    if os.path.exists(wf):
        with open(wf, encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f, delimiter=";"):
                fn = (r.get("samples_file") or "").strip()
                if fn and fn != "-" and os.path.isfile(os.path.join(TB, fn)):
                    os.makedirs(os.path.dirname(os.path.join(dst_tb, fn)), exist_ok=True)
                    shutil.copyfile(os.path.join(TB, fn), os.path.join(dst_tb, fn))
    with open(os.path.join(dst_tb, "errors_truth.csv"), "w", encoding="utf-8", newline="") as f:   # эталон для валидации
        w = csv.writer(f, delimiter=";")
        w.writerow(["idx", "kind", "dx", "dy", "dz", "dyaw", "dpitch", "droll", "field"])
        last = None
        for i, rec in enumerate(truth):                        # запись на ЭЛЕМЕНТ кольца (обмотки — одна, idx = ring.mags)
            e = rec.get("elem", i)
            if e == last:
                continue
            last = e
            w.writerow([e, rec["kind"], repr(rec["dx"]), repr(rec["dy"]), repr(rec["dz"]),
                        repr(rec["dyaw"]), repr(rec["dpitch"]), repr(rec["droll"]), repr(rec["field"])])
    if gtruth is not None:
        with open(os.path.join(dst_tb, "girders_truth.csv"), "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter=";")
            w.writerow(["girder", "n_members", "length_m", "dx_up", "dy_up", "dx_dn", "dy_dn"])
            for g, (n, Lg, a, b, c, e) in enumerate(gtruth):
                w.writerow([g, n, repr(Lg), repr(a), repr(b), repr(c), repr(e)])


def load_groups(lattice=None, path=None):
    """Жёсткие группы (ондуляторы) из element_groups.csv: [{group_id, lat, pivot, frame, insts}].
    Группа = набор инстансов, двигающихся как ЕДИНОЕ ТЕЛО (вся линейка полюсов + фокус-элемент)."""
    path = path or os.path.join(TB, "element_groups.csv")
    if not os.path.exists(path):
        return []
    out = []
    for r in csv.DictReader(open(path, encoding="utf-8-sig"), delimiter=";"):
        if lattice is not None and r.get("lattice_id") != str(lattice):
            continue
        if (r.get("kind") or "undulator").strip() not in ("undulator", ""):   # опоры (girder) — не ондуляторы
            continue
        out.append(dict(group_id=r["group_id"], lat=r["lattice_id"],
                        pivot=np.array([float(r["pivot_x"]), float(r["pivot_y"]), float(r["pivot_z"])]),
                        yaw=float(r["yaw"]), pitch=float(r["pitch"]), roll=float(r["roll"]),
                        insts=set(r["instance_ids"].split("|"))))
    return out


def _rigid(vec, uhat, vhat, axis, dyaw, dpitch, droll):
    """Поворот вектора в рамке устройства: рыскание вокруг vhat, тангаж вокруг uhat, крен вокруг axis."""
    v = np.asarray(vec, float)
    if dyaw:
        v = _rotate(v, vhat, dyaw)
    if dpitch:
        v = _rotate(v, uhat, dpitch)
    if droll:
        v = _rotate(v, axis, droll)
    return v


def apply_group_rigid(rows, ci, group, dof):
    """ЖЁСТКО сдвинуть/повернуть все инстансы группы вокруг pivot. dof=dict(dx,dy,dz,dyaw,dpitch,droll).
    Положение: p' = pivot + R·(p−pivot) + T (T в рамке устройства). Ориентация: рамку каждого ∘ R.
    Это КЛЮЧЕВОЕ отличие от по-элементных ошибок: поворот вокруг pivot ЧЕРЕЗ ПЛЕЧО смещает концы."""
    axis, uhat, vhat = (np.asarray(v, float) for v in mt.frame(group["yaw"], group["pitch"], group["roll"]))
    T = dof.get("dx", 0) * uhat + dof.get("dy", 0) * vhat + dof.get("dz", 0) * axis
    dy_, dp_, dr_ = dof.get("dyaw", 0), dof.get("dpitch", 0), dof.get("droll", 0)
    li = ci["lattice_id"]
    for r in rows:
        if r[li] != group["lat"] or r[ci["instance_id"]] not in group["insts"]:
            continue
        p = np.array([float(r[ci["x"]] or 0), float(r[ci["y"]] or 0), float(r[ci["z"]] or 0)])
        p2 = group["pivot"] + _rigid(p - group["pivot"], uhat, vhat, axis, dy_, dp_, dr_) + T
        for a, s in zip(("x", "y", "z"), p2):
            r[ci[a]] = repr(float(s))
        if dy_ or dp_ or dr_:                              # ориентация члена ∘ R
            a_i, u_i, _ = (np.asarray(v, float) for v in
                           mt.frame(float(r[ci["yaw"]] or 0), float(r[ci["pitch"]] or 0), float(r[ci["roll"]] or 0)))
            a2 = _rigid(a_i, uhat, vhat, axis, dy_, dp_, dr_)
            u2 = _rigid(u_i, uhat, vhat, axis, dy_, dp_, dr_)
            ny, npi, nro = _angles_from_frame(a2, u2)
            r[ci["yaw"]] = repr(ny); r[ci["pitch"]] = repr(npi); r[ci["roll"]] = repr(nro)


def error_summary(tol):
    """Короткое человекочитаемое описание заданных допусков (для подписи/шапки отчёта)."""
    parts = []
    for k, t in tol.items():
        if any(t.get(c) for c in TOL_COLS):
            xy = t.get("dx", 0) * 1e6
            parts.append(f"{k}: сдвиг {xy:.0f} мкм, крен {t.get('droll', 0)*1e3:.2f} мрад, "
                         f"поле {t.get('field_pct', 0):.2f} %")
    return "; ".join(parts)
