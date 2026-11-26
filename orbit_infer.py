# -*- coding: utf-8 -*-
"""Слепой инференс рассогласования по орбите: предсказать сдвиги магнитов из показаний BPM.

Задача (валидация метода наладки реальной установки): задаём случайный шум (errors.py), меряем орбиту
в BPM, и ВСЛЕПУЮ (не заглядывая в истинные ошибки) восстанавливаем, какие сдвиги были применены. Истина
(errors_truth.csv из perturbed_workspace) нужна лишь чтобы ОЦЕНИТЬ качество предсказания.

Физика: искажённая замкнутая орбита рождается дипольными киками ошибок. Сдвиг квадруполя на dx даёт
дипольный кик θx = +K1·L·dx (feed-down), сдвиг на dy — θy = −K1·L·dy. Значит
    o = B · s,   B[:,j] = ±K1ⱼ·Lⱼ · (отклик орбиты на единичный кик в квадруполе j),
и сдвиги восстанавливаются регуляризованным инверсом s = B⁺·o (SVD с обрезкой).

ЧТО ОРБИТА ВИДИТ, А ЧТО НЕТ (честно):
  • сдвиги квадруполей/DQ, крен и ошибка поля ДИПОЛЕЙ — кикают орбиту → восстановимы;
  • ошибка ГРАДИЕНТА квадруполей (поле/ток) — НЕ кикает орбиту (даёт бета-биение) → только из матрицы
    отклика (LOCO), не отсюда;
  • сдвиги секступолей/октуполей — дают градиент, не кик → орбите не видны.
Версия 1: только пуре-квадруполи (несекторные, кикаются напрямую). DQ/диполи (секторные) — отдельным
базисом через сдвиг в ws (следующий шаг).

СТРОКИ track_elements (соглашение, проверено 2026-11-26): строка j — ВЫХОД элемента j (ring.mags[j]),
строка n_mag — снова плоскость наблюдения после оборота. Кик корректора c впервые виден в строке c; монитор i
(L=0) читается строкой i. До 2026-11-26 monitor_rows/bpm_rows_at_quads ошибочно возвращали i+1 (выход
СЛЕДУЮЩЕГО элемента, 0,15–2,7 м ниже по пучку — чаще всего за квадруполем/DQ). Кэши, зависящие от строк,
несут метку ROWS_TAG и сверяют сами строки — кэш на прежних строках пересобирается.
"""
import os
import pickle

import numpy as np

import ring_analysis as ra

CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "workspace", "results")
# метка соглашения о строках track_elements в кэшах (строка j = выход элемента j); кэш без неё — на старых строках
ROWS_TAG = "exit-j/2026-11-26"


def quad_indices(ring, kinds=("quad",)):
    """Индексы несекторных квадруполей с ненулевым K1 (их сдвиг кикуем через feed-down)."""
    out = []
    for i, k in enumerate(ring.kinds):
        if k in kinds and abs(float(getattr(ring.mags[i], "k1", 0.0) or 0.0)) > 1e-9:
            out.append(i)
    return out


def shift_basis(ideal, elems=None, bpm=None, theta=1e-5, lattice=None, nsl=None, rebuild=False):
    """Базис B (орбита в BPM от единичного СДВИГА каждого элемента), [n_bpm × n_elem], для x и y.
    Строится на ИДЕАЛЬНОЙ решётке через кик (apply_perturb на одном сервере) с масштабом K1·L. Кэш на диске
    (сверяет сами строки bpm и метку ROWS_TAG). bpm — строки track_elements (по умолчанию все, 0..n_mag).
    Возврат dict(elems, bpm, Bx, By, k1l)."""
    nsl = int(getattr(ideal, "nsl", 40)) if nsl is None else nsl
    path = os.path.join(CACHE, f"shift_basis_exp{int(lattice)}_nsl{nsl}.pkl") if lattice is not None else None
    elems = quad_indices(ideal) if elems is None else list(elems)
    bpm = np.arange(ideal.n_mag + 1) if bpm is None else np.asarray(bpm)
    if path and not rebuild and os.path.exists(path):
        try:
            with open(path, "rb") as f:
                b = pickle.load(f)
            if (b.get("elems") == elems and np.array_equal(b.get("bpm", []), bpm)
                    and b.get("rows") == ROWS_TAG and b.get("n_mag") == ideal.n_mag and "k1" in b):
                return b
        except Exception:
            pass
    k1 = np.array([float(ideal.mags[j].k1) for j in elems])
    k1l = np.array([k1[i] * float(ideal.mags[j].Leff) for i, j in enumerate(elems)])
    ideal.apply_perturb()
    co0 = ra.closed_orbit(ideal, dims=4)
    base = ideal.track_elements([co0])[0]
    bx0, by0 = base[bpm, 0], base[bpm, 2]
    Bx = np.zeros((len(bpm), len(elems)))
    By = np.zeros((len(bpm), len(elems)))
    elems_l = list(elems)

    def column(r, k):
        j = elems_l[k]
        r.apply_perturb(kicks=[(j, theta)])
        co = ra.closed_orbit(r, dims=4); orb = r.track_elements([co])[0]
        bx = k1l[k] * (orb[bpm, 0] - bx0) / theta                # сдвиг dx → θx=+K1L·dx
        r.apply_perturb(vkicks=[(j, theta)])
        co = ra.closed_orbit(r, dims=4); orb = r.track_elements([co])[0]
        by = -k1l[k] * (orb[bpm, 2] - by0) / theta               # сдвиг dy → θy=−K1L·dy
        return bx, by

    from control.response import parallel_columns               # ext — параллельно на копиях, бит-в-бит
    for k, (bx, by) in enumerate(parallel_columns(ideal, len(elems_l), column)):
        Bx[:, k] = bx; By[:, k] = by
    ideal.apply_perturb()
    b = dict(elems=elems, bpm=bpm, Bx=Bx, By=By, k1l=k1l, k1=k1, n_mag=ideal.n_mag, nsl=nsl, rows=ROWS_TAG)
    if path:
        os.makedirs(CACHE, exist_ok=True)
        with open(path, "wb") as f:
            pickle.dump(b, f)
    return b


def bpm_rows_at_quads(ring):
    """Строки track_elements (выходы квадруполей) как реалистичный набор точек наблюдения ~322, по BPM
    на квадруполь (естественная пара к BBA). Выход магнита i — строка i (не i+1: см. докстринг модуля)."""
    return np.array([i for i in quad_indices(ring)], int)


def monitor_rows(ring):
    """Строки track_elements на РЕАЛЬНЫХ датчиках (kind=monitor) — проектные позиции BPM из .lte.
    Монитор i (нулевой длины) читается строкой i — его выходом (= положением)."""
    return np.array([i for i, k in enumerate(ring.kinds) if k == "monitor"], int)


def element_centers(ring, o, elems):
    """Орбита (x, y) в центрах элементов elems по снимку o = track_elements(...)[0]: среднее входа и выхода.
    Выход элемента q — строка q; вход — выход предыдущего (строка q−1; у q=0 — плоскость, строка n_mag:
    для замкнутой орбиты это старт), пронесённый дрейфом промежутка s_in[q] − s_out[q−1]."""
    q = np.asarray(elems, int)
    prev = np.where(q > 0, q - 1, len(o) - 1)
    s_out = np.asarray(ring.s_out, float); s_in = np.asarray(ring.s_in, float)
    g = s_in[q] - np.where(q > 0, s_out[np.maximum(q - 1, 0)], 0.0)
    xin = o[prev, 0] + o[prev, 1] * g; yin = o[prev, 2] + o[prev, 3] * g
    return 0.5 * (xin + o[q, 0]), 0.5 * (yin + o[q, 2])


SCREEN_D_DEFAULT = 15.0     # м, плечо центр ИД → экран/XBPM, если у ондулятора нет экрана (= RingModel photon_d)
# метка отбора ИД-источников в кэшах (центры ондуляторов, id_sources); кэш без неё — на прежних «промежутках > 5 м»
SOURCE_TAG = "id-centers-pivot/2026-11-27"


def id_groups(machine, n=None):
    """Жёсткие группы-ондуляторы машины (kind=undulator) по порядку group_id (und_01, und_02, …); n — первые n."""
    groups = sorted((g for g in machine.groups if str(getattr(g, "kind", "undulator") or "undulator") == "undulator"),
                    key=lambda g: g.group_id)
    return groups if n is None else groups[:int(n)]


def id_sources(ring, machine=None, n=None, lever=0.0, default_d=SCREEN_D_DEFAULT):
    """ИД-источники кольца → (rows, d): строки track_elements у ЦЕНТРОВ ондуляторов и плечо d [м] для каждого.

    Строка = элемент, ближайший (по mag.center) к pivot жёсткой группы ондулятора (kind=undulator), по порядку
    групп und_01, und_02, …; строка — индекс этого элемента (строка j — выход элемента j, см. шапку модуля; без
    +1). Тот же отбор — у кокпита (control.ring_model.RingModel). Прежний отбор «центры промежутков > 5 м» после
    вставки полюсов ондуляторов (2026-11-23) пуст: длинных пустых промежутков в кольце больше нет.
    d = d_pivot + плечо: d_pivot = s(pivot) − s_out[row] — дрейф от выхода этого элемента до самого pivot, так что
    source_xy при плече 0 — положение орбиты ТОЧНО в центре ИД (как прежнее «середина промежутка»). s(pivot) —
    проекция pivot на ось элемента: s_in + (pivot − entry_pt)·axis. У СИЛА-26 pivot в зазоре двух центральных
    полюсов, |d_pivot| ≤ ~1 см (x'·d_pivot ~ 1e-3 от x).
    machine — документ машины (группы, экраны); None → ring.machine. n — только первые n ондуляторов.
    lever — плечо от центра ИД (см. source_xy): число — одно на все источники (0 — положение в центре ИД);
    "screen" — до экрана этого ондулятора (экраны машины, dist по source_ref), нет экрана — default_d."""
    machine = ring.machine if machine is None else machine
    groups = id_groups(machine, n)
    cen = np.array([m.center for m in ring.mags], float)
    piv = [np.asarray(g.pivot, float) for g in groups]
    rows = np.array([int(np.argmin(np.linalg.norm(cen - p, axis=1))) for p in piv], int)
    s_in, s_out = np.asarray(ring.s_in, float), np.asarray(ring.s_out, float)
    d_pivot = np.array([s_in[j] + float(np.dot(p - np.asarray(ring.mags[j].entry_pt, float),
                                               np.asarray(ring.mags[j].axis, float))) - s_out[j]
                        for j, p in zip(rows, piv)], float)
    if isinstance(lever, str):
        if lever != "screen":
            raise ValueError(f"id_sources: lever={lever!r} — число (м) или 'screen'")
        arm = {s.source_ref: float(s.dist) for s in machine.screens if s.source_ref and float(s.dist or 0.0) > 0.0}
        d = np.array([arm.get(g.group_id, float(default_d)) for g in groups], float)
    else:
        d = np.full(len(rows), float(lever))
    return rows, d_pivot + d


def source_xy(o, rows, d=0.0):
    """Поперечное положение в ИД-источниках по снимку o = track_elements(...)[0]: (x + d·x', y + d·y').
    d из id_sources: при плече 0 — положение орбиты в центре ИД (дрейф до pivot); с плечом до экрана —
    центроид фотона на экране (photon.x кокпита). d = 0 — сама строка (выход элемента)."""
    rows = np.asarray(rows, int)
    return o[rows, 0] + o[rows, 1] * d, o[rows, 2] + o[rows, 3] * d


def draw_bpm_offsets(n_bpm, seed, sigma, cutoff=2.5):
    """Статичные поперечные смещения датчиков (x,y) на машину: BPM меряет положение относительно СВОЕГО
    (смещённого) центра. Возврат (ox_off, oy_off) [м]. Это то, что на реальной машине разводит BBA."""
    rng = np.random.default_rng(seed)
    def col():
        a = rng.normal(0.0, sigma, n_bpm) if sigma else np.zeros(n_bpm)
        if sigma:
            m = np.abs(a) > cutoff * sigma
            while np.any(m):
                a[m] = rng.normal(0.0, sigma, int(m.sum())); m = np.abs(a) > cutoff * sigma
        return a
    return col(), col()


def measure_orbit(ring, bpm, bpm_noise=0.0, offset=None, rng=None):
    """Показания BPM возмущённой машины: (орбита в точке) − (смещение датчика) + гауссов шум датчика [м].
    offset=(ox_off,oy_off) — статичные смещения BPM на машину (см. draw_bpm_offsets). None, если орбиты нет
    (на больших ошибках — тогда инференс по орбите неприменим без протяжки/траектории)."""
    co = ra.closed_orbit(ring, dims=4)
    if not np.all(np.isfinite(co)):
        return None
    orb = ring.track_elements([co])[0]
    ox, oy = orb[bpm, 0].copy(), orb[bpm, 2].copy()
    if offset is not None:                                      # датчик меряет относительно своего центра
        ox = ox - np.asarray(offset[0]); oy = oy - np.asarray(offset[1])
    if bpm_noise:
        rng = rng or np.random.default_rng()
        ox += rng.normal(0.0, bpm_noise, ox.shape)
        oy += rng.normal(0.0, bpm_noise, oy.shape)
    return ox, oy


def infer_shifts(basis, ox, oy, rcond=1e-2):
    """Слепое восстановление сдвигов: s = B⁺·o (SVD-обрезка rcond). Возврат (dx_est, dy_est) по элементам."""
    dx = np.linalg.pinv(basis["Bx"], rcond=rcond) @ ox
    dy = np.linalg.pinv(basis["By"], rcond=rcond) @ oy
    return dx, dy


def bba(ring, basis, delta=0.05):
    """Beam-based alignment: для КАЖДОГО квадруполя транзитно меняем нормальный градиент k1 на δ·k1 (DK),
    по сдвигу замкнутой орбиты Δo находим положение пучка в квадруполе. Проекция Δo на столбец базиса
    (отклик на кик в этом квадруполе): x_beam = −(1/δ)·(Bxᵀ·Δo)/|Bx|². ПРЕИМУЩЕСТВО перед инверсом по
    одной орбите: каждый квадруполь НЕЗАВИСИМО (нет глобальной вырожденности) и Δo = разность орбит
    ⇒ смещение BPM сокращается. Возврат (xb, yb) [м] — положение пучка в каждом квадруполе, или None.
    ring — возмущённая машина; δ — относительное изменение градиента."""
    elems, bpm = basis["elems"], basis["bpm"]
    Bx, By, k1 = basis["Bx"], basis["By"], basis["k1"]
    ring.apply_perturb()
    co0 = ra.closed_orbit(ring, dims=4)
    if not np.all(np.isfinite(co0)):
        return None
    o0 = ring.track_elements([co0])[0]; ox0, oy0 = o0[bpm, 0], o0[bpm, 2]
    xb = np.full(len(elems), np.nan); yb = np.full(len(elems), np.nan)
    for k, q in enumerate(elems):
        dk = delta * k1[k]
        if dk == 0.0:
            continue
        ring.apply_perturb(dks=[(q, dk)])
        co = ra.closed_orbit(ring, dims=4)
        if not np.all(np.isfinite(co)):
            continue
        o1 = ring.track_elements([co])[0]
        dox, doy = o1[bpm, 0] - ox0, o1[bpm, 2] - oy0
        bx, by = Bx[:, k], By[:, k]
        nbx, nby = float(bx @ bx), float(by @ by)
        if nbx > 0:
            xb[k] = -(1.0 / delta) * float(bx @ dox) / nbx
        if nby > 0:
            yb[k] = -(1.0 / delta) * float(by @ doy) / nby
    ring.apply_perturb()
    return xb, yb


def beam_in_quads_true(ring, basis):
    """ИСТИННОЕ положение пучка в квадруполях (для валидации BBA): центр орбиты в квадруполе − его сдвиг.
    Берётся из трекинга возмущённой машины (орбита) и errors_truth (сдвиг). ring — возмущённая машина с ws."""
    elems = basis["elems"]
    co = ra.closed_orbit(ring, dims=4)
    if not np.all(np.isfinite(co)):
        return None, None
    o = ring.track_elements([co])[0]                           # (n_mag+1, 6): строка j — выход элемента j
    cx, cy = element_centers(ring, o, elems)                   # орбита в центре квадруполя (вход+выход)/2
    ws = ring.ws
    dxt, dyt = load_truth(ws, elems)
    return cx - dxt, cy - dyt                                  # положение пучка в рамке квадруполя


def load_truth(ws, elems):
    """Истинные сдвиги (dx,dy) по элементам базиса из errors_truth.csv (для ОЦЕНКИ, не для инференса)."""
    import csv
    path = os.path.join(ws, "tables", "errors_truth.csv")
    dxs = {}; dys = {}
    with open(path, encoding="utf-8-sig") as f:
        for r in csv.DictReader(f, delimiter=";"):
            i = int(r["idx"]); dxs[i] = float(r["dx"]); dys[i] = float(r["dy"])
    return (np.array([dxs.get(j, 0.0) for j in elems]),
            np.array([dys.get(j, 0.0) for j in elems]))


def score(est, true):
    """Качество предсказания: корреляция, СКО ошибки, СКО истины, доля объяснённой дисперсии R²."""
    est = np.asarray(est); true = np.asarray(true)
    err = est - true
    ss_res = float(np.sum(err ** 2)); ss_tot = float(np.sum((true - true.mean()) ** 2))
    corr = float(np.corrcoef(est, true)[0, 1]) if est.std() > 0 and true.std() > 0 else float("nan")
    return dict(corr=corr, rms_err=float(np.sqrt(np.mean(err ** 2))),
                rms_true=float(np.sqrt(np.mean(true ** 2))),
                r2=(1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan"))
