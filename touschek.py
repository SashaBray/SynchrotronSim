# -*- coding: utf-8 -*-
"""Время жизни Тушека — формула Пивински (A. Piwinski, DESY 98-179, arXiv:physics/9903034, ур. 31–42).

Общий случай: горизонтальная и вертикальная дисперсия с производными, произвольное отношение высоты к ширине,
релятивистский расчёт в системе центра масс. Та же формула, что в elegant `touschekLifetime` (сверено тестом
на нашей оптике). Скорость потерь в точке s для аксептанса δm (одна сторона):

  R(s) = r_e²·c·Np·c0·J(τm, B1, B2) / (8·√π·γ²·σs),   τm = β²·δm²,
  J = ∫_{τm}^∞ [ (2 + 1/τ)²·(r − 1) + 1 − √(1+τ)/√(τ/τm) − (4 + 1/τ)·ln r/(2τ) ]·e^{−B1τ}·I0(B2τ)·√τ/√(1+τ) dτ,
  r = τ/(τm·(1+τ));  c0 = σh/(β²γ²·εx·εy·σp)  (= √(B1² − B2²)/√(σx²σy² − σp⁴Dx²Dy²), ур. 34);
  1/σh² = 1/σp² + (Dx² + D̃x²)/σxβ² + (Dy² + D̃y²)/σyβ²,  D̃ = α·D + β·D′,  σxβ² = βx·εx,  σx² = σxβ² + σp²·Dx²;
  B1 = βx²/(2β²γ²σxβ²)·(1 − σh²D̃x²/σxβ²) + βy²/(2β²γ²σyβ²)·(1 − σh²D̃y²/σyβ²);
  B2² = [βx²/σxβ²·(1 − σh²D̃x²/σxβ²) − βy²/σyβ²·(1 − σh²D̃y²/σyβ²)]²/(4β⁴γ⁴) + σh⁴βx²βy²D̃x²D̃y²/(β⁴γ⁴σxβ⁴σyβ⁴)
  (вторая форма ур. 34 — сумма квадратов, без вычитания близких чисел).

Время жизни: 1/τ = (1/C)·∮ [R(δ+(s)) + R(δ−(s))]/2 ds — полусумма потерь вверх и вниз по импульсу
(у elegant так же). Интеграл J — по κ: τ = tg²κ (ур. 42, вторая форма), подынтегральное гладкое.

ЧАСТИЦА (beam(..., particle=); None — электрон, числа прежние бит в бит): r_e → классический радиус частицы
r = q²·r_e·m_e/m, γ и β — по её массе (формула Пивински релятивистская, β ≠ 1 входит через τm = β²δm² и c0).
"""
import math

import numpy as np

R_E = 2.8179403262e-15          # классический радиус электрона, м
C_LIGHT = 299792458.0
E_CHARGE = 1.602176634e-19
ME_MEV = 0.51099895


def J_integral(tm, B1, B2, epsrel=1e-7):
    """J(τm, B1, B2) — интеграл ур. 31/42 в форме по κ: 2∫_{κm}^{π/2} [Aτ]·e^{−B1τ}I0(B2τ)·√(1+τ) dκ, где
    Aτ = (2τ+1)²(r−1)/τ + τ − √(τ·τm·(1+τ)) − (2 + 1/(2τ))·ln r. e^{−B1τ}I0(B2τ) = e^{−(B1−B2)τ}·i0e(B2τ)."""
    if not (tm > 0):
        return float("nan")
    km = math.atan(math.sqrt(tm))
    from scipy import integrate, special      # лениво: модуль нужен и без интеграла (rf_acceptance)

    def f(k):
        t = math.tan(k) ** 2
        if not math.isfinite(t) or t > 1e12:
            return 0.0
        r = t / (tm * (1.0 + t))
        a = (2 * t + 1) ** 2 * (r - 1) / t + t - math.sqrt(t * tm * (1 + t)) - (2 + 1 / (2 * t)) * math.log(r)
        return a * math.exp(-(B1 - B2) * t) * special.i0e(B2 * t) * math.sqrt(1 + t)
    # вес сосредоточен у τ ~ 1/B1: подсказка точек разбиения для адаптивной квадратуры
    pts = [math.atan(math.sqrt(max(tm, v))) for v in (2 * tm, 1.0 / max(B1, 1e-30), 10.0 / max(B1, 1e-30))]
    pts = sorted({p for p in pts if km < p < math.pi / 2})
    val, _ = integrate.quad(f, km, math.pi / 2, points=pts or None, limit=400, epsabs=0.0, epsrel=epsrel)
    return 2.0 * val


def beam(energy_mev, ex, ey, sigma_p, sigma_s, n_particles, particle=None):
    """Параметры пучка для формулы: энергия [МэВ], эмиттансы [м], энергоразброс, длина сгустка [м], частиц;
    particle — частица (synchrotronsim.particles; None — электрон): γ по её массе, r — её классический радиус."""
    from synchrotronsim.energy import gamma                # energy_mev — p0c (как ядро)
    from synchrotronsim import particles as _pt
    p = _pt.get(particle)
    g = gamma(energy_mev) if p.is_electron else gamma(energy_mev, p)
    bg2 = g * g - 1.0
    b = dict(gamma=g, beta2=bg2 / (g * g), bg2=bg2, ex=float(ex), ey=float(ey), sp=float(sigma_p),
             ss=float(sigma_s), N=float(n_particles))
    if not p.is_electron:                                   # у электрона словарь прежний (r = R_E по умолчанию)
        b["r"] = p.classical_radius
    return b


def coefficients(bx, ax, dx, dpx, by, ay, dy, dpy, b):
    """B1, B2, c0 в точке (оптика: β, α, D, D′ по обеим плоскостям; b — beam())."""
    bx, ax, dx, dpx = (np.asarray(v, float) for v in (bx, ax, dx, dpx))
    by, ay, dy, dpy = (np.asarray(v, float) for v in (by, ay, dy, dpy))
    sxb2 = bx * b["ex"]; syb2 = by * b["ey"]
    dtx = ax * dx + bx * dpx; dty = ay * dy + by * dpy
    sh2 = 1.0 / (1.0 / b["sp"] ** 2 + (dx ** 2 + dtx ** 2) / sxb2 + (dy ** 2 + dty ** 2) / syb2)
    bg2 = b["bg2"]
    ux = bx ** 2 / sxb2 * (1 - sh2 * dtx ** 2 / sxb2)
    uy = by ** 2 / syb2 * (1 - sh2 * dty ** 2 / syb2)
    B1 = (ux + uy) / (2 * bg2)
    B2 = np.sqrt((ux - uy) ** 2 / (4 * bg2 ** 2) + sh2 ** 2 * bx ** 2 * by ** 2 * dtx ** 2 * dty ** 2
                 / (bg2 ** 2 * sxb2 ** 2 * syb2 ** 2))
    c0 = np.sqrt(sh2) / (bg2 * b["ex"] * b["ey"] * b["sp"])
    return B1, B2, c0


def local_rates(optics, b, dpos, dneg):
    """Скорости потерь R+(s), R−(s) [1/с] на строках оптики при аксептансе δ+(s) > 0, δ−(s) (знак не важен).
    optics — dict массивов betax, alphax, etax, etaxp, betay, alphay, etay, etayp (как ra.twiss)."""
    B1, B2, c0 = coefficients(optics["betax"], optics["alphax"], optics["etax"], optics["etaxp"],
                              optics["betay"], optics["alphay"], optics.get("etay", 0 * optics["betay"]),
                              optics.get("etayp", 0 * optics["betay"]), b)
    pref = b.get("r", R_E) ** 2 * C_LIGHT * b["N"] / (8 * math.sqrt(math.pi) * b["gamma"] ** 2 * b["ss"])
    dpos = np.broadcast_to(np.abs(np.asarray(dpos, float)), B1.shape)
    dneg = np.broadcast_to(np.abs(np.asarray(dneg, float)), B1.shape)
    cache = {}

    def rate(i, d):
        key = (round(float(B1[i]), 9), round(float(B2[i]), 9), round(float(d), 12))
        if key not in cache:
            cache[key] = J_integral(b["beta2"] * d * d, float(B1[i]), float(B2[i]))
        return pref * c0[i] * cache[key]
    Rp = np.array([rate(i, dpos[i]) for i in range(B1.size)])
    Rm = np.array([rate(i, dneg[i]) for i in range(B1.size)])
    return Rp, Rm


def rf_acceptance(volt_mv, U0_mev, alphac, harmonic, energy_mev, particle=None):
    """Полувысота ВЧ-ямы δ_RF (как у elegant: √(2U₀/(π·αc·h·E)·(√(q²−1) − arccos(1/q))), q = V/U₀).
    particle (None — электрон, прежняя формула): удар |q|·V, |η| = |αc − 1/γ²| вместо αc, β²E по массе частицы
    (ниже перехода яма зеркальна — высота та же); U₀ = 0 — предел q → ∞: √(2|q|V/(π·|η|·h·β²E))."""
    from synchrotronsim.energy import beta2E
    from synchrotronsim import particles as _pt
    p = _pt.get(particle)
    if not p.is_electron:
        from synchrotronsim.energy import gamma
        g = gamma(energy_mev, p)
        eta = abs(alphac - 1.0 / (g * g))
        qV = abs(p.charge) * volt_mv
        if U0_mev <= 0.0:
            return math.sqrt(2 * qV / (math.pi * eta * harmonic * beta2E(energy_mev, p)))
        q = qV / U0_mev
        if q <= 1:
            return 0.0
        return math.sqrt(2 * U0_mev / (math.pi * eta * harmonic * beta2E(energy_mev, p))
                         * (math.sqrt(q * q - 1) - math.acos(1.0 / q)))
    q = volt_mv / U0_mev
    if q <= 1:
        return 0.0
    return math.sqrt(2 * U0_mev / (math.pi * abs(alphac) * harmonic * beta2E(energy_mev))
                     * (math.sqrt(q * q - 1) - math.acos(1.0 / q)))


def lma_linear(optics, da_x, ref_row=0, delta_rf=None):
    """ЛИНЕЙНАЯ оценка локального импульсного аксептанса (быстрый режим). Частица, получившая в точке s скачок
    δ, оказывается вне новой (дисперсионной) орбиты: бетатронный инвариант 2J = H(s)·δ², H = γD² + 2αDD′ + βD′².
    Потеря — когда 2J больше инварианта ДА в опорной точке, 2J_ДА = γ_ref·a² (a — ДА по x при px = 0):
    δ_lin(s) = a·√(γ_ref/H(s)); итог min(δ_lin, δ_RF). Хроматическое сужение ДА вне импульса не учтено —
    оценка СВЕРХУ (сверять с lma_track). da_x — (ДА+x, ДА−x) или число; берётся меньшая."""
    a = float(np.min(np.abs(np.atleast_1d(da_x))))
    bx, ax = np.asarray(optics["betax"]), np.asarray(optics["alphax"])
    D, Dp = np.asarray(optics["etax"]), np.asarray(optics["etaxp"])
    gx = (1 + ax ** 2) / bx
    H = gx * D ** 2 + 2 * ax * D * Dp + bx * Dp ** 2
    g_ref = gx[ref_row]
    with np.errstate(divide="ignore"):
        d = np.where(H > 0, a * np.sqrt(g_ref / np.maximum(H, 1e-300)), np.inf)
    if delta_rf:
        d = np.minimum(d, delta_rf)
    return d, d.copy()


def lma_track(ring, rows, co6, turns=512, dmax=0.09, coarse=18, fine=8, limit=None, t0=None):
    """ЛОКАЛЬНЫЙ ИМПУЛЬСНЫЙ АКСЕПТАНС трекингом (точный режим, как momentum_aperture elegant): в строке k (выход
    элемента k) частица на 6D-орбите получает скачок δ и обходит кольцо turns оборотов с теми ВЧ/излучением, что
    настроены у ring (CppRing.track_tbt_from). δ± — последний выживший до первой потери: грубая сетка coarse до
    ±dmax, затем мелкая fine между выжившим и потерянным. co6 — 6D-орбита у плоскости (ra.closed_orbit(dims=6)).
    Возврат (dpos, dneg) — массивы по rows (dneg ≤ 0)."""
    co6 = np.asarray(co6, float)
    el = ring.track_elements([co6])[0]
    t0 = float(co6[4]) if t0 is None else float(t0)
    rows = np.asarray(rows, int)
    dpos = np.zeros(rows.size); dneg = np.zeros(rows.size)

    def alive(k, deltas):
        st = np.tile(el[k], (len(deltas), 1)); st[:, 5] += deltas
        tr = ring.track_tbt_from(st, int(k), turns, limit=limit, t0=t0)
        return np.all(np.isfinite(tr[:, -1, :]), axis=1)
    grid = np.linspace(dmax / coarse, dmax, coarse)
    for i, k in enumerate(rows):
        ok = alive(k, np.r_[grid, -grid])
        for sgn, o, out in ((+1, ok[:coarse], dpos), (-1, ok[coarse:], dneg)):
            lost = np.where(~o)[0]
            if not lost.size:
                out[i] = sgn * dmax; continue
            lo = grid[lost[0] - 1] if lost[0] > 0 else 0.0; hi = grid[lost[0]]
            fg = np.linspace(lo, hi, fine + 2)[1:-1]
            of = alive(k, sgn * fg)
            lf = np.where(~of)[0]
            out[i] = sgn * (fg[-1] if not lf.size else (fg[lf[0] - 1] if lf[0] > 0 else lo))
    return dpos, dneg


def lifetime(s, Rp, Rm, circumference=None):
    """Время жизни [с]: 1/τ = (1/C)∮ (R+ + R−)/2 ds (трапеции по s; повторы s — элементы нулевой длины)."""
    s = np.asarray(s, float)
    C = float(circumference or s[-1])
    r = 0.5 * (np.asarray(Rp) + np.asarray(Rm))
    return C / float(np.trapezoid(r, s))
