# -*- coding: utf-8 -*-
"""Внутрипучковое рассеяние (IBS): скорости роста по Бьоркену–Мтингве и Нагайцеву, равновесие с излучением
(инструмент 8 обзора).

СКОРОСТИ — роста ЭМИТТАНСОВ: g_x = (1/εx)·dεx/dt, g_y = (1/εy)·dεy/dt, g_p = (1/σδ²)·dσδ²/dt (как xGrowthRate,
yGrowthRate, zGrowthRate у elegant ibsEmittance). Энергия — ПРОЕКТНАЯ (ring.design_mev), не суррогатная.

БЬОРКЕН–МТИНГВА (общий, с вертикальной дисперсией; форма Бейна, PRSTAB 5, 084403): амплитудная скорость
    1/T_i = 4π·A·(log)·⟨ ∫₀^∞ dλ λ^{1/2}/√det(L + λI) · [Tr L⁽ⁱ⁾·Tr (L + λI)⁻¹ − 3·Tr L⁽ⁱ⁾(L + λI)⁻¹] ⟩,
    A = r_e²·c·N / (64π²·β³γ⁴·εx·εy·σs·σδ),   L = L⁽ᵖ⁾ + L⁽ˣ⁾ + L⁽ʸ⁾,
    L⁽ᵖ⁾ = γ²/σδ²·e₂e₂ᵀ,  L⁽ˣ⁾ = βx/εx·[[1, −γφx, 0], [−γφx, γ²Hx/βx, 0], [0, 0, 0]],  L⁽ʸ⁾ — то же для y,
    φ = η′ + α·η/β,  H = γ_тв·η² + 2α·η·η′ + β·η′²;   g = 2/T.
Интеграл по λ — через собственные числа L (3×3) на логарифмической сетке, точки кольца — векторно.

НАГАЙЦЕВ (PRSTAB 8, 064403; без вертикальной дисперсии) — через симметричный эллиптический интеграл Карлсона R_D
(scipy.special.elliprd). Независимая реализация той же физики: при ηy = 0 обязана совпасть с Б–М.

КУЛОНОВСКИЙ ЛОГАРИФМ (log) — соглашение, у каждого кода своё; `clog` — число или массив по точкам (локальный).
По умолчанию — локальный ln(b_max/b_min): b_max = min(σx, σy) (меньший размер пучка), b_min — квантовый предел
λ_C/(γθx) (у электронов ГэВ-энергий он больше классического r_e/(γθx)²; θx = √(εx/βx) — угловой разброс в лаб.
системе, γθx — скорость в системе пучка в единицах c). У SILA-26 это ≈ 13,6; elegant (ibsEmittance) даёт локально
13,3–14,7 — на ~6 % больше. Формула Б–М у нас и у elegant тождественна: локальные скорости в каждой точке
отличаются одним множителем для всех плоскостей (сверено), то есть разница — только в логарифме.

РАВНОВЕСИЕ (как ibsEmittance, связь через отношение κ = εy/εx и декременты):
    εx = εx0 / [(1 − τx·g_x/2) + κ·(τx/τy)·(1 − τy·g_y/2)],  εy = κ·εx,
    σδ² = σδ0² / (1 − τδ·g_p/2),   σs = σs0·(σδ/σδ0)·f_L  (f_L — удлинение сгустка двойной ВЧ, по умолчанию 1);
τ — амплитудные времена затухания. Без IBS: εx = εx0/(1 + κ·τx/τy) (распределение по декрементам).

ЧАСТИЦА (particle= у всех функций; None — электрон, числа прежние бит в бит): r_e → классический радиус частицы
r = q²·r_e·m_e/m, λ_C → её ƛ = ħ/mc (λ_C·m_e/m), γ и β — по её массе (формулы Б–М и Нагайцева общие, β ≠ 1 входит
через β³γ⁴ и γ в L-матрице). Отношение скоростей при одном γ и одной оптике — (r/r_e)²: при одинаковом
кулоновском логарифме у протона ×(m_e/m_p)² ≈ 2,97·10⁻⁷. Число частиц сгустка по току — I·T0/(|q|e), T0 = C/(β0c).
"""
import math

import numpy as np

R_E = 2.8179403262e-15
C_LIGHT = 299792458.0
ME_MEV = 0.51099895069
E_CHARGE = 1.602176634e-19


# ---------------------------------------------------------------- оптика
def optics_from_twiss(tw, s, circumference):
    """Оптика для IBS из dict твисса (ra.twiss: betax, alphax, etax, etaxp, betay, alphay, etay, etayp по строкам)
    и s строк; веса — трапеции по s (повторы s — элементы нулевой длины — веса 0)."""
    s = np.asarray(s, float)
    w = np.zeros_like(s)
    ds = np.diff(s)
    w[:-1] += 0.5 * ds; w[1:] += 0.5 * ds
    g = lambda k: np.asarray(tw.get(k, np.zeros_like(s)), float)
    return dict(s=s, w=w, circumference=float(circumference), betax=g("betax"), alphax=g("alphax"),
                etax=g("etax"), etaxp=g("etaxp"), betay=g("betay"), alphay=g("alphay"), etay=g("etay"),
                etayp=g("etayp"))


def optics(ring, orbit=None):
    """Оптика кольца по строкам track_elements (ra.twiss — машина как трекается) с весами по s."""
    import ring_analysis as ra
    tw = ra.twiss(ring, orbit=orbit)
    s = np.append(np.asarray(ring.s_out, float), ring.circumference)
    return optics_from_twiss(tw, s, ring.circumference)


def _avg(opt, v):
    return float(np.sum(opt["w"] * v) / np.sum(opt["w"]))


def _pt_of(particle):
    """Частица или None (электрон — прежняя арифметика)."""
    if particle is None:
        return None
    from . import particles as _pt
    p = _pt.get(particle)
    return None if p.is_electron else p


def _beam_consts(energy_mev, particle=None):
    """(γ, β); energy_mev — опорная энергия в смысле ядра (p0c); particle — частица (None — электрон)."""
    from .energy import gamma, beta
    p = _pt_of(particle)
    if p is None:
        return gamma(energy_mev), beta(energy_mev)
    return gamma(energy_mev, p), beta(energy_mev, p)


def _radius(particle=None):
    """Классический радиус частицы, м (электрон — R_E)."""
    p = _pt_of(particle)
    return R_E if p is None else p.classical_radius


def _phi_H(beta, alpha, eta, etap):
    phi = etap + alpha * eta / beta
    H = ((1 + alpha * alpha) / beta) * eta * eta + 2 * alpha * eta * etap + beta * etap * etap
    return phi, H


LAMBDA_C = 3.8615926796e-13       # приведённая комптоновская длина волны электрона, м


def coulomb_log(opt, ex, ey, sp, energy_mev, particle=None):
    """Локальный кулоновский логарифм по точкам (массив): ln(min(σx, σy)·γθx/λ_C), θx = √(εx/βx); λ_C — ƛ частицы."""
    g, _ = _beam_consts(energy_mev, particle)
    p = _pt_of(particle)
    lam = LAMBDA_C if p is None else LAMBDA_C * (ME_MEV / p.mass_mev)
    sx = np.sqrt(opt["betax"] * ex + (opt["etax"] * sp) ** 2)
    sy = np.sqrt(opt["betay"] * ey + (opt["etay"] * sp) ** 2)
    th = np.sqrt(ex / opt["betax"])
    return np.log(np.minimum(sx, sy) * g * th / lam)


def _clog_arr(opt, clog, ex, ey, sp, energy_mev, particle=None):
    if clog is None:
        return coulomb_log(opt, ex, ey, sp, energy_mev, particle)
    return np.broadcast_to(np.asarray(clog, float), np.shape(opt["s"]))


# ---------------------------------------------------------------- Бьоркен–Мтингва
def bm_rates(opt, ex, ey, sp, ss, N, energy_mev, clog=None, n_lambda=600, chunk=2048, local=False, particle=None):
    """Скорости роста эмиттансов (g_x, g_y, g_p) [1/с] по Бьоркену–Мтингве. local=True — ещё локальные
    (по точкам, без усреднения) в dict. particle — частица (None — электрон)."""
    g, b = _beam_consts(energy_mev, particle)
    cl = _clog_arr(opt, clog, ex, ey, sp, energy_mev, particle)
    n = len(opt["s"])
    bx, ax, dx, dxp = opt["betax"], opt["alphax"], opt["etax"], opt["etaxp"]
    by, ay, dy, dyp = opt["betay"], opt["alphay"], opt["etay"], opt["etayp"]
    phx, Hx = _phi_H(bx, ax, dx, dxp)
    phy, Hy = _phi_H(by, ay, dy, dyp)
    Lp = np.zeros((n, 3, 3)); Lp[:, 1, 1] = g * g / (sp * sp)
    Lx = np.zeros((n, 3, 3))
    Lx[:, 0, 0] = bx / ex; Lx[:, 0, 1] = Lx[:, 1, 0] = -g * phx * bx / ex; Lx[:, 1, 1] = g * g * Hx / ex
    Ly = np.zeros((n, 3, 3))
    Ly[:, 2, 2] = by / ey; Ly[:, 1, 2] = Ly[:, 2, 1] = -g * phy * by / ey; Ly[:, 1, 1] = g * g * Hy / ey
    L = Lp + Lx + Ly
    lam, Q = np.linalg.eigh(L)                                   # (n, 3), (n, 3, 3)
    lmin = max(float(np.min(lam[lam > 0])), 1e-300)
    lmax = float(np.max(lam))
    u = np.linspace(math.log(lmin) - 14.0, math.log(lmax) + 14.0, int(n_lambda))
    lv = np.exp(u)
    du = u[1] - u[0]
    wts = np.full(len(u), du); wts[0] = wts[-1] = 0.5 * du         # трапеции по u (подынтегральное гладкое)
    out_loc = {}
    res = []
    for Li in (Lx, Ly, Lp):
        Mi = np.einsum("nki,nkl,nlj->nij", Q, Li, Q)              # Qᵀ·L⁽ⁱ⁾·Q
        d = np.einsum("nii->ni", Mi)                              # диагональ (n, 3)
        tr = np.einsum("nii->n", Li)
        val = np.empty(n)
        for a in range(0, n, chunk):
            sl = slice(a, min(n, a + chunk))
            den = lam[sl, :, None] + lv[None, None, :]             # (m, 3, K)
            inv = 1.0 / den
            det = np.prod(den, axis=1)                            # (m, K)
            br = tr[sl, None] * inv.sum(axis=1) - 3.0 * np.einsum("mk,mkK->mK", d[sl], inv)
            f = np.sqrt(lv)[None, :] / np.sqrt(det) * br * lv[None, :]
            val[sl] = f @ wts
        res.append(val)
    A = _radius(particle) ** 2 * C_LIGHT * N / (64 * math.pi ** 2 * b ** 3 * g ** 4 * ex * ey * ss * sp)
    rates = tuple(2.0 * 4 * math.pi * A * _avg(opt, cl * v) for v in res)   # амплитудная → эмиттансная (×2)
    if local:
        out_loc = {k: 2.0 * 4 * math.pi * A * cl * v for k, v in zip(("gx", "gy", "gp"), res)}
        return rates + (dict(out_loc, clog=cl),)
    return rates


# ---------------------------------------------------------------- Нагайцев
def nagaitsev_rates(opt, ex, ey, sp, ss, N, energy_mev, clog=None, particle=None):
    """Скорости роста эмиттансов (g_x, g_y, g_p) [1/с] по Нагайцеву (вертикальная дисперсия не учитывается).
    particle — частица (None — электрон)."""
    from scipy.special import elliprd
    g, b = _beam_consts(energy_mev, particle)
    cl = _clog_arr(opt, clog, ex, ey, sp, energy_mev, particle)
    bx, ax, dx, dxp = opt["betax"], opt["alphax"], opt["etax"], opt["etaxp"]
    by = opt["betay"]
    phx = dxp + ax * dx / bx
    sx = np.sqrt(bx * ex + (dx * sp) ** 2)
    sy = np.sqrt(by * ey)
    axx = bx / ex
    ayy = by / ey
    a_s = axx * (dx * dx / (bx * bx) + phx * phx) + 1.0 / (sp * sp)
    a1 = 0.5 * (axx + g * g * a_s)
    a2 = 0.5 * (axx - g * g * a_s)
    sq = np.sqrt(a2 * a2 + g * g * axx * axx * phx * phx)
    l1, l2, l3 = ayy, a1 + sq, a1 - sq
    R1 = elliprd(1.0 / l2, 1.0 / l3, 1.0 / l1) / l1
    R2 = elliprd(1.0 / l3, 1.0 / l1, 1.0 / l2) / l2
    R3 = 3.0 * np.sqrt(l1 * l2 / l3) - (l1 / l3) * R1 - (l2 / l3) * R2
    Sp = 0.5 * g * g * (2 * R1 - R2 * (1 - 3 * a2 / sq) - R3 * (1 + 3 * a2 / sq))
    Sx = 0.5 * (2 * R1 - R2 * (1 + 3 * a2 / sq) - R3 * (1 - 3 * a2 / sq))
    Sxp = 3 * g * g * phx * phx * axx / sq * (R3 - R2)
    Ix = bx / (sx * sy) * (Sx + Sp * (dx * dx / (bx * bx) + phx * phx) + Sxp)
    Iy = by / (sx * sy) * (R2 + R3 - 2 * R1)
    Ip = Sp / (sx * sy)
    const = N * _radius(particle) ** 2 * C_LIGHT / (12 * math.pi * b ** 3 * g ** 5 * ss)
    return (const * _avg(opt, cl * Ix) / ex, const * _avg(opt, cl * Iy) / ey,
            const * _avg(opt, cl * Ip) / (sp * sp))


# ---------------------------------------------------------------- равновесие
def equilibrium(opt, rad, N, energy_mev, coupling=0.1, model="bm", clog=None, length_factor=None, tol=1e-7,
                max_iter=200, relax=0.5, particle=None):
    """Равновесные εx, εy, σδ, σs при N частиц в сгустке.

    rad — dict: ex0 (естественный эмиттанс без связи), sp0 (σδ0), ss0 (σs0 при σδ0, м), taux, tauy, taup [с,
    амплитудные]. coupling — κ = εy/εx (поддерживается). length_factor(sp) → множитель длины сгустка относительно
    линейной ВЧ (двойная ВЧ; None — 1). Возврат dict: ex, ey, sp, ss, gx, gy, gp (в равновесии), clog, iters,
    converged, ex_noibs, ey_noibs. particle — частица (None — электрон)."""
    rate = bm_rates if model == "bm" else nagaitsev_rates
    k = float(coupling)
    tx, ty, tp = rad["taux"], rad["tauy"], rad["taup"]
    ex0 = rad["ex0"] / (1.0 + k * tx / ty)
    ey0 = k * ex0
    sp0, ss0 = rad["sp0"], rad["ss0"]
    lf = (lambda sp: 1.0) if length_factor is None else length_factor
    ex, ey, sp = ex0, ey0, sp0
    ss = ss0 * lf(sp)
    cl = clog
    it, ok = 0, False
    gx = gy = gp = 0.0
    for it in range(1, max_iter + 1):
        ss = ss0 * (sp / sp0) * lf(sp)
        cl_i = _clog_arr(opt, clog, ex, ey, sp, energy_mev, particle)
        gx, gy, gp = (rate(opt, ex, ey, sp, ss, N, energy_mev, clog=cl_i)[:3] if particle is None else
                      rate(opt, ex, ey, sp, ss, N, energy_mev, clog=cl_i, particle=particle)[:3])
        den_x = (1 - tx * gx / 2) + k * (tx / ty) * (1 - ty * gy / 2)
        den_p = 1 - tp * gp / 2
        # IBS слабеет с ростом размеров: при «отрицательном» знаменателе текущий пучок просто слишком мал —
        # растим его и считаем дальше (не останов). Релаксация — в логарифмах.
        ex_n = rad["ex0"] / den_x if den_x > 0 else ex * 2.0
        sp_n = sp0 / math.sqrt(den_p) if den_p > 0 else sp * 1.5
        d = max(abs(ex_n / ex - 1), abs(sp_n / sp - 1))
        ex = ex ** (1 - relax) * ex_n ** relax
        sp = sp ** (1 - relax) * sp_n ** relax
        ey = k * ex
        cl = cl_i
        if d < tol:
            ok = True
            break
    ss = ss0 * (sp / sp0) * lf(sp)
    return dict(ex=ex, ey=ey, sp=sp, ss=ss, gx=gx, gy=gy, gp=gp, clog=_avg(opt, cl), iters=it, converged=ok,
                ex_noibs=ex0, ey_noibs=ey0, sp0=sp0, ss_noibs=ss0 * lf(sp0))


def bunch_population(current_ma_per_bunch, circumference, particle=None, energy_mev=None):
    """N частиц в сгустке по току сгустка [мА]: N = I·T0/(|q|e); T0 = C/c у электрона (прежнее), у прочих частиц —
    C/(β0c) (нужен energy_mev — опорный p0c)."""
    p = _pt_of(particle)
    if p is None:
        return current_ma_per_bunch * 1e-3 * (circumference / C_LIGHT) / E_CHARGE
    if energy_mev is None:
        raise ValueError("bunch_population: у не-электрона нужен energy_mev (p0c) — период T0 = C/(β0c)")
    _, b = _beam_consts(energy_mev, p)
    return current_ma_per_bunch * 1e-3 * (circumference / (b * C_LIGHT)) / (E_CHARGE * abs(p.charge))
