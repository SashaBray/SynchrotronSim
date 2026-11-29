# -*- coding: utf-8 -*-
"""Спектральный анализ пооборотных данных: линии, их опознание, RDT, сдвиг частот с амплитудой, вынужденные
колебания AC-диполя (инструмент 5 обзора). Модель первого порядка — для сверки измерения.

Сигнал плоскости — нормированная комплексная координата (как ring_analysis.tbt_tunes):
    z = (u − i(α·u + β·p_u))/√β = √(2J)·e^{iφ},   φ = 2πν·n + ψ0  (частота положительна).

ЛИНИИ. NAFF (ring_analysis.naff) даёт частоты и комплексные амплитуды у оборота 0; опознание — целые (a, b[, c])
с f ≡ a·νx + b·νy (+ c·νs) по модулю 1, порядок |a|+|b|+|c| ≤ order, ближайшая в пределах tol (при равенстве —
низший порядок).

RDT (Бартолини–Шмидт, Франки PRAB 17, 074001): первого порядка по мультиполям
    z_x(N) = √(2Jx)e^{iφx} − 2i Σ j·f_jklm (2Jx)^{(j+k−1)/2}(2Jy)^{(l+m)/2} e^{i[(1−j+k)φx + (m−l)φy]},
    z_y(N) = √(2Jy)e^{iφy} − 2i Σ l·f_jklm (2Jx)^{(j+k)/2}(2Jy)^{(l+m−1)/2} e^{i[(k−j)φx + (1−l+m)φy]},
линия (1−j+k, m−l) в x и (k−j, 1−l+m) в y. Модель (lattice_rdts):
    h_jklm = Σ_w −K_{n−1}L / (j!k!l!m!·2ⁿ) · iˡ⁺ᵐ · βx^{(j+k)/2} βy^{(l+m)/2} · e^{i[(j−k)Δφx + (l−m)Δφy]},
    f_jklm = h_jklm / (1 − e^{2πi[(j−k)νx + (l−m)νy]}),   n = j+k+l+m (3 — секступоль, 4 — октуполь),
Δφ — набег от точки наблюдения до элемента (вперёд по ходу, в пределах оборота). Нормировка h — как у Бенгтссона и
elegant (h21000 = −Σ K2L·βx^{3/2}e^{iφ}/16). С нашим знаком сигнала z измеренное f = −conj(·) от формулы выше —
это учтено в rdt_from_lines (проверено игрушечным кольцом: |f| и фаза совпадают с моделью; тест TestSpectral).

ADTS: ν(J) по набору амплитуд — наклон dν/dJ, J = |A|²/2 главной линии (как ring_map.normal_form, ε = 2J).

AC-ДИПОЛЬ (driven_amplitude): кикер θ·cos(2πν_d·n + ϕ) в точке k; установившиеся вынужденные колебания в точке
наблюдения — две бегущие волны (ν_d и −ν_d в z):
    z(n) = (θ√(β_k)/2)·[e^{i(2πν_d n+ϕ)}·e^{iΔ}/(e^{2πi(ν_d−ν)}·… )] — см. формулу в коде; при |ν_d − ν| ≪ 1 амплитуда
    |x| ≈ θ√(β_k β)/(4|sin π(ν_d − ν)|).
"""
import math

import numpy as np

import ring_analysis as ra


# ---- сигнал и линии ----------------------------------------------------------------------------------------
def normalized(u, pu, beta, alpha=0.0, orbit=(0.0, 0.0)):
    """z = (u − i(αu + βp))/√β относительно орбиты (u0, p0)."""
    u = np.asarray(u, float) - orbit[0]; pu = np.asarray(pu, float) - orbit[1]
    return (u - 1j * (alpha * u + beta * pu)) / math.sqrt(beta)


def lines(z, n=12, window=1, search=None):
    """Линии сигнала: (частоты в [0, 1), комплексные амплитуды у оборота 0), сильнейшие первыми (NAFF)."""
    f, a = ra.naff(np.asarray(z, complex), n, window=window, search=search)
    return np.asarray(f, float), np.asarray(a, complex)


def _wrap(d):
    d = d % 1.0
    return min(d, 1.0 - d)


def combos(order=4, with_s=False, s_order=2):
    """Целые сочетания (a, b, c) с |a|+|b|+|c| ≤ order, низшие порядки первыми."""
    out = []
    cs = range(-s_order, s_order + 1) if with_s else (0,)
    for a in range(-order, order + 1):
        for b in range(-order, order + 1):
            for c in cs:
                if 0 < abs(a) + abs(b) + abs(c) <= order:
                    out.append((a, b, c))
    out.sort(key=lambda q: (abs(q[0]) + abs(q[1]) + abs(q[2]), abs(q[2]), -q[0], -q[1]))
    return out


def identify(freqs, nux, nuy, nus=None, order=4, tol=1e-3):
    """Опознать линии: для каждой частоты — (a, b, c) или None (ни одно сочетание не ближе tol)."""
    cs = combos(order, with_s=nus is not None)
    out = []
    for f in np.ravel(freqs):
        best = None
        for q in cs:
            t = q[0] * nux + q[1] * nuy + (q[2] * nus if nus is not None else 0.0)
            d = _wrap(f - t)
            if d <= tol and (best is None or d < best[0] - 1e-12):
                best = (d, q)
        out.append(None if best is None else best[1])
    return out


def find_line(freqs, amps, target, tol=2e-4):
    """Амплитуда линии с частотой ≈ target (по модулю 1) или None."""
    for f, a in zip(freqs, amps):
        if _wrap(f - target) <= tol:
            return complex(a)
    return None


def spectrum(tbt, beta, alpha, orbit=None, n_lines=16, window=1):
    """Спектр обеих плоскостей по пооборотным данным (n, 6) у точки с Твиссом (βx, βy), (αx, αy):
    dict(x=(f, a), y=(f, a), nux, nuy, Ax, Ay, Jx, Jy) — главные линии и действия J = |A|²/2."""
    tbt = np.asarray(tbt, float)
    o = np.zeros(6) if orbit is None else np.asarray(orbit, float)
    zx = normalized(tbt[:, 0], tbt[:, 1], beta[0], alpha[0], (o[0], o[1]))
    zy = normalized(tbt[:, 2], tbt[:, 3], beta[1], alpha[1], (o[2], o[3]))
    fx, ax = lines(zx, n_lines, window); fy, ay = lines(zy, n_lines, window)
    nux, nuy = ra.tbt_tunes(tbt, beta, alpha, orbit=o, n_lines=min(8, n_lines))
    Ax = find_line(fx, ax, nux) if np.isfinite(nux) else None
    Ay = find_line(fy, ay, nuy) if np.isfinite(nuy) else None
    return dict(x=(fx, ax), y=(fy, ay), nux=float(nux), nuy=float(nuy), Ax=Ax, Ay=Ay,
                Jx=(abs(Ax) ** 2 / 2 if Ax is not None else 0.0), Jy=(abs(Ay) ** 2 / 2 if Ay is not None else 0.0))


# ---- RDT -------------------------------------------------------------------------------------------------
# Измеримые линии RDT первого порядка: имя → (j, k, l, m), плоскость, линия (a, b)
RDT_LINES = {
    "f3000": ((3, 0, 0, 0), "x", (-2, 0)),
    "f1200": ((1, 2, 0, 0), "x", (2, 0)),            # |f1200| = |f2100| (сопряжение: f*_jklm = f_kjml)
    "f1020": ((1, 0, 2, 0), "x", (0, -2)),
    "f1002": ((1, 0, 0, 2), "x", (0, 2)),
    "f0120": ((0, 1, 2, 0), "y", (1, -1)),
    "f1020y": ((1, 0, 2, 0), "y", (-1, -1)),
    "f0030": ((0, 0, 3, 0), "y", (0, -2)),            # у нормальных секступолей ноль (l+m нечётно ⇒ скью)
    "f4000": ((4, 0, 0, 0), "x", (-3, 0)),
    "f1300": ((1, 3, 0, 0), "x", (3, 0)),
    "f2002": ((2, 0, 0, 2), "x", (-1, 2)),
    "f2020": ((2, 0, 2, 0), "x", (-1, -2)),
    "f0040": ((0, 0, 4, 0), "y", (0, -3)),
    "f0013": ((0, 0, 1, 3), "y", (0, 3)),
}


def rdt_from_lines(sp, names=None, tol=2e-4):
    """RDT f_jklm (комплексные) по спектру `spectrum`: {имя: f} для найденных линий. Нужны обе главные линии
    (их фазы ψ0); линия ищется у (a·νx + b·νy) mod 1 по измеренным частотам."""
    out = {}
    Ax, Ay = sp["Ax"], sp["Ay"]
    if Ax is None:
        return out
    Jx2 = abs(Ax) ** 2
    Jy2 = abs(Ay) ** 2 if Ay is not None else 0.0
    psx = np.angle(Ax); psy = np.angle(Ay) if Ay is not None else 0.0
    for name in names or RDT_LINES:
        (j, k, l, m), plane, (a, b) = RDT_LINES[name]
        if (plane == "y" or l + m) and Ay is None:
            continue
        f, A = sp[plane]
        H = find_line(f, A, (a * sp["nux"] + b * sp["nuy"]) % 1.0, tol)
        if H is None:
            continue
        if plane == "x":
            den = -2j * j * Jx2 ** ((j + k - 1) / 2) * Jy2 ** ((l + m) / 2) * np.exp(1j * ((1 - j + k) * psx + (m - l) * psy))
        else:
            den = -2j * l * Jx2 ** ((j + k) / 2) * Jy2 ** ((l + m - 1) / 2) * np.exp(1j * ((k - j) * psx + (1 - l + m) * psy))
        out[name] = -np.conj(H / den)
    return out


def _drift_twiss(b, a, L):
    g = (1 + a * a) / b
    return b - 2 * a * L + g * L * L, a - g * L, math.atan2(L, b - a * L)


def lattice_rdts(ring, names=("f3000", "f1200", "f1020", "f1002"), tw=None):
    """RDT первого порядка по модели в плоскости наблюдения кольца (s = 0): секступольные (k2) и октупольные (k3)
    составляющие ВСЕХ элементов (включая изгибы), каждый элемент — по трапеции между Твиссом на входе и выходе.
    Возврат {имя: f} и {имя: h} (как lattice_rdts(…)[0], [1])."""
    if tw is None:
        tw = ra.twiss(ring)
    nux, nuy = float(tw["nux"]), float(tw["nuy"])
    bx, ax_, px = tw["betax"], tw["alphax"], tw["psix"]
    by, ay_, py = tw["betay"], tw["alphay"], tw["psiy"]
    n = ring.n_mag
    s_in, s_out = np.asarray(ring.s_in), np.asarray(ring.s_out)
    mags = ring.mags
    hs = {nm: 0j for nm in names}
    for jj in range(n):
        m = mags[jj]
        L = float(getattr(m, "Leff", 0.0) or 0.0)
        k2 = float(getattr(m, "k2", 0.0) or 0.0); k3 = float(getattr(m, "k3", 0.0) or 0.0)
        if (k2 == 0.0 and k3 == 0.0) or L <= 0:
            continue
        # вход: выход предыдущего (или плоскость, Твисс там = конец оборота) + дрейф до входа
        if jj == 0:
            b0x, a0x, p0x, b0y, a0y, p0y, gap = bx[-1], ax_[-1], 0.0, by[-1], ay_[-1], 0.0, float(s_in[0])
        else:
            b0x, a0x, p0x = bx[jj - 1], ax_[jj - 1], px[jj - 1]
            b0y, a0y, p0y = by[jj - 1], ay_[jj - 1], py[jj - 1]
            gap = float(s_in[jj] - s_out[jj - 1])
        bix, aix, dpx = _drift_twiss(b0x, a0x, gap); biy, aiy, dpy = _drift_twiss(b0y, a0y, gap)
        pts = ((bix, biy, p0x + dpx, p0y + dpy), (bx[jj], by[jj], px[jj], py[jj]))
        for nm in names:
            (j, k, l, mm), _pl, _ln = RDT_LINES[nm]
            order = j + k + l + mm
            KL = (k2 if order == 3 else (k3 if order == 4 else 0.0)) * L
            if KL == 0.0 or (l + mm) % 2:
                continue
            c = -KL / (math.factorial(j) * math.factorial(k) * math.factorial(l) * math.factorial(mm) * 2 ** order) \
                * (1j) ** (l + mm)
            acc = 0j
            for b_x, b_y, f_x, f_y in pts:
                acc += 0.5 * b_x ** ((j + k) / 2) * b_y ** ((l + mm) / 2) * np.exp(1j * ((j - k) * f_x + (l - mm) * f_y))
            hs[nm] += c * acc
    fs = {}
    for nm in names:
        (j, k, l, mm), _pl, _ln = RDT_LINES[nm]
        q = (j - k) * nux + (l - mm) * nuy
        fs[nm] = hs[nm] / (1 - np.exp(2j * math.pi * q))
    return fs, hs


# ---- сдвиг частот с амплитудой ---------------------------------------------------------------------------
def adts_fit(J, nu):
    """Наклон ν(J) = ν0 + (dν/dJ)·J по точкам (J в м — действие, ν — дробная частота): (ν0, dν/dJ, остаток СКО)."""
    J = np.asarray(J, float); nu = np.asarray(nu, float)
    ok = np.isfinite(J) & np.isfinite(nu)
    A = np.vstack([np.ones(ok.sum()), J[ok]]).T
    c, *_ = np.linalg.lstsq(A, nu[ok], rcond=None)
    res = nu[ok] - A @ c
    return float(c[0]), float(c[1]), float(np.sqrt(np.mean(res ** 2))) if ok.sum() > 2 else 0.0


# ---- вынужденные колебания (AC-диполь) -----------------------------------------------------------------
def driven_amplitude(theta, beta_k, psi_k, beta, nu, nu_d):
    """Установившиеся вынужденные колебания от кика θ·cos(2πν_d·n) в точке k (β_k, набег ψ_k от наблюдения до
    кикера по ходу) в точке наблюдения (β): x(n) = Re[X·e^{2πiν_d n}] + Re[X'·e^{−2πiν_d n}] — возврат
    (|x|-амплитуда на ν_d, комплексная амплитуда X). Сумма откликов x_m = θ√(β_kβ) Σ_{n<m} cos(2πν_d n)·
    sin(2π ν (m−n) − ψ_k) (кик в обороте n, наблюдение после — набег 2πν(m−n) − ψ_k, ψ_k ∈ [0, 2πν))."""
    a = math.sqrt(beta_k * beta) * theta
    # Σ_{k≥1} sin(2πνk − ψ)·e^{−2πiν_d k} — геометрические ряды (сходимость — бесконечно малым затуханием)
    def S(sign):
        q = np.exp(2j * math.pi * (sign * nu - nu_d))
        return q / (1 - q) * np.exp(-1j * sign * psi_k)
    X = a * (S(+1) - S(-1)) / (2j) / 2            # коэффициент при e^{2πiν_d m} (cos = (e^{+} + e^{−})/2)
    return 2 * abs(X), X


def driven_optics(tbt_rows, nu_d, n_lines=4, window=1):
    """По пооборотным показаниям BPM (turns, k) при вынужденных колебаниях: амплитуда и фаза линии ν_d в каждом
    BPM → (|A|, фаза рад). Фаза — у оборота 0 (обороты отсчитываются с начала окна)."""
    X = np.asarray(tbt_rows, float)
    amp = np.empty(X.shape[1]); ph = np.empty(X.shape[1])
    for i in range(X.shape[1]):
        x = X[:, i] - np.mean(X[:, i])
        f, a = lines(x.astype(complex), n_lines, window, search=(nu_d - 0.01, nu_d + 0.01))
        A = find_line(f, a, nu_d, tol=5e-3)
        if A is None:
            amp[i] = np.nan; ph[i] = np.nan
        else:
            amp[i] = 2 * abs(A); ph[i] = float(np.angle(A))          # действительный сигнал: две линии ±ν_d
    return amp, ph
