# -*- coding: utf-8 -*-
"""Импеданс и вейки (инструмент 15 обзора): модели, формулы линейной теории, равновесие Хаиссински с вейком.

СОГЛАШЕНИЯ (как в synchrotronsim.beamloading / dualrf и ядре).
  τ — запаздывание частицы относительно опорных часов [с]; источник впереди (меньше τ), пробная — позади:
  Δt = τ_проб − τ_ист > 0. Вейк действует только назад (W(t) = 0 при t < 0).
  Импедансы — «инженерные» (e^{jωt}), Z(ω) = ∫W(t)e^{−jωt}dt (продольный), Z⊥(ω) = j∫W⊥(t)e^{−jωt}dt
  (поперечный); тогда Re Z ≥ 0, Re Z⊥(ω) нечётен и > 0 при ω > 0, у резистивной стенки Im Z > 0 (индуктивный).
  Продольный вейк W [В/Кл]: заряд q впереди меняет энергию пробной на ΔE = −e·q·W(Δt); сам заряд видит W(0+)/2
  (теорема о нагрузке пучком).
  Поперечный (дипольный) вейк W⊥ [В/Кл/м]: источник со смещением x и зарядом q даёт пробной Δx' = q·x·W⊥(Δt)/(E/e)
  в ТУ ЖЕ сторону (W⊥ > 0 на малых t; у Чао W1 = −W⊥).
  β-взвешивание: компонент стоит в точке с β; в нормированных координатах u = x/√β, p̂ = √β·x' + αx/√β удар
  Δp̂ = β·q·u·W⊥/(E/e). Сумма компонентов — W_эфф = Σ β_i·W⊥,i.

МОДЕЛИ.
  Resonator(Rs, Q, fr, plane): продольный Z = Rs/(1 + jQ(ω/ω_r − ω_r/ω)), W = (ω_r·Rs/Q)·e^{−αt}(cos ω̄t − α/ω̄·sin ω̄t);
  поперечный Z⊥ = (ω_r/ω)·Rs/(1 + jQ(ω/ω_r − ω_r/ω)) [Ом/м], W⊥ = (ω_r²·Rs/(Q·ω̄))·e^{−αt}·sin ω̄t;
  α = ω_r/(2Q), ω̄ = √(ω_r² − α²) (Q > ½; при Q ≤ ½ — апериодический, sinh/cosh).
  ResistiveWall(L, b, sigma, plane, yokoya): круглая труба радиуса b, толстая стенка, приближение t ≫ t0
  (t0 = (2b²/(Z0σ))^{1/3}/c — десятки фс у меди при b ~ 1 см): Z∥ = (1 + j)·L/(2πbσδ_s), δ_s = √(2/(μ0σω)),
  Z⊥ = (1 + j)·c·L/(πb³σδ_sω)·Y; W⊥ = (L/(πb³))·√(Z0·c/(πσt))·Y (Y — фактор Ёкои плоской камеры: 1 у круглой;
  у плоской π²/24 по x и π²/12 по y дипольные). Продольная резистивная стенка внутри сгустка — через импеданс
  (zlong_potential); в многооборотной связи не учитывается (мала).

ДАЛЬНИЕ ВЕЙКИ — сумма комплексных экспонент W(t) ≈ Re Σ a_k·e^{s_k t} (полюса): у резонатора — точно (один полюс),
у резистивной стенки t^{−1/2} = (2/√π)∫₀^∞ e^{−t u²} du на равномерной сетке по ln u (трапеция; ошибка ~10⁻⁵ на
[t_min, t_max]). По полюсам многосгустковый трекер ведёт рекуррентность по корзинам (scipy.signal.lfilter).

ФОРМУЛЫ ЛИНЕЙНОЙ ТЕОРИИ (сверки трекинга).
  loss_factor(σ_t): k = (1/π)∫₀^∞ Re Z·e^{−ω²σ²}dω (гауссов сгусток; потеря Q²·k).
  kick_factor(σ_t): k⊥ = (1/π)∫₀^∞ Im Z⊥·e^{−ω²σ²}dω; сдвиг моды 0 Δν = −Q·β·k⊥/(4π·E/e).
  cb_tune_shifts_wake: жёсткие точечные сгустки, M равных через T_b = T0/M, мода μ:
      Δν_μ = −(κ/4π)·Σ_{k≥1} W⊥(kT_b)·e^{−2πi·k(μ + ν)/M},  κ = q·β/(E/e);   рост 1/τ = −2π·Im Δν_μ / T0.
  cb_tune_shifts_impedance — то же через Σ_p Z⊥(ω_p), ω_p = (pM + μ + ν)·ω0 (Пуассон): Δν_μ = (jκ/(4πT_b))·ΣZ⊥.

ЧАСТИЦА. Формулы выше записаны для e (|q| = 1, β = 1, «E/e»). У частицы заряда q и скорости β: δ = |q|·ΔV/(β²E),
поперечный удар |q|·Q·x·W⊥/(β²E/e) (Q — модуль заряда сгустка) ⇒ везде E → β²E/|q| (κ = |q|·Q·β_f/(β²E/e));
η со знаком (ниже перехода < 0). boussard_threshold, haissinski, tmci_threshold принимают beta= и charge=
(по умолчанию 1 — электронная арифметика бит в бит).
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import List, Sequence

import numpy as np

C_LIGHT = 299792458.0
MU0 = 4e-7 * math.pi * (1.00000000055)              # μ0 (CODATA 2018 ≈ 4π·10⁻⁷·(1 + 5,5·10⁻¹⁰))
Z0 = MU0 * C_LIGHT                                   # 376,73 Ом
ME_EV = 0.51099895069e6


# ============================================================================== компоненты
@dataclass
class Resonator:
    """Резонатор: широкополосный (Q ~ 1) или узкополосный (HOM). Rs — Ом (продольный) или Ом/м (поперечный);
    beta — β-функция в месте компонента (для поперечного; продольному не нужна)."""
    Rs: float
    Q: float
    fr: float
    plane: str = "z"
    beta: float = 1.0
    name: str = ""

    @property
    def wr(self):
        return 2 * math.pi * self.fr

    @property
    def alpha(self):
        return self.wr / (2 * self.Q)

    def impedance(self, f):
        f = np.asarray(f, float)
        w = 2 * math.pi * f
        with np.errstate(divide="ignore", invalid="ignore"):
            den = 1.0 + 1j * self.Q * (w / self.wr - self.wr / w)
            Z = self.Rs / den
            if self.plane != "z":
                Z = Z * self.wr / w
        return np.where(f == 0, 0.0 + 0j, Z)

    def wake(self, t):
        """W(t) при t > 0 (В/Кл или В/Кл/м); при t < 0 — 0; в t = 0 продольный — W(0+)/2, поперечный — 0."""
        t = np.asarray(t, float)
        a, wr, Q, R = self.alpha, self.wr, self.Q, self.Rs
        out = np.zeros_like(t)
        m = t > 0
        tt = t[m]
        if Q > 0.5:
            wb = math.sqrt(wr * wr - a * a)
            if self.plane == "z":
                out[m] = wr * R / Q * np.exp(-a * tt) * (np.cos(wb * tt) - a / wb * np.sin(wb * tt))
            else:
                out[m] = wr * wr * R / (Q * wb) * np.exp(-a * tt) * np.sin(wb * tt)
        elif Q < 0.5:
            wb = math.sqrt(a * a - wr * wr)
            if self.plane == "z":
                out[m] = wr * R / Q * np.exp(-a * tt) * (np.cosh(wb * tt) - a / wb * np.sinh(wb * tt))
            else:
                out[m] = wr * wr * R / (Q * wb) * np.exp(-a * tt) * np.sinh(wb * tt)
        else:
            if self.plane == "z":
                out[m] = wr * R / Q * np.exp(-a * tt) * (1.0 - a * tt)
            else:
                out[m] = wr * wr * R / Q * tt * np.exp(-a * tt)
        if self.plane == "z":
            out[t == 0] = 0.5 * wr * R / Q
        return out

    def wake_integral(self, t):
        """Первообразная ∫₀^t W dt' (t ≥ 0) — для усреднения по корзинам."""
        t = np.asarray(t, float)
        a, wr, Q, R = self.alpha, self.wr, self.Q, self.Rs
        if Q <= 0.5:
            # численно (редкий случай)
            out = np.zeros_like(t)
            for i, x in np.ndenumerate(t):
                if x > 0:
                    g = np.linspace(0, x, 2001)
                    w = self.wake(g)
                    w[0] = 2.0 * w[0]                           # W(0+): wake(0) продольного — половина, поперечного — 0
                    out[i] = _trap(w, g)
            return out
        wb = math.sqrt(wr * wr - a * a)
        s = -a + 1j * wb
        if self.plane == "z":
            # W = Re[(ω_r R/Q)(1 + jα/ω̄)·e^{st}]  (cos − (α/ω̄) sin = Re[(1 + jα/ω̄)e^{jω̄t}])
            A = wr * R / Q * (1 + 1j * a / wb)
        else:
            # sin ω̄t = Re[−j e^{jω̄t}]
            A = wr * wr * R / (Q * wb) * (-1j)
        return np.real(A / s * (np.exp(s * np.maximum(t, 0.0)) - 1.0))

    def poles(self):
        """Полюса W(t) = Re Σ a_k·e^{s_k t} при t > 0: [(a, s)]."""
        a, wr, Q, R = self.alpha, self.wr, self.Q, self.Rs
        if Q <= 0.5:
            raise ValueError("полюса апериодического резонатора (Q ≤ ½) не реализованы")
        wb = math.sqrt(wr * wr - a * a)
        s = -a + 1j * wb
        if self.plane == "z":
            return [(wr * R / Q * (1 + 1j * a / wb), s)]
        return [(wr * wr * R / (Q * wb) * (-1j), s)]


@dataclass
class ResistiveWall:
    """Резистивная стенка круглой трубы радиуса b (м), длина L (м), проводимость sigma (См/м); yokoya — фактор
    Ёкои дипольного вейка (1 — круглая); beta — β в месте камеры. Модель толстой стенки (t ≫ t0)."""
    L: float
    b: float
    sigma: float
    plane: str = "x"
    yokoya: float = 1.0
    beta: float = 1.0
    name: str = ""

    def t0(self):
        """Характерное время короткого вейка (2b²/(Z0σ))^{1/3}/c."""
        return (2 * self.b ** 2 / (Z0 * self.sigma)) ** (1 / 3) / C_LIGHT

    def impedance(self, f):
        f = np.asarray(f, float)
        w = 2 * math.pi * np.abs(f)
        with np.errstate(divide="ignore", invalid="ignore"):
            ds = np.sqrt(2.0 / (MU0 * self.sigma * w))
            if self.plane == "z":
                Z = (1 + 1j) * self.L / (2 * math.pi * self.b * self.sigma * ds)
            else:
                Z = (1 + 1j) * C_LIGHT * self.L / (math.pi * self.b ** 3 * self.sigma * ds * w) * self.yokoya
        Z = np.where(f < 0, (-np.conj(Z) if self.plane != "z" else np.conj(Z)), Z)
        return np.where(f == 0, 0.0 + 0j, Z)

    def _A(self):
        return self.L / (math.pi * self.b ** 3) * math.sqrt(Z0 * C_LIGHT / (math.pi * self.sigma)) * self.yokoya

    def wake(self, t):
        t = np.asarray(t, float)
        if self.plane == "z":
            raise ValueError("продольная резистивная стенка во временной области не задана — через импеданс")
        out = np.zeros_like(t)
        m = t > 0
        out[m] = self._A() / np.sqrt(t[m])
        return out

    def wake_integral(self, t):
        if self.plane == "z":
            raise ValueError("продольная резистивная стенка во временной области не задана — через импеданс")
        t = np.asarray(t, float)
        return 2 * self._A() * np.sqrt(np.maximum(t, 0.0))

    def poles(self, t_min, t_max, per_decade=6, rel=1e-5):
        """t^{−1/2} ≈ Σ w_k e^{−u_k² t} на [t_min, t_max]: трапеция по v = ln u в (2/√π)∫e^{v}e^{−t e^{2v}}dv.
        Шаг h = 2π/ln(…)-ориентир: per_decade узлов на декаду u; хвосты отсекаются по rel."""
        if self.plane == "z":
            raise ValueError("дальний продольный вейк резистивной стенки не учитывается")
        # пределы по v: e^{−t_max u²} не мал при u ~ 1/√t_max; хвост ∫ при малых u ~ 2u_min/√π ≤ rel/√t_max
        v_lo = math.log(rel * math.sqrt(math.pi) / 2 / math.sqrt(t_max))
        v_hi = 0.5 * math.log(math.log(1.0 / rel) / t_min) + 1.0
        h = math.log(10.0) / per_decade
        v = np.arange(v_lo, v_hi + h, h)
        w = 2 / math.sqrt(math.pi) * h * np.exp(v)
        s = -np.exp(2 * v)
        A = self._A()
        return [(A * wk + 0j, sk + 0j) for wk, sk in zip(w, s)]


@dataclass
class TableImpedance:
    """Табличный импеданс Z(f) (из внешнего расчёта: ABCI/GdfidL/CST/IW2D) — только для формул и для
    продольного короткого вейка через частотную область; f — ≥ 0, Z — комплексные (для f < 0 — сопряжение
    продольного / −сопряжение поперечного)."""
    f: np.ndarray
    Z: np.ndarray
    plane: str = "z"
    beta: float = 1.0
    name: str = ""

    def impedance(self, f):
        f = np.asarray(f, float)
        af = np.abs(f)
        re = np.interp(af, self.f, np.real(self.Z), right=0.0)
        im = np.interp(af, self.f, np.imag(self.Z), right=0.0)
        Z = re + 1j * im
        if self.plane == "z":
            return np.where(f < 0, np.conj(Z), Z)
        return np.where(f < 0, -np.conj(Z), Z)


# ============================================================================== модель целиком
class Impedance:
    """Набор компонентов. Поперечные — с β своего места (β-взвешивание при суммировании)."""

    def __init__(self, components: Sequence = ()):
        self.components = list(components)

    def of(self, plane):
        return [c for c in self.components if c.plane == plane]

    def impedance(self, f, plane="z", weighted=True):
        """Σ Z (продольный) или Σ β·Z⊥ (поперечный, weighted) [Ом или Ом]."""
        out = np.zeros(np.shape(f), complex)
        for c in self.of(plane):
            out = out + c.impedance(f) * (c.beta if (plane != "z" and weighted) else 1.0)
        return out

    def wake(self, t, plane="z", weighted=True):
        out = np.zeros(np.shape(t))
        for c in self.of(plane):
            if hasattr(c, "wake"):
                out = out + c.wake(t) * (c.beta if (plane != "z" and weighted) else 1.0)
        return out

    def bin_kernel(self, dt, n, plane="z", weighted=True):
        """Усреднённый по корзине вейк на сдвигах k = 0…n−1 корзин ширины dt (частица ровно в центре своей корзины
        видит источник в центре корзины k назад): W̄_k = (1/dt)∫_{(k−½)dt}^{(k+½)dt} W; W̄_0 = (1/dt)∫_0^{dt/2} W
        (половина своей корзины — источник «впереди» наполовину)."""
        k = np.arange(n)
        lo = np.maximum((k - 0.5) * dt, 0.0)
        hi = (k + 0.5) * dt
        out = np.zeros(n)
        for c in self.of(plane):
            if not hasattr(c, "wake_integral"):
                continue
            try:
                I = c.wake_integral(hi) - c.wake_integral(lo)
            except ValueError:
                continue
            out += I / dt * (c.beta if (plane != "z" and weighted) else 1.0)
        return out

    def poles(self, plane, t_min, t_max, weighted=True, **kw):
        """Полюса суммарного дальнего вейка (β-взвешенного) для многосгусткового трекинга. Широкополосные
        резонаторы, затухающие быстрее t_min в e^{−50} раз, отбрасываются (дальний вейк от них — ноль)."""
        out = []
        for c in self.of(plane):
            wgt = c.beta if (plane != "z" and weighted) else 1.0
            if isinstance(c, Resonator):
                if c.alpha * t_min > 50:
                    continue
                out += [(a * wgt, s) for a, s in c.poles()]
            elif isinstance(c, ResistiveWall):
                if c.plane == "z":
                    continue
                out += [(a * wgt, s) for a, s in c.poles(t_min, t_max, **kw)]
        return out


def poles_wake(poles, t):
    """W(t) по полюсам (проверка подгонки)."""
    t = np.asarray(t, float)
    out = np.zeros(t.shape)
    for a, s in poles:
        out += np.real(a * np.exp(s * t))
    return out


# ============================================================================== частотные интегралы
def _res_nodes(imp, plane, w_lo, w_hi, step_at):
    """Узлы по ω вокруг узкополосных резонаторов (пик ширины ω_r/Q): где равномерная сетка даёт меньше 50 шагов
    step_at(ω_r) на полуширину α = ω_r/(2Q), добавляются узлы ω_r + α·sh(t), t — равномерно (сгущение к пику,
    симметрично относительно ω_r — нечётная часть Im Z⊥ гасится точно), до ±200 шагов сетки, где хвост пика
    ей уже разрешён."""
    out = []
    for c in imp.of(plane):
        if not isinstance(c, Resonator) or not (w_lo < c.wr < w_hi):
            continue
        hw, st = c.alpha, step_at(c.wr)
        if hw >= 50.0 * st:
            continue
        tm = math.asinh(200.0 * st / hw)
        w = c.wr + hw * np.sinh(np.linspace(-tm, tm, 2 * int(math.ceil(tm / 2e-3)) + 1))
        out.append(w[(w > w_lo) & (w < w_hi)])
    return np.concatenate(out) if out else np.zeros(0)


def _wgrid(sigma_t, fmax=None, n=200001, imp=None, plane="z"):
    """Сетка по ω в переменной v = √ω (ω = v², dω = 2v·dv): гасит особенность ω^{−½} резистивной стенки у нуля.
    imp — модель: вокруг узкополосных резонаторов плоскости plane сетка сгущается (_res_nodes)."""
    wmax = 2 * math.pi * (fmax or 8.0 / (2 * math.pi * sigma_t))
    v = np.linspace(0.0, math.sqrt(wmax), n)
    if imp is not None:
        dv = v[1] - v[0]
        extra = _res_nodes(imp, plane, 0.0, wmax, lambda w: 2.0 * math.sqrt(w) * dv)
        if extra.size:
            v = np.unique(np.concatenate([v, np.sqrt(extra)]))
    return v, v * v


def _trap(y, x):
    return float(np.trapezoid(y, x)) if hasattr(np, "trapezoid") else float(np.trapz(y, x))


def loss_factor(imp: Impedance, sigma_t, fmax=None):
    """k_loss [В/Кл] гауссова сгустка σ_t: (1/π)∫₀^∞ Re Z(ω)·e^{−ω²σ²}dω; потеря энергии Q²·k."""
    v, w = _wgrid(sigma_t, fmax, imp=imp, plane="z")
    Z = imp.impedance(w / (2 * math.pi), "z")
    y = np.real(Z) * np.exp(-(w * sigma_t) ** 2) * 2 * v
    return _trap(y, v) / math.pi


def kick_factor(imp: Impedance, sigma_t, plane="x", fmax=None):
    """k⊥ [В/Кл] (β-взвешенный, В/Кл/м · м): (1/π)∫₀^∞ Im(ΣβZ⊥)·e^{−ω²σ²}dω. Сдвиг моды 0 жёсткого сгустка
    Δν = −Q·k⊥/(4π·E/e) (k⊥ уже содержит β)."""
    v, w = _wgrid(sigma_t, fmax, imp=imp, plane=plane)
    f = w / (2 * math.pi)
    f[0] = f[1] * 1e-6
    Z = imp.impedance(f, plane)
    y = np.imag(Z) * np.exp(-(w * sigma_t) ** 2) * 2 * v
    y[0] = 0.0 if not np.isfinite(y[0]) else y[0]
    return _trap(y, v) / math.pi


def kick_factor_time(imp: Impedance, sigma_t, plane="x", n=4001, span=8.0):
    """То же во временной области: ∫∫λ(t)λ(t')W⊥(t − t')dtdt' (проверка соглашений Z ↔ W)."""
    t = np.linspace(-span * sigma_t, span * sigma_t, n)
    dt = t[1] - t[0]
    lam = np.exp(-t * t / (2 * sigma_t ** 2)) / (math.sqrt(2 * math.pi) * sigma_t)
    K = imp.bin_kernel(dt, n, plane)
    V = np.convolve(lam, K)[:n] * dt
    return float(np.sum(lam * V) * dt)


def loss_factor_time(imp: Impedance, sigma_t, n=4001, span=8.0):
    t = np.linspace(-span * sigma_t, span * sigma_t, n)
    dt = t[1] - t[0]
    lam = np.exp(-t * t / (2 * sigma_t ** 2)) / (math.sqrt(2 * math.pi) * sigma_t)
    K = imp.bin_kernel(dt, n, "z")
    V = np.convolve(lam, K)[:n] * dt
    return float(np.sum(lam * V) * dt)


# ============================================================================== многосгустковая теория
def cb_tune_shifts_wake(wake_fn, M, nu, kappa, T0, k_max=None, n_turns=200):
    """Комплексные сдвиги Δν_μ (μ = 0…M−1) жёстких точечных сгустков: −(κ/4π)·Σ_{k≥1} W(kT_b)·e^{−2πik(μ+ν)/M}.
    wake_fn(t) — β-взвешенный W⊥ [В/Кл]; κ = q/(E/e) (q — заряд сгустка, Кл; E/e — В); ν — полная частота."""
    Tb = T0 / M
    K = k_max or M * n_turns
    k = np.arange(1, K + 1)
    Wk = wake_fn(k * Tb)
    mu = np.arange(M)
    out = np.empty(M, complex)
    for m in mu:
        out[m] = -kappa / (4 * math.pi) * np.sum(Wk * np.exp(-2j * math.pi * k * (m + nu) / M))
    return out


def cb_tune_shifts_impedance(Z_fn, M, nu, kappa, T0, p_max=20000):
    """То же через импеданс: Δν_μ = (jκ/(4πT_b))·Σ_p Z⊥(ω_p), ω_p = (pM + μ + ν)ω0; Z_fn(f) — β-взвешенный Z⊥."""
    Tb = T0 / M
    f0 = 1.0 / T0
    p = np.arange(-p_max, p_max + 1)
    out = np.empty(M, complex)
    for m in range(M):
        out[m] = 1j * kappa / (4 * math.pi * Tb) * np.sum(Z_fn((p * M + m + nu) * f0))
    return out


def cb_tune_shifts_poles(poles, M, nu, kappa, T0):
    """То же, что cb_tune_shifts_wake, но для вейка в виде полюсов W = Re Σa·e^{st} — бесконечная сумма точно
    (геометрический ряд): Σ_{k≥1} Re(a·r^k)·e^{−iθk} = ½[a·r1/(1 − r1) + ā·r2/(1 − r2)], r1 = e^{sT_b − iθ},
    r2 = e^{s̄T_b − iθ}. Эталон для многосгусткового трекера (он ведёт те же полюса)."""
    Tb = T0 / M
    out = np.zeros(M, complex)
    for m in range(M):
        th = 2 * math.pi * (m + nu) / M
        acc = 0.0 + 0j
        for a, s in poles:
            r1 = np.exp(s * Tb - 1j * th)
            r2 = np.exp(np.conj(s) * Tb - 1j * th)
            acc += 0.5 * (a * r1 / (1 - r1) + np.conj(a) * r2 / (1 - r2))
        out[m] = -kappa / (4 * math.pi) * acc
    return out


def growth_rate(dnu, T0):
    """Скорость роста амплитуды [1/с] по комплексному сдвигу частоты (рост — Im Δν < 0)."""
    return -2 * math.pi * np.imag(dnu) / T0


# ============================================================================== продольное равновесие
def wake_voltage(lam, dt, kernel, Q):
    """Наведённое напряжение V_w(τ_i) = −Q·Σ_j λ_j·W̄(i − j)·dt по сетке (λ нормирована: Σλdt = 1)."""
    n = lam.size
    return -Q * np.convolve(lam, kernel[:n])[:n] * dt


def haissinski(tau, V_rf, U0, E, eta, T0, sigma_delta, Q, kernel, tol=1e-10, lam0=None, steps=None, beta=1.0,
               charge=1.0):
    """Равновесие Хаиссински с продольным вейком: λ(τ) ∝ exp(∫₀^τ (V_rf + V_w[λ] − U0)dτ'/(η·T0·σδ²·E)).
    tau — равномерная сетка [с] (вейк — усреднённый по корзине `kernel` той же dt); V_rf(τ) [В]; U0, E [эВ/В];
    η > 0 над критической (ниже — η < 0, V_rf на подъёме); частица: beta, charge — λ ∝ exp(∫(|q|(V_rf + V_w) − U0)dτ'/
    (η·T0·σδ²·β²E)). Решение — Ньютон–Крылов по ln λ с продолжением по заряду (steps ступеней от нуля);
    существование равновесия НЕ означает его устойчивость (выше порога микроволновой трекинг уходит от него).
    Возврат (λ, V_w, info)."""
    from scipy.optimize import newton_krylov
    dt = tau[1] - tau[0]
    c = 1.0 / (eta * T0 * sigma_delta ** 2 * E) if (beta == 1.0 and charge == 1.0) else \
        1.0 / (eta * T0 * sigma_delta ** 2 * beta * beta * E)
    qa = abs(float(charge))
    i0 = int(np.argmin(np.abs(tau)))

    def logdens(Vw):
        f = (V_rf + Vw - U0) * c if qa == 1.0 else (qa * (V_rf + Vw) - U0) * c
        F = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * dt)])
        F = F - F[i0]
        F = F - F.max()
        return F - math.log(np.exp(F).sum() * dt)

    g = logdens(np.zeros_like(tau)) if lam0 is None else np.log(np.maximum(lam0, 1e-300))
    steps = steps or (1 if Q == 0 else 8)
    info = dict(converged=True)
    for k in range(1, steps + 1):
        q = Q * k / steps

        def resid(gg, q=q):
            lam = np.exp(gg)
            return logdens(wake_voltage(lam, dt, kernel, q)) - gg
        try:
            g = newton_krylov(resid, g, f_tol=tol, maxiter=200, method="lgmres")
        except Exception as e:                                               # noqa: BLE001
            info = dict(converged=False, at_charge=q, error=str(e)[:120])
            break
    lam = np.exp(g)
    lam /= lam.sum() * dt
    Vw = wake_voltage(lam, dt, kernel, Q)
    info["resid"] = float(np.max(np.abs(logdens(Vw) - np.log(np.maximum(lam, 1e-300)))[lam > 1e-6 * lam.max()]))
    return lam, Vw, info


def moments(tau, lam):
    dt = tau[1] - tau[0]
    m = float(np.sum(tau * lam) * dt)
    s = float(np.sqrt(np.sum((tau - m) ** 2 * lam) * dt))
    return m, s


def boussard_threshold(Z_over_n, eta, E, sigma_delta, sigma_t, T0, beta=1.0, charge=1.0):
    """Порог микроволновой по Буссару (Кейл–Шнелл для сгустка): I_peak ≤ 2π|η|(β²E/(|q|e))σδ²/|Z/n|,
    I_peak = Q/(√(2π)σ_t); возврат — ток сгустка I_b = Q/T0 [А]. Оценка порядка (множитель ~1–3, см. обзор).
    beta, charge — скорость и заряд частицы (E — полная энергия, эВ; η со знаком — порог по |η|)."""
    Ee = E if (beta == 1.0 and charge == 1.0) else beta * beta * E / abs(charge)
    Ipk = 2 * math.pi * abs(eta) * Ee * sigma_delta ** 2 / abs(Z_over_n)
    Q = Ipk * math.sqrt(2 * math.pi) * sigma_t
    return Q / T0


def tmci_threshold(kick_factor_w, beta_func, nu_s, E, T0, beta=1.0, charge=1.0, factor=1.0):
    """Оценка порога TMCI (поперечная связь мод 0 и −1, короткий сгусток, широкополосный импеданс): сдвиг моды 0
    Δν = −|q|·Q·β_f·k⊥/(4π·β²E/e) (kick_factor; E — полная энергия, эВ) достигает factor·ν_s ⇒
    Q_th = factor·4π·ν_s·(β²E/e)/(|q|·β_f·k⊥); возврат — ток сгустка Q_th/T0 [А]. kick_factor_w — k⊥ [В/Кл/м],
    beta_func — β-функция в месте импеданса (или средняя). Оценка порядка (у трекинга — множитель ~1–2)."""
    Ee = E if (beta == 1.0 and charge == 1.0) else beta * beta * E / abs(charge)
    Q = factor * 4 * math.pi * abs(nu_s) * Ee / (abs(beta_func) * abs(kick_factor_w))
    return Q / T0


def z_over_n_effective(imp: Impedance, sigma_t, f0, fmax=None):
    """|Z/n|_эфф гауссова сгустка: Σ (Im Z(ω)/n)·h(ω)/Σ h(ω), h = e^{−ω²σ²} (Чжоу/Ченг), n = ω/ω0 — для
    широкополосной части (Im Z индуктивный)."""
    f = np.linspace(0.0, fmax or 8.0 / (2 * math.pi * sigma_t), 200001)[1:]
    extra = _res_nodes(imp, "z", 2 * math.pi * f[0], 2 * math.pi * f[-1], lambda w: 2 * math.pi * (f[1] - f[0]))
    if extra.size:
        # узкополосный резонатор: суммы → интегралы от ω = 0 на сгущённой сетке v = √ω (как loss_factor). Его
        # Im Z/n почти нечётен около f_r и вклад — малый остаток; отрезок [0, f₁] равномерной суммы (Im Z/n там
        # ≈ Rs·f0/(Q·f_r)) давал ошибку ∝ f₁·σ_f/f_r²: 6 % вклада резонатора на 0,3 ГГц при σ_t = 10 пс
        v, w = _wgrid(sigma_t, fmax, imp=imp, plane="z")
        f = w / (2 * math.pi)
        f[0] = f[1] * 1e-6                                   # узел ω = 0: вес 2v = 0, лишь бы без деления на 0
        h = np.exp(-(w * sigma_t) ** 2) * 2 * v
        return _trap(np.imag(imp.impedance(f, "z")) / (f / f0) * h, v) / _trap(h, v)
    w = 2 * math.pi * f
    h = np.exp(-(w * sigma_t) ** 2)
    Z = imp.impedance(f, "z")
    return float(np.sum(np.imag(Z) / (f / f0) * h) / np.sum(h))
