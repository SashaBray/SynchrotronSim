# -*- coding: utf-8 -*-
"""Подъём энергии (инструмент 14 обзора «Обзор кодов и опытов ускорителей»): программа E(t) и ВЧ, трекинг ядра с
опорной энергией на каждом обороте, огибающая (вторые моменты) с излучением, рассогласование магнитов и секступоль
вихревых токов камеры.

Принцип. Поля магнитов в ядре нормированы на опорную жёсткость (k = QP·mat_*), поэтому кольцо «идеально следует»
энергии: при смене опорной энергии меняются только СИ изгибов (∝ γ³ и γ^2.5), нормировка удара ВЧ (ΔE/E) и
β(δ) часов — `CppRing.set_energy`. Подъём энергии на обороте k:
    1) кольцо на E_k (set_energy), ВЧ — напряжение V_k и фаза φ_k программы;
    2) оборот ядра (магниты, СИ, квантовый шум, ВЧ в конце оборота);
    3) переход к опорному импульсу следующего оборота p_{k+1}: px, py ← px·r, py·r; 1 + δ ← (1 + δ)·r, r = p_k/p_{k+1}
       (поперечные импульсы частицы не меняются — меняется опора: это и есть адиабатическое затухание ε ∝ 1/p).
Энергия на прирост ΔE_k = E_{k+1} − E_k берётся у ВЧ: синхронная фаза sin φs = (U0(E) + ΔE)/V. В режиме
phase="follow" программа ведёт фазу так, что синхронная частица остаётся на t = 0 (как LLRF с программой фазы);
число — фиксированная фаза, пучок сам уходит на свою синхронную фазу. Время оборота — длина ВЧ-часов C_RF/c
(частота ВЧ постоянна, как у электронных бустеров; у 450 МэВ 1 − β = 6·10⁻⁷ — это равновесный сдвиг δ, физика).
Опорная величина ядра design_mev — по определению ядра p0·c (β(δ) = pc/√(pc² + m²)); программа E(t) — та же
величина (p0c), r = E_k/E_{k+1} в её нормировке. Где формулам нужна полная энергия, γ или β²E (вместо «E» при δ) —
synchrotronsim.energy; энергия на прирост за оборот — E_tot(p_{k+1}) − E_tot(p_k) (≈ β·Δp).

Огибающая (envelope) — уравнения вторых моментов при медленном (по сравнению с синхротронным периодом) подъёме:
    dε_x/dt = −(2/τ_x + ṗ/p)·ε_x + 2ε_x,eq(E)/τ_x          (то же для y с ε_y,eq = κ·ε_x,eq)
    dA/dt   = −(2/τ_δ)·(A − A_eq),  A = σ_E·σ_t — продольный адиабатический инвариант (∮ΔE dt);
    σ_δ = √(A·2πν_s/(E·η·T0)),  σ_t = A/(E·σ_δ),  ν_s = √(h·η·√(V² − U²)/(2πE)),  η = αc − 1/γ²,
U0 ∝ E⁴, τ ∝ E⁻³, ε_eq ∝ γ², σ_δ,eq ∝ γ — по интегралам излучения решётки (не зависят от энергии при идеальном
слежении). Сепаратриса: δ_max² = 2U/(π·h·η·E)·(√(q² − 1) − arccos(1/q)), q = V/U, U = U0 + ΔE за оборот;
квантовое время жизни τ_q = (τ_δ/2)·e^ξ/ξ, ξ = δ_max²/(2σ_δ²), доля живых exp(−∫dt/τ_q).

Рассогласование (Mistrack): относительная ошибка поля группы магнитов rel(E, Ė) — секторные изгибы (и DQ) FSE rel
(поле целиком, с градиентом и краевыми линзами, ×(1 + rel) при неподвижной геометрии — как FSE у elegant CSBEND),
прямые градиенты DK, секступоли DK2, октуполи DK3. (BSCALE для этого не годится: он поворачивает рамки вместе с
полем — граница поля «ездит», ошибка порядка rel·θ.)
Вихревые токи (Eddy): тонкие плоские стенки камеры (проводимость σ, толщина d) на полузазоре g ярма с μ → ∞; закон
Фарадея E_z = Ḃ·x, ток σ·d·Ḃ·x в каждой стенке, закон Ампера по контуру через зазор и ярмо ⇒
ΔB_y(x) = μ0·σ·d·Ḃ·x²/(2g), т. е. B''/B0 = μ0·σ·d·(ṗ/p)/g при любом знаке поля; в ядре (конвенция elegant
CSBEND: F_y = 1 + b1·x + b2·x²/2, b_n = k_n·ρ0) — dk2 = μ0·σ·d·(ṗ/p)/(g·ρ0). Возмущения обновляются раз в
update_every оборотов (apply_perturb: транзитные возмущения кольца заменяются; базовые — set_base — остаются).
"""
import math

import numpy as np

from . import energy as _en

MC2_MEV = 0.51099895069
C_LIGHT = 299792458.0
MU0 = 1.25663706212e-6
C_GAMMA = 8.846273435551005e-5      # м/ГэВ³ — потеря энергии (ring_matrix.C_GAMMA)
C_Q = 3.8319402812e-13              # м — квантовое возбуждение (ring_matrix.C_Q)


def momentum(E):
    """p·c, МэВ, по полной энергии E, МэВ."""
    E = np.asarray(E, float)
    return np.sqrt(E * E - MC2_MEV ** 2)


# ============================================================================ программа энергии
class EnergyProgram:
    """Энергия E(t), МэВ, t — секунды от начала программы. Вне [0; duration] — крайние значения.

        EnergyProgram.cosine(450, 2500, 0.5, flat1=0.1)  — плавный подъём E0 + (E1 − E0)·(1 − cos πτ/T)/2
        EnergyProgram.linear(450, 2500, 0.5)              — линейный (скачки Ė на краях)
        EnergyProgram.table(t, E)                         — таблица, монотонный кубический сплайн (PCHIP)
        EnergyProgram.constant(2500, 0.01)                — стол"""

    def __init__(self, f, df, duration, label=""):
        self._f, self._df = f, df
        self.duration = float(duration)
        self.label = label

    def __call__(self, t):
        t = np.clip(np.asarray(t, float), 0.0, self.duration)
        return self._f(t)

    def rate(self, t):
        """dE/dt, МэВ/с (0 вне программы)."""
        t = np.asarray(t, float)
        inside = (t >= 0.0) & (t <= self.duration)
        return np.where(inside, self._df(np.clip(t, 0.0, self.duration)), 0.0)

    @classmethod
    def constant(cls, E, duration):
        E = float(E)
        return cls(lambda t: np.full_like(t, E), lambda t: np.zeros_like(t), duration, f"стол {E:g} МэВ")

    @classmethod
    def _flats(cls, E0, E1, T, flat0, flat1, f, df, label):
        a, b = float(flat0), float(flat0) + float(T)

        def F(t):
            u = np.clip((t - a) / T, 0.0, 1.0)
            return E0 + (E1 - E0) * f(u)

        def D(t):
            u = (t - a) / T
            return np.where((u >= 0.0) & (u <= 1.0), (E1 - E0) / T * df(np.clip(u, 0.0, 1.0)), 0.0)

        return cls(F, D, b + float(flat1), label)

    @classmethod
    def cosine(cls, E0, E1, T, flat0=0.0, flat1=0.0):
        """Плавный подъём за T секунд (Ė = 0 на краях — как полупериод резонансного питания бустера) со столами."""
        return cls._flats(float(E0), float(E1), float(T), flat0, flat1, lambda u: 0.5 * (1.0 - np.cos(np.pi * u)),
                          lambda u: 0.5 * np.pi * np.sin(np.pi * u), f"cos {E0:g}→{E1:g} МэВ за {T:g} с")

    @classmethod
    def linear(cls, E0, E1, T, flat0=0.0, flat1=0.0):
        return cls._flats(float(E0), float(E1), float(T), flat0, flat1, lambda u: u, lambda u: np.ones_like(u),
                          f"линейно {E0:g}→{E1:g} МэВ за {T:g} с")

    @classmethod
    def table(cls, t, E):
        from scipy.interpolate import PchipInterpolator
        t = np.asarray(t, float); E = np.asarray(E, float)
        if t[0] != 0.0 or np.any(np.diff(t) <= 0):
            raise ValueError("EnergyProgram.table: t с нуля и строго возрастает")
        p = PchipInterpolator(t, E)
        d = p.derivative()
        return cls(lambda x: p(x), lambda x: d(x), t[-1], "таблица")


# ============================================================================ константы решётки и сепаратриса
class RingScaling:
    """Константы решётки для огибающей и программы ВЧ: интегралы излучения I1…I5 (не зависят от энергии при
    идеальном слежении магнитов), αc, кратность h, период ВЧ-часов T0. Масштабы: U0 ∝ E⁴, τ ∝ E⁻³, ε_eq ∝ γ²,
    σ_δ,eq ∝ γ. eps_y_ratio — ε_y,eq/ε_x,eq (связь и вертикальная дисперсия; у плоского кольца без ошибок ≈ 0)."""

    def __init__(self, I, alphac, circumference, harmonic, T0, eps_y_ratio=0.0):
        self.I1, self.I2, self.I3, self.I4, self.I5 = map(float, I)
        self.alphac = float(alphac)
        self.C = float(circumference)
        self.h = float(harmonic)
        self.T0 = float(T0)
        self.Jx = 1.0 - self.I4 / self.I2
        self.Jy = 1.0
        self.Jd = 2.0 + self.I4 / self.I2
        self.eps_y_ratio = float(eps_y_ratio)

    @classmethod
    def from_ring(cls, ring, harmonic=None, eps_y_ratio=0.0):
        import ring_matrix as rmx
        ri = rmx.radiation_integrals(ring)
        h = harmonic if harmonic is not None else float((ring.rf or {}).get("harmonic", 0.0))
        T0 = (ring.rf_circumference() if ring.rf else ring.circumference) / C_LIGHT
        return cls([ri[f"I{k}"] for k in range(1, 6)], ri["alphac"], ring.circumference, h, T0, eps_y_ratio)

    def eta(self, E):
        g = _en.gamma(E)
        return self.alphac - 1.0 / (g * g)

    def U0(self, E):
        """Потеря энергии за оборот, МэВ (E — опорный p0c; излучение ∝ E_tot⁴)."""
        return C_GAMMA * (_en.total_energy(E) / 1e3) ** 4 * self.I2 / (2 * math.pi) * 1e3

    def taus(self, E):
        """(τ_x, τ_y, τ_δ), с — затухание амплитуд от излучения."""
        Et = _en.total_energy(E)
        u = self.U0(E)
        return (2 * Et * self.T0 / (self.Jx * u), 2 * Et * self.T0 / (self.Jy * u), 2 * Et * self.T0 / (self.Jd * u))

    def eps_x_eq(self, E):
        g = _en.gamma(E)
        return C_Q * g * g * self.I5 / (self.Jx * self.I2)

    def sigma_delta_eq(self, E):
        g = _en.gamma(E)
        return np.sqrt(C_Q * g * g * self.I3 / (self.Jd * self.I2))

    def nu_s(self, E, V, U):
        """Синхротронная частота (малые амплитуды): √(h·η·√(V² − U²)/(2πE)); V, U в МэВ (МВ·e)."""
        E = np.asarray(E, float)
        return np.sqrt(self.h * self.eta(E) * np.sqrt(np.maximum(np.asarray(V) ** 2 - np.asarray(U) ** 2, 0.0))
                       / (2 * math.pi * _en.beta2E(E)))

    def delta_max(self, E, V, U):
        """Полувысота сепаратрисы по δ; NaN, если V ≤ |U| (сепаратрисы нет). U < 0 — замедление (спуск энергии):
        формула чётна по U; U = 0 — стационарная сепаратриса, δ_max² = 2V/(π·h·η·β²E)."""
        E = np.asarray(E, float); V = np.asarray(V, float); U = np.abs(np.asarray(U, float))
        with np.errstate(invalid="ignore", divide="ignore"):
            q = V / U
            F = np.sqrt(q * q - 1.0) - np.arccos(1.0 / q)
            d2 = 2 * U / (math.pi * self.h * self.eta(E) * _en.beta2E(E)) * F
            d2 = np.where(U == 0.0, 2 * V / (math.pi * self.h * self.eta(E) * _en.beta2E(E)), d2)
        return np.where(q > 1.0, np.sqrt(np.maximum(d2, 0.0)), np.nan)

    def volt_for_acceptance(self, E, U, delta):
        """Напряжение (МВ), при котором полувысота сепаратрисы = delta (U < 0 — замедление: по |U|)."""
        from scipy.optimize import brentq
        U = abs(float(U))
        k = float(delta) ** 2 * math.pi * self.h * float(self.eta(E)) * float(_en.beta2E(E)) / 2
        if U == 0.0:                                         # стационарная сепаратриса
            return k
        need = k / U
        q = brentq(lambda q: math.sqrt(q * q - 1.0) - math.acos(1.0 / q) - need, 1.0 + 1e-15, 1e9, xtol=1e-14)
        return q * U


class RfProgram:
    """Программа ВЧ: ровно одно из volt (МВ: число или функция V(t)), overvoltage (q: V = q·|U|, U = U0(E) + ΔE за
    оборот; U < 0 — спуск энергии), acceptance (полувысота сепаратрисы δ_rf — V подбирается). phase: "follow" — синхронная фаза ведётся
    программой (синхронная частица на t = 0 ядра), число — фиксированная фаза ядра, градусы."""

    def __init__(self, volt=None, overvoltage=None, acceptance=None, phase="follow"):
        if sum(v is not None for v in (volt, overvoltage, acceptance)) != 1:
            raise ValueError("RfProgram: задать ровно одно из volt, overvoltage, acceptance")
        self.volt_spec, self.q, self.acc = volt, overvoltage, acceptance
        self.phase = phase

    def volt(self, t, E, U, scal=None):
        if self.volt_spec is not None:
            v = self.volt_spec(t) if callable(self.volt_spec) else self.volt_spec
            return float(v)
        if self.q is not None:
            return float(self.q) * abs(float(U))
        if scal is None:
            raise ValueError("RfProgram(acceptance=…): нужны константы решётки (RingScaling)")
        return scal.volt_for_acceptance(E, U, self.acc)

    def phase_deg(self, V, U):
        if self.phase != "follow":
            return float(self.phase)
        s = float(U) / float(V)
        if not (abs(s) < 1.0):
            raise ValueError(f"RfProgram: напряжения {V:.4g} МВ не хватает на {U:.4g} МэВ за оборот (потеря + прирост)")
        return 180.0 - math.degrees(math.asin(s))       # выше перехода — синхронная фаза на падающем склоне


# ============================================================================ огибающая
def envelope(scal, program, rf, eps_x0, eps_y0, sigma_delta0, sigma_z0=None, t0=0.0, t1=None, n_steps=20000,
             n_out=1000, radiation=True, eps_z0=None):
    """Огибающая подъёма энергии (см. шапку). eps_* — геометрические эмиттансы, м·рад, при E(t0); sigma_z0 — м
    (None — согласованная с сепаратрисой длина); eps_z0 — продольный собственный эмиттанс в единицах ядра (м пути ×
    δ) вместо sigma_delta0/sigma_z0: A = E·εz/c — у выборки частиц σδ·σt ≠ εz, пока она не согласована с
    сепаратрисой (σδ колеблется на 2ν_s), а εz — тот самый инвариант. radiation=False — без СИ (только адиабатика; U0 = 0). Шаг — точная экспонента линейного уравнения на отрезке (константы
    по середине). Возврат dict массивов по n_out точкам: t, E, V, U0, U (потеря + прирост), phi_s (град), nu_s,
    delta_max, tau_x, tau_y, tau_d, eps_x_eq, sigma_delta_eq, eps_x, eps_y, sigma_delta, sigma_z, tau_q, survival."""
    t1 = program.duration if t1 is None else float(t1)
    ts = np.linspace(float(t0), t1, int(n_steps) + 1)
    T0 = scal.T0

    def state(t):
        E = float(program(t)); Ed = float(program.rate(t))
        u0 = float(scal.U0(E)) if radiation else 0.0
        U = u0 + float(_en.beta(E)) * Ed * T0               # dE_tot/dt = β·d(p0c)/dt
        V = rf.volt(t, E, U, scal)
        return E, Ed, u0, U, V

    E, Ed, u0, U, V = state(ts[0])
    nus = float(scal.nu_s(E, V, U))
    ex, ey = float(eps_x0), float(eps_y0)
    if eps_z0 is not None:
        A = E * float(eps_z0) / C_LIGHT
    else:
        sd = float(sigma_delta0)
        if sigma_z0 is not None:
            st = sigma_z0 / C_LIGHT
        else:                                               # V ≤ |U| (ν_s = 0) — сепаратрисы нет, длины нет
            st = sd * float(scal.eta(E)) * T0 / (2 * math.pi * nus) if nus > 0 else math.nan
        A = E * sd * st
    out_idx = set(np.linspace(0, len(ts) - 1, int(n_out)).round().astype(int).tolist())
    rec = {k: [] for k in ("t", "E", "V", "U0", "U", "phi_s", "nu_s", "delta_max", "tau_x", "tau_y", "tau_d",
                           "eps_x_eq", "sigma_delta_eq", "eps_x", "eps_y", "sigma_delta", "sigma_z", "tau_q",
                           "survival")}
    loss = 0.0

    def taus(E):
        return tuple(float(v) for v in scal.taus(E)) if radiation else (math.inf, math.inf, math.inf)

    def put(t, E, u0, U, V, ex, ey, A):
        nus = float(scal.nu_s(E, V, U))
        tx, ty, td = taus(E)
        if nus > 0:
            sd = math.sqrt(A * 2 * math.pi * nus / (E * float(scal.eta(E)) * T0))
            st = A / (E * sd)
        else:                                               # V ≤ |U| — сепаратрисы нет: размеров нет, пучок потерян
            sd = st = math.nan
        dm = float(scal.delta_max(E, V, U))
        xi = dm * dm / (2 * sd * sd) if np.isfinite(dm) else 0.0
        tq = (td / 2) * math.exp(xi) / xi if 0 < xi < 700 else (math.inf if xi >= 700 else 0.0)
        tq = tq if radiation else math.inf
        for k, v in (("t", t), ("E", E), ("V", V), ("U0", u0), ("U", U),
                     ("phi_s", 180.0 - math.degrees(math.asin(max(min(U / V, 1.0), -1.0)))), ("nu_s", nus), ("delta_max", dm),
                     ("tau_x", tx), ("tau_y", ty), ("tau_d", td), ("eps_x_eq", float(scal.eps_x_eq(E))),
                     ("sigma_delta_eq", float(scal.sigma_delta_eq(E))), ("eps_x", ex), ("eps_y", ey),
                     ("sigma_delta", sd), ("sigma_z", st * C_LIGHT), ("tau_q", tq), ("survival", math.exp(-loss))):
            rec[k].append(v)

    put(ts[0], E, u0, U, V, ex, ey, A)
    for n in range(len(ts) - 1):
        ta, tb = ts[n], ts[n + 1]
        dt = tb - ta
        E, Ed, u0, U, V = state(0.5 * (ta + tb))
        tx, ty, td = taus(E)
        pdot = Ed / E                                           # ṗ/p (программа — p0c)
        exq = float(scal.eps_x_eq(E))
        for name, tau, eq in (("x", tx, exq), ("y", ty, scal.eps_y_ratio * exq)):
            a = 2.0 / tau + pdot
            b = 2.0 * eq / tau
            cur = ex if name == "x" else ey
            e = math.exp(-a * dt)
            new = cur * e + (b / a) * (1.0 - e) if a != 0 else cur + b * dt
            if name == "x":
                ex = new
            else:
                ey = new
        nus = float(scal.nu_s(E, V, U))
        sdq = float(scal.sigma_delta_eq(E))
        if nus > 0:
            Aeq = E * sdq * sdq * float(scal.eta(E)) * T0 / (2 * math.pi * nus)
            A = Aeq + (A - Aeq) * math.exp(-2.0 * dt / td)
        sd = math.sqrt(A * 2 * math.pi * nus / (E * float(scal.eta(E)) * T0))
        dm = float(scal.delta_max(E, V, U))                    # NaN — сепаратрисы нет (V ≤ |U|); U < 0 — спуск
        if not radiation:
            pass
        elif np.isfinite(dm):
            xi = dm * dm / (2 * sd * sd)
            loss += dt * (2.0 / td) * xi * math.exp(-xi) if xi < 700 else 0.0
        else:
            loss = math.inf
        if (n + 1) in out_idx:
            E2, _, u02, U2, V2 = state(tb)
            put(tb, E2, u02, U2, V2, ex, ey, A)
    return {k: np.array(v) for k, v in rec.items()}


# ============================================================================ рассогласование и вихревые токи
class Mistrack:
    """Рассогласование группы магнитов с программой энергии: rel(E, Ė) → относительная ошибка поля (число или
    функция). elements — индексы магнитов кольца. Канал по полю магнита: секторный изгиб (и DQ) — FSE (всё поле
    изгиба ×(1 + rel), геометрия неподвижна), прямой градиент — DK, секступоль — DK2, октуполь — DK3."""

    def __init__(self, elements, rel, label=""):
        self.elements = [int(j) for j in elements]
        self.rel = rel
        self.label = label

    def value(self, E, Ed):
        return float(self.rel(E, Ed)) if callable(self.rel) else float(self.rel)

    @classmethod
    def remanent(cls, elements, b_rem, E_top, label="остаточное поле"):
        """Остаточное поле ярма b_rem (доля поля при E_top) при токе, программируемом пропорционально энергии:
        rel = b_rem·E_top/E — растёт к низкой энергии."""
        return cls(elements, lambda E, Ed: b_rem * E_top / E, label)

    @classmethod
    def excitation(cls, elements, curve, i_top, E_top, label="кривая возбуждения"):
        """Ток по линейной программе I = i_top·E/E_top, поле — по кривой возбуждения curve(I) (например
        control.current_stage.ExcitationCurve), программа выверена на E_top: rel = curve(I)/(curve(i_top)·E/E_top) − 1."""
        g_top = float(curve(i_top))
        return cls(elements, lambda E, Ed: float(curve(i_top * E / E_top)) / (g_top * E / E_top) - 1.0, label)


class Eddy:
    """Вихревые токи в камере изгибов (см. шапку): sigma — проводимость стенки, См/м; d — толщина, м; g — полузазор
    (половина внутренней высоты камеры), м; elements — изгибы (None — все секторные изгибы кольца)."""

    def __init__(self, sigma, d, g, elements=None):
        self.sigma, self.d, self.g = float(sigma), float(d), float(g)
        self.elements = None if elements is None else [int(j) for j in elements]

    def b2(self, pdot_over_p):
        """B''/B0, 1/м² — от знака поля не зависит."""
        return MU0 * self.sigma * self.d * pdot_over_p / self.g


def _strengths(ring):
    """Нужные рассогласованию силы магнитов: [(j, kind, theta0, Leff, k1, k2, k3, sector)]."""
    out = []
    for j, m in enumerate(ring.mags):
        out.append((j, str(getattr(m, "kind", "")), float(getattr(m, "theta0", 0.0) or 0.0),
                    float(getattr(m, "Leff", 0.0) or 0.0), float(getattr(m, "k1", 0.0) or 0.0),
                    float(getattr(m, "k2", 0.0) or 0.0), float(getattr(m, "k3", 0.0) or 0.0),
                    bool(getattr(m, "sector", False))))
    return out


def perturbation(strengths, E, Ed, mistrack=(), eddy=None):
    """Наборы возмущений (fses, dks, dk2s, dk3s) для apply_perturb при энергии E и Ė (МэВ/с)."""
    fs, dk, dk2, dk3 = {}, {}, {}, {}
    S = {s[0]: s for s in strengths}
    for mt in mistrack:
        r = mt.value(E, Ed)
        for j in mt.elements:
            _, kind, th, L, k1, k2, k3, sector = S[j]
            if sector:                                       # всё поле изгиба (с градиентом и мультиполями)
                fs[j] = (1.0 + fs.get(j, 0.0)) * (1.0 + r) - 1.0
                continue
            if k1:
                dk[j] = dk.get(j, 0.0) + k1 * r
            if k2:
                dk2[j] = dk2.get(j, 0.0) + k2 * r
            if k3:
                dk3[j] = dk3.get(j, 0.0) + k3 * r
    if eddy is not None:
        pdot = Ed / E                                           # ṗ/p (программа — p0c)
        b2 = eddy.b2(pdot)
        js = eddy.elements if eddy.elements is not None else [s[0] for s in strengths if s[7]]
        for j in js:
            _, kind, th, L, *_ = S[j]
            if th == 0.0:
                continue
            rho0 = -L / th                                   # ρ ядра (конвенция elegant: ρ > 0)
            dk2[j] = dk2.get(j, 0.0) + b2 / rho0
    return dict(fses=sorted(fs.items()), dks=sorted(dk.items()), dk2s=sorted(dk2.items()),
                dk3s=sorted(dk3.items()))


# ============================================================================ трекинг с подъёмом энергии
KERNEL_J = np.array([[0, 1, 0, 0, 0, 0], [-1, 0, 0, 0, 0, 0], [0, 0, 0, 1, 0, 0], [0, 0, -1, 0, 0, 0],
                     [0, 0, 0, 0, 0, -1], [0, 0, 0, 0, 1, 0]], float)
"""Симплектическая форма координат ядра (x, px, y, py, t, δ): t — путь с запаздыванием ⇒ продольная пара со знаком
минус (beam.symplectic_form на матрице оборота Сибири с ВЧ; проверяет тест TestRamp)."""


def eigen_emittances(S, J=KERNEL_J):
    """Собственные эмиттансы матрицы вторых моментов (|Im λ(Σ·J)|) — (εx, εy, εz) по наибольшей доле вектора;
    от дисперсии и связи не зависят. εz — в единицах (м пути, δ)."""
    lam, vec = np.linalg.eig(np.asarray(S, float) @ J)
    em = np.zeros(3)
    for k in range(6):
        if lam[k].imag <= 0:
            continue
        w = [np.sum(np.abs(vec[i:i + 2, k]) ** 2) for i in (0, 2, 4)]
        em[int(np.argmax(w))] = abs(lam[k].imag)
    return em


def beam_stats(Z, J=KERNEL_J):
    """Статистика пучка: n живых, центроид (6), σ (6), собственные эмиттансы (3)."""
    ok = np.all(np.isfinite(Z), axis=1)
    z = Z[ok]
    if len(z) < 8:
        return dict(alive=int(ok.sum()), mean=np.full(6, np.nan), sigma=np.full(6, np.nan), eps=np.full(3, np.nan))
    S = np.cov(z.T)
    return dict(alive=int(ok.sum()), mean=z.mean(0), sigma=np.sqrt(np.diag(S)), eps=eigen_emittances(S, J))


def track_ramp(ring, program, Z, rf=None, t_start=0.0, n_turns=None, turn0=0, record_every=1, mistrack=(), eddy=None,
               update_every=100, scal=None, J=KERNEL_J, progress=None):
    """Трекинг с подъёмом энергии (см. шапку). ring — CppRing (ВЧ sine обязателен при rf), Z — (n, 6) у плоскости
    кольца при энергии program(t_start). rf — RfProgram (None — ВЧ кольца как есть). Возмущения рассогласования и
    вихревых токов — раз в update_every оборотов (по середине отрезка). Возврат (Z, rec): rec — dict массивов по
    записям раз в record_every оборотов: turn, t, E, V, phi, alive, mean (k, 6), sigma (k, 6), eps (k, 3).
    Кольцо после вызова остаётся на конечной энергии и с последними ВЧ/возмущениями."""
    if rf is not None and not ring.rf:
        raise ValueError("track_ramp: программа ВЧ на кольце без ВЧ (rf=None)")
    T = (ring.rf_circumference() if ring.rf else ring.circumference) / C_LIGHT
    if n_turns is None:
        n_turns = int(math.ceil((program.duration - t_start) / T))
    if scal is None and rf is not None:
        scal = RingScaling.from_ring(ring)
    pert = bool(mistrack) or eddy is not None
    strengths = _strengths(ring) if pert else None
    Z = np.array(Z, float).reshape(-1, 6)
    rec = {k: [] for k in ("turn", "t", "E", "V", "phi", "alive", "mean", "sigma", "eps")}
    V = float(ring.rf["volt_mv"]) if ring.rf else 0.0
    ph = float(ring.rf["phase_deg"]) if ring.rf else 0.0
    E_now = None
    En = float(program(t_start))                            # нет оборотов (n_turns = 0) — энергия старта
    for k in range(int(n_turns)):
        t = t_start + k * T
        E = float(program(t)); En = float(program(t + T))
        if E != E_now:
            ring.set_energy(E)
            E_now = E
        if pert and k % int(update_every) == 0:
            tm = t + 0.5 * update_every * T
            ring.apply_perturb(**perturbation(strengths, float(program(tm)), float(program.rate(tm)), mistrack, eddy))
        if rf is not None:
            U = (float(scal.U0(E)) if ring.sr else 0.0) + (_en.total_energy(En) - _en.total_energy(E))
            V = rf.volt(t, E, U, scal)
            ph = rf.phase_deg(V, U)
            ring.set_rf(volt_mv=V, phase_deg=ph)
        if k % int(record_every) == 0:
            s = beam_stats(Z, J)
            for key, v in (("turn", turn0 + k), ("t", t), ("E", E), ("V", V), ("phi", ph), ("alive", s["alive"]),
                           ("mean", s["mean"]), ("sigma", s["sigma"]), ("eps", s["eps"])):
                rec[key].append(v)
        Z = ring.track(Z, 1, turn0=turn0 + k)
        if En != E:
            r = E / En                                       # опора ядра design_mev = p0·c (см. шапку)
            Z[:, 1] *= r; Z[:, 3] *= r
            Z[:, 5] = (1.0 + Z[:, 5]) * r - 1.0
        if progress is not None and (k + 1) % 1000 == 0:
            progress(k + 1, n_turns)
    if En != E_now:
        ring.set_energy(En)
    s = beam_stats(Z, J)
    for key, v in (("turn", turn0 + n_turns), ("t", t_start + n_turns * T), ("E", En), ("V", V), ("phi", ph),
                   ("alive", s["alive"]), ("mean", s["mean"]), ("sigma", s["sigma"]), ("eps", s["eps"])):
        rec[key].append(v)
    return Z, {k: np.array(v) for k, v in rec.items()}


# ============================================================================ оптика вдоль подъёма
def _nodes(ring, nodes=8):
    """β_x, β_y, η_x в узлах Гаусса–Лежандра внутри магнитов с полем (секторные изгибы — тело с краем входа, как
    ring_matrix.radiation_integrals; прямые с градиентом — толстая линза): [(j, w (м), βx, βy, ηx)]. Нужны интегралам
    первого порядка, где вклады F и D гасятся и усреднение по краям элемента не годится."""
    import ring_analysis as ra
    import ring_matrix as rmx
    u_n, w_n = np.polynomial.legendre.leggauss(nodes)
    accC, accR = np.zeros(6), np.eye(6)
    prev = ring.plane
    Rn, meta = [], []
    for j, m in enumerate(ring.mags):
        accC, accR = rmx.compose((accC, accR), rmx.junction_matrix(prev, m))
        L = float(getattr(m, "Leff", 0.0) or 0.0)
        th = float(getattr(m, "theta0", 0.0) or 0.0) if getattr(m, "sector", False) else 0.0
        k1 = float(getattr(m, "k1", 0.0) or 0.0)
        if L > 0 and getattr(m, "nonzero", False) and (th or k1):
            h = -th / L if th else 0.0
            e1 = rmx._edges(m)[0] if th else np.eye(6)
            for uu, ww in zip(u_n, w_n):
                Rn.append(rmx.sector_body(0.5 * (uu + 1.0) * L, h, k1) @ e1 @ accR)
                meta.append((j, 0.5 * ww * L))
        accC, accR = rmx.compose((accC, accR), rmx.element_matrix(m))
        prev = m
    accC, accR = rmx.compose((accC, accR), rmx.junction_matrix(prev, ring.plane))
    tw = ra.twiss_from_matrices(np.array(Rn + [accR]), np.arange(len(Rn) + 1), ring.circumference)
    return [(j, w, tw["betax"][i], tw["betay"][i], tw["etax"][i]) for i, (j, w) in enumerate(meta)]


def eddy_chromaticity(ring, eddy, pdot_over_p, nodes=8):
    """Сдвиг хроматичности от секступоля вихревых токов, первый порядок (конвенция MAD/elegant):
    Δξx = (1/4π)·Σ∫dk2·η·βx ds, Δξy = −(1/4π)·Σ∫dk2·η·βy ds."""
    b2 = eddy.b2(pdot_over_p)
    sx = sy = 0.0
    js = None if eddy.elements is None else set(eddy.elements)
    for j, w, bx, by, eta in _nodes(ring, nodes):
        m = ring.mags[j]
        if not getattr(m, "sector", False) or (js is not None and j not in js):
            continue
        dk2 = b2 / (-m.Leff / m.theta0)
        sx += w * dk2 * eta * bx
        sy += w * dk2 * eta * by
    return sx / (4 * math.pi), -sy / (4 * math.pi)


def mistrack_tune_shift(ring, mistrack, E, Ed=0.0, nodes=8):
    """Сдвиг частот от градиентных ошибок рассогласования, первый порядок: Δνx = (1/4π)·Σ∫βx·Δk1 ds,
    Δνy = −(1/4π)·Σ∫βy·Δk1 ds (Δk1 = k1·rel; дипольная часть рассогласования здесь не входит — она уводит энергию)."""
    rel = {}
    for mt in mistrack:
        r = mt.value(E, Ed)
        for j in mt.elements:
            rel[j] = rel.get(j, 0.0) + r
    sx = sy = 0.0
    for j, w, bx, by, _ in _nodes(ring, nodes):
        if j in rel:
            dk = float(ring.mags[j].k1) * rel[j]
            sx += w * bx * dk
            sy += w * by * dk
    return sx / (4 * math.pi), -sy / (4 * math.pi)
