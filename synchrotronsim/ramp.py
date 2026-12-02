# -*- coding: utf-8 -*-
"""Подъём энергии (инструмент 14 обзора «Обзор кодов и опытов ускорителей»): программа E(t) и ВЧ, трекинг ядра с
опорной энергией на каждом обороте, огибающая (вторые моменты) с излучением, рассогласование магнитов и секступоль
вихревых токов камеры, прохождение критической энергии (переход γₜ) у адронов.

Частица — частица кольца (CppRing(particle=…), synchrotronsim.particles; электрон по умолчанию — его арифметика
бит в бит прежняя): γ, β, Bρ по её массе; потеря на излучение U0 ∝ q²·(m_e/m)⁴·E_tot⁴ (как коэффициенты СИ ядра),
квантовые C_q ∝ m_e/m; удар ВЧ |q|·V (напряжение программы — В на заряд e, энергия на прирост — |q|·V·sin φ);
время оборота у не-электрона T0 = C/(β0·c) — частота ВЧ ядра по умолчанию h·β0c/C следует энергии (у электрона
прежнее C_RF/c).

ПЕРЕХОД (критическая энергия γₜ = 1/√αc). η = αc − 1/γ² меняет знак: ниже перехода (η < 0) устойчивая фаза — на
подъёме синуса (φs = asin(U/|q|V)), выше — на спаде (π − φs). Программа ВЧ (RfProgram, transition_jump=True по
умолчанию) делает СКАЧОК ФАЗЫ φs → π − φs на обороте, где η опорной частицы меняет знак; transition_jump=False —
опыт «без скачка» (фаза остаётся на ветви старта ⇒ после перехода сгусток на неустойчивой точке). Огибающая
(envelope) по обе стороны перехода берёт |η| (ν_s, сепаратриса, σδ, σt); в окне ~T_c около перехода адиабатика
неверна — там transition_crossing: неадиабатическое время T_c = [π·β²E·γₜ³/(h·ω0²·|q|V·|cos φs|·γ̇)]^{1/3}
(E — полная энергия, эВ; вывод — линейные уравнения φ̇ = h·ω0·η·δ, δ̇ = |q|V·cos φs·ω0·φ/(2π·β²E) с η = η̇·t,
η̇ = 2γ̇/γₜ³, t = T_c·x ⇒ универсальная система φ′ = x·w, w′ = ±φ), длины и разброса у перехода — по
универсальному решению вторых моментов (σφ² = C0·ε_u, σw² = D0·ε_u, ε_u = εφδ·h·ω0·η̇·T_c²), нелинейное время
Джонсена T_nl = |η1|·σδ/η̇ (η1 = α1 + 3β²/(2γₜ²) при η0 = 0; α1 из ring_map: ΔC/C = αc·δ + α1·δ²).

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


def momentum(E, particle=None):
    """p·c, МэВ, по полной энергии E, МэВ (particle — частица; None — электрон)."""
    E = np.asarray(E, float)
    if particle is None:
        return np.sqrt(E * E - MC2_MEV ** 2)
    return np.sqrt(E * E - _en._m(particle) ** 2)


def _pp(particle):
    """Частица для synchrotronsim.energy: None у e± (масса и |q| электрона — та же арифметика, что раньше; знак
    заряда здесь не входит), иначе Particle."""
    if particle is None:
        return None
    from . import particles as _pt
    p = _pt.get(particle)
    return None if p.is_electron else p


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
    σ_δ,eq ∝ γ. eps_y_ratio — ε_y,eq/ε_x,eq (связь и вертикальная дисперсия; у плоского кольца без ошибок ≈ 0).
    particle — частица (None — электрон); alpha1 — второй порядок расширения орбиты ΔC/C = αc·δ + α1·δ² (η(δ),
    эффект Джонсена); follow_beta — время оборота T(E) = C/(β(E)·c) (у не-электрона при частоте ВЧ по умолчанию —
    она следует β0), иначе постоянное T0. Напряжения — В на заряд e (МВ), энергии — МэВ: энергия от ВЧ |q|·V."""

    def __init__(self, I, alphac, circumference, harmonic, T0, eps_y_ratio=0.0, particle=None, alpha1=0.0,
                 follow_beta=None):
        self.I1, self.I2, self.I3, self.I4, self.I5 = map(float, I)
        self.alphac = float(alphac)
        self.C = float(circumference)
        self.h = float(harmonic)
        self.T0 = float(T0)
        self.Jx = 1.0 - self.I4 / self.I2
        self.Jy = 1.0
        self.Jd = 2.0 + self.I4 / self.I2
        self.eps_y_ratio = float(eps_y_ratio)
        from . import particles as _pt
        self.particle = _pt.get(particle)                    # Particle (электрон по умолчанию)
        self.pp = _pp(particle)                              # для synchrotronsim.energy: None у e±
        self.qabs = abs(self.particle.charge)
        self.alpha1 = float(alpha1)
        self.follow_beta = (self.pp is not None) if follow_beta is None else bool(follow_beta)
        me = MC2_MEV / self.particle.mass_mev
        self._u0_scale = self.particle.charge ** 2 * me ** 4   # U0 ∝ q²·r_e·m_e·γ⁴ = q²·(m_e/m)⁴·E⁴ (у e± не входит)
        self._cq_scale = me                                  # C_q ∝ ƛ = ħ/(mc)

    @classmethod
    def from_ring(cls, ring, harmonic=None, eps_y_ratio=0.0, alpha1=None):
        """Константы по кольцу ядра: интегралы излучения, αc, кратность (ВЧ кольца), частица кольца. alpha1 — None:
        у не-электрона α1 из отображения оборота (ring_map.RingMap(…, order=3).momentum_compaction, точное тело),
        у e± 0 (не нужен); число — как задано."""
        import ring_matrix as rmx
        from . import particles as _pt
        ri = rmx.radiation_integrals(ring)
        h = harmonic if harmonic is not None else float((ring.rf or {}).get("harmonic", 0.0))
        T0 = (ring.rf_circumference() if ring.rf else ring.circumference) / C_LIGHT
        p = _pt.of_ring(ring)
        if alpha1 is None:
            alpha1 = 0.0
            if not p.is_electron:
                import ring_map as rm
                alpha1 = float(rm.RingMap(ring, order=3).momentum_compaction()[1][1])
        fixed = bool(ring.rf) and float((ring.rf or {}).get("freq_hz") or 0.0) > 0   # частота ВЧ задана — T постоянно
        return cls([ri[f"I{k}"] for k in range(1, 6)], ri["alphac"], ring.circumference, h, T0, eps_y_ratio,
                   particle=None if p.is_electron and p.charge == -1.0 else p, alpha1=alpha1,
                   follow_beta=(not p.is_electron) and not fixed)

    def T(self, E):
        """Время оборота, с, при опорном p0c = E: C/(β·c) при follow_beta, иначе T0."""
        if not self.follow_beta:
            return self.T0
        return self.C / (_en.beta(E, self.pp) * C_LIGHT)

    @property
    def gamma_t(self):
        return _en.gamma_t(self.alphac)

    @property
    def pc_t(self):
        """Опорный p0c перехода, МэВ (nan — перехода нет: αc ≤ 0)."""
        return _en.transition_pc(self.alphac, self.pp)

    def eta(self, E, delta=0.0):
        """η(δ) = η0 + η1·δ (energy.slip_factor; у e± при δ = 0 — прежняя формула αc − 1/γ²)."""
        if self.pp is None and self.alpha1 == 0.0 and np.all(np.asarray(delta) == 0.0):
            g = _en.gamma(E)
            return self.alphac - 1.0 / (g * g)
        return _en.slip_factor(self.alphac, E, self.pp, self.alpha1, delta)

    def U0(self, E):
        """Потеря энергии за оборот, МэВ (E — опорный p0c; излучение ∝ q²·(m_e/m)⁴·E_tot⁴; у не-электрона — точная
        потеря ×β0³, как ядро и ring_matrix.radiation_integrals)."""
        if self.pp is None:
            return C_GAMMA * (_en.total_energy(E) / 1e3) ** 4 * self.I2 / (2 * math.pi) * 1e3
        b0 = _en.beta(E, self.pp)
        return (C_GAMMA * (_en.total_energy(E, self.pp) / 1e3) ** 4 * self.I2 / (2 * math.pi) * 1e3 * self._u0_scale
                * b0 ** 3)

    def Jd_of(self, E):
        """Продольное число разделения: у e± 2 + D (прежнее), у прочих + 1/γ² (radiation_integrals, ядро)."""
        if self.pp is None:
            return self.Jd
        g = _en.gamma(E, self.pp)
        return self.Jd + 1.0 / (g * g)

    def taus(self, E):
        """(τ_x, τ_y, τ_δ), с — затухание амплитуд от излучения (у не-электрона 2·β²E·T0/(J·U0))."""
        Et = _en.total_energy(E, self.pp)
        if self.pp is not None:
            Et = _en.beta(E, self.pp) ** 2 * Et
        u = self.U0(E)
        T0 = self.T(E)
        return (2 * Et * T0 / (self.Jx * u), 2 * Et * T0 / (self.Jy * u), 2 * Et * T0 / (self.Jd_of(E) * u))

    def eps_x_eq(self, E):
        g = _en.gamma(E, self.pp)
        if self.pp is None:
            return C_Q * g * g * self.I5 / (self.Jx * self.I2)
        return C_Q * self._cq_scale * g * g * self.I5 / (self.Jx * self.I2 * _en.beta(E, self.pp))

    def sigma_delta_eq(self, E):
        g = _en.gamma(E, self.pp)
        if self.pp is None:
            return np.sqrt(C_Q * g * g * self.I3 / (self.Jd * self.I2))
        return np.sqrt(C_Q * self._cq_scale * g * g * self.I3 / (self.Jd_of(E) * self.I2 * _en.beta(E, self.pp)))

    def _qv(self, V):
        """Энергия ВЧ за оборот на единицу sin φ, МэВ: |q|·V."""
        V = np.asarray(V, float)
        return V if self.qabs == 1.0 else self.qabs * V

    def nu_s(self, E, V, U):
        """Синхротронная частота (малые амплитуды): √(h·|η|·√((|q|V)² − U²)/(2π·β²E)); V в МВ, U в МэВ. |η| — по
        обе стороны перехода (на устойчивой ветви фазы); η = 0 — 0."""
        E = np.asarray(E, float)
        return np.sqrt(self.h * np.abs(self.eta(E)) * np.sqrt(np.maximum(self._qv(V) ** 2 - np.asarray(U) ** 2, 0.0))
                       / (2 * math.pi * _en.beta2E(E, self.pp)))

    def delta_max(self, E, V, U):
        """Полувысота сепаратрисы по δ; NaN, если |q|V ≤ |U| (сепаратрисы нет). U < 0 — замедление (спуск энергии):
        формула чётна по U; U = 0 — стационарная сепаратриса, δ_max² = 2|q|V/(π·h·|η|·β²E). По обе стороны
        перехода — |η| (η = 0: inf)."""
        E = np.asarray(E, float); V = self._qv(V); U = np.abs(np.asarray(U, float))
        with np.errstate(invalid="ignore", divide="ignore"):
            q = V / U
            F = np.sqrt(q * q - 1.0) - np.arccos(1.0 / q)
            ae = np.abs(self.eta(E))
            d2 = 2 * U / (math.pi * self.h * ae * _en.beta2E(E, self.pp)) * F
            d2 = np.where(U == 0.0, 2 * V / (math.pi * self.h * ae * _en.beta2E(E, self.pp)), d2)
        return np.where(q > 1.0, np.sqrt(np.maximum(d2, 0.0)), np.nan)

    def volt_for_acceptance(self, E, U, delta):
        """Напряжение (МВ), при котором полувысота сепаратрисы = delta (U < 0 — замедление: по |U|)."""
        from scipy.optimize import brentq
        U = abs(float(U))
        k = float(delta) ** 2 * math.pi * self.h * abs(float(self.eta(E))) * float(_en.beta2E(E, self.pp)) / 2
        if U == 0.0:                                         # стационарная сепаратриса
            return k if self.qabs == 1.0 else k / self.qabs
        need = k / U
        q = brentq(lambda q: math.sqrt(q * q - 1.0) - math.acos(1.0 / q) - need, 1.0 + 1e-15, 1e9, xtol=1e-14)
        return q * U if self.qabs == 1.0 else q * U / self.qabs


class RfProgram:
    """Программа ВЧ: ровно одно из volt (МВ: число или функция V(t)), overvoltage (q: V = q·|U|, U = U0(E) + ΔE за
    оборот; U < 0 — спуск энергии), acceptance (полувысота сепаратрисы δ_rf — V подбирается). phase: "follow" — синхронная фаза ведётся
    программой (синхронная частица на t = 0 ядра), число — фиксированная фаза ядра, градусы (для ветви старта:
    после перехода со скачком — 180° − число).

    transition_jump — скачок фазы на переходе (по умолчанию включён): ветвь фазы — по знаку η(E) опорной частицы
    (ниже перехода asin, выше 180° − asin). False — фаза остаётся на ветви старта (begin), опыт «без скачка».
    Ветвь знает η только при переданных E и scal (RingScaling); без них — выше перехода (электронное кольцо)."""

    def __init__(self, volt=None, overvoltage=None, acceptance=None, phase="follow", transition_jump=True):
        if sum(v is not None for v in (volt, overvoltage, acceptance)) != 1:
            raise ValueError("RfProgram: задать ровно одно из volt, overvoltage, acceptance")
        self.volt_spec, self.q, self.acc = volt, overvoltage, acceptance
        self.phase = phase
        self.transition_jump = bool(transition_jump)
        self._below0 = None                                 # ветвь старта (ниже перехода?) — begin / первый вызов

    def begin(self, E, scal=None):
        """Запомнить ветвь старта программы (energy p0c E): нужна опыту без скачка и числовой фазе. Возврат self."""
        self._below0 = self.below(E, scal)
        return self

    @staticmethod
    def below(E, scal=None):
        """Ниже перехода (η(E) < 0)? Без E или scal — нет."""
        if E is None or scal is None:
            return False
        return bool(float(scal.eta(E)) < 0.0)

    def volt(self, t, E, U, scal=None):
        if self.volt_spec is not None:
            v = self.volt_spec(t) if callable(self.volt_spec) else self.volt_spec
            return float(v)
        if self.q is not None:
            qa = 1.0 if scal is None else scal.qabs
            return float(self.q) * abs(float(U)) if qa == 1.0 else float(self.q) * abs(float(U)) / qa
        if scal is None:
            raise ValueError("RfProgram(acceptance=…): нужны константы решётки (RingScaling)")
        return scal.volt_for_acceptance(E, U, self.acc)

    def branch_below(self, E=None, scal=None):
        """Ветвь фазы на энергии E: True — подъём синуса (asin), False — спад (180° − asin)."""
        if self._below0 is None:
            self._below0 = self.below(E, scal)
        return self.below(E, scal) if self.transition_jump else self._below0

    def phase_deg(self, V, U, E=None, scal=None):
        """Фаза ВЧ ядра, градусы: "follow" — синхронная |q|·V·sin φ = U на ветви branch_below(E); число — как есть
        на ветви старта, после перехода со скачком — 180° − число."""
        b = self.branch_below(E, scal)
        if self.phase != "follow":
            ph = float(self.phase)
            return ph if b == self._below0 else 180.0 - ph
        qa = 1.0 if scal is None else scal.qabs
        s = float(U) / float(V) if qa == 1.0 else float(U) / (qa * float(V))
        if not (abs(s) < 1.0):
            raise ValueError(f"RfProgram: напряжения {V:.4g} МВ не хватает на {U:.4g} МэВ за оборот (потеря + прирост)")
        if b:
            return math.degrees(math.asin(s))            # ниже перехода — на подъёме синуса
        return 180.0 - math.degrees(math.asin(s))       # выше перехода — синхронная фаза на падающем склоне


def stable_branch(scal, E, phase_deg):
    """Устойчива ли фаза ВЧ φ (градусы, ядро) при энергии E: η·cos φ < 0 (ниже перехода cos φ > 0, выше < 0)."""
    return bool(float(scal.eta(E)) * math.cos(math.radians(float(phase_deg))) < 0.0)


# ============================================================================ огибающая
def envelope(scal, program, rf, eps_x0, eps_y0, sigma_delta0, sigma_z0=None, t0=0.0, t1=None, n_steps=20000,
             n_out=1000, radiation=True, eps_z0=None):
    """Огибающая подъёма энергии (см. шапку). eps_* — геометрические эмиттансы, м·рад, при E(t0); sigma_z0 — м
    (None — согласованная с сепаратрисой длина); eps_z0 — продольный собственный эмиттанс в единицах ядра (м пути ×
    δ) вместо sigma_delta0/sigma_z0: A = β·E·εz/c — у выборки частиц σδ·σt ≠ εz, пока она не согласована с
    сепаратрисой (σδ колеблется на 2ν_s), а εz — тот самый инвариант. radiation=False — без СИ (только адиабатика; U0 = 0). Шаг — точная экспонента линейного уравнения на отрезке (константы
    по середине). Возврат dict массивов по n_out точкам: t, E, V, U0, U (потеря + прирост), phi_s (град), nu_s,
    delta_max, tau_x, tau_y, tau_d, eps_x_eq, sigma_delta_eq, eps_x, eps_y, sigma_delta, sigma_z, tau_q, survival,
    eta, stable.
    Переход: η, ν_s, сепаратриса — по |η|, фаза φs — ветвь программы rf (скачок на переходе — rf.transition_jump);
    stable — η·cos φs < 0. На неустойчивой ветви (опыт без скачка после перехода) размеров нет (NaN), survival = 0.
    Это адиабатическое приближение: в окне ~T_c около перехода (η → 0: σδ → ∞, σt → 0) оно неверно — там
    transition_crossing (конечные длина и разброс у перехода по неадиабатической теории)."""
    t1 = program.duration if t1 is None else float(t1)
    ts = np.linspace(float(t0), t1, int(n_steps) + 1)
    pp = getattr(scal, "pp", None)

    def bE(E):                                              # σ_E/σδ = β·p0c (у e± — p0c, как раньше)
        return E if pp is None else float(_en.beta(E, pp)) * E
    rf.begin(float(program(ts[0])), scal)

    def state(t):
        E = float(program(t)); Ed = float(program.rate(t))
        u0 = float(scal.U0(E)) if radiation else 0.0
        U = u0 + float(_en.beta(E, pp)) * Ed * scal.T(E)   # dE_tot/dt = β·d(p0c)/dt
        V = rf.volt(t, E, U, scal)
        return E, Ed, u0, U, V

    def phis(E, V, U):
        """Фаза программы (град) и устойчивость ветви."""
        qa = scal.qabs
        s = max(min(U / V if qa == 1.0 else U / (qa * V), 1.0), -1.0)
        b = rf.branch_below(E, scal)
        ph = math.degrees(math.asin(s)) if b else 180.0 - math.degrees(math.asin(s))
        return ph, stable_branch(scal, E, ph)

    E, Ed, u0, U, V = state(ts[0])
    T0 = scal.T(E)
    nus = float(scal.nu_s(E, V, U))
    ex, ey = float(eps_x0), float(eps_y0)
    if eps_z0 is not None:
        A = bE(E) * float(eps_z0) / C_LIGHT
    else:
        sd = float(sigma_delta0)
        if sigma_z0 is not None:
            st = sigma_z0 / C_LIGHT
        else:                                               # V ≤ |U| (ν_s = 0) — сепаратрисы нет, длины нет
            st = sd * abs(float(scal.eta(E))) * T0 / (2 * math.pi * nus) if nus > 0 else math.nan
        A = bE(E) * sd * st
    out_idx = set(np.linspace(0, len(ts) - 1, int(n_out)).round().astype(int).tolist())
    rec = {k: [] for k in ("t", "E", "V", "U0", "U", "phi_s", "nu_s", "delta_max", "tau_x", "tau_y", "tau_d",
                           "eps_x_eq", "sigma_delta_eq", "eps_x", "eps_y", "sigma_delta", "sigma_z", "tau_q",
                           "survival", "eta", "stable")}
    loss = 0.0

    def taus(E):
        return tuple(float(v) for v in scal.taus(E)) if radiation else (math.inf, math.inf, math.inf)

    def put(t, E, u0, U, V, ex, ey, A):
        nus = float(scal.nu_s(E, V, U))
        tx, ty, td = taus(E)
        ph, ok = phis(E, V, U)
        eta = float(scal.eta(E))
        if nus > 0 and ok:
            sd = math.sqrt(A * 2 * math.pi * nus / (bE(E) * abs(eta) * scal.T(E)))
            st = A / (bE(E) * sd)
        else:                                               # V ≤ |U|, η = 0 или неустойчивая ветвь — размеров нет
            sd = st = math.nan
        dm = float(scal.delta_max(E, V, U))
        xi = dm * dm / (2 * sd * sd) if np.isfinite(dm) else (math.inf if dm == math.inf else 0.0)   # inf: η = 0
        tq = (td / 2) * math.exp(xi) / xi if 0 < xi < 700 else (math.inf if xi >= 700 else 0.0)
        tq = tq if radiation else math.inf
        for k, v in (("t", t), ("E", E), ("V", V), ("U0", u0), ("U", U),
                     ("phi_s", ph), ("nu_s", nus), ("delta_max", dm),
                     ("tau_x", tx), ("tau_y", ty), ("tau_d", td), ("eps_x_eq", float(scal.eps_x_eq(E))),
                     ("sigma_delta_eq", float(scal.sigma_delta_eq(E))), ("eps_x", ex), ("eps_y", ey),
                     ("sigma_delta", sd), ("sigma_z", st * C_LIGHT), ("tau_q", tq), ("survival", math.exp(-loss)),
                     ("eta", eta), ("stable", ok)):
            rec[k].append(v)

    put(ts[0], E, u0, U, V, ex, ey, A)
    for n in range(len(ts) - 1):
        ta, tb = ts[n], ts[n + 1]
        dt = tb - ta
        E, Ed, u0, U, V = state(0.5 * (ta + tb))
        T0 = scal.T(E)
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
        ae = abs(float(scal.eta(E)))
        ok = phis(E, V, U)[1]
        if nus > 0 and ok:
            Aeq = bE(E) * sdq * sdq * ae * T0 / (2 * math.pi * nus)
            A = Aeq + (A - Aeq) * math.exp(-2.0 * dt / td)
            sd = math.sqrt(A * 2 * math.pi * nus / (bE(E) * ae * T0))
        else:
            sd = math.nan
        dm = float(scal.delta_max(E, V, U))                    # NaN — сепаратрисы нет (V ≤ |U|); U < 0 — спуск
        if nus > 0 and not ok:
            loss = math.inf                                     # неустойчивая ветвь фазы: сгусток распадается
        elif not radiation:
            pass
        elif np.isfinite(dm) and np.isfinite(sd):
            xi = dm * dm / (2 * sd * sd)
            loss += dt * (2.0 / td) * xi * math.exp(-xi) if xi < 700 else 0.0
        elif np.isnan(dm):                                      # сепаратрисы нет (η = 0: dm = inf — не потеря)
            loss = math.inf
        if (n + 1) in out_idx:
            E2, _, u02, U2, V2 = state(tb)
            put(tb, E2, u02, U2, V2, ex, ey, A)
    return {k: np.array(v) for k, v in rec.items()}


# ============================================================================ прохождение перехода
_UNIV_CACHE = {}


def transition_moments(x, jump=True, X=200.0):
    """Универсальная задача перехода (см. шапку): φ′ = x·w, w′ = b(x)·φ, b = +1 при x < 0; при x > 0 b = −1 со
    скачком фазы и +1 без него. Вторые моменты P = ⟨φ²⟩, R = ⟨φw⟩, W = ⟨w²⟩ на единицу эмиттанса ε_u
    (P·W − R² = 1): старт согласован с адиабатическим эллипсом при x = −X (P = √X, W = 1/√X; ошибка ~X^{−3/2}).
    x — точки (возрастающие, ≥ −X). Возврат (P, R, W) массивами."""
    from scipy.integrate import solve_ivp
    x = np.atleast_1d(np.asarray(x, float))
    if np.any(np.diff(x) < 0) or x[0] < -X:
        raise ValueError("transition_moments: x возрастают и ≥ −X")

    def rhs(s, y):
        b = 1.0 if (s < 0.0 or not jump) else -1.0
        P, R, W = y
        return [2.0 * s * R, s * W + b * P, 2.0 * b * R]
    y0 = [math.sqrt(X), 0.0, 1.0 / math.sqrt(X)]
    out = np.empty((3, x.size))
    neg = x[x <= 0.0]
    pos = x[x > 0.0]
    s1 = solve_ivp(rhs, (-X, 0.0), y0, method="DOP853", rtol=1e-11, atol=1e-14, dense_output=True)
    if neg.size:
        out[:, :neg.size] = s1.sol(neg)
    if pos.size:
        s2 = solve_ivp(rhs, (0.0, pos[-1]), s1.y[:, -1], method="DOP853", rtol=1e-11, atol=1e-14,
                       dense_output=True)
        out[:, neg.size:] = s2.sol(pos)
    return out[0], out[1], out[2]


def transition_constants(X=200.0):
    """(C0, D0, R0): σφ²/ε_u, σw²/ε_u и ⟨φw⟩/ε_u в момент перехода (x = 0) — от скачка не зависят."""
    if X not in _UNIV_CACHE:
        P, R, W = transition_moments([0.0], True, X)
        _UNIV_CACHE[X] = (float(P[0]), float(W[0]), float(R[0]))
    return _UNIV_CACHE[X]


def transition_time(program, pc_t, n=4001):
    """Момент t (с), когда программа p0c(t) проходит pc_t; None — не проходит."""
    from scipy.optimize import brentq
    ts = np.linspace(0.0, program.duration, int(n))
    f = np.asarray(program(ts), float) - float(pc_t)
    k = np.flatnonzero(np.sign(f[:-1]) * np.sign(f[1:]) <= 0)
    if not k.size:
        return None
    i = int(k[0])
    if f[i] == 0.0:
        return float(ts[i])
    return float(brentq(lambda t: float(program(t)) - float(pc_t), ts[i], ts[i + 1], xtol=1e-15))


def transition_crossing(scal, program, rf, eps_z=None, sigma_delta=None, radiation=False):
    """Неадиабатическая теория прохождения перехода (см. шапку) по константам кольца scal (RingScaling: частица,
    αc, α1, h, T(E)), программе p0c(t) и программе ВЧ. eps_z — продольный эмиттанс сгустка в единицах ядра (м пути ×
    δ) — для длины и разброса у перехода; sigma_delta — разброс для времени Джонсена (None — теоретический у перехода).
    Возврат dict: t_c (с), pc_t (МэВ), gamma_t, beta_t, gamma_dot (1/с), eta_dot (1/с), T0 (с), V (МВ), phi_s (град,
    ниже перехода), T_c (с), T_c_turns, eta1, а при eps_z: sigma_z (м), sigma_delta (у перехода), sigma_phi (рад),
    eps_u; T_nl (с) — Джонсен."""
    pp = scal.pp
    pc_t = float(scal.pc_t)
    if not np.isfinite(pc_t):
        raise ValueError("transition_crossing: у кольца нет перехода (αc ≤ 0)")
    t_c = transition_time(program, pc_t)
    if t_c is None:
        raise ValueError(f"transition_crossing: программа не проходит p0c перехода {pc_t:.6g} МэВ")
    m = scal.particle.mass_mev
    g_t = float(_en.gamma(pc_t, pp))
    b_t = float(_en.beta(pc_t, pp))
    T0 = float(scal.T(pc_t))
    w0 = 2 * math.pi / T0
    pdot = float(program.rate(t_c))                         # d(p0c)/dt, МэВ/с
    gdot = pdot * b_t / m                                   # dγ/dt = β·d(pc)/dt / m
    etadot = 2.0 * gdot / g_t ** 3
    u0 = float(scal.U0(pc_t)) if radiation else 0.0
    U = u0 + b_t * pdot * T0                                # МэВ за оборот
    V = float(rf.volt(t_c, pc_t, U, scal))
    s = U / (scal.qabs * V)
    if not abs(s) < 1.0:
        raise ValueError("transition_crossing: напряжения не хватает на прирост за оборот")
    cphi = math.sqrt(1.0 - s * s)
    E_ev = float(_en.total_energy(pc_t, pp)) * 1e6
    A = scal.h * w0 * abs(etadot)                            # φ̇ = A·t·δ
    B = scal.qabs * V * 1e6 * cphi * w0 / (2 * math.pi * b_t * b_t * E_ev)   # δ̇ = B·φ
    Tc = (1.0 / (A * B)) ** (1.0 / 3.0)
    eta1 = scal.alpha1 + 1.5 * b_t * b_t / (g_t * g_t)     # η1 при η0 = 0 (energy.slip_factor)
    out = dict(t_c=t_c, pc_t=pc_t, gamma_t=g_t, beta_t=b_t, gamma_dot=gdot, eta_dot=etadot, T0=T0, V=V,
               phi_s=math.degrees(math.asin(s)), T_c=Tc, T_c_turns=Tc / T0, eta1=eta1)
    if eps_z is not None:
        c_rf = T0 * C_LIGHT                                 # путь опорной частицы за оборот (часы ВЧ ядра)
        k = 2 * math.pi * scal.h / c_rf                     # φ = k·z
        eps_u = k * float(eps_z) * A * Tc * Tc
        C0, D0, _ = transition_constants()
        sphi = math.sqrt(C0 * eps_u)
        sdel = math.sqrt(D0 * eps_u) / (A * Tc * Tc)
        out.update(eps_u=eps_u, sigma_phi=sphi, sigma_z=sphi / k, sigma_delta=sdel)
    sd = sigma_delta if sigma_delta is not None else out.get("sigma_delta")
    if sd is not None:
        out["T_nl"] = abs(eta1) * float(sd) / abs(etadot)
    return out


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
    Кольцо после вызова остаётся на конечной энергии и с последними ВЧ/возмущениями.
    Частица — кольца (ring.particle). У не-электрона при частоте ВЧ по умолчанию время оборота T(E) = C/(β0·c)
    меняется с энергией — время программы набирается по оборотам (у e± и при заданной freq_hz — t = k·T, как
    раньше). Переход γₜ: фаза программы "follow" — по ветви rf.branch_below (скачок фазы на обороте смены знака η
    опорной частицы при rf.transition_jump)."""
    if rf is not None and not ring.rf:
        raise ValueError("track_ramp: программа ВЧ на кольце без ВЧ (rf=None)")
    from . import particles as _pt
    pp = _pp(_pt.of_ring(ring))
    fixed_T = pp is None or float((ring.rf or {}).get("freq_hz") or 0.0) > 0
    T = (ring.rf_circumference() if ring.rf else ring.circumference) / C_LIGHT

    def T_of(E):                                            # оборот опорной частицы на p0c = E (ядро: C/β0)
        return T if fixed_T else ring.circumference / (_en.beta(E, pp) * C_LIGHT)
    if n_turns is None:
        if fixed_T:
            n_turns = int(math.ceil((program.duration - t_start) / T))
        else:
            n_turns, tt = 0, float(t_start)
            while tt < program.duration:
                tt += T_of(float(program(tt)))
                n_turns += 1
    if scal is None and rf is not None:
        scal = RingScaling.from_ring(ring)
    if rf is not None:
        rf.begin(float(program(t_start)), scal)
    pert = bool(mistrack) or eddy is not None
    strengths = _strengths(ring) if pert else None
    Z = np.array(Z, float).reshape(-1, 6)
    rec = {k: [] for k in ("turn", "t", "E", "V", "phi", "alive", "mean", "sigma", "eps")}
    V = float(ring.rf["volt_mv"]) if ring.rf else 0.0
    ph = float(ring.rf["phase_deg"]) if ring.rf else 0.0
    E_now = None
    En = float(program(t_start))                            # нет оборотов (n_turns = 0) — энергия старта
    t_next = float(t_start)
    for k in range(int(n_turns)):
        if fixed_T:
            t = t_start + k * T
            Tk = T
        else:
            t = t_next
            Tk = T_of(float(program(t)))
            t_next = t + Tk
        E = float(program(t)); En = float(program(t + Tk))
        if E != E_now:
            ring.set_energy(E)
            E_now = E
        if pert and k % int(update_every) == 0:
            tm = t + 0.5 * update_every * Tk
            ring.apply_perturb(**perturbation(strengths, float(program(tm)), float(program.rate(tm)), mistrack, eddy))
        if rf is not None:
            U = (float(scal.U0(E)) if ring.sr else 0.0) + (_en.total_energy(En, pp) - _en.total_energy(E, pp))
            V = rf.volt(t, E, U, scal)
            ph = rf.phase_deg(V, U, E, scal)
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
    t_end = t_start + n_turns * T if fixed_T else t_next
    for key, v in (("turn", turn0 + n_turns), ("t", t_end), ("E", En), ("V", V), ("phi", ph),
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
    pk = rmx._particle_kw(ring)                       # сепаратор, вещество — по частице кольца (электрон — пусто)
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
        accC, accR = rmx.compose((accC, accR), rmx.element_matrix(m, **pk))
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
