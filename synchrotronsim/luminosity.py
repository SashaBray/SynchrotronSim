# -*- coding: utf-8 -*-
"""Светимость коллайдера и встречные эффекты: замкнутые формы, интеграл перекрытия, макрочастицы, связь с ядром.

Светимость L — число событий в секунду на единицу сечения: L = n_b·f·N1·N2·(K/c)·∫∫ρ1·ρ2 d³r d(ct), ρ — нормированные
плотности сгустков в лабораторной рамке в момент t, K = √(|v1 − v2|² − |v1×v2|²/c²) — кинематический (Мёллеровский)
множитель потока: у ультрарелятивистских пучков под полууглом φ K/c = 2cos²φ (Napoly 1993; Furman 1991;
Herr & Muratori, CAS 2003, CERN-2006-002, с. 361). Отсюда:

  лобовая встреча равных гауссовых пучков   L0 = n_b·f·N1·N2/(4π·σx·σy)
  разные пучки                               L = n_b·f·N1·N2/(2π·Σx·Σy),  Σ² = σ1² + σ2²
  угол пересечения 2φ (Пивинский, DESY 77/18)  S = 1/√(1 + Φ²),  Φ = tg φ·Σz/Σx  (равные: σz·tg φ/σx) — ТОЧНО для
                                             гауссовых пучков без песочных часов (вывод — интеграл ниже);
  краб-резонаторы (Oide–Yokoya 1989)        Φ → Σz·(tg φ − tg θc)/Σx — наклон сгустка θc в рамке пучка (линейный
                                             краб, сдвиг x = tg θc·u): θc = φ — лобовая встреча, L = L0 точно;
  смещение пучков d (в плоскости пересечения)  exp(−d²/(2Σx²(1 + Φ²))), поперёк — exp(−d²/(2Σy²));
  песочные часы σ(s) = σ*·√(1 + s²/β*²)     равные β, лоб: R = √π·t·e^{t²}·erfc(t), t = β*/σz (Furman 1991);
                                             плоские (βx → ∞): R = (t/√π)·e^{t²/2}·K0(t²/2); общий случай с углом,
                                             смещениями и крабом — одномерный интеграл geometric_factor.

Общий эталон — overlap_numeric: интеграл ∫∫∫∫ ρ1ρ2 dx dy dz dt с произвольными σ, β*, α*, смещениями (dx, dy, dz),
крабом и crab waist (Raimondi–Shatilov–Zobov, LNF-07/003: талия по y пучка 1 в точке l = −x/tg 2φ, где частица с
отклонением x встречает ось пучка 2) — y и t берутся аналитически (гауссовы), x–z — правилом трапеций (для гладких
функций сходится экспоненциально). overlap_gaussian — тот же интеграл в замкнутой форме (4D гаусс) без песочных часов.

Макрочастицы (luminosity_from_particles): два набора 6D-координат в точке встречи (например, из трекинга ядра);
каждая частица — прямая в лабораторной рамке, размазанная гауссовым ядром (оценка плотности); вклад пары — интеграл
по времени произведения ядер (аналитически) — эталон без предположения о форме пучков. Смещение оценки ∝ h²
снимается экстраполяцией Ричардсона (h и h/2), статистическая ошибка — по разложению Хёфдинга (дисперсия
средних по строкам и столбцам матрицы пар).

Встречные эффекты (слабый–сильный, линейные): параметр встречи ξ = β·K/(4π·σx(σx+σy)) (lenses.tune_shift) с K —
lenses.beam_beam_K; при угле σ в плоскости пересечения → σ·√(1+Φ²) (Хирата: срезы сильного смещены на z·tg φ, их
поле в среднем — поле размытого распределения; песочные часы не входят). L = n_b·f·N·ξy·(1 + σy/σx,eff)/(|k1|·βy)
(k1 = K/N; у e±: |k1| = 2r_e/γ — классическая связь L ↔ ξ). Бимштралунг (Yokoya & Chen, LNP 400, 1992; Chen,
SLAC-PUB-4822): Υ_av = (5/6)·N·r²·γ/(α·σz·(σx+σy)), n_γ = 2,54·(α·σz/(ƛγ))·Υ·U0(Υ), δ_B = 1,24·(α·σz/(ƛγ))·Υ²·U1(Υ),
U0 = (1 + Υ^{2/3})^{−1/2}, U1 = (1 + (1,5Υ)^{2/3})^{−2}; разрушение (disruption) D = |K|·σz/(σ⊥(σx+σy)) = 4π·ξ·σz/β.
Для частицы заряда q и массы m: r → |q1q2|·r_e·m_e/m1, α → α·q1², ƛ → ħ/(m1c). С углом — оценка: длина
взаимодействия σz → σz/√(1+Φ²), фокусировка с σx√(1+Φ²) (beamstrahlung).

Связь с ядром: from_ring(ring) берёт сильный пучок из элемента BeamBeam6D (lattice.BeamBeam6D: bb6_K → N,
σx, σy, σz, φ, β*), оптику слабого пучка в точке встречи — ra.twiss кольца (с выключенной встречей), считает L, ξ,
бимштралунг; tune_shift_tracking — сдвиг частот трекингом ядра (NAFF) против формулы.

Соглашение о рамках: полуугол пересечения φ в плоскости x (plane="y" — вертикальное пересечение: роли x и y
меняются); пучок 1 летит вдоль n1 = (sin φ, 0, cos φ), пучок 2 — вдоль n2 = (sin φ, 0, −cos φ); поперечная
координата x ОБОИХ пучков отсчитывается вдоль лабораторной +x (у встречного в его правой тройке x₂ = −x), смещения
dx, dy — центры сгустков в своих рамках, dz > 0 — сгусток впереди (раньше приходит). Частица — synchrotronsim.particles
(электрон по умолчанию; встречный — античастица кольца, если не задан)."""
from __future__ import annotations

import dataclasses
import math
from typing import Optional

import numpy as np

C_LIGHT = 299792458.0
R_E = 2.8179403262e-15
M_E_MEV = 0.51099895069
ALPHA_FS = 1.0 / 137.0359895
SQ2PI = math.sqrt(2.0 * math.pi)


# ============================================================================================ частицы и сгусток
def _particle(p):
    from . import particles as pt
    return pt.get(p)


def _anti(p):
    """Античастица: та же масса, заряд с обратным знаком (e− ↔ e+, p ↔ p̄)."""
    from . import particles as pt
    if p.charge == -1.0 and p.mass_mev == pt.M_E_MEV:
        return pt.POSITRON
    if p.charge == 1.0 and p.mass_mev == pt.M_E_MEV:
        return pt.ELECTRON
    return pt.Particle(f"anti-{p.name}", p.mass_mev, -p.charge, p.anomaly, p.spin)


def _pair(particle, opposing_particle):
    p = _particle(particle)
    o = _anti(p) if opposing_particle is None else _particle(opposing_particle)
    return p, o


@dataclasses.dataclass
class Bunch:
    """Гауссов сгусток в точке встречи (в своей рамке): n_particles — частиц; sigma_* — СКО размеров в точке встречи, м;
    beta_*/alpha_* — функции Твисса в точке встречи (β = 0 — без «песочных часов» в этой плоскости):
    σ(l)² = σ²·(1 − 2(α/β)·l + (1+α²)/β²·l²), l — путь вдоль оси пучка от точки встречи; dx, dy — смещение центра, м;
    dz — продольное (> 0 — впереди, ошибка синхронизации ×c); crab — половина краб-угла θc (наклон сгустка в плоскости
    пересечения, рад; θc = φ — полная компенсация); crab_waist — доля сдвига талии y по Раймонди (0…1; 1 — талия в
    l = −x/tg 2φ); velocity — β = v/c."""
    n_particles: float
    sigma_x: float
    sigma_y: float
    sigma_z: float
    beta_x: float = 0.0
    beta_y: float = 0.0
    alpha_x: float = 0.0
    alpha_y: float = 0.0
    dx: float = 0.0
    dy: float = 0.0
    dz: float = 0.0
    crab: float = 0.0
    crab_waist: float = 0.0
    velocity: float = 1.0

    def __post_init__(self):
        for k in ("sigma_x", "sigma_y", "sigma_z"):
            if not getattr(self, k) > 0:
                raise ValueError(f"Bunch: {k} > 0, м")
        if self.beta_x < 0 or self.beta_y < 0:
            raise ValueError("Bunch: β* ≥ 0 (0 — без песочных часов)")
        if not 0 < self.velocity <= 1:
            raise ValueError("Bunch: velocity = v/c ∈ (0, 1]")

    @classmethod
    def from_emittance(cls, n_particles, emit_x, emit_y, beta_x, beta_y, sigma_z, alpha_x=0.0, alpha_y=0.0,
                       hourglass=True, **kw):
        """Сгусток по эмиттансам (геометрическим, м·рад) и β* в точке встречи: σ = √(ε·β)."""
        return cls(n_particles, math.sqrt(emit_x * beta_x), math.sqrt(emit_y * beta_y), sigma_z,
                   beta_x if hourglass else 0.0, beta_y if hourglass else 0.0,
                   alpha_x if hourglass else 0.0, alpha_y if hourglass else 0.0, **kw)

    def sigma_at(self, l, plane="x"):
        """σ(l) вдоль оси пучка (песочные часы)."""
        s0, b, a = ((self.sigma_x, self.beta_x, self.alpha_x) if plane == "x"
                    else (self.sigma_y, self.beta_y, self.alpha_y))
        if not b > 0:
            return s0 + 0.0 * np.asarray(l, float)
        l = np.asarray(l, float)
        return s0 * np.sqrt(1.0 - 2.0 * (a / b) * l + (1.0 + a * a) / (b * b) * l * l)


def _in_plane(b: Bunch, plane: str) -> Bunch:
    """Сгусток в рамке, где пересечение — в плоскости x (plane="y" — роли x и y меняются)."""
    if plane == "x":
        return b
    if plane != "y":
        raise ValueError("plane — 'x' или 'y' (плоскость пересечения)")
    return dataclasses.replace(b, sigma_x=b.sigma_y, sigma_y=b.sigma_x, beta_x=b.beta_y, beta_y=b.beta_x,
                               alpha_x=b.alpha_y, alpha_y=b.alpha_x, dx=b.dy, dy=b.dx)


def _geometry(phi):
    """Единичные векторы в плоскости (x, z): направления n_i и поперечные e_i пучков 1 и 2."""
    s, c = math.sin(phi), math.cos(phi)
    return ((s, c), (s, -c)), ((c, -s), (c, s))


# ============================================================================================== замкнутые формы
def lumi0(N1, N2, f_rev, sigma_x, sigma_y, n_bunches=1):
    """L0 = n_b·f·N1·N2/(4π·σx·σy), м⁻²·с⁻¹ — лобовая встреча равных гауссовых пучков (Herr & Muratori, ур. 9)."""
    return n_bunches * f_rev * N1 * N2 / (4.0 * math.pi * sigma_x * sigma_y)


def lumi_head_on(N1, N2, f_rev, sigma_x1, sigma_y1, sigma_x2=None, sigma_y2=None, n_bunches=1):
    """Лобовая встреча разных гауссовых пучков: L = n_b·f·N1·N2/(2π·√(σx1²+σx2²)·√(σy1²+σy2²)) (там же, ур. 11)."""
    sx2 = sigma_x1 if sigma_x2 is None else sigma_x2
    sy2 = sigma_y1 if sigma_y2 is None else sigma_y2
    return n_bunches * f_rev * N1 * N2 / (2.0 * math.pi * math.hypot(sigma_x1, sx2) * math.hypot(sigma_y1, sy2))


def piwinski_angle(phi, sigma_z, sigma_x, crab=0.0, sigma_z2=None, sigma_x2=None):
    """Угол Пивинского Φ = |tg φ − tg θc|·√(σz1²+σz2²)/√(σx1²+σx2²) (равные пучки: σz·tg φ/σx); φ — полуугол
    пересечения, θc = crab — краб-угол (σx — размер в плоскости пересечения)."""
    sz2 = sigma_z if sigma_z2 is None else sigma_z2
    sx2 = sigma_x if sigma_x2 is None else sigma_x2
    return abs(math.tan(phi) - math.tan(crab)) * math.hypot(sigma_z, sz2) / math.hypot(sigma_x, sx2)


def crossing_factor(phi, sigma_z, sigma_x, crab=0.0, sigma_z2=None, sigma_x2=None):
    """Множитель угла пересечения S = 1/√(1 + Φ²) (точно для гауссовых пучков без песочных часов при v = c; краб
    линейный — см. piwinski_angle)."""
    return 1.0 / math.sqrt(1.0 + piwinski_angle(phi, sigma_z, sigma_x, crab, sigma_z2, sigma_x2) ** 2)


def offset_factor(dx, dy, sigma_x, sigma_y, sigma_x2=None, sigma_y2=None, piwinski=0.0):
    """Множитель смещения центров на (dx, dy): exp(−dx²/(2Σx²(1+Φ²)) − dy²/(2Σy²)), Σ² = σ1² + σ2²; dx — в плоскости
    пересечения (piwinski = Φ; 0 — лоб). Точно для гауссовых пучков без песочных часов."""
    Sx2 = sigma_x ** 2 + (sigma_x if sigma_x2 is None else sigma_x2) ** 2
    Sy2 = sigma_y ** 2 + (sigma_y if sigma_y2 is None else sigma_y2) ** 2
    return math.exp(-dx * dx / (2.0 * Sx2 * (1.0 + piwinski ** 2)) - dy * dy / (2.0 * Sy2))


def hourglass_round(t):
    """Песочные часы при лобовой встрече, βx = βy: R = √π·t·e^{t²}·erfc(t), t = β*/σz (Furman 1991)."""
    from scipy.special import erfcx
    return math.sqrt(math.pi) * t * float(erfcx(t))


def hourglass_flat(t):
    """Песочные часы в одной плоскости (другая β* ≫ σz): R = (t/√π)·e^{t²/2}·K0(t²/2), t = β*/σz."""
    from scipy.special import k0e
    return t / math.sqrt(math.pi) * float(k0e(0.5 * t * t))


def hourglass_factor(sigma_z, beta_x=0.0, beta_y=0.0, sigma_z2=None):
    """Множитель песочных часов при лобовой встрече равных по β* пучков (β = 0 — плоскость без часов):
    R = (1/√π)·∫e^{−u²}/√((1+u²/tx²)(1+u²/ty²)) du, t = β*/σ_eff, σ_eff = √((σz1²+σz2²)/2). Замкнутые формы —
    hourglass_round (βx = βy) и hourglass_flat (одна плоскость), иначе — интеграл (quad)."""
    sz = math.sqrt(0.5 * (sigma_z ** 2 + (sigma_z if sigma_z2 is None else sigma_z2) ** 2))
    bs = [b for b in (beta_x, beta_y) if b > 0]
    if not bs:
        return 1.0
    if len(bs) == 1:
        return hourglass_flat(bs[0] / sz)
    if beta_x == beta_y:
        return hourglass_round(beta_x / sz)
    from scipy.integrate import quad
    tx, ty = beta_x / sz, beta_y / sz
    f = lambda u: math.exp(-u * u) / math.sqrt((1 + (u / tx) ** 2) * (1 + (u / ty) ** 2))
    v, _ = quad(f, -40.0, 40.0, points=[0.0], limit=500, epsabs=0.0, epsrel=1e-12)
    return v / math.sqrt(math.pi)


def geometric_factor(sigma_x, sigma_y, sigma_z, phi=0.0, beta_x=0.0, beta_y=0.0, crab=0.0, dx=0.0, dy=0.0,
                     sigma_z2=None, plane="x"):
    """Полный геометрический множитель L/L0 для пучков с равными поперечными σ и β* (α* = 0): угол φ, краб θc,
    песочные часы, разведение центров (dx — в плоскости пересечения, dy — поперёк), разные σz. Одномерный интеграл
    (Herr & Muratori, ур. 31–33, обобщён на краб и смещения):
        L/L0 = √(2π)·cos φ/(π·Σz)·∫dz exp(−2z²cos²φ/Σz² − (z·cos φ·(tg φ − tg θc) + dx/2)²/σx(z)² − dy²/(4σy(z)²))
               ·σx·σy/(σx(z)·σy(z)),  Σz² = σz1² + σz2²,  σ(z) = σ·√(1 + (z·cos φ)²/β*²).
    Допущение: σ(l) берётся в l = ±z·cos φ (отброшено x·sin φ ≪ β*) — сверено с overlap_numeric. Без часов —
    ≡ crossing_factor·offset_factor."""
    from scipy.integrate import quad
    if plane == "y":
        sigma_x, sigma_y, beta_x, beta_y, dx, dy = sigma_y, sigma_x, beta_y, beta_x, dy, dx
    elif plane != "x":
        raise ValueError("plane — 'x' или 'y'")
    s, c = math.sin(phi), math.cos(phi)
    d = c * (math.tan(phi) - math.tan(crab))
    Sz = math.hypot(sigma_z, sigma_z if sigma_z2 is None else sigma_z2)
    h = 0.5 * dx

    def sg(s0, b, z):
        return s0 if not b > 0 else s0 * math.sqrt(1.0 + (z * c / b) ** 2)

    def f(z):
        sxz, syz = sg(sigma_x, beta_x, z), sg(sigma_y, beta_y, z)
        return (math.exp(-2.0 * (z * c / Sz) ** 2 - ((z * d + h) / sxz) ** 2 - dy * dy / (4.0 * syz * syz))
                * sigma_x * sigma_y / (sxz * syz))
    W = 10.0 * Sz / (2.0 * c)
    pts = [0.0]
    if d != 0.0 and abs(h / d) < W:
        pts.append(-h / d)
    w_ov = 1.0 / math.sqrt(2.0 * (c / Sz) ** 2 + (d / sigma_x) ** 2)     # ширина перекрытия по z без часов
    pts += [p + k * w_ov for p in list(pts) for k in (-3.0, 3.0) if abs(p + k * w_ov) < W]
    v, _ = quad(f, -W, W, points=sorted(set(pts)), limit=2000, epsabs=0.0, epsrel=1e-12)
    return math.sqrt(2.0 * math.pi) * c / (math.pi * Sz) * v


def kinematic_factor(phi, beta1=1.0, beta2=1.0):
    """K/c = √(|v1 − v2|² − |v1×v2|²/c²)/c при полуугле φ (Мёллер; Napoly 1993): v = c — 2cos²φ."""
    (n1, n2), _ = _geometry(phi)
    v1 = np.array([beta1 * n1[0], 0.0, beta1 * n1[1]])
    v2 = np.array([beta2 * n2[0], 0.0, beta2 * n2[1]])
    return math.sqrt(max(float(np.dot(v1 - v2, v1 - v2) - np.dot(np.cross(v1, v2), np.cross(v1, v2))), 0.0))


# ===================================================================================== интеграл перекрытия
def _factor_rows(b: Bunch, n, e):
    """Гауссовы множители сгустка как (a·v − d)/σ по v = (x, z, ct) без песочных часов: u (продольный) и w (поперечный
    с линейным крабом w + tg θc·u)."""
    T = math.tan(b.crab)
    return [((n[0], n[1], -b.velocity), b.dz, b.sigma_z),
            ((e[0] + T * n[0], e[1] + T * n[1], -T * b.velocity), b.dx + T * b.dz, b.sigma_x)]


def _gauss3(b1, b2, phi, waist=False):
    """(A, b, c, prefactor) гауссова подынтегрального выражения в (x, z, ct) без часов; waist — σ талии (для сетки)."""
    n, e = _geometry(phi)
    rows = []
    for b, ni, ei in ((b1, n[0], e[0]), (b2, n[1], e[1])):
        if waist:
            b = dataclasses.replace(b, sigma_x=float(b.sigma_x / math.sqrt(1.0 + b.alpha_x ** 2)))
        rows += _factor_rows(b, ni, ei)
    a = np.array([r[0] for r in rows], float)
    d = np.array([r[1] for r in rows], float)
    s = np.array([r[2] for r in rows], float)
    A = (a / s[:, None] ** 2).T @ a
    bv = a.T @ (d / s ** 2)
    return A, bv, float(np.sum(d * d / s ** 2)), float(np.prod(1.0 / (SQ2PI * s)))


def overlap_gaussian(b1: Bunch, b2: Bunch, phi=0.0, plane="x"):
    """Интеграл перекрытия (K/c)·∫ρ1ρ2 d³r d(ct), м⁻² — замкнутая форма (4D гаусс: y отдельно, (x, z, ct) —
    определитель) без песочных часов (σ — в точке встречи): любые σ, смещения dx/dy/dz, линейный краб, скорости.
    L = n_b·f·N1·N2·overlap. Предельные случаи — L0, Пивинский, offset_factor (тест)."""
    b1, b2 = _in_plane(b1, plane), _in_plane(b2, plane)
    A, bv, cc, pre = _gauss3(b1, b2, phi)
    expo = -0.5 * (cc - float(bv @ np.linalg.solve(A, bv)))
    I3 = (2.0 * math.pi) ** 1.5 / math.sqrt(float(np.linalg.det(A))) * math.exp(expo) * pre
    Sy2 = b1.sigma_y ** 2 + b2.sigma_y ** 2
    Y = math.exp(-(b1.dy - b2.dy) ** 2 / (2.0 * Sy2)) / math.sqrt(2.0 * math.pi * Sy2)
    return kinematic_factor(phi, b1.velocity, b2.velocity) * Y * I3


def _integrand_xz(X, Z, b1, b2, phi):
    """Подынтегральное (K/c)·∫dy∫d(ct) ρ1ρ2 в узлах (x, z): y и t — аналитически (произведение гауссов по ct, σ(l) не
    зависит от t), песочные часы σ(l), crab waist — талия y в l − l_w, l_w = −cw·x_пучка/tg 2φ."""
    n, e = _geometry(phi)
    t2p = math.tan(2.0 * phi) if phi else 0.0
    A = np.zeros_like(X); B = np.zeros_like(X); C = np.zeros_like(X); P = np.ones_like(X)
    sy2 = np.zeros_like(X)
    for b, ni, ei in ((b1, n[0], e[0]), (b2, n[1], e[1])):
        l = ni[0] * X + ni[1] * Z
        wr = ei[0] * X + ei[1] * Z - b.dx
        a = l - b.dz
        sx = b.sigma_at(l, "x")
        if b.crab_waist and t2p and b.beta_y > 0:
            sy = b.sigma_at(l + b.crab_waist * wr / t2p, "y")
        else:
            sy = b.sigma_at(l, "y")
        sy2 = sy2 + sy * sy
        T = math.tan(b.crab)
        for p, q, s in ((a, b.velocity, b.sigma_z), (wr + T * a, T * b.velocity, sx)):
            A = A + q * q / (s * s)
            B = B + p * q / (s * s)
            C = C + p * p / (s * s)
            P = P / (SQ2PI * s)
    It = np.sqrt(2.0 * math.pi / A) * np.exp(-0.5 * (C - B * B / A)) * P
    Y = np.exp(-(b1.dy - b2.dy) ** 2 / (2.0 * sy2)) / np.sqrt(2.0 * math.pi * sy2)
    return kinematic_factor(phi, b1.velocity, b2.velocity) * Y * It


def overlap_numeric(b1: Bunch, b2: Bunch, phi=0.0, plane="x", R=8.0, refine=1.0, max_nodes=30_000_000):
    """Интеграл перекрытия (K/c)·∫ρ1ρ2 d³r d(ct), м⁻² — численно, общий случай: песочные часы (β*, α* каждого пучка
    в каждой плоскости), crab waist, смещения, линейный краб, разные σ и скорости. y и ct — аналитически, (x, z) —
    трапеции: z на ±R·max(ширина перекрытия, продольная ширина Σz/(2cos φ)) с шагом ≤ 0,5 ширины перекрытия талий и
    ≤ 0,25·β*_талии/cos φ (функция σ(l) аналитична в полосе ширины β* — ошибка трапеций ~e^{−2π·β/h});
    x — вокруг условного центра гауссовой части с шириной × рост σx по песочным часам. refine — множитель густоты
    (проверка сходимости). Без часов ≡ overlap_gaussian (тест)."""
    b1, b2 = _in_plane(b1, plane), _in_plane(b2, plane)
    c = math.cos(phi)
    A, bv, _, _ = _gauss3(b1, b2, phi, waist=True)
    S3 = np.linalg.inv(A)
    m3 = S3 @ bv
    Sxx, Sxz, Szz = S3[0, 0], S3[0, 1], S3[1, 1]
    mx, mz = float(m3[0]), float(m3[1])
    sz_ov = math.sqrt(Szz)
    sx_c = math.sqrt(max(Sxx - Sxz * Sxz / Szz, 0.0))
    kx = Sxz / Szz
    # продольная ширина (огибающая подынтегрального по z при любых часах): u-множители после интеграла по ct
    v1, v2 = b1.velocity, b2.velocity
    gz = c * (v1 + v2)
    z_long = math.sqrt((v2 * b1.sigma_z) ** 2 + (v1 * b2.sigma_z) ** 2) / gz
    z_long0 = (v2 * b1.dz - v1 * b2.dz) / gz
    W = max(sz_ov, z_long)
    z_lo, z_hi = min(mz, z_long0) - R * W, max(mz, z_long0) + R * W
    bw = [b.beta_x / (1.0 + b.alpha_x ** 2) for b in (b1, b2) if b.beta_x > 0]
    bw += [b.beta_y / (1.0 + b.alpha_y ** 2) for b in (b1, b2) if b.beta_y > 0]
    hz = 0.5 * sz_ov
    if bw:
        hz = min(hz, 0.25 * min(bw) / c)
    hz /= refine
    nz = int(math.ceil((z_hi - z_lo) / hz)) + 1
    zs = np.linspace(z_lo, z_hi, nz)
    hz = zs[1] - zs[0]
    # рост ширины по x вдоль z (песочные часы обоих пучков) и шаг по x
    xc = mx + kx * (zs - mz)
    (n1, n2), _ = _geometry(phi)
    g = np.ones_like(zs)
    for b, ni in ((b1, n1), (b2, n2)):
        if b.beta_x > 0:
            sw = b.sigma_x / math.sqrt(1.0 + b.alpha_x ** 2)
            g = np.maximum(g, b.sigma_at(ni[0] * xc + ni[1] * zs, "x") / sw)
    if sx_c == 0.0:
        raise ValueError("overlap_numeric: вырожденная гауссова часть (σx → 0)")
    nx = int(math.ceil(4.0 * R * float(g.max()) * refine)) + 1
    cw = [b for b in (b1, b2) if b.crab_waist and b.beta_y > 0 and phi]
    if cw:                                          # талия y зависит от x: шаг по x ≤ 0,25·β_y·tg 2φ
        byw = min(b.beta_y / (1.0 + b.alpha_y ** 2) for b in cw)
        hx_max = 0.25 * byw * abs(math.tan(2.0 * phi)) / refine
        nx = max(nx, int(math.ceil(2.0 * R * sx_c * float(g.max()) / hx_max)) + 1)
    if nx * nz > max_nodes:
        raise ValueError(f"overlap_numeric: сетка {nz}×{nx} больше max_nodes={max_nodes} (β* ≪ σz или сильный "
                         "crab waist) — увеличьте max_nodes или возьмите geometric_factor")
    xi = np.linspace(-R, R, nx)
    hxi = xi[1] - xi[0]
    total = 0.0
    step = max(1, int(2_000_000 // nx))
    for k0 in range(0, nz, step):
        zz = zs[k0:k0 + step]
        sxr = sx_c * g[k0:k0 + step]
        X = (xc[k0:k0 + step] + 0.0)[:, None] + xi[None, :] * sxr[:, None]
        Z = np.broadcast_to(zz[:, None], X.shape)
        f = _integrand_xz(X, Z, b1, b2, phi)
        total += float(np.sum(f.sum(axis=1) * hxi * sxr))
    return total * hz


def luminosity(b1: Bunch, b2: Bunch, f_rev, n_bunches=1, phi=0.0, plane="x", method="numeric"):
    """Светимость L = n_b·f·N1·N2·overlap, м⁻²·с⁻¹ (×1e-4 — см⁻²·с⁻¹). method: "numeric" (overlap_numeric — с
    часами и crab waist) | "gaussian" (overlap_gaussian — замкнутая форма без часов)."""
    ov = (overlap_numeric if method == "numeric" else overlap_gaussian if method == "gaussian" else None)
    if ov is None:
        raise ValueError("method — 'numeric' или 'gaussian'")
    return n_bunches * f_rev * b1.n_particles * b2.n_particles * ov(b1, b2, phi, plane)


# ================================================================================================ макрочастицы
def gaussian_bunch(n, emit_x, beta_x, emit_y, beta_y, sigma_z, sigma_delta=0.0, alpha_x=0.0, alpha_y=0.0,
                   eta_x=0.0, etap_x=0.0, seed=None, lag=True):
    """n макрочастиц согласованного гауссова сгустка в точке (функции Твисса β, α, дисперсия η, η′): (n, 6) —
    (x, px, y, py, ·, δ), px = x′·(1+δ)/√(1+x′²+y′²). Столбец 4: lag=True — как у ядра (запаздывание по пути,
    = −z), иначе z (> 0 — впереди)."""
    rng = np.random.default_rng(seed)
    g = rng.standard_normal((int(n), 6))
    d = sigma_delta * g[:, 5]
    x = math.sqrt(emit_x * beta_x) * g[:, 0] + eta_x * d
    xp = math.sqrt(emit_x / beta_x) * (g[:, 1] - alpha_x * g[:, 0]) + etap_x * d
    y = math.sqrt(emit_y * beta_y) * g[:, 2]
    yp = math.sqrt(emit_y / beta_y) * (g[:, 3] - alpha_y * g[:, 2])
    nrm = (1.0 + d) / np.sqrt(1.0 + xp * xp + yp * yp)
    z = sigma_z * g[:, 4]
    return np.column_stack([x, xp * nrm, y, yp * nrm, -z if lag else z, d])


def _rays(P, phi, beam, beta0, lag):
    """Прямые частиц в лаборатории: (r(0), v) — положение в момент, когда центр сгустка в точке встречи, и скорость
    (в c). P — (n, 6) в рамке пучка в точке встречи; x вдоль лабораторной +x."""
    P = np.asarray(P, float)
    x, px, y, py, d = P[:, 0], P[:, 1], P[:, 2], P[:, 3], P[:, 5]
    z = -P[:, 4] if lag else P[:, 4]
    ps = np.sqrt((1.0 + d) ** 2 - px * px - py * py)
    xp, yp = px / ps, py / ps
    (n1, n2), (e1, e2) = _geometry(phi)
    n, e = (n1, e1) if beam == 1 else (n2, e2)
    N3 = np.array([n[0], 0.0, n[1]]); E3 = np.array([e[0], 0.0, e[1]]); Y3 = np.array([0.0, 1.0, 0.0])
    nv = 1.0 / np.sqrt(1.0 + xp * xp + yp * yp)
    v = beta0 * nv[:, None] * (N3[None, :] + xp[:, None] * E3[None, :] + yp[:, None] * Y3[None, :])
    r0 = x[:, None] * E3[None, :] + y[:, None] * Y3[None, :] + v * (z / beta0)[:, None]
    hw = (np.std(x), np.std(y), np.std(z))
    return r0, v, (N3, E3, Y3), hw


def luminosity_from_particles(P1, P2, f_rev, N1, N2, n_bunches=1, phi=0.0, plane="x", kappa=0.2,
                              richardson=True, lag=True, beta1=1.0, beta2=1.0, chunk=None):
    """Светимость по макрочастицам двух сгустков в точке встречи: P1, P2 — (M, 6) координаты частиц в своих рамках
    (x, px, y, py, ·, δ; столбец 4 — запаздывание по пути, как у ядра, при lag=True, иначе z). Каждая частица —
    прямая r(t) = r0 + v·t, размазанная гауссовым ядром с шириной h = kappa·СКО (по x, y и продольной оси своего
    пучка); вклад пары j, k — (K_jk/c)·∫G(r_j(t) − r_k(t); C1+C2) d(ct) (аналитически по t), L = n_b·f·N1·N2·⟨вклад⟩.
    Оценка плотности завышает размеры (σ² → σ² + h²): смещение ∝ h²; richardson=True — L = (4·L(h/2) − L(h))/3
    (остаток ~κ⁴). Ошибка — статистическая (Хёфдинг: дисперсия средних по строкам/M1 + по столбцам/M2).
    Возврат dict(L, err, L_h, L_h2, kappa, M1, M2). Песочные часы и угол входят через прямые частиц (x′, y′)."""
    P1 = np.asarray(P1, float).copy(); P2 = np.asarray(P2, float).copy()
    if plane == "y":
        for P in (P1, P2):
            P[:, [0, 1, 2, 3]] = P[:, [2, 3, 0, 1]]
    elif plane != "x":
        raise ValueError("plane — 'x' или 'y'")
    r1, v1, ax1, h1 = _rays(P1, phi, 1, beta1, lag)
    r2, v2, ax2, h2 = _rays(P2, phi, 2, beta2, lag)
    M1, M2 = len(r1), len(r2)

    def cov(ax, h, k):
        N3, E3, Y3 = ax
        return k * k * (h[0] ** 2 * np.outer(E3, E3) + h[1] ** 2 * np.outer(Y3, Y3) + h[2] ** 2 * np.outer(N3, N3))
    kaps = (kappa, 0.5 * kappa) if richardson else (kappa,)
    Gs, pres = [], []
    for k in kaps:
        Cm = cov(ax1, h1, k) + cov(ax2, h2, k)
        Gs.append(np.linalg.cholesky(np.linalg.inv(Cm)))          # W = C⁻¹ = G·Gᵀ ⇒ dᵀWd = |Gᵀd|²
        pres.append(1.0 / math.sqrt(float(np.linalg.det(2.0 * math.pi * Cm))))
    rows = [np.zeros(M1) for _ in kaps]
    cols = [np.zeros(M2) for _ in kaps]
    step = chunk or max(1, int(3_000_000 // max(M2, 1)))
    for j0 in range(0, M1, step):
        D = r1[j0:j0 + step, None, :] - r2[None, :, :]
        V = v1[j0:j0 + step, None, :] - v2[None, :, :]
        cr = np.cross(v1[j0:j0 + step, None, :], v2[None, :, :])
        K = np.sqrt(np.maximum(np.einsum("abi,abi->ab", V, V) - np.einsum("abi,abi->ab", cr, cr), 0.0))
        for i, (G, pre) in enumerate(zip(Gs, pres)):
            Dg, Vg = D @ G, V @ G
            vWv = np.einsum("abi,abi->ab", Vg, Vg)
            vWd = np.einsum("abi,abi->ab", Vg, Dg)
            dWd = np.einsum("abi,abi->ab", Dg, Dg)
            p = K * pre * np.sqrt(2.0 * math.pi / vWv) * np.exp(-0.5 * (dWd - vWd * vWd / vWv))
            rows[i][j0:j0 + step] = p.mean(axis=1)
            cols[i] += p.sum(axis=0)
    cols = [c / M1 for c in cols]
    scale = n_bunches * f_rev * N1 * N2
    est = [float(np.mean(r)) for r in rows]
    if richardson:
        rr = (4.0 * rows[1] - rows[0]) / 3.0
        cc = (4.0 * cols[1] - cols[0]) / 3.0
    else:
        rr, cc = rows[0], cols[0]
    L = float(np.mean(rr))
    err = math.sqrt(float(np.var(rr, ddof=1)) / M1 + float(np.var(cc, ddof=1)) / M2)
    return dict(L=scale * L, err=scale * err, L_h=scale * est[0], L_h2=scale * est[1] if richardson else None,
                kappa=kappa, M1=M1, M2=M2)


# ============================================================================================ встречные эффекты
def xi(n_particles, energy_mev, beta_x, beta_y, sigma_x, sigma_y, sigma_z=0.0, phi=0.0, crab=0.0, plane="x",
       particle=None, opposing_particle=None, opposing_energy_mev=None):
    """Параметры встречи (ξx, ξy) частицы кольца (particle; электрон по умолчанию) от сильного гауссова сгустка
    n_particles частиц (opposing_particle; по умолчанию — античастица кольца) размеров σx, σy, σz в точке встречи;
    β — функции Твисса слабого пучка в точке встречи. ξ = β·K/(4π·σ(σx+σy)) (lenses.tune_shift, K —
    lenses.beam_beam_K), угол: σ в плоскости пересечения → σ·√(1+Φ²), Φ = σz·|tg φ − tg θc|/σ (Хирата; без песочных
    часов). Знак: > 0 — фокусировка (e+e−, pp̄), < 0 — pp. Первый порядок (тонкая линза; точная — tune_from_xi)."""
    from . import lenses
    p, o = _pair(particle, opposing_particle)
    K = lenses.beam_beam_K(n_particles, energy_mev, particle=p, opposing_particle=o,
                           opposing_energy_mev=opposing_energy_mev)
    if plane == "y":
        sigma_x, sigma_y, beta_x, beta_y = sigma_y, sigma_x, beta_y, beta_x
    elif plane != "x":
        raise ValueError("plane — 'x' или 'y'")
    Phi = sigma_z * abs(math.tan(phi) - math.tan(crab)) / sigma_x
    sxe = sigma_x * math.sqrt(1.0 + Phi * Phi)
    ex, ey = lenses.tune_shift(K, beta_x, beta_y, sxe, sigma_y)
    return (ex, ey) if plane == "x" else (ey, ex)


def lumi_from_xi(xi_y, beta_y, n_particles, f_rev, energy_mev, n_bunches=1, aspect=0.0, particle=None,
                 opposing_particle=None):
    """Связь L ↔ ξ (равные пучки): L = n_b·f·N·|ξy|·(1 + r)/(|k1|·βy), r = σy/σx,eff (aspect), k1 = K/N
    (lenses.beam_beam_K одной частицы; e±: |k1| = 2r_e/γ ⇒ L = γ·n_b·f·N·ξy(1+r)/(2r_e·βy)). Угол — уже в ξ и
    σx,eff = σx√(1+Φ²)."""
    from . import lenses
    p, o = _pair(particle, opposing_particle)
    k1 = abs(lenses.beam_beam_K(1.0, energy_mev, particle=p, opposing_particle=o))
    return n_bunches * f_rev * n_particles * abs(xi_y) * (1.0 + aspect) / (k1 * beta_y)


def tune_from_xi(nu0, xi_):
    """Точный сдвиг частоты от тонкой линзы с параметром ξ (сила 1/f = 4πξ/β): cos 2πν = cos 2πν0 − 2πξ·sin 2πν0.
    Возврат Δν (дробная часть ν0 — в той же половине [0, ½) или [½, 1)); первый порядок — Δν = ξ."""
    fr = nu0 % 1.0
    mu0 = 2.0 * math.pi * fr
    cm = math.cos(mu0) - 2.0 * math.pi * xi_ * math.sin(mu0)
    if abs(cm) >= 1.0:
        raise ValueError("tune_from_xi: движение неустойчиво (|cos μ| ≥ 1)")
    nu = math.acos(cm) / (2.0 * math.pi)
    if fr > 0.5:
        nu = 1.0 - nu
    return nu - fr


def U0(ups):
    """Квантовая поправка числа фотонов (Yokoya–Chen): U0(Υ) = 1/√(1 + Υ^{2/3})."""
    return 1.0 / math.sqrt(1.0 + ups ** (2.0 / 3.0))


def U1(ups):
    """Квантовая поправка потери энергии (Yokoya–Chen): U1(Υ) = 1/(1 + (1,5Υ)^{2/3})²."""
    return 1.0 / (1.0 + (1.5 * ups) ** (2.0 / 3.0)) ** 2


def beamstrahlung(n_particles, energy_mev, sigma_x, sigma_y, sigma_z, phi=0.0, crab=0.0, plane="x", particle=None,
                  opposing_particle=None):
    """Бимштралунг и разрушение пучка (Yokoya & Chen 1992; Chen 1988), частица particle (электрон по умолчанию) в поле
    встречного сгустка n_particles частиц (по умолчанию античастиц) размеров σx, σy, σz (лобовая встреча гауссовых
    пучков):
        Υ_av = (5/6)·N·r12·ƛ·γ/(σz(σx+σy)),  r12 = |q1q2|·r_e·m_e/m1, ƛ = ħ/(m1c)  (e±: (5/6)·N·r_e²·γ/(α·σz(σx+σy)))
        n_γ = 2,54·(α q1²·ℓ/(ƛγ))·Υ·U0(Υ)  (классически = 2,12·α·r_e·N/(σx+σy) у e± при ℓ = σz)
        δ_B = 1,24·(α q1²·ℓ/(ƛγ))·Υ²·U1(Υ)  (классически = 0,86·r_e³·N²·γ/(σz(σx+σy)²) у e±)
        D_x,y = |K|·ℓ/(σx,y(σx,eff+σy)) = 4π·ξ·ℓ/β, K — lenses.beam_beam_K;  ħω_c = 1,5·Υ·E (E — полная энергия).
    Угол пересечения (оценка, ср. Bogomyagkov–Levichev–Shatilov, PRST-AB 17, 041004, 2014): частица проходит ядро
    встречного сгустка лишь на длине перекрытия ℓ = σz/√(1+Φ²) ≈ σx/tg φ, поле в это время — как при лобовой
    (Υ — с истинным σx), интегральная фокусировка — с σx,eff = σx√(1+Φ²) (как ξ); при Φ = 0 ℓ = σz.
    Энергия — импульс p0c, МэВ. Возврат dict(upsilon, n_gamma, delta_B, D_x, D_y, e_crit_mev, Phi, l_int, gamma)."""
    from . import lenses, energy as en
    p, o = _pair(particle, opposing_particle)
    g = p.gamma(energy_mev)
    if plane == "y":
        sigma_x, sigma_y = sigma_y, sigma_x
    Phi = sigma_z * abs(math.tan(phi) - math.tan(crab)) / sigma_x
    sxe = sigma_x * math.sqrt(1.0 + Phi * Phi)
    lint = sigma_z / math.sqrt(1.0 + Phi * Phi)
    r12 = abs(p.charge * o.charge) * R_E * (M_E_MEV / p.mass_mev)
    lam = p.compton
    ups = 5.0 / 6.0 * n_particles * r12 * lam * g / (sigma_z * (sigma_x + sigma_y))
    pre = ALPHA_FS * p.charge ** 2 * lint / (lam * g)
    K = abs(lenses.beam_beam_K(n_particles, energy_mev, particle=p, opposing_particle=o))
    Dx = K * lint / (sxe * (sxe + sigma_y))
    Dy = K * lint / (sigma_y * (sxe + sigma_y))
    if plane == "y":
        Dx, Dy = Dy, Dx
    return dict(upsilon=ups, n_gamma=2.54 * pre * ups * U0(ups), delta_B=1.24 * pre * ups * ups * U1(ups),
                D_x=Dx, D_y=Dy, e_crit_mev=1.5 * ups * en.total_energy(energy_mev, p), Phi=Phi, l_int=lint, gamma=g)


# ================================================================================================= связь с ядром
def _bb6_rows(ring):
    return [j for j, pr in enumerate(ring.element_params()) if pr.get("bb6_K")]


def _row_of(ring, element):
    rows = _bb6_rows(ring)
    if not rows:
        raise ValueError("в кольце нет 6D встречного пучка (lattice.BeamBeam6D, параметр bb6_K)")
    if element is None:
        return rows[0]
    if isinstance(element, (int, np.integer)):
        if int(element) not in rows:
            raise ValueError(f"строка {element} — не BeamBeam6D (есть {rows})")
        return int(element)
    names = [str(d) for d in ring.machine.elements.device_type]
    hit = [j for j in rows if names[j] == str(element)]
    if not hit:
        raise ValueError(f"BeamBeam6D «{element}» не найден (есть: {[names[j] for j in rows]})")
    return hit[0]


def _tilt(ring, j):
    m = ring.machine
    tl = m.element_tilts() if getattr(m, "tilts", None) is not None else None
    from .lattice import TILT_SIGN
    return float(m.elements.roll[j] if tl is None else tl[j]) / TILT_SIGN


class _KOff:
    """Контекст: сила bb6_K элемента j = 0 (голая оптика), по выходе — прежнее значение (set_param)."""

    def __init__(self, ring, j):
        self.ring, self.j = ring, j
        self.K = float(ring.element_params(j)["bb6_K"])

    def __enter__(self):
        self.ring.set_param(self.j, "bb6_K", 0.0)
        return self

    def __exit__(self, *a):
        self.ring.set_param(self.j, "bb6_K", self.K)


def ip_params(ring, element=None, emit_x=None, emit_y=None, sigma_delta=0.0, n_particles=None, sigma_z=None,
              opposing_particle=None, opposing_energy_mev=None, hourglass=None):
    """Параметры точки встречи кольца с элементом BeamBeam6D (element — имя, строка или None — первый): сильный
    пучок — из параметров элемента (N = bb6_K/K(1 частица), σx, σy, σz, φ, β*, α*, смещения), слабый (пучок кольца) —
    оптика ra.twiss в точке встречи при выключенной встрече (bb6_K = 0, затем восстанавливается): σ = √(εβ + (σδη)²)
    при заданных emit_x/emit_y, иначе равны сильному (симметричный коллайдер); N слабого — n_particles или как у
    сильного. hourglass (None — если у сильного задано β*) — песочные часы слабого по его β*, α*. Крен элемента π/2 —
    вертикальное пересечение (plane="y", размеры переводятся в лабораторную рамку). Возврат dict(weak, strong — Bunch;
    phi, plane, f_rev, row, particle, opposing, twiss — β, α, η слабого)."""
    import ring_analysis as ra
    from . import energy as en, lenses, particles as pt
    j = _row_of(ring, element)
    pr = dict(ring.element_params(j))
    part = pt.of_ring(ring)
    opp = _anti(part) if opposing_particle is None else pt.get(opposing_particle)
    E = float(ring.design_mev)
    k1 = lenses.beam_beam_K(1.0, E, particle=part, opposing_particle=opp, opposing_energy_mev=opposing_energy_mev)
    Ns = float(pr["bb6_K"]) / k1
    if not Ns > 0:
        raise ValueError(f"знак силы встречи bb6_K = {pr['bb6_K']:.3e} не согласуется со встречной частицей {opp}")
    tilt = _tilt(ring, j)
    if abs(math.sin(tilt)) < 1e-12:
        plane, swap = "x", False
    elif abs(abs(math.sin(tilt)) - 1.0) < 1e-12:
        plane, swap = "y", True
    else:
        raise NotImplementedError(f"крен элемента встречи {tilt:.4f} рад: только 0 (x) и ±π/2 (y)")
    g = lambda k: float(pr.get(k, 0.0))
    sx, sy, bx, by, ax, ay, x0, y0 = (g("bb6_sx"), g("bb6_sy"), g("bb6_bx"), g("bb6_by"), g("bb6_ax"), g("bb6_ay"),
                                      g("bb6_x0"), g("bb6_y0"))
    if swap:                                                   # рамка элемента → лабораторная (x ↔ y)
        sx, sy, bx, by, ax, ay, x0, y0 = sy, sx, by, bx, ay, ax, y0, x0
    szs = g("bb6_sz")
    strong = Bunch(Ns, sx, sy, szs, bx, by, ax, ay, dx=x0, dy=y0, velocity=en.beta(opposing_energy_mev or E, opp))
    with _KOff(ring, j):
        tw = ra.twiss(ring)
    T = {k: float(tw[k][j]) for k in ("betax", "alphax", "betay", "alphay", "etax", "etay")}
    if emit_x is not None:
        wsx = math.sqrt(emit_x * T["betax"] + (sigma_delta * T["etax"]) ** 2)
    else:
        wsx = sx
    if emit_y is not None:
        wsy = math.sqrt(emit_y * T["betay"] + (sigma_delta * T["etay"]) ** 2)
    else:
        wsy = sy
    hg = (bx > 0 or by > 0) if hourglass is None else bool(hourglass)
    weak = Bunch(float(n_particles) if n_particles is not None else Ns, wsx, wsy,
                 float(sigma_z) if sigma_z is not None else szs,
                 T["betax"] if hg else 0.0, T["betay"] if hg else 0.0,
                 T["alphax"] if hg else 0.0, T["alphay"] if hg else 0.0, velocity=en.beta(E, part))
    f_rev = en.beta(E, part) * C_LIGHT / float(ring.circumference)
    return dict(weak=weak, strong=strong, phi=g("bb6_phi"), plane=plane, f_rev=f_rev, row=j, particle=part,
                opposing=opp, twiss=T, energy_mev=E, K=float(pr["bb6_K"]))


def from_ring(ring, element=None, n_bunches=1, emit_x=None, emit_y=None, sigma_delta=0.0, n_particles=None,
              sigma_z=None, opposing_particle=None, hourglass=None, method="numeric"):
    """Светимость и встречные параметры точки встречи кольца (ip_params): L (overlap_numeric или gaussian), L0 —
    лоб без часов (разные пучки), S — угол (Пивинский, разные пучки), R — остаток (часы и т. п.) = L/(L0·S·смещение),
    ξ слабого (формула xi с углом; xi_lenses — то же через lenses.tune_shift с σx√(1+Φ²)), бимштралунг (e±).
    Возврат dict; L — м⁻²·с⁻¹ (L_cm — см⁻²·с⁻¹)."""
    from . import lenses
    p = ip_params(ring, element, emit_x, emit_y, sigma_delta, n_particles, sigma_z, opposing_particle,
                  hourglass=hourglass)
    w, s, phi, plane, f = p["weak"], p["strong"], p["phi"], p["plane"], p["f_rev"]
    L = luminosity(w, s, f, n_bunches, phi, plane, method)
    wi, si = _in_plane(w, plane), _in_plane(s, plane)
    L0 = lumi_head_on(w.n_particles, s.n_particles, f, w.sigma_x, w.sigma_y, s.sigma_x, s.sigma_y, n_bunches)
    Phi = piwinski_angle(phi, wi.sigma_z, wi.sigma_x, 0.0, si.sigma_z, si.sigma_x)
    S = 1.0 / math.sqrt(1.0 + Phi * Phi)
    O = offset_factor(wi.dx - si.dx, wi.dy - si.dy, wi.sigma_x, wi.sigma_y, si.sigma_x, si.sigma_y, Phi)
    T = p["twiss"]
    ex, ey = xi(s.n_particles, p["energy_mev"], T["betax"], T["betay"], s.sigma_x, s.sigma_y, s.sigma_z, phi,
                plane=plane, particle=p["particle"], opposing_particle=p["opposing"])
    Phis = s.sigma_z * math.tan(phi) / si.sigma_x
    sxe = si.sigma_x * math.sqrt(1 + Phis ** 2)
    lx, ly = lenses.tune_shift(p["K"], (T["betax"], T["betay"])[plane == "y"], (T["betay"], T["betax"])[plane == "y"],
                               sxe, si.sigma_y)
    xl = (lx, ly) if plane == "x" else (ly, lx)
    out = dict(L=L, L_cm=L * 1e-4, L0=L0, S=S, Phi=Phi, offset=O, R=L / (L0 * S * O), xi_x=ex, xi_y=ey,
               xi_lenses=xl, f_rev=f, params=p)
    if p["particle"].is_electron:
        out["beamstrahlung"] = beamstrahlung(s.n_particles, p["energy_mev"], s.sigma_x, s.sigma_y, s.sigma_z, phi,
                                             plane=plane, particle=p["particle"], opposing_particle=p["opposing"])
    return out


def _naff_tune(T, i, tw0):
    import ring_analysis as ra
    b, a = tw0[f"beta{'xy'[i]}"], tw0[f"alpha{'xy'[i]}"]
    u, up = T[:, 2 * i], T[:, 2 * i + 1]
    z = u / math.sqrt(b) - 1j * (a * u / math.sqrt(b) + math.sqrt(b) * up)
    nu, _ = ra.naff(z, 1)
    return float(nu[0]) % 1.0


def tune_shift_tracking(ring, element=None, n_turns=1024, amp=0.02):
    """Сдвиг частот слабого пучка встречей — трекингом ядра: частица с малой амплитудой amp·σ сильного (по x и y) на
    n_turns оборотов со встречей и без (bb6_K = 0), частоты — NAFF (ra.naff) по нормированной комплексной координате;
    плюс линейный сдвиг по матрице оборота (ra.one_turn_matrix). При угле пересечения встреча связывает x с энергией
    (Δδ ∝ tg φ·Δpx): без ВЧ продольное движение не ограничено и частота по трекингу теряет смысл — кольцу нужна ВЧ
    (предупреждение). Возврат dict(nu0, nu, dnu (трекинг), dnu_matrix)."""
    import warnings
    import ring_analysis as ra
    j = _row_of(ring, element)
    pr = ring.element_params(j)
    if pr.get("bb6_phi") and not getattr(ring, "rf", None):
        warnings.warn("tune_shift_tracking: угол пересечения без ВЧ — синхро-бетатронная связь и неограниченный дрейф z "
                      "искажают частоту трекинга (задайте rf кольца)")
    sx, sy = float(pr["bb6_sx"]), float(pr["bb6_sy"])
    sw = abs(math.sin(_tilt(ring, j))) > 0.5
    if sw:
        sx, sy = sy, sx
    z0 = np.array([[amp * sx, 0.0, amp * sy, 0.0, 0.0, 0.0]])
    zc = np.zeros(6)

    def mu(M, i):
        m = M[2 * i:2 * i + 2, 2 * i:2 * i + 2]
        c = 0.5 * np.trace(m)
        return math.atan2(math.copysign(math.sqrt(max(1 - c * c, 0.0)), m[0, 1]), c) / (2 * math.pi) % 1.0
    with _KOff(ring, j):
        tw0 = ra.twiss(ring)
        t0 = {k: float(tw0[k][-1]) for k in ("betax", "alphax", "betay", "alphay")}
        T0 = np.asarray(ring.track_tbt(z0, n_turns))[0]
        M0 = ra.one_turn_matrix(ring, orbit=zc)[1]
    T1 = np.asarray(ring.track_tbt(z0, n_turns))[0]
    M1 = ra.one_turn_matrix(ring, orbit=zc)[1]
    nu0 = tuple(_naff_tune(T0, i, t0) for i in (0, 1))
    nu1 = tuple(_naff_tune(T1, i, t0) for i in (0, 1))
    wrap = lambda d: (d + 0.5) % 1.0 - 0.5
    return dict(nu0=nu0, nu=nu1, dnu=tuple(wrap(a - b) for a, b in zip(nu1, nu0)),
                dnu_matrix=tuple(wrap(mu(M1, i) - mu(M0, i)) for i in (0, 1)), twiss=t0)
