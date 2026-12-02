# -*- coding: utf-8 -*-
"""Время жизни пучка в накопителе: остаточный газ, квантовое время жизни, сводка вкладов (с Тушеком).

    from synchrotronsim import lifetime as lf
    g = lf.gas({"H2": 0.8, "CO": 0.2}, 1.0, unit="nTorr")          # состав (доли молекул), давление, T = 293,15 К
    G = lf.ring_grid(ring)                                           # узлы интегрирования по s + точки камер
    acc = lf.acceptance(G)                                           # A = min a²/β по камерам (+ dynamic=)
    b = lf.budget(ring, g, ex=…, ey=…, sigma_delta=…, sigma_z=…, bunch_current_a=…, delta_acc=…)
    print(lf.table(b)); lf.scan(b, pressure_factors=[1, 2, 5], bunch_currents_a=[…])

ВСЕ КАНАЛЫ — скорость потерь частицы 1/τ = (1/C)∮ β_v·c·Σ_i n_i(s)·σ_i(s) ds (n_i — плотность атомов сорта i,
β_v·c — скорость частицы; частица проводит одинаковое время на каждом ds). Частица пучка — synchrotronsim.particles
(электрон по умолчанию): заряд z = |q|, масса M, β, γ, p — по ней. Давление P(s) — постоянное или профиль; n = P/(kT).
Сорт газа — молекулы (H2, CO, CO2, CH4, H2O, N2, O2, Ar, He, Ne, Kr, Xe или свои атомы), доли — по числу молекул
(= парциальные давления). ДОПУЩЕНИЯ — состав, давление, температура: явные параметры без «физичных» умолчаний.

1. УПРУГОЕ КУЛОНОВСКОЕ РАССЕЯНИЕ НА ЯДРАХ (однократное, Le Duff, CAS 1987 «Single and multiple Touschek effects»
   / CERN 89-01 «Beam lifetime»; Wiedemann, «Particle Accelerator Physics», §11 (4-е изд. — гл. «beam life time»)).
   Резерфорд в малых углах с экранированием (Вентцель/Мольер):
       dσ/dΩ = a²/(θ² + θμ²)²,  a = 2·z·Z·r_e·m_e c²/(p c·β)            (у e при β = 1: a = 2Z·r_e/γ)
       θμ = (ħ/p)/a_TF·√(1,13 + 3,76·χ²),  a_TF = 0,8853·a0·Z^{-1/3},  χ = α·z·Z/β   (Мольер; PDG, «Passage…»)
   Частица теряется, если угол удара θ в точке s даёт бетатронный инвариант 2J больше аксептанса:
   β(s)·θx² > A_x (проекция θx = θ·cos φ) — порог θx,c = √(A_x/β_x(s)). Аксептанс A = min_s a(s)²/β(s) по камерам (a —
   расстояние от орбиты до стенки в своей плоскости; плюс динамический — опция). Интеграл по азимуту φ:
       σ(s) = (a²/2)·∮ dφ / (θc(φ)² + θμ²),
       «ellipse» (Le Duff): 1/θc² = cos²φ/X + sin²φ/Y, X = θx,c², Y = θy,c² — граница эллипс в плоскости
                 амплитуд (обе плоскости ограничены одной эллиптической камерой в одной точке); замкнуто:
                 σ = (π a²/m)·[1 − 1/√((1 + m/X)(1 + m/Y))], m = θμ²  →(m→0)  (π a²/2)·(1/X + 1/Y)
                 ⇒ 1/τ = c·β_v·Σ n_i·2π·z²Z_i²·r_e²·(m_e c²/(pcβ))²·⟨β_x/A_x + β_y/A_y⟩ — формула Le Duff/Wiedemann;
       «rect»: 1/θc² = max(cos²φ/X, sin²φ/Y) — плоскости ограничены независимо (разные места, прямоугольная
                 камера, динамический аксептанс); при X = Y rect/ellipse = 1/2 + 1/π; если одна плоскость
                 доминирует — совпадают. По умолчанию shape="auto" (auto_shape: ellipse лишь при общей эллиптической
                 точке). МК с трекингом ядра различает формы (игрушечное кольцо: МК ≡ rect в пределах 1σ, ellipse
                 на +7 %).
   Экранирование при ГэВ пренебрежимо (θμ ~ 10⁻⁶ ≪ θc ~ 10⁻⁴), но учтено точно.
   Рассеяние на ЭЛЕКТРОНАХ газа (Z штук на атом) — тот же Резерфорд с Z = 1 (t-канал, мишень покоится), но с
   передачей энергии T = (pθ)²/(2m_e) (−t = 2m_e·T = q⊥²): в поперечный канал идут лишь события с T < δ_acc·β·pc
   (иначе частица теряется по импульсу — канал «неупругое на электронах»), и θ ≤ θ_kin = √(2m_e·T_max)/p (у тяжёлой
   частицы 2m_e/M). Отсюда сечение с верхней отсечкой θ_up = min(θ_δ, θ_kin): ∮ dφ·[1/(θc²+m) − 1/(θ_up²+m)]₊.
   У СИЛА-26 (6 ГэВ) θc ≈ 0,1–0,5 мрад < θ_δ ≈ 2 мрад — электроны газа дают почти полный вклад «Z» к «Z²»
   (у H2 — удвоение). Отключается electrons=False (обычная литературная форма Z²).

2. ТОРМОЗНОЕ ИЗЛУЧЕНИЕ (только e±): потеря, если доля импульса фотона k/E > δ_acc (локальный импульсный аксептанс в
   сторону потерь: δ−(s) из touschek.lma_* или высота ВЧ-ямы). Полное экранирование (Tsai, Rev. Mod. Phys. 46 (1974)
   815; PDG «Passage…», ур. dσ/dk = A/(X0·N_A·k)·(4/3 − 4/3·y + y²)):
       σ_brems(δ) = σ_rad(Z)·[(4/3)·(ln(1/δ) − 1 + δ) + (1 − δ²)/2]  ≈ σ_rad·(4/3)·(ln(1/δ) − 5/8),
       σ_rad(Z) = A/(N_A·X0) = 4α·r_e²·{Z²·[L_rad − f(Z)] + Z·L′_rad}  (на ядре и электронах атома)
   L_rad = ln(184,15·Z^{-1/3}), L′_rad = ln(1194·Z^{-2/3}) (Z ≥ 5; Z = 1–4 — таблица Tsai), f(Z) — кулоновская
   поправка. Радиационная длина газа X0 [кг/м²] сверяется с таблицей PDG. Упрощённая форма (Le Duff, Wiedemann):
   4α·r_e²·Z(Z + ξ)·(4/3)(ln(1/δ) − 5/8)·ln(183·Z^{-1/3}), ξ = ln(1440·Z^{-2/3})/ln(183·Z^{-1/3}) — brems_cross_section_approx.
   Применимость: полное экранирование 100·m_e·δ/(E·(1−δ)·Z^{1/3}) ≪ 1 (у 6 ГэВ ~3·10⁻⁴; у ~100 МэВ — неточно, флаг).
   У мюона тормозное подавлено (m_e/m_μ)² ≈ 2·10⁻⁵ — не учтено.

3. НЕУПРУГОЕ НА ЭЛЕКТРОНАХ ГАЗА (Мёллер/Баба для e±; дельта-электроны для прочих): свободный электрон, ведущий член
   dσ/dT = 2π·z²·r_e²·m_e c²/(β²·T²) (PDG «Passage…», ур. для Tmax и δ-электронов); потеря при T > T_min = δ_acc·β·pc:
       σ_e = 2π·z²·r_e²·m_e c²/β²·(1/T_min − 1/T_max),  T_max = 2m_e c²β²γ²/(1 + 2γ·m_e/M + (m_e/M)²)
   (у e±: T_max = кинетическая энергия; поправки Мёллера/Баба порядка T/E ≪ 1 не учтены). Z электронов на атом.

4. ЯДЕРНОЕ НЕУПРУГОЕ (адроны и ионы; у лептонов нет): σ_inel на атом мишени — ДОПУЩЕНИЕ (параметр sigma_inel):
   протон/антипротон/нейтрон-подобные (A_p = 1): σ = 38,5 мб·A^0,711 (подгонка к таблице PDG «Atomic and nuclear
   properties» σ_inel для C, Al, Fe, Pb — точность ~10 %; водород — 33,3 мб, PDG); ионы (A_p ≥ 2): Брадт–Питерс
   σ = π·r0²·(A_p^{1/3} + A_t^{1/3} − b)², r0 = 1,36 фм, b = 0,75 (±20 %). Упругое ядерное (сильное) рассеяние,
   перезарядка ионов (захват/потеря электрона), аннигиляция антипротона сверх σ_inel — НЕ УЧТЕНЫ.

5. РАСПАД (μ±): τ = γ·τ0, τ0 = 2,1969811 мкс.

6. КВАНТОВОЕ ВРЕМЯ ЖИЗНИ (M. Sands, SLAC-121 (1970), «quantum lifetime»; Wiedemann, «Particle Accelerator Physics»;
   Chao, «Handbook», §3.1.4): τ_q = (τ/2)·e^ξ/ξ, τ — время затухания амплитуды в этой плоскости;
       поперечное: ξ = min_s a(s)²/(2·(β(s)·ε + η(s)²·σδ²)) по камерам (без дисперсии ξ = A/(2ε));
       продольное: ξ = δ_rf²/(2σδ²), τ = τ_δ (δ_rf — высота ВЧ-ямы, touschek.rf_acceptance; или своя δ_acc).
   Формула асимптотическая (ξ ≫ 1); равновесие — ring_matrix.radiation_integrals (τx, τy, τδ, εx, σδ).

7. ТУШЕК — touschek.py (Пивински): готовое время (touschek_s=) или расчёт по ЛИМА (touschek_rate). ∝ N сгустка.

СВЕРКИ (lifetime_check.py validate): X0 газов ≡ PDG (≤ 0,015 %); сечение потерь (эллипс/прямоугольник, экранирование,
отсечка) ≡ двойному интегралу scipy (≤ 1e-12); порог удара трекингом ядра ≡ √(A/β(s)) на игрушечном кольце с
коллиматором (≤ 0,15 %; удар от замкнутой орбиты!); на СИЛА-26 трекинг даёт θ_max = 0,72–1,0 от линейного —
динамический аксептанс (A_эфф ≈ 0,5–0,6 A; опция dynamic=); МК (розыгрыш Резерфорда + трекинг с камерами) ≡ формуле
rect (±1σ, 1,4 %); квантовое x ≡ трекингу radiation=quantum (×0,85–1,04 при ξ = 2–3); продольное в мелкой яме
(V/U0 ≈ 1,1) — трекинг дольше Сэндса в 1,2–1,9 раза (нелинейная яма; формула — оценка снизу).

Сводка: 1/τ = Σ каналов; scan — газ ∝ P, Тушек ∝ ток сгустка (при неизменных размерах сгустка: IBS и удлинение
не учтены), квантовое и распад не зависят. Медленный рост эмиттанса от многократного рассеяния на газе — не учтён
(у ГэВ-накопителей мал). Связанная оптика (β из ra.twiss — несвязанные β плоскостей).
"""
from __future__ import annotations

import math

import numpy as np

from . import particles as _pt
from .particles import R_E_M, M_E_MEV, ALPHA_FS, HBARC_MEV_M

C_LIGHT = 299792458.0
K_BOLTZMANN = 1.380649e-23        # Дж/К
N_AVOGADRO = 6.02214076e23
BOHR_M = 5.29177210903e-11
E_CHARGE = 1.602176634e-19
TORR_PA = 101325.0 / 760.0
UNITS_PA = {"pa": 1.0, "mbar": 100.0, "torr": TORR_PA, "ntorr": 1e-9 * TORR_PA, "mtorr": 1e-3 * TORR_PA,
            "npa": 1e-9, "nbar": 1e-4, "mbar_": 100.0}
MUON_TAU0_S = 2.1969811e-6
MB_M2 = 1e-31                      # миллибарн, м²

# атомы: Z → (символ, A — атомная масса, г/моль)
ATOMS = {1: ("H", 1.008), 2: ("He", 4.002602), 6: ("C", 12.011), 7: ("N", 14.007), 8: ("O", 15.999),
         10: ("Ne", 20.1797), 18: ("Ar", 39.948), 36: ("Kr", 83.798), 54: ("Xe", 131.293)}
# молекулы: имя → ((Z, число атомов), …)
MOLECULES = {"H2": ((1, 2),), "He": ((2, 1),), "CH4": ((6, 1), (1, 4)), "H2O": ((8, 1), (1, 2)),
             "CO": ((6, 1), (8, 1)), "N2": ((7, 2),), "O2": ((8, 2),), "CO2": ((6, 1), (8, 2)), "Ar": ((18, 1),),
             "Ne": ((10, 1),), "Kr": ((36, 1),), "Xe": ((54, 1),), "H": ((1, 1),), "C": ((6, 1),)}
# Tsai (Rev. Mod. Phys. 46, 815, табл. B.2; PDG): L_rad, L'_rad для Z ≤ 4
_LRAD = {1: (5.31, 6.144), 2: (4.79, 5.621), 3: (4.74, 5.805), 4: (4.71, 5.924)}
# PDG «Atomic and nuclear properties»: радиационная длина, г/см² (для сверки)
X0_PDG_G_CM2 = {"H2": 63.04, "He": 94.32, "N2": 37.99, "O2": 34.24, "Ar": 19.55, "Ne": 28.93, "C": 42.70,
                "H2O": 36.08, "CO2": 36.20, "CH4": 46.47}


# ---------------------------------------------------------------- газ
class Gas:
    """Остаточный газ: состав {молекула: доля по числу молекул} (нормируется), давление P(s) [Па], T [К].
    pressure — число или массив значений в точках s_points (профиль; по кольцу — периодическая интерполяция)."""

    def __init__(self, composition, pressure_pa, temperature_k=293.15, s_points=None, circumference=None):
        comp = parse_composition(composition)
        tot = sum(f for _, f in comp.values())
        if not tot > 0:
            raise ValueError("газ: сумма долей должна быть > 0")
        self.composition = {k: (atoms, f / tot) for k, (atoms, f) in comp.items()}
        self.temperature_k = float(temperature_k)
        if not self.temperature_k > 0:
            raise ValueError("газ: температура > 0 К")
        p = np.asarray(pressure_pa, float)
        if s_points is None:
            if p.ndim != 0:
                raise ValueError("газ: профиль давления — задайте s_points")
            self.s_points = None
        else:
            self.s_points = np.asarray(s_points, float)
            if p.shape != self.s_points.shape:
                raise ValueError("газ: длины s_points и pressure различны")
        if np.any(p < 0) or not np.all(np.isfinite(p)):
            raise ValueError("газ: давление ≥ 0 и конечно")
        self.pressure_pa = p
        self.circumference = circumference

    def scaled(self, factor):
        """Тот же газ при давлении ×factor."""
        g = Gas.__new__(Gas)
        g.__dict__.update(self.__dict__)
        g.pressure_pa = self.pressure_pa * float(factor)
        return g

    def pressure_at(self, s, circumference=None):
        """P(s), Па (профиль — линейно, периодически с периметром)."""
        s = np.asarray(s, float)
        if self.s_points is None:
            return np.full(s.shape, float(self.pressure_pa))
        C = circumference or self.circumference
        if C:
            return np.interp(np.mod(s, C), self.s_points, self.pressure_pa, period=C)
        return np.interp(s, self.s_points, self.pressure_pa)

    def molecule_density(self, s, circumference=None):
        """Плотность молекул n = P/(kT), м⁻³."""
        return self.pressure_at(s, circumference) / (K_BOLTZMANN * self.temperature_k)

    def atoms(self):
        """Атомы на одну молекулу смеси: {Z: (A, ν)} (ν — среднее число атомов Z на молекулу)."""
        out = {}
        for atoms, f in self.composition.values():
            for Z, A, cnt in atoms:
                a0, nu = out.get(Z, (A, 0.0))
                out[Z] = (A, nu + f * cnt)
        return out

    def mean_pressure(self, circumference=None):
        if self.s_points is None:
            return float(self.pressure_pa)
        C = circumference or self.circumference
        s = np.linspace(0.0, C, 4001)
        return float(np.trapezoid(self.pressure_at(s, C), s) / C)

    def describe(self):
        parts = ", ".join(f"{k} {f * 100:.3g} %" for k, (_, f) in self.composition.items())
        return f"{parts}; ⟨P⟩ = {self.mean_pressure() / TORR_PA * 1e9:.3g} нТорр; T = {self.temperature_k:g} К"


def parse_composition(comp):
    """Состав: dict {имя|кортеж атомов: доля} или строка «H2:0.8,CO:0.2». Свои молекулы — {"X": ((Z, n), …)} в
    MOLECULES или ключ-кортеж ((Z, n[, A]), …). Возврат {имя: (((Z, A, n), …), доля)}."""
    if isinstance(comp, str):
        d = {}
        for tok in comp.replace(";", ",").split(","):
            tok = tok.strip()
            if not tok:
                continue
            k, _, v = tok.partition(":")
            d[k.strip()] = float(v) if v.strip() else 1.0
        comp = d
    out = {}
    for k, f in dict(comp).items():
        f = float(f)
        if f < 0:
            raise ValueError(f"газ: доля {k} < 0")
        if isinstance(k, str):
            if k not in MOLECULES:
                raise ValueError(f"газ: молекула «{k}» неизвестна: {sorted(MOLECULES)} или кортеж ((Z, n[, A]), …)")
            spec, name = MOLECULES[k], k
        else:
            spec, name = k, "+".join(f"Z{a[0]}×{a[1]}" for a in k)
        atoms = []
        for a in spec:
            Z, n = int(a[0]), float(a[1])
            A = float(a[2]) if len(a) > 2 else ATOMS.get(Z, (None, 2.0 * Z))[1]
            atoms.append((Z, A, n))
        out[name] = (tuple(atoms), f)
    return out


def gas(composition, pressure, unit="Pa", temperature_k=293.15, s_points=None, circumference=None):
    """Газ: состав, давление в единицах unit (Pa | mbar | Torr | nTorr | mTorr | nPa), T. ДОПУЩЕНИЕ пользователя."""
    k = UNITS_PA.get(str(unit).strip().lower())
    if k is None:
        raise ValueError(f"газ: единица давления {unit!r} — {sorted(UNITS_PA)}")
    return Gas(composition, np.asarray(pressure, float) * k, temperature_k, s_points, circumference)


# ---------------------------------------------------------------- кинематика частицы
def kin(pc_mev, particle=None):
    """Кинематика частицы: dict p (pc, МэВ), M, z, beta, gamma, r (классический радиус), lepton."""
    p = _pt.get(particle)
    M = p.mass_mev
    pc = float(pc_mev)
    E = math.sqrt(pc * pc + M * M)
    return dict(pc=pc, M=M, z=abs(p.charge), beta=pc / E, gamma=E / M, E=E, particle=p,
                lepton=(M == M_E_MEV), muon=(abs(M - _pt.M_MU_MEV) < 1e-6))


# ---------------------------------------------------------------- упругое (Резерфорд)
def rutherford_a2(Z, pc_mev, particle=None):
    """a² в dσ/dΩ = a²/(θ²+θμ²)²: a = 2·z·Z·r_e·m_e c²/(pc·β), м·рад (Z — заряд мишени: ядро Z, электрон 1)."""
    k = kin(pc_mev, particle)
    return (2.0 * k["z"] * np.asarray(Z, float) * R_E_M * M_E_MEV / (k["pc"] * k["beta"])) ** 2


def screening_angle(Z, pc_mev, particle=None):
    """Угол экранирования Мольера θμ = (ħ/p)/a_TF·√(1,13 + 3,76χ²), a_TF = 0,8853·a0·Z^{-1/3}, χ = αzZ/β."""
    k = kin(pc_mev, particle)
    Z = np.asarray(Z, float)
    aTF = 0.8853 * BOHR_M * Z ** (-1.0 / 3.0)
    chi = ALPHA_FS * k["z"] * Z / k["beta"]
    return HBARC_MEV_M / k["pc"] / aTF * np.sqrt(1.13 + 3.76 * chi * chi)


_GL_U, _GL_W = np.polynomial.legendre.leggauss(48)


def _phi_integral(X, Y, m, up2, shape):
    """∫₀^{2π} dφ·[u/(1+m·u) − 1/(θup²+m)]₊, u = 1/θc(φ)² (ellipse: c²/X + s²/Y; rect: max(c²/X, s²/Y)).
    Векторно по узлам (X, Y, m, up2 — массивы одной формы). По четверти круга ×4; куски между изломами — Гаусс."""
    X, Y, m, up2 = np.broadcast_arrays(*(np.asarray(v, float) for v in (X, Y, m, up2)))
    X = X.ravel(); Y = Y.ravel(); m = m.ravel(); up2 = up2.ravel()
    n = X.size
    if n == 0:
        return np.zeros(0)
    cut = 1.0 / (up2 + m)                                     # up2 = inf ⇒ 0
    iX = np.where(np.isfinite(X), 1.0 / X, 0.0)               # X = inf (плоскость без ограничения) ⇒ 0
    iY = np.where(np.isfinite(Y), 1.0 / Y, 0.0)
    bp = [np.zeros(n), np.full(n, math.pi / 2)]
    with np.errstate(divide="ignore", invalid="ignore"):
        if shape == "rect":
            bp.append(np.arctan2(np.sqrt(iX), np.sqrt(iY)))   # смена ветви max: c²/X = s²/Y
            # изломы отсечки: c²/X = 1/θup² и s²/Y = 1/θup²
            iu = np.where(np.isfinite(up2), 1.0 / up2, 0.0)
            c2 = np.where(iX > 0, iu / np.where(iX > 0, iX, 1.0), 2.0)
            s2 = np.where(iY > 0, iu / np.where(iY > 0, iY, 1.0), 2.0)
            bp.append(np.where((c2 > 0) & (c2 < 1), np.arccos(np.sqrt(np.clip(c2, 0, 1))), 0.0))
            bp.append(np.where((s2 > 0) & (s2 < 1), np.arcsin(np.sqrt(np.clip(s2, 0, 1))), 0.0))
        else:
            iu = np.where(np.isfinite(up2), 1.0 / up2, 0.0)
            den = iX - iY
            c2 = np.where(den != 0, (iu - iY) / np.where(den != 0, den, 1.0), 2.0)
            bp.append(np.where((c2 > 0) & (c2 < 1), np.arccos(np.sqrt(np.clip(c2, 0, 1))), 0.0))
    B = np.sort(np.stack(bp, axis=1), axis=1)
    tot = np.zeros(n)
    for k in range(B.shape[1] - 1):
        a, b = B[:, k], B[:, k + 1]
        h = 0.5 * (b - a)
        ph = (a + b)[:, None] * 0.5 + h[:, None] * _GL_U[None, :]
        c2, s2 = np.cos(ph) ** 2, np.sin(ph) ** 2
        u = (c2 * iX[:, None] + s2 * iY[:, None]) if shape != "rect" else np.maximum(c2 * iX[:, None], s2 * iY[:, None])
        f = np.maximum(u / (1.0 + m[:, None] * u) - cut[:, None], 0.0)
        tot += h * (f @ _GL_W)
    return 4.0 * tot


def elastic_cross_section(Z, theta_x, theta_y, pc_mev, particle=None, shape="ellipse", screening=True,
                          target="nucleus", theta_up=None):
    """Сечение потери при упругом рассеянии на одной мишени [м²]: θx, θy — пороги проекций (√(A/β(s)); inf —
    плоскость не ограничивает). target="nucleus" (заряд Z, экранирование Мольера) | "electron" (заряд 1, без
    экранирования, верхняя отсечка theta_up). shape — ellipse (Le Duff, замкнуто) | rect (плоскости независимы)."""
    if shape not in ("ellipse", "rect"):
        raise ValueError("shape: ellipse | rect")
    Zq = np.asarray(Z, float) if target == "nucleus" else 1.0
    a2 = rutherford_a2(Zq, pc_mev, particle)
    X = np.asarray(theta_x, float) ** 2
    Y = np.asarray(theta_y, float) ** 2
    m = screening_angle(Z, pc_mev, particle) ** 2 if (screening and target == "nucleus") else 0.0
    up2 = np.inf if theta_up is None else np.asarray(theta_up, float) ** 2
    X, Y, m, up2, a2 = np.broadcast_arrays(X, Y, np.asarray(m, float), np.asarray(up2, float), np.asarray(a2, float))
    if shape == "ellipse" and np.all(np.isinf(up2)):
        with np.errstate(divide="ignore", invalid="ignore"):
            iX = np.where(np.isfinite(X), 1.0 / X, 0.0); iY = np.where(np.isfinite(Y), 1.0 / Y, 0.0)
            # (π a²/m)·[1 − 1/√((1+m/X)(1+m/Y))] без вычитания близких чисел; m = 0 — предел (π a²/2)(1/X + 1/Y)
            g = -np.expm1(-0.5 * (np.log1p(m * iX) + np.log1p(m * iY)))
            val = np.where(m > 0, math.pi * a2 * g / np.where(m > 0, m, 1.0), 0.5 * math.pi * a2 * (iX + iY))
        return val
    return 0.5 * a2 * _phi_integral(X, Y, m, up2, shape).reshape(X.shape)


def electron_theta_up(delta_acc, pc_mev, particle=None):
    """Верхняя граница угла поперечного канала на электронах газа: θ_up = min(θ_δ, θ_kin), θ_δ = √(2m_e·T_min)/p,
    T_min = δ_acc·β·pc; θ_kin = √(2m_e·T_max)/p."""
    k = kin(pc_mev, particle)
    Tmin = np.abs(np.asarray(delta_acc, float)) * k["beta"] * k["pc"]
    th_d = np.sqrt(2.0 * M_E_MEV * Tmin) / k["pc"]
    th_k = math.sqrt(2.0 * M_E_MEV * t_max(pc_mev, particle)) / k["pc"]
    return np.minimum(th_d, th_k)


def t_max(pc_mev, particle=None):
    """Наибольшая передача энергии свободному электрону: 2m_e β²γ²/(1 + 2γ·m_e/M + (m_e/M)²), МэВ."""
    k = kin(pc_mev, particle)
    r = M_E_MEV / k["M"]
    bg2 = (k["beta"] * k["gamma"]) ** 2
    return 2.0 * M_E_MEV * bg2 / (1.0 + 2.0 * k["gamma"] * r + r * r)


# ---------------------------------------------------------------- тормозное
def _f_coulomb(Z):
    a2 = (ALPHA_FS * Z) ** 2
    return a2 * (1.0 / (1.0 + a2) + 0.20206 - 0.0369 * a2 + 0.0083 * a2 * a2 - 0.002 * a2 ** 3)


def sigma_rad(Z):
    """σ_rad = A/(N_A·X0) атома, м²: 4α·r_e²·{Z²·[L_rad − f(Z)] + Z·L′_rad} (Tsai; PDG)."""
    Z = int(Z)
    if Z in _LRAD:
        L, Lp = _LRAD[Z]
    else:
        L, Lp = math.log(184.15 * Z ** (-1.0 / 3.0)), math.log(1194.0 * Z ** (-2.0 / 3.0))
    return 4.0 * ALPHA_FS * R_E_M ** 2 * (Z * Z * (L - _f_coulomb(Z)) + Z * Lp)


def radiation_length(composition):
    """Радиационная длина газа (смеси по числу молекул), кг/м²: X0 = ⟨масса молекулы⟩/Σ σ_rad атомов."""
    comp = parse_composition(composition)
    tot = sum(f for _, f in comp.values())
    mass = 0.0; srad = 0.0
    for atoms, f in comp.values():
        for Z, A, n in atoms:
            mass += f / tot * n * A * 1e-3 / N_AVOGADRO
            srad += f / tot * n * sigma_rad(Z)
    return mass / srad


def brems_shape(delta):
    """[(4/3)(ln(1/δ) − 1 + δ) + (1 − δ²)/2] — ∫_δ^1 (4/3 − 4/3·y + y²) dy/y."""
    d = np.abs(np.asarray(delta, float))
    return (4.0 / 3.0) * (-np.log(d) - 1.0 + d) + 0.5 * (1.0 - d * d)


def brems_cross_section(Z, delta):
    """Сечение тормозного излучения с потерей доли импульса > δ на атоме Z, м² (полное экранирование, Tsai)."""
    return sigma_rad(Z) * brems_shape(delta)


def brems_cross_section_approx(Z, delta):
    """Упрощённая форма (Le Duff/Wiedemann): 4α r_e² Z(Z+ξ)·(4/3)(ln(1/δ) − 5/8)·ln(183 Z^{-1/3})."""
    Z = float(Z)
    L = math.log(183.0 * Z ** (-1.0 / 3.0))
    xi = math.log(1440.0 * Z ** (-2.0 / 3.0)) / L
    d = np.abs(np.asarray(delta, float))
    return 4.0 * ALPHA_FS * R_E_M ** 2 * Z * (Z + xi) * (4.0 / 3.0) * (-np.log(d) - 0.625) * L


def screening_parameter(delta, pc_mev, Z):
    """γ_s = 100·m_e·k/(E·E′·Z^{1/3}) при k = δE: полное экранирование при γ_s ≪ 1 (Tsai)."""
    E = float(pc_mev)
    d = np.abs(np.asarray(delta, float))
    return 100.0 * M_E_MEV * d / (E * (1.0 - d) * float(Z) ** (1.0 / 3.0))


# ---------------------------------------------------------------- неупругое на электронах, ядерное
def electron_inelastic_cross_section(delta, pc_mev, particle=None):
    """На один свободный электрон, м²: 2π z² r_e² m_e/β²·(1/T_min − 1/T_max), T_min = δ·β·pc (0 при T_min ≥ T_max)."""
    k = kin(pc_mev, particle)
    Tmin = np.abs(np.asarray(delta, float)) * k["beta"] * k["pc"]
    Tm = t_max(pc_mev, particle)
    with np.errstate(divide="ignore"):
        v = 2.0 * math.pi * k["z"] ** 2 * R_E_M ** 2 * M_E_MEV / k["beta"] ** 2 * (1.0 / Tmin - 1.0 / Tm)
    return np.where(Tmin < Tm, v, 0.0)


def nuclear_cross_section(Z, A_target, particle=None, sigma_inel=None):
    """σ_inel на атом мишени, м² (ДОПУЩЕНИЕ, см. шапку). sigma_inel: число (м², всем), {Z: м²} или f(Z, A) → м².
    Лептоны — 0."""
    p = _pt.get(particle)
    if sigma_inel is not None:
        if callable(sigma_inel):
            return float(sigma_inel(Z, A_target))
        if isinstance(sigma_inel, dict):
            return float(sigma_inel.get(Z, sigma_inel.get(int(Z), 0.0)))
        return float(sigma_inel)
    if p.mass_mev < 200.0:                                  # e±, μ± — ядерное неупругое пренебрежимо
        return 0.0
    Ap = round(p.mass_mev / _pt.AMU_MEV)
    if Ap <= 1:
        return 33.3 * MB_M2 if int(Z) == 1 else 38.5 * MB_M2 * float(A_target) ** 0.711
    r0 = 1.36e-15
    return math.pi * r0 * r0 * (Ap ** (1 / 3) + float(A_target) ** (1 / 3) - 0.75) ** 2


def decay_lifetime(pc_mev, particle=None):
    """Время жизни от распада, с: μ± — γ·τ0; стабильные — inf."""
    k = kin(pc_mev, particle)
    return k["gamma"] * MUON_TAU0_S if k["muon"] else math.inf


# ---------------------------------------------------------------- узлы по кольцу и аксептанс
def _drift(tw, l):
    """Функции Твисса и орбита через дрейф длины l (массивы по строкам)."""
    bx, ax, by, ay = tw["betax"], tw["alphax"], tw["betay"], tw["alphay"]
    gx = (1 + ax * ax) / bx; gy = (1 + ay * ay) / by
    o = dict(betax=bx - 2 * ax * l + gx * l * l, alphax=ax - gx * l, betay=by - 2 * ay * l + gy * l * l,
             alphay=ay - gy * l, etax=tw["etax"] + tw["etaxp"] * l, etaxp=tw["etaxp"].copy(),
             etay=tw["etay"] + tw["etayp"] * l, etayp=tw["etayp"].copy(),
             x=tw["x"] + tw["xp"] * l, xp=tw["xp"].copy(), y=tw["y"] + tw["yp"] * l, yp=tw["yp"].copy())
    return o


_KEYS = ("betax", "alphax", "betay", "alphay", "etax", "etaxp", "etay", "etayp", "x", "xp", "y", "yp")


def ring_grid(ring, tw=None, apertures=None, orbit=True):
    """Узлы интегрирования ∮ ds и точки проверки камер (вход/выход тела каждого элемента — как ядро).

    Промежутки между элементами — дрейфы: Симпсон (0, l/2, l) — точно для β(s) (квадратичной в дрейфе); тело
    элемента — трапеция по входу и выходу. Функции входа элемента — перенос дрейфом от выхода предыдущего (строки
    ra.twiss: j — выход элемента j, последняя — плоскость). apertures — массив (n, 5) как ядро; None — камеры кольца
    (ring.aperture_array()). orbit — учитывать замкнутую орбиту (tw["orbit"]) при расстоянии до стенки.
    Возврат dict: nodes {s, w, β…, η…} (вес w: ∮ f ds ≈ Σ w·f), ap {s, elem, side (0 вход / 1 выход), code, ax, ay,
    dx, dy, β…, η…, x, y}, C."""
    import ring_analysis as ra
    if ra.is_line(ring):
        raise ValueError("время жизни — свойство кольца; у открытой линии периодической оптики нет")
    if tw is None:
        tw = ra.twiss(ring)
    n = int(ring.n_mag)
    C = float(ring.circumference)
    s_in = np.asarray(ring.s_in, float); s_out = np.asarray(ring.s_out, float)
    T = {k: np.asarray(tw[k], float).copy() for k in _KEYS[:8]}
    orb = np.asarray(tw.get("orbit", np.zeros((n + 1, 6))), float) if orbit else np.zeros((n + 1, 6))
    T["x"], T["xp"], T["y"], T["yp"] = orb[:, 0].copy(), orb[:, 1].copy(), orb[:, 2].copy(), orb[:, 3].copy()
    prev = np.r_[n, np.arange(n - 1)]                         # строка выхода предыдущего (у первого — плоскость)
    s_prev = np.r_[0.0, s_out[:-1]]
    gap = np.maximum(s_in - s_prev, 0.0)
    Tp = {k: v[prev] for k, v in T.items()}
    ent = _drift(Tp, gap)                                     # вход тела каждого элемента
    mid = _drift(Tp, 0.5 * gap)
    tail = max(C - s_out[-1], 0.0)
    Tl = {k: v[[n - 1]] for k, v in T.items()}
    tmid = _drift(Tl, np.array([0.5 * tail]))
    tend = _drift(Tl, np.array([tail]))
    ext = {k: v[:n] for k, v in T.items()}                    # выходы элементов
    L = np.maximum(s_out - s_in, 0.0)
    parts_s = [s_prev, s_prev + 0.5 * gap, s_in, s_in, s_out, s_out[[-1]], s_out[[-1]] + 0.5 * tail, [C]]
    parts_w = [gap / 6, 4 * gap / 6, gap / 6, L / 2, L / 2, [tail / 6], [4 * tail / 6], [tail / 6]]
    parts_t = [Tp, mid, ent, ent, ext, Tl, tmid, tend]
    nodes = dict(s=np.concatenate([np.asarray(p, float) for p in parts_s]),
                 w=np.concatenate([np.asarray(p, float) for p in parts_w]))
    for k in _KEYS:
        nodes[k] = np.concatenate([np.asarray(p[k], float) for p in parts_t])
    keep = nodes["w"] > 0
    nodes = {k: v[keep] for k, v in nodes.items()}
    if apertures is None:
        apertures = ring.aperture_array() if hasattr(ring, "aperture_array") else np.zeros((n, 5))
    a = np.asarray(apertures, float).reshape(-1, 5)
    if len(a) != n:
        raise ValueError(f"камеры: {len(a)} строк, а элементов {n}")
    has = a[:, 0] > 0
    idx = np.nonzero(has)[0]
    ap = dict(elem=np.r_[idx, idx], side=np.r_[np.zeros(idx.size, int), np.ones(idx.size, int)],
              s=np.r_[s_in[idx], s_out[idx]])
    for k in _KEYS:
        ap[k] = np.r_[ent[k][idx], ext[k][idx]]
    for j, k in enumerate(("code", "ax", "ay", "dx", "dy")):
        ap[k] = np.r_[a[idx, j], a[idx, j]]
    return dict(nodes=nodes, ap=ap, C=C, n=n, tw=tw, s_in=s_in, s_out=s_out)


def half_apertures(ap):
    """Расстояние от орбиты до стенки (м) в каждой точке камеры: (a_x, a_y). Эллипс/прямоугольник: ax − |x − dx|;
    лезвие +x: ax − x, −x: x − ax (и для y); не ограниченная плоскость — inf; орбита за стенкой — 0."""
    code = ap["code"].astype(int)
    ax_, ay_, dx, dy, x, y = ap["ax"], ap["ay"], ap["dx"], ap["dy"], ap["x"], ap["y"]
    inf = np.full(code.shape, np.inf)
    with np.errstate(invalid="ignore"):
        box = np.isin(code, (1, 2))
        a_x = np.where(box, ax_ - np.abs(x - dx), inf)
        a_y = np.where(box, ay_ - np.abs(y - dy), inf)
        a_x = np.where(code == 3, ax_ - x, np.where(code == 4, x - ax_, a_x))
        a_y = np.where(code == 5, ay_ - y, np.where(code == 6, y - ay_, a_y))
    a_x = np.where(np.isnan(a_x), np.inf, a_x); a_y = np.where(np.isnan(a_y), np.inf, a_y)
    return np.maximum(a_x, 0.0), np.maximum(a_y, 0.0)


def acceptance(grid, dynamic=None):
    """Поперечный аксептанс A = min a²/β по точкам камер (м·рад) и где он достигается; dynamic = (A_x, A_y) —
    динамический аксептанс (м·рад; None/inf — нет): итог min(физический, динамический)."""
    ap = grid["ap"]
    a_x, a_y = half_apertures(ap)
    out = {}
    for pl, a in (("x", a_x), ("y", a_y)):
        if a.size:
            v = a * a / ap["beta" + pl]
            k = int(np.argmin(v))
            A, where = float(v[k]), dict(elem=int(ap["elem"][k]), side=int(ap["side"][k]), s=float(ap["s"][k]),
                                         a=float(a[k]), beta=float(ap["beta" + pl][k]))
        else:
            A, where = math.inf, None
        out["phys_" + pl] = A
        out["where_" + pl] = where
        dyn = None if dynamic is None else dynamic[0 if pl == "x" else 1]
        dyn = math.inf if dyn is None else float(dyn)
        out["dyn_" + pl] = dyn
        out["A" + pl] = min(A, dyn)
    return out


def acceptance_from_da(tw, row, da_x=None, da_y=None):
    """Динамический аксептанс по ДА в строке row (при α = 0 там — точно): A = ДА²/β (γ·ДА² при α ≠ 0)."""
    out = []
    for pl, da in (("x", da_x), ("y", da_y)):
        if da is None:
            out.append(None); continue
        b, a = float(tw["beta" + pl][row]), float(tw["alpha" + pl][row])
        out.append(float(da) ** 2 * (1 + a * a) / b)
    return tuple(out)


def delta_profile(s_pts, dneg, dpos=None, period=None):
    """Локальный импульсный аксептанс как функция s (ЛИМА в точках s_pts, периодически с period): f(s) → (δ+, |δ−|)."""
    s_pts = np.asarray(s_pts, float); dn = np.abs(np.asarray(dneg, float))
    dp = dn if dpos is None else np.abs(np.asarray(dpos, float))
    o = np.argsort(s_pts)
    s_pts, dn, dp = s_pts[o], dn[o], dp[o]

    def f(s):
        s = np.asarray(s, float)
        if period:
            return (np.interp(np.mod(s, period), s_pts, dp, period=period),
                    np.interp(np.mod(s, period), s_pts, dn, period=period))
        return np.interp(s, s_pts, dp), np.interp(s, s_pts, dn)
    return f


def _delta_at(delta_acc, s):
    """δ_acc в узлах: число, массив по узлам или функция s → (δ+, |δ−|) / s → |δ−|. Возврат |δ−| (сторона потерь)."""
    if callable(delta_acc):
        r = delta_acc(s)
        return np.abs(np.asarray(r[1] if isinstance(r, tuple) else r, float))
    return np.broadcast_to(np.abs(np.asarray(delta_acc, float)), np.shape(s)).astype(float)


# ---------------------------------------------------------------- газовые скорости
def gas_rates(grid, gas_, pc_mev, particle=None, acc=None, delta_acc=None, shape="auto", screening=True,
              electrons=True, sigma_inel=None):
    """Скорости потерь [1/с] на газе по каналам: elastic (ядра), elastic_e (электроны газа, поперечный канал),
    brems (e±), inelastic_e (неупругое на электронах), nuclear (адроны/ионы). delta_acc — импульсный аксептанс в
    сторону потерь (число, массив по узлам или функция s, см. delta_profile); None — каналы, где он нужен, = nan.
    Возврат dict: rates {канал: 1/с}, by_atom {канал: {Z: 1/с}}, local {канал: массив по узлам, 1/с}, flags."""
    k = kin(pc_mev, particle)
    p = k["particle"]
    N = grid["nodes"]
    s, w = N["s"], N["w"]
    C = grid["C"]
    v = k["beta"] * C_LIGHT
    nmol = gas_.molecule_density(s, C)
    if acc is None:
        acc = acceptance(grid)
    shape = auto_shape(grid, acc) if shape == "auto" else shape
    with np.errstate(divide="ignore"):
        thx = np.sqrt(acc["Ax"] / N["betax"]); thy = np.sqrt(acc["Ay"] / N["betay"])
    dl = None if delta_acc is None else _delta_at(delta_acc, s)
    atoms = gas_.atoms()
    ch = ("elastic", "elastic_e", "brems", "inelastic_e", "nuclear")
    loc = {c: np.zeros_like(s) for c in ch}
    by = {c: {} for c in ch}
    flags = {}
    if not (np.isfinite(acc["Ax"]) or np.isfinite(acc["Ay"])):
        flags["no_acceptance"] = "камер нет и динамический аксептанс не задан — упругий канал = 0"
    for Z, (A, nu) in atoms.items():
        n_at = nu * nmol
        sig = elastic_cross_section(Z, thx, thy, pc_mev, p, shape, screening, "nucleus")
        r = v * n_at * sig
        loc["elastic"] += r; by["elastic"][Z] = r
        if electrons:
            if dl is None:
                up = np.full(s.shape, math.sqrt(2.0 * M_E_MEV * t_max(pc_mev, p)) / k["pc"])
                flags["elastic_e"] = "δ_acc не задан: поперечный канал на электронах без отсечки по δ"
            else:
                up = electron_theta_up(dl, pc_mev, p)
            se = elastic_cross_section(Z, thx, thy, pc_mev, p, shape, False, "electron", up)
            r = v * n_at * Z * se
            loc["elastic_e"] += r; by["elastic_e"][Z] = r
        if dl is not None:
            if k["lepton"]:
                r = v * n_at * brems_cross_section(Z, dl)
                loc["brems"] += r; by["brems"][Z] = r
                gs = float(np.max(screening_parameter(dl, pc_mev, Z)))
                if gs > 0.05:
                    flags["brems_screening"] = f"γ_s до {gs:.2f}: полное экранирование неточно (низкая энергия)"
            r = v * n_at * Z * electron_inelastic_cross_section(dl, pc_mev, p)
            loc["inelastic_e"] += r; by["inelastic_e"][Z] = r
        sn = nuclear_cross_section(Z, A, p, sigma_inel)
        if sn:
            r = v * n_at * sn
            loc["nuclear"] += r; by["nuclear"][Z] = r
    if dl is None:
        for c in ("brems", "inelastic_e"):
            loc[c][:] = np.nan
        flags["delta_acc"] = "δ_acc не задан — тормозное и неупругое на электронах не посчитаны"
    rates = {c: float(np.sum(w * loc[c]) / C) for c in ch}
    by_atom = {c: {Z: float(np.sum(w * r) / C) for Z, r in d.items()} for c, d in by.items()}
    if not k["lepton"]:
        rates["brems"] = 0.0
    return dict(rates=rates, by_atom=by_atom, local=loc, flags=flags, acceptance=acc, shape=shape)


def auto_shape(grid, acc):
    """Форма границы потерь в плоскости амплитуд: «ellipse», если обе плоскости ограничены ОДНОЙ эллиптической
    камерой в одной точке (Le Duff), иначе «rect» (плоскости ограничиваются независимо — разные места,
    прямоугольная камера или динамический аксептанс)."""
    wx, wy = acc.get("where_x"), acc.get("where_y")
    if not wx or not wy or not (math.isfinite(acc["Ax"]) and math.isfinite(acc["Ay"])):
        return "rect"
    if acc["Ax"] < acc.get("phys_x", math.inf) or acc["Ay"] < acc.get("phys_y", math.inf):
        return "rect"
    if wx["elem"] != wy["elem"] or wx["side"] != wy["side"]:
        return "rect"
    ap = grid["ap"]
    k = np.nonzero((ap["elem"] == wx["elem"]) & (ap["side"] == wx["side"]))[0]
    return "ellipse" if k.size and int(ap["code"][k[0]]) == 1 else "rect"


# ---------------------------------------------------------------- квантовое
def quantum_lifetime(tau_s, xi):
    """Сэндс: τ_q = (τ/2)·e^ξ/ξ (τ — время затухания амплитуды). ξ > 700 — inf."""
    xi = float(xi)
    if not xi > 0:
        return 0.0
    if xi > 700:
        return math.inf
    return 0.5 * float(tau_s) * math.exp(xi) / xi


def quantum(grid, ex, ey, sigma_delta, taux, tauy, taudelta, delta_rf=None, dynamic=None, dispersion=True):
    """Квантовое время жизни по плоскостям: ξ_x,y = min a²/(2(βε + η²σδ²)) по камерам (dispersion=False — без
    η-члена: ξ = A/(2ε)); dynamic=(A_x, A_y) — ограничение динамическим аксептансом ξ ≤ A/(2ε); продольное —
    ξ_s = δ_rf²/(2σδ²). Возврат dict xi_*, tau_* (с), rate (1/с), where_*."""
    ap = grid["ap"]
    a_x, a_y = half_apertures(ap)
    out = {}
    for pl, a, eps, tau in (("x", a_x, ex, taux), ("y", a_y, ey, tauy)):
        sig2 = ap["beta" + pl] * eps + ((ap["eta" + pl] * sigma_delta) ** 2 if dispersion else 0.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            xi = a * a / (2.0 * sig2) if a.size else np.array([np.inf])
        xi = np.where(np.isnan(xi), np.inf, xi)
        k = int(np.argmin(xi))
        x = float(xi[k])
        dyn = None if dynamic is None else dynamic[0 if pl == "x" else 1]
        if dyn is not None and eps > 0:
            x = min(x, float(dyn) / (2.0 * eps))
        out["xi_" + pl] = x
        out["where_" + pl] = dict(elem=int(ap["elem"][k]), s=float(ap["s"][k])) if a.size else None
        out["tau_" + pl] = quantum_lifetime(tau, x) if math.isfinite(x) else math.inf
    if delta_rf is not None and sigma_delta > 0:
        out["xi_s"] = float(delta_rf) ** 2 / (2.0 * sigma_delta ** 2)
        out["tau_s"] = quantum_lifetime(taudelta, out["xi_s"])
    else:
        out["xi_s"], out["tau_s"] = math.inf, math.inf
    out["rate"] = sum(1.0 / out[k] for k in ("tau_x", "tau_y", "tau_s") if out[k] > 0 and math.isfinite(out[k]))
    if any(out[k] == 0.0 for k in ("tau_x", "tau_y", "tau_s")):
        out["rate"] = math.inf
    return out


# ---------------------------------------------------------------- Тушек
def bunch_population(bunch_current_a, circumference, pc_mev, particle=None):
    """N частиц сгустка: I_b·T0/(|q|e), T0 = C/(βc)."""
    k = kin(pc_mev, particle)
    return float(bunch_current_a) * circumference / (k["beta"] * C_LIGHT) / (E_CHARGE * k["z"])


def touschek_rate(tw, ex, ey, sigma_delta, sigma_z, n_particles, pc_mev, delta_acc, particle=None, step=1,
                  circumference=None):
    """1/τ Тушека [1/с] — touschek.py (Пивински) на строках оптики tw (через step). delta_acc — число (симметрично),
    функция s → (δ+, |δ−|) (delta_profile) или пара массивов по строкам."""
    import touschek as tk
    s = np.asarray(tw["s"], float)
    idx = np.arange(0, len(s), max(int(step), 1))
    if idx[-1] != len(s) - 1:
        idx = np.r_[idx, len(s) - 1]
    opt = {k: np.asarray(tw[k], float)[idx] for k in ("betax", "alphax", "etax", "etaxp", "betay", "alphay",
                                                       "etay", "etayp")}
    if callable(delta_acc):
        dp, dn = delta_acc(s[idx])
    elif isinstance(delta_acc, tuple):
        dp, dn = (np.asarray(v, float)[idx] for v in delta_acc)
    else:
        dp = dn = np.full(idx.size, abs(float(delta_acc)))
    p = _pt.get(particle)
    b = tk.beam(pc_mev, ex, ey, sigma_delta, sigma_z, n_particles, particle=None if p.is_electron else p)
    Rp, Rm = tk.local_rates(opt, b, dp, dn)
    return 1.0 / tk.lifetime(s[idx], Rp, Rm, circumference=circumference or float(s[-1]))


# ---------------------------------------------------------------- сводка
CHANNELS = (("touschek", "Тушек"), ("elastic", "газ: упругое на ядрах"), ("elastic_e", "газ: упругое на электронах"),
            ("brems", "газ: тормозное"), ("inelastic_e", "газ: неупругое на электронах"),
            ("nuclear", "газ: ядерное неупругое"), ("quantum_x", "квантовое x"), ("quantum_y", "квантовое y"),
            ("quantum_s", "квантовое продольное"), ("decay", "распад"))
GAS_CHANNELS = ("elastic", "elastic_e", "brems", "inelastic_e", "nuclear")


def budget(ring, gas_, *, pc_mev=None, particle=None, grid=None, tw=None, ri=None, ex=None, ey=None, coupling=None,
           sigma_delta=None, sigma_z=None, bunch_current_a=None, delta_acc=None, delta_rf=None, dynamic=None,
           shape="auto", screening=True, electrons=True, sigma_inel=None, touschek_s=None, touschek_step=4,
           quantum_dispersion=True):
    """Полное время жизни и вклады каналов (1/τ = Σ).

    ring — кольцо (CppRing; камеры — его aperture_array(), если grid не задан); gas_ — Gas; pc_mev — опорный импульс
    (по умолчанию ring.design_mev); частица — кольца. Равновесие — ri (ring_matrix.radiation_integrals; не задан —
    считается по ring): ex (εx; по умолчанию ri.ex0·(1/(1+κ)) при coupling=κ), ey (κ·εx), sigma_delta, sigma_z (ri.Sz0),
    τx, τy, τδ. delta_acc — импульсный аксептанс в сторону потерь (число | функция s | массив по узлам); не задан —
    δ_rf (touschek.rf_acceptance по ring.rf и ri) . delta_rf — для продольного квантового (по умолчанию тот же δ_rf).
    bunch_current_a — ток сгустка (А) для Тушека; touschek_s — готовое время Тушека (с) вместо расчёта.
    dynamic — динамический аксептанс (A_x, A_y), м·рад. Возврат dict: rates, tau_s (полное), parts (детали)."""
    import ring_matrix as rm
    import touschek as tk
    p = _pt.get(particle if particle is not None else getattr(ring, "particle", None))
    pc = float(pc_mev if pc_mev is not None else ring.design_mev)
    if grid is None:
        grid = ring_grid(ring, tw=tw)
    tw = grid["tw"]
    if ri is None:
        ri = rm.radiation_integrals(ring)
    cpl = 0.0 if coupling is None else float(coupling)
    if ex is None:
        ex = float(ri["ex0"]) / (1.0 + cpl)
    if ey is None:
        ey = cpl * ex if coupling is not None else float(ri.get("ey0", 0.0))
    sd = float(ri["Sdelta0"]) if sigma_delta is None else float(sigma_delta)
    rf = getattr(ring, "rf", None)
    d_rf = delta_rf
    if d_rf is None and rf:
        d_rf = tk.rf_acceptance(rf["volt_mv"], ri["U0"], ri["alphac"], rf["harmonic"], pc,
                                particle=None if p.is_electron else p)
    if delta_acc is None:
        delta_acc = d_rf
    acc = acceptance(grid, dynamic)
    g = gas_rates(grid, gas_, pc, p, acc, delta_acc, shape, screening, electrons, sigma_inel)
    rates = dict(g["rates"])
    q = quantum(grid, ex, ey, sd, ri["taux"], ri["tauy"], ri["taudelta"], d_rf, dynamic, quantum_dispersion)
    for pl in ("x", "y", "s"):
        t = q["tau_" + pl]
        rates["quantum_" + pl] = math.inf if t == 0 else (0.0 if not math.isfinite(t) else 1.0 / t)
    td = decay_lifetime(pc, p)
    rates["decay"] = 0.0 if not math.isfinite(td) else 1.0 / td
    N = None
    if touschek_s is not None:
        rates["touschek"] = 0.0 if not touschek_s or not math.isfinite(touschek_s) else 1.0 / float(touschek_s)
    elif bunch_current_a:
        N = bunch_population(bunch_current_a, grid["C"], pc, p)
        ss = float(sigma_z if sigma_z is not None else ri.get("Sz0", float("nan")))
        da = delta_acc if delta_acc is not None else d_rf
        rates["touschek"] = touschek_rate(tw, ex, ey, sd, ss, N, pc, da, p, touschek_step, grid["C"])
    else:
        rates["touschek"] = 0.0
    tot = sum(v for v in rates.values() if np.isfinite(v))
    if any(v == math.inf for v in rates.values()):
        tot = math.inf
    return dict(rates=rates, rate=tot, tau_s=(1.0 / tot if tot > 0 else math.inf),
                parts=dict(gas=g, quantum=q, acceptance=acc, ex=ex, ey=ey, sigma_delta=sd, delta_rf=d_rf,
                           N=N, bunch_current_a=bunch_current_a, pc_mev=pc, particle=p.name,
                           pressure_pa=gas_.mean_pressure(grid["C"]), gas_text=gas_.describe(), shape=g["shape"]))


def _fmt_t(t):
    if not math.isfinite(t):
        return "∞"
    if t >= 3600:
        return f"{t / 3600:.4g} ч"
    if t >= 60:
        return f"{t / 60:.4g} мин"
    return f"{t:.4g} с"


def table(b):
    """Таблица вкладов (строка): канал, 1/τ (1/ч), τ, доля."""
    rows = [f"{'канал':34s} {'1/τ, 1/ч':>12s} {'τ':>14s} {'доля':>7s}"]
    tot = b["rate"]
    for key, name in CHANNELS:
        r = b["rates"].get(key, 0.0)
        if r is None or (isinstance(r, float) and math.isnan(r)):
            rows.append(f"{name:34s} {'—':>12s} {'не посчитано':>14s} {'':>7s}"); continue
        t = 1.0 / r if r > 0 else math.inf
        fr = r / tot if tot > 0 and math.isfinite(tot) else float("nan")
        rows.append(f"{name:34s} {r * 3600:12.4g} {_fmt_t(t):>14s} {fr * 100:6.2f}%")
    rows.append(f"{'ИТОГО':34s} {tot * 3600:12.4g} {_fmt_t(b['tau_s']):>14s} {100.0:6.2f}%")
    return "\n".join(rows)


def scan(b, pressure_factors=(1.0,), bunch_currents_a=None):
    """Зависимость от давления и тока: газовые каналы ∝ P (×factor), Тушек ∝ ток сгустка (размеры сгустка прежние —
    IBS/удлинение не учтены), квантовые и распад — без изменений. Возврат список dict(P_factor, P_pa, I_b, tau_s,
    tau_gas_s, tau_touschek_s)."""
    r = b["rates"]
    gas_r = sum(r[c] for c in GAS_CHANNELS if np.isfinite(r[c]))
    other = sum(r[c] for c in ("quantum_x", "quantum_y", "quantum_s", "decay") if np.isfinite(r[c]))
    I0 = b["parts"].get("bunch_current_a")
    rows = []
    for f in pressure_factors:
        for Ib in (bunch_currents_a if bunch_currents_a is not None else [I0]):
            tr = r["touschek"] * (Ib / I0 if (I0 and Ib is not None) else 1.0)
            tot = f * gas_r + tr + other
            rows.append(dict(P_factor=float(f), P_pa=b["parts"]["pressure_pa"] * f, I_b=Ib,
                             tau_s=1.0 / tot if tot > 0 else math.inf,
                             tau_gas_s=1.0 / (f * gas_r) if f * gas_r > 0 else math.inf,
                             tau_touschek_s=1.0 / tr if tr > 0 else math.inf))
    return rows


# ---------------------------------------------------------------- Монте-Карло: розыгрыш Резерфорда
def sample_rutherford(n, theta_lo, rng, theta_mu=0.0):
    """Углы (θx, θy) по dσ/dΩ ∝ 1/(θ² + θμ²)² при θ > theta_lo, азимут равномерен. Обращение функции распределения:
    P(θ > t) = (θlo² + θμ²)/(t² + θμ²)."""
    u = 1.0 - rng.random(n)
    m = theta_mu * theta_mu
    th = np.sqrt((theta_lo * theta_lo + m) / u - m)
    ph = 2 * math.pi * rng.random(n)
    return th * np.cos(ph), th * np.sin(ph)


def kick_threshold(ring, rows, plane="x", turns=200, theta_grid=None, co=None, fine=10):
    """Порог угла удара θ_max в строках rows ТРЕКИНГОМ ядра (камеры кольца): частица на орбите получает удар θ в
    плоскости plane на выходе элемента k (от замкнутой орбиты: 4D без ВЧ, 6D с ВЧ) и обходит turns оборотов
    (track_tbt_from — только бэкенд ext). θ_max — последний выживший
    до первой потери (грубая сетка theta_grid, затем fine точек между). Возврат массив θ_max по rows."""
    import ring_analysis as ra
    if co is None:                                          # удар — от замкнутой орбиты (не от нуля)
        c = np.asarray(ra.closed_orbit(ring, dims=6 if ring.rf else 4), float).ravel()
        co = np.zeros(6); co[:min(6, c.size)] = c[:6]
    co = np.asarray(co, float)
    el = ring.track_elements([co])[0]
    j = 1 if plane == "x" else 3
    grid = np.geomspace(1e-6, 1e-2, 60) if theta_grid is None else np.asarray(theta_grid, float)
    out = np.zeros(len(rows))

    def alive(k, th):
        st = np.tile(el[k], (len(th), 1)); st[:, j] += th
        tr = ring.track_tbt_from(st, int(k), int(turns), t0=float(co[4]))
        return np.all(np.isfinite(tr[:, -1, :]), axis=1)
    for i, k in enumerate(rows):
        ok = alive(k, grid)
        lost = np.nonzero(~ok)[0]
        if not lost.size:
            out[i] = math.inf; continue
        lo = grid[lost[0] - 1] if lost[0] > 0 else 0.0
        hi = grid[lost[0]]
        fg = np.linspace(lo, hi, fine + 2)[1:-1]
        of = alive(k, fg)
        lf = np.nonzero(~of)[0]
        out[i] = 0.5 * ((fg[lf[0] - 1] if lf[0] > 0 else lo) + fg[lf[0]]) if lf.size else 0.5 * (fg[-1] + hi)
    return out
