# -*- coding: utf-8 -*-
"""Коллективные эффекты на сосредоточенной карте оборота (инструмент 15 обзора): вейки внутри сгустка и между
сгустками/оборотами, посгустковая обратная связь (BBB), сопряжение с модулем ионов.

ПОЧЕМУ СОСРЕДОТОЧЕННАЯ КАРТА. Поэлементный трекинг ядра даёт ~10² частиц-оборотов/с на поток, а одиночный сгусток
с импедансом требует 10⁴–10⁵ макрочастиц × 10⁴ оборотов (обзор, ICAP2015 WEBJI1). Поэтому оборот — одна точка
(как ILMATRIX + SREFFECTS + RFCA у elegant, как mbtrack2/PyHEADTAIL): параметры карты берутся из ядра
(LumpedRing.from_ring — частоты, хроматизм ξ1, ξ2, ADTS из нормальной формы, интегралы излучения, ВЧ).

КООРДИНАТЫ частицы: нормированные бетатронные u = x/√β, p = (αx + βx')/√β (м^½) в точке наблюдения
(β, α — LumpedRing.betax/alphax; дисперсия в точке наблюдения принимается нулевой — середина промежутка),
τ — запаздывание [с] относительно опорных часов в своей корзине (как beamloading/dualrf), δ.

ОБОРОТ (порядок):
  1) продольный удар: δ += (Σ V_i·sin(φ_i + n_i·ω·τ) − U0 + V_wake)/E (ω = 2π·f_ВЧ; гармоники — n_i);
  2) поперечный удар вейка: Δp = (q·u·W⊥_эфф)/(E/e), W⊥_эфф = Σβ_c·W⊥,c (короткий — по корзинам внутри сгустка;
     дальний — рекуррентность по полюсам через h корзин и обороты, без своего сгустка);
  3) обратная связь (FIR по истории показаний пикапа, задержка, насыщение удара);
  4) внешние удары (ионы и пр. — callbacks);
  5) излучение: (u, p) ×e^{−T0/τ_x}, шум √(ε(1 − e^{−2T0/τ})); δ −= 2T0/τ_z·δ, шум 2σδ√(T0/τ_z) (как beamloading);
  6) бетатронный поворот на 2π(ν + ξ1δ + ξ2δ²/2 + a_xx·Jx + a_xy·Jy), J = (u² + p²)/2;
  7) дрейф τ += η·T0·δ (η = αc − 1/γ², плюс αc2·δ² при заданном).

ЧАСТИЦА (LumpedRing.particle; None — электрон, арифметика прежняя бит в бит): γ = E/m, β; T0 = C/(β·c) (часы ВЧ ядра
следуют β0); энергия от ВЧ и продольного вейка — |q|·V, δ = ΔE/(β²E); поперечный удар вейка — |q|·(Q·u·W⊥)/(β²E/e)
(заряд сгустка Q — модуль, fill в Кл: сила ∝ q·Q > 0 у пучка любого знака); η = αc − 1/γ² со знаком — ниже перехода
(η < 0) устойчивая фаза на подъёме синуса (phase_for по знаку η), ν_s по |η|; дрейф τ += T0·(η·δ + η1·δ²),
η1 = αc2 − η/γ² + 3β²/(2γ²) (energy.slip_factor; у электрона — прежнее αc2).

КОРОТКИЙ ВЕЙК: на каждый сгусток — сетка из nb корзин ширины dt вокруг центра своей корзины ВЧ; гистограмма заряда
(продольный) и дипольного момента Σq·u (поперечный), свёртка с усреднённым по корзине вейком
(Impedance.bin_kernel), линейная интерполяция на частицы. Частицы вне окна вейк не создают и не видят (счётчик).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable, List, Optional, Sequence

import numpy as np

from . import impedance as imp_mod

C_LIGHT = 299792458.0
ME_EV = 0.51099895069e6


# ============================================================================== кольцо
@dataclass
class LumpedRing:
    """Параметры сосредоточенной карты. E [эВ], U0 [эВ], V [В]; частоты — полные (с целой частью)."""
    E: float
    C: float
    h: int
    alphac: float
    U0: float
    rf: Sequence = ()                    # [(V [В], n, φ [рад])]: основная n=1, гармоника n=3 …
    nux: float = 0.25
    nuy: float = 0.25
    xi_x: Sequence = (0.0,)              # (ξ1, ξ2, …) — производные: ν(δ) = ν0 + ξ1·δ + ξ2·δ²/2 + …
    xi_y: Sequence = (0.0,)
    axx: float = 0.0                     # ∂νx/∂Jx, 1/м
    axy: float = 0.0                     # ∂νx/∂Jy = ∂νy/∂Jx
    ayy: float = 0.0
    betax: float = 1.0
    betay: float = 1.0
    alphax: float = 0.0
    alphay: float = 0.0
    tau_x: Optional[float] = None        # затухание амплитуд от излучения, с (None — без излучения)
    tau_y: Optional[float] = None
    tau_z: Optional[float] = None
    eps_x: float = 0.0                   # равновесные (для квантового шума)
    eps_y: float = 0.0
    sigma_delta: float = 0.0
    alphac2: float = 0.0
    name: str = ""
    particle: object = None              # частица (synchrotronsim.particles: имя/Particle); None — электрон

    @property
    def _p(self):
        """Particle не-электрона или None (e± — прежняя арифметика)."""
        if self.particle is None:
            return None
        from . import particles as _pt
        p = _pt.get(self.particle)
        return None if p.is_electron else p

    @property
    def qabs(self):
        p = self._p
        return 1.0 if p is None else abs(p.charge)

    @property
    def gamma(self):
        p = self._p
        return self.E / ME_EV if p is None else self.E / (p.mass_mev * 1e6)

    @property
    def beta(self):
        return 1.0 if self._p is None else math.sqrt(1.0 - 1.0 / self.gamma ** 2)

    @property
    def bE(self):
        """β²E, эВ (δ = ΔE/(β²E)); у электрона — E."""
        return self.E if self._p is None else self.beta ** 2 * self.E

    @property
    def eta(self):
        return self.alphac - 1.0 / self.gamma ** 2

    @property
    def eta1(self):
        """Коэффициент при δ² в дрейфе: у электрона αc2, иначе αc2 − η/γ² + 3β²/(2γ²)."""
        if self._p is None:
            return self.alphac2
        g2 = self.gamma ** 2
        return self.alphac2 - self.eta / g2 + 1.5 * self.beta ** 2 / g2

    @property
    def T0(self):
        return self.C / C_LIGHT if self._p is None else self.C / (self.beta * C_LIGHT)

    @property
    def Trf(self):
        return self.T0 / self.h

    @property
    def omega(self):
        return 2 * math.pi / self.Trf

    def voltage(self, tau):
        V = np.zeros(np.shape(tau))
        for (Vi, n, ph) in self.rf:
            V = V + Vi * np.sin(ph + n * self.omega * tau)
        return V

    def slope(self, tau=0.0):
        s = 0.0
        for (Vi, n, ph) in self.rf:
            s += Vi * n * self.omega * math.cos(ph + n * self.omega * tau)
        return s

    def nu_s(self):
        """Малоамплитудная синхротронная частота у τ = 0: √(|η|·T0·|q|·|dV/dτ|/(β²E))/(2π) на оборот (устойчивый
        наклон: dV/dτ < 0 выше перехода, > 0 ниже; на неустойчивом — 0)."""
        if self._p is None:
            return math.sqrt(self.eta * self.T0 * max(-self.slope(0.0), 0.0) / self.E) / (2 * math.pi)
        s = -self.slope(0.0) if self.eta > 0 else self.slope(0.0)
        return math.sqrt(abs(self.eta) * self.T0 * self.qabs * max(s, 0.0) / self.bE) / (2 * math.pi)

    def sigma_t(self):
        """Естественная длина (линейная ВЧ): σ_t = |η|·σδ/(2π·ν_s/T0); без ВЧ — 0."""
        ns = self.nu_s() if self.rf else 0.0
        return abs(self.eta) * self.sigma_delta * self.T0 / (2 * math.pi * ns) if ns > 0 else 0.0

    @staticmethod
    def phase_for(V, U0, eta=1.0, qabs=1.0):
        """Синхронная фаза основной ВЧ: |q|·V·sin φ = U0; над критической (η > 0) cos φ < 0, ниже — cos φ > 0."""
        s = U0 / V if qabs == 1.0 else U0 / (qabs * V)
        return math.pi - math.asin(s) if eta > 0 else math.asin(s)

    @classmethod
    def from_ring(cls, ring, V=None, h=None, E=None, nf_order=4, chrom_order=2, rf_harmonics=(), name=""):
        """Из кольца ядра (CppRing): частоты и Твисс в точке наблюдения, хроматизм (ra.chromaticity), ADTS
        (ring_map.normal_form), интегралы излучения (ring_matrix.radiation_integrals) — равновесие и затухание.
        V [В], h — основная ВЧ (по умолчанию из ring.rf); rf_harmonics — [(V, n, φ)] дополнительных гармоник."""
        import ring_analysis as ra
        import ring_matrix as rmx
        from . import particles as _pt
        part = _pt.of_ring(ring)
        pp = None if part.is_electron else part
        tw = ra.twiss(ring)
        ri = rmx.radiation_integrals(ring)
        ch = ra.chromaticity(ring, order=max(chrom_order, 2))
        try:
            import ring_map as rm
            nf = rm.normal_form(ring, order=nf_order)
            axx, axy, ayy = float(nf["dnux/dJx"]), float(nf["dnux/dJy"]), float(nf["dnuy/dJy"])
        except Exception:                                                   # noqa: BLE001
            axx = axy = ayy = 0.0
        rf = ring.rf or {}
        from .energy import total_energy                   # design_mev — p0c; E здесь — полная, эВ
        E = E if E is not None else total_energy(ring.design_mev, pp) * 1e6 if hasattr(ring, "design_mev") else None
        if E is None:
            raise ValueError("нужна энергия E")
        V = V if V is not None else float(rf.get("volt_mv", 0.0)) * 1e6
        h = int(h if h is not None else rf.get("harmonic", 0))
        U0 = float(ri["U0"]) * 1e6                                         # МэВ → эВ
        Ed = total_energy(ring.design_mev, pp) * 1e6
        sc = (E / Ed) if E else 1.0                                         # пересчёт излучения к энергии E
        if pp is None:
            ph = cls.phase_for(V, U0 * sc ** 4)
        else:                                                               # ветвь фазы — по знаку η при энергии E
            g = E / (pp.mass_mev * 1e6)
            ph = cls.phase_for(V, U0 * sc ** 4, float(ri["alphac"]) - 1.0 / g ** 2, abs(pp.charge))
        out = cls(E=E, C=float(ring.circumference), h=h, alphac=float(ri["alphac"]), U0=U0 * sc ** 4,
                  rf=[(V, 1, ph)] + [tuple(x) for x in rf_harmonics],
                  nux=float(tw["nux"]), nuy=float(tw["nuy"]),
                  xi_x=tuple(float(v) for v in ch["xi_x"][1:chrom_order + 1]),
                  xi_y=tuple(float(v) for v in ch["xi_y"][1:chrom_order + 1]),
                  axx=axx, axy=axy, ayy=ayy,
                  betax=float(tw["betax"][-1]), betay=float(tw["betay"][-1]),    # последняя строка — плоскость
                  alphax=float(tw["alphax"][-1]), alphay=float(tw["alphay"][-1]),
                  tau_x=float(ri["taux"]) / sc ** 3, tau_y=float(ri["tauy"]) / sc ** 3,
                  tau_z=float(ri["taudelta"]) / sc ** 3,
                  eps_x=float(ri["ex0"]) * sc ** 2, eps_y=0.0, sigma_delta=float(ri["Sdelta0"]) * sc, name=name,
                  particle=pp)
        return out


# ============================================================================== обратная связь
@dataclass
class BunchFeedback:
    """Посгустковая ОС одной плоскости: пикап и кикер в точке наблюдения (β, α карты).
    taps — коэффициенты FIR c_k по истории показаний x_b(n − delay − k); удар Δx'_b = −gain·Σc_k·x_b(…),
    ограничение |Δx'| ≤ max_kick [рад]; шум пикапа noise [м] (на каждый сгусток и оборот)."""
    plane: str = "x"
    gain: float = 0.01
    taps: Sequence = (1.0,)
    delay: int = 1
    max_kick: float = float("inf")
    noise: float = 0.0
    seed: int = 7

    @staticmethod
    def design_taps(nu, n_taps=5, delay=1, beta=1.0, alpha=0.0):
        """FIR, дающий при частоте ν (дробная) удар в противофазе к нормированному импульсу (чистое затухание),
        с нулевым откликом на постоянную составляющую: МНК по двум условиям на n_taps коэффициентах.
        Показание пикапа x = √β·u, удар нужен Δp ∝ −p; при u ∝ cos(2πνn), p ∝ −sin(2πνn) ⇒ требуемый отклик
        H(ν) = Σ c_k·e^{−2πiν(delay + k)} = e^{iπ/2}·… (опережение на четверть периода) с поправкой на α."""
        k = np.arange(n_taps)
        lag = delay + k
        # нужен отклик c: Σ c_k·cos(φ − 2πν·lag_k) = −sin φ для всех φ  ⇒  Σ c_k e^{−2πiν·lag_k} = i (с точностью до
        # масштаба);  плюс Σ c_k = 0 (нет отклика на постоянную орбиту)
        th = 2 * math.pi * nu * lag
        A = np.vstack([np.cos(th), -np.sin(th), np.ones(n_taps)])
        target = np.array([0.0, 1.0, 0.0])
        c, *_ = np.linalg.lstsq(A, target, rcond=None)
        return c

    def response(self, nu):
        """Комплексный отклик фильтра (с задержкой) на частоте ν."""
        k = np.arange(len(self.taps))
        return complex(np.sum(np.asarray(self.taps) * np.exp(-2j * math.pi * nu * (self.delay + k))))

    def closed_loop(self, nu, beta, growth_per_turn=0.0):
        """Точные собственные числа замкнутой петли для жёсткого сгустка (порядок трекера: показание u_n → удар
        p −= g·β·Σc_k·u_{n−delay−k} → поворот на 2πν; рост без ОС — множитель e^{growth} за оборот).
        Возврат (декремент амплитуды за оборот −ln|λ|max, λ). Малое усиление: ≈ g·β/2·Re(−i·H(ν)) − growth."""
        taps = np.asarray(self.taps, float)
        D = max(self.delay + taps.size - 1, 0)
        n = 2 + D
        c, s = math.cos(2 * math.pi * nu), math.sin(2 * math.pi * nu)
        T = np.zeros((n, n))
        # p' = p − gβ Σ c_k u_{n−delay−k}; индекс истории: u_{n−m} при m ≥ 1 — элемент 2 + m − 1
        kick = np.zeros(n)
        for k, ck in enumerate(taps):
            m = self.delay + k
            if m == 0:
                kick[0] += ck
            else:
                kick[2 + m - 1] += ck
        pnew = np.zeros(n); pnew[1] = 1.0
        pnew -= self.gain * beta * kick
        unew = np.zeros(n); unew[0] = 1.0
        g = math.exp(growth_per_turn)
        T[0] = g * (c * unew + s * pnew)
        T[1] = g * (-s * unew + c * pnew)
        if D:
            T[2, 0] = 1.0
            for m in range(1, D):
                T[2 + m, 2 + m - 1] = 1.0
        lam = np.linalg.eigvals(T)
        return float(-math.log(np.max(np.abs(lam)))), lam


# ============================================================================== пучок и трекер
class Beam:
    """Макрочастицы всех сгустков: fill — заряд по h корзинам [Кл]; n_macro на сгусток."""

    def __init__(self, ring: LumpedRing, fill, n_macro=1000, seed=1, eps=None, sigma_delta=None, sigma_t=None,
                 tau_sampler: Optional[Callable] = None, rigid=False):
        self.ring = ring
        self.rng = np.random.default_rng(seed)
        self.fill = np.asarray(fill, float).copy()
        if self.fill.size != ring.h:
            raise ValueError("fill: нужен заряд на каждую из h корзин")
        self.n_macro = int(n_macro)
        b = np.flatnonzero(self.fill > 0)
        self.filled = b
        n = b.size * self.n_macro
        self.bucket = np.repeat(b, self.n_macro)
        self.slot = np.repeat(np.arange(b.size), self.n_macro)        # номер сгустка среди заполненных
        self.q = np.repeat(self.fill[b] / self.n_macro, self.n_macro)
        ex, ey = eps if eps is not None else (ring.eps_x, ring.eps_y)
        sd = ring.sigma_delta if sigma_delta is None else sigma_delta
        st = (ring.sigma_t() if sd else 0.0) if sigma_t is None else sigma_t
        if rigid or self.n_macro == 1:
            self.ux = np.zeros(n); self.px = np.zeros(n); self.uy = np.zeros(n); self.py = np.zeros(n)
            self.tau = np.zeros(n); self.delta = np.zeros(n)
        else:
            g = self.rng.standard_normal((6, n))
            self.ux, self.px = math.sqrt(ex) * g[0], math.sqrt(ex) * g[1]
            self.uy, self.py = math.sqrt(ey) * g[2], math.sqrt(ey) * g[3]
            self.tau = tau_sampler(self.rng, n) if tau_sampler else st * g[4]
            self.delta = sd * g[5]

    @property
    def n_bunches(self):
        return self.filled.size

    def centroids(self):
        """Средние по сгусткам: (ux, px, uy, py, τ, δ) — массив (6, n_bunches)."""
        nb = self.n_bunches
        cnt = np.bincount(self.slot, minlength=nb).astype(float)
        out = np.empty((6, nb))
        for i, a in enumerate((self.ux, self.px, self.uy, self.py, self.tau, self.delta)):
            out[i] = np.bincount(self.slot, a, nb) / cnt
        return out

    def sizes(self):
        """СКО по сгусткам (ux, uy, τ, δ) — массив (4, n_bunches)."""
        nb = self.n_bunches
        cnt = np.bincount(self.slot, minlength=nb).astype(float)
        out = np.empty((4, nb))
        for i, a in enumerate((self.ux, self.uy, self.tau, self.delta)):
            m = np.bincount(self.slot, a, nb) / cnt
            out[i] = np.sqrt(np.maximum(np.bincount(self.slot, a * a, nb) / cnt - m * m, 0.0))
        return out

    def kick_bunches(self, dpx=None, dpy=None, ddelta=None):
        """Удар по сгусткам целиком (массивы длины n_bunches) — для ОС и ионов."""
        if dpx is not None:
            self.px += np.asarray(dpx)[self.slot]
        if dpy is not None:
            self.py += np.asarray(dpy)[self.slot]
        if ddelta is not None:
            self.delta += np.asarray(ddelta)[self.slot]


class Tracker:
    """Оборот за оборотом: см. модуль-docstring. impedance — Impedance; short_range — короткие вейки внутри
    сгустка (окно ±window [с] вокруг центра корзины, nb корзин); long_range — дальние поперечные по полюсам
    (t_max — горизонт подгонки резистивной стенки, с); feedback — список BunchFeedback; kicks — callbacks
    f(tracker) после ударов вейков (ионы и пр.); radiation/quantum — излучение и квантовый шум."""

    def __init__(self, ring: LumpedRing, beam: Beam, impedance: Optional[imp_mod.Impedance] = None,
                 short_range=True, long_range=True, window=None, nb=256, t_max=None, poles_kw=None,
                 feedback: Sequence[BunchFeedback] = (), kicks: Sequence[Callable] = (), radiation=True, quantum=True,
                 longitudinal=True, transverse=True, seed=5):
        self.r = ring
        self.b = beam
        self.imp = impedance
        self.radiation, self.quantum, self.longitudinal = bool(radiation), bool(quantum), bool(longitudinal)
        self.transverse = bool(transverse)
        self.rng = np.random.default_rng(seed)
        self.turn = 0
        self.lost_window = 0
        st = ring.sigma_t() if ring.sigma_delta else 0.0
        self.window = window if window is not None else max(10 * st, 1e-12)
        self.nb = int(nb)
        self.dt = 2 * self.window / self.nb
        self.short = bool(short_range) and impedance is not None
        self.kern = {}
        if self.short:
            for pl in (("z", "x", "y") if transverse else ("z",)):
                if impedance.of(pl):
                    self.kern[pl] = impedance.bin_kernel(self.dt, self.nb, pl)
        # дальние поперечные: полюса и состояния фильтров
        self.long = {}
        if long_range and impedance is not None and transverse:
            t_max = t_max or 200 * ring.T0
            for pl in ("x", "y"):
                if impedance.of(pl):
                    P = impedance.poles(pl, ring.Trf, t_max, **(poles_kw or {}))
                    if P:
                        a = np.array([p[0] for p in P], complex)
                        s = np.array([p[1] for p in P], complex)
                        self.long[pl] = dict(a=a, d=np.exp(s * ring.Trf), S=np.zeros(a.size, complex))
        self.fb = list(feedback)
        self._fbhist = {}
        self._fbrng = {}
        for i, f in enumerate(self.fb):                           # своя история у каждой ОС (не по плоскости)
            L = f.delay + len(f.taps)
            self._fbhist[i] = np.zeros((L, beam.n_bunches))
            self._fbrng[i] = np.random.default_rng(f.seed)
        self.kicks = list(kicks)
        self.last = {}

    # ---------------------------------------------------------------- короткие вейки
    def _bins(self):
        """Индексы корзин вейка у частиц (в своём сгустке) и веса линейной интерполяции."""
        x = (self.b.tau + self.window) / self.dt - 0.5            # координата в единицах корзин от центра 0-й
        i0 = np.floor(x).astype(np.int64)
        w1 = x - i0
        inside = (i0 >= 0) & (i0 < self.nb - 1)
        self.lost_window = int(np.count_nonzero(~inside))
        return i0, w1, inside

    def _deposit(self, i0, w1, inside, val):
        """Двумерная гистограмма (сгусток × корзина) с линейным распределением (CIC)."""
        nbun = self.b.n_bunches
        H = np.zeros(nbun * self.nb)
        sl = self.b.slot[inside]
        k = sl * self.nb + i0[inside]
        H += np.bincount(k, val[inside] * (1 - w1[inside]), H.size)
        H += np.bincount(k + 1, val[inside] * w1[inside], H.size)
        return H.reshape(nbun, self.nb)

    def _convolve(self, H, kern):
        from scipy.signal import fftconvolve
        return fftconvolve(H, kern[None, :], axes=1)[:, :self.nb]

    def _gather(self, G, i0, w1, inside):
        out = np.zeros(self.b.tau.size)
        sl = self.b.slot[inside]
        flat = G.reshape(-1)
        k = sl * self.nb + i0[inside]
        out[inside] = flat[k] * (1 - w1[inside]) + flat[k + 1] * w1[inside]
        return out

    def _short_range(self):
        b, r = self.b, self.r
        E = r.E if r._p is None else r.bE / r.qabs                      # δ = |q|·V/(β²E)
        i0, w1, inside = self._bins()
        if "z" in self.kern:
            H = self._deposit(i0, w1, inside, b.q) / self.dt          # λ·Q на корзину [Кл/с]
            V = -self._convolve(H, self.kern["z"]) * self.dt
            Vp = self._gather(V, i0, w1, inside)
            b.delta += Vp / E
            self.last["Vz_mean"] = float(np.mean(Vp))
        for pl, u, p in (("x", b.ux, b.px), ("y", b.uy, b.py)):
            if pl in self.kern:
                D = self._deposit(i0, w1, inside, b.q * u) / self.dt
                K = self._convolve(D, self.kern[pl]) * self.dt
                p += self._gather(K, i0, w1, inside) / E

    # ---------------------------------------------------------------- дальние вейки
    def _long_range(self):
        from scipy.signal import lfilter
        b, r = self.b, self.r
        nbun = b.n_bunches
        for pl, st in self.long.items():
            u = b.ux if pl == "x" else b.uy
            Dm = np.bincount(b.slot, b.q * u, nbun)                    # дипольный момент сгустка, Кл·м^½
            D = np.zeros(r.h)
            D[b.filled] = Dm
            seen = np.zeros(r.h)
            for j in range(st["a"].size):
                d, a = st["d"][j], st["a"][j]
                y, zf = lfilter([d * a], [1.0, -d], D.astype(complex), zi=[d * st["S"][j]])
                Sb = np.concatenate([[st["S"][j]], y[:-1]])            # видит сгусток b (без себя)
                seen += np.real(Sb)
                st["S"][j] = y[-1]
            kick = seen[b.filled] / (r.E if r._p is None else r.bE / r.qabs)
            if pl == "x":
                b.px += kick[b.slot]
            else:
                b.py += kick[b.slot]

    # ---------------------------------------------------------------- обратная связь
    def _feedback(self):
        b, r = self.b, self.r
        c = b.centroids()
        for i, f in enumerate(self.fb):
            if f.plane == "x":
                beta, uc = r.betax, c[0]
            else:
                beta, uc = r.betay, c[2]
            x = math.sqrt(beta) * uc
            if f.noise:
                x = x + f.noise * self._fbrng[i].standard_normal(x.size)
            H = self._fbhist[i]
            H[1:] = H[:-1]
            H[0] = x
            taps = np.asarray(f.taps)
            y = taps @ H[f.delay:f.delay + taps.size]
            kick = np.clip(-f.gain * y, -f.max_kick, f.max_kick)       # Δx', рад
            dp = math.sqrt(beta) * kick
            if f.plane == "x":
                b.px += dp[b.slot]
            else:
                b.py += dp[b.slot]
            self.last[f"fb_{f.plane}_rms_kick"] = float(np.sqrt(np.mean(kick ** 2)))

    # ---------------------------------------------------------------- оборот
    def step(self):
        b, r = self.b, self.r
        if self.longitudinal and r.rf:
            if r._p is None:
                b.delta += (r.voltage(b.tau) - r.U0) / r.E
            else:
                b.delta += (r.qabs * r.voltage(b.tau) - r.U0) / r.bE
        if self.short:
            self._short_range()
        if self.long:
            self._long_range()
        if self.fb:
            self._feedback()
        for f in self.kicks:
            f(self)
        n = b.tau.size
        if self.radiation:
            for (u, p, tau_, eps) in (((b.ux, b.px, r.tau_x, r.eps_x), (b.uy, b.py, r.tau_y, r.eps_y))
                                      if self.transverse else ()):
                if tau_:
                    lam = math.exp(-r.T0 / tau_)
                    u *= lam; p *= lam
                    if self.quantum and eps > 0:
                        s = math.sqrt(eps * (1 - lam * lam))
                        u += s * self.rng.standard_normal(n); p += s * self.rng.standard_normal(n)
            if r.tau_z:
                b.delta -= 2 * r.T0 / r.tau_z * b.delta
                if self.quantum and r.sigma_delta:
                    b.delta += 2 * r.sigma_delta * math.sqrt(r.T0 / r.tau_z) * self.rng.standard_normal(n)
        d = b.delta
        if self.transverse:
            self._rotate(d)
        if self.longitudinal:
            b.tau += r.T0 * (r.eta * d + r.eta1 * d * d)
        self.turn += 1

    def _rotate(self, d):
        b, r = self.b, self.r
        Jx = 0.5 * (b.ux ** 2 + b.px ** 2)
        Jy = 0.5 * (b.uy ** 2 + b.py ** 2)
        for (u, p, nu, xi, a1, a2, J1, J2) in ((b.ux, b.px, r.nux, r.xi_x, r.axx, r.axy, Jx, Jy),
                                               (b.uy, b.py, r.nuy, r.xi_y, r.ayy, r.axy, Jy, Jx)):
            q = nu + a1 * J1 + a2 * J2
            fac = 1.0
            for k, x in enumerate(xi, start=1):
                fac *= k
                q = q + x * d ** k / fac
            ph = 2 * math.pi * q
            c, s = np.cos(ph), np.sin(ph)
            u_new = c * u + s * p
            p_new = -s * u + c * p
            u[:] = u_new; p[:] = p_new


# ============================================================================== утилиты
def uniform_fill(h, I0, T0, n=None, start=0):
    """n равноотстоящих сгустков (по умолчанию все h корзин), суммарный ток I0 [А]."""
    n = n or h
    if h % n:
        raise ValueError("n должно делить h")
    fill = np.zeros(h)
    fill[(start + np.arange(n) * (h // n)) % h] = I0 * T0 / n     # по кругу: ровно n сгустков при любом start
    return fill


def train_fill(h, I0, T0, n_filled, start=0):
    if not 0 < n_filled <= h:
        raise ValueError("train_fill: нужно 0 < n_filled ≤ h")
    fill = np.zeros(h)
    fill[(start + np.arange(n_filled)) % h] = I0 * T0 / n_filled   # цуг по кругу (как beamloading.train_fill)
    return fill


def growth_fit(t, a, frac=(0.3, 1.0)):
    """Скорость роста [1/ед. t] по наклону ln|a| на части записи (frac — доли от начала до конца)."""
    t = np.asarray(t, float); a = np.abs(np.asarray(a, float))
    i0, i1 = int(frac[0] * len(t)), int(frac[1] * len(t))
    m = a[i0:i1] > 0
    p = np.polyfit(t[i0:i1][m], np.log(a[i0:i1][m]), 1)
    return float(p[0])


def mode_amplitudes(u, p, M, nu):
    """Амплитуды многосгустковых мод μ по центроидам (u, p — массивы длины M равноотстоящих сгустков). Мода μ на
    сосредоточенной карте: z_b = u_b − i·p_b ∝ e^{2πi(μ + ν)b/M} (обход на следующий оборот добавляет 2πν), поэтому
    сначала снимаем e^{2πiνb/M}: |Σ_b z_b·e^{−2πiνb/M}·e^{−2πiμb/M}|/M."""
    b = np.arange(M)
    z = (np.asarray(u) - 1j * np.asarray(p)) * np.exp(-2j * math.pi * nu * b / M)
    return np.abs(np.fft.fft(z)) / M
