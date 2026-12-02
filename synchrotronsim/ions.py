# -*- coding: utf-8 -*-
"""Ионы остаточного газа: быстрая ионная неустойчивость (FBII), weak-strong (инструмент 15 обзора).

Схема — как у кодов L. Wang (SLAC), CETASim (DESY) и модуля SOLEIL: сгусток — жёсткий гаусс с центроидом,
ионы — макрочастицы, рождаемые на каждом пролёте сгустка в сосредоточенных точках взаимодействия; поле гаусса —
Бассетти–Эрскин (таблица по scipy.special.wofz, вне ±10σ — точечный заряд). Внутренний цикл по пролётам — C++
(src/ions.h, _engine.IonPoint); IonPointPy — эталон с той же арифметикой и тем же генератором (splitmix64 + Бокс–Мюллер).

ФИЗИКА (единицы СИ):
  сечение ионизации — формула Рике–Препейхала σ = 4π(ħ/mc)²·[M²(ln(β²γ²) − β²) + C]/β² (коэффициенты M², C по сортам
    газа — как у кодов моделирования ионов; проверка: CO при 7 ГэВ ≈ 1,9 Мб — сниппет SuperB, обзор);
  ионов на метр за пролёт сгустка: λ = σ·n_газа·N_e, n = P/(kT) (1 нТорр = 1,333·10⁻⁷ Па, T = 300 К);
  удар по иону: Δv = −2N_e·r_p·c/A·F(x − x_b), по центроиду сгустка: Δx' = (2r_e/γ)·Σw·F(x_i − x_b);
  критическая масса (линейная оценка, Calvey IPAC'21): A_c = N_e·r_p·S_b/(2σ_{x,y}(σx + σy)) (Q = 1);
  частота ионов: ω_i,y = c·√(4N_e·r_p/(3A·S_b·σy(σx + σy)));
  рост по линейной теории Раубенгеймера–Циммермана (огибающая e^{√(t/τ_c)} у хвоста цуга):
    1/τ_c = 4·d·σ_i·β·N_e^{3/2}·n_b²·r_e·√(r_p·S_b)·c / (3√3·γ·σy^{3/2}(σx + σy)^{3/2}·√A),  d — плотность газа.

ЗНАК ПУЧКА. Ионы (положительные) захватываются только ОТРИЦАТЕЛЬНЫМ пучком (e⁻, антипротоны, μ⁻, H⁻): его поле
притягивает их к оси. Положительный пучок (e⁺, протоны, ионы) ионы выталкивает — FBII нет, а его аналог —
электронное облако (e-cloud: вторичная эмиссия, умножение на стенках) — другая физика, здесь не моделируется:
IonRing на положительном пучке — ValueError. Отрицательный не-электрон (LumpedRing.particle): удар по иону
∝ N·|q|/β пучка (импульс поля сгустка, пролетающего со скоростью βc), рождение ионов ∝ N·q² (сечение — по β, γ своей
частицы), удар по сгустку 2·r_e·(m_e/m)·|q|/(γβ²) — передаются в ядро IonPoint как эффективные N_e, скорости
рождения и γ (ядро src/ions.h не меняется; электрон — бит в бит прежний).
"""
from __future__ import annotations

import math
from typing import Dict, Optional, Sequence

import numpy as np

C_LIGHT = 299792458.0
R_E = 2.8179403262e-15
R_P = R_E * (0.51099895069 / 938.27208816)       # r_e·m_e/m_p — ровно как в src/ions.h
K_B = 1.380649e-23
TORR = 133.322368
HBAR_MC = 3.8615926796e-13               # ħ/(m_e·c), м
ME_EV = 0.51099895069e6

# сорт газа: (масса, а.е.м.; M²; C) — Рике–Препейхал
GASES = {"H2": (2.016, 0.695, 8.115), "CH4": (16.04, 4.23, 41.85), "H2O": (18.02, 3.24, 32.26),
         "CO": (28.01, 3.70, 35.1), "N2": (28.01, 3.74, 34.84), "CO2": (44.01, 5.75, 55.92)}
# составы (доли давления): чистый CO — пессимистично; «APS-U» — модель APS-U/PETRA IV; «MAX IV» — кольцо с NEG
MIXES = {"CO": {"CO": 1.0}, "APS-U": {"H2": 0.43, "CH4": 0.08, "CO": 0.36, "CO2": 0.13},
         "MAX IV": {"H2": 0.96, "CH4": 0.01, "CO": 0.01, "CO2": 0.02}}


def cross_section(gas, gamma):
    """Сечение ионизации [м²] для электрона с γ (Рике–Препейхал)."""
    _, M2, Cc = GASES[gas]
    b2 = 1.0 - 1.0 / gamma ** 2
    return 4 * math.pi * HBAR_MC ** 2 * (M2 * (math.log(b2 * gamma * gamma) - b2) + Cc) / b2


def gas_density(P_ntorr, T=300.0):
    """Плотность молекул [1/м³] при давлении P [нТорр]."""
    return P_ntorr * 1e-9 * TORR / (K_B * T)


def ion_rates(mix: Dict[str, float], P_ntorr, gamma, T=300.0):
    """По сортам: (A, ионов на метр на электрон за пролёт σ·n)."""
    n = gas_density(P_ntorr, T)
    return [(GASES[g][0], cross_section(g, gamma) * n * f) for g, f in mix.items() if f > 0]


def critical_mass(Ne, Sb, sx, sy):
    """(A_c по x, по y): ионы тяжелее захватываются (линейная оценка)."""
    return Ne * R_P * Sb / (2 * sx * (sx + sy)), Ne * R_P * Sb / (2 * sy * (sx + sy))


def ion_frequency(Ne, Sb, sx, sy, A):
    """(f_x, f_y) [Гц] линейных колебаний иона в цуге."""
    fy = C_LIGHT * math.sqrt(4 * Ne * R_P / (3 * A * Sb * sy * (sx + sy))) / (2 * math.pi)
    fx = C_LIGHT * math.sqrt(4 * Ne * R_P / (3 * A * Sb * sx * (sx + sy))) / (2 * math.pi)
    return fx, fy


def rz_tau_c(Ne, n_b, Sb, sx, sy, beta, A, sigma_i, d_gas, gamma):
    """τ_c линейной теории Раубенгеймера–Циммермана [с] (огибающая e^{√(t/τ_c)})."""
    inv = (4 * d_gas * sigma_i * beta * Ne ** 1.5 * n_b ** 2 * R_E * math.sqrt(R_P * Sb) * C_LIGHT
           / (3 * math.sqrt(3) * gamma * sy ** 1.5 * (sx + sy) ** 1.5 * math.sqrt(A)))
    return 1.0 / inv


# ============================================================================== поле гаусса
def be_field(dx, dy, sx, sy):
    """Поле единичного 2D-гаусса F = (2πε0/λ)·E [1/м] (→ r/|r|² вдали): Бассетти–Эрскин (σx ≠ σy) или круглый."""
    from scipy.special import wofz
    dx = np.asarray(dx, float); dy = np.asarray(dy, float)
    ax, ay = np.abs(dx), np.abs(dy)
    if abs(sx - sy) < 1e-6 * max(sx, sy):
        r2 = dx * dx + dy * dy
        with np.errstate(invalid="ignore", divide="ignore"):
            f = np.where(r2 > 0, (1 - np.exp(-r2 / (2 * sx * sx))) / r2, 1 / (2 * sx * sx))
        return dx * f, dy * f
    swap = sy > sx
    if swap:
        sx, sy, ax, ay = sy, sx, ay, ax
    S = math.sqrt(2 * (sx * sx - sy * sy))
    z1 = (ax + 1j * ay) / S
    z2 = (ax * sy / sx + 1j * ay * sx / sy) / S
    w = wofz(z1) - np.exp(-ax * ax / (2 * sx * sx) - ay * ay / (2 * sy * sy)) * wofz(z2)
    pre = math.sqrt(math.pi) / S
    Fy = pre * np.real(w)
    Fx = pre * np.imag(w)
    if swap:
        Fx, Fy = Fy, Fx
    return np.sign(dx) * Fx, np.sign(dy) * Fy


def be_table(sx, sy, nmax=10.0, h=0.05):
    """Таблица G = σx·F(σx·ξ, σy·η) с шагом h (в σ своей оси) на |x|, |y| ≤ nmax·max(σx, σy) — вне её гаусс
    неотличим от точечного заряда (поле вне таблицы — r/|r|²). Для src/ions.h: (Gx, Gy, nx, ny, h, h)."""
    sm = max(sx, sy)
    nx = int(round(nmax * sm / sx / h)) + 2
    ny = int(round(nmax * sm / sy / h)) + 2
    X, Y = np.meshgrid(np.arange(nx) * h * sx, np.arange(ny) * h * sy, indexing="ij")
    Fx, Fy = be_field(X, Y, sx, sy)
    return (Fx * sx).ravel(), (Fy * sx).ravel(), nx, ny, h, h


# ============================================================================== эталон точки взаимодействия
class _Rng:
    """splitmix64 + Бокс–Мюллер — как ions::Rng."""
    M64 = (1 << 64) - 1

    def __init__(self, seed=1):
        self.s = seed & self.M64
        self.have = False
        self.spare = 0.0

    def next(self):
        self.s = (self.s + 0x9e3779b97f4a7c15) & self.M64
        z = self.s
        z = ((z ^ (z >> 30)) * 0xbf58476d1ce4e5b9) & self.M64
        z = ((z ^ (z >> 27)) * 0x94d049bb133111eb) & self.M64
        return z ^ (z >> 31)

    def uniform(self):
        return ((self.next() >> 11) + 0.5) * (1.0 / 9007199254740992.0)

    def gauss(self):
        if self.have:
            self.have = False
            return self.spare
        u1, u2 = self.uniform(), self.uniform()
        r = math.sqrt(-2.0 * math.log(u1)); t = 6.283185307179586 * u2
        self.spare = r * math.sin(t); self.have = True
        return r * math.cos(t)


class IonPointPy:
    """Эталон ions::IonPoint (тот же порядок операций)."""

    def __init__(self):
        self.sx = self.sy = 1e-5
        self.L = 1.0
        self.gamma = 1.0
        self.A, self.rate = [], []
        self.n_macro = 10
        self.clear_x = self.clear_y = 1e-3
        self.nx = self.ny = 0
        self.hx = self.hy = 0.1
        self.Gx = self.Gy = None
        self.x, self.y, self.vx, self.vy, self.w, self.sp = [], [], [], [], [], []
        self.t_last = 0.0
        self.started = False
        self.rng = _Rng(1)

    def seed(self, s):
        self.rng = _Rng(s)

    def set_table(self, Gx, Gy, nx, ny, hx, hy):
        self.Gx, self.Gy = np.asarray(Gx, float), np.asarray(Gy, float)
        self.nx, self.ny, self.hx, self.hy = nx, ny, hx, hy

    def field(self, dx, dy):
        ax, ay = abs(dx) / self.sx, abs(dy) / self.sy
        xi, et = ax / self.hx, ay / self.hy
        if xi >= self.nx - 1 or et >= self.ny - 1:              # мультипольный ряд гаусса (как src/ions.h)
            z = complex(dx, dy)
            iz = 1.0 / z
            iz2 = iz * iz
            term = s = iz
            D = self.sx * self.sx - self.sy * self.sy
            for k in range(1, 6):
                term *= D * (2 * k - 1) * iz2
                s += term
            return s.real, -s.imag
        i, j = int(xi), int(et)
        a, b = xi - i, et - j
        G = lambda T, ii, jj: T[ii * self.ny + jj]
        gx = ((1 - a) * (1 - b) * G(self.Gx, i, j) + a * (1 - b) * G(self.Gx, i + 1, j) + (1 - a) * b * G(self.Gx, i, j + 1)
              + a * b * G(self.Gx, i + 1, j + 1))
        gy = ((1 - a) * (1 - b) * G(self.Gy, i, j) + a * (1 - b) * G(self.Gy, i + 1, j) + (1 - a) * b * G(self.Gy, i, j + 1)
              + a * b * G(self.Gy, i + 1, j + 1))
        return (-gx if dx < 0 else gx) / self.sx, (-gy if dy < 0 else gy) / self.sx

    def pass_bunches(self, t, Ne, xb, yb):
        M = len(t)
        dxp, dyp = np.zeros(M), np.zeros(M)
        ke = 2.0 * R_E / self.gamma
        for b in range(M):
            if Ne[b] <= 0:
                continue
            dt = t[b] - self.t_last if self.started else 0.0
            self.started = True
            self.t_last = t[b]
            ki = 2.0 * Ne[b] * R_P * C_LIGHT
            sxs = sys_ = 0.0
            for k in range(len(self.x)):
                self.x[k] += self.vx[k] * dt; self.y[k] += self.vy[k] * dt
                fx, fy = self.field(self.x[k] - xb[b], self.y[k] - yb[b])
                kA = ki / self.A[self.sp[k]]
                self.vx[k] -= kA * fx; self.vy[k] -= kA * fy
                sxs += self.w[k] * fx; sys_ += self.w[k] * fy
            dxp[b] += ke * sxs
            dyp[b] += ke * sys_
            for s in range(len(self.A)):
                if self.rate[s] <= 0:
                    continue
                wt = self.rate[s] * self.L * Ne[b] / self.n_macro
                for m in range(self.n_macro):
                    self.x.append(xb[b] + self.sx * self.rng.gauss())
                    self.y.append(yb[b] + self.sy * self.rng.gauss())
                    self.vx.append(0.0); self.vy.append(0.0); self.w.append(wt); self.sp.append(s)
            keep = [k for k in range(len(self.x)) if not (abs(self.x[k]) > self.clear_x or abs(self.y[k]) > self.clear_y)]
            for arr in ("x", "y", "vx", "vy", "w", "sp"):
                v = getattr(self, arr)
                setattr(self, arr, [v[k] for k in keep])
        return dxp, dyp

    def state(self):
        return np.array([self.x, self.y, self.vx, self.vy, self.w, self.sp], float).T.reshape(-1, 6)

    def total_ions(self):
        return float(sum(self.w))

    def add_ion(self, x, y, vx, vy, w, sp):
        self.x.append(x); self.y.append(y); self.vx.append(vx); self.vy.append(vy); self.w.append(w)
        self.sp.append(int(sp))

    def clear(self):
        self.x, self.y, self.vx, self.vy, self.w, self.sp = [], [], [], [], [], []
        self.started = False


def make_point(sx, sy, L, gamma, rates, n_macro=10, clear_nsig=10.0, seed=1, backend="cpp", table_h=0.05):
    """Точка взаимодействия: rates — [(A, σ·n)]; очистка за clear_nsig·σ от оси."""
    if backend == "cpp":
        from . import _engine
        p = _engine.IonPoint()
    else:
        p = IonPointPy()
    p.sx, p.sy, p.L, p.gamma = float(sx), float(sy), float(L), float(gamma)
    p.A = [float(a) for a, _ in rates]
    p.rate = [float(r) for _, r in rates]
    p.n_macro = int(n_macro)
    p.clear_x, p.clear_y = clear_nsig * sx, clear_nsig * sy
    p.seed(int(seed))
    Gx, Gy, nx, ny, hx, hy = be_table(sx, sy, h=table_h)
    p.set_table(Gx, Gy, nx, ny, hx, hy)
    return p


# ============================================================================== кольцо с ионами
class IonRing:
    """Жёсткие сгустки (центроиды в нормированных координатах), N точек взаимодействия по кольцу.

    ring — collective.LumpedRing (E, T0, h, ν, τ); points — [dict(s, betax, betay, alphax, alphay, psix, psiy,
    etax)] в порядке s (фазы — набег от начала оборота, рад); fill — заряды по h корзинам [Кл]; mix, P_ntorr — газ;
    eps — (εx, εy) пучка (размеры σ² = εβ + (ησδ)²); feedback — список collective.BunchFeedback в точке 0;
    radiation — затухание центроидов (без квантового шума — сгусток жёсткий)."""

    def __init__(self, ring, points: Sequence[dict], fill, mix=None, P_ntorr=1.0, eps=None, n_macro=5,
                 clear_nsig=10.0, feedback=(), radiation=True, seed=11, backend="cpp", T=300.0):
        self.r = ring
        from . import particles as _pt
        part = _pt.get(getattr(ring, "particle", None))
        if part.charge > 0:
            raise ValueError(f"IonRing: пучок {part.name} положительный (q = {part.charge:+g}) — ионы остаточного газа он "
                             "выталкивает, быстрой ионной неустойчивости нет; аналог для положительных пучков — "
                             "электронное облако (e-cloud), в этой модели его нет")
        self.particle = part
        self.points = list(points)
        self.fill = np.asarray(fill, float)
        self.buckets = np.flatnonzero(self.fill > 0)
        self.Ne = self.fill[self.buckets] / 1.602176634e-19
        eff = not part.is_electron                           # не-электрон: эффективные N, скорость рождения, γ
        if eff:
            qa = abs(part.charge)
            g_b = ring.E / (part.mass_mev * 1e6)
            b_b = math.sqrt(1.0 - 1.0 / (g_b * g_b))
            self.Ne = self.Ne / qa                           # число частиц (fill — заряд, Кл)
            self.Ne_kick = self.Ne * qa / b_b                # для удара по иону: N·|q|/β
            rate_scale = qa * qa / (qa / b_b)                # рождение ∝ N·q²; ядро умножает на Ne_kick
            gamma_eff = g_b * b_b * b_b * part.mass_mev / (0.51099895069 * qa)   # 2r_e/γ_eff = 2r_e(m_e/m)|q|/(γβ²)
        else:
            self.Ne_kick = self.Ne
        M = self.buckets.size
        self.ux = np.zeros(M); self.px = np.zeros(M); self.uy = np.zeros(M); self.py = np.zeros(M)
        ex, ey = eps if eps is not None else (ring.eps_x, ring.eps_y)
        if not (ex > 0 and ey > 0):                           # LumpedRing.from_ring даёт eps_y = 0 — нужен eps=
            raise ValueError(f"IonRing: эмиттансы пучка должны быть > 0 (εx = {ex}, εy = {ey}) — задайте eps=(εx, εy)")
        self.eps = (ex, ey)
        if eff:
            self.rates = [(A, r * rate_scale) for A, r in ion_rates(mix or MIXES["CO"], P_ntorr, g_b, T)]
            gamma = gamma_eff
        else:
            gamma = ring.E / ME_EV
            self.rates = ion_rates(mix or MIXES["CO"], P_ntorr, gamma, T)
        L = ring.C / len(self.points)
        self.ip = []
        for k, p in enumerate(self.points):
            sx = math.sqrt(ex * p["betax"] + (p.get("etax", 0.0) * ring.sigma_delta) ** 2)
            sy = math.sqrt(ey * p["betay"])
            p["sx"], p["sy"] = sx, sy
            self.ip.append(make_point(sx, sy, L, gamma, self.rates, n_macro, clear_nsig, seed + 7919 * k, backend))
        self.fb = list(feedback)
        self._fbhist = {i: np.zeros((f.delay + len(f.taps), M)) for i, f in enumerate(self.fb)}   # своя у каждой ОС
        self._fbrng = {i: np.random.default_rng(f.seed) for i, f in enumerate(self.fb)}
        self.radiation = radiation
        self.turn = 0
        self.mu_x = 2 * math.pi * ring.nux
        self.mu_y = 2 * math.pi * ring.nuy

    @staticmethod
    def _rot(u, p, mu):
        c, s = math.cos(mu), math.sin(mu)
        return c * u + s * p, -s * u + c * p

    def step(self):
        r = self.r
        Trf = r.T0 / r.h
        for j, (P, ip) in enumerate(zip(self.points, self.ip)):
            t = self.turn * r.T0 + P["s"] / (C_LIGHT if self.particle.is_electron else C_LIGHT * r.beta) \
                + self.buckets * Trf
            bx, by = math.sqrt(P["betax"]), math.sqrt(P["betay"])
            dxp, dyp = ip.pass_bunches(t, self.Ne_kick, bx * self.ux, by * self.uy)
            self.px += bx * np.asarray(dxp)
            self.py += by * np.asarray(dyp)
            nxt = self.points[j + 1] if j + 1 < len(self.points) else None
            dmx = (nxt["psix"] if nxt else self.mu_x + self.points[0]["psix"]) - P["psix"]
            dmy = (nxt["psiy"] if nxt else self.mu_y + self.points[0]["psiy"]) - P["psiy"]
            self.ux, self.px = self._rot(self.ux, self.px, dmx)
            self.uy, self.py = self._rot(self.uy, self.py, dmy)
        # раз в оборот, в точке 0: ОС и затухание
        for i, f in enumerate(self.fb):
            beta = self.points[0]["betay" if f.plane == "y" else "betax"]
            u = self.uy if f.plane == "y" else self.ux
            x = math.sqrt(beta) * u
            if f.noise:
                x = x + f.noise * self._fbrng[i].standard_normal(x.size)
            H = self._fbhist[i]
            H[1:] = H[:-1]; H[0] = x
            taps = np.asarray(f.taps)
            kick = np.clip(-f.gain * (taps @ H[f.delay:f.delay + taps.size]), -f.max_kick, f.max_kick)
            if f.plane == "y":
                self.py += math.sqrt(beta) * kick
            else:
                self.px += math.sqrt(beta) * kick
        if self.radiation:
            for (u, p, tau) in ((self.ux, self.px, r.tau_x), (self.uy, self.py, r.tau_y)):
                if tau:
                    lam = math.exp(-r.T0 / tau)
                    u *= lam; p *= lam
        self.turn += 1

    def amplitudes(self):
        """√J сгустков в единицах √ε (по x и y)."""
        return (np.sqrt((self.ux ** 2 + self.px ** 2) / self.eps[0]), np.sqrt((self.uy ** 2 + self.py ** 2) / self.eps[1]))

    def ions_total(self):
        return float(sum(ip.total_ions() for ip in self.ip))
