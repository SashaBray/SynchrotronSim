# -*- coding: utf-8 -*-
"""Нагрузка пучком: фазоры резонаторов, генератор и контуры LLRF, схемы заполнения, многосгустковый продольный
трекинг (инструмент 12 обзора).

СОГЛАШЕНИЯ — как в synchrotronsim.dualrf и ядре: τ — запаздывание частицы относительно опорных часов ВЧ [с]
(позже — больше), в своей корзине b (момент прихода b·T_RF + τ); идеальная ВЧ V1·sin(φ1 + ω·τ), ω = 2π·f_RF;
за оборот δ ← δ + (V − U0)/E (− затухание + квантовый шум), τ ← τ + η·T0·δ.

РЕЗОНАТОР (кратность n, f_r = n·f_RF + Δf, шунт R — «схемный», P = V²/(2R), собственная Q0, связь β; нагруженные
R_L = R/(1+β), Q_L = Q0/(1+β), τ_f = 2Q_L/ω_r, k = ω_r·R_L/(2Q_L) = R_L/τ_f). Напряжение — фазор во вращающейся
рамке n·ω: V(t) = Re[Ṽ·e^{i·n·ω·t}]; частица корзины b с запаздыванием τ видит Re[Ṽ·e^{i·n·ω·τ}]. Огибающая:
    dṼ/dt = a·Ṽ + k·Ĩ_g − 2k·Σ q_j·e^{−i·n·ω·τ_j}·δ(t − t_j),   a = −1/τ_f + i(ω_r − n·ω).
Скачок от заряда q — −2kq·e^{−inωτ} (звон −2kq·e^{−Δt/τ_f}·cos ω_rΔt, как dualrf.v_passive); сам заряд видит
половину своего скачка, частицы того же сгустка позади — весь (точечные пролёты, затухание внутри сгустка ≪ 1).
Генератор — источник тока Ĩ_g (постоянен на обороте; меняет его LLRF): прямая мощность P_f = R|Ĩ_g|²/(8β).
Без пучка в установившемся режиме Ṽ = Z·Ĩ_g, Z = R_L/(1 − iτ_f(ω_r − nω)); пучок в среднем — ток Ĩ_b = −2I0·e^{−inωτ_s}.

ЗА ОБОРОТ (h корзин, позиции частиц фиксированы — сдвигает их только дрейф): Ṽ перед корзиной b
    Ṽ_b = d^b·Ṽ_0 + Σ_{m<b} d^{b−m}·K_m + G·(1 − d^b)/(1 − d),   d = e^{a·T_RF},  G = (d − 1)/a·k·Ĩ_g,
K_m — сумма скачков сгустка корзины m. Векторно — кумулятивной суммой (нужно T0/τ_f ≲ 600).

ПРЯМАЯ ВЧ-ОС (LLRF.direct = G, идеальная, без задержки): Ĩ_g += G·(Ṽ_set − Ṽ)/R_L непрерывно ⇒ a → −(1+G)/τ_f + iΔω,
пучок видит Z/(1 + G·Z/R_L) (R и полоса делятся на 1+G); упреждение и компенсация пучка не меняются. Реальная
задержка петли (~1 мкс) ограничивает G — здесь не моделируется.
LLRF (активный резонатор): измерение — средний за оборот фазор; I/Q ПИ-регулятор
    Ĩ_g = Ĩ_ff + (k_p·e + k_i·Σe)/R_L,  e = Ṽ_set − Ṽ_изм,  Ĩ_ff = Ṽ_set·(1 − iτ_fΔω)/R_L (упреждение без пучка);
задержка — delay оборотов; тюнер Δω ← Δω − g_t·arg(Ṽ_изм/Ĩ_g) (генератор видит действительную нагрузку).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np

# ЧАСТИЦА (MultiBunch(particle=…); None — электрон, прежняя арифметика): γ = E/m, T0 = C/(β·c), удар |q|·V,
# δ = ΔE/(β²E); η со знаком (ниже перехода — устойчивая фаза на подъёме синуса, Робинсон меняет знак сам).

C_LIGHT = 299792458.0
ME_EV = 0.51099895069e6


@dataclass
class Cavity:
    """Резонатор основной или гармонической ВЧ (или их группа с суммарным R): см. модуль-docstring."""
    n: int = 1
    R: float = 1e6                 # шунт (схемный), Ом — собственный, при Q0
    Q0: float = 3e4
    beta: float = 0.0              # связь с внешней нагрузкой/генератором
    detune_hz: float = 0.0         # f_r − n·f_RF
    active: bool = False           # есть генератор (и LLRF)
    name: str = ""

    @property
    def R_L(self):
        return self.R / (1.0 + self.beta)

    @property
    def Q_L(self):
        return self.Q0 / (1.0 + self.beta)


@dataclass
class LLRF:
    """Контур амплитуды/фазы (I/Q, ПИ) и тюнер. setpoint — фазор Ṽ_set [В] (V·sin(φ + nωτ) → −i·V·e^{iφ})."""
    setpoint: complex
    kp: float = 0.0                # безразмерные: ΔĨ_g·R_L / ΔṼ
    ki: float = 0.05
    delay: int = 1                 # оборотов от измерения до действия (≥ 1)
    tuner_gain: float = 0.0        # рад/с расстройки на радиан рассогласования фаз Ṽ и Ĩ_g за оборот
    feedforward: bool = True
    direct: float = 0.0            # прямая ВЧ-обратная связь (идеальная, без задержки): Ĩ_g += G·(Ṽ_set − Ṽ)/R_L


def phasor(V, phi):
    """Фазор напряжения V·sin(φ + nωτ): Re[Ṽ·e^{inωτ}] = V·sin(φ + nωτ)  ⇒  Ṽ = −i·V·e^{iφ}."""
    return -1j * V * np.exp(1j * phi)


# ---------------------------------------------------------------- заполнения
def uniform_fill(h, I0, T0):
    """Заряды по корзинам [Кл]: все h корзин, ток I0."""
    return np.full(int(h), I0 * T0 / h)


def train_fill(h, I0, T0, n_filled, start=0, n_trains=1):
    """n_trains равных цугов (заполнено n_filled корзин всего) с равными промежутками; ток I0."""
    h = int(h)
    q = np.zeros(h)
    per = n_filled // n_trains
    for t in range(n_trains):
        s = start + t * (h // n_trains)
        q[(s + np.arange(per)) % h] = 1.0
    return q * I0 * T0 / q.sum()


class MultiBunch:
    """Многосгустковый продольный трекинг с резонаторами-фазорами, генераторами и LLRF.

    E_ev, U0_ev, alphac, C [м], h; fill — заряды по h корзинам [Кл]; cavities — список Cavity; llrf — {индекс
    активного резонатора: LLRF}; ideal — dict(V, phi) идеальной (без нагрузки) основной ВЧ или None; n_macro —
    макрочастиц на сгусток (1 — центроиды); sigma_delta, tau_delta — равновесный разброс и время затухания (None —
    без излучения: только потеря U0); quantum — квантовый шум; sigma_t0 — стартовая длина сгустка [с]."""

    def __init__(self, E_ev, U0_ev, alphac, C, h, fill, cavities, llrf=None, ideal=None, n_macro=1,
                 sigma_delta=None, tau_delta=None, quantum=True, sigma_t0=0.0, seed=1, tau0=None, particle=None):
        self.E, self.U0, self.alphac, self.C, self.h = float(E_ev), float(U0_ev), float(alphac), float(C), int(h)
        from . import particles as _pt
        p = None if particle is None else _pt.get(particle)
        self.particle = None if (p is None or p.is_electron) else p
        if self.particle is None:
            g = self.E / ME_EV
            self.qa, self.bE = 1.0, self.E
        else:
            g = self.E / (self.particle.mass_mev * 1e6)
            self.qa = abs(self.particle.charge)
            self.bE = (1.0 - 1.0 / (g * g)) * self.E                    # β²E
        self.eta = self.alphac - 1.0 / (g * g)
        self.T0 = self.C / C_LIGHT if self.particle is None else self.C / (math.sqrt(1.0 - 1.0 / (g * g)) * C_LIGHT)
        self.Trf = self.T0 / self.h
        self.frf = 1.0 / self.Trf
        self.w = 2 * math.pi * self.frf
        self.cav = [c for c in cavities]
        self.llrf = dict(llrf or {})
        self.ideal = dict(ideal) if ideal else None
        self.sd, self.tau_d, self.quantum = sigma_delta, tau_delta, bool(quantum)
        self.rng = np.random.default_rng(seed)
        self.fill = np.asarray(fill, float).copy()
        if self.fill.size != self.h:
            raise ValueError("fill: нужен заряд на каждую из h корзин")
        self.n_macro = int(n_macro)
        b = np.flatnonzero(self.fill > 0)
        self.bucket = np.repeat(b, self.n_macro)
        self.q = np.repeat(self.fill[b] / self.n_macro, self.n_macro)
        tau0 = np.zeros(self.h) if tau0 is None else np.broadcast_to(np.asarray(tau0, float), (self.h,))
        self.tau = tau0[self.bucket] + (self.rng.normal(0.0, sigma_t0, self.bucket.size) if sigma_t0 else 0.0)
        self.delta = (self.rng.normal(0.0, sigma_delta, self.bucket.size)
                      if (sigma_delta and self.n_macro > 1) else np.zeros(self.bucket.size))
        # состояние резонаторов
        self.V = np.zeros(len(self.cav), complex)           # фазор в начале оборота (перед корзиной 0)
        self.Ig = np.zeros(len(self.cav), complex)
        self.dw = np.array([2 * math.pi * c.detune_hz for c in self.cav])
        self._integ = np.zeros(len(self.cav), complex)
        self._G = np.zeros(len(self.cav))                   # прямая ВЧ-ОС: импеданс для пучка Z/(1 + G·Z/R_L)
        self._Vref = np.zeros(len(self.cav), complex)
        for i, ctl in self.llrf.items():
            self._G[i], self._Vref[i] = float(ctl.direct), ctl.setpoint
        self._queue = {i: [] for i in self.llrf}
        self.turn = 0
        for c in self.cav:
            if self.T0 * (2 * math.pi * c.n * self.frf) / (2 * c.Q_L) > 600:
                raise ValueError(f"резонатор {c.name}: T0/τ_f > 600 — векторная рекуррентность переполнится")

    # ---- константы резонатора
    def _consts(self, i):
        c = self.cav[i]
        wr = c.n * self.w + self.dw[i]
        tf = 2 * c.Q_L / wr
        k = c.R_L / tf
        a = -(1.0 + self._G[i]) / tf + 1j * self.dw[i]
        return wr, tf, k, a

    def impedance(self, i, w):
        """Импеданс, видимый пучком (с прямой ВЧ-ОС — Z/(1 + G·Z/R_L))."""
        c = self.cav[i]
        wr = c.n * self.w + self.dw[i]
        Z = c.R_L / (1.0 + 1j * c.Q_L * (w / wr - wr / w))
        return Z / (1.0 + self._G[i] * Z / c.R_L) if self._G[i] else Z

    def feedforward(self, i, V_set):
        _, tf, _, _ = self._consts(i)
        return V_set * (1.0 - 1j * tf * self.dw[i]) / self.cav[i].R_L

    def compensate(self, i, V_set, I0, tau_s=0.0, set_detune=True):
        """Стационарная компенсация нагрузки (равномерное приближение): Ĩ_g = Ṽ(1 − iτ_fΔω)/R_L − Ĩ_b, Ĩ_b =
        −2I0·e^{−inωτ_s}; с set_detune — Δω, при которой генератор видит действительную нагрузку."""
        c = self.cav[i]
        Ib = -2.0 * I0 * np.exp(-1j * c.n * self.w * tau_s)
        if set_detune:
            _, tf, _, _ = self._consts(i)
            self.dw[i] = -c.R_L * float(np.imag(Ib / V_set)) / tf
        Ig = self.feedforward(i, V_set) - Ib
        self.Ig[i] = Ig
        self.V[i] = V_set
        ctl = self.llrf.get(i)
        if ctl is not None and ctl.ki:                       # безударно: интегратор LLRF уже держит компенсацию
            ff = self.feedforward(i, ctl.setpoint) if ctl.feedforward else 0.0
            self._integ[i] = (Ig - ff) * c.R_L / ctl.ki
        return Ig, self.dw[i] / (2 * math.pi)

    # ---- один оборот
    def _cavity_turn(self, i, tau, q, bucket, order=None, first=None):
        """Фазоры резонатора i за оборот: (Ṽ перед корзинами [h+1], видимое частицами [n], средний фазор)."""
        c = self.cav[i]
        _, tf, k, a = self._consts(i)
        e = np.exp(-1j * c.n * self.w * tau)
        ck = -2.0 * k * q * e
        K = (np.bincount(bucket, ck.real, minlength=self.h) + 1j * np.bincount(bucket, ck.imag, minlength=self.h))
        P = np.exp(a * self.Trf * np.arange(self.h + 1))
        d = P[1]
        S = np.concatenate([[0.0], np.cumsum(K / P[:self.h])])
        G = (d - 1.0) / a * k * (self.Ig[i] + self._G[i] * self._Vref[i] / c.R_L) if c.active else 0.0
        Vb = P * (self.V[i] + S) + (G * (1.0 - P) / (1.0 - d) if c.active else 0.0)
        if order is None:                                    # один макрочастица на сгусток: половина своего скачка
            own = 0.5 * ck
        else:
            cs = np.cumsum(ck[order])
            start = (cs - ck[order])[first]                  # сумма до начала каждого сгустка
            own_s = cs - 0.5 * ck[order] - np.repeat(start, np.diff(np.append(first, order.size)))
            own = np.empty_like(own_s); own[order] = own_s
        seen = np.real((Vb[bucket] + own) * np.conj(e))
        vmean = np.mean(Vb[:self.h] + 0.5 * K)
        return Vb, seen, vmean, K

    def step(self):
        """Один оборот: напряжения всех резонаторов (по позициям), удар по энергии, дрейф, LLRF/тюнер."""
        tau, q, bucket = self.tau, self.q, self.bucket
        order = first = None
        if self.n_macro > 1:                                 # порядок внутри сгустков: ключ корзина·T_RF + τ (|τ| ≪ T_RF/2)
            order = np.argsort(bucket * self.Trf + tau)
            cnt = np.bincount(bucket, minlength=self.h)
            cnt = cnt[cnt > 0]
            first = np.concatenate([[0], np.cumsum(cnt)[:-1]])
        V = np.zeros(tau.size)
        out = []
        for i in range(len(self.cav)):
            Vb, seen, vm, K = self._cavity_turn(i, tau, q, bucket, order, first)
            V += seen
            out.append((Vb, seen, vm))
            self.V[i] = Vb[-1]
        if self.ideal:
            V += self.ideal["V"] * np.sin(self.ideal["phi"] + self.w * tau)
        d = self.delta + ((V - self.U0) / self.E if self.particle is None else (self.qa * V - self.U0) / self.bE)
        if self.tau_d:
            d -= 2 * self.T0 / self.tau_d * self.delta
            if self.quantum and self.sd:
                d += 2 * self.sd * math.sqrt(self.T0 / self.tau_d) * self.rng.standard_normal(d.size)
        self.delta = d
        self.tau = tau + self.eta * self.T0 * d
        # LLRF и тюнер — по измерению этого оборота, действие через delay оборотов
        for i, ctl in self.llrf.items():
            vm = out[i][2]
            self._queue[i].append(vm)
            if len(self._queue[i]) >= ctl.delay:
                meas = self._queue[i].pop(0)
                e = ctl.setpoint - meas
                self._integ[i] += e
                if ctl.kp or ctl.ki:                         # без медленного ПИ ток генератора держится (как поставлен)
                    ff = self.feedforward(i, ctl.setpoint) if ctl.feedforward else 0.0
                    self.Ig[i] = ff + (ctl.kp * e + ctl.ki * self._integ[i]) / self.cav[i].R_L
                if ctl.tuner_gain:
                    self.dw[i] -= ctl.tuner_gain * float(np.angle(meas / self.Ig[i]))
        self.turn += 1
        self._last = out
        self._lastV = V
        return out

    # ---- наблюдаемые
    def bunches(self):
        """Центроиды и длины по заполненным корзинам: (корзины, ⟨τ⟩, ⟨δ⟩, σ_τ)."""
        b = self.bucket
        n = np.bincount(b, minlength=self.h)
        m = n > 0
        st = np.bincount(b, self.tau, self.h)[m] / n[m]
        sd = np.bincount(b, self.delta, self.h)[m] / n[m]
        s2 = np.bincount(b, self.tau ** 2, self.h)[m] / n[m] - st ** 2
        return np.flatnonzero(m), st, sd, np.sqrt(np.maximum(s2, 0.0))

    def powers(self, i):
        """Мощности активного резонатора i за последний оборот, Вт: прямая, стенки, пучку, отражённая."""
        c = self.cav[i]
        Vb, seen, vm = self._last[i]
        Pf = c.R * abs(self.Ig[i]) ** 2 / (8 * c.beta) if c.beta > 0 else float("nan")
        Pc = abs(vm) ** 2 / (2 * c.R)
        Pb = float(np.sum(self.q * seen)) / self.T0
        return dict(forward=Pf, wall=Pc, beam=Pb, reflected=Pf - Pc - Pb)

    def kill(self, buckets):
        """Убрать сгустки корзин (swap-out / потеря)."""
        keep = ~np.isin(self.bucket, np.atleast_1d(buckets))
        self.bucket, self.q, self.tau, self.delta = self.bucket[keep], self.q[keep], self.tau[keep], self.delta[keep]
        self.fill[np.atleast_1d(buckets)] = 0.0

    def inject(self, bucket, charge, tau=0.0, sigma_t=0.0, sigma_delta=0.0):
        """Добавить сгусток в корзину (впрыск при swap-out)."""
        n = self.n_macro
        self.bucket = np.concatenate([self.bucket, np.full(n, int(bucket))])
        self.q = np.concatenate([self.q, np.full(n, charge / n)])
        self.tau = np.concatenate([self.tau, tau + (self.rng.normal(0, sigma_t, n) if sigma_t else np.zeros(n))])
        self.delta = np.concatenate([self.delta, self.rng.normal(0, sigma_delta, n) if sigma_delta else np.zeros(n)])
        self.fill[int(bucket)] += charge

    # ---- опорные решения
    def periodic_phasor(self, i, tau_b, q_b):
        """Установившийся периодический фазор резонатора i для жёстких точечных сгустков (τ_b, q_b по h корзинам) при
        текущих Ĩ_g и Δω: (Ṽ перед корзинами, видимое сгустками)."""
        c = self.cav[i]
        _, tf, k, a = self._consts(i)
        e = np.exp(-1j * c.n * self.w * tau_b)
        ck = -2.0 * k * q_b * e
        P = np.exp(a * self.Trf * np.arange(self.h + 1))
        d = P[1]
        S = np.concatenate([[0.0], np.cumsum(ck / P[:self.h])])
        g = (d - 1.0) / a * k * (self.Ig[i] + self._G[i] * self._Vref[i] / c.R_L) if c.active else 0.0
        Gs = g * (1.0 - P) / (1.0 - d) if c.active else 0.0
        V0 = (P[-1] * S[-1] + (Gs[-1] if c.active else 0.0)) / (1.0 - P[-1])
        Vb = P * (V0 + S) + Gs
        return Vb, np.real((Vb[:self.h] + 0.5 * ck) * np.conj(e))

    def equilibrium(self, tau_start=None, tol=1e-9, max_iter=500):
        """Равновесие жёстких точечных сгустков (заполнение fill): τ_b с балансом энергии V_seen(τ_b) = U0 при
        текущих генераторах и расстройках; итерации Ньютона по диагонали (наклон — по каждому сгустку численно)."""
        filled = self.fill > 0
        tau = np.zeros(self.h) if tau_start is None else np.array(tau_start, float)
        for it in range(max_iter):
            r = self.qa * self._seen_rigid(tau) - self.U0           # баланс |q|·V = U0 (у электрона qa = 1)
            h_ = 1e-13
            sl = (self.qa * self._seen_rigid(tau + h_ * filled) - self.U0 - r) / h_
            step = np.where(filled, -r / sl, 0.0)
            tau = tau + step
            if np.max(np.abs(r[filled])) < tol * self.U0:
                break
        return tau, dict(iterations=it + 1, resid=float(np.max(np.abs(r[filled]))))

    def _seen_rigid(self, tau):
        V = np.zeros(self.h)
        for i in range(len(self.cav)):
            V += self.periodic_phasor(i, tau, self.fill)[1]
        if self.ideal:
            V += self.ideal["V"] * np.sin(self.ideal["phi"] + self.w * tau)
        return V


def loop_gain(mb: MultiBunch, i: int, ctl: LLRF, Omega):
    """Передаточная функция контура LLRF по огибающей H(Ω) [1/Ом]: δĨ_g = −H·δṼ (I/Q ПИ по среднему за оборот,
    действие через delay оборотов, ток постоянен на обороте; усреднение и удержание — множитель
    (1 − e^{−iΩT0})/(iΩT0)·(e^{iΩT0} − 1)/(iΩT0))."""
    T0 = mb.T0
    z = np.exp(1j * Omega * T0)
    pi = ctl.kp + ctl.ki / (1.0 - 1.0 / z)
    x = Omega * T0
    avg = np.where(np.abs(x) > 1e-12, (z - 1.0) / (1j * x + 1e-300), 1.0)
    hold = np.where(np.abs(x) > 1e-12, (1.0 - 1.0 / z) / (1j * x + 1e-300), 1.0)
    return pi * z ** (-ctl.delay) * avg * hold / mb.cav[i].R_L


def effective_impedance(mb: MultiBunch, i: int, Omega, ctl: Optional[LLRF] = None):
    """Импеданс резонатора i по огибающей у n·ω_RF + Ω, видимый пучком; с контуром — Z/(1 + H·Z)."""
    Z = mb.impedance(i, mb.cav[i].n * mb.w + Omega)
    if ctl is None:
        return Z
    return Z / (1.0 + loop_gain(mb, i, ctl, Omega) * Z)


def robinson_rate(mb: MultiBunch, i: int, I0: float, slope_v_per_s: float, ctl: Optional[LLRF] = None):
    """Аналитический коэффициент роста дипольной моды 0 от резонатора i (Робинсон), 1/с (> 0 — рост):
        1/τ = I0·η·(nω)/(2·(E/e)·T0·ω_s) · [Re Z(nω + ω_s) − Re Z(nω − ω_s)],  ω_s² = η·|dV/dτ|/((E/e)·T0);
    с контуром LLRF — эффективный импеданс Z/(1 + H·Z) (effective_impedance). slope_v_per_s — наклон полного
    видимого напряжения dV/dτ у равновесия (В/с; < 0 — устойчивая фаза выше перехода, > 0 — ниже).
    Частица MultiBunch: E → β²E/|q| (η со знаком — ниже перехода знак роста меняется сам)."""
    Ee = mb.E if mb.particle is None else mb.bE / mb.qa
    ws = math.sqrt(mb.eta * (-slope_v_per_s) / (Ee * mb.T0))
    wn = mb.cav[i].n * mb.w
    dZ = float(np.real(effective_impedance(mb, i, ws, ctl)) - np.real(effective_impedance(mb, i, -ws, ctl)))
    return I0 * mb.eta * wn / (2 * Ee * mb.T0 * ws) * dZ, ws
