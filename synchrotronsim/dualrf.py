# -*- coding: utf-8 -*-
"""Двойная ВЧ: равновесное продольное распределение (Хаиссински) в потенциале основной ВЧ, активного
гармонического резонатора и пассивных резонаторов, наведённых пучком (инструмент 8 обзора).

СОГЛАШЕНИЯ — как в ядре (RfSpec/rfKick): t — запаздывание частицы относительно опорных часов ВЧ [с] (позже — >0);
напряжение основной ВЧ V1·sin(φ1 + ω·t), ω = 2π·f_RF; активный гармонический V_h·sin(φ_h + n·ω·t) (так же
считает ядро при rf.harm_*). За оборот (выше критической энергии, η = αc − 1/γ² > 0):
    δ ← δ + (V(t) − U0)/E,    t ← t + η·T0·δ.
Гамильтониан H = η·T0·δ²/2 + Φ(t),  Φ(t) = −(1/E)·∫₀ᵗ (V(t′) − U0) dt′.  Равновесие с излучением (Хаиссински,
без собственных полей сгустка кроме резонаторов): ρ(t) ∝ exp(−Φ(t)/(η·T0·σδ²)), энергоразброс — σδ.
Малые амплитуды в одной ВЧ: σt = η·T0·σδ/(2π·νs) (= σz/c).

ПЛОСКИЙ ПОТЕНЦИАЛ (flat_potential): V(0) = U0, V′(0) = 0, V″(0) = 0 ⇒ sin φ1 = n²/(n² − 1)·U0/V1,
k = V_h/V1 = √(1/n² − (U0/V1)²/(n² − 1)),  k·sin φ_h = −U0/(V1·(n² − 1)),  k·cos φ_h = −cos φ1/n.

ПАССИВНЫЙ РЕЗОНАТОР (кратность n, шунт Rs — «схемный», P = V²/(2Rs), Q, расстройка Δf: f_r = n·f_RF + Δf):
равномерное заполнение nb одинаковыми сгустками (шаг T_b = T0/nb, заряд q = I0·T0/nb). Точечный заряд q,
прошедший в момент t′, оставляет звон V = −2k·q·e^{−(t−t′)/τ_f}·cos ω_r(t − t′), k = ω_r·Rs/(2Q), τ_f = 2Q/ω_r.
Сумма по всем прошедшим сгусткам (m ≥ 1) и по своему сгустку впереди (t′ < t):
    V_b(t) = Re{ −2k·q·[ S·e^{p·t}·F̂ + ∫_{t′<t} ρ(t′)·e^{p(t−t′)} dt′ − ρ-половина ] },  p = iω_r − 1/τ_f,
    S = e^{pT_b}/(1 − e^{pT_b}),  F̂ = ∫ρ(t′)·e^{−p·t′} dt′.
Без малых расстроек и без короткого сгустка — точная установившаяся сумма для одинаковых сгустков (переходная
нагрузка при пропусках в заполнении сюда не входит). Основной резонатор — идеальный (генератор компенсирует его
нагрузку). Фаза φ1 по умолчанию — из баланса энергии: V1·sin φ1 = U0 − ⟨V_b⟩ − ⟨V_h⟩ (синхронная частица у t ≈ 0).

Итог — самосогласованная итерация ρ → V_b → Φ → ρ (с релаксацией). Сверка: elegant `haissinski` (активный
резонатор), 6D-трекинг ядра с квантовым излучением (активный), продольный макрочастичный трекинг (пассивный).

ЧАСТИЦА (DoubleRF(..., particle=); None — электрон, числа прежние бит в бит): γ, β²E по её массе, T0 = C/(β0c),
энергия от резонаторов — |q|·V (напряжения V — в МВ, как прежде), U0 — потеря частицы. Ниже перехода (η < 0)
потенциал перевёрнут: H/sgn η = |η|·T0·δ²/2 + sgn η·Φ ⇒ равновесие ρ ∝ exp(−sgn η·Φ/(|η|·T0·σδ²)), фаза основной ВЧ
острая (φ1 = asin), плоский потенциал flat_potential(..., below=True).
"""
import math

import numpy as np

C_LIGHT = 299792458.0
ME_MEV = 0.51099895069


def flat_potential(V1, U0, n, below=False):
    """Условия плоского потенциала: dict(phi1, phih (рад), k, Vh) для V = V1 sin(φ1 + ωt) + Vh sin(nωt + φh).
    V1, U0 — в одних единицах энергии частицы (у иона — |q|·V1). below — ниже перехода (η < 0): φ1 острая."""
    s1 = n * n / (n * n - 1.0) * U0 / V1
    if not abs(s1) < 1:
        raise ValueError("плоский потенциал: напряжения основной ВЧ не хватает (n²/(n²−1)·U0/V1 ≥ 1)")
    phi1 = math.asin(s1) if below else math.pi - math.asin(s1)   # выше критической энергии: cos φ1 < 0
    ks = -U0 / (V1 * (n * n - 1.0))
    kc = -math.cos(phi1) / n
    k = math.hypot(ks, kc)
    return dict(phi1=phi1, phih=math.atan2(ks, kc), k=k, Vh=k * V1)


class DoubleRF:
    """Продольная модель кольца с двойной ВЧ.

    E_mev, U0_mev, alphac, circumference [м], h, V1_mv, sigma_delta (равновесный, без сил сгустка).
    active — dict(n, V_mv, phi (рад)) или None; passive — список dict(n, Rs_ohm, Q, detune_hz); current_a — ток
    пучка I0 [А]; nb — число сгустков (равномерно; по умолчанию h); phi1 — фаза основной ВЧ [рад] (None — баланс);
    particle — частица (None — электрон)."""

    def __init__(self, E_mev, U0_mev, alphac, circumference, h, V1_mv, sigma_delta, active=None, passive=(),
                 current_a=0.0, nb=None, phi1=None, particle=None):
        self.E, self.U0, self.alphac, self.C, self.h = float(E_mev), float(U0_mev), float(alphac), float(circumference), float(h)
        self.V1, self.sd = float(V1_mv), float(sigma_delta)
        from .energy import gamma, beta2E, beta              # E_mev — опорный p0c (как ядро)
        from . import particles as _pt
        p = _pt.get(particle)
        self.particle = p
        pe = None if p.is_electron else p                    # электрон — прежняя арифметика
        g = gamma(self.E, pe)
        self.Eb = beta2E(self.E, pe)                         # β²E — вместо «E» при δ = Δp/p
        self.eta = self.alphac - 1.0 / (g * g)
        self.q = 1.0 if pe is None else abs(p.charge)        # энергия от резонаторов: |q|·V
        self.sgn = 1.0 if self.eta > 0 else -1.0             # ниже перехода потенциал перевёрнут
        self.Etrk = self.E if pe is None else self.Eb        # знаменатель δ-удара в продольном трекинге
        self.T0 = self.C / C_LIGHT if pe is None else self.C / (beta(self.E, pe) * C_LIGHT)
        self.frf = self.h / self.T0
        self.w = 2 * math.pi * self.frf
        self.active = dict(active) if active else None
        self.passive = [dict(p) for p in (passive or ())]
        self.I0 = float(current_a)
        self.nb = int(nb or round(self.h))
        self.phi1_fixed = phi1
        self.phi1 = phi1 if phi1 is not None else self._phis(self.U0 / (self.q * self.V1))

    def _phis(self, s):
        """Синхронная фаза основной ВЧ по sin φ = s: выше перехода π − asin s, ниже — asin s."""
        return math.pi - math.asin(s) if self.eta > 0 else math.asin(s)

    # ---- напряжения
    def v_main(self, t, phi1=None):
        return self.V1 * np.sin((self.phi1 if phi1 is None else phi1) + self.w * t)

    def v_active(self, t):
        if not self.active:
            return np.zeros_like(t)
        a = self.active
        return a["V_mv"] * np.sin(a["phi"] + a["n"] * self.w * t)

    def v_passive(self, t, rho):
        """Наведённое пучком напряжение всех пассивных резонаторов на сетке t [МВ] при профиле rho (норм. ∫ = 1)."""
        out = np.zeros_like(t)
        if not self.passive or self.I0 == 0.0:
            return out, []
        dt = t[1] - t[0]
        q = self.I0 * self.T0 / self.nb
        Tb = self.T0 / self.nb
        info = []
        for p in self.passive:
            wr = 2 * math.pi * (p["n"] * self.frf + p["detune_hz"])
            Q = float(p["Q"]); Rs = float(p["Rs_ohm"])
            tf = 2 * Q / wr
            k = wr * Rs / (2 * Q)
            pp = 1j * wr - 1.0 / tf
            S = np.exp(pp * Tb) / (1.0 - np.exp(pp * Tb))
            ept = np.exp(pp * t)
            Fh = np.sum(rho * np.exp(-pp * t)) * dt                     # F̂
            # свой сгусток впереди: ∫_{t′<t} ρ(t′)e^{p(t−t′)} = e^{pt}·cumsum(ρ e^{−pt′}) (минус половина в точке)
            cum = np.cumsum(rho * np.exp(-pp * t)) * dt - 0.5 * rho * np.exp(-pp * t) * dt
            V = np.real(-2.0 * k * q * (S * ept * Fh + ept * cum)) * 1e-6   # В → МВ
            out += V
            F_n = np.sum(rho * np.exp(1j * p["n"] * self.w * t)) * dt        # формфактор на n·f_RF
            info.append(dict(n=p["n"], k=k, tau_f=tf, psi=math.atan(2 * Q * p["detune_hz"] / (p["n"] * self.frf)),
                             F=abs(F_n), V_amp_mv=float(np.max(np.abs(V))),
                             loss_mev=-float(np.sum(rho * V) * dt)))
        return out, info

    # ---- пассивные резонаторы: самосогласование по формфакторам (корень), продолжение по току
    def _cav_consts(self):
        out = []
        q = self.I0 * self.T0 / self.nb
        Tb = self.T0 / self.nb
        for p in self.passive:
            wr = 2 * math.pi * (p["n"] * self.frf + p["detune_hz"])
            Q = float(p["Q"]); Rs = float(p["Rs_ohm"])
            tf = 2 * Q / wr
            k = wr * Rs / (2 * Q)
            pp = 1j * wr - 1.0 / tf
            S = np.exp(pp * Tb) / (1.0 - np.exp(pp * Tb))
            out.append((pp, -2.0 * k * q * 1e-6, S))                   # p, −2kq (МВ·с⁰ на заряд), S
        return out

    def _bucket_mask(self, t, Phi):
        """Яма вокруг t = 0: связная область Φ < Φ_сеп, Φ_сеп — меньший из барьеров (max Φ) на полупериоде ВЧ
        влево и вправо. За сепаратрисой частицы не живут (наклонный потенциал там уходит ниже дна ямы); двугорбая
        яма (перерастяжение) попадает в область целиком."""
        Trf = 1.0 / self.frf
        i0 = int(np.argmin(np.abs(t)))
        L = (t >= -0.5 * Trf) & (t <= 0.0)
        R = (t >= 0.0) & (t <= 0.5 * Trf)
        sep = min(float(Phi[L].max()), float(Phi[R].max()))
        below = Phi < sep
        m = np.zeros_like(below)
        if not below[i0]:
            i0 = int(np.argmin(np.where(L | R, Phi, np.inf)))
        a = i0
        while a > 0 and below[a - 1]:
            a -= 1
        b = i0
        while b < len(t) - 1 and below[b + 1]:
            b += 1
        m[a:b + 1] = True
        return m, sep

    def _profile(self, t, V, kT):
        dt = t[1] - t[0]
        Phi = -np.concatenate([[0.0], np.cumsum(0.5 * self.q * (V[1:] + V[:-1]) - self.U0) * dt]) / self.Eb
        Phi = self.sgn * Phi                                   # ниже перехода — перевёрнутый (×1 у η > 0)
        Phi -= Phi[np.argmin(np.abs(t))]
        m, _ = self._bucket_mask(t, Phi)
        w = np.where(m, np.exp(-(Phi - Phi[m].min()) / kT), 0.0)
        return w / (np.sum(w) * dt), Phi

    def _solve_passive(self, t, kT, rho0, steps=12, verbose=False):
        """Корень F̂(ρ(F̂)) = F̂ по каждому резонатору (scipy root, hybr) продолжением по току 0 → I0; свой
        сгусток (короткодействующий член, ~τ_f/T_b раз слабее многопроходного) и фаза основной ВЧ (баланс
        энергии) — внешними итерациями. Возврат (rho, n_eval, ok)."""
        from scipy.optimize import root
        dt = t[1] - t[0]
        I_full = self.I0
        ept = None
        rho = rho0.copy()
        x = None
        n_eval = 0
        ok = True
        fr = np.concatenate([np.geomspace(0.02, 1.0, steps)])
        for frac in fr:
            self.I0 = I_full * frac
            cav = self._cav_consts()
            ept = [np.exp(pp * t) for pp, _, _ in cav]
            emt = [np.exp(-pp * t) for pp, _, _ in cav]
            if x is None:
                x = np.concatenate([[np.sum(rho * e).real * dt, np.sum(rho * e).imag * dt] for e in emt])
            for outer in range(6):
                own = np.zeros_like(t)                                  # свой сгусток впереди — по текущему ρ
                for (pp, a, S), e1, e2 in zip(cav, ept, emt):
                    cum = np.cumsum(rho * e2) * dt - 0.5 * rho * e2 * dt
                    own += np.real(a * e1 * cum)
                base = self.v_main(t) + self.v_active(t) + own

                def resid(xv):
                    V = base.copy()
                    for i, ((pp, a, S), e1) in enumerate(zip(cav, ept)):
                        V += np.real(a * S * e1 * complex(xv[2 * i], xv[2 * i + 1]))
                    r_, _ = self._profile(t, V, kT)
                    out = []
                    for i, e2 in enumerate(emt):
                        F = np.sum(r_ * e2) * dt
                        out += [F.real - xv[2 * i], F.imag - xv[2 * i + 1]]
                    return np.array(out)
                sol = root(resid, x, method="hybr", options=dict(xtol=1e-13))
                n_eval += int(sol.nfev)
                if not sol.success and np.max(np.abs(sol.fun)) > 1e-9:
                    ok = False
                x = sol.x
                V = base.copy()
                for i, ((pp, a, S), e1) in enumerate(zip(cav, ept)):
                    V += np.real(a * S * e1 * complex(x[2 * i], x[2 * i + 1]))
                rho_new, _ = self._profile(t, V, kT)
                change = float(np.max(np.abs(rho_new - rho)) / np.max(rho_new))
                rho = rho_new
                if self.phi1_fixed is None:                           # баланс энергии: синхронная частица у t ≈ 0
                    Vp, _ = self.v_passive(t, rho)
                    need = self.U0 - self.q * float(np.sum(rho * (Vp + self.v_active(t))) * dt)
                    phi_new = self._phis(max(-1.0, min(1.0, need / (self.q * self.V1))))
                    dphi = abs(phi_new - self.phi1)
                    self.phi1 = phi_new
                else:
                    dphi = 0.0
                if verbose:
                    print(f"  ток ×{frac:.3f}, внешн. {outer}: |невязка| {np.max(np.abs(sol.fun)):.1e}, Δρ {change:.1e}, Δφ1 {dphi:.1e}")
                if change < 1e-10 and dphi < 1e-12:
                    break
        self.I0 = I_full
        return rho, n_eval, ok

    # ---- Хаиссински
    def solve(self, n_grid=8001, span=0.6, tol=1e-11, max_iter=4000, relax=0.3, verbose=False):
        """Самосогласованное распределение. span — полуширина сетки в долях периода ВЧ (0,5 — вся яма).
        Возврат dict: t, rho, V (полное напряжение, МВ), Phi, sigma_t, mean_t, fwhm, sigma_eff_t (по плотности:
        1/(2√π∫ρ²)), n_peaks (горбов профиля > 10 % пика), sigma_t0 (одна ВЧ, малые
        амплитуды), lengthening (σt/σt0), phi1, passive (по резонаторам: F, V_amp, потери), iters, converged,
        delta_acc (полувысота ямы в точке минимума потенциала)."""
        Trf = 1.0 / self.frf
        t = np.linspace(-span * Trf, span * Trf, int(n_grid))
        dt = t[1] - t[0]
        aeta = abs(self.eta)                                   # η > 0 — прежнее значение бит в бит
        kT = aeta * self.T0 * self.sd ** 2
        cos1 = math.cos(self._phis(self.U0 / (self.q * self.V1)))
        nus = math.sqrt(self.h * aeta * self.q * self.V1 * abs(cos1) / (2 * math.pi * self.Eb))
        sig0 = aeta * self.T0 * self.sd / (2 * math.pi * nus)
        rho = np.exp(-0.5 * (t / sig0) ** 2); rho /= np.sum(rho) * dt
        Vp = np.zeros_like(t); info = []
        it, ok = 0, False
        d_prev, relax_min = float("inf"), 1e-3
        if self.passive and self.I0:                           # пассивные: корень по формфакторам + продолжение по току
            if self.phi1_fixed is None:
                self.phi1 = self._phis(self.U0 / (self.q * self.V1))
            r0, _ = self._profile(t, self.v_main(t) + self.v_active(t), kT)
            rho, it, ok = self._solve_passive(t, kT, r0, verbose=verbose)
            Vp, info = self.v_passive(t, rho)
            V = self.v_main(t) + self.v_active(t) + Vp
            _, Phi = self._profile(t, V, kT)
            max_iter = 0                                        # итерация ниже не нужна
        for it in range(it + 1, it + max_iter + 1):
            Vp, info = self.v_passive(t, rho)
            if self.phi1_fixed is None:                        # баланс энергии: ⟨|q|V⟩ = U0 у синхронного сгустка
                need = self.U0 - self.q * float(np.sum(rho * (Vp + self.v_active(t))) * dt)
                self.phi1 = self._phis(max(-1.0, min(1.0, need / (self.q * self.V1))))
            V = self.v_main(t) + self.v_active(t) + Vp
            new, Phi = self._profile(t, V, kT)
            d = float(np.max(np.abs(new - rho)) / np.max(new))
            if it > 1 and d > d_prev:                          # колебания итерации: мельче шаг (численный приём)
                relax = max(0.5 * relax, relax_min)
            d_prev = d
            rho = (1 - relax) * rho + relax * new
            if verbose and it % 50 == 0:
                print(f"  итерация {it}: Δ = {d:.2e}")
            if d < tol:
                ok = True
                rho = new
                break
        m = float(np.sum(t * rho) * dt)
        st = math.sqrt(float(np.sum((t - m) ** 2 * rho) * dt))
        half = rho >= 0.5 * rho.max()
        fwhm = float(t[half][-1] - t[half][0]) if half.any() else float("nan")
        # эффективная длина по плотности: σ_eff = 1/(2√π·∫ρ²) (= σ у гауссианы) — её видят Тушек и IBS (∝ ∫ρ²)
        s_eff = 1.0 / (2.0 * math.sqrt(math.pi) * float(np.sum(rho * rho) * dt))
        pk = (rho[1:-1] > rho[:-2]) & (rho[1:-1] >= rho[2:]) & (rho[1:-1] > 0.1 * rho.max())
        n_peaks = int(np.count_nonzero(pk))
        # полувысота ямы: сепаратриса — ниже из двух максимумов Φ по сторонам от минимума
        mk, Phi_sep = self._bucket_mask(t, Phi)
        j = int(np.argmin(np.where(mk, Phi, np.inf)))
        dacc = math.sqrt(max(0.0, 2.0 * (Phi_sep - Phi[j]) / (aeta * self.T0)))
        edge = bool(mk[0] or mk[-1])
        return dict(t=t, rho=rho, V=V, Phi=Phi, sigma_t=st, mean_t=m, fwhm=fwhm, sigma_eff_t=s_eff, n_peaks=n_peaks,
                    sigma_t0=sig0, nus0=nus,
                    lengthening=st / sig0, phi1=self.phi1, passive=info, iters=it, converged=ok, delta_acc=dacc,
                    delta_acc_at_grid_edge=bool(edge))


# ---------------------------------------------------------------- синхротронная частота по потенциалу
def synchrotron_tune(res, eta, T0, amplitudes):
    """ν_s(амплитуды) по потенциалу Φ(t) решения solve: частица с запаздыванием t_a = t_min + a при δ = 0 —
    энергия H = Φ(t_a); период T = ∮ dt/(η·T0·δ), δ(t) = √(2(H − Φ)/(η·T0)); ν_s = 1/T (в оборотах).
    Φ — кубический сплайн по сетке, точки поворота — корни Φ = H; интеграл — заменой t = середина + полуширина·sin θ
    (снимает 1/√ у краёв). amplitudes — a [с]. NaN — за сепаратрисой. Ниже перехода (η < 0) Φ решения уже
    перевёрнут (sgn η·Φ) — берётся |η|."""
    eta = abs(eta)
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq
    t, Phi = np.asarray(res["t"]), np.asarray(res["Phi"])
    sp = CubicSpline(t, Phi)
    j0 = int(np.argmin(Phi))
    xt = 1e-9 * (t[1] - t[0])                                # время ~1e-12 с: абсолютный допуск — по шагу сетки
    tmin = (brentq(sp.derivative(), t[max(j0 - 1, 0)], t[min(j0 + 1, len(t) - 1)], xtol=xt)
            if 0 < j0 < len(t) - 1 else t[j0])
    out = []
    for a in np.atleast_1d(amplitudes):
        H = float(sp(tmin + a))
        ok = Phi < H
        i1 = j0
        while i1 > 0 and ok[i1 - 1]:
            i1 -= 1
        i2 = j0
        while i2 < len(t) - 1 and ok[i2 + 1]:
            i2 += 1
        if i1 == 0 or i2 == len(t) - 1:
            out.append(float("nan")); continue
        g = lambda x: float(sp(x)) - H
        tl = brentq(g, t[i1 - 1], tmin, xtol=xt)           # снаружи Φ > H, в минимуме Φ < H: один корень
        tr = brentq(g, tmin, t[i2 + 1], xtol=xt)
        th = np.linspace(-math.pi / 2, math.pi / 2, 4001)[1:-1]
        mid, half = 0.5 * (tl + tr), 0.5 * (tr - tl)
        tt = mid + half * np.sin(th)
        dH = np.maximum(H - sp(tt), 1e-300)
        d = np.sqrt(2 * dH / (eta * T0))
        f = half * np.cos(th) / (eta * T0 * d)
        out.append(1.0 / (2 * np.trapezoid(f, th)))
    return np.array(out)


# ---------------------------------------------------------------- эталон: продольный макрочастичный трекинг
def track_longitudinal(model, n_particles=200000, n_turns=20000, tau_delta_s=None, seed=1, n_avg=5000,
                       grid=None, t_init=None, record_every=100):
    """Продольный макрочастичный трекинг (эталон для solve): за оборот
        δ ← δ + (V(t) − U0)/E − (2T0/τδ)·δ + 2σδ0·√(T0/τδ)·ξ,   t ← t + η·T0·δ,
    V — основная ВЧ + активный + пассивные (наведённое: установившаяся сумма по текущему профилю пучка — τ_f ≪ τδ,
    резонатор успевает за медленным изменением профиля). Старт — гауссиана одной ВЧ. Возврат dict: t (сетка), rho
    (средний профиль за последние n_avg оборотов), sigma_t (история по record_every), sigma_delta, phi1."""
    rng = np.random.default_rng(seed)
    if grid is None:
        Trf = 1.0 / model.frf
        grid = np.linspace(-0.6 * Trf, 0.6 * Trf, 4801)
    dt = grid[1] - grid[0]
    edges = np.concatenate([grid - 0.5 * dt, [grid[-1] + 0.5 * dt]])
    q = getattr(model, "q", 1.0)
    Etrk = getattr(model, "Etrk", model.E)                   # у электрона — E (прежнее), у прочих — β²E
    cos1 = math.cos(model._phis(model.U0 / (q * model.V1)))
    nus = math.sqrt(model.h * abs(model.eta) * q * model.V1 * abs(cos1) / (2 * math.pi * Etrk))
    sig0 = abs(model.eta) * model.T0 * model.sd / (2 * math.pi * nus)
    t = rng.normal(0.0, sig0, n_particles) if t_init is None else np.array(t_init, float)
    d = rng.normal(0.0, model.sd, n_particles)
    a = 2 * model.T0 / tau_delta_s
    b = 2 * model.sd * math.sqrt(model.T0 / tau_delta_s)
    acc = np.zeros_like(grid); n_acc = 0
    hist_s, hist_d = [], []
    for n in range(n_turns):
        if model.passive and model.I0:
            h, _ = np.histogram(t, bins=edges)
            rho = h / (n_particles * dt)
            Vp_grid, _ = model.v_passive(grid, rho)
            if model.phi1_fixed is None:
                need = model.U0 - q * float(np.sum(rho * (Vp_grid + model.v_active(grid))) * dt)
                model.phi1 = model._phis(max(-1.0, min(1.0, need / (q * model.V1))))
            Vp = np.interp(t, grid, Vp_grid)
        else:
            Vp = 0.0
        V = model.v_main(t) + model.v_active(t) + Vp
        d += (q * V - model.U0) / Etrk - a * d + b * rng.standard_normal(n_particles)
        t += model.eta * model.T0 * d
        if n >= n_turns - n_avg:
            h, _ = np.histogram(t, bins=edges); acc += h; n_acc += 1
        if n % record_every == 0:
            hist_s.append(float(np.std(t))); hist_d.append(float(np.std(d)))
    rho = acc / (n_acc * n_particles * dt)
    m = float(np.sum(grid * rho) * dt)
    return dict(t=grid, rho=rho, sigma_t=math.sqrt(float(np.sum((grid - m) ** 2 * rho) * dt)), mean_t=m,
                sigma_t_hist=hist_s, sigma_delta_hist=hist_d, sigma_delta=hist_d[-1], phi1=model.phi1,
                record_every=record_every)
