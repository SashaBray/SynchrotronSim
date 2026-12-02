# -*- coding: utf-8 -*-
"""Спин и поляризация: Т-БМТ по траектории ядра, ось n0 и спиновый тюн, линейная спин-орбитальная
связь (SLIM: d = ∂n/∂δ), Соколов–Тернов и Дербенев–Кондратенко, Монте-Карло с квантовым излучением ядра,
резонансная деполяризация (инструмент 13 обзора).

Т-БМТ В МАГНИТНОМ ПОЛЕ: скорость вращается вокруг поля с вектором Ω_v, спин — с Ω_s = (1 + aγ)·Ω_v⊥ + (1 + a)·Ω_v∥
(⊥, ∥ — к скорости). Поворот на элементе берётся из траектории ядра: глобальная скорость на выходах соседних строк
`track_elements` (рамки магнитов fr_out — с ошибками установки). Поле магнита поперечно его оси ŝ_e, поэтому ось
поля b̂ ⟂ ŝ_e и ⟂ Δv = v_out − v_in; скорость поворачивается вокруг b̂ на φ. Поле на элементе считается однородным —
тогда решение точное: во вращающейся с v рамке спин крутится вокруг ПОСТОЯННОГО ω′ = aγ·b̂ − a(γ−1)(b̂·v_in)·v_in на
угол φ·|ω′|/1, затем — поворот вокруг b̂ на φ (член с B∥ = (b̂·v)·B даёт спин-орбитальную связь от наклона орбиты в
поле). Дрейфы и стыки скорость не меняют; продольных полей (соленоидов) в кольцах проекта нет, ВЧ (электрическое
поле) — вклад ∝ 1/γ² — не учитывается.

СПИН-ОРБИТАЛЬНАЯ СВЯЗЬ (как SLIM, Chao 1981): у частицы с отклонением орбиты z инвариантная ось n(z) = n0 + α·m0 + β·l0,
(α, β) = W·z. За оборот W·M = D·W + G (M — орбита 6×6, D — поворот (m0, l0), G — спин от орбиты), отсюда W
(уравнение Сильвестра), вдоль кольца W_j = A_j·B_j⁻¹ (конечные разности спина и орбиты от начала). d = ∂n/∂δ =
W·e_δ: фотон меняет δ при неизменных x, x′, y, y′, z.

ПОЛЯРИЗАЦИЯ (по изгибам, |h| = |θ0/L|; квадруполи на смещённой орбите не излучают в этой модели):
  P_ST = 8/(5√3) = 92,38 %,  1/τ_ST = c_ST·γ⁵·⟨|h|³⟩,  c_ST = (5√3/8)·r_e·ħ/m_e,  ⟨|h|³⟩ = I3/C;
  P_DK = −(8/(5√3))·⟨|h|³·b·(n0 − d)⟩ / ⟨|h|³·(1 − (2/9)(n0·ŝ)² + (11/18)|d|²)⟩,
  1/τ_DK = c_ST·γ⁵·⟨|h|³·(1 − (2/9)(n0·ŝ)² + (11/18)|d|²)⟩;  1/τ_dep = c_ST·γ⁵·⟨|h|³·(11/18)|d|²⟩ = ½·|d|²·dσδ²/dt.
b = (ŝ×ŝ′)/|ŝ′| — ось поворота скорости. Знак P — относительно n0 (выбрана с n0·v̂ > 0).

ЧАСТИЦА — частица кольца (ring.particle, synchrotronsim.particles) или аргумент particle: аномалия G (a) и γ по её
массе, спиновый тюн плоского кольца ν = G·γ (у дейтрона G < 0 — ν < 0, спин вращается против скорости; у протона
G = 1,79 ⇒ ν ≈ 1,8·γ). Т-БМТ записан через поворот скорости по траектории ядра, поэтому знак и величина заряда
входят сами. Соколов–Тернов/ДК — для лептонов (e±, μ±: c_ST ∝ r·ħ/m ⇒ ×q²·(m_e/m)², γ по своей массе); у адронов
радиационная самополяризация ничтожна (τ ~ 10¹⁵ с и больше, а P = 92,4 % выведена для g ≈ 2) — polarization
возвращает τ = ∞ и P = nan (lepton=False): это поведение, не ошибка. Электрон — бит в бит прежний (A_E ниже).
"""
from __future__ import annotations

import math
from typing import Dict, Optional

import numpy as np

A_E = 0.00115965218059                 # аномальный магнитный момент электрона (CODATA 2018)
ME_MEV = 0.51099895069


def _gam(pc_mev, pp=None):
    from .energy import gamma
    return gamma(pc_mev) if pp is None else gamma(pc_mev, pp)
R_E = 2.8179403262e-15
HBAR = 1.054571817e-34
M_E = 9.1093837015e-31
C_ST = 5 * math.sqrt(3) / 8 * R_E * HBAR / M_E      # 1/с · м³ на γ⁵
P_ST = 8 / (5 * math.sqrt(3))


def _part(particle):
    """(Particle, аномалия, частица для energy): у e± — A_E и None (прежняя арифметика)."""
    from . import particles as _pt
    p = _pt.get(particle)
    if p.is_electron:
        return p, A_E, None
    return p, float(p.anomaly), p


def is_lepton(particle) -> bool:
    """e± или μ± (|q| = 1, масса электрона или мюона): радиационная самополяризация осмыслена."""
    from . import particles as _pt
    p = _pt.get(particle)
    return abs(p.charge) == 1.0 and (p.mass_mev == _pt.M_E_MEV or p.mass_mev == _pt.M_MU_MEV)


def agamma(E_mev, particle=None):
    """Gγ (aγ); E_mev — опорная энергия в смысле ядра (p0c); particle — частица (None — электрон)."""
    from .energy import gamma
    if particle is None:
        return A_E * gamma(E_mev)
    _, a, pp = _part(particle)
    return a * gamma(E_mev, pp)


def energy_of_spin_tune(nu, particle=None):
    """Опорная энергия (p0c, МэВ) по спиновому тюну плоского кольца ν = Gγ (знак ν — знак G)."""
    if particle is None:
        g = nu / A_E
        return ME_MEV * math.sqrt(g * g - 1.0)
    p, a, _ = _part(particle)
    g = nu / a
    return p.mass_mev * math.sqrt(g * g - 1.0)


def fs_crossing_rate(particle, dpc_per_turn, pc_mev):
    """Скорость пересечения α = d(Gγ)/dθ (θ = 2π·оборот) при подъёме p0c на dpc_per_turn МэВ за оборот — для
    froissart_stora: dγ = β·dp/m."""
    from .energy import beta
    p, a, pp = _part(particle)
    return a * float(beta(pc_mev, pp)) * float(dpc_per_turn) / p.mass_mev / (2 * math.pi)


# ---------------------------------------------------------------- геометрия
def _frames(ring):
    """Рамки строк track_elements: (n_mag+1) × (axis, u, v) — выходы магнитов и плоскость после оборота; и рамка
    старта (плоскость)."""
    M = ring.mags
    ax_in = np.array([m.fr_in[1] for m in M] + [ring.plane.fr_in[1]], float)
    ax = np.array([m.fr_out[1] for m in M] + [ring.plane.fr_in[1]], float)
    u = np.array([m.fr_out[2] for m in M] + [ring.plane.fr_in[2]], float)
    v = np.array([m.fr_out[3] for m in M] + [ring.plane.fr_in[3]], float)
    # строки track_elements/track_bpm у CppRing — в ОПОРНОЙ рамке (проектный крен ψ снят: x' = c·x − s·y,
    # y' = s·x + c·y), поэтому и орты строк — опорные: u' = c·u − s·v, v' = s·u + c·v. Без крена — как было.
    psi = np.zeros(len(M) + 1)
    rt = getattr(ring, "row_tilt", None)
    if rt is not None and len(rt) == len(M):
        psi[:len(M)] = np.asarray(rt, float)
        psi[len(M)] = float(getattr(ring, "end_tilt", 0.0) or 0.0)
    if np.any(psi):
        c, s_ = np.cos(psi)[:, None], np.sin(psi)[:, None]
        u, v = c * u - s_ * v, s_ * u + c * v
    st = tuple(np.asarray(ring.plane.fr_out[q], float) for q in (1, 2, 3))
    s_mid = ax_in + ax
    return ax, u, v, st, s_mid / np.linalg.norm(s_mid, axis=1, keepdims=True)


def _velocity(z, ax, u, v):
    """Глобальное направление скорости по состоянию z (..., 6) в рамке (axis, u, v)."""
    px, py, d = z[..., 1], z[..., 3], z[..., 5]
    pz = np.sqrt((1.0 + d) ** 2 - px * px - py * py)
    w = ax + (px / pz)[..., None] * u + (py / pz)[..., None] * v
    return w / np.linalg.norm(w, axis=-1, keepdims=True)


def element_rotations(v_in, v_out, s_mid, ag, a_gm1):
    """Поворот спина на элементах (точно для однородного поперечного поля): возврат двух поворотов (ось, cos, sin)
    — сначала вокруг ω′ = aγ·b̂ − a(γ−1)(b̂·v_in)·v_in на φ·|ω′|, затем вокруг b̂ на φ. Формы (..., 3) и (...)."""
    dv = v_out - v_in
    b = np.cross(np.broadcast_to(s_mid, dv.shape), dv)
    bn = np.linalg.norm(b, axis=-1, keepdims=True)
    ok = bn[..., 0] > 1e-15
    b = np.where(ok[..., None], b / np.where(ok[..., None], bn, 1.0), 0.0)
    pin = v_in - np.sum(v_in * b, -1, keepdims=True) * b
    pout = v_out - np.sum(v_out * b, -1, keepdims=True) * b
    phi = np.where(ok, np.arctan2(np.sum(np.cross(pin, pout) * b, -1), np.sum(pin * pout, -1)), 0.0)
    bv = np.sum(b * v_in, -1)
    w = ag[..., None] * b - (a_gm1 * bv)[..., None] * v_in
    wn = np.linalg.norm(w, axis=-1)
    wk = np.where(wn[..., None] > 0, w / np.where(wn[..., None] > 0, wn[..., None], 1.0), 0.0)
    a1 = phi * wn
    return wk, np.cos(a1), np.sin(a1), b, np.cos(phi), np.sin(phi)


def helix_spin_exact(S, v_in, b, phi, ag, a_gm1, n_steps=20000):
    """Эталон: интегрирование dS/dφ = Ω_s(φ)×S по спирали в однородном поле (ось b̂, поворот скорости на φ),
    Ω_s = (1 + aγ)·Ω_v⊥ + (1 + a)·Ω_v∥ на единицу φ, RK4. Для проверки element_rotations."""
    def vel(t):
        c, s_ = math.cos(t), math.sin(t)
        return v_in * c + np.cross(b, v_in) * s_ + b * (b @ v_in) * (1 - c)

    def rhs(t, S_):
        v = vel(t)
        bpar = (b @ v) * v
        om = (1.0 + ag) * (b - bpar) + (1.0 + ag - a_gm1) * bpar
        return np.cross(om, S_)
    S = np.array(S, float); h = phi / n_steps; t = 0.0
    for _ in range(n_steps):
        k1 = rhs(t, S); k2 = rhs(t + h / 2, S + h / 2 * k1); k3 = rhs(t + h / 2, S + h / 2 * k2); k4 = rhs(t + h, S + h * k3)
        S = S + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += h
    return S, vel(phi)


def _quat(axis, c, s_):
    """Кватернион поворота по оси и cos/sin угла (половинные углы — через формулы двойного угла)."""
    ch = np.sqrt(np.maximum(0.0, 0.5 * (1.0 + c)))                     # cos(a/2) ≥ 0 при |a| ≤ π
    sh = np.where(ch > 1e-12, s_ / (2.0 * np.where(ch > 1e-12, ch, 1.0)), 1.0)
    return np.concatenate([ch[..., None], axis * sh[..., None]], axis=-1)


def _qmul(p, q):
    """Произведение Гамильтона p·q (сначала q, затем p)."""
    pw, px, py, pz = p[..., 0], p[..., 1], p[..., 2], p[..., 3]
    qw, qx, qy, qz = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    return np.stack([pw * qw - px * qx - py * qy - pz * qz, pw * qx + px * qw + py * qz - pz * qy,
                     pw * qy - px * qz + py * qw + pz * qx, pw * qz + px * qy - py * qx + pz * qw], axis=-1)


def _qreduce(Q):
    """Упорядоченное произведение по предпоследней оси (первый поворот — первым): Q_m ⋯ Q_2·Q_1, деревом."""
    while Q.shape[-2] > 1:
        if Q.shape[-2] % 2:
            pad = np.zeros(Q.shape[:-2] + (1, 4)); pad[..., 0] = 1.0
            Q = np.concatenate([Q, pad], axis=-2)
        Q = _qmul(Q[..., 1::2, :], Q[..., 0::2, :])
    return Q[..., 0, :]


def _qrot(q, v):
    """Поворот векторов v (..., k, 3) кватернионами q (..., 4)."""
    w = q[..., None, 0:1]; u = q[..., None, 1:4]
    t = 2.0 * np.cross(u, v)
    return v + w * t + np.cross(u, t)


class SpinRing:
    """Спин на кольце CppRing (или ra.Ring с track_elements): кэш рамок, трекинг спинов за оборот."""

    def __init__(self, ring, energy_mev=None, particle=None):
        from . import particles as _pt
        self.r = ring
        self.E = float(energy_mev or ring.design_mev)
        self.particle, self.a, self._pp = _part(particle if particle is not None else _pt.of_ring(ring))
        self.ag = agamma(self.E) if self._pp is None else self.a * _gam(self.E, self._pp)
        self.ax, self.u, self.v, self.start, self.s_mid = _frames(ring)
        self.n_rows = self.ax.shape[0]
        M = ring.mags
        self.h = np.array([abs(float(m.theta0)) / float(m.Leff) if (m.sector and m.Leff > 0) else 0.0 for m in M])
        self.L = np.array([float(m.Leff) for m in M])
        self.C = float(ring.circumference)

    # ---- перевод спина
    def to_global(self, s_local):
        """Спин в рамке старта (x — u, y — v, s — axis) → глобальный."""
        ax, u, v = self.start
        s = np.asarray(s_local, float)
        return s[..., 0:1] * u + s[..., 1:2] * v + s[..., 2:3] * ax

    def to_local(self, s_global, row=None):
        """Глобальный спин → компоненты (x, y, s) в рамке старта (row=None) или строки row."""
        if row is None:
            ax, u, v = self.start
        else:
            ax, u, v = self.ax[row], self.u[row], self.v[row]
        g = np.asarray(s_global, float)
        return np.stack([g @ u, g @ v, g @ ax], axis=-1)

    # ---- трекинг
    def turn(self, states, spins, path=False, rows=None):
        """Один оборот: орбита ядром (track_elements), спины (n, k, 3, глобальные) поворачиваются по Т-БМТ.
        Возврат (rows (n, n_rows, 6), spins (n, k, 3)[, путь спинов (n, n_rows, k, 3)])."""
        z0 = np.atleast_2d(np.asarray(states, float))
        if rows is None:
            rows = self.r.track_elements(z0)
        n = z0.shape[0]
        S = np.array(spins, float, copy=True).reshape(n, -1, 3)
        ax0, u0, v0 = self.start
        V = np.concatenate([_velocity(z0, ax0, u0, v0)[:, None, :], _velocity(rows, self.ax, self.u, self.v)], axis=1)
        dd = np.concatenate([z0[:, None, 5], rows[..., 5]], axis=1)
        g = 0.5 * (dd[:, :-1] + dd[:, 1:])                               # δ на элементе
        ag = self.a * _gam(self.E * (1.0 + g), self._pp)                  # Gγ частицы
        a_gm1 = self.a * (_gam(self.E * (1.0 + g), self._pp) - 1.0)        # G(γ − 1), γ частицы по p0c(1+δ)
        rot = element_rotations(V[:, :-1], V[:, 1:], self.s_mid[None], ag, a_gm1)
        out = np.empty((n, self.n_rows, S.shape[1], 3)) if path else None
        for j in range(self.n_rows):
            for (k, c, s_) in (rot[0][:, j], rot[1][:, j], rot[2][:, j]), (rot[3][:, j], rot[4][:, j], rot[5][:, j]):
                kj = k[:, None, :]
                kd = np.einsum("nki,nki->nk", np.broadcast_to(kj, S.shape), S)[..., None]
                S = S * c[:, None, None] + np.cross(np.broadcast_to(kj, S.shape), S) * s_[:, None, None]                     + kj * kd * (1.0 - c[:, None, None])
            if path:
                out[:, j] = S
        return (rows, S, out) if path else (rows, S)

    def track(self, states, spins, n_turns, group=16, max_bytes=2e9):
        """Многооборотный трекинг орбиты и спинов с полной физикой оборота ядра (ВЧ, часы, СИ — как настроено
        кольцо: radiation="quantum" для Монте-Карло): группа частиц — ОДНИМ вызовом track_bpm по всем строкам на все
        обороты (на стыке вызовов строки плоскости — до удара ВЧ и с t = путь оборота, их нельзя подавать как старт).
        ВЧ ядро прикладывает после плоскости: для спина старт оборота — плоскость предыдущего, изменение направления
        скорости от продольного поля ВЧ уходит в первый элемент (спин поворачивается в ≈ (1 + aγ) раз сильнее
        скорости и для поперечной к ней компоненты E). Возврат (состояния на плоскости (n, T, 6) — строки ДО удара ВЧ,
        t — путь оборота (сравнивать через deviation_at_plane); спины (n, T, k, 3) глобальные)."""
        z = np.atleast_2d(np.asarray(states, float))
        S0 = np.asarray(spins, float).reshape(z.shape[0], -1, 3)
        n = z.shape[0]
        per = self.n_rows * 6 * 8 * n_turns
        g = max(1, min(int(group), int(max_bytes // per)))
        if per > max_bytes:
            raise MemoryError(f"track: {per / 1e9:.1f} ГБ на частицу — меньше оборотов (строк {self.n_rows})")
        Zs = np.empty((n, n_turns, 6)); Ss = np.empty((n, n_turns, S0.shape[1], 3))
        rows_all = list(range(self.n_rows))
        ax0, u0, v0 = self.start
        for a in range(0, n, g):
            b = min(n, a + g)
            B = self.r.track_bpm(z[a:b], int(n_turns), rows_all)        # (g, T, n_rows, 6)
            Z0 = np.concatenate([z[a:b, None], B[:, :-1, -1]], axis=1)    # старт каждого оборота (g, T, 6)
            V = np.concatenate([_velocity(Z0, ax0, u0, v0)[:, :, None], _velocity(B, self.ax, self.u, self.v)], axis=2)
            dd = np.concatenate([Z0[..., None, 5], B[..., 5]], axis=2)
            gd = 0.5 * (dd[..., :-1] + dd[..., 1:])
            rot = element_rotations(V[..., :-1, :], V[..., 1:, :], self.s_mid,
                                    self.a * _gam(self.E * (1.0 + gd), self._pp),
                                    self.a * (_gam(self.E * (1.0 + gd), self._pp) - 1.0))
            q1 = _quat(rot[0], rot[1], rot[2]); q2 = _quat(rot[3], rot[4], rot[5])
            Q = _qreduce(np.stack([q1, q2], axis=-2).reshape(q1.shape[:-2] + (-1, 4)))   # (g, T, 4) за оборот
            S = S0[a:b].copy()
            for k in range(n_turns):
                S = _qrot(Q[:, k], S)
                Ss[a:b, k] = S
            Zs[a:b] = B[:, :, -1]
        return Zs, Ss

    # ---- линейная теория
    def closed_orbit_spin(self, co):
        """Ось n0 и спиновый тюн на замкнутой орбите co: dict(n0 (лок. и глоб.), m0, l0, R (лок. 3×3), nu, path)."""
        co = np.asarray(co, float).reshape(1, 6)
        E3 = self.to_global(np.eye(3))[None]
        rows, S, path = self.turn(co, E3, path=True)
        Rg = S[0]                                         # строки — образы базисных векторов (глобальные)
        R = self.to_local(Rg).T                           # 3×3 в рамке старта: столбцы — образы e_x, e_y, e_s
        w, vec = np.linalg.eig(R)
        i = int(np.argmin(np.abs(w - 1.0)))
        n0 = np.real(vec[:, i]); n0 /= np.linalg.norm(n0)
        # знак: вертикальная компонента > 0; у горизонтальной n0 (кольцо в вертикальной плоскости) она — шум,
        # тогда положительной делается наибольшая по модулю компонента
        k_sign = 1 if abs(n0[1]) >= 1e-6 else int(np.argmax(np.abs(n0)))
        if n0[k_sign] < 0:
            n0 = -n0
        m0 = np.array([1.0, 0.0, 0.0]) - n0[0] * n0
        if np.linalg.norm(m0) < 1e-6:
            m0 = np.array([0.0, 0.0, 1.0]) - n0[2] * n0
        m0 /= np.linalg.norm(m0)
        l0 = np.cross(n0, m0)
        th = math.atan2(float(l0 @ R @ m0), float(m0 @ R @ m0))          # поворот вокруг n0 за оборот
        frac = th / (2 * math.pi)
        k0 = int(math.floor(self.ag))                    # ν = Gγ любого знака (у дейтрона G < 0)
        cand = [k + frac for k in range(k0 - 2, k0 + 4)] + [k - frac for k in range(k0 - 2, k0 + 4)]
        nu = min(cand, key=lambda x: abs(x - self.ag))
        # базис вдоль кольца: n0, m0, l0 переносятся спином замкнутой орбиты
        G = self.to_global(np.array([n0, m0, l0]))[None]
        _, _, P = self.turn(co, G, path=True, rows=rows)
        return dict(n0=n0, m0=m0, l0=l0, R=R, nu=nu, theta=th, rows=rows[0], basis=P[0], co=co[0])

    def linear(self, co, eps=None):
        """SLIM конечными разностями: W на старте (Сильвестр), d_j = ∂n/∂δ (глобальный 3-вектор) по строкам,
        орбита 6×6 за оборот (track — с ВЧ). Нужен 6D: ВЧ включена; излучение — off или mean (затухание в M)."""
        base = self.closed_orbit_spin(co)
        n0, m0, l0 = base["n0"], base["m0"], base["l0"]
        R = base["R"]
        eps = np.array(eps if eps is not None else [1e-7, 1e-8, 1e-7, 1e-8, 1e-7, 1e-7])
        co = base["co"]
        Z = co + np.diag(eps)
        Sn = np.repeat(self.to_global(n0)[None, None, :], 6, axis=0)
        rows, S = self.turn(Z, Sn)
        # орбита за оборот — полным оборотом ядра (track: с ударом ВЧ после плоскости; в track_elements его нет).
        # Спин удар ВЧ практически не поворачивает (направление скорости меняется на ~x′·Δδ).
        Mo = ((np.asarray(self.r.track(Z, 1), float) - np.asarray(self.r.track(co[None], 1), float)) / eps[:, None]).T
        Sl = self.to_local(S[:, 0])
        G = np.stack([(Sl @ m0) / eps, (Sl @ l0) / eps])                  # 2×6
        D = np.array([[m0 @ R @ m0, m0 @ R @ l0], [l0 @ R @ m0, l0 @ R @ l0]])
        A = np.kron(Mo.T, np.eye(2)) - np.kron(np.eye(6), D)              # vec(W M − D W) = A·vec(W)
        W = np.linalg.solve(A, G.reshape(-1, order="F")).reshape(2, 6, order="F")
        # вдоль кольца: частицы с отклонениями и спином n(z0) = n0 + W z0
        s0 = n0[None, :] + (W.T @ np.array([m0, l0])) * eps[:, None]      # (6, 3) лок.
        s0 /= np.linalg.norm(s0, axis=1, keepdims=True)
        rows, S, P = self.turn(Z, self.to_global(s0)[:, None, :], path=True)
        basis = base["basis"]                                             # (n_rows, 3, 3): n0, m0, l0 глобальные
        Sj = P[:, :, 0, :]                                                # (6, n_rows, 3)
        Aj = np.stack([np.einsum("knj,nj->nk", Sj, basis[:, 1]), np.einsum("knj,nj->nk", Sj, basis[:, 2])], axis=1)
        Aj = Aj / eps[None, None, :]                                      # (n_rows, 2, 6)
        Bj = (rows - base["rows"][None]) / eps[:, None, None]             # (6, n_rows, 6) → B_j = (6×6)ᵀ
        Bj = np.transpose(Bj, (1, 2, 0))                                  # (n_rows, 6 коорд., 6 возмущ.)
        Wj = np.einsum("nak,nkc->nac", Aj, np.linalg.inv(Bj))
        dj = Wj[:, :, 5]                                                  # (n_rows, 2): по m0_j, l0_j
        dvec = dj[:, 0, None] * basis[:, 1] + dj[:, 1, None] * basis[:, 2]
        return dict(base=base, W=W, M=Mo, D=D, G=G, Wj=Wj, d=dvec, d2=np.sum(dj ** 2, axis=1))

    def deviation_at_plane(self, lin, Z, S):
        """Отклонение спина от инвариантной оси n(z) = n0 + W·z на плоскости (строки track/track_bpm — до удара ВЧ, t —
        путь оборота): W, базис и орбита — последней строки linear(). Z (..., 6), S (..., 3) глобальные → (α, β)."""
        Wl = lin["Wj"][-1]
        bas = lin["base"]["basis"][-1]                                    # n0, m0, l0 на плоскости (глобальные)
        wz = (np.asarray(Z) - lin["base"]["rows"][-1]) @ Wl.T
        return np.asarray(S) @ bas[1] - wz[..., 0], np.asarray(S) @ bas[2] - wz[..., 1]

    def polarization(self, lin=None, co=None):
        """Соколов–Тернов и Дербенев–Кондратенко по изгибам. lin — итог linear() (иначе считается по co).
        Лептоны (e±, μ±): c_ST ×q²·(m_e/m)², γ по своей массе. Адроны: τ = ∞, P = nan, lepton=False (самополяризация
        излучением ничтожна, P = 92,4 % — для g ≈ 2); ось n0, ν и d² — как у всех."""
        lin = lin if lin is not None else self.linear(co)
        base = lin["base"]
        nj = base["basis"][:, 0]                                          # n0 по строкам (глоб.)
        dj = lin["d"]
        n_mag = len(self.h)
        V = _velocity(base["rows"][None], self.ax, self.u, self.v)[0]
        ax0, u0, v0 = self.start
        Vin = np.concatenate([_velocity(base["co"][None], ax0, u0, v0), V[:-1]])[:n_mag]
        Vout = V[:n_mag]
        b = np.cross(Vin, Vout)
        bn = np.linalg.norm(b, axis=1)
        b = np.where(bn[:, None] > 0, b / np.where(bn[:, None] > 0, bn[:, None], 1.0), 0.0)
        nin = np.concatenate([self.to_global(base["n0"])[None], nj[:-1]])[:n_mag]
        n_mid = 0.5 * (nin + nj[:n_mag]); n_mid /= np.linalg.norm(n_mid, axis=1, keepdims=True)
        din = np.concatenate([dj[-1:], dj[:-1]])[:n_mag]
        d_mid = 0.5 * (din + dj[:n_mag])
        s_hat = 0.5 * (Vin + Vout); s_hat /= np.linalg.norm(s_hat, axis=1, keepdims=True)
        w = self.L * self.h ** 3
        ns = np.einsum("ij,ij->i", n_mid, s_hat)
        d2 = np.einsum("ij,ij->i", d_mid, d_mid)
        num = np.sum(w * np.einsum("ij,ij->i", b, n_mid - d_mid))
        den = np.sum(w * (1 - 2.0 / 9.0 * ns ** 2 + 11.0 / 18.0 * d2))
        I3 = float(np.sum(w))
        extra = dict(I3=I3, nu=base["nu"], n0=base["n0"], d2_max=float(np.max(d2)),
                     d2_weighted=float(np.sum(w * d2) / I3), lepton=is_lepton(self.particle))
        if not extra["lepton"]:                                           # адрон: самополяризации нет (см. шапку)
            return dict(P_ST=math.nan, tau_ST=math.inf, P_DK=math.nan, tau_DK=math.inf, tau_dep=math.inf, **extra)
        g5 = _gam(self.E, self._pp) ** 5
        cst = C_ST if self._pp is None else C_ST * self.particle.charge ** 2 * (ME_MEV / self.particle.mass_mev) ** 2
        rate_st = cst * g5 * I3 / self.C
        rate_dk = cst * g5 * den / self.C
        rate_dep = cst * g5 * float(np.sum(w * 11.0 / 18.0 * d2)) / self.C
        return dict(P_ST=P_ST, tau_ST=1.0 / rate_st, P_DK=-P_ST * num / den, tau_DK=1.0 / rate_dk,
                    tau_dep=(1.0 / rate_dep if rate_dep > 0 else math.inf), **extra)


# ---------------------------------------------------------------- резонансная деполяризация (модель за оборот)
def depolarizer_model(nu0, f0, n_turns, kick_rad, freq_hz, sigma_delta=0.0, nus=0.0, n_part=1, seed=1,
                      sweep_hz_per_turn=0.0, ag=None, beta2=1.0):
    """Спин за оборот: поворот вокруг n0 = вертикали на 2π·ν(δ), ν(δ) = ν0·(1 + δ) (плоское кольцо, ν = aγ);
    деполяризатор — тонкий удар радиальным полем: скорость поворачивается по вертикали на θ_k·cos(2π f_k t), спин —
    вокруг радиальной оси на (1 + aγ)·θ (aγ = Gγ своей частицы; у адрона ν(δ) = ν0·(1 + β²δ) — beta2 = β², так как
    dγ/γ = β²·dp/p; у электрона β² = 1). δ — синхротронное движение с частотой ν_s и амплитудой ~σδ (гауссов
    ансамбль, случайные фазы). freq_hz — начальная частота, sweep_hz_per_turn — Гц за оборот.
    Возврат dict: P_y по оборотам (средняя вертикальная проекция), частота по оборотам."""
    rng = np.random.default_rng(seed)
    ag = nu0 if ag is None else ag
    S = np.zeros((n_part, 3)); S[:, 1] = 1.0                            # (x, y, s): вертикальный спин
    amp = np.abs(rng.normal(0.0, sigma_delta, n_part)) if sigma_delta else np.zeros(n_part)
    ph = rng.uniform(0, 2 * math.pi, n_part)
    Py = np.empty(n_turns); fr = np.empty(n_turns)
    phase = 0.0                                                         # фаза деполяризатора — интеграл частоты
    for t in range(n_turns):
        d = amp * np.cos(2 * math.pi * nus * t + ph)
        mu = 2 * math.pi * nu0 * (1.0 + (d if beta2 == 1.0 else beta2 * d))
        c, s = np.cos(mu), np.sin(mu)                                     # поворот вокруг y: (x, s)
        x = c * S[:, 0] + s * S[:, 2]; z = -s * S[:, 0] + c * S[:, 2]
        S[:, 0], S[:, 2] = x, z
        f = freq_hz + sweep_hz_per_turn * t
        fr[t] = f
        a = (1.0 + ag * (1.0 + (d if beta2 == 1.0 else beta2 * d))) * kick_rad * math.cos(phase)
        phase += 2 * math.pi * f / f0
        ca, sa = np.cos(a), np.sin(a)                                     # поворот вокруг x (радиальная ось): (y, s)
        y = ca * S[:, 1] - sa * S[:, 2]; z = sa * S[:, 1] + ca * S[:, 2]
        S[:, 1], S[:, 2] = y, z
        Py[t] = float(np.mean(S[:, 1]))
    return dict(Py=Py, freq=fr)


def froissart_stora(eps, alpha):
    """P_f/P_i при пересечении изолированного резонанса силы ε со скоростью α = d(ν − ν_r)/dθ (θ = 2π·оборот);
    ν = Gγ своей частицы — α по fs_crossing_rate."""
    return 2.0 * math.exp(-math.pi * eps * eps / (2.0 * alpha)) - 1.0
