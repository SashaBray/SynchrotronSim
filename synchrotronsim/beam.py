# -*- coding: utf-8 -*-
"""Многочастичные пучки для трекинга (инструмент 2 обзора «потери и время жизни», 2026-11-27).

  matched_gaussian(M, n, emittances, orbit, seed) — согласованный с кольцом гауссов пучок по собственным модам
      матрицы оборота M (6×6 или 4×4): связь плоскостей учтена, моды — по симплектическому весу (как
      ring_analysis.eigen_tunes). Состояние частицы z = orbit + Re Σ_k 2·√J_k·e^{iφ_k}·v_k, J_k ~ Exp(ε_k),
      φ_k ~ U[0, 2π), v_k — собственный вектор с нормировкой Im(v̄ᵀ·J·v) = 1. Тогда J_k = |v̄_kᵀ·J·z|² — обычное
      действие (x = √(2Jβ)·cos φ), и ε_k = ⟨J_k⟩ — rms-эмиттанс моды (|Im λ(Σ·J)| матрицы вторых моментов).
      До 2026-11-30 амплитуда была √(2J): пучок выходил с rms-эмиттансом ε/2 (σ меньше в √2).
  twiss_gaussian(n, twiss, emit_x, emit_y, sigma_delta, sigma_t, center, seed) — пучок по параметрам Твисса в
      плоскости (без связи): инжектируемый пучок из бустера/канала, не согласованный с кольцом.
  from_sdds(path) — частицы из файла elegant (x xp y yp t p) → канонические состояния ядра (нужен elegant).

Состояние ядра — (x, px, y, py, t, δ): px, py — канонические (поперечный импульс / p0), t — путь c·t, м."""
import os

import numpy as np

C_LIGHT = 299792458.0


def _J(n):
    J = np.zeros((n, n))
    for i in range(0, n, 2):
        J[i, i + 1], J[i + 1, i] = 1.0, -1.0
    return J


def symplectic_form(M):
    """Форма J, которую сохраняет матрица оборота (MᵀJM ≈ J): блоки (x, px), (y, py), (t, δ) со знаком +, у 6×6 —
    и вариант с −J₂ в продольном блоке (t ядра — путь с запаздыванием; знак пары зависит от определения t).
    Берётся та, у которой невязка меньше."""
    M = np.asarray(M, float)
    n = M.shape[0]
    J = _J(n)
    if n == 6:
        Jm = J.copy(); Jm[4:, 4:] *= -1.0
        if np.linalg.norm(M.T @ Jm @ M - Jm) < np.linalg.norm(M.T @ J @ M - J):
            J = Jm
    return J


def eigenmodes(M):
    """Собственные моды матрицы оборота: [(λ, v)] — по моде на плоскость в порядке x, y[, z]; v нормирован так,
    что Im(v̄ᵀ·J·v) = 1 (знак Крейна положительный; J — symplectic_form(M)). Тогда у частицы z (от орбиты)
    действие моды J_k = |v̄_kᵀ·J·z|² (x = √(2Jβ)·cos φ). Плоскость моды — по симплектическому весу пары координат."""
    M = np.asarray(M, float)
    n = M.shape[0]
    if n not in (4, 6) or M.shape != (n, n):
        raise ValueError("матрица оборота 4×4 или 6×6")
    J = symplectic_form(M)
    lam, vec = np.linalg.eig(M)
    up = [k for k in range(n) if lam[k].imag > 0]
    if len(up) != n // 2:
        raise ValueError("неустойчивая мода (вещественные собственные значения) — согласованного пучка нет")
    modes = []
    for k in up:
        v = vec[:, k]
        w = (np.conj(v) @ J @ v).imag
        if w < 0:                                          # знак Крейна: берём сопряжённую пару
            v, lam_k, w = np.conj(v), np.conj(lam[k]), -w
        else:
            lam_k = lam[k]
        v = v / np.sqrt(w)
        weights = [abs((np.conj(v[i:i + 2]) @ J[:2, :2] @ v[i:i + 2]).imag) for i in range(0, n, 2)]
        modes.append((int(np.argmax(weights)), lam_k, v))
    planes = [p for p, _, _ in modes]
    if sorted(planes) != list(range(n // 2)):
        raise ValueError("моды не разделяются по плоскостям (сильная связь) — задайте эмиттансы мод явно")
    modes.sort(key=lambda t: t[0])
    return [(lam_k, v) for _, lam_k, v in modes]


def matched_gaussian(M, n, emittances, orbit=None, seed=0):
    """Согласованный гауссов пучок: emittances — (εx, εy) или (εx, εy, εz) rms-эмиттансы мод (м·рад; εz = σδ·σt по
    продольной моде, м). orbit — центр (замкнутая орбита, 6 чисел; None — нули). Для 4×4 δ и t = орбите."""
    modes = eigenmodes(M)
    k = len(modes)
    eps = np.asarray(emittances, float)
    if eps.shape != (k,):
        raise ValueError(f"нужно {k} эмиттанса(ов) по модам матрицы {2 * k}×{2 * k}")
    g = np.random.default_rng(seed)
    z = np.zeros((int(n), 2 * k))
    for (lam_k, v), e in zip(modes, eps):
        J = g.exponential(e, size=int(n)) if e > 0 else np.zeros(int(n))
        phi = g.uniform(0.0, 2.0 * np.pi, size=int(n))
        z += np.real(2.0 * np.sqrt(J)[:, None] * np.exp(1j * phi)[:, None] * v[None, :])
    out = np.zeros((int(n), 6))
    if orbit is not None:
        out[:] = np.asarray(orbit, float)[:6]
    out[:, :2 * k] += z
    return out


def twiss_gaussian(n, twiss, emit_x, emit_y, sigma_delta=0.0, sigma_t=0.0, center=None, seed=0):
    """Гауссов пучок по Твиссу в плоскости (плоскости не связаны): twiss — dict(betax, alphax, betay, alphay[,
    etax, etapx, etay, etapy]); emit — геометрические эмиттансы (м·рад), σδ, σt (путь c·t, м). Дисперсия
    добавляет η·δ к x и η'·δ к px. center — смещение центра пучка (6 чисел)."""
    g = np.random.default_rng(seed)
    n = int(n)
    out = np.zeros((n, 6))
    for (b, a, e), (i, ip) in (((twiss["betax"], twiss.get("alphax", 0.0), emit_x), (0, 1)),
                               ((twiss["betay"], twiss.get("alphay", 0.0), emit_y), (2, 3))):
        u = g.standard_normal(n) * np.sqrt(e * b)
        up = (g.standard_normal(n) * np.sqrt(e / b)) - a / b * u
        out[:, i], out[:, ip] = u, up
    d = g.standard_normal(n) * sigma_delta
    out[:, 5] = d
    out[:, 4] = g.standard_normal(n) * sigma_t
    out[:, 0] += twiss.get("etax", 0.0) * d; out[:, 1] += twiss.get("etapx", 0.0) * d
    out[:, 2] += twiss.get("etay", 0.0) * d; out[:, 3] += twiss.get("etapy", 0.0) * d
    if center is not None:
        out += np.asarray(center, float)[:6]
    return out


def from_sdds(path, p_central_mev=None):
    """Частицы elegant (столбцы x, xp, y, yp, t, p; p — βγ) → состояния ядра. δ = p/p0 − 1, p0 — параметр pCentral
    файла (или p_central_mev); px = xp·(1+δ)/√(1+xp²+yp²) (канонический импульс при наклоне xp = dx/ds);
    t → путь c·(t − ⟨t⟩), м. Нужен elegant (sdds2stream)."""
    import elegant_diag as ed
    cols = ed.columns(os.path.abspath(path), ["x", "xp", "y", "yp", "t", "p"])
    x, xp, y, yp, t, p = (np.asarray(cols[k], float) for k in ("x", "xp", "y", "yp", "t", "p"))
    if p_central_mev is not None:
        p0 = float(p_central_mev) / 0.51099895069
    else:
        p0 = float(ed.parameters(os.path.abspath(path), ["pCentral"])["pCentral"])
    d = p / p0 - 1.0
    s = np.sqrt(1.0 + xp * xp + yp * yp)
    return np.column_stack([x, xp * (1 + d) / s, y, yp * (1 + d) / s, C_LIGHT * (t - t.mean()), d])
