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


BEAM_KINDS = ("gaussian", "twiss", "matched", "particles", "file")


def from_spec(spec: dict, ring=None, orbit=None, seed: int = 0):
    """Пучок опыта по описанию (Experiment.beam) → состояния ядра (n, 6) у плоскости старта:
      {"kind": "gaussian", "n": N, "sigma": [σx, σpx, σy, σpy, σt, σδ]}            — независимые гауссы вокруг орбиты
      {"kind": "twiss", "n": N, "emit_x": εx, "emit_y": εy, "sigma_delta": σδ, "sigma_t": σt[, "twiss": {…}]}
                                     — по Твиссу (не задан — Твисс кольца у старта; у линии — её twiss0/периодический)
      {"kind": "matched", "n": N, "emittances": [εx, εy(, εz)]}                     — согласованный по модам оборота
      {"kind": "particles", "states": [[x, px, y, py, t, δ], …]}                     — явные частицы (смещения от орбиты)
      {"kind": "file", "path": "beam.h5"}                                            — openPMD (exchange.read_openpmd)
    orbit — центр (замкнутая орбита/вход линии; None — нули); "offset" (6 чисел) — сдвиг центра пучка (инжекция)."""
    s = dict(spec)
    kind = s.get("kind", "gaussian")
    if kind not in BEAM_KINDS:
        raise ValueError(f"пучок: kind {kind!r}; допустимы {BEAM_KINDS}")
    c = np.zeros(6) if orbit is None else np.asarray(orbit, float).reshape(6).copy()
    if s.get("offset") is not None:
        c = c + np.asarray(s["offset"], float).reshape(6)
    seed = int(s.get("seed", seed))
    if kind == "gaussian":
        sig = np.asarray(s.get("sigma", [0.0] * 6), float).reshape(6)
        return c + np.random.default_rng(seed).standard_normal((int(s["n"]), 6)) * sig
    if kind == "twiss":
        tw = s.get("twiss")
        if tw is None:
            if ring is None:
                raise ValueError("пучок twiss: задайте twiss или кольцо")
            import ring_analysis as ra
            t = ra.twiss(ring)
            if ra.is_line(ring):                           # линия: пучок — у СТАРТА (её twiss0); строка [-1] — финиш
                t0 = t["twiss0"]
                tw = dict(betax=float(t0["beta_x"]), alphax=float(t0["alpha_x"]), betay=float(t0["beta_y"]),
                          alphay=float(t0["alpha_y"]), etax=float(t0.get("eta_x", 0.0)),
                          etapx=float(t0.get("eta_xp", 0.0)), etay=float(t0.get("eta_y", 0.0)),
                          etapy=float(t0.get("eta_yp", 0.0)))
            else:                                          # кольцо: плоскость конца оборота = старт
                tw = dict(betax=float(t["betax"][-1]), alphax=float(t["alphax"][-1]), betay=float(t["betay"][-1]),
                          alphay=float(t["alphay"][-1]), etax=float(t["etax"][-1]), etapx=float(t["etaxp"][-1]),
                          etay=float(t["etay"][-1]), etapy=float(t["etayp"][-1]))
        return twiss_gaussian(int(s["n"]), tw, float(s["emit_x"]), float(s["emit_y"]), float(s.get("sigma_delta", 0)),
                              float(s.get("sigma_t", 0)), center=c, seed=seed)
    if kind == "matched":
        if ring is None:
            raise ValueError("пучок matched: нужно кольцо (матрица оборота)")
        import ring_analysis as ra
        em = list(s["emittances"])
        dims = 6 if len(em) == 3 else 4
        co = ra.closed_orbit(ring, dims=dims) if orbit is None else c
        _, M = ra.one_turn_matrix(ring, orbit=co)
        M = M if dims == 6 else M[:4, :4]
        return matched_gaussian(M, int(s["n"]), em, orbit=c, seed=seed)
    if kind == "particles":
        Z = np.asarray(s["states"], float).reshape(-1, 6)
        return c + Z
    from .exchange import read_openpmd
    Z, meta = read_openpmd(s["path"], energy_mev=s.get("energy_mev"))
    if ring is not None and meta.get("particle") is not None:     # частица файла ≠ частица кольца — предупредить
        from .particles import of_ring
        pf, pr = meta["particle"], of_ring(ring)
        if (pf.mass_mev, pf.charge) != (pr.mass_mev, pr.charge):
            import warnings
            warnings.warn(f"пучок {s['path']}: частица файла {pf.name} (m = {pf.mass_mev} МэВ, q = {pf.charge:g}), а "
                          f"кольца — {pr.name}; состояния взяты как есть", stacklevel=2)
    return np.asarray(Z, float) + (c if s.get("relative") else 0.0)


def from_sdds(path, p_central_mev=None, particle=None):
    """Частицы elegant (столбцы x, xp, y, yp, t, p; p — βγ) → состояния ядра. δ = p/p0 − 1, p0 — параметр pCentral
    файла (или p_central_mev); px = xp·(1+δ)/√(1+xp²+yp²) (канонический импульс при наклоне xp = dx/ds);
    t → путь c·(t − ⟨t⟩), м. particle — частица (synchrotronsim.particles; None — электрон): βγ elegant — в единицах
    её массы (p_central_mev → βγ = p0c/m). Нужен elegant (sdds2stream)."""
    import elegant_diag as ed
    cols = ed.columns(os.path.abspath(path), ["x", "xp", "y", "yp", "t", "p"])
    x, xp, y, yp, t, p = (np.asarray(cols[k], float) for k in ("x", "xp", "y", "yp", "t", "p"))
    if p_central_mev is not None:
        if particle is None:
            p0 = float(p_central_mev) / 0.51099895069
        else:
            from .particles import get as _get
            p0 = float(p_central_mev) / _get(particle).mass_mev
    else:
        p0 = float(ed.parameters(os.path.abspath(path), ["pCentral"])["pCentral"])
    d = p / p0 - 1.0
    s = np.sqrt(1.0 + xp * xp + yp * yp)
    return np.column_stack([x, xp * (1 + d) / s, y, yp * (1 + d) / s, C_LIGHT * (t - t.mean()), d])
