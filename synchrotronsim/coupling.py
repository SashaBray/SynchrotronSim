# -*- coding: utf-8 -*-
"""Связанная линейная оптика: нормальные моды (Рипкен/Вольский), разложение Эдвардса–Тенга (Саган–Рубин),
RDT связи f1001/f1010 в каждой строке, связанная дисперсия, собственные эмиттансы (инструмент 6 обзора).

Всё строится по матрицам машины — `ring_analysis.transfer_matrices` (трекинг ядра около замкнутой орбиты),
поэтому учтены любые источники связи: скью-градиенты, крены магнитов (геометрия ядра), вертикальная орбита в
секступолях (feed-down) и т. п. Ничего не линеаризуется по силе связи.

НОРМАЛЬНЫЕ МОДЫ. Собственные векторы v поперечного блока M[:4, :4]; из пары (λ, λ*) берётся вектор со знаком
Крейна Im(vᴴ·S·v) > 0 и нормируется vᴴ·S·v = 2i (S — симплектическая форма). Тогда без связи
v = (√β, (i − α)/√β)·e^{iφ}, λ = e^{+2πiν}. Мода I — «x-подобная», II — «y-подобная» (по симплектическому весу).
Вдоль кольца v(s) = R(s)·v(0):
    β_kx = |v_k,x|², β_ky = |v_k,y|²,  α_kx = −Re(v̄_k,x·v_k,px),  φ_I = arg v_I,x,  φ_II = arg v_II,y
(функции Мэйса–Рипкена в нормировке Вольского; частица — z = Re Σ_k √(2J_k)·v_k·e^{iθ_k}).

ЭДВАРДС–ТЕНГ (Саган, Рубин, PRST-AB 2, 074001): матрица оборота в строке T = V·U·V⁻¹,
V = [[γI, C], [−C̄, γI]], γ² + det C = 1, U = diag(A, B); A, B — блоки Куранта–Снайдера (моды a, b).
t = Tr(T_xx − T_yy), H = T_xy + T̄_yx, γ = √(½ + ½·√(t²/(t² + 4·det H))), C = −H·sgn t/(γ·√(t² + 4·det H)).

RDT СВЯЗИ (f1001 — разностный, f1010 — суммарный) — ТОЧНО в той форме, в какой их даёт анализ пооборотных
данных (`spectral.rdt_from_lines`): линия моды II в нормированном сигнале x против главной линии y (и мода I в y).
Сигнал z_u = (u − i(α_u·u + β_u·p_u))/√β_u — с β, α той же нормировки, что у анализа (по умолчанию — Рипкена
доминирующей моды: β_Ix, α_Ix для x и β_IIy, α_IIy для y). Тогда
    f1001 = −conj(i·z_x(v_II) / (2·z_y(v_II))),   f1010 = −conj(z_x(v̄_II) / (−2i·conj z_y(v_II))),
а в y: f0110 = −conj(i·z_y(v_I)/(2·z_x(v_I))) (= f̄1001 в первом порядке). В первом порядке по скью-градиенту
они совпадают с `rdt.driving_terms` (h10010, h10100) — это и проверяется.

СОБСТВЕННЫЕ ЭМИТТАНСЫ — метод Чао: `ring_analysis.isr_diffusion_matrix` + `equilibrium_moments` на кольце с
излучением (mean) и ВЧ; εy машины с ошибками — это мода «y» собственных эмиттансов.
"""
import math

import numpy as np

import ring_analysis as ra

S4 = np.array([[0.0, 1.0, 0.0, 0.0], [-1.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0], [0.0, 0.0, -1.0, 0.0]])
S2 = np.array([[0.0, 1.0], [-1.0, 0.0]])


# ---------------------------------------------------------------- нормальные моды
def normal_modes(M):
    """Моды поперечного блока: dict(vI, vII (нормированные, фаза: v_I,x и v_II,y вещественны > 0), nuI, nuII
    (дробные, (0, 1)), wI (доля x моды I), wII (доля y моды II)). Неустойчивость — ValueError."""
    m = np.asarray(M, float)[:4, :4]
    # |λ| ≠ 1 — неустойчивость лишь сверх численной несимплектичности самой матрицы (разности), как ra.eigen_tunes
    tol = max(1e-9, 10.0 * float(np.max(np.abs(m.T @ S4 @ m - S4))))
    lam, vec = np.linalg.eig(m)
    modes = []
    used = set()
    for k in range(4):
        if k in used:
            continue
        c = int(np.argmin(np.abs(lam - np.conj(lam[k])) + (np.arange(4) == k) * 1e9))
        used.update((k, c))
        if abs(lam[k].imag) < 1e-14:
            raise ValueError(f"вещественное собственное число {lam[k]:.6g}: мода неустойчива (целый/полуцелый резонанс)")
        v = vec[:, k]
        kr = (np.conj(v) @ S4 @ v).imag
        lk = lam[k]
        if kr < 0:
            v, lk, kr = np.conj(v), np.conj(lk), -kr
        v = v * math.sqrt(2.0 / kr)
        wx = abs((np.conj(v[:2]) @ S2 @ v[:2]).imag); wy = abs((np.conj(v[2:]) @ S2 @ v[2:]).imag)
        nu = (float(np.angle(lk)) / (2 * math.pi)) % 1.0
        if abs(abs(lk) - 1.0) > tol:
            raise ValueError(f"|λ| = {abs(lk):.8f} ≠ 1 сверх несимплектичности {tol:.1e}: мода неустойчива")
        modes.append(dict(v=v, nu=nu, wx=wx / (wx + wy)))
    if len(modes) != 2:
        raise ValueError("не две пары собственных чисел")
    a, b = sorted(modes, key=lambda q: -q["wx"])
    vI = a["v"] * np.exp(-1j * np.angle(a["v"][0]))
    vII = b["v"] * np.exp(-1j * np.angle(b["v"][2]))
    return dict(vI=vI, vII=vII, nuI=a["nu"], nuII=b["nu"], wI=a["wx"], wII=1.0 - b["wx"])


def _bar(m):
    """Симплектически сопряжённая 2×2: S·mᵀ·Sᵀ = [[d, −b], [−c, a]] (по стопке)."""
    out = np.empty_like(m)
    out[..., 0, 0] = m[..., 1, 1]; out[..., 1, 1] = m[..., 0, 0]
    out[..., 0, 1] = -m[..., 0, 1]; out[..., 1, 0] = -m[..., 1, 0]
    return out


def edwards_teng(T):
    """Разложение Эдвардса–Тенга матрицы оборота (стопка (n, 4, 4) или одна 4×4).
    Возврат dict: gamma, C (n, 2, 2), A, B (блоки мод), betaa, alphaa, betab, alphab, offdiag (контроль ‖U_xy‖)."""
    T = np.asarray(T, float)
    one = T.ndim == 2
    T = T[None] if one else T
    Mx, m, n, Ny = T[:, :2, :2], T[:, :2, 2:4], T[:, 2:4, :2], T[:, 2:4, 2:4]
    H = m + _bar(n)
    t = np.trace(Mx, axis1=1, axis2=2) - np.trace(Ny, axis1=1, axis2=2)
    dH = np.linalg.det(H)
    disc = t * t + 4.0 * dH
    if np.any(disc <= 0):
        raise ValueError("t² + 4·det H ≤ 0: машина у разностного резонанса, разложение Эдвардса–Тенга не существует")
    g = np.sqrt(0.5 + 0.5 * np.sqrt(t * t / disc))
    sg = np.where(t >= 0, 1.0, -1.0)
    C = -H * (sg / (g * np.sqrt(disc)))[:, None, None]
    I2 = np.eye(2)[None]
    V = np.zeros_like(T); Vi = np.zeros_like(T)
    V[:, :2, :2] = g[:, None, None] * I2; V[:, 2:, 2:] = g[:, None, None] * I2
    V[:, :2, 2:] = C; V[:, 2:, :2] = -_bar(C)
    Vi[:, :2, :2] = g[:, None, None] * I2; Vi[:, 2:, 2:] = g[:, None, None] * I2
    Vi[:, :2, 2:] = -C; Vi[:, 2:, :2] = _bar(C)
    U = Vi @ T @ V
    A, B = U[:, :2, :2], U[:, 2:, 2:]
    out = dict(gamma=g, C=C, A=A, B=B, offdiag=np.max(np.abs(U[:, :2, 2:]), axis=(1, 2)))
    for nm, X in (("a", A), ("b", B)):
        cmu = 0.5 * np.trace(X, axis1=1, axis2=2)
        smu = np.sign(X[:, 0, 1]) * np.sqrt(np.clip(1.0 - cmu * cmu, 0.0, None))
        out["beta" + nm] = X[:, 0, 1] / smu
        out["alpha" + nm] = (X[:, 0, 0] - X[:, 1, 1]) / (2.0 * smu)
    if one:
        out = {k: v[0] for k, v in out.items()}
    return out


def _z(v, beta, alpha, i):
    """Нормированная комплексная координата плоскости (i = 0 — x, 2 — y) на векторе v (…, 4)."""
    return (v[..., i] - 1j * (alpha * v[..., i] + beta * v[..., i + 1])) / np.sqrt(beta)


def coupling_rdts(VI, VII, bx, ax, by, ay):
    """f1001, f1010 (в x, по моде II) и f0110, f1010y (в y, по моде I) — как их даёт rdt_from_lines."""
    zxII, zyII = _z(VII, bx, ax, 0), _z(VII, by, ay, 2)
    zxIIc = _z(np.conj(VII), bx, ax, 0)
    zxI, zyI = _z(VI, bx, ax, 0), _z(VI, by, ay, 2)
    zyIc = _z(np.conj(VI), by, ay, 2)
    return dict(f1001=-np.conj(1j * zxII / (2 * zyII)), f1010=-np.conj(zxIIc / (-2j * np.conj(zyII))),
                f0110=-np.conj(1j * zyI / (2 * zxI)), f1010y=-np.conj(zyIc / (-2j * np.conj(zxI))))


# ---------------------------------------------------------------- оптика по кольцу
def coupled_optics(ring, orbit=None, R=None, norm="ripken", et=True):
    """Связанная оптика в строках track_elements (строка j = выход элемента j; последняя — снова плоскость).

    norm — нормировка сигналов RDT связи: "ripken" (β, α доминирующей моды) или dict(betax, alphax, betay,
    alphay) — массивы по строкам. Возврат dict: s, nuI, nuII, betaIx, betaIy, betaIIx, betaIIy, alphaIx,
    alphaIIy, phiI, phiII (рад, развёрнутые), f1001, f1010, f0110, f1010y, etax, etay, etaxp, etayp,
    при et — gamma, betaa, betab, alphaa, alphab, C (по строкам), et_offdiag; closed_orbit, R, modes,
    VI, VII (векторы мод по строкам, (n+1, 4) complex)."""
    if R is None:
        orbit, R, _ = ra.transfer_matrices(ring, orbit=orbit)
    R = np.asarray(R, float)
    md = normal_modes(R[-1])
    T4 = R[:, :4, :4]
    VI = T4 @ md["vI"]; VII = T4 @ md["vII"]
    out = dict(s=np.append(np.asarray(ring.s_out, float), ring.circumference), nuI=md["nuI"], nuII=md["nuII"],
               closed_orbit=orbit, R=R, modes=md, VI=VI, VII=VII)
    out["betaIx"] = np.abs(VI[:, 0]) ** 2; out["betaIy"] = np.abs(VI[:, 2]) ** 2
    out["betaIIx"] = np.abs(VII[:, 0]) ** 2; out["betaIIy"] = np.abs(VII[:, 2]) ** 2
    out["alphaIx"] = -np.real(np.conj(VI[:, 0]) * VI[:, 1])
    out["alphaIIy"] = -np.real(np.conj(VII[:, 2]) * VII[:, 3])
    out["phiI"] = np.unwrap(np.angle(VI[:, 0])); out["phiII"] = np.unwrap(np.angle(VII[:, 2]))
    if norm == "ripken":
        bx, ax, by, ay = out["betaIx"], out["alphaIx"], out["betaIIy"], out["alphaIIy"]
    else:
        bx, ax, by, ay = (np.asarray(norm[k], float) for k in ("betax", "alphax", "betay", "alphay"))
    out.update(coupling_rdts(VI, VII, bx, ax, by, ay))
    M = R[-1]
    D0 = np.linalg.solve(np.eye(4) - M[:4, :4], M[:4, 5])
    D = np.einsum("nij,j->ni", R[:, :4, :4], D0) + R[:, :4, 5]
    out["etax"], out["etaxp"], out["etay"], out["etayp"] = D[:, 0], D[:, 1], D[:, 2], D[:, 3]
    if et:
        Ri = np.linalg.inv(T4)
        O = T4 @ T4[-1][None] @ Ri                             # оборот, начатый в строке
        e = edwards_teng(O)
        out.update(gamma=e["gamma"], C=e["C"], betaa=e["betaa"], betab=e["betab"], alphaa=e["alphaa"],
                   alphab=e["alphab"], et_offdiag=float(np.max(e["offdiag"])))
    return out


# ---------------------------------------------------------------- первый порядок, сближение частот
def closest_tune_approach(ring=None, opt=None, nodes=4):
    """|C⁻| первого порядка по скью-источникам: |(1/2π)·Σ Ks·L·√(βxβy)·e^{i[(φx − φy) − 2πΔ·s/C]}|,
    Δ = νx − νy − p (p — ближайшее целое). Источники — rdt.node_optics (скью-градиенты, feed-down от орбиты)."""
    from synchrotronsim import rdt
    if opt is None:
        opt = rdt.node_optics(ring, nodes=nodes)
    p = round(opt["nux"] - opt["nuy"])
    dlt = opt["nux"] - opt["nuy"] - p
    ph = (opt["psix"] - opt["psiy"]) - 2 * math.pi * dlt * opt["s"] / opt["circumference"]
    c = np.sum(opt["Ks"] * opt["w"] * np.sqrt(opt["betax"] * opt["betay"]) * np.exp(1j * ph)) / (2 * math.pi)
    return dict(cminus=float(abs(c)), cminus_complex=complex(c), delta=float(dlt), p=int(p))


# ---------------------------------------------------------------- собственные эмиттансы
def eigen_emittances(ring_rad, orbit):
    """(εx, εy, εz) собственные (Чао) на кольце с излучением mean и ВЧ около 6D-орбиты orbit."""
    M, B = ra.isr_diffusion_matrix(ring_rad, orbit)
    _S, em = ra.equilibrium_moments(M, B)
    return np.asarray(em, float)
