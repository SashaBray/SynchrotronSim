# -*- coding: utf-8 -*-
"""Коррекция оптики по матрице отклика орбиты (LOCO-ступень наладки) — на матрицах переноса.

Матрица отклика замкнутой орбиты (ORM) «корректор → BPM» обычно меряется разностями: на каждый корректор
и плоскость — поиск замкнутой орбиты (2·Nкорр поисков на матрицу; на реш. 26 — минуты). Здесь она строится
из матриц переноса около замкнутой орбиты ЗА ОДИН пакет трекинга (ra.transfer_matrices):

  R_k — перенос 4×4 (x, px, y, py) от плоскости старта до строки k (= ВЫХОД элемента k; последняя строка —
  полный оборот: сверено — кик элемента c впервые виден в строке c); M = R_N — оборот;
  O_k = R_k·M·R_k⁻¹ — оборот, начатый в строке k. Кик u в строке k (выход корректора) замыкает орбиту
  z_k = (I − O_k)⁻¹·u; в строке b: z_b = R_b·R_k⁻¹·z_k при b ≥ k и R_b·R_k⁻¹·(z_k − u) при b < k.

Кик корректора распределён по его длине L (body_kicker: θ/N на срез) ⇒ эквивалент — θ в центре, т.е. на
выходе u = (θ·L/2, θ) в своей плоскости. Это линейный отклик около орбиты — то же, что разности замкнутых
орбит с малым киком (сверено тестом), но в сотни раз дешевле. Связь плоскостей (Rxy, Ryx) — из полных 4×4.

Коррекция (как LOCO в режиме «оптика под модель»): вектор m = [Rxx, Ryy] (диагональ) и c = [Rxy, Ryx]
(связь); якобианы ∂m/∂Δk₁ квадруполей и ∂c/∂k_s скью-обмоток — разностями на идеальной машине (кэш);
Δk = −J⁺·(m − m₀) с обрезкой сингулярных чисел, несколько итераций с доводкой орбиты между ними.
Без diag — идеализация: ORM без шума и ошибок калибровки BPM/корректоров. С diag (diagnostics.Diag) ORM —
ИЗМЕРЕННАЯ: G·O·E + шум, и подгонка совместная, как в LOCO: Δk₁ квадруполей + калибровки BPM g (x, y) и
корректоров e (x, y); оценки ĝ, ê передаются приборам (оператор пересчитывает показания и уставки).
Совместная система строится по структуре (столбцы калибровок — строки/столбцы m₀), без плотной матрицы.
"""
import hashlib
import os
import pickle

import numpy as np

import orbit_correct as oc
import ring_analysis as ra

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "workspace", "results")


def orm(ring, co, corr, rows, lengths, eps=ra.FD_EPS):
    """ORM замкнутой 4D-орбиты около co: dict(xx, xy, yx, yy) формы (len(rows), len(corr)) [м/рад].
    corr — индексы корректоров (элементы), rows — строки track_elements точек наблюдения, lengths — длины
    корректоров (кик в центре). xy — отклик y на горизонтальный кик, yx — x на вертикальный."""
    _, R, _ = ra.transfer_matrices(ring, orbit=np.asarray(co, float), eps=eps)
    T = R[:, :4, :4]
    M = T[-1]
    I4 = np.eye(4)
    rows = np.asarray(rows, int)
    Tb = T[rows]                                               # (nb, 4, 4)
    out = {k: np.zeros((len(rows), len(corr))) for k in ("xx", "xy", "yx", "yy")}
    for j, (c, L) in enumerate(zip(corr, lengths)):
        k = int(c)                                             # строка выхода корректора (строка j = выход элемента j)
        Rk = T[k]; Rki = np.linalg.inv(Rk)
        Ok = Rk @ M @ Rki
        A = np.linalg.inv(I4 - Ok)
        before = rows < k
        for plane, u in (("x", np.array([0.5 * L, 1.0, 0.0, 0.0])), ("y", np.array([0.0, 0.0, 0.5 * L, 1.0]))):
            zk = A @ u
            w = Rki @ zk
            wb = Rki @ (zk - u)
            Z = np.einsum("bij,j->bi", Tb, w)
            Z[before] = np.einsum("bij,j->bi", Tb[before], wb)
            if plane == "x":
                out["xx"][:, j] = Z[:, 0]; out["xy"][:, j] = Z[:, 2]
            else:
                out["yx"][:, j] = Z[:, 0]; out["yy"][:, j] = Z[:, 2]
    return out


def vec(o):
    """Векторы наблюдаемых: диагональ m = [Rxx, Ryy] и связь c = [Rxy, Ryx]."""
    return np.concatenate([o["xx"].ravel(), o["yy"].ravel()]), np.concatenate([o["xy"].ravel(), o["yx"].ravel()])


def setup(ideal, corr_step=5, quad_kinds=("quad",), skew_step=4):
    """Выборка для LOCO на идеальном кольце: корректоры (каждый corr_step-й kicker), BPM (все kind=monitor,
    иначе выходы всех магнитов), квадруполи-ручки (kind ∈ quad_kinds), скью-ручки (каждый skew_step-й из них —
    скью-обмотка на квадруполе: у реш. 26 отдельных скью-квадруполей нет)."""
    corr = oc.corrector_indices(ideal)[::corr_step]
    mon = [i for i, k in enumerate(ideal.kinds) if k == "monitor"] or list(range(ideal.n_mag))
    quads = [i for i, k in enumerate(ideal.kinds) if k in quad_kinds]
    mags = ideal.mags
    return dict(corr=corr, rows=np.array(mon, int), lengths=[float(mags[c].L) for c in corr],
                quads=quads, skews=quads[::skew_step], k1=np.array([float(mags[q].k1) for q in quads]))


def _key(ideal, sel, extra):
    h = hashlib.sha1(repr((ideal.n_mag, round(ideal.circumference, 9), ideal.nsl, sorted(ideal.nsl_dev.items()),
                           list(sel["corr"]), list(sel["rows"]), list(sel["quads"]), list(sel["skews"]), extra))
                     .encode()).hexdigest()[:12]
    return h


def jacobians(ideal, sel, lattice, dk=1e-4, dks=1e-4, rebuild=False, cache_dir=None):
    """Якобианы на идеальной машине: Jq = ∂m/∂Δk₁ (квадруполи, DK), Js = ∂c/∂k_s (скью, DSK) и m₀, c₀.
    Кэш workspace/results/loco_tm_exp{N}_{ключ}.pkl (ключ — машина, срезы, выборка)."""
    path = os.path.join(cache_dir or RES, f"loco_tm_exp{lattice}_{_key(ideal, sel, (dk, dks))}.pkl")
    if os.path.exists(path) and not rebuild:
        with open(path, "rb") as f:
            out = pickle.load(f)
        out["path"] = path
        return out
    ideal.apply_perturb()
    co = ra.closed_orbit(ideal, dims=4)
    m0, c0 = vec(orm(ideal, co, sel["corr"], sel["rows"], sel["lengths"]))
    Jq = np.zeros((m0.size, len(sel["quads"])))
    for i, q in enumerate(sel["quads"]):
        ideal.apply_perturb(dks=[(q, dk)])
        m, _ = vec(orm(ideal, ra.closed_orbit(ideal, dims=4), sel["corr"], sel["rows"], sel["lengths"]))
        Jq[:, i] = (m - m0) / dk
    Js = np.zeros((c0.size, len(sel["skews"])))
    for i, q in enumerate(sel["skews"]):
        ideal.apply_perturb(dsks=[(q, dks)])
        _, c = vec(orm(ideal, ra.closed_orbit(ideal, dims=4), sel["corr"], sel["rows"], sel["lengths"]))
        Js[:, i] = (c - c0) / dks
    ideal.apply_perturb()
    out = dict(Jq=Jq, Js=Js, m0=m0, c0=c0, sel=sel)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as f:
        pickle.dump(out, f)
    out["path"] = path
    return out


def _gain_solver(jd, rcond):
    """Решатель совместной подгонки p = [Δk₁ (nq), g_x (nb), g_y (nb), e_x (nc), e_y (nc)] по невязке r = m − m₀
    диагональных блоков ORM: m ≈ m₀ + Jq·Δk + (∂m/∂g)·g + (∂m/∂e)·e, где ∂m_xx[i,j]/∂g_x,i = ∂m_xx[i,j]/∂e_x,j =
    m₀xx[i,j] (так же y). Столбцы калибровок нормированы к медианной норме столбца Jq (иначе обрезка сингулярных
    чисел зависит от единиц). Обрезка как у pinv(J, rcond): собственные числа JᵀJ ниже rcond²·λmax отброшены.
    Вырождение «все g +δ, все e −δ» (не видно в ORM) уходит в обрезку. Кэш в jd (на процесс)."""
    key = ("_gain", float(rcond))
    if key in jd:
        return jd[key]
    sel, Jq = jd["sel"], jd["Jq"]
    nb, nc, nq = len(sel["rows"]), len(sel["corr"]), Jq.shape[1]
    X = jd["m0"][:nb * nc].reshape(nb, nc); Y = jd["m0"][nb * nc:].reshape(nb, nc)
    Jx = Jq[:nb * nc].reshape(nb, nc, nq); Jy = Jq[nb * nc:].reshape(nb, nc, nq)
    wq = float(np.median(np.linalg.norm(Jq, axis=0)))
    sgx, sgy = wq / np.linalg.norm(X, axis=1), wq / np.linalg.norm(Y, axis=1)
    sex, sey = wq / np.linalg.norm(X, axis=0), wq / np.linalg.norm(Y, axis=0)
    n = nq + 2 * nb + 2 * nc
    o_gx, o_gy, o_ex, o_ey = nq, nq + nb, nq + 2 * nb, nq + 2 * nb + nc
    N = np.zeros((n, n))
    N[:nq, :nq] = Jq.T @ Jq
    N[:nq, o_gx:o_gy] = np.einsum("ijc,ij->ci", Jx, X) * sgx
    N[:nq, o_gy:o_ex] = np.einsum("ijc,ij->ci", Jy, Y) * sgy
    N[:nq, o_ex:o_ey] = np.einsum("ijc,ij->cj", Jx, X) * sex
    N[:nq, o_ey:] = np.einsum("ijc,ij->cj", Jy, Y) * sey
    N[o_gx:o_gy, o_gx:o_gy] = np.diag(np.sum(X * X, axis=1) * sgx ** 2)
    N[o_gy:o_ex, o_gy:o_ex] = np.diag(np.sum(Y * Y, axis=1) * sgy ** 2)
    N[o_ex:o_ey, o_ex:o_ey] = np.diag(np.sum(X * X, axis=0) * sex ** 2)
    N[o_ey:, o_ey:] = np.diag(np.sum(Y * Y, axis=0) * sey ** 2)
    N[o_gx:o_gy, o_ex:o_ey] = X * X * sgx[:, None] * sex[None, :]
    N[o_gy:o_ex, o_ey:] = Y * Y * sgy[:, None] * sey[None, :]
    N = np.triu(N) + np.triu(N, 1).T
    lam, V = np.linalg.eigh(N)
    keep = lam > (rcond ** 2) * lam.max()
    Vk, lk = V[:, keep], lam[keep]

    def solve(r):
        rx = r[:nb * nc].reshape(nb, nc); ry = r[nb * nc:].reshape(nb, nc)
        b = np.concatenate([Jq.T @ r, np.sum(X * rx, axis=1) * sgx, np.sum(Y * ry, axis=1) * sgy,
                            np.sum(X * rx, axis=0) * sex, np.sum(Y * ry, axis=0) * sey])
        q = Vk @ ((Vk.T @ b) / lk)
        return (q[:nq], q[o_gx:o_gy] * sgx, q[o_gy:o_ex] * sgy, q[o_ex:o_ey] * sex, q[o_ey:] * sey)
    jd[key] = solve
    return solve


def correct(ring, resp, jd, thx, thy, co, iters=3, rcond_q=1e-2, rcond_s=1e-2, skew=True, tune=None, orbit_sel=None,
            orbit_rcond=1e-2, diag=None):
    """LOCO на машине (кольцо в состоянии после коррекции орбиты: базовые возмущения + кики thx/thy).
    Итерация: ORM около орбиты → Δk₁ = −Jq⁺·(m − m₀), k_s = −Js⁺·(c − c₀) → базовые DK/DSK → SVD-доводка орбиты
    (→ коррекция тюнов семействами tune, если дана). Возврат dict(co, thx, thy, dk, ks, rel_m, rel_c, nu) —
    rel_m/rel_c: относительная невязка диагонали/связи |m−m₀|/|m₀| до и после; co=None — орбита потерялась.
    diag — реальные приборы: ORM измеряется (калибровки, шум), подгонка совместная с калибровками (_gain_solver),
    оценки уходят в diag.calibrate; орбита — по показаниям BPM (resp = sub_resp в мониторах, orbit_sel — позиции
    мониторов), тюн — с шумом. rel_m/rel_c — по ИСТИННОЙ ORM (оценка оптики, не то, что видит подгонка)."""
    sel = jd["sel"]
    if diag is not None:
        if not np.array_equal(np.asarray(sel["rows"]), diag.rows):
            raise ValueError("loco.correct(diag=…): строки LOCO (sel['rows']) должны совпадать с мониторами diag.rows")
        cpos = [diag.corr.index(c) for c in sel["corr"]]
        gsolve = _gain_solver(jd, rcond_q)
        Pq = None
    else:
        Pq = np.linalg.pinv(jd["Jq"], rcond=rcond_q)
    Ps = np.linalg.pinv(jd["Js"], rcond=rcond_s) if skew else None
    base0 = list(ring._perturb)
    dk = np.zeros(len(sel["quads"])); ks = np.zeros(len(sel["skews"]))
    rel_m, rel_c = [], []
    kf = kd = 0.0
    nu = np.full(2, np.nan)

    def base():
        b = base0 + [("DK", q, float(v)) for q, v in zip(sel["quads"], dk) if v]
        if skew:
            b += [("DSK", q, float(v)) for q, v in zip(sel["skews"], ks) if v]
        if tune is not None and (kf or kd):
            b += [("DK", j, kf) for j in tune["F"]] + [("DK", j, kd) for j in tune["D"]]
        return b
    for it in range(iters + 1):
        o = orm(ring, co, sel["corr"], sel["rows"], sel["lengths"])
        m, c = vec(o)
        rel_m.append(float(np.linalg.norm(m - jd["m0"]) / np.linalg.norm(jd["m0"])))
        rel_c.append(float(np.linalg.norm(c) / np.linalg.norm(jd["m0"])))
        if it == iters:
            break
        if diag is None:
            dk = dk - Pq @ (m - jd["m0"])
        else:                                                  # измеренная ORM → Δk₁ + калибровки
            m, c = vec(diag.orm_meas(o, cpos))
            xk, gx, gy, ex, ey = gsolve(m - jd["m0"])
            dk = dk - xk
            diag.calibrate(gx, gy, ex, ey, cpos)
        if skew:
            ks = ks - Ps @ (c - jd["c0"])
        ring.set_base(base())
        co, thx, thy = oc.refine(ring, resp, thx, thy, co[:4], iters=3, rcond=orbit_rcond, sel=orbit_sel, diag=diag)
        if co is None:
            return dict(co=None, thx=thx, thy=thy, dk=dk, ks=ks, rel_m=rel_m, rel_c=rel_c, nu=nu)
        if tune is not None:
            nu = oc.frac_tunes(ring, co)
            if np.all(np.isfinite(nu)):
                if diag is not None:
                    nu = diag.tune(nu)
                d = np.linalg.solve(tune["J"], tune["target"] - nu)
                kf += float(d[0]); kd += float(d[1])
                ring.set_base(base())
                co, thx, thy = oc.refine(ring, resp, thx, thy, co[:4], iters=2, rcond=orbit_rcond, sel=orbit_sel,
                                         diag=diag)
                if co is None:
                    return dict(co=None, thx=thx, thy=thy, dk=dk, ks=ks, rel_m=rel_m, rel_c=rel_c, nu=nu)
    nu = oc.frac_tunes(ring, co)
    return dict(co=co, thx=thx, thy=thy, dk=dk, ks=ks, rel_m=rel_m, rel_c=rel_c, nu=nu)
