# -*- coding: utf-8 -*-
"""Аналитические матрицы элементов и их перемножение — механизм анализа установки, как в elegant.

Отличие от `ring_analysis`: там матрицы снимаются разностями по ТРЕКИНГУ, здесь — считаются ФОРМУЛАМИ
для каждого элемента и перемножаются вдоль линии. Это даёт мгновенную линейную оптику, производные по
параметрам (матрицы отклика) и разложение «кто во что вносит», а заодно независимую проверку интегратора:
матрица — точное решение, трекинг — его приближение с конечным числом срезов.

Соглашения — elegant (проверено по matrix_output): z = (x, x′, y, y′, s, δ), пятая координата — ПУТЬ
(у дрейфа R56 = 0), K1 > 0 фокусирует по x, края изгиба — тонкие линзы tan(E)/ρ (edge_order = 1),
секступоли и октуполи в первом порядке — дрейфы. Матрицы симплектичны с формой, у которой продольная
сопряжённая пара — (−s, δ) (следствие того, что пятая координата — путь, а не время). На опорной орбите канонический импульс ядра совпадает
с наклоном, поэтому матрицы сравнимы с `ring_analysis` напрямую.

НОВОЕ ПРОТИВ elegant — СТЫКИ. В SynchrotronSim элементы соединены модифицированными дрейфами: частица
летит по прямой от выходной грани одного элемента до входной грани другого, а грани могут быть НЕ
параллельны (боксовая модель, повороты установки, неидеальная геометрия). Такое отображение не линейное,
а АФФИННОЕ: z → R·z + C. Поэтому линия собирается из пар (C, R), а замкнутая орбита получается из C:
x_замк = (I − R)⁻¹·C — то есть тот же механизм сразу даёт искажение орбиты от рассогласований.

Пример:
  py -3.14 ring_matrix.py twiss           # оптика кольца по матрицам
  py -3.14 ring_matrix.py check           # сверка с матрицами из трекинга
"""
import math, argparse
import numpy as np

import ring_analysis as ra
import matrix_tracker as mt


# ============================================================================ матрицы элементов
def _foc_block(k2, L):
    """Блок 2×2 фокусирующего участка: k2 = k² (>0 фокус, <0 дефокус, 0 дрейф). Возврат (c, s, c′, s′),
    где c = cos(kL) либо ch(kL), s = sin(kL)/k либо sh(kL)/k, и производные по длине."""
    if k2 > 1e-14:
        k = math.sqrt(k2)
        return math.cos(k * L), math.sin(k * L) / k, -k2 * math.sin(k * L) / k, math.cos(k * L)
    if k2 < -1e-14:
        k = math.sqrt(-k2)                              # дефокус: R21 = +k·sh(kL) = −k²·sh/k
        return math.cosh(k * L), math.sinh(k * L) / k, -k2 * math.sinh(k * L) / k, math.cosh(k * L)
    return 1.0, L, 0.0, 1.0


def drift(L):
    R = np.eye(6); R[0, 1] = L; R[2, 3] = L
    return R


def quad(L, K1, K1v=None):
    """Толстый квадруполь: K1 > 0 — фокус по x. K1v (вертикальный градиент) по умолчанию = K1."""
    K1v = K1 if K1v is None else K1v
    R = np.eye(6)
    R[0, 0], R[0, 1], R[1, 0], R[1, 1] = _foc_block(K1, L)
    R[2, 2], R[2, 3], R[3, 2], R[3, 3] = _foc_block(-K1v, L)
    return R


def sector_body(L, h, K1):
    """Тело секторного изгиба с градиентом: кривизна h = 1/ρ, K1 — нормальный градиент.
    Горизонтально работает kx² = h² + K1 (слабая фокусировка изгиба), вертикально ky² = −K1."""
    R = np.eye(6)
    kx2 = h * h + K1
    c, s, cp, sp = _foc_block(kx2, L)
    R[0, 0], R[0, 1], R[1, 0], R[1, 1] = c, s, cp, sp
    R[2, 2], R[2, 3], R[3, 2], R[3, 3] = _foc_block(-K1, L)
    if h:
        # дисперсия: частный интеграл по изогнутой орбите; путь — симплектически сопряжённые члены
        if abs(kx2) > 1e-14:
            d16 = h * (1 - c) / kx2
            d56 = h * h * (L - s) / kx2
        else:
            d16 = h * L * L / 2
            d56 = h * h * L ** 3 / 6
        R[0, 5] = d16; R[1, 5] = h * s
        R[4, 0] = h * s; R[4, 1] = d16; R[4, 5] = d56
    return R


def edge(kedge, kedge_v=None):
    """Тонкая краевая линза грани изгиба: x′ += k·x, y′ −= k_v·y (k = tan(E)/ρ, edge_order = 1).
    k_v — вертикальный коэффициент с фриндж-поправкой tg(E−ψ)/ρ (HGAP/FINT); по умолчанию = k (жёсткий край)."""
    R = np.eye(6); R[1, 0] = kedge; R[3, 2] = -(kedge if kedge_v is None else kedge_v)
    return R


def edge_kv(m, i, d=0.0):
    """Вертикальный коэффициент краевой линзы грани i (1 — вход, 2 — выход) при δ: tg(E−ψ/(1+δ))/ρ,
    ровно как в теле ядра (matrix_tracker._edge_kv); без фринджа (ψ=0) — горизонтальный kEdge_i."""
    k = getattr(m, f"kEdge{i}")
    psi = getattr(m, f"psi{i}", 0.0)
    return mt._edge_kv(getattr(m, f"edge{i}"), psi, m.rinv, k, d) if psi else k


def _edges(m):
    """Входная и выходная краевые линзы магнита (с вертикальной фриндж-поправкой, если она задана)."""
    return edge(m.kEdge1, edge_kv(m, 1)), edge(m.kEdge2, edge_kv(m, 2))


def _edges_fs(m):
    """Краевые линзы изгиба с FSE (Element::body_sector при fse ≠ 0): kE·fs, верт. tg(E − ψ·fs)/ρ·fs, fs = 1 + fse."""
    fs = 1.0 + float(getattr(m, "fse", 0.0) or 0.0)
    out = []
    for i in (1, 2):
        k = getattr(m, f"kEdge{i}")
        psi = getattr(m, f"psi{i}", 0.0) * fs
        kv = mt._edge_kv(getattr(m, f"edge{i}"), psi, m.rinv, k, 0.0) * fs
        out.append(edge(k * fs, kv))
    return out[0], out[1]


def _sector_gen(m, h):
    """Генератор (A, c) связанного тела изгиба: скью ks, линейный полином (множитель 1 + h·x), FSE — поле ×fs,
    постоянная сила −fse·h (геометрия неподвижна). Линеаризация около z = 0 — как кики коррекции."""
    ks = float(getattr(m, "ks", 0.0) or 0.0)
    B0, B1, A0, A1 = _mp_linear(m)
    fse = float(getattr(m, "fse", 0.0) or 0.0)
    A = np.zeros((6, 6))
    A[0, 1] = A[2, 3] = 1.0
    if not fse:                                         # = путь element_matrix (связанное тело без FSE)
        A[1, 0] = -(h * h + m.k1) - B1 - B0 * h; A[1, 5] = h; A[1, 2] = -ks + A1
        A[3, 2] = m.k1 + B1; A[3, 0] = -ks + A1 + A0 * h
        A[4, 0] = h
        return A, np.array([0.0, -B0, 0.0, A0, 0.0, 0.0])
    fs = 1.0 + fse
    A[1, 0] = -fs * (h * h + m.k1 + B1 + B0 * h); A[1, 5] = h; A[1, 2] = -fs * (ks - A1)
    A[3, 2] = fs * (m.k1 + B1); A[3, 0] = fs * (-ks + A1 + A0 * h)
    A[4, 0] = h
    return A, np.array([0.0, -fse * h - fs * B0, 0.0, fs * A0, 0.0, 0.0])


def solenoid(L, ks):
    """Линейная матрица соленоида (δ = 0): k = ks/2, φ = 2kL; π = (px + k·y, py − k·x) вращается на φ —
    линеаризация тела ядра body_solenoid (жёсткий край входит: канонические координаты)."""
    k = 0.5 * float(ks)
    R = np.eye(6)
    if k == 0.0:
        R[0, 1] = R[2, 3] = L
        return R
    c, s_ = math.cos(2 * k * L), math.sin(2 * k * L)
    for col in range(4):
        z = np.zeros(4); z[col] = 1.0
        x, px, y, py = z
        pix, piy = px + k * y, py - k * x
        x1 = x + (pix * s_ + piy * (1 - c)) / (2 * k)
        y1 = y + (piy * s_ - pix * (1 - c)) / (2 * k)
        pix1, piy1 = pix * c + piy * s_, piy * c - pix * s_
        R[:4, col] = [x1, pix1 - k * y1, y1, piy1 + k * x1]
    return R


def _abs_path(C, R, m):
    """Карта, линеаризованная по запаздыванию τ от опорной частицы, → на абсолютный путь line_matrices (5-я
    координата — путь от плоскости, у входа элемента опорная частица имеет t = s_in): τ = t − s_in, поэтому
    C ← C − s_in·R[:, 4] + s_in·e₄ (строка пути не меняется: R[4, 4] = 1). Без зависимости от τ — без изменений."""
    s = float(getattr(m, "lens_s", 0.0) or 0.0)
    if s:
        e4 = np.zeros(6); e4[4] = 1.0
        C = C - s * R[:, 4] + s * e4
    return C, R


def lens_affine(m, L):
    """(C, R) линзы (Element::body_lens): срезы дрейф·удар·дрейф, удар линеаризован там, куда пришла опорная частица
    (смещённая линза даёт дипольный удар — он в C, вместе с путём L)."""
    import lens_field as lf
    p = m.lens
    n = max(1, int(getattr(m, "lens_nsl", 1) or 1)) if L > 0 else 1
    z, R = np.zeros(6), np.eye(6)
    frac = 1.0 / n if L > 0 else 1.0
    for _ in range(n):
        if L > 0:
            D = drift(L / n / 2); z, R = D @ z, D @ R
        kx, ky = lf.kick(p, z[0], z[2], z[4])
        J = lf.kick_jacobian(p, z[0], z[2], z[4])
        Kk = np.eye(6)
        Kk[1, [0, 2, 4]] += frac * J[0]; Kk[3, [0, 2, 4]] += frac * J[1]
        z = z.copy(); z[1] += frac * kx; z[3] += frac * ky
        R = Kk @ R
        if L > 0:
            D = drift(L / n / 2); z, R = D @ z, D @ R
    return z + np.array([0.0, 0.0, 0.0, 0.0, L, 0.0]), R


def _mp_linear(m):
    """Линейная часть полинома мультиполей (Bₙ + i·Aₙ, n = 0, 1): (B0, B1, A0, A1). Порядки n ≥ 2 в точке
    опорной орбиты линейного вклада не дают (как секступоль/октуполь)."""
    if not getattr(m, "mp_on", False):
        return 0.0, 0.0, 0.0, 0.0
    B, A = list(getattr(m, "mpB", ()) or ()), list(getattr(m, "mpA", ()) or ())
    g = lambda v, n: float(v[n]) if n < len(v) else 0.0
    return g(B, 0), g(B, 1), g(A, 0), g(A, 1)


def _affine_flow(A, c, L):
    """Точное решение z′ = A·z + c на длине L (z — 6 координат): (C, R) = (∫e^{A(L−s)}ds·c, e^{AL})."""
    from scipy.linalg import expm
    G = np.zeros((7, 7)); G[:6, :6] = A * L; G[:6, 6] = c * L
    E = expm(G)
    return E[:6, 6].copy(), E[:6, :6].copy()


def _body_affine(A, c, L):
    """(C, R) тела с генератором A и постоянной силой c. Столбец δ у R — производная по δ ВМЕСТЕ с перекрёстным
    членом «кик × δ» (дрейф по наклону px/(1+δ), сила кика от δ не зависит — как тела ядра), разностью по δ."""
    C, R = _affine_flow(A, c, L)
    if np.any(c):
        h = 1e-6
        Cd = []
        for d in (h, -h):
            Ad = A.copy(); Ad[0, 1] = Ad[2, 3] = 1.0 / (1.0 + d)
            Cd.append(_affine_flow(Ad, c + d * A[:, 5], L)[0])
        R[:5, 5] = (Cd[0][:5] - Cd[1][:5]) / (2 * h)      # δ — параметр (сила A[:, 5]·δ), строка δ — тождество
    return C, R


def _with_kick(CR, m):
    """Кик коррекции hkick/vkick на выходе тела (тела со своей физикой и изгиб — как Element::withKick/body C++)."""
    C, R = CR
    hk = float(getattr(m, "hkick", 0.0) or 0.0); vk = float(getattr(m, "vkick", 0.0) or 0.0)
    if hk or vk:
        C = C.copy(); C[1] += hk; C[3] += vk
    return C, R


def matter_momentum(m, particle=None, design_mev=None):
    """Средняя потеря импульса в веществе (Element::body_matter без шума) — функция P1(P0) от P0 = 1 + δ на входе, или
    None (вещества нет). Как ядро: matter_dedx > 0 (МэВ/м, ионизационная, любая частица) — ΔE = dedx·t, направление
    прежнее, P1 = √((√(p0c²P0² + m²) − ΔE)² − m²)/p0c; иначе экспонента тормозного p → p·e^{−t/X0} — только у e±
    (у прочих ядро требует matter_dedx или matter_decay = 0 — здесь ValueError). Возврат (вид, параметр):
    ("exp", f) — P1 = f·P0; ("dedx", (ΔE, p0c, m)) — по формуле выше."""
    pr = getattr(m, "params", None) or {}
    dedx = float(pr.get("matter_dedx", 0.0) or 0.0) if getattr(m, "kind", "matter") == "matter" else 0.0
    if dedx > 0.0:
        from synchrotronsim import particles as _pt
        p = _pt.get(particle)
        if not design_mev:
            raise ValueError("вещество с matter_dedx: нужна опорная энергия кольца (design_mev)")
        th = float(pr.get("matter_t", -1.0))
        thick = th if th >= 0 else float(getattr(m, "Leff", 0.0) or 0.0)
        return "dedx", (dedx * thick, float(design_mev), p.mass_mev)
    f = float(getattr(m, "matter_f", 1.0))
    if f == 1.0:
        return None
    if particle is not None:
        from synchrotronsim import particles as _pt
        if _pt.get(particle).mass_mev != _pt.M_E_MEV:
            raise ValueError("вещество: экспонента тормозного излучения e^{−t/X0} — только у e±; у прочих частиц "
                             "задайте matter_dedx (ионизационная, МэВ/м) или matter_decay = 0 (как ядро)")
    return "exp", f


def _dedx_P1(dE, pc, mass, P0=1.0):
    """P1(P0) ионизационной потери и производная dP1/dP0 = (E1/E0)·(P0/P1) (E — полные энергии)."""
    E0 = math.sqrt((pc * P0) ** 2 + mass * mass)
    E1 = E0 - dE
    if not (E1 > mass):
        raise ValueError("вещество: частица остановилась (dE/dx·t ≥ кинетической)")
    P1 = math.sqrt(E1 * E1 - mass * mass) / pc
    return P1, (E1 / E0) * (P0 / P1)


def element_matrix(m, particle=None, design_mev=None):
    """(C, R) элемента решётки SynchrotronSim по его физкоэффициентам.

    particle — частица кольца (synchrotronsim.particles; None — электрон), design_mev — опорный p0c: нужны сепаратору
    (поле q·E, масса) и веществу (ионизационная потеря matter_dedx; экспонента — только e±).

    ТОЛЬКО секторный режим ядра (SS_SECTOR=1). В боксовой модели грани изгиба ⊥ оси ящика, опорная орбита
    входит в них под углом θ/2, и телу соответствует другая матрица — здесь она не реализована. Ядро в секторном режиме:
    изгиб — край·тело·край, прямой мультиполь — толстая линза (секступоль/октуполь линейно = дрейф).
    Тело выбирается ПО ПОЛЮ, как в ядре (флаги sector/kick_sector), а не по виду: градиент K1 у секступоля,
    kicker или dq с θ0=0 — тоже толстая линза. Скью-квадруполь ks и линейная часть полинома мультиполей (n ≤ 1)
    дают связанную матрицу; дипольные кики (θ0 прямого элемента, hkick/vkick, B0/A0 полинома) — свободный член C
    (распределённо по длине у прямых тел, на выходе — у изгиба и тел со своей физикой, как в ядре)."""
    if not mt.SECTOR:
        raise RuntimeError("аналитические матрицы описаны для секторного режима ядра: нужен SS_SECTOR=1 "
                           "ДО импорта matrix_tracker")
    L = float(getattr(m, "Leff", 0.0) or 0.0)
    C = np.array([0.0, 0.0, 0.0, 0.0, L, 0.0])          # путь опорной частицы (пятая координата — абсолютная)
    mat = getattr(m, "mat", None)
    if mat is not None:                                 # матричный элемент: линейная часть (T — нелинейность)
        Cm, Rm, _ = mat
        return _with_kick((C + np.asarray(Cm, float), np.asarray(Rm, float).copy()), m)
    if getattr(m, "sol_ks", 0.0):                       # соленоид (связь x–y)
        return _with_kick((C, solenoid(L, m.sol_ks)), m)
    if getattr(m, "lens", None) is not None:            # линза-пучок / НЛ-линза
        return _with_kick(_abs_path(*lens_affine(m, L), m), m)
    if getattr(m, "bb6", None) is not None:             # 6D встречный: аффинная карта разностями двойника
        import lens_field as lf
        p = m.bb6

        def fz(z):                                      # z[4] — запаздывание пути (у Хираты z = −τ)
            z = np.asarray(z, float)
            d0 = drift(0.5 * L) @ z
            v = lf.bb6_map(p, [d0[0], d0[1], d0[2], d0[3], -d0[4], d0[5]])
            o = np.array([v[0], v[1], v[2], v[3], -v[4], v[5]])
            return drift(0.5 * L) @ o
        C0 = fz(np.zeros(6))
        R, h = np.eye(6), 1e-8
        for k in range(6):
            e = np.zeros(6); e[k] = h
            R[:, k] = (-fz(2 * e) + 8 * fz(e) - 8 * fz(-e) + fz(-2 * e)) / (12 * h)
        return _with_kick(_abs_path(C0 + np.array([0.0, 0.0, 0.0, 0.0, L, 0.0]), R, m), m)
    if getattr(m, "esep", None) is not None:            # сепаратор: опорная частица отклоняется — C; R — якобиан
        import lens_field as lf
        Ex, Ey, E0 = m.esep
        if particle is None:
            fz = lambda z: np.array(lf.esep_track(list(z), Ex, Ey, L, E0), float)
        else:                                           # частица кольца: масса и заряд (как Element::body_esep)
            from synchrotronsim import particles as _pt
            p_ = _pt.get(particle)
            fz = lambda z: np.array(lf.esep_track(list(z), Ex, Ey, L, E0, mass_mev=p_.mass_mev, charge=p_.charge),
                                    float)
        C0 = fz(np.zeros(6))
        R, h = np.eye(6), 1e-7
        for k in (0, 1, 2, 3, 5):
            e = np.zeros(6); e[k] = h
            R[:, k] = (-fz(2 * e) + 8 * fz(e) - 8 * fz(-e) + fz(-2 * e)) / (12 * h)
        return _with_kick((C0, R), m)
    mat_ = matter_momentum(m, particle, design_mev)
    if mat_ is not None and mat_[0] == "exp":           # вещество: дрейф, затем p → f·p (рассеяние — шум, не оптика)
        f = mat_[1]
        S = np.diag([1.0, f, 1.0, f, 1.0, f])
        C2 = C.copy(); C2[5] = f - 1.0
        return _with_kick((C2, S @ drift(L)), m)
    if mat_ is not None:                                # ионизационная: P1(P0), px, py ×P1/P0 (направление прежнее)
        P1, dP = _dedx_P1(*mat_[1])
        S = np.diag([1.0, P1, 1.0, P1, 1.0, dP])
        C2 = C.copy(); C2[5] = P1 - 1.0
        return _with_kick((C2, S @ drift(L)), m)
    hk = float(getattr(m, "hkick", 0.0) or 0.0); vk = float(getattr(m, "vkick", 0.0) or 0.0)
    ks = float(getattr(m, "ks", 0.0) or 0.0)
    B0, B1, A0, A1 = _mp_linear(m)
    th = float(getattr(m, "theta0", 0.0) or 0.0)
    if L <= 0:                                          # тонкий элемент
        if getattr(m, "mp_on", False):                  # тонкий мультиполь (body_thin): Δpx = −Re S + hkick, Δpy = Im S + vkick
            R = np.eye(6); R[1, 0] = -B1; R[1, 2] = A1; R[3, 0] = A1; R[3, 2] = B1
            return np.array([0.0, hk - B0, 0.0, vk + A0, 0.0, 0.0]), R
        # корректор нулевой длины (ящик): θ0 (у Python-кольца ring_cpp в нём уже hkick) и vkick
        return np.array([0.0, th, 0.0, vk, 0.0, 0.0]), drift(0.0)
    if getattr(m, "sector", False):                    # изгиб: h > 0 в рамке ядра (rho0 = −Leff/θ0)
        h = -m.theta0 / L
        if float(getattr(m, "fse", 0.0) or 0.0):        # FSE: поле ×(1+fse) при неподвижной геометрии (как ядро)
            e1, e2 = _edges_fs(m)
            Cb, Rb = _body_affine(*_sector_gen(m, h), L)
            Ct, Rt = compose(compose((np.zeros(6), e1), (Cb, Rb)), (np.zeros(6), e2))
            return _with_kick((C + Ct, Rt), m)
        e1, e2 = _edges(m)
        if not (ks or B0 or B1 or A0 or A1):
            R = e2 @ sector_body(L, h, m.k1) @ e1      # прежний путь (бит-в-бит)
            return _with_kick((C, R), m)
        # связанное тело: скью ks и линейный полином (с множителем кривизны 1 + h·x, как _body_sector_symplectic)
        A = np.zeros((6, 6))
        A[0, 1] = A[2, 3] = 1.0
        A[1, 0] = -(h * h + m.k1) - B1 - B0 * h; A[1, 5] = h; A[1, 2] = -ks + A1
        A[3, 2] = m.k1 + B1; A[3, 0] = -ks + A1 + A0 * h
        A[4, 0] = h
        Cb, Rb = _body_affine(A, np.array([0.0, -B0, 0.0, A0, 0.0, 0.0]), L)
        Ct, Rt = compose(compose((np.zeros(6), e1), (Cb, Rb)), (np.zeros(6), e2))
        return _with_kick((C + Ct, Rt), m)
    if getattr(m, "kick_sector", False):               # прямой мультиполь (кик-тело) — любого вида
        b0 = th + hk                                    # θ0 прямого элемента и кик коррекции — распределённо
        if not (ks or B0 or B1 or A0 or A1 or b0 or vk):
            if m.k1 or m.k1v:
                return C, quad(L, m.k1, m.k1v)          # прежний путь (бит-в-бит)
            return C, drift(L)                          # чистый секступоль/октуполь
        A = np.zeros((6, 6))
        A[0, 1] = A[2, 3] = 1.0
        A[1, 0] = -m.k1 - B1; A[1, 2] = -ks + A1
        A[3, 2] = m.k1v + B1; A[3, 0] = -ks + A1
        Cb, Rb = _body_affine(A, np.array([0.0, b0 / L - B0, 0.0, vk / L + A0, 0.0, 0.0]), L)
        return C + Cb, Rb
    if th or vk:                                        # корректор («ящик»): θ0 (с hkick у ring_cpp) и vkick — распределённо
        A = np.zeros((6, 6)); A[0, 1] = A[2, 3] = 1.0
        Cb, Rb = _body_affine(A, np.array([0.0, th / L, 0.0, vk / L, 0.0, 0.0]), L)
        return C + Cb, Rb
    return C, drift(L)                                  # выключенный элемент — дрейф


# ============================================================================ стыки (модифицированные дрейфы)
def junction_matrix(A, B):
    """(C, R) модифицированного дрейфа: прямой пролёт от выходной грани A до входной грани B.

    Грани заданы рамками (точка, ось, орт u, орт v). Частица летит из P = a + x·u_a + y·v_a по направлению
    n = (px·u_a + py·v_a + p_s·a_ax)/(1+δ) до плоскости ⊥ b_ax через b, затем координаты берутся в базисе B.
    На опорной орбите (x = px = 0, δ = 0) направление n не зависит от δ, поэтому столбец δ у стыка нулевой;
    зато при непараллельных гранях появляется НЕНУЛЕВОЙ свободный член C — наклон грани к опорной орбите.
    """
    aP, aAx, aU, aV = A.fr_out
    bP, bAx, bU, bV = B.fr_in
    if getattr(B, "same_plane_as_prev", False):
        t0 = 0.0
    else:
        den = float(bAx @ aAx)
        if abs(den) < 1e-12:
            raise ValueError("грани стыка почти параллельны оси пролёта")
        t0 = float(bAx @ (bP - aP)) / den
    Q0 = aP + t0 * aAx
    rel = Q0 - bP
    C = np.array([float(rel @ bU), float(aAx @ bU), float(rel @ bV), float(aAx @ bV), t0, 0.0])
    # производные пролёта: ∂t/∂x = −(b_ax·u_a)/(b_ax·a_ax), ∂t/∂px = −t0·(b_ax·u_a)/(b_ax·a_ax)
    den = float(bAx @ aAx) if t0 or not getattr(B, "same_plane_as_prev", False) else 1.0
    tx = -float(bAx @ aU) / den; ty = -float(bAx @ aV) / den
    R = np.zeros((6, 6))
    dP = {0: aU, 1: aU * t0, 2: aV, 3: aV * t0}          # ∂Q/∂z без члена вдоль оси
    dt = {0: tx, 1: t0 * tx, 2: ty, 3: t0 * ty}
    for j in range(4):
        dQ = dP[j] + dt[j] * aAx
        R[0, j] = float(dQ @ bU); R[2, j] = float(dQ @ bV)
        R[4, j] = dt[j]
    for j, e in ((1, aU), (3, aV)):                      # направление меняют только px, py
        R[1, j] = float(e @ bU); R[3, j] = float(e @ bV)
    # px₂ = (1+δ)·(n·u_b), а n от δ не зависит ⇒ у наклонной грани появляется столбец δ (он же C)
    R[1, 5] = float(aAx @ bU); R[3, 5] = float(aAx @ bV)
    R[4, 4] = 1.0; R[5, 5] = 1.0
    return C, R


# ============================================================================ сборка линии
def compose(first, second):
    """Композиция аффинных отображений: сначала first, затем second."""
    C1, R1 = first; C2, R2 = second
    return C2 + R2 @ C1, R2 @ R1


def tilt_matrix(psi):
    """Q(ψ): состояние в рамке элемента, повёрнутой на проектный крен ψ, → опорная рамка
    (x' = c·x − s·y, y' = s·x + c·y; так же импульсы) — как ring_cpp.CppRing.track_elements."""
    c, s_ = math.cos(psi), math.sin(psi)
    Q = np.eye(6)
    Q[0, 0] = Q[2, 2] = Q[1, 1] = Q[3, 3] = c
    Q[0, 2] = Q[1, 3] = -s_
    Q[2, 0] = Q[3, 1] = s_
    return Q


def _finish(ring):
    """Плоскость конца линии: у открытой линии — финиш (у CppRing — финиш его Python-описания), у кольца — старт."""
    fin = getattr(ring, "finish", None)
    if fin is None and ra.is_line(ring) and hasattr(ring, "_python_ring"):
        fin = getattr(ring._python_ring(), "finish", None)
    return fin if fin is not None else ring.plane


def _particle_kw(ring):
    """Частица и опорный p0c кольца для element_matrix (электрон — пусто: прежний путь бит в бит)."""
    from synchrotronsim import particles as _pt
    p = _pt.of_ring(ring)
    return dict(design_mev=getattr(ring, "design_mev", None),
                particle=None if (p.is_electron and p.charge == -1.0) else p)


def line_matrices(ring, engine=None):
    """Матрицы от точки наблюдения до выхода каждого магнита и за оборот. Строки — в опорной рамке (проектный
    крен магнита m.row_tilt снимается, как у строк трекинга). Возврат dict: C, R (n_mag+1, …), one_turn_C,
    one_turn_R, s.

    engine — "cpp" (C++-ядро: src/analytic_linear.h, единицы мс; по умолчанию у CppRing), "py" (этот Python-эталон)
    или None/"auto" (env SS_ANALYTIC=py|cpp, иначе cpp, если кольцо умеет). Элементы, которых C++ не знает (линзы-
    пучки, 6D встречный, сепаратор) и все ошибки — молча через эталон: результат и исключения те же."""
    if _use_cpp(ring, engine):
        r = _cpp_linear(ring)
        if r is not None:
            return r
    mags = ring.mags
    accC = np.zeros(6); accR = np.eye(6)
    Cs = np.empty((len(mags) + 1, 6)); Rs = np.empty((len(mags) + 1, 6, 6))
    prev = ring.plane
    pk = _particle_kw(ring)
    for j, m in enumerate(mags):
        accC, accR = compose((accC, accR), junction_matrix(prev, m))
        accC, accR = compose((accC, accR), element_matrix(m, **pk))
        Cs[j] = accC; Rs[j] = accR
        psi = float(getattr(m, "row_tilt", 0.0) or 0.0)
        if psi:
            Q = tilt_matrix(psi)
            Cs[j] = Q @ accC; Rs[j] = Q @ accR
        prev = m
    accC, accR = compose((accC, accR), junction_matrix(prev, _finish(ring)))   # линия — до финиша, кольцо — плоскость
    Cs[-1] = accC; Rs[-1] = accR
    et = float(getattr(ring, "end_tilt", 0.0) or 0.0)
    if et:                                              # финиш линии «по уровню» → опорная рамка
        Q = tilt_matrix(et)
        Cs[-1] = Q @ accC; Rs[-1] = Q @ accR
    return dict(C=Cs, R=Rs, one_turn_C=accC, one_turn_R=accR,
                s=np.append(ring.s_out, ring.circumference))


# ============================================================================ интегралы излучения
C_LIGHT = 299792458.0
MC2_MEV = 0.51099895069
C_GAMMA = 8.846273435551005e-5      # 4π·r_e/3/(m c²)³, м/ГэВ³ — потеря энергии (электрон; частица — lg.c_gamma)
C_Q = 3.8319402812e-13              # 55/(32√3)·ħ/(m c), м — квантовое возбуждение (электрон; частица — lg.c_q)


def radiation_integrals(ring, nodes=8, engine=None):
    """Интегралы излучения I1…I5 по АНАЛИТИЧЕСКОЙ оптике (без трекинга) и всё, что из них следует.

    Подынтегральные функции нужны ВНУТРИ изгибов, поэтому каждый изгиб проходится узлами Гаусса–Лежандра:
    для узла строится матрица от точки наблюдения (край + часть тела), по набору матриц обычным разбором
    получаются β, α, η, η′, и интегралы берутся квадратурой. У прямых элементов h = 0, и они не дают вклада.

        I1 = ∮ η·h ds            I2 = ∮ h² ds            I3 = ∮ |h|³ ds
        I4 = ∮ η·h·(h² + 2K₁) ds − Σ η·h²·tg(E) по граням       (краевой член)
        I5 = ∮ |h|³·H ds,  H = γη² + 2αηη′ + βη′²

    Изгиб с проектным креном ψ (TILT) гнёт в своей плоскости: η в формулах — дисперсия вдоль оси изгиба
    (c·ηx + s·ηy, узлы переведены в опорную рамку); I4 — в плоскость изгиба (y при |sin ψ| > |cos ψ|: I4y по ηy),
    квантовое возбуждение — по ВСЕМ изгибам в каждой плоскости: I5x = ∮|h|³Hx, I5y = ∮|h|³Hy (горизонтальный изгиб
    там, где ηy ≠ 0 после вертикального, возбуждает εy) — точно для ψ, кратных 90°. Наклонный изгиб (ψ не кратен 90°) связывает плоскости:
    U0, αc, Js = 2 + (I4x + I4y)/I2, σδ остаются верными (сумма декрементов не зависит от связи), а раздельные
    Jx, Jy, εx, εy несвязанной теории — нет: они NaN, coupled_bends = True; собственные эмиттансы и декременты
    связанной машины — ra.equilibrium_moments (по Чао) и ra.damping_from_matrix.

    ОГОВОРКА — краевой член I4 и ядро. Здесь I4 содержит краевой член −Σ η·h²·tg(E) (клин поля у наклонной грани,
    как elegant/MAD-X), а трекинг ядра излучает только в теле изгиба: грань — тонкая линза без излучения. Поэтому
    декременты по матрице оборота с излучением (ra.damping_from_matrix, ra.equilibrium_moments) соответствуют
    I4 БЕЗ краевого члена. У СИЛА-26 грани почти секторные: краевой член 2·10⁻⁵ при I4 = −0,133 (Jx 1,9321 против
    1,9320, εx 38,486 против 38,488 пм). У прямоугольных граней (E = θ/2) расхождение большое: на пробной решётке
    из 24 изгибов по 15° Jx = 1,006 здесь и 0,076 у ядра. Правка ядра — излучение клина грани (elegant: CSBEND
    с EDGE_ORDER и изл. в краевом поле) — не сделана.

    ЧАСТИЦА кольца (ring.particle; нет — электрон, числа прежние бит в бит): классический радиус r = q²·r_e·m_e/m и
    ƛ = ħ/mc ⇒ Cγ = 4πr/(3(mc²)³) = C_GAMMA·q²(m_e/m)⁴, Cq = 55/(32√3)·ƛ = C_Q·m_e/m; γ = E/m (E — полная энергия).
    Как ядро (matrix_core.h setRadiation): у не-электрона потеря точная, U0 = Cγ·E⁴·β0³·I2/(2π) (Лармор за время
    пролёта; формула elegant — при β = 1), декремент δ = Δp/p за оборот U0/(β0²E), T0 = C/(β0c) ⇒
    τ = 2·β0²E·T0/(J·U0); квантовая накачка в ядре — без β0 ⇒ εx, σδ² ×1/β0; Js = 2 + D + 1/γ² (ВЧ отдаёт энергию,
    импульс U0/v(δ) — член 1/γ², см. ниже). При β0 → 1 — обычные формулы. ОГОВОРКА: у ядра (как elegant) потеря
    Δp/p0 ∝ (1+δ)²; точная ∝ γ²(δ) дала бы в Js 2β² вместо 2 — разница 2/γ², существенна лишь при γ ~ 1, где СИ
    пренебрежимо.
    Удар ВЧ — |q|·V; η = αc − 1/γ², синхронная фаза по знаку η (ниже перехода — острая).

    Возврат dict: I1…I5 (I4, I5 — горизонталь), I4y, I5y, U0 (МэВ), Jx/Jy/Js, taux/tauy/taudelta (с),
    ex0, ey0 (м·рад; ey0 — от вертикальных изгибов), Sdelta0, alphac, coupled_bends, particle, gamma_t (1/√αc);
    при rf=dict(volt_mv, harmonic) —
    ещё eta = αc − 1/γ², Qs, phi_s (°, по знаку η — как longitudinal.bucket) и Sz0 (м). Открытая линия — ValueError.
    engine — как у line_matrices ("cpp" у CppRing по умолчанию; "py" — этот эталон)."""
    if ra.is_line(ring):                                # равновесие — свойство замкнутого кольца, у линии его нет
        raise ValueError("radiation_integrals: открытая линия — периодических функций Твисса и равновесного пучка нет; "
                         "интегралы излучения считаются только для кольца")
    if _use_cpp(ring, engine):
        r = _cpp_radiation(ring, nodes)
        if r is not None:
            return r
    mags = ring.mags
    pk = _particle_kw(ring)
    u_n, w_n = np.polynomial.legendre.leggauss(nodes)
    accC = np.zeros(6); accR = np.eye(6)
    prev = ring.plane
    Rn, wn, hn, kn, pn = [], [], [], [], []
    Re, fe, pe = [], [], []                             # грани изгибов: краевой член I4
    for m in mags:
        accC, accR = compose((accC, accR), junction_matrix(prev, m))
        L = float(getattr(m, "Leff", 0.0) or 0.0)
        th = float(getattr(m, "theta0", 0.0) or 0.0) if getattr(m, "sector", False) else 0.0   # излучают изгибы
        psi = float(getattr(m, "row_tilt", 0.0) or 0.0)                 # проектный крен: плоскость изгиба
        Q = tilt_matrix(psi) if psi else None
        if L > 0 and getattr(m, "nonzero", False) and th:
            h = -th / L
            e1 = _edges(m)[0]
            for uu, ww in zip(u_n, w_n):
                t = 0.5 * (uu + 1.0) * L
                Rb = sector_body(t, h, m.k1) @ e1 @ accR
                Rn.append(Rb if Q is None else Q @ Rb)
                wn.append(0.5 * ww * L); hn.append(h); kn.append(m.k1); pn.append(psi)
            if m.kEdge1:                                # −η·h·k_края на входной грани (k = tg(E)·h)
                Re.append(accR if Q is None else Q @ accR); fe.append(h * m.kEdge1); pe.append(psi)
        accC, accR = compose((accC, accR), element_matrix(m, **pk))
        if L > 0 and getattr(m, "nonzero", False) and th and m.kEdge2:
            Re.append(accR if Q is None else Q @ accR); fe.append((-th / L) * m.kEdge2); pe.append(psi)
        prev = m
    accC, accR = compose((accC, accR), junction_matrix(prev, ring.plane))
    if not Rn:
        raise RuntimeError("в кольце нет изгибающих элементов")
    n_n, n_e = len(Rn), len(Re)
    tw = ra.twiss_from_matrices(np.array(Rn + Re + [accR]), np.arange(n_n + n_e + 1), ring.circumference)
    w = np.array(wn); h = np.array(hn); k1 = np.array(kn)
    b, a = tw["betax"][:n_n], tw["alphax"][:n_n]
    eta, etap = tw["etax"][:n_n], tw["etaxp"][:n_n]
    psi_n, psi_e = np.array(pn), np.array(pe)
    tilted = bool(np.any(psi_n)) or bool(np.any(psi_e))
    if not tilted:                                      # плоская решётка — прежние формулы (бит-в-бит)
        i4_edge = float(np.sum(tw["etax"][n_n:n_n + n_e] * np.array(fe))) if n_e else 0.0
        H = (1.0 + a * a) / b * eta ** 2 + 2.0 * a * eta * etap + b * etap ** 2
        I = [float(np.sum(w * eta * h)), float(np.sum(w * h * h)), float(np.sum(w * np.abs(h) ** 3)),
             float(np.sum(w * eta * h * (h * h + 2.0 * k1))) - i4_edge,
             float(np.sum(w * np.abs(h) ** 3 * H))]
        i4y = i5y = 0.0
        coupled = False
    else:                                               # η вдоль оси изгиба; I4, I5 — в плоскость изгиба
        c, s_ = np.cos(psi_n), np.sin(psi_n)
        eta_b = c * eta + s_ * tw["etay"][:n_n]
        ye = np.abs(s_) > np.abs(c)                     # изгиб в вертикальной плоскости
        by, ay = tw["betay"][:n_n], tw["alphay"][:n_n]
        ey, eyp = tw["etay"][:n_n], tw["etayp"][:n_n]
        Hx = (1.0 + a * a) / b * eta ** 2 + 2.0 * a * eta * etap + b * etap ** 2
        Hy = (1.0 + ay * ay) / by * ey ** 2 + 2.0 * ay * ey * eyp + by * eyp ** 2
        f4 = w * eta_b * h * (h * h + 2.0 * k1)
        e4 = (np.cos(psi_e) * tw["etax"][n_n:n_n + n_e] + np.sin(psi_e) * tw["etay"][n_n:n_n + n_e]) * np.array(fe) \
            if n_e else np.zeros(0)
        e_y = np.abs(np.sin(psi_e)) > np.abs(np.cos(psi_e)) if n_e else np.zeros(0, bool)
        I = [float(np.sum(w * eta_b * h)), float(np.sum(w * h * h)), float(np.sum(w * np.abs(h) ** 3)),
             float(np.sum(f4[~ye])) - float(np.sum(e4[~e_y])),
             float(np.sum(w * np.abs(h) ** 3 * Hx))]
        i4y = float(np.sum(f4[ye])) - float(np.sum(e4[e_y]))
        i5y = float(np.sum(w * np.abs(h) ** 3 * Hy))
        coupled = bool(np.any(np.abs(np.sin(2.0 * psi_n)) > 1e-9))
    from synchrotronsim import energy as en             # design_mev — p0c (как ядро)
    from synchrotronsim import longitudinal as lg
    pp = pk["particle"]                                 # None — электрон (прежняя арифметика)
    E_tot = en.total_energy(ring.design_mev, pp)
    E_gev = E_tot / 1e3
    gamma = en.gamma(ring.design_mev, pp)
    if pp is None:
        u0 = C_GAMMA * E_gev ** 4 * I[1] / (2 * math.pi) * 1e3      # МэВ
        cq, Ed, t0, bq = C_Q, E_tot, ring.circumference / C_LIGHT, 1.0
    else:                                               # частица: Cγ ∝ q²/m⁴ и β0³ (точная потеря, как ядро)
        b0 = en.beta(ring.design_mev, pp)
        u0 = lg.c_gamma(pp) * b0 ** 3 * E_gev ** 4 * I[1] / (2 * math.pi) * 1e3
        cq, Ed, t0, bq = lg.c_q(pp), b0 * b0 * E_tot, ring.circumference / (b0 * C_LIGHT), b0
    jx = 1.0 - I[3] / I[1]; jy = 1.0 - i4y / I[1]; js = 2.0 + (I[3] + i4y) / I[1]
    if pp is not None:
        # ВЧ возвращает энергию U0, импульс — U0/v(δ): прибавка Δp/p0 ∝ 1/β(δ) убывает с δ (d ln β/dδ = 1/γ²) —
        # продольный декремент ещё L0/γ² за оборот (L0 = U0/(β²E)) ⇒ Js = 2 + D + 1/γ² (так трекает ядро; Робинсон
        # Jx + Jy + Js = 4 + 1/γ²). У электрона член 1/γ² ~ 1e-8 опущен (прежние числа бит в бит).
        js += 1.0 / (gamma * gamma)
    if coupled:                                        # раздельные плоскости связанной машины не определены
        nan = float("nan")
        I[3], I[4] = I[3] + i4y, nan                    # I4 — сумма (для Js), I5 — нет
        i4y = i5y = jx = jy = nan
    out = dict(zip(("I1", "I2", "I3", "I4", "I5"), I))
    out.update(I4y=i4y, I5y=i5y, coupled_bends=coupled)
    if pp is None:                                      # электрон — прежние выражения (бит в бит)
        out.update(U0=u0, Jx=jx, Jy=jy, Jdelta=js,
                   taux=2 * E_tot * t0 / (jx * u0), tauy=2 * E_tot * t0 / (jy * u0),
                   taudelta=2 * E_tot * t0 / (js * u0),
                   ex0=C_Q * gamma ** 2 * I[4] / (jx * I[1]),
                   ey0=C_Q * gamma ** 2 * i5y / (jy * I[1]),
                   Sdelta0=math.sqrt(C_Q * gamma ** 2 * I[2] / (js * I[1])),
                   alphac=I[0] / ring.circumference)
    else:
        out.update(U0=u0, Jx=jx, Jy=jy, Jdelta=js,
                   taux=2 * Ed * t0 / (jx * u0), tauy=2 * Ed * t0 / (jy * u0), taudelta=2 * Ed * t0 / (js * u0),
                   ex0=cq * gamma ** 2 * I[4] / (jx * I[1] * bq),
                   ey0=cq * gamma ** 2 * i5y / (jy * I[1] * bq),
                   Sdelta0=math.sqrt(cq * gamma ** 2 * I[2] / (js * I[1] * bq)),
                   alphac=I[0] / ring.circumference)
    from synchrotronsim import particles as _pt
    out.update(particle=_pt.of_ring(ring).name, gamma_t=float(en.gamma_t(out["alphac"])))
    rf = getattr(ring, "rf", None)
    if rf:
        volt = float(rf["volt_mv"]); harm = float(rf["harmonic"])
        if pp is not None:
            volt *= abs(pp.charge)                                  # удар резонатора по частице — |q|·V, МэВ
        if not (volt > u0 > 0 and harm > 0):                        # ВЧ не покрывает потери (или её нет):
            out.update(Qs=float("nan"), phi_s=float("nan"), Sz0=float("nan"), rf_below_U0=True)
            return out                                              #   синхронной фазы и сепаратрисы нет
        eta = out["alphac"] - 1.0 / gamma ** 2                      # фазовое скольжение η = αc − 1/γ²
        if eta == 0.0:                                              # критическая энергия: синхротронной частоты нет
            out.update(Qs=float("nan"), phi_s=float("nan"), Sz0=float("nan"), eta=eta)
            return out
        # синхронная фаза — по знаку η, как longitudinal.bucket: выше перехода тупая, ниже — острая
        phi_s = math.pi - math.asin(u0 / volt) if eta > 0 else math.asin(u0 / volt)
        qs = math.sqrt(harm * abs(eta) * volt * abs(math.cos(phi_s)) / (2 * math.pi * en.beta2E(ring.design_mev, pp)))
        out.update(Qs=qs, phi_s=math.degrees(phi_s), eta=eta,
                   Sz0=abs(eta) * ring.circumference * out["Sdelta0"] / (2 * math.pi * qs))
    return out


def closed_orbit(one_turn_C, one_turn_R):
    """Замкнутая орбита из аффинной матрицы оборота: z = (I − R)⁻¹·C (поперечные 4 координаты)."""
    M = one_turn_R[:4, :4]; c = one_turn_C[:4]
    z = np.linalg.solve(np.eye(4) - M, c)
    return np.array([z[0], z[1], z[2], z[3], 0.0, 0.0])


def twiss(ring, lm=None, engine=None):
    """Функции Твисса и частоты по перемноженным матрицам (тот же разбор, что у матриц из трекинга). Открытая
    линия — от начальных twiss0 (ra.optics_from_matrices), «орбита» — вход пучка (ra.line_start).
    engine — как у line_matrices: у C++ Твисс считается в том же вызове ядра (lm от line_matrices этого кольца
    несёт его с собой), иначе — разбор матриц ниже."""
    if lm is None:
        lm = line_matrices(ring, engine=engine)
    tw = getattr(lm, "_tw", None)
    if tw is not None and getattr(lm, "_ring_id", None) == id(ring):
        out = dict(tw)
        if ra.is_line(ring):
            out["closed_orbit"] = ra.line_start(ring)
        out["C"] = lm["C"]
        return out
    if ra.is_line(ring):
        tw = ra.optics_from_matrices(ring, lm["R"])
        tw["closed_orbit"] = ra.line_start(ring)
        tw["C"] = lm["C"]
        return tw
    tw = ra.twiss_from_matrices(lm["R"], lm["s"], ring.circumference)
    tw["closed_orbit"] = closed_orbit(lm["one_turn_C"], lm["one_turn_R"])
    tw["C"] = lm["C"]
    return tw


# ============================================================================ хроматизм первого порядка (эталон)
def _kick_gen(m):
    """Генератор (A, c) связанного прямого кик-тела — путь element_matrix (kick_sector, не «прежний»)."""
    L = float(m.Leff)
    ks = float(getattr(m, "ks", 0.0) or 0.0)
    B0, B1, A0, A1 = _mp_linear(m)
    b0 = float(getattr(m, "theta0", 0.0) or 0.0) + float(getattr(m, "hkick", 0.0) or 0.0)
    vk = float(getattr(m, "vkick", 0.0) or 0.0)
    A = np.zeros((6, 6))
    A[0, 1] = A[2, 3] = 1.0
    A[1, 0] = -m.k1 - B1; A[1, 2] = -ks + A1
    A[3, 2] = m.k1v + B1; A[3, 0] = -ks + A1
    return A, np.array([0.0, b0 / L - B0, 0.0, vk / L + A0, 0.0, 0.0])


def _sector_plain(m):
    B0, B1, A0, A1 = _mp_linear(m)
    return not (float(getattr(m, "ks", 0.0) or 0.0) or B0 or B1 or A0 or A1 or float(getattr(m, "fse", 0.0) or 0.0))


def _kick_plain(m):
    B0, B1, A0, A1 = _mp_linear(m)
    b0 = float(getattr(m, "theta0", 0.0) or 0.0) + float(getattr(m, "hkick", 0.0) or 0.0)
    return not (float(getattr(m, "ks", 0.0) or 0.0) or B0 or B1 or A0 or A1 or b0
                or float(getattr(m, "vkick", 0.0) or 0.0))


def _mp2(m):
    """Квадратичные члены полинома мультиполей (B2, A2): подача по дисперсии в градиент."""
    if not getattr(m, "mp_on", False):
        return 0.0, 0.0
    B, A = list(getattr(m, "mpB", ()) or ()), list(getattr(m, "mpA", ()) or ())
    return (float(B[2]) if len(B) > 2 else 0.0), (float(A[2]) if len(A) > 2 else 0.0)


def _chroma_partial(m, sub, t):
    """Матрица части тела длиной t от входной грани (после неё): sub 0 — прямое, 1 — сектор, 2 — соленоид."""
    if sub == 2:
        return solenoid(t, m.sol_ks)
    if sub == 1:
        h = -m.theta0 / m.Leff
        if _sector_plain(m):
            return sector_body(t, h, m.k1)
        return _body_affine(*_sector_gen(m, h), t)[1]
    if _kick_plain(m):
        return quad(t, m.k1, m.k1v) if (m.k1 or m.k1v) else drift(t)
    return _body_affine(*_kick_gen(m), t)[1]


def _edge_dR(m, which, D):
    """(R0, dR) 4×4 грани изгиба (which −1 — вход, +1 — выход): производная линейной части по δ — фриндж
    tg(E − ψ·fs/(1+δ)) и 2-й порядок TRANSPORT (edge_order = 2, как Element::applyEdge2) с подачей по дисперсионной
    орбите на входе грани D = (ηx, η′x, …)."""
    fse = float(getattr(m, "fse", 0.0) or 0.0)
    fs = 1.0 + fse
    i = 1 if which < 0 else 2
    k = getattr(m, f"kEdge{i}")
    kE = k * fs
    psi, ed = getattr(m, f"psi{i}", 0.0), getattr(m, f"edge{i}")
    kv = edge_kv(m, i) if not fse else mt._edge_kv(ed, psi * fs, m.rinv, k, 0.0) * fs
    R0 = np.eye(4); R0[1, 0] = kE; R0[3, 2] = -kv
    dR = np.zeros((4, 4))
    if psi * fs:
        cE = math.cos(ed - psi * fs)
        dR[3, 2] = -(m.rinv * fs * psi * fs / (cE * cE))
    if int(getattr(m, "edge_order", 1) or 1) >= 2:
        h = -m.theta0 / m.Leff
        sg = -1.0 if h < 0.0 else 1.0
        ha0 = abs(h); ha = ha0 * fs
        if ha != 0.0:
            xo, xpo = sg * D[0], sg * D[1]
            hh = ha; t = kE / ha; t2 = t * t; s2 = 1.0 + t2; n = -m.k1 / (ha0 * ha0); e = float(which); h2 = hh * hh
            T111 = e * hh / 2.0 * t2
            T211 = -n * h2 * t if which == -1 else -h2 * (n + t2 / 2.0) * t
            T221 = -e * hh * t2; T331 = T221; T441 = -T331
            T432 = e * hh * s2
            T431 = h2 * (2.0 * n + (s2 if which == 1 else 0.0)) * t
            dR[0, 0] += 2 * T111 * xo; dR[1, 0] += 2 * T211 * xo + T221 * xpo; dR[1, 1] += T221 * xo
            dR[2, 2] += T331 * xo; dR[3, 3] += T441 * xo; dR[3, 2] += T431 * xo + T432 * xpo
    return R0, dR


def _chromaticity_py(ring, nodes=8):
    """Хроматизм первого порядка ξ = dν/dδ по аналитической оптике — ЭТАЛОН C++ (an::chromaticity).

    Возмущение первого порядка по δ около дисперсионной орбиты в канонических координатах ядра с ТОЧНЫМ
    гамильтонианом (дрейф √((1+δ)² − p²), сектор CSBEND с множителем 1 + hx):
      тела — ξ = (1/4π)∮(a·β − 2b·α + c·γ)ds, где a, b, c — коэффициенты квадратичной части H при δ·X²/2, δ·X·P,
      δ·P²/2: прямое тело — c = −1 (кинематика), a_x = K2·ηx − 2A2·ηy, a_y = −a_x (K2 = k2 + 2B2 полинома);
      сектор — a_x = fs((2hK1 + K2)ηx − 2A2ηy), b_x = h·η′x, c = h·ηx − 1, a_y = fs(−(K2 + hK1)ηx + 2A2ηy)
      (K1 = k1 + B1); соленоид — a = −(ks/2)², c = −1; узлы Гаусса–Лежандра (nodes) внутри тел.
      тонкие куски — по производной линейной части dR (с подачей по дисперсии): N = R0⁻¹·dR у входа куска,
      dμ = −(ctg μ·tr N + tr(J·N))/2, J = [[α, β], [−γ, −α]]: стыки и дрейфы (позиции ∝ px/(1+δ)), грани изгибов
      (фриндж ψ/(1+δ), 2-й порядок TRANSPORT), тонкие мультиполи (B2, A2), матричный элемент (T·D), вещество.
    Плоскости не связаны (блоки 2×2, как Твисс); оптика узлов — в рамке элемента. Подача по замкнутой орбите
    (кики, FSE) не входит — как у линейных матриц (линеаризация около z = 0). Края квадруполя (3-й порядок) и
    кик-карты ИД хроматизма первого порядка не дают / в линейной модели не участвуют. Линзы-пучки, 6D встречный и
    сепаратор — ValueError. Изгибы и тела с проектным креном ψ: Твисс берётся в опорной рамке и переводится в рамку
    элемента (дисперсия — поворотом, β/α — по преобладающей плоскости): точно для ψ, кратных 90°; при прочих ψ у тел
    с полем (связь плоскостей) ξ не определён — NaN, tilt_coupled = True (как раздельные Jx/εx у radiation_integrals).
    Вклад тел, повёрнутых на ~90°, идёт в опорную плоскость (x элемента — y опорной).
    Сверка с точным отображением ring_map (ДА): ≤1e-12 отн. (Сибирь, FODO с гранями/фринджем/полиномом, неплоские
    с креном 90°); скью-связь и подача по орбите от киков — эффекты сверх модели (~1e-3 отн. на пробных кольцах).
    Возврат dict: xi_x, xi_y, nux, nuy, tilt_coupled."""
    if not mt.SECTOR:
        raise RuntimeError("аналитические матрицы описаны для секторного режима ядра: нужен SS_SECTOR=1 "
                           "ДО импорта matrix_tracker")
    mags = ring.mags
    pk = _particle_kw(ring)
    u_n, w_n = np.polynomial.legendre.leggauss(int(nodes))
    rows, psis = [np.eye(6)], [0.0]                     # строки в рамках элементов и их проектный крен
    items = []                                          # (тело?, строка, магнит, вид, вес/длина, R0 4×4)
    accC, accR = np.zeros(6), np.eye(6)
    prev = ring.plane
    iprev = 0
    for m in mags:
        Cj, Rj = junction_matrix(prev, m)
        items.append((False, iprev, None, "junc", 0.0, Rj[:4, :4]))
        accC, accR = compose((accC, accR), (Cj, Rj))
        psi = float(getattr(m, "row_tilt", 0.0) or 0.0)
        rows.append(accR); psis.append(psi); iin = len(rows) - 1
        if getattr(m, "lens", None) is not None or getattr(m, "bb6", None) is not None \
                or getattr(m, "esep", None) is not None:
            raise ValueError(f"хроматизм: элемент {m.dev} (линза-пучок/встречный/сепаратор) аналитически не описан")
        E = element_matrix(m, **pk)
        L = float(getattr(m, "Leff", 0.0) or 0.0)
        mat_ = None if getattr(m, "mat", None) is not None or getattr(m, "sol_ks", 0.0) \
            else matter_momentum(m, pk["particle"], pk["design_mev"])
        if getattr(m, "mat", None) is not None:
            items.append((False, iin, m, "mat", 0.0, E[1][:4, :4]))
        elif getattr(m, "sol_ks", 0.0) or (L > 0 and (getattr(m, "sector", False) or getattr(m, "kick_sector", False))
                                            and mat_ is None):
            sub = 2 if getattr(m, "sol_ks", 0.0) else (1 if getattr(m, "sector", False) else 0)
            pre = accR
            if sub == 1:
                e1 = _edges_fs(m)[0] if float(getattr(m, "fse", 0.0) or 0.0) else _edges(m)[0]
                items.append((False, iin, m, "edge1", 0.0, None))
                pre = e1 @ accR
            for uu, ww in zip(u_n, w_n):
                t = 0.5 * (uu + 1.0) * L
                rows.append(_chroma_partial(m, sub, t) @ pre); psis.append(psi)
                items.append((True, len(rows) - 1, m, sub, 0.5 * ww * L, None))
            if sub == 1:
                rows.append(_chroma_partial(m, sub, L) @ pre); psis.append(psi)
                items.append((False, len(rows) - 1, m, "edge2", 0.0, None))
        elif mat_ is not None:
            items.append((False, iin, m, "matter", L, E[1][:4, :4]))
        elif L <= 0:
            if getattr(m, "mp_on", False):
                items.append((False, iin, m, "mp", 0.0, E[1][:4, :4]))
        else:
            items.append((False, iin, m, "drift", L, drift(L)[:4, :4]))
        accC, accR = compose((accC, accR), E)
        rows.append(accR); psis.append(psi); iprev = len(rows) - 1
        prev = m
    Cj, Rj = junction_matrix(prev, ring.plane)
    items.append((False, iprev, None, "junc", 0.0, Rj[:4, :4]))
    accC, accR = compose((accC, accR), (Cj, Rj))
    rows.append(accR); psis.append(0.0)
    # Твисс в рамке элемента: строка → опорная рамка (крен ψ), периодические функции там, обратно — дисперсия
    # поворотом, β и α — по преобладающей плоскости (точно для ψ, кратных 90°; иначе — оценка, tilt_coupled)
    stack = np.array([tilt_matrix(p_) @ R_ if p_ else R_ for R_, p_ in zip(rows, psis)])
    tw = ra.twiss_from_matrices(stack, np.arange(len(rows), dtype=float), ring.circumference)
    swap = [bool(p_) and abs(math.sin(p_)) > abs(math.cos(p_)) for p_ in psis]
    for r_, p_ in enumerate(psis):
        if not p_:
            continue
        c_, s_ = math.cos(p_), math.sin(p_)
        ex_, ey_, exp0, eyp0 = tw["etax"][r_], tw["etay"][r_], tw["etaxp"][r_], tw["etayp"][r_]
        tw["etax"][r_], tw["etay"][r_] = c_ * ex_ + s_ * ey_, -s_ * ex_ + c_ * ey_
        tw["etaxp"][r_], tw["etayp"][r_] = c_ * exp0 + s_ * eyp0, -s_ * exp0 + c_ * eyp0
        if abs(s_) > abs(c_):
            tw["betax"][r_], tw["betay"][r_] = tw["betay"][r_], tw["betax"][r_]
            tw["alphax"][r_], tw["alphay"][r_] = tw["alphay"][r_], tw["alphax"][r_]
    M = rows[-1]
    cot = []
    for i in (0, 2):
        cmu = 0.5 * (M[i, i] + M[i + 1, i + 1])
        smu = math.copysign(math.sqrt(1 - cmu * cmu), M[i, i + 1])
        cot.append(cmu / smu)
    sx = sy = 0.0
    for body, r, m, sub, w, R0 in items:
        bx, ax = tw["betax"][r], tw["alphax"][r]; gx = (1.0 + ax * ax) / bx
        by, ay = tw["betay"][r], tw["alphay"][r]; gy = (1.0 + ay * ay) / by
        ex, exp_, ey, eyp = tw["etax"][r], tw["etaxp"][r], tw["etay"][r], tw["etayp"][r]
        if body:
            B0, B1, A0, A1 = _mp_linear(m)
            B2, A2 = _mp2(m)
            bxx = 0.0
            if sub == 0:
                K2 = m.k2 + 2.0 * B2
                axx = K2 * ex - 2.0 * A2 * ey; ayy = -axx; cxx = cyy = -1.0
            elif sub == 1:
                fs = 1.0 + float(getattr(m, "fse", 0.0) or 0.0)
                h = -m.theta0 / m.Leff; K1 = m.k1 + B1; K2 = m.k2 + 2.0 * B2
                axx = fs * ((2.0 * h * K1 + K2) * ex - 2.0 * A2 * ey); bxx = h * exp_; cxx = cyy = h * ex - 1.0
                ayy = fs * (-(K2 + h * K1) * ex + 2.0 * A2 * ey)
            else:
                k = 0.5 * m.sol_ks; axx = ayy = -k * k; cxx = cyy = -1.0
            vx, vy = w * (axx * bx - 2.0 * bxx * ax + cxx * gx), w * (ayy * by + cyy * gy)
            if swap[r]:                                 # плоскости элемента → опорные
                vx, vy = vy, vx
            sx += vx; sy += vy
            continue
        D = np.array([ex, exp_, ey, eyp, 0.0, 1.0])
        dR = np.zeros((4, 4))
        if sub == "junc":
            for a_, b_ in ((0, 1), (0, 3), (2, 1), (2, 3)):
                dR[a_, b_] = -R0[a_, b_]
        elif sub == "drift":
            dR[0, 1] = dR[2, 3] = -w
        elif sub in ("edge1", "edge2"):
            R0, dR = _edge_dR(m, -1 if sub == "edge1" else 1, D)
        elif sub == "mp":
            B2, A2 = _mp2(m)
            dR[1, 0] = -2.0 * B2 * ex + 2.0 * A2 * ey; dR[3, 2] = 2.0 * B2 * ex - 2.0 * A2 * ey
        elif sub == "mat":
            T = m.mat[2]
            if T is not None:
                T = np.asarray(T, float)
                dR = np.einsum("abq,q->ab", T[:4, :4, :], D) + np.einsum("aqb,q->ab", T[:4, :, :4], D)
        else:                                           # вещество
            mm = matter_momentum(m, pk["particle"], pk["design_mev"])
            if mm[0] == "dedx":
                P1, dP = _dedx_P1(*mm[1])
                dR[1, 1] = dR[3, 3] = dP - P1
            dR[0, 1] = dR[2, 3] = -w
        N = np.linalg.solve(R0, dR)
        sw = 1 if swap[r] else 0                        # x элемента — y опорной: её ctg μ и её ξ
        vx = -(cot[sw] * (N[0, 0] + N[1, 1]) + ax * (N[0, 0] - N[1, 1]) + bx * N[1, 0] - gx * N[0, 1])
        vy = -(cot[1 - sw] * (N[2, 2] + N[3, 3]) + ay * (N[2, 2] - N[3, 3]) + by * N[3, 2] - gy * N[2, 3])
        if sw:
            vx, vy = vy, vx
        sx += vx; sy += vy
    tc = any(float(getattr(m, "row_tilt", 0.0) or 0.0) and (getattr(m, "sector", False) or getattr(m, "kick_sector", False))
             and abs(math.sin(2.0 * float(m.row_tilt))) > 1e-9 for m in mags)
    if tc:                                              # связь креном: несвязанная формула не определена
        sx = sy = float("nan")
    return dict(xi_x=sx / (4.0 * math.pi), xi_y=sy / (4.0 * math.pi), nux=float(tw["nux"]), nuy=float(tw["nuy"]),
                tilt_coupled=bool(tc))


def chromaticity(ring, nodes=8, engine=None):
    """Хроматизм первого порядка ξx, ξy кольца по аналитической оптике (без трекинга; предел nsl → ∞): dict xi_x,
    xi_y, nux, nuy. Метод и допущения — _chromaticity_py (эталон); engine — как у line_matrices ("cpp" у CppRing —
    тот же расчёт в C++). Открытая линия — ValueError (частот нет)."""
    if ra.is_line(ring):
        raise ValueError("chromaticity: открытая линия — периодических частот нет")
    if _use_cpp(ring, engine):
        lm = _cpp_linear(ring, chroma=True, nodes=nodes)
        if lm is not None and lm._chroma is not None:
            return dict(xi_x=lm._chroma[0], xi_y=lm._chroma[1], nux=float(lm._tw["nux"]), nuy=float(lm._tw["nuy"]),
                        tilt_coupled=bool(lm._chroma[2]))
    return _chromaticity_py(ring, nodes)


# ============================================================================ C++-ядро (engine="cpp")
class _LM(dict):
    """Матрицы линии от C++ (ключи — как у эталона) + Твисс и хроматизм того же вызова ядра (атрибуты)."""
    _tw = None
    _ring_id = None
    _chroma = None


def _use_cpp(ring, engine):
    """Считать ли C++-ядром: engine "py" — нет; "cpp" — да (кольцо обязано уметь); None/"auto" — env SS_ANALYTIC,
    иначе да, если кольцо умеет (CppRing). Несекторный режим — эталон (он и бросит свою ошибку)."""
    import os
    e = str(engine or os.environ.get("SS_ANALYTIC", "") or "auto").strip().lower()
    if e not in ("auto", "cpp", "py"):
        raise ValueError(f"engine: 'cpp' | 'py' | None, не {engine!r}")
    if e == "py":
        return False
    ok = hasattr(ring, "analytic_flat")
    if e == "cpp" and not ok:
        raise ValueError("engine='cpp': у кольца нет C++-аналитики (нужен ring_cpp.CppRing)")
    return ok and mt.SECTOR


def _ring_particle(ring):
    from synchrotronsim import particles as _pt
    p = _pt.of_ring(ring)
    return float(p.mass_mev), float(p.charge)


def _cpp_call(ring, what, pay):
    try:
        return np.asarray(ring.analytic_flat(what, pay), float)
    except (AttributeError, RuntimeError, TypeError):   # модуль/сервер без ANALYTIC — эталон
        return None


def _cpp_linear(ring, chroma=False, nodes=8):
    """line_matrices + Твисс (+ хроматизм) одним вызовом C++ (an::analyticFlat, what = 1). None — считать эталоном."""
    n = len(ring.s_out)
    tilt = np.asarray(getattr(ring, "row_tilt", np.zeros(n)), float)
    if tilt.shape != (n,):
        tilt = np.zeros(n)
    et = float(getattr(ring, "end_tilt", 0.0) or 0.0)
    line = ra.is_line(ring)
    mode, t0v, t0d, tw_ok = 0, [0.0] * 8, None, True
    if line:
        t0 = getattr(ring, "twiss0", None)
        if isinstance(t0, dict):
            try:
                good = all(k in t0 for k in ra.TWISS0_KEYS[:4]) and float(t0["beta_x"]) > 0 and float(t0["beta_y"]) > 0
                t0v = [float(t0.get(k, 0.0)) for k in ra.TWISS0_KEYS]
            except (TypeError, ValueError):
                good = False
            mode, t0d, tw_ok = (1, dict(t0), True) if good else (2, None, False)
        elif t0 is None or (isinstance(t0, str) and t0 == "periodic"):
            mode = 2
        else:
            mode, tw_ok = 2, False
    mass, charge = _ring_particle(ring)
    circ = float(ring.circumference)
    pay = np.concatenate([tilt, [et, mode], t0v,
                          [1.0 if chroma else 0.0, float(nodes), float(ring.design_mev), mass, charge, circ]])
    out = _cpp_call(ring, 1, pay)
    if out is None or out.size < 4 or out[0] != 0:
        return None
    st_tw, st_ch, nr = int(out[1]), int(out[2]), int(out[3])
    c = 4
    C = out[c:c + nr * 6].reshape(nr, 6).copy(); c += nr * 6
    R = out[c:c + nr * 36].reshape(nr, 6, 6).copy(); c += nr * 36
    cols = {}
    for k in ("betax", "alphax", "psix", "betay", "alphay", "psiy", "etax", "etaxp", "etay", "etayp"):
        cols[k] = out[c:c + nr].copy(); c += nr
    nux, nuy, alphac = out[c], out[c + 1], out[c + 2]; c += 3
    co = out[c:c + 6].copy(); c += 6
    t0c = out[c:c + 8].copy(); c += 8
    xi = (float(out[c]), float(out[c + 1]), bool(out[c + 2]) if out.size > c + 2 else False)
    s = np.append(ring.s_out, ring.circumference)
    if et:                                              # оборот — до поворота финиша в опорную рамку
        Qi = tilt_matrix(-et)
        tC, tR = Qi @ C[-1], Qi @ R[-1]
    else:
        tC, tR = C[-1].copy(), R[-1].copy()
    lm = _LM(C=C, R=R, one_turn_C=tC, one_turn_R=tR, s=s)
    lm._ring_id = id(ring)
    if st_tw == 0 and tw_ok:
        tw = dict(s=s, M=R[-1])
        for pl in ("x", "y"):
            for k in ("beta", "alpha", "psi"):
                tw[k + pl] = cols[k + pl]
            tw["nu" + pl] = nux if pl == "x" else nuy
        for k in ("etax", "etaxp", "etay", "etayp"):
            tw[k] = cols[k]
        tw["alphac"] = float(alphac)
        if line:
            tw["twiss0"] = t0d if mode == 1 else dict(zip(ra.TWISS0_KEYS, (float(v) for v in t0c)))
            tw["twiss0_source"] = "задан" if mode == 1 else "periodic"
            tw["closed_orbit"] = ra.line_start(ring)
        else:
            tw["closed_orbit"] = co
        lm._tw = tw
        if chroma and st_ch == 0:
            lm._chroma = xi
    return lm


_RAD_KEYS = ("I1", "I2", "I3", "I4", "I5", "I4y", "I5y", "coupled_bends", "U0", "Jx", "Jy", "Jdelta", "taux", "tauy",
             "taudelta", "ex0", "ey0", "Sdelta0", "alphac", "gamma_t")


def _cpp_radiation(ring, nodes=8):
    """radiation_integrals одним вызовом C++ (an::analyticFlat, what = 2). None — считать эталоном."""
    n = len(ring.s_out)
    tilt = np.asarray(getattr(ring, "row_tilt", np.zeros(n)), float)
    if tilt.shape != (n,):
        tilt = np.zeros(n)
    mass, charge = _ring_particle(ring)
    rf = getattr(ring, "rf", None)
    rfv = [1.0, float(rf["volt_mv"]), float(rf["harmonic"])] if rf else [0.0, 0.0, 0.0]
    pay = np.concatenate([tilt, [float(nodes), float(ring.design_mev), mass, charge, float(ring.circumference)], rfv])
    o = _cpp_call(ring, 2, pay)
    if o is None or o.size < 26 or o[0] != 0:
        return None
    v = dict(zip(_RAD_KEYS, (float(x) for x in o[1:21])))
    out = {k: v[k] for k in ("I1", "I2", "I3", "I4", "I5")}
    out.update(I4y=v["I4y"], I5y=v["I5y"], coupled_bends=bool(v["coupled_bends"]))
    out.update({k: v[k] for k in ("U0", "Jx", "Jy", "Jdelta", "taux", "tauy", "taudelta", "ex0", "ey0", "Sdelta0",
                                  "alphac")})
    from synchrotronsim import particles as _pt
    out.update(particle=_pt.of_ring(ring).name, gamma_t=v["gamma_t"])
    case = int(o[21]); nan = float("nan")
    if case == 1:
        out.update(Qs=nan, phi_s=nan, Sz0=nan, rf_below_U0=True)
    elif case == 2:
        out.update(Qs=nan, phi_s=nan, Sz0=nan, eta=float(o[24]))
    elif case == 3:
        out.update(Qs=float(o[22]), phi_s=float(o[23]), eta=float(o[24]), Sz0=float(o[25]))
    return out


# ============================================================================ CLI
def main():
    ap = argparse.ArgumentParser(description="оптика кольца по аналитическим матрицам элементов")
    ap.add_argument("what", choices=["twiss", "check", "radiation"])
    ap.add_argument("--lattice", type=int, default=1)
    a = ap.parse_args()
    ring = ra.Ring(a.lattice)
    if a.what == "twiss":
        tw = twiss(ring)
        print(f"C = {ring.circumference:.6f} м, νx = {tw['nux']:.6f}, νy = {tw['nuy']:.6f}, "
              f"αc = {tw['alphac']:.6e}")
        print(f"βx max {tw['betax'].max():.4f} м, βy max {tw['betay'].max():.4f} м, "
              f"ηx max {tw['etax'].max():.5f} м, замкнутая орбита x = {tw['closed_orbit'][0] * 1e6:.3f} мкм")
    elif a.what == "radiation":
        r = radiation_integrals(ring)
        print("  ".join(f"{k} = {r[k]:.6g}" for k in ("I1", "I2", "I3", "I4", "I5")))
        print(f"U0 = {r['U0']:.6g} МэВ, Jx = {r['Jx']:.6g}, τx = {r['taux'] * 1e3:.5g} мс, "
              f"εx = {r['ex0'] * 1e9:.5g} нм, σδ = {r['Sdelta0']:.6g}, αc = {r['alphac']:.6g}")
    else:
        lm = line_matrices(ring)
        el = ra.element_matrices(ring)                  # из трекинга (конечное число срезов)
        an = [compose(junction_matrix(ring.plane if j == 0 else ring.mags[j - 1], m),
                      element_matrix(m, **_particle_kw(ring)))[1]
              for j, m in enumerate(ring.mags)]
        d = np.array([np.max(np.abs(a_ - e[:6, :6])) for a_, e in zip(an, el)])
        print(f"матрицы элементов: медиана |Δ| {np.median(d):.2e}, максимум {d.max():.2e} "
              f"(элемент {ring.names[int(np.argmax(d))]})")


if __name__ == "__main__":
    main()
