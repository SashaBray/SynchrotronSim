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


def line_matrices(ring):
    """Матрицы от точки наблюдения до выхода каждого магнита и за оборот. Строки — в опорной рамке (проектный
    крен магнита m.row_tilt снимается, как у строк трекинга). Возврат dict: C, R (n_mag+1, …), one_turn_C,
    one_turn_R, s."""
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


def radiation_integrals(ring, nodes=8):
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
    ещё eta = αc − 1/γ², Qs, phi_s (°, по знаку η — как longitudinal.bucket) и Sz0 (м). Открытая линия — ValueError."""
    if ra.is_line(ring):                                # равновесие — свойство замкнутого кольца, у линии его нет
        raise ValueError("radiation_integrals: открытая линия — периодических функций Твисса и равновесного пучка нет; "
                         "интегралы излучения считаются только для кольца")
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


def twiss(ring, lm=None):
    """Функции Твисса и частоты по перемноженным матрицам (тот же разбор, что у матриц из трекинга). Открытая
    линия — от начальных twiss0 (ra.optics_from_matrices), «орбита» — вход пучка (ra.line_start)."""
    lm = lm or line_matrices(ring)
    if ra.is_line(ring):
        tw = ra.optics_from_matrices(ring, lm["R"])
        tw["closed_orbit"] = ra.line_start(ring)
        tw["C"] = lm["C"]
        return tw
    tw = ra.twiss_from_matrices(lm["R"], lm["s"], ring.circumference)
    tw["closed_orbit"] = closed_orbit(lm["one_turn_C"], lm["one_turn_R"])
    tw["C"] = lm["C"]
    return tw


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
