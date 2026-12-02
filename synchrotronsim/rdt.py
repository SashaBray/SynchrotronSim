# -*- coding: utf-8 -*-
"""Резонансные члены (RDT) первого порядка по решётке — собственный расчёт SynchrotronSim (инструмент 6 обзора).

Нормировка и знак — как у Бенгтссона (SLS Note 9/97) и elegant (compute_driving_terms): гамильтониан
мультиполя раскладывается по (2Jx)^{(j+k)/2}(2Jy)^{(l+m)/2}e^{i[(j−k)φx+(l−m)φy]}δ^p, и h_jklmp — коэффициент с
обратным знаком (у нашего H ядра: Δp = −∂H/∂q·ds). Это даёт
    h21000 = −Σ K2·βx^{3/2}·e^{iφx}/16,   h11001 = Σ (K1 − K2·ηx)·βx/4,   h1001 (связь) = −Σ Ks·√(βxβy)·e^{i(φx−φy)}/4.

ИСТОЧНИКИ. Каждый элемент с полем проходится узлами Гаусса–Лежандра (`nodes` на элемент): матрица до узла =
часть тела (аналитическое точное решение: сектор с градиентом, толстая линза, дрейф) · грань · стык · матрица
до выхода предыдущего элемента. Матрицы до выходов берутся у самой машины (`ring_analysis.transfer_matrices` —
трекинг ядра с его срезами, около замкнутой орбиты; с ошибками — их оптика), так что фазы и частоты — те, что
трекаются. Сила в узле — градиент K1 (x) и K1v (y), секступоль K2, октуполь K3, скью-градиент Ks; с feed-down
(`feeddown=True`) — добавки от замкнутой орбиты в узле (x0, y0): K1 += K2·x0 + K3·x0²/2 − K3·y0²/2,
K1v += то же, Ks += −K2·y0 − K3·x0·y0, K2 += K3·x0 (геометрические члены — от K2 в узле).

ЧЛЕНЫ (TERMS): геометрические секступольные (h21000, h30000, h10110, h10020, h10200), октупольные первого
порядка (h22000, h11110, h00220 — сдвиг частот с амплитудой от октуполей; h31000, h40000, h20110, h11200, h20020,
h20200, h00310, h00400), хроматические (h11001, h00111, h20001, h00201, h10002) и линейной связи (h10010 = f1001-
тип разностный, h10100 — суммарный; запись с p = 0 пятым индексом).

f_jklmp в точке s: f = Σ_w h_w·e^{i[(j−k)Δφx + (l−m)Δφy]} / (1 − e^{2πi[(j−k)νx + (l−m)νy]}), Δφ — набег от s до
узла вперёд по ходу в пределах оборота (узел до s — плюс полный набег 2πν). У хроматических членов (j = k, l = m)
знаменатель нулевой — для них f не определён, возвращается только h (h11001, h00111 — это хроматичность:
ξx¹ = −h11001/π, ξy¹ = −h00111/π с этим знаком; сверка — trackинг ν(δ)).

Ограничения первого порядка: β, α, η — несвязанные (блоки 2×2 матриц машины); при сильной связи (до коррекции)
это оценка — точная связь у `synchrotronsim.coupling`. Краевые члены изгибов, кривизна h в хроматических членах
(h²-фокусировка сектора) и кинематика дрейфов в формулы не входят (как у elegant) — сверка с трекингом
показывает их долю.
"""
import math

import numpy as np

import matrix_tracker as mt
import ring_analysis as ra
import ring_matrix as rm

# имя → (j, k, l, m, p)
TERMS = {
    # секступоль, геометрические
    "h21000": (2, 1, 0, 0, 0), "h30000": (3, 0, 0, 0, 0), "h10110": (1, 0, 1, 1, 0),
    "h10020": (1, 0, 0, 2, 0), "h10200": (1, 0, 2, 0, 0),
    # октуполь, первый порядок
    "h22000": (2, 2, 0, 0, 0), "h11110": (1, 1, 1, 1, 0), "h00220": (0, 0, 2, 2, 0),
    "h31000": (3, 1, 0, 0, 0), "h40000": (4, 0, 0, 0, 0), "h20110": (2, 0, 1, 1, 0), "h11200": (1, 1, 2, 0, 0),
    "h20020": (2, 0, 0, 2, 0), "h20200": (2, 0, 2, 0, 0), "h00310": (0, 0, 3, 1, 0), "h00400": (0, 0, 4, 0, 0),
    # хроматические
    "h11001": (1, 1, 0, 0, 1), "h00111": (0, 0, 1, 1, 1), "h20001": (2, 0, 0, 0, 1), "h00201": (0, 0, 2, 0, 1),
    "h10002": (1, 0, 0, 0, 2),
    # линейная связь (скью-градиент): разностный и суммарный резонансы
    "h10010": (1, 0, 0, 1, 0), "h10100": (1, 0, 1, 0, 0),
}
GEOMETRIC = ("h21000", "h30000", "h10110", "h10020", "h10200")
CHROMATIC = ("h11001", "h00111", "h20001", "h00201", "h10002")
OCTUPOLE = ("h22000", "h11110", "h00220", "h31000", "h40000", "h20110", "h11200", "h20020", "h20200", "h00310",
            "h00400")
COUPLING = ("h10010", "h10100")


def f_name(h):
    """'h21000' → 'f2100' (спектральное имя RDT без индекса δ)."""
    return "f" + h[1:5]


# ---------------------------------------------------------------- оптика в узлах
def _part_body(m, t):
    """Матрица части тела элемента длиной t от входной грани (после неё) — аналитическое точное решение."""
    L = float(getattr(m, "Leff", 0.0) or 0.0)
    if getattr(m, "sector", False):
        return rm.sector_body(t, -m.theta0 / L, m.k1)
    if getattr(m, "kick_sector", False) and (m.k1 or m.k1v):
        return rm.quad(t, m.k1, m.k1v)
    return rm.drift(t)


def _has_field(m):
    return any(float(getattr(m, a, 0.0) or 0.0) for a in ("k1", "k1v", "k2", "k3", "ks"))


def node_optics(ring, nodes=4, R=None, orbit=None, feeddown=True, kinds=None):
    """Узлы Гаусса–Лежандра во всех элементах с полем: оптика и силы.

    R, orbit — матрицы до выходов и замкнутая орбита (ra.transfer_matrices); по умолчанию считаются тут.
    kinds — только элементы этих видов (None — все). Возврат dict массивов по узлам: elem, s, w (вес = длина),
    betax, alphax, psix, betay, alphay, psiy, etax, etay, x0, y0, K1, K1v, K2, K3, Ks; и nux, nuy (полные),
    плюс оптика выходов элементов: exit_psix/exit_psiy/exit_betax/exit_betay и их s — exit_s (строка j = выход
    элемента j, последняя — оборот), circumference."""
    if not mt.SECTOR:
        raise RuntimeError("части тел описаны для секторного режима ядра: нужен SS_SECTOR=1 до импорта")
    if R is None:
        orbit, R, orb_s = ra.transfer_matrices(ring, orbit=orbit)
    else:
        orb_s = ring.track_elements([np.asarray(orbit, float)])[0]
    mags = ring.mags
    n = len(mags)
    D = ring.describe() if hasattr(ring, "describe") else None      # текущие силы ядра (с DSK/DK/… возмущениями)
    if D is not None:
        field = np.zeros(n, bool)
        for a in ("k1", "k1v", "k2", "k3", "ks"):
            field |= np.asarray(D[a], float) != 0.0
    else:
        field = np.array([_has_field(m) for m in mags], bool)
    u_n, w_n = np.polynomial.legendre.leggauss(int(nodes))
    stack, is_node = [], []
    meta = []                                            # (j, t, w, x0, y0) у узлов
    prev = ring.plane
    o_prev = np.asarray(orbit, float)                    # орбита у плоскости = замкнутая
    for j, m in enumerate(mags):
        L = float(getattr(m, "Leff", 0.0) or 0.0)
        use = L > 0 and bool(field[j]) and (kinds is None or m.kind in kinds)
        if use:
            _, Jn = rm.junction_matrix(prev, m)
            # строки R — в опорной рамке (проектный крен снят), стык и тело — в рамках элементов: крен
            # предыдущего возвращается перед стыком, узел переводится в опорную рамку креном своего элемента
            tp = float(getattr(prev, "row_tilt", 0.0) or 0.0) if j > 0 else 0.0
            Rin = Jn @ (rm.tilt_matrix(-tp) @ R[j - 1] if tp else R[j - 1]) if j > 0 else (Jn @ np.eye(6))
            tj = float(getattr(m, "row_tilt", 0.0) or 0.0)
            Qj = rm.tilt_matrix(tj) if tj else np.eye(6)
            e1 = rm._edges(m)[0] if getattr(m, "sector", False) else np.eye(6)
            o_out = orb_s[j]
            for uu, ww in zip(u_n, w_n):
                t = 0.5 * (uu + 1.0) * L
                stack.append(Qj @ _part_body(m, t) @ e1 @ Rin); is_node.append(True)
                fr = t / L                                # орбита в узле — линейно между входом и выходом
                meta.append((j, t, 0.5 * ww * L, (1 - fr) * o_prev[0] + fr * o_out[0],
                             (1 - fr) * o_prev[2] + fr * o_out[2]))
        stack.append(R[j]); is_node.append(False)
        o_prev = orb_s[j]
        prev = m
    stack.append(R[-1]); is_node.append(False)
    s_stack = np.arange(len(stack), dtype=float)
    tw = ra.twiss_from_matrices(np.array(stack), s_stack, ring.circumference)
    sel = np.array(is_node, bool)
    ex = ~sel
    out = dict(nux=float(tw["nux"]), nuy=float(tw["nuy"]), circumference=float(ring.circumference),
               exit_s=np.append(np.asarray(ring.s_out, float), float(ring.circumference)))   # s строк выходов
    for k in ("betax", "alphax", "psix", "betay", "alphay", "psiy", "etax", "etay"):
        out[k] = np.asarray(tw[k])[sel]
        out["exit_" + k] = np.asarray(tw[k])[ex]
    meta = np.array(meta, float).reshape(-1, 5)
    jj = meta[:, 0].astype(int)
    s_in = np.asarray(ring.s_in, float)
    out.update(elem=jj, s=s_in[jj] + meta[:, 1], w=meta[:, 2], x0=meta[:, 3], y0=meta[:, 4])
    if D is not None:
        g = lambda a: np.asarray(D[a], float)[jj]
    else:
        g = lambda a: np.array([float(getattr(mags[j], a, 0.0) or 0.0) for j in jj])
    K1, K1v, K2, K3, Ks = g("k1"), g("k1v"), g("k2"), g("k3"), g("ks")
    if feeddown:
        x0, y0 = out["x0"], out["y0"]
        dq = K2 * x0 + 0.5 * K3 * (x0 * x0 - y0 * y0)
        K1, K1v = K1 + dq, K1v + dq
        Ks = Ks - K2 * y0 - K3 * x0 * y0
        K2 = K2 + K3 * x0
    out.update(K1=K1, K1v=K1v, K2=K2, K3=K3, Ks=Ks)
    return out


# ---------------------------------------------------------------- члены
def _amplitudes(opt, name):
    """Вклад каждого узла в h (комплексный, с фазой узла φ от плоскости наблюдения)."""
    j, k, l, m, p = TERMS[name]
    bx, by, ex = opt["betax"], opt["betay"], opt["etax"]
    w = opt["w"]
    ph = np.exp(1j * ((j - k) * opt["psix"] + (l - m) * opt["psiy"]))
    if p == 0 and name in COUPLING:
        a = -opt["Ks"] * w * np.sqrt(bx * by) / 4.0
    elif p == 0:
        n = j + k + l + m
        if (l + m) % 2:
            return np.zeros_like(w, dtype=complex)        # нормальные мультиполи: нечётные по y — скью, нет
        K = opt["K2"] if n == 3 else opt["K3"]
        c = -(1j ** (l + m)) / (math.factorial(j) * math.factorial(k) * math.factorial(l) * math.factorial(m) * 2 ** n)
        a = c * K * w * bx ** ((j + k) / 2) * by ** ((l + m) / 2)
    elif name == "h11001":
        a = 0.25 * (opt["K1"] - opt["K2"] * ex) * bx * w
    elif name == "h00111":
        a = -0.25 * (opt["K1v"] - opt["K2"] * ex) * by * w
    elif name == "h20001":
        a = 0.125 * (opt["K1"] - opt["K2"] * ex) * bx * w
    elif name == "h00201":
        a = -0.125 * (opt["K1v"] - opt["K2"] * ex) * by * w
    elif name == "h10002":
        a = 0.5 * (opt["K1"] - 0.5 * opt["K2"] * ex) * ex * np.sqrt(bx) * w
    else:
        raise KeyError(name)
    return a * ph


def _resonance(opt, name):
    j, k, l, m, _ = TERMS[name]
    return (j - k) * opt["nux"] + (l - m) * opt["nuy"]


def driving_terms(ring=None, names=None, nodes=4, opt=None, at=None, feeddown=True, kinds=None):
    """h_jklmp у плоскости наблюдения и f_jklm (нехроматические) у плоскости и в строках `at`.

    at — индексы строк track_elements (выход элемента j; n_mag — снова плоскость) или None.
    Возврат dict: h {имя: complex}, f {имя: complex} (у плоскости), f_at {имя: массив complex} (если at),
    xi1 (ξx¹, ξy¹ — первый порядок по h11001/h00111), opt (оптика узлов)."""
    if opt is None:
        opt = node_optics(ring, nodes=nodes, feeddown=feeddown, kinds=kinds)
    names = list(names or TERMS)
    h, f, f_at = {}, {}, {}
    C = opt["circumference"]
    for nm in names:
        a = _amplitudes(opt, nm)
        h[nm] = complex(np.sum(a))
        j, k, l, m, p = TERMS[nm]
        if j == k and l == m:
            continue
        q = _resonance(opt, nm)
        den = 1.0 - np.exp(2j * math.pi * q)
        f[nm] = h[nm] / den
        if at is not None:
            at = np.asarray(at, int)
            psx = np.asarray(opt["exit_psix"])[at]; psy = np.asarray(opt["exit_psiy"])[at]
            # узел до точки s: набег до него «через оборот» — множитель e^{2πi q}
            node_s = opt["s"]
            # s строк выходов: из opt (без кольца — opt из node_optics), иначе по кольцу
            s_ex = opt.get("exit_s") if "exit_s" in opt else (
                np.append(np.asarray(ring.s_out, float), C) if ring is not None else None)
            if s_ex is None:
                raise ValueError("driving_terms(at=…): нужны s выходов — opt[\"exit_s\"] (node_optics) или ring")
            s_at = np.asarray(s_ex, float)[at]
            out = np.empty(len(at), complex)
            for i in range(len(at)):
                shift = np.exp(-1j * ((j - k) * psx[i] + (l - m) * psy[i]))
                behind = node_s <= s_at[i]
                wrap = np.where(behind, np.exp(2j * math.pi * q), 1.0)
                out[i] = np.sum(a * wrap) * shift / den
            f_at[nm] = out
    res = dict(h=h, f=f, opt=opt)
    if at is not None:
        res["f_at"] = f_at
    if "h11001" in h and "h00111" in h:
        res["xi1"] = (-h["h11001"].real / math.pi, -h["h00111"].real / math.pi)
    return res
