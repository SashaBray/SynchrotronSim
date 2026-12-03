# -*- coding: utf-8 -*-
"""Отображения высших порядков — аналитический механизм SynchrotronSim сверх линейных матриц ring_matrix.

Отображение оборота раскладывается в ряд Тейлора по фазовым координатам до порядка N (по умолчанию 4)
методом дифференциальной алгебры: каждая величина — усечённый степенной ряд от шести переменных
z = (x, px, y, py, t, δ) ядра SynchrotronSim (px, py — канонические импульсы, t — путь). Ряды складываются,
перемножаются и подставляются друг в друга точно до порядка N, поэтому коэффициенты — это точные производные
отображения, а не разности по траекториям.

Составляющие оборота:
  СТЫК (модифицированный дрейф) — точная формула пролёта по прямой от выходной грани одного элемента до
      входной грани следующего (как modified_drift ядра), вычисленная над рядами. Грани могут быть
      непараллельны: у отображения есть свободный член, и он входит во все порядки.
  ДРЕЙФ — точная формула.
  ТЕЛО ЭЛЕМЕНТА — точное решение уравнений движения внутри элемента: z(L) = exp(L·D)·z, где D = Σ fᵢ·∂/∂zᵢ —
      производная Ли по векторному полю элемента. Поле то же, что интегрирует ядро (секторный изгиб — порт
      CSBEND: точный криволинейный дрейф + поле с множителем 1 + x/ρ; прямой мультиполь — точный дрейф +
      мультипольная сила), но решение точное, без срезов интегратора. Экспонента берётся от матрицы D
      в базисе мономов (scipy.linalg.expm).
      Вариант slices (RingMap(…, slices="ring" | n)) — вместо точного решения тот же СРЕЗОВЫЙ интегратор,
      что у трекера (n срезов схемы Йошиды: секторный дрейф + кик поля; дрейф + кик мультиполя), над рядами.
      Это отображение той машины, которую трекает ядро, вместе с ошибкой срезов ∝ 1/n⁴. Она не мала:
      у СИЛА-26 при 5 срезах (дефолт ядра) тюн смещён на Δνy ≈ −0,031, а перекрёстный сдвиг частот с
      амплитудой ∂νx/∂Jy — на +9 % против точного (сильные DQ, √|K1|·L ≈ 1,4). Сверять с трекингом — в том
      же варианте (slices="ring") либо с трекингом при nsl ≥ 20–40 (OPTICS_NSL).
  КРАЯ ИЗГИБА — тонкие линзы px += k·x, py −= k·y, как в ядре (фриндж — tg(E − ψ/(1+δ))/ρ рядом по δ); грань
      2-го порядка (edge_order = 2, TRANSPORT — Element::applyEdge2) — та же формула над рядами; ошибка поля FSE —
      поле тела и краевые линзы ×(1 + fse) при неподвижной геометрии (как Element::body_sector).

ДВИЖОК. У CppRing отображение оборота по умолчанию считает C++-ядро (src/analytic_map.h, команда ANMAP /
Ring.analytic_map): тот же алгоритм, ≡ этому эталону до ~1e-12 отн. на коэффициент с учётом масштаба блока (у СИЛА-26
— до ~1e-10 в блоках с сильным сокращением; хроматизм и ADTS ~1e-11), порядок 4 — ~0,4 с вместо ~27 с.
RingMap(…, engine="cpp" | "py" | None): None — env SS_ANALYTIC (py | cpp), иначе C++, если кольцо умеет
(ring_matrix._use_cpp). Неподдержанное ядром (линзы-пучки, 6D встречный, сепаратор) — молча этим эталоном.

Из отображения оборота:
  closed_orbit_series — замкнутая орбита как ряд по δ;
  normal_form         — сдвиг частот с действием ∂ν/∂J (нормальная форма отображения);
  chromaticity        — ν(δ) = ν0 + ξ1·δ + ξ2·δ²/2 + ξ3·δ³/6: по линеаризации отображения вокруг орбиты
                        с данным δ; точны производные до порядка N − 1;
  momentum_compaction — ΔC/C = αc·δ + αc2·δ² + … (αc2 ≡ α1 в energy.slip_factor);
  slip_factor         — скольжение ΔT/T = η0·δ + η1·δ² для частицы кольца (η0 = αc − 1/γ², η1 = α1 − η0/γ² + 3β²/2γ²).

Пример:
  py -3.14 ring_map.py --lattice 2 --lead 1.4335 --mev 3000
"""
import math, argparse, itertools
import numpy as np


# ============================================================================ алгебра усечённых рядов
class DA:
    """Усечённые степенные ряды nv переменных до порядка N. Ряд — вектор коэффициентов по мономам."""

    def __init__(self, nv=6, order=4):
        self.nv, self.N = nv, order
        monos = [e for deg in range(order + 1)
                 for e in sorted((e for e in itertools.product(range(deg + 1), repeat=nv) if sum(e) == deg),
                                 reverse=True)]
        self.monos = monos
        self.n = len(monos)
        self.index = {e: i for i, e in enumerate(monos)}
        self.deg = np.array([sum(e) for e in monos])
        I, J, K = [], [], []
        for i, a in enumerate(monos):
            for j, b in enumerate(monos):
                if self.deg[i] + self.deg[j] <= order:
                    I.append(i); J.append(j); K.append(self.index[tuple(x + y for x, y in zip(a, b))])
        self.I, self.J, self.K = np.array(I), np.array(J), np.array(K)
        self._dmat = []                                   # ∂/∂z_v матрицей
        for v in range(nv):
            M = np.zeros((self.n, self.n))
            for i, e in enumerate(monos):
                if e[v]:
                    t = list(e); t[v] -= 1
                    M[self.index[tuple(t)], i] = e[v]
            self._dmat.append(M)
        # родитель монома: моном = родитель · z_var (для подстановки рядов)
        self.parent = np.zeros(self.n, int); self.pvar = np.zeros(self.n, int)
        for i, e in enumerate(monos[1:], 1):
            v = next(k for k in range(nv) if e[k])
            t = list(e); t[v] -= 1
            self.parent[i] = self.index[tuple(t)]; self.pvar[i] = v

    # ---- создание
    def const(self, c):
        a = np.zeros(self.n); a[0] = c
        return a

    def var(self, v, c=0.0):
        a = np.zeros(self.n); a[0] = c; a[1 + v] = 1.0   # мономы первой степени идут после константы
        assert self.monos[1 + v][v] == 1
        return a

    def identity(self):
        return [self.var(v) for v in range(self.nv)]

    # ---- арифметика
    def mul(self, a, b):
        return np.bincount(self.K, weights=a[self.I] * b[self.J], minlength=self.n)

    def mulmat(self, f):
        """Матрица умножения на ряд f: mulmat(f) @ b = f·b."""
        M = np.zeros((self.n, self.n))
        np.add.at(M, (self.K, self.J), f[self.I])
        return M

    def deriv(self, a, v):
        return self._dmat[v] @ a

    def dmat(self, v):
        return self._dmat[v]

    def _series(self, a, derivs):
        """f(a) по ряду Тейлора вокруг свободного члена: derivs[k] = f⁽ᵏ⁾(a₀)."""
        eps = a.copy(); eps[0] = 0.0
        out = self.const(derivs[0]); p = self.const(1.0)
        for k in range(1, self.N + 1):
            p = self.mul(p, eps)
            out = out + derivs[k] / math.factorial(k) * p
        return out

    def inv(self, a):
        a0 = a[0]
        return self._series(a, [(-1) ** k * math.factorial(k) / a0 ** (k + 1) for k in range(self.N + 1)])

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def exp(self, a):
        e0 = math.exp(a[0])
        return self._series(a, [e0] * (self.N + 1))

    def sinh(self, a):
        s0, c0 = math.sinh(a[0]), math.cosh(a[0])
        return self._series(a, [(s0, c0)[k % 2] for k in range(self.N + 1)])

    def cosh(self, a):
        s0, c0 = math.sinh(a[0]), math.cosh(a[0])
        return self._series(a, [(c0, s0)[k % 2] for k in range(self.N + 1)])

    def sin(self, a):
        s0, c0 = math.sin(a[0]), math.cos(a[0])
        return self._series(a, [(s0, c0, -s0, -c0)[k % 4] for k in range(self.N + 1)])

    def cos(self, a):
        s0, c0 = math.sin(a[0]), math.cos(a[0])
        return self._series(a, [(c0, -s0, -c0, s0)[k % 4] for k in range(self.N + 1)])

    def tan(self, a):
        """tg ряда: производные tg⁽ᵏ⁾ = Pₖ(T), T = tg(a₀), P₀ = T, Pₖ₊₁ = Pₖ′·(1+T²)."""
        T = math.tan(a[0])
        P = np.polynomial.Polynomial([0.0, 1.0]); one_t2 = np.polynomial.Polynomial([1.0, 0.0, 1.0])
        d = []
        for _ in range(self.N + 1):
            d.append(float(P(T))); P = P.deriv() * one_t2
        return self._series(a, d)

    def sqrt(self, a):
        a0 = a[0]
        if a0 <= 0:
            raise ValueError("корень из неположительного ряда")
        d = [math.sqrt(a0)]
        c = 0.5
        for k in range(1, self.N + 1):                  # (x^½)⁽ᵏ⁾ = ½·(½−1)·…·(½−k+1)·x^(½−k)
            d.append(math.prod(0.5 - i for i in range(k)) * a0 ** (0.5 - k))
        return self._series(a, d)

    # ---- подстановка
    def monomials(self, state):
        """Все мономы от рядов state (подставленных переменных)."""
        out = np.empty((self.n, self.n))
        out[0] = self.const(1.0)
        for i in range(1, self.n):
            out[i] = self.mul(out[self.parent[i]], state[self.pvar[i]])
        return out

    def compose(self, coefs, state):
        """Ряды coefs (список векторов коэффициентов) с переменными, замещёнными рядами state."""
        mono = self.monomials(state)
        return [c @ mono for c in coefs]

    def coef(self, a, exps):
        return a[self.index[tuple(exps)]]


_DA_CACHE = {}


def _da(nv, order):
    """Общая алгебра (nv, order): таблицы DA только читаются, а сборка DA(6, 4) — ~35 мс (на C++-обороте заметно)."""
    d = _DA_CACHE.get((nv, order))
    if d is None:
        d = _DA_CACHE[(nv, order)] = DA(nv, order)
    return d


# ============================================================================ составляющие оборота
def drift(da, st, L):
    """Точный дрейф ядра (δ-корректный): x += L·px/ps, t += L·(1+δ)/ps."""
    x, px, y, py, t, d = st
    one = da.const(1.0) + d
    ips = da.inv(da.sqrt(da.mul(one, one) - da.mul(px, px) - da.mul(py, py)))
    return [x + L * da.mul(px, ips), px, y + L * da.mul(py, ips), py, t + L * da.mul(one, ips), d]


def junction(da, st, A, B, same_plane=False, para_tol=1e-4):
    """Модифицированный дрейф ядра над рядами: выход рамки A → вход рамки B (рамка — (p, axis, u, v))."""
    aP, aAx, aU, aV = (np.asarray(v, float) for v in A)
    bP, bAx, bU, bV = (np.asarray(v, float) for v in B)
    x, px, y, py, t, d = st
    one = da.const(1.0) + d
    ps = da.sqrt(da.mul(one, one) - da.mul(px, px) - da.mul(py, py))
    iop = da.inv(one)
    P = [da.const(aP[k]) + aU[k] * x + aV[k] * y for k in range(3)]
    dirv = [da.mul(aU[k] * px + aV[k] * py + aAx[k] * ps, iop) for k in range(3)]
    dot = lambda vec, w: sum(w[k] * vec[k] for k in range(3))
    if same_plane:
        Q = P
    elif np.linalg.norm(np.cross(aAx, bAx)) < para_tol:          # оси параллельны: плоскость ⊥ aAx через bP
        num = dot([da.const(bP[k]) - P[k] for k in range(3)], aAx)
        tt = da.div(num, dot(dirv, aAx))
        Q = [P[k] + da.mul(dirv[k], tt) for k in range(3)]
    else:                                                        # клин: пролёт до плоскости грани B
        num = dot([da.const(bP[k]) - P[k] for k in range(3)], bAx)
        tt = da.div(num, dot(dirv, bAx))
        Q = [P[k] + da.mul(dirv[k], tt) for k in range(3)]
    path = sum(da.mul(Q[k] - P[k], dirv[k]) for k in range(3))
    rel = [Q[k] - da.const(bP[k]) for k in range(3)]
    return [dot(rel, bU), da.mul(one, dot(dirv, bU)), dot(rel, bV), da.mul(one, dot(dirv, bV)), t + path, d]


def edge(st, k, da=None, e=0.0, psi=0.0, rinv=0.0):
    """Тонкая краевая линза грани изгиба (как в ядре): px += k·x, py −= k_v·y.
    Без фринджа k_v = k; с фринджем (ψ≠0, HGAP/FINT) k_v = tg(E − ψ/(1+δ))/ρ — ряд по δ (хроматичность края)."""
    x, px, y, py, t, d = st
    if not psi:
        return [x, px + k * x, y, py - k * y, t, d]
    kv = rinv * da.tan(da.const(e) - psi * da.inv(da.const(1.0) + d))
    return [x, px + k * x, y, py - da.mul(kv, y), t, d]


def sector_edge(da, st, m, which):
    """Грань секторного изгиба ядра над рядами (Element::body_sector): which = −1 — вход, +1 — выход.
    FSE (fs = 1 + fse): kE·fs, ψ·fs, kv·fs; edge_order = 2 — грань TRANSPORT 2-го порядка (Element::applyEdge2,
    порт matrix_tracker._edge2 над рядами); без FSE и при edge_order = 1 — прежняя линза edge() бит в бит."""
    i = 1 if which < 0 else 2
    k = getattr(m, f"kEdge{i}")
    e, psi, rinv = getattr(m, f"edge{i}", 0.0), getattr(m, f"psi{i}", 0.0), getattr(m, "rinv", 0.0)
    fse = float(getattr(m, "fse", 0.0) or 0.0)
    eo = int(getattr(m, "edge_order", 1) or 1)
    if not fse and eo < 2:
        return edge(st, k, da, e, psi, rinv)
    fs = 1.0 + fse
    x, px, y, py, t, d = st
    one = da.const(1.0) + d
    kE, psf = (k * fs, psi * fs) if fse else (k, psi)
    kv = rinv * da.tan(da.const(e) - psf * da.inv(one)) if psf else da.const(k)
    if fse:
        kv = fs * kv
    if eo < 2:
        return [x, px + kE * x, y, py - da.mul(kv, y), t, d]
    h = 1.0 / (-float(m.Leff) / m.theta0)                       # ρ0 = −L/θ0, как у тела
    sg = -1.0 if h < 0.0 else 1.0
    ha0 = abs(h); ha = ha0 * fs
    if ha == 0.0:
        return st
    ipz = da.inv(da.sqrt(da.mul(one, one) - da.mul(px, px) - da.mul(py, py)))
    ione = da.inv(one)
    x0, xp0, y0, yp0 = sg * x, sg * da.mul(px, ipz), y, da.mul(py, ipz)
    hh = ha * ione
    tE = kE / ha; t2 = tE * tE; s2 = 1.0 + t2
    n = -m.k1 / (ha0 * ha0)
    w = float(which); h2 = da.mul(hh, hh)
    R21, R43 = kE * ione, -da.mul(kv, ione)
    T111, T133 = (w / 2.0 * t2) * hh, (-w / 2.0 * s2) * hh
    T211 = (-n * tE) * h2 if which == -1 else (-(n + t2 / 2.0) * tE) * h2
    T221 = (-w * t2) * hh; T331 = T221; T441 = -T331
    T233 = ((n + 0.5 + t2) * tE) * h2 if which == -1 else ((n - t2 / 2.0) * tE) * h2
    T243, T432 = (w * t2) * hh, (w * s2) * hh
    T431 = ((2.0 * n + (s2 if which == 1 else 0.0)) * tE) * h2
    xx, yy, xy = da.mul(x0, x0), da.mul(y0, y0), da.mul(x0, y0)
    xn = x0 + da.mul(T111, xx) + da.mul(T133, yy)
    xpn = (xp0 + da.mul(R21, x0) + da.mul(T211, xx) + da.mul(T221, da.mul(x0, xp0)) + da.mul(T233, yy)
           + da.mul(T243, da.mul(y0, yp0)))
    yn = y0 + da.mul(T331, xy)
    ypn = yp0 + da.mul(R43, y0) + da.mul(T441, da.mul(yp0, x0)) + da.mul(T431, xy) + da.mul(T432, da.mul(xp0, y0))
    iq = da.inv(da.sqrt(da.const(1.0) + da.mul(xpn, xpn) + da.mul(ypn, ypn)))
    return [sg * xn, sg * da.mul(one, da.mul(xpn, iq)), yn, da.mul(one, da.mul(ypn, iq)), t, d]


def _csbend_fields(da, X, Y, b1, b2, b3, h):
    """Нормированное поле комбинированной функции (Fx, Fy) над рядами — csbend_fields ядра при b4 = 0."""
    h2, h3 = h * h, h ** 3
    x2, y2 = da.mul(X, X), da.mul(Y, Y)
    x3, xy2 = da.mul(x2, X), da.mul(X, y2)
    Fy = (da.const(1.0) + b1 * X + 0.5 * b2 * x2 + (b3 / 6.0) * x3
          + (-(h * b1) / 2.0 - b2 / 2.0) * y2
          + ((h2 * b1) / 2.0 - (h * b2) / 2.0 - b3 / 2.0) * xy2
          + (-(h3 * b1) / 2.0 + (h2 * b2) / 2.0 - (h * b3) / 4.0) * da.mul(x2, y2)
          + ((h3 * b1) / 24.0 - (h2 * b2) / 24.0 + (h * b3) / 12.0) * da.mul(y2, y2))
    Fx = (b1 * Y + b2 * da.mul(X, Y) + (b3 / 2.0) * da.mul(x2, Y)
          + ((h2 * b1) / 6.0 - (h * b2) / 6.0 - b3 / 6.0) * da.mul(y2, Y)
          + (-(h3 * b1) / 3.0 + (h2 * b2) / 3.0 - (h * b3) / 6.0) * da.mul(xy2, Y))
    return Fx, Fy


def _mpoly(da, mp, X, Y):
    """S = Σ (Bₙ + i·Aₙ)(X + iY)ⁿ Горнером над рядами (Element::mpoly); mp = (B, A) — прекэш mpB/mpA."""
    B, A = mp
    N = len(B) - 1
    re, im = da.const(B[N]), da.const(A[N])
    for n in range(N - 1, -1, -1):
        re, im = (da.mul(re, X) - da.mul(im, Y) + da.const(B[n]),
                  da.mul(im, X) + da.mul(re, Y) + da.const(A[n]))
    return re, im


def _extra_force(da, X, Y, ks, mp):
    """Сила сверх нормальных k1…k3: скью-квадруполь ks и полином мультиполей (Δpx = −ks·y − Re S,
    Δpy = −ks·x + Im S на единицу длины, как кик-тело ядра). Возврат (fx, fy) или None."""
    if not ks and not mp:
        return None
    fx, fy = -ks * Y, -ks * X
    if mp:
        re, im = _mpoly(da, mp, X, Y)
        fx, fy = fx - re, fy + im
    return fx, fy


def field_sector(da, h, b1, b2, b3, ks=0.0, mp=None, fs=1.0):
    """Векторное поле секторного тела ядра (порт CSBEND): точный криволинейный дрейф + кик поля.
    ks, mp — скью-квадруполь и полином мультиполей с множителем кривизны 1 + h·x (как _body_sector_symplectic);
    fs = 1 + fse — ошибка поля: сила поля ×fs, кривизна опорной дуги h прежняя (Element::body_sector)."""
    X, QX, Y, QY, T, D = da.identity()
    one = da.const(1.0) + D
    ps = da.sqrt(da.mul(one, one) - da.mul(QX, QX) - da.mul(QY, QY))
    ips = da.inv(ps)
    hx = da.const(1.0) + h * X
    Fx, Fy = _csbend_fields(da, X, Y, b1, b2, b3, h)
    hf = h * fs
    fpx, fpy = h * ps - hf * da.mul(hx, Fy), hf * da.mul(hx, Fx)
    ex = _extra_force(da, X, Y, ks, mp)
    if ex is not None:
        fpx, fpy = fpx + fs * da.mul(hx, ex[0]), fpy + fs * da.mul(hx, ex[1])
    return [da.mul(hx, da.mul(QX, ips)), fpx, da.mul(hx, da.mul(QY, ips)),
            fpy, da.mul(hx, da.mul(one, ips)), da.const(0.0)]


def field_multipole(da, k1, k1v, k2, k3, ks=0.0, cx=0.0, cy=0.0, mp=None):
    """Векторное поле прямого мультиполя ядра (KQUAD/KSEXT/KOCT): точный дрейф + сила. ks — скью-квадруполь,
    cx, cy — постоянная сила на единицу длины (θ0 прямого элемента и кик коррекции, распределённо), mp — полином."""
    X, QX, Y, QY, T, D = da.identity()
    one = da.const(1.0) + D
    ips = da.inv(da.sqrt(da.mul(one, one) - da.mul(QX, QX) - da.mul(QY, QY)))
    x2, y2 = da.mul(X, X), da.mul(Y, Y)
    fpx = -k1 * X - 0.5 * k2 * (x2 - y2) - (k3 / 6.0) * (da.mul(x2, X) - 3.0 * da.mul(X, y2))
    fpy = k1v * Y + k2 * da.mul(X, Y) + (k3 / 6.0) * (3.0 * da.mul(x2, Y) - da.mul(y2, Y))
    ex = _extra_force(da, X, Y, ks, mp)
    if ex is not None:
        fpx, fpy = fpx + ex[0], fpy + ex[1]
    if cx:
        fpx = fpx + da.const(cx)
    if cy:
        fpy = fpy + da.const(cy)
    return [da.mul(QX, ips), fpx, da.mul(QY, ips), fpy, da.mul(one, ips), da.const(0.0)]


def flow(da, f, L):
    """Точное решение z′ = f(z) на длине L: коэффициенты рядов z(L) = exp(L·D)·z, D = Σ fᵢ·∂ᵢ."""
    from scipy.linalg import expm                      # лениво: импорт scipy.linalg ~1 с, нужен только точным телам
    D = sum(da.mulmat(f[v]) @ da.dmat(v) for v in range(da.nv))
    E = expm(L * D)
    return [E @ da.var(v) for v in range(da.nv)]


def sector_slices(da, L, h, b1, b2, b3, nsl, dk, ks=0.0, mp=None, fs=1.0):
    """Тело секторного изгиба СРЕЗОВЫМ интегратором ядра (body_sector без излучения и краёв: nsl срезов,
    схема Йошиды dk = (доли дрейфа, доли кика)) над рядами — коэффициенты = точные производные отображения
    интегратора. Опорная частица при конечных срезах с дуги сходит: у ряда есть свободный член. fs = 1 + fse — поле
    (и скью/полином) ×fs, как у ядра."""
    rho0 = 1.0 / h
    dfrac, kfrac = dk
    s = L / nsl
    X, QX, Y, QY, T, DP = da.identity()
    one = da.const(1.0) + DP
    one2 = da.mul(one, one)
    dist = da.const(0.0)
    sinA = [math.sin(s * d / rho0) for d in dfrac]
    cosA = [math.cos(s * d / rho0) for d in dfrac]
    for _ in range(nsl):
        for j in range(len(dfrac)):
            f = da.sqrt(one2 - da.mul(QY, QY))                       # точный секторный дрейф (по кругу)
            sphi = da.div(QX, f)
            cphi = da.sqrt(da.const(1.0) - da.mul(sphi, sphi))
            sine = sinA[j] * cphi + cosA[j] * sphi                     # sin(dsh/ρ + φ)
            icosi = da.inv(cosA[j] * cphi - sinA[j] * sphi)            # 1/cos(dsh/ρ + φ)
            QX = da.mul(f, sine)
            factor = da.mul(da.div(da.mul(da.const(rho0) + X, cphi), f),
                            da.mul(sine, icosi) - da.div(sphi, cphi))
            Y = Y + da.mul(QY, factor)
            dist = dist + da.mul(factor, one)
            fr = da.mul(cphi, icosi)
            X = rho0 * (fr - da.const(1.0)) + da.mul(fr, X)
            if kfrac[j] == 0.0:
                break
            ds = s * kfrac[j]                                          # кик поля с множителем (1 + X/ρ)
            Fx, Fy = _csbend_fields(da, X, Y, b1, b2, b3, h)
            hx = da.const(1.0) + h * X
            QX = QX - (ds * h * fs) * da.mul(hx, Fy)
            QY = QY + (ds * h * fs) * da.mul(hx, Fx)
            ex = _extra_force(da, X, Y, ks, mp)                       # скью ks и полином (× (1 + X/ρ))
            if ex is not None:
                QX = QX + (ds * fs) * da.mul(hx, ex[0])
                QY = QY + (ds * fs) * da.mul(hx, ex[1])
    return [X, QX, Y, QY, T + dist, DP]


def kicker_slices(da, L, cx, cy, nsl):
    """Корректор («ящик», body_kicker): nsl раз дрейф(ds/2) → кик θ/nsl → дрейф(ds/2); cx, cy — полный кик."""
    st = da.identity()
    ds = L / nsl
    for _ in range(nsl):
        st = drift(da, st, ds / 2.0)
        st = [st[0], st[1] + da.const(cx / nsl), st[2], st[3] + da.const(cy / nsl), st[4], st[5]]
        st = drift(da, st, ds / 2.0)
    return st


def multipole_slices(da, L, k1, k1v, k2, k3, nsl, dk, ks=0.0, cx=0.0, cy=0.0, mp=None):
    """Тело прямого мультиполя СРЕЗОВЫМ интегратором ядра (body_kick: дрейф по слопу + кик, схема Йошиды).
    ks, cx, cy, mp — как у field_multipole."""
    dfrac, kfrac = dk
    ds = L / nsl
    st = da.identity()
    for _ in range(nsl):
        for j in range(len(dfrac)):
            st = drift(da, st, ds * dfrac[j])
            if kfrac[j] == 0.0:
                break
            kf = ds * kfrac[j]
            x, px, y, py, t, d = st
            x2, y2 = da.mul(x, x), da.mul(y, y)
            px = px + kf * (-k1 * x - 0.5 * k2 * (x2 - y2) - (k3 / 6.0) * (da.mul(x2, x) - 3.0 * da.mul(x, y2)))
            py = py + kf * (k1v * y + k2 * da.mul(x, y) + (k3 / 6.0) * (3.0 * da.mul(x2, y) - da.mul(y2, y)))
            ex = _extra_force(da, x, y, ks, mp)
            if ex is not None:
                px, py = px + kf * ex[0], py + kf * ex[1]
            if cx:
                px = px + da.const(kf * cx)
            if cy:
                py = py + da.const(kf * cy)
            st = [x, px, y, py, t, d]
    return st


def _yoshida_dk(order):
    """Доли дрейфа и кика схемы Йошиды порядка 2/4/6 — как ядро (matrix_tracker._yoshida)."""
    import matrix_tracker as mt
    return mt._yoshida(int(order))


# ============================================================================ оборот
class RingMap:
    """Отображение оборота кольца до порядка N по описанию магнитов (атрибуты mags/plane кольца)."""

    def __init__(self, ring, order=4, slices=None, engine=None):
        """slices — тело элемента: None — точное решение (предел срезов → ∞); "ring" — срезы и схема Йошиды
        самого трекера у каждого элемента (m._nsl_sector, m._yoshida_dk — как у C++-ядра); целое n — n срезов
        у всех тел (схема — элемента, иначе 4-го порядка). engine — "cpp" (C++-ядро, src/analytic_map.h; по умолчанию
        у CppRing), "py" (этот эталон) или None (env SS_ANALYTIC, иначе cpp, если кольцо умеет): см. one_turn."""
        if not (slices is None or slices == "ring"
                or (isinstance(slices, int) and not isinstance(slices, bool) and slices > 0)):
            raise ValueError("slices: None, \"ring\" или целое > 0")
        self.ring, self.da, self.slices = ring, _da(6, order), slices
        self.engine = engine
        self._body = {}

    def _slicing(self, m):
        """(nsl, (доли дрейфа, доли кика)) тела m в варианте slices."""
        dk = getattr(m, "_yoshida_dk", None) or _yoshida_dk(4)
        if self.slices == "ring":
            nsl = getattr(m, "_nsl_sector", None)
            if not nsl:
                raise ValueError(f"slices=\"ring\": у элемента {getattr(m, 'dev', '?')} нет срезов трекера")
            return int(nsl), (tuple(dk[0]), tuple(dk[1]))
        return int(self.slices), (tuple(dk[0]), tuple(dk[1]))

    def _body_map(self, m):
        """Ряды тела магнита (кэш по параметрам: одинаковые магниты считаются один раз)."""
        L = float(m.Leff)
        sl = None if self.slices is None else self._slicing(m)
        ks = float(getattr(m, "ks", 0.0) or 0.0)
        mp = ((tuple(m.mpB), tuple(m.mpA)) if getattr(m, "mp_on", False) else None)
        if getattr(m, "sector", False):
            rho0 = -L / m.theta0; h = 1.0 / rho0
            fs = 1.0 + float(getattr(m, "fse", 0.0) or 0.0)          # FSE: поле ×(1+fse), геометрия та же
            key = ("s", L, h, m.k1, m.k2, m.k3, ks, mp, sl, fs)
            if key not in self._body:
                b = (m.k1 * rho0, m.k2 * rho0, m.k3 * rho0)
                self._body[key] = (flow(self.da, field_sector(self.da, h, *b, ks=ks, mp=mp, fs=fs), L) if sl is None
                                   else sector_slices(self.da, L, h, *b, *sl, ks=ks, mp=mp, fs=fs))
            return self._body[key]
        # кик-тело: θ0 прямого элемента и кик коррекции hkick/vkick — постоянная сила по длине (как body_kick)
        cx = (float(m.theta0 or 0.0) + float(getattr(m, "hkick", 0.0) or 0.0)) / L
        cy = float(getattr(m, "vkick", 0.0) or 0.0) / L
        key = ("k", L, m.k1, m.k1v, m.k2, m.k3, ks, cx, cy, mp, sl)
        if key not in self._body:
            self._body[key] = (flow(self.da, field_multipole(self.da, m.k1, m.k1v, m.k2, m.k3, ks, cx, cy, mp), L)
                               if sl is None
                               else multipole_slices(self.da, L, m.k1, m.k1v, m.k2, m.k3, *sl, ks=ks, cx=cx, cy=cy,
                                                     mp=mp))
        return self._body[key]

    def _kicker_map(self, m):
        """Корректор («ящик», body_kicker): θ0 (у Python-кольца ring_cpp в нём уже hkick) и vkick — распределённо."""
        L = float(m.Leff)
        cx, cy = float(m.theta0 or 0.0), float(getattr(m, "vkick", 0.0) or 0.0)
        nsl = int(getattr(m, "_nsl_box", 0) or getattr(m, "nsl", 0) or 40) if self.slices == "ring" else (
            None if self.slices is None else int(self.slices))
        key = ("b", L, cx, cy, nsl)
        if key not in self._body:
            self._body[key] = (flow(self.da, field_multipole(self.da, 0.0, 0.0, 0.0, 0.0, 0.0, cx / L, cy / L), L)
                               if nsl is None else kicker_slices(self.da, L, cx, cy, nsl))
        return self._body[key]

    def _kick_out(self, st, m):
        """Кик коррекции hkick/vkick на выходе тела (изгиб и тела со своей физикой — Element::withKick C++);
        нулевые кики — ряды не трогаются (бит-в-бит прежнее)."""
        hk, vk = float(getattr(m, "hkick", 0.0) or 0.0), float(getattr(m, "vkick", 0.0) or 0.0)
        if not (hk or vk):
            return st
        x, px, y, py, t, d = st
        return [x, px + self.da.const(hk), y, py + self.da.const(vk), t, d]

    def element(self, st, m):
        da = self.da
        if getattr(m, "mat", None) is not None:
            return self._kick_out(self._matrix(st, m), m)
        if getattr(m, "sol_ks", 0.0):
            return self._kick_out(self._solenoid(st, m), m)
        if getattr(m, "bb6", None) is not None:
            raise ValueError("ring_map: 6D встречный пучок (буст + срезы) рядами не разлагается — используйте трекинг "
                             "(ra.one_turn_matrix) или ring_matrix")
        if getattr(m, "lens", None) is not None:
            return self._kick_out(self._lens(st, m), m)
        if getattr(m, "esep", None) is not None:        # сепаратор — точное решение рядами
            import lens_field as lf
            Ex, Ey, E0 = m.esep
            p = self._particle()
            if p is None:
                return self._kick_out(lf.esep_track(st, Ex, Ey, float(m.Leff), E0, ops=da), m)
            return self._kick_out(lf.esep_track(st, Ex, Ey, float(m.Leff), E0, ops=da, mass_mev=p.mass_mev,
                                                charge=p.charge), m)
        import ring_matrix as _rmx
        mat_ = _rmx.matter_momentum(m, self._particle(), getattr(self.ring, "design_mev", None))
        if mat_ is not None and mat_[0] == "exp":       # вещество — Element::body_matter без шума
            f = mat_[1]
            x, px, y, py, t, d = drift(da, st, float(m.Leff))
            return self._kick_out([x, f * px, y, f * py, t, f * d + da.const(f - 1.0)], m)
        if mat_ is not None:                            # ионизационная потеря ΔE: P1(P0) рядами, px, py ×P1/P0
            dE, pc, mass = mat_[1]
            x, px, y, py, t, d = drift(da, st, float(m.Leff))
            P0 = da.const(1.0) + d
            E1 = da.sqrt(da.mul(P0, P0) * (pc * pc) + da.const(mass * mass)) - da.const(dE)
            P1 = da.sqrt(da.mul(E1, E1) - da.const(mass * mass)) * (1.0 / pc)
            f = da.mul(P1, da.inv(P0))
            return self._kick_out([x, da.mul(f, px), y, da.mul(f, py), t, P1 - da.const(1.0)], m)
        if getattr(m, "mp_on", False) and float(m.Leff) == 0.0:
            return self._thin(st, m)
        if getattr(m, "sector", False):
            st = sector_edge(da, st, m, -1)
            st = da.compose(self._body_map(m), st)
            st = sector_edge(da, st, m, +1)
            return self._kick_out(st, m)                # кик изгиба — на выходе тела, как в ядре
        if getattr(m, "kick_sector", False):
            fr = int(getattr(m, "qfringe", 0) or 0) if m.k1 else 0
            if fr & 1:
                st = self._qfringe(st, m.k1, 1.0)
            st = da.compose(self._body_map(m), st)
            return self._qfringe(st, m.k1, -1.0) if fr & 2 else st
        L = float(m.Leff)
        th, vk = float(getattr(m, "theta0", 0.0) or 0.0), float(getattr(m, "vkick", 0.0) or 0.0)
        if th or vk:                                    # корректор («ящик»): кик распределён по длине
            if L == 0.0:
                x, px, y, py, t, d = st
                return [x, px + da.const(th), y, py + da.const(vk), t, d]
            return da.compose(self._kicker_map(m), st)
        return drift(da, st, L)

    def _particle(self):
        """Частица кольца (None — электрон: прежняя арифметика бит в бит)."""
        from synchrotronsim import particles as _pt
        p = _pt.of_ring(self.ring) if self.ring is not None else _pt.ELECTRON
        return None if (p.is_electron and p.charge == -1.0) else p

    # ---- новые тела (ядро: src/matrix_core.h) ----
    def _one_plus(self, d):
        return self.da.const(1.0) + d

    def _qfringe(self, st, k1, sgn):
        """Жёсткий край квадруполя (Ли-Уайтинг) — Element::quadFringe."""
        da = self.da
        x, px, y, py, t, d = st
        P = self._one_plus(d)
        u = (sgn * k1 / 12.0) * da.inv(P)
        x2, y2, xy = da.mul(x, x), da.mul(y, y), da.mul(x, y)
        gx = da.mul(da.mul(u, x2 + 3.0 * y2), x)
        gy = da.mul(da.mul(u, y2 + 3.0 * x2), y)
        dpx = 3.0 * da.mul(u, 2.0 * da.mul(xy, py) - da.mul(x2 + y2, px))
        dpy = 3.0 * da.mul(u, 2.0 * da.mul(xy, px) - da.mul(x2 + y2, py))
        t = t - da.mul(da.mul(gy, py) - da.mul(gx, px), da.inv(P))
        return [x + gx, px + dpx, y - gy, py - dpy, t, d]

    def _solenoid(self, st, m):
        """Точный соленоид — Element::body_solenoid."""
        da = self.da
        k, L = 0.5 * float(m.sol_ks), float(m.Leff)
        x, px, y, py, t, d = st
        P = self._one_plus(d)
        pix, piy = px + k * y, py - k * x
        pz = da.sqrt(da.mul(P, P) - da.mul(pix, pix) - da.mul(piy, piy))
        ipz = da.inv(pz)
        phi = (2.0 * k * L) * ipz
        c, s = da.cos(phi), da.sin(phi)
        one_c = da.const(1.0) - c
        x1 = x + (da.mul(pix, s) + da.mul(piy, one_c)) * (1.0 / (2.0 * k))
        y1 = y + (da.mul(piy, s) - da.mul(pix, one_c)) * (1.0 / (2.0 * k))
        pix1 = da.mul(pix, c) + da.mul(piy, s)
        piy1 = da.mul(piy, c) - da.mul(pix, s)
        return [x1, pix1 - k * y1, y1, piy1 + k * x1, t + L * da.mul(P, ipz), d]

    def _matrix(self, st, m):
        """Матричный элемент — Element::body_matrix (продольная координата не входит)."""
        da = self.da
        Cm, Rm, Tm = m.mat
        z = list(st)
        out = []
        for i in range(6):
            v = da.const(float(Cm[i]))
            for j in range(6):
                if j != 4 and Rm[i, j]:
                    v = v + float(Rm[i, j]) * z[j]
            if Tm is not None:
                for j in range(6):
                    for q in range(6):
                        if Tm[i, j, q]:
                            v = v + float(Tm[i, j, q]) * da.mul(z[j], z[q])
            out.append(v)
        out[4] = z[4] + da.const(float(m.Leff)) + out[4]        # путь L — только свободному члену
        return out

    def _lens(self, st, m):
        """Линза-пучок / НЛ-линза — Element::body_lens (срезы дрейф·удар·дрейф)."""
        L, s0 = float(m.Leff), float(getattr(m, "lens_s", 0.0))
        if L == 0.0:
            return self._lens_kick(st, m.lens, 1.0, s0)
        n = max(1, int(getattr(m, "lens_nsl", 1) or 1))
        for i in range(n):
            st = drift(self.da, st, L / n / 2)
            st = self._lens_kick(st, m.lens, 1.0 / n, s0 + (i + 0.5) * L / n)
            st = drift(self.da, st, L / n / 2)
        return st

    def _lens_kick(self, st, p, frac, s_ref=0.0):
        """Удар линзы рядами: гаусс — интеграл по панелям Гаусса–Кронрода скаляра в точке разложения (подынтегральное
        ряд: exp ряда); диск/кольцо — формула участка точки разложения; НЛ — комплексный ряд f′(ζ0 + w)."""
        import lens_field as lf
        da = self.da
        x, px, y, py, t, d = st
        dpx, dpy = da.const(0.0), da.const(0.0)
        if p["K"]:
            g = da.const(1.0)
            if p["sz"] > 0:
                u = (t - da.const(p["z0"] + s_ref)) * (1.0 / p["sz"])     # t ряда — t0 + путь (как ядро)
                g = da.exp(-0.5 * da.mul(u, u))
            X, Y = x - da.const(p["x0"]), y - da.const(p["y0"])
            if p["prof"] == 0:
                a, b = 2 * p["sx"] ** 2, 2 * p["sy"] ** 2
                X2, Y2 = da.mul(X, X), da.mul(Y, Y)
                Ix, Iy = da.const(0.0), da.const(0.0)
                sa = math.sqrt(a)
                for lo, hi, _ in lf.panels(float(X[0]), float(Y[0]), p["sx"], p["sy"]):
                    c, h = 0.5 * (lo + hi), 0.5 * (hi - lo)
                    for s, w in zip(c + h * lf.NODES, lf.WK * h):
                        A = a + (b - a) * s * s
                        E = da.exp(-(s * s / a) * X2 - (s * s / A) * Y2)
                        Ix = Ix + (w * 2 * s / (sa * math.sqrt(A))) * E
                        Iy = Iy + (w * 2 * s * sa / (A * math.sqrt(A))) * E
            else:
                U = da.mul(X, X) + da.mul(Y, Y)
                u0, a1, a2 = float(U[0]), p["r1"] ** 2, p["r2"] ** 2
                if (p["prof"] == 1 and u0 <= a2) or (p["prof"] == 2 and u0 <= a1):
                    Ix = da.const(1.0 / a2 if p["prof"] == 1 else 0.0)
                elif p["prof"] == 2 and u0 <= a2:
                    Ix = (da.const(1.0) - a1 * da.inv(U)) * (1.0 / (a2 - a1))
                else:
                    Ix = da.inv(U)
                Iy = Ix
            k = p["K"] * frac
            dpx = dpx - k * da.mul(g, da.mul(X, Ix))
            dpy = dpy - k * da.mul(g, da.mul(Y, Iy))
        if p["nk"]:
            c = p["nc"]
            coef = lf.dn_fprime_series(complex(float(x[0]), float(y[0])) / c, self.da.N)
            wx, wy = (x - da.const(float(x[0]))) * (1.0 / c), (y - da.const(float(y[0]))) * (1.0 / c)
            re, im = da.const(coef[-1].real), da.const(coef[-1].imag)
            for ck in coef[-2::-1]:
                re, im = (da.mul(re, wx) - da.mul(im, wy) + da.const(ck.real),
                          da.mul(im, wx) + da.mul(re, wy) + da.const(ck.imag))
            kk = p["nk"] / c * frac
            dpx = dpx - kk * re
            dpy = dpy + kk * im
        return [x, px + dpx, y, py + dpy, t, d]

    def _thin(self, st, m):
        """Тонкий мультиполь (L = 0) — Element::body_thin: Δpx = −Re S, Δpy = +Im S, S = Σ (Bₙ + iAₙ)(x + iy)ⁿ."""
        da = self.da
        x, px, y, py, t, d = st
        K, J = list(getattr(m, "mpK", []) or []), list(getattr(m, "mpJ", []) or [])
        N = max(len(K), len(J)) - 1
        f = [math.factorial(n) for n in range(N + 1)]
        B = [(K[n] if n < len(K) else 0.0) / f[n] for n in range(N + 1)]
        A = [(J[n] if n < len(J) else 0.0) / f[n] for n in range(N + 1)]
        re, im = da.const(B[N]), da.const(A[N])
        for n in range(N - 1, -1, -1):
            re, im = (da.mul(re, x) - da.mul(im, y) + da.const(B[n]),
                      da.mul(im, x) + da.mul(re, y) + da.const(A[n]))
        hk, vk = float(getattr(m, "hkick", 0.0) or 0.0), float(getattr(m, "vkick", 0.0) or 0.0)
        return [x, px - re + da.const(hk), y, py + im + da.const(vk), t, d]

    def one_turn(self, state=None):
        """Ряды отображения оборота: плоскость → стык → магнит → … → стык → плоскость."""
        if state is None:
            M = self._cpp_one_turn()
            if M is not None:
                return M
        r, da = self.ring, self.da
        st = state or da.identity()
        prev = r.plane
        for m in r.mags:
            st = junction(da, st, prev.fr_out, m.fr_in, getattr(m, "same_plane_as_prev", False))
            st = self.element(st, m)
            prev = m
        import ring_matrix as rm                        # открытая линия — до финиша, кольцо — снова плоскость старта
        return junction(da, st, prev.fr_out, rm._finish(r).fr_in, False)

    def _cpp_one_turn(self):
        """Оборот C++-ядром (src/analytic_map.h, Ring.analytic_map / ANMAP) по ТЕКУЩЕМУ состоянию ядра — те же ряды
        (6 векторов коэффициентов в порядке мономов self.da). None — считать эталоном: engine="py", кольцо без
        C++-аналитики, элемент не поддержан ядром (линзы, сепаратор…) или ряд вне области (эталон бросит своё)."""
        if self.ring is None:
            return None
        import ring_matrix as rm
        if not rm._use_cpp(self.ring, self.engine) or not hasattr(self.ring, "analytic_map_flat"):
            if str(self.engine or "").lower() == "cpp" and not hasattr(self.ring, "analytic_map_flat"):
                raise ValueError("engine='cpp': у кольца нет C++-отображения (нужен ring_cpp.CppRing)")
            return None
        sl = 0 if self.slices is None else (-1 if self.slices == "ring" else int(self.slices))
        mass, charge = rm._ring_particle(self.ring)
        pay = [float(self.da.N), float(sl), float(getattr(self.ring, "design_mev", 0.0) or 0.0), mass, charge]
        try:
            out = np.asarray(self.ring.analytic_map_flat(pay), float)
        except (AttributeError, RuntimeError, TypeError):  # модуль/сервер без ANMAP — эталон
            return None
        if out.size < 4 or out[0] != 0 or int(out[3]) != self.da.n:
            return None
        n = self.da.n
        return [out[4 + i * n: 4 + (i + 1) * n].copy() for i in range(6)]

    # ---- производные показатели
    def closed_orbit_series(self, M):
        """Замкнутая орбита (x, px, y, py) как ряд по δ: z = M(z, δ) при t = 0."""
        da = self.da
        R = np.array([[da.coef(M[i], np.eye(6, dtype=int)[j]) for j in range(4)] for i in range(4)])
        inv = np.linalg.inv(np.eye(4) - R)
        dvar = da.var(5)
        z = [da.const(0.0) for _ in range(4)]
        for _ in range(da.N + 2):
            full = z + [da.const(0.0), dvar]
            Mz = da.compose(M[:4], full)
            rhs = [Mz[i] - sum(R[i, j] * z[j] for j in range(4)) for i in range(4)]
            z = [sum(inv[i, j] * rhs[j] for j in range(4)) for i in range(4)]
        return z + [da.const(0.0), dvar]

    def _delta_coefs(self, a):
        return np.array([self.da.coef(a, (0, 0, 0, 0, 0, k)) for k in range(self.da.N + 1)])

    def chromaticity(self, M=None, nu_int=(0, 0)):
        """ν(δ) из линеаризации отображения вокруг орбиты с δ. Возврат dict: nux, nuy, xi_x, xi_y
        (производные dᵏν/dδᵏ, k = 0…N−1; точны до N−1), orbit (ряды замкнутой орбиты)."""
        da = self.da
        M = M or self.one_turn()
        co = self.closed_orbit_series(M)
        A = [[da.compose([da.deriv(M[i], j)], co)[0] for j in range(4)] for i in range(4)]
        out = dict(orbit=co)
        for pl, (i, k) in (("x", (0, 1)), ("y", (2, 3))):
            c = 0.5 * (A[i][i] + A[k][k])                     # cos μ(δ) — ряд по δ
            sgn = 1.0 if A[i][k][0] > 0 else -1.0
            s = sgn * da.sqrt(da.const(1.0) - da.mul(c, c))    # sin μ(δ)
            mu0 = math.atan2(s[0], c[0]) % (2 * math.pi)
            dmu = -da.mul(da.deriv(c, 5), da.inv(s))          # dμ/dδ
            cd = self._delta_coefs(dmu)
            mu = np.zeros(da.N + 1); mu[0] = mu0
            for n in range(da.N):
                mu[n + 1] = cd[n] / (n + 1)
            nu = mu / (2 * math.pi)
            nu[0] += nu_int[0 if pl == "x" else 1]
            fac = np.array([math.factorial(n) for n in range(da.N + 1)])
            out["nu" + pl] = nu[0]
            out["xi_" + pl] = (nu * fac)[: da.N]              # ν, ξ1, ξ2, ξ3 (при N = 4)
        return out

    def momentum_compaction(self, M=None, co=None):
        """Путь по замкнутой орбите: C(δ) = C·(1 + αc·δ + αc2·δ² + …). Возврат (C, [αc, αc2, …])."""
        da = self.da
        M = M or self.one_turn()
        co = co or self.closed_orbit_series(M)
        P = self._delta_coefs(da.compose([M[4]], co)[0])
        return P[0], P[1:] / P[0]

    def slip_factor(self, M=None, co=None):
        """Коэффициент скольжения частицы кольца до второго порядка: ΔT/T = η0·δ + η1·δ² (период обращения по
        замкнутой орбите с δ). Уплотнение орбит ΔC/C = αc·δ + α1·δ² (momentum_compaction: αc2 ≡ α1) и β(δ) частицы:
        η0 = αc − 1/γ², η1 = α1 − η0/γ² + 3β²/(2γ²) (energy.slip_factor). Возврат dict: alphac, alpha1, eta0, eta1,
        gamma, gamma_t, particle, below_transition (η0 < 0)."""
        from synchrotronsim import energy as en, particles as _pt
        p = _pt.of_ring(self.ring)
        _, a = self.momentum_compaction(M, co)
        ac, a1 = float(a[0]), float(a[1]) if len(a) > 1 else float("nan")
        pc = float(self.ring.design_mev)
        eta0 = float(en.slip_factor(ac, pc, p))
        eta1 = float(en.slip_factor(ac, pc, p, alpha1=a1, delta=1.0)) - eta0
        return dict(alphac=ac, alpha1=a1, eta0=eta0, eta1=eta1, gamma=float(en.gamma(pc, p)),
                    gamma_t=float(en.gamma_t(ac)), particle=p.name, below_transition=bool(eta0 < 0))


# ============================================================================ нормальная форма
S4 = np.array([[0.0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]])   # симплектическая форма 4×4


class CDA:
    """Комплексные ряды над той же алгеброй мономов (умножение — через вещественные части)."""

    def __init__(self, da):
        self.da = da
        self.n = da.n

    def zero(self):
        return np.zeros(self.n, complex)

    def var(self, v):
        return self.da.var(v).astype(complex)

    def identity(self):
        return [self.var(v) for v in range(self.da.nv)]

    def mul(self, a, b):
        m = self.da.mul
        ar, ai, br, bi = a.real, a.imag, b.real, b.imag
        return (m(ar, br) - m(ai, bi)) + 1j * (m(ar, bi) + m(ai, br))

    def monomials(self, state):
        out = np.empty((self.n, self.n), complex)
        out[0] = 0.0; out[0][0] = 1.0
        for i in range(1, self.n):
            out[i] = self.mul(out[self.da.parent[i]], state[self.da.pvar[i]])
        return out

    def compose(self, coefs, state):
        mono = self.monomials(state)
        return [c @ mono for c in coefs]

    def coef(self, a, exps):
        return a[self.da.index[tuple(exps)]]


def _map4(rmap, M=None):
    """Поперечное отображение 4×4 вокруг замкнутой орбиты при δ = 0 (t и δ выброшены)."""
    da6 = rmap.da
    M = M or rmap.one_turn()
    co = rmap.closed_orbit_series(M)
    z0 = [float(c[0]) for c in co[:4]]
    st = [da6.var(i, z0[i]) for i in range(4)] + [da6.const(0.0), da6.const(0.0)]
    Ms = da6.compose(M[:4], st)
    da = _da(4, da6.N)
    idx = {}                                         # моном 6 переменных без t и δ → моном 4 переменных
    for i, e in enumerate(da6.monos):
        if e[4] == 0 and e[5] == 0:
            idx[i] = da.index[e[:4]]
    out = []
    for c in Ms:
        v = np.zeros(da.n)
        for i, j in idx.items():
            v[j] += c[i]
        v[0] = 0.0                                   # свободный член — сама орбита
        out.append(v)
    return da, out


def _eigen_basis(R):
    """Комплексный базис, в котором линейная часть — поворот: A (столбцы v₁, v̄₁, v₂, v̄₂) и λ."""
    lam, V = np.linalg.eig(R)
    picked = []
    used = np.zeros(len(lam), bool)
    for i in range(len(lam)):
        if used[i] or lam[i].imag <= 0:
            continue
        v = V[:, i]
        plane = 0 if (abs(v[0]) ** 2 + abs(v[1]) ** 2) >= (abs(v[2]) ** 2 + abs(v[3]) ** 2) else 1
        picked.append((plane, lam[i], v)); used[i] = True
    if len(picked) != 2:
        raise RuntimeError("не удалось разделить плоскости: движение связано или неустойчиво")
    picked.sort(key=lambda t: t[0])
    cols, lams = [], []
    for _, l, v in picked:
        n = np.conj(v) @ S4 @ v                      # чисто мнимое; нормируем на −2i
        v = v / math.sqrt(abs(n) / 2.0)
        if (np.conj(v) @ S4 @ v).imag > 0:           # знак: v̄ᵀ S v = −2i
            v = np.conj(v); l = np.conj(l)
        cols += [v, np.conj(v)]; lams += [l, np.conj(l)]
    return np.array(cols).T, np.array(lams)


def _invert_near_identity(cda, t, order):
    """Обратное к T = I + t (t степени ≥ 2): U = I − t∘U, сходится за число шагов порядка."""
    u = cda.identity()
    for _ in range(order):
        tu = cda.compose(t, u)
        u = [cda.var(i) - tu[i] for i in range(4)]
    return u


def normal_form(ring, order=4, rmap=None, slices=None, engine=None):
    """Нормальная форма отображения оборота: сдвиг частот с действием ∂ν/∂J.

    Отображение вокруг замкнутой орбиты переводится в комплексный базис, где линейная часть — поворот
    e^{iμ}, после чего нерезонансные члены убираются заменой переменных степень за степенью. Остаются
    только резонансные: ζ₁ → e^{iμx}·ζ₁·(1 + i·axx·|ζ₁|² + i·axy·|ζ₂|²). Действие J = |ζ|², то есть
    J = (q² + (αq + βp)²)/(2β) — как у elegant (ε = 2J).

    slices — как у RingMap: None — точные тела (предел nsl → ∞); "ring" — та машина, которую трекает ядро
    с его срезами (для сверки с трекингом при том же nsl).

    engine — движок отображения оборота (RingMap: "cpp" у CppRing по умолчанию, "py" — эталон).

    Возврат dict: nux, nuy (дробные), dnux/dJx, dnux/dJy, dnuy/dJx, dnuy/dJy (1/м)."""
    r = rmap or RingMap(ring, order, slices=slices, engine=engine)
    da, M4 = _map4(r)
    return normal_form_of_map(da, M4)


def normal_form_of_map(da, M4):
    """Нормальная форма готового 4-мерного отображения (см. normal_form)."""
    cda = CDA(da)
    unit = np.eye(4, dtype=int)
    R = np.array([[da.coef(M4[i], unit[j]) for j in range(4)] for i in range(4)])
    A, lam = _eigen_basis(R)
    Ainv = np.linalg.inv(A)
    zeta = cda.identity()
    st = [sum(A[i, j] * zeta[j] for j in range(4)) for i in range(4)]        # z = A·ζ
    N = cda.compose([c.astype(complex) for c in M4], st)
    N = [sum(Ainv[i, j] * N[j] for j in range(4)) for i in range(4)]         # ζ' = A⁻¹·M(A·ζ)
    for k in range(2, da.N + 1):                     # убрать нерезонансные члены степени k
        t = [cda.zero() for _ in range(4)]
        hit = False
        for i in range(4):
            for m, e in enumerate(da.monos):
                if da.deg[m] != k or N[i][m] == 0:
                    continue
                lp = np.prod(lam ** np.array(e))
                if abs(lp - lam[i]) < 1e-6:          # резонансный член: остаётся в нормальной форме
                    continue
                t[i][m] = N[i][m] / (lp - lam[i]); hit = True
        if not hit:
            continue
        T = [cda.var(i) + t[i] for i in range(4)]
        Tinv = _invert_near_identity(cda, t, da.N)
        N = cda.compose(cda.compose(Tinv, N), T)     # T⁻¹ ∘ N ∘ T
    # ветвь частоты: у собственного вектора с нормировкой v̄ᵀSv = −2i фаза может идти в обратную сторону,
    # поэтому знак выбирается по частоте Куранта–Снайдера того же блока 2×2
    sgn, nu = {}, {}
    for pl, i in (("x", 0), ("y", 2)):
        m = R[i:i + 2, i:i + 2]; cmu = 0.5 * float(np.trace(m))
        smu = math.copysign(math.sqrt(max(0.0, 1.0 - cmu * cmu)), m[0, 1])
        nu_cs = math.atan2(smu, cmu) % (2 * math.pi) / (2 * math.pi)
        ph = math.atan2(lam[i].imag, lam[i].real) / (2 * math.pi)
        sgn[pl] = 1.0 if abs((ph % 1.0) - nu_cs) < 1e-6 else -1.0
        nu[pl] = (sgn[pl] * ph) % 1.0
    out = dict(nux=nu["x"], nuy=nu["y"])
    # действие Куранта–Снайдера: при нормировке v̄ᵀSv = −2i получается |ζ|² = J/2 (ε = 2J, как у elegant)
    terms = {("x", "x"): (0, (2, 1, 0, 0)), ("x", "y"): (0, (1, 0, 1, 1)),
             ("y", "x"): (2, (1, 1, 1, 0)), ("y", "y"): (2, (0, 0, 2, 1))}
    for (pl, act), (i, e) in terms.items():
        c = cda.coef(N[i], e) / lam[i]
        out[f"dnu{pl}/dJ{act}"] = sgn[pl] * float(c.imag) / (4 * math.pi)
        out[f"|re|dnu{pl}/dJ{act}"] = float(abs(c.real)) / (4 * math.pi)   # контроль: должен быть мал
    return out


def main():
    import os
    os.environ.setdefault("SS_SECTOR", "1")
    import ring_analysis as ra
    ap = argparse.ArgumentParser(description="хроматичность и уплотнение орбит по отображению высших порядков")
    ap.add_argument("--lattice", type=int, default=1)
    ap.add_argument("--lead", type=float, default=None)
    ap.add_argument("--mev", type=float, default=6000.0)
    ap.add_argument("--order", type=int, default=4)
    a = ap.parse_args()
    ring = ra.Ring(a.lattice, start_before_first_m=a.lead, design_mev=a.mev)
    rm = RingMap(ring, a.order)
    M = rm.one_turn()
    ch = rm.chromaticity(M)
    C, alph = rm.momentum_compaction(M, ch["orbit"])
    print(f"C = {C:.9f} м; αc = {alph[0]:.6e}, αc2 = {alph[1]:.6e}")
    for pl in ("x", "y"):
        print(f"ν{pl} (дробная) = {ch['nu' + pl]:.8f};  ξ1..ξ{a.order - 1} = "
              + ", ".join(f"{v:+.6g}" for v in ch["xi_" + pl][1:]))


if __name__ == "__main__":
    main()
