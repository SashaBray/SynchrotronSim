"""Поле линз-пучков — Python-двойник src/lens_field.h (эталон для аналитики: ring_matrix, ring_map).

Эллиптический гаусс (встречный пучок, электронная линза, замороженный пространственный заряд), круглые профили
(однородный диск, полое кольцо) и нелинейная линза Данилова–Нагайцева (MAD-X NLLENS).

Удар линзы силы K (м; K > 0 фокусирует): Δpx = −K·g(τ)·X·I_x(X, Y), Δpy = −K·g(τ)·Y·I_y, X = x − x0, Y = y − y0,
  I_x = ∫₀¹ 2s·E/(√a·√A) ds,  I_y = ∫₀¹ 2s·√a·E/A^{3/2} ds,  a = 2σx², b = 2σy², A = a + (b − a)s²,
  E = exp(−s²(X²/a + Y²/A))  (подстановка q = a(1/s² − 1) в интеграл Бассетти–Эрскина; ≡ формуле с функцией
  Фаддеевой до 1e-15, но без переключения формул по σx/σy). g(τ) = exp(−(τ − z0)²/2σz²) при σz > 0, иначе 1.
НЛ-линза: Δpx = −(k/c)·Re f′(ζ), Δpy = +(k/c)·Im f′(ζ), ζ = (x + iy)/c, f′ = (arcsin ζ + ζ√(1−ζ²))/(1−ζ²)^{3/2}
(сверено трекингом MAD-X: совпадение до 1e-15)."""
import cmath
import math

import numpy as np

_XGK = np.array([0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                 0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                 0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                 0.207784955007898467600689403773245, 0.0])
_WGK = np.array([0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                 0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                 0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                 0.204432940075298892414161999234649, 0.209482141084727828012999174891714])
_WG = np.array([0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                0.381830050505118944950369775488975, 0.417959183673469387755102040816327])
# 15 узлов на [−1, 1] и веса Кронрода / Гаусса (Гаусс — нечётные узлы XGK)
NODES = np.concatenate([-_XGK[:7], [0.0], _XGK[:7][::-1]])
WK = np.concatenate([_WGK[:7], [_WGK[7]], _WGK[:7][::-1]])
WG = np.zeros(15)
for _i in range(7):
    if _i % 2 == 1:
        WG[_i] = WG[14 - _i] = _WG[_i // 2]
WG[7] = _WG[3]
TOL = 1e-11                     # |K15 − G7| относительно интеграла — как ядро (численная точность, не физика)


def _integrands(s, X2, Y2, a, b):
    """(I_x, I_y, P1, P2, P3)-подынтегральные в узлах s: P — для производных (якобиан удара)."""
    A = a + (b - a) * s * s
    E = np.exp(-s * s * (X2 / a + Y2 / A))
    sa, sA = math.sqrt(a), np.sqrt(A)
    fx = 2 * s * E / (sa * sA)
    fy = 2 * s * sa * E / (A * sA)
    s3E = 2 * s ** 3 * E
    return np.stack([fx, fy, s3E / (a * sa * sA), s3E / (sa * A * sA), s3E * sa / (A * A * sA)])


def panels(X, Y, sx, sy):
    """Панели [lo, hi] адаптивного Гаусса–Кронрода — ровно как gaussIxy ядра (стартовые точки c/R)."""
    a, b = 2 * sx * sx, 2 * sy * sy
    X2, Y2 = X * X, Y * Y
    R = math.sqrt(X2 / a + Y2 / b)
    br = [0.0]
    for c in (0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0):
        if R > 0 and c / R < 1.0 and c / R > br[-1]:
            br.append(c / R)
    br.append(1.0)

    def gk(lo, hi):
        c, h = 0.5 * (lo + hi), 0.5 * (hi - lo)
        f = _integrands(c + h * NODES, X2, Y2, a, b)
        k, g = f @ WK * h, f @ WG * h
        return k, np.abs(k[:2] - g[:2])

    segs = [(lo, hi, *gk(lo, hi)) for lo, hi in zip(br[:-1], br[1:])]
    tot = np.abs(sum(s[2][:2] for s in segs))
    out, guard = [], 0
    while segs:
        lo, hi, k, e = segs.pop()
        if (np.all(e <= TOL * tot + 1e-300)) or guard > 4000 or hi - lo < 1e-15:
            out.append((lo, hi, k))
            continue
        guard += 1
        m = 0.5 * (lo + hi)
        segs += [(lo, m, *gk(lo, m)), (m, hi, *gk(m, hi))]
    return out


def gauss_integrals(X, Y, sx, sy):
    """(I_x, I_y, P1, P2, P3): удар Fx = X·I_x, Fy = Y·I_y; ∂Fx/∂X = I_x − 2X²·P1, ∂Fx/∂Y = ∂Fy/∂X = −2XY·P2,
    ∂Fy/∂Y = I_y − 2Y²·P3."""
    return sum(k for _, _, k in panels(X, Y, sx, sy))


def round_frac_over_r2(r2, prof, R1, R2):
    """Доля тока круглого профиля внутри r, делённая на r²: 1 — диск радиуса R2, 2 — кольцо R1…R2."""
    if prof == 1:
        return 1.0 / (R2 * R2) if r2 <= R2 * R2 else 1.0 / r2
    a1, a2 = R1 * R1, R2 * R2
    if r2 <= a1:
        return 0.0
    if r2 <= a2:
        return (r2 - a1) / ((a2 - a1) * r2)
    return 1.0 / r2


def round_frac_over_r2_du(r2, prof, R1, R2):
    """Производная round_frac_over_r2 по r² (кусочно; на границах — значение внешней стороны)."""
    if prof == 1:
        return 0.0 if r2 <= R2 * R2 else -1.0 / (r2 * r2)
    a1, a2 = R1 * R1, R2 * R2
    if r2 <= a1:
        return 0.0
    if r2 <= a2:
        return a1 / ((a2 - a1) * r2 * r2)
    return -1.0 / (r2 * r2)


def dn_fprime(z):
    """f′(ζ) = (arcsin ζ + ζ√(1−ζ²))/(1−ζ²)^{3/2} — производная потенциала Данилова–Нагайцева."""
    # −(z² − 1), а не 1 − z²: до Python 3.14 «вещественное − комплексное» теряет знак нуля мнимой части, и на
    # разрезе (y = 0, x > c) корень брался с другой ветви, чем arcsin (Re f′ неверен); так — предел y → ±0
    S = cmath.sqrt(-(z * z - 1))
    return (cmath.asin(z) + z * S) / (S * S * S)


def lens_params(pr):
    """Параметры линзы из словаря параметров элемента (ключи ядра)."""
    g = lambda k, d=0.0: float(pr.get(k, d))
    return dict(K=g("lens_K"), sx=g("lens_sx"), sy=g("lens_sy"), x0=g("lens_x0"), y0=g("lens_y0"),
                prof=int(g("lens_prof")), r1=g("lens_r1"), r2=g("lens_r2"), sz=g("lens_sz"), z0=g("lens_z0"),
                nk=g("nl_k"), nc=g("nl_c"))


def kick(p, x, y, t=0.0):
    """(Δpx, Δpy) удара линзы — Element::lensKick (доля 1); t — запаздывание по пути от опорной частицы (у ядра
    t − lens_s − путь внутри элемента)."""
    dpx = dpy = 0.0
    if p["K"]:
        g = math.exp(-0.5 * ((t - p["z0"]) / p["sz"]) ** 2) if p["sz"] > 0 else 1.0
        X, Y = x - p["x0"], y - p["y0"]
        if p["prof"] == 0:
            Ix, Iy = gauss_integrals(X, Y, p["sx"], p["sy"])[:2]
        else:
            Ix = Iy = round_frac_over_r2(X * X + Y * Y, p["prof"], p["r1"], p["r2"])
        dpx -= p["K"] * g * X * Ix
        dpy -= p["K"] * g * Y * Iy
    if p["nk"]:
        fp = dn_fprime(complex(x, y) / p["nc"])
        dpx -= p["nk"] / p["nc"] * fp.real
        dpy += p["nk"] / p["nc"] * (fp.imag if y != 0.0 else 0.0)
    return dpx, dpy


def kick_jacobian(p, x, y, t=0.0):
    """Якобиан (Δpx, Δpy) по (x, y, τ): 2×3 (профили диск/кольцо — кусочно, аналитически)."""
    J = np.zeros((2, 3))
    if p["K"]:
        g, dg = 1.0, 0.0
        if p["sz"] > 0:
            u = (t - p["z0"]) / p["sz"]
            g = math.exp(-0.5 * u * u); dg = -u / p["sz"] * g
        X, Y = x - p["x0"], y - p["y0"]
        if p["prof"] == 0:
            Ix, Iy, P1, P2, P3 = gauss_integrals(X, Y, p["sx"], p["sy"])
            jx = [Ix - 2 * X * X * P1, -2 * X * Y * P2]
            jy = [-2 * X * Y * P2, Iy - 2 * Y * Y * P3]
        else:
            u = X * X + Y * Y
            Ix = Iy = f = round_frac_over_r2(u, p["prof"], p["r1"], p["r2"])
            fu = round_frac_over_r2_du(u, p["prof"], p["r1"], p["r2"])
            jx = [f + 2 * X * X * fu, 2 * X * Y * fu]
            jy = [2 * X * Y * fu, f + 2 * Y * Y * fu]
        K = p["K"]
        J[0, :2] -= K * g * np.array(jx); J[1, :2] -= K * g * np.array(jy)
        J[0, 2] -= K * dg * X * Ix; J[1, 2] -= K * dg * Y * Iy
    if p["nk"]:
        z = complex(x, y) / p["nc"]
        S = cmath.sqrt(-(z * z - 1))                           # ветвь — как dn_fprime
        A = cmath.asin(z)
        fpp = 2 / (S * S) + 3 * z * (A + z * S) / S ** 5       # f″(ζ)
        c = p["nk"] / p["nc"] ** 2
        J[0, 0] -= c * fpp.real; J[0, 1] += c * fpp.imag
        J[1, 0] += c * fpp.imag; J[1, 1] += c * fpp.real
    return J


# ---- 6D встречный пучок (Хирата; Element::bb6Kick)
BB6_KEYS = ("bb6_K", "bb6_sx", "bb6_sy", "bb6_sz", "bb6_n", "bb6_phi", "bb6_bx", "bb6_by", "bb6_ax", "bb6_ay",
            "bb6_x0", "bb6_y0")


def bb6_params(pr):
    g = lambda k, d=0.0: float(pr.get(k, d))
    return dict(K=g("bb6_K"), sx=g("bb6_sx"), sy=g("bb6_sy"), sz=g("bb6_sz"), n=int(g("bb6_n", 1.0)),
                phi=g("bb6_phi"), bx=g("bb6_bx"), by=g("bb6_by"), ax=g("bb6_ax"), ay=g("bb6_ay"), x0=g("bb6_x0"),
                y0=g("bb6_y0"))


def gauss_slices(n):
    """Центры тяжести n равнозарядных срезов стандартного гаусса, голова (больший z) первой."""
    from statistics import NormalDist
    if n <= 1:
        return [0.0]
    nd = NormalDist()
    pdf = [0.0] + [math.exp(-0.5 * nd.inv_cdf(k / n) ** 2) / math.sqrt(2 * math.pi) for k in range(1, n)] + [0.0]
    z = [n * (pdf[k - 1] - pdf[k]) for k in range(1, n + 1)]
    return z[::-1]


def boost(v, phi):
    """Буст Хираты (x, px, y, py, z, δ) → рамка лобовой встречи; z = s − ct. Конформно-симплектичен (×1/cos φ)."""
    x, px, y, py, z, d = v
    c, s, t = math.cos(phi), math.sin(phi), math.tan(phi)
    h = (1 + d) - math.sqrt((1 + d) ** 2 - px * px - py * py)
    pxs, pys, ds = (px - h * t) / c, py / c, d - px * t + h * t * t
    ps = math.sqrt((1 + ds) ** 2 - pxs * pxs - pys * pys)
    hx, hy, hz = pxs / ps, pys / ps, 1 - (1 + ds) / ps
    return [t * z + (1 + hx * s) * x, pxs, y + hy * s * x, pys, z / c + hz * s * x, ds]


def boost_inv(v, phi):
    xs, pxs, ys, pys, zs, ds = v
    c, s, t = math.cos(phi), math.sin(phi), math.tan(phi)
    ps = math.sqrt((1 + ds) ** 2 - pxs * pxs - pys * pys)
    hx, hy, hz = pxs / ps, pys / ps, 1 - (1 + ds) / ps
    hs = (1 + ds) - ps
    x = (xs - s * zs) / (1 + hx * s - hz * s * s)
    z = c * (zs - hz * s * x)
    y = ys - hy * s * x
    h = hs * c * c
    px = pxs * c + h * t
    d = ds + px * t - h * t * t
    return [x, px, y, pys * c, z, d]


def bb6_map(p, v):
    """Синхро-бета карта Хираты: v = (x, px, y, py, z, δ), z = s − ct → новое состояние."""
    c, t = math.cos(p["phi"]), math.tan(p["phi"])
    xs, pxs, ys, pys, zs, ds = boost(v, p["phi"])
    Ki = p["K"] / p["n"]
    for u in gauss_slices(p["n"]):
        zl = p["sz"] * u
        zi, xi, yi = zl / c, zl * t + p["x0"], p["y0"]
        S = 0.5 * (zs - zi); Sc = S / c
        S11, d11, S33, d33 = p["sx"] ** 2, 0.0, p["sy"] ** 2, 0.0
        if p["bx"] > 0:
            g = (1 + p["ax"] ** 2) / p["bx"]
            S11 = p["sx"] ** 2 * (1 - 2 * p["ax"] / p["bx"] * Sc + g / p["bx"] * Sc * Sc)
            d11 = p["sx"] ** 2 * (-2 * p["ax"] / p["bx"] + 2 * g / p["bx"] * Sc) / c
        if p["by"] > 0:
            g = (1 + p["ay"] ** 2) / p["by"]
            S33 = p["sy"] ** 2 * (1 - 2 * p["ay"] / p["by"] * Sc + g / p["by"] * Sc * Sc)
            d33 = p["sy"] ** 2 * (-2 * p["ay"] / p["by"] + 2 * g / p["by"] * Sc) / c
        X, Y = xs + S * pxs - xi, ys + S * pys - yi
        Ix, Iy, P1, _, P3 = gauss_integrals(X, Y, math.sqrt(S11), math.sqrt(S33))
        sa, sb = math.sqrt(2 * S11), math.sqrt(2 * S33)
        Fx, Fy = -(Ki * X * Ix), -(Ki * Y * Iy)
        Gx = Ki * (-0.5 * Ix + X * X * P1 + 0.5 * 2 / (sa * (sa + sb)))
        Gy = Ki * (-0.5 * Iy + Y * Y * P3 + 0.5 * 2 / (sb * (sa + sb)))
        ds += 0.5 * (Gx * d11 + Gy * d33) + 0.5 * (Fx * (pxs + 0.5 * Fx) + Fy * (pys + 0.5 * Fy))
        xs -= S * Fx; pxs += Fx; ys -= S * Fy; pys += Fy
    return boost_inv([xs, pxs, ys, pys, zs, ds], p["phi"])


# ---- электростатический сепаратор (Element::body_esep)
MC2_MEV = 0.51099895069


def esep_track(z, Ex, Ey, L, design_mev, ops=None, mass_mev=MC2_MEV, charge=-1.0):
    """Состояние z = (x, px, y, py, t, δ) через сепаратор длины L с полем (Ex, Ey) МВ/м (рамка элемента) — точное
    решение Element::body_esep. ops — арифметика рядов (ring_map: mul, sqrt, inv, sinh, cosh, const); None — float.
    mass_mev, charge — частица (по умолчанию электрон −1, арифметика прежняя): κ⃗ = q·E⃗/p0c, m̂ = mc²/p0c."""
    if charge == -1.0:
        kx, ky = -Ex / design_mev, -Ey / design_mev
    else:                                                   # как ядро: q·E/p0c
        kx, ky = charge * Ex / design_mev, charge * Ey / design_mev
    kap = math.hypot(kx, ky)
    ux, uy, m = kx / kap, ky / kap, mass_mev / design_mev
    x, px, y, py, t, d = z
    if ops is None:
        mul, sqrt, inv, sinh, cosh, c = (lambda a, b: a * b), math.sqrt, (lambda a: 1.0 / a), math.sinh, math.cosh, \
            (lambda v: v)
    else:
        mul, sqrt, inv, sinh, cosh, c = ops.mul, ops.sqrt, ops.inv, ops.sinh, ops.cosh, ops.const
    P = c(1.0) + d
    etot = sqrt(mul(P, P) + c(m * m))
    e0 = etot + kx * x + ky * y
    ps = sqrt(mul(e0, e0) - c(m * m) - mul(px, px) - mul(py, py))
    ips = inv(ps)
    a0, b = ux * px + uy * py, -uy * px + ux * py
    D = (kap * L) * ips
    cD, sD, cH, sH = cosh(D), sinh(D), cosh(0.5 * D), sinh(0.5 * D)
    a1, e1 = mul(a0, cD) + mul(e0, sD), mul(e0, cD) + mul(a0, sD)
    cdt = (2.0 / kap) * mul(mul(e0, cH) + mul(a0, sH), sH)
    dpar = mul(mul(cdt, a1 + a0), inv(e1 + e0))
    dperp = L * mul(b, ips)
    da = a1 - a0
    return [x + ux * dpar - uy * dperp, px + ux * da, y + uy * dpar + ux * dperp, py + uy * da,
            t + mul(mul(P, inv(etot)), cdt), d]


# ---- ряды (ring_map): комплексный ряд f′(ζ0 + w) до порядка n
def _ser_mul(a, b, n):
    return np.convolve(a, b)[:n + 1]


def _ser_sqrt(u, n):
    s = np.zeros(n + 1, complex)
    s[0] = cmath.sqrt(u[0])
    for k in range(1, n + 1):
        s[k] = (u[k] - np.dot(s[1:k], s[k - 1:0:-1])) / (2 * s[0])
    return s


def _ser_inv(u, n):
    r = np.zeros(n + 1, complex)
    r[0] = 1 / u[0]
    for k in range(1, n + 1):
        r[k] = -np.dot(u[1:k + 1], r[k - 1::-1]) / u[0]
    return r


def dn_fprime_series(z0, n):
    """Коэффициенты c_k: f′(z0 + w) = Σ c_k w^k, k ≤ n (w — в единицах c)."""
    u = np.zeros(n + 2, complex)
    u[0], u[1] = -(z0 * z0 - 1), -2 * z0                   # ветвь корня — как dn_fprime
    if n + 1 >= 2:
        u[2] = -1.0
    S = _ser_sqrt(u, n + 1)
    iS = _ser_inv(S, n + 1)
    A = np.zeros(n + 2, complex)
    A[0] = cmath.asin(z0)
    A[1:] = iS[:n + 1] / np.arange(1, n + 2)
    zw = np.zeros(n + 2, complex); zw[0], zw[1] = z0, 1.0
    N = A + _ser_mul(zw, S, n + 1)
    D = _ser_mul(_ser_mul(S, S, n + 1), S, n + 1)
    return _ser_mul(N, _ser_inv(D, n + 1), n + 1)[:n + 1]
