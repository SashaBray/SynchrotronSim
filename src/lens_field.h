// Поле линз-пучков: эллиптический гаусс (встречный пучок, электронная линза, замороженный пространственный заряд),
// круглые профили (однородный диск, полое кольцо — полая электронная линза) и нелинейная линза Данилова–Нагайцева.
// Без функции Фаддеевой: интеграл Бассетти–Эрскина по параметру считается адаптивно (Гаусс–Кронрод 7/15) — одна
// формула для любых σx, σy (круглый пучок — частный случай, без переключения формул по отношению σ).
#pragma once
#include <cmath>
#include <complex>
#include <vector>

namespace mc {

// Эллиптический гаусс ρ ∝ exp(−x²/2σx² − y²/2σy²), a = 2σx², b = 2σy²:
//   E_x ∝ x·I_x,  I_x = ∫₀^∞ e^{−x²/(a+q) − y²/(b+q)} / ((a+q)^{3/2} (b+q)^{1/2}) dq   (I_y — симметрично).
// Замена q = a(1/s² − 1), A(s) = a + (b − a)s² (> 0 при любых a, b > 0):
//   I_x = ∫₀¹ 2s·E / (√a·√A) ds,  I_y = ∫₀¹ 2s·√a·E / A^{3/2} ds,  E = exp(−s²·(x²/a + y²/A)).
// Круглый (a = b): I_x = I_y = (1 − e^{−r²/a})/r² — точно та же величина, считается замкнутой формулой.
// Удар линзы силы K: Δpx = −K·x·I_x, Δpy = −K·y·I_y (K > 0 — фокусирует; круглый: Δp_r = −K·(1 − e^{−r²/2σ²})/r).
struct GaussIxy {
    double Ix = 0.0, Iy = 0.0;
};

inline void gk15Gauss(double x2, double y2, double a, double b, double lo, double hi, double& kx, double& ky,
                      double& ex, double& ey) {
    static const double XGK[8] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                                  0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                                  0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                                  0.207784955007898467600689403773245, 0.0};
    static const double WGK[8] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                                  0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                                  0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                                  0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
    static const double WG[4] = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                                 0.381830050505118944950369775488975, 0.417959183673469387755102040816327};
    const double c = 0.5 * (lo + hi), h = 0.5 * (hi - lo), sa = std::sqrt(a), ba = b - a;
    auto f = [&](double s, double& fx, double& fy) {
        double s2 = s * s, A = a + ba * s2, E = std::exp(-s2 * (x2 / a + y2 / A)), sA = std::sqrt(A);
        fx = 2.0 * s * E / (sa * sA);
        fy = 2.0 * s * sa * E / (A * sA);
    };
    double kxs = 0, kys = 0, gxs = 0, gys = 0;
    for (int i = 0; i < 8; ++i) {
        double fx1, fy1, fx2 = 0, fy2 = 0;
        f(c - h * XGK[i], fx1, fy1);
        if (i < 7) f(c + h * XGK[i], fx2, fy2);
        double sx = fx1 + fx2, sy = fy1 + fy2;
        kxs += WGK[i] * sx; kys += WGK[i] * sy;
        if (i % 2 == 1) { gxs += WG[i / 2] * sx; gys += WG[i / 2] * sy; }
    }
    kx = kxs * h; ky = kys * h;
    ex = std::fabs(kx - gxs * h); ey = std::fabs(ky - gys * h);
}

inline GaussIxy gaussIxy(double x, double y, double sx, double sy) {
    GaussIxy out;
    const double a = 2.0 * sx * sx, b = 2.0 * sy * sy, x2 = x * x, y2 = y * y;
    if (a == b) {                                              // круглый — замкнутая формула (та же величина)
        double r2 = x2 + y2;
        out.Ix = out.Iy = (r2 == 0.0) ? 1.0 / a : -std::expm1(-r2 / a) / r2;
        return out;
    }
    // стартовые панели: подынтегральное сосредоточено при s ≲ 1/R, R² = x²/a + y²/b
    const double R = std::sqrt(x2 / a + y2 / b);
    std::vector<double> br{0.0};
    for (double cc : {0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0})
        if (R > 0.0 && cc / R < 1.0 && cc / R > br.back()) br.push_back(cc / R);
    br.push_back(1.0);
    struct Seg { double lo, hi, kx, ky, ex, ey; };
    std::vector<Seg> st;
    double tx = 0, ty = 0;
    for (size_t i = 0; i + 1 < br.size(); ++i) {
        Seg s{br[i], br[i + 1], 0, 0, 0, 0};
        gk15Gauss(x2, y2, a, b, s.lo, s.hi, s.kx, s.ky, s.ex, s.ey);
        tx += s.kx; ty += s.ky;
        st.push_back(s);
    }
    const double TOL = 1e-11;                                  // |K15 − G7| (ошибка K15 на порядки меньше; численная, не физика)
    double sumx = 0, sumy = 0;
    int guard = 0;
    while (!st.empty()) {
        Seg s = st.back(); st.pop_back();
        bool ok = (s.ex <= TOL * std::fabs(tx) + 1e-300 && s.ey <= TOL * std::fabs(ty) + 1e-300)
                  || ++guard > 4000 || s.hi - s.lo < 1e-15;
        if (ok) { sumx += s.kx; sumy += s.ky; continue; }
        double m = 0.5 * (s.lo + s.hi);
        Seg l{s.lo, m, 0, 0, 0, 0}, r{m, s.hi, 0, 0, 0, 0};
        gk15Gauss(x2, y2, a, b, l.lo, l.hi, l.kx, l.ky, l.ex, l.ey);
        gk15Gauss(x2, y2, a, b, r.lo, r.hi, r.kx, r.ky, r.ex, r.ey);
        st.push_back(l); st.push_back(r);
    }
    out.Ix = sumx; out.Iy = sumy;
    return out;
}

// То же с P1 = ∫2s³E/(a^{3/2}√A) ds и P3 = ∫2s³√a·E/A^{5/2} ds — для 6D встречного пучка (удар по энергии через
// ∂W/∂Σ: Gx = K(−I_x/2 + X²·P1 + I_x(0,0)/2)). Узлы, панели и критерий (по I_x, I_y) — ровно как gaussIxy, поэтому
// I_x, I_y совпадают с ним бит в бит (кроме круглого пучка: там gaussIxy берёт замкнутую формулу).
struct GaussIP {
    double Ix = 0.0, Iy = 0.0, P1 = 0.0, P3 = 0.0;
};

inline void gk15GaussP(double x2, double y2, double a, double b, double lo, double hi, double k[4], double& ex,
                       double& ey) {
    static const double XGK[8] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                                  0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                                  0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                                  0.207784955007898467600689403773245, 0.0};
    static const double WGK[8] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                                  0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                                  0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                                  0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
    static const double WG[4] = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                                 0.381830050505118944950369775488975, 0.417959183673469387755102040816327};
    const double c = 0.5 * (lo + hi), h = 0.5 * (hi - lo), sa = std::sqrt(a), ba = b - a;
    auto f = [&](double s, double& fx, double& fy, double& f1, double& f3) {
        double s2 = s * s, A = a + ba * s2, E = std::exp(-s2 * (x2 / a + y2 / A)), sA = std::sqrt(A);
        fx = 2.0 * s * E / (sa * sA);
        fy = 2.0 * s * sa * E / (A * sA);
        double s3E = 2.0 * s * s2 * E;
        f1 = s3E / (a * sa * sA);
        f3 = s3E * sa / (A * A * sA);
    };
    double kxs = 0, kys = 0, k1s = 0, k3s = 0, gxs = 0, gys = 0;
    for (int i = 0; i < 8; ++i) {
        double fx1, fy1, g1, g3, fx2 = 0, fy2 = 0, h1 = 0, h3 = 0;
        f(c - h * XGK[i], fx1, fy1, g1, g3);
        if (i < 7) f(c + h * XGK[i], fx2, fy2, h1, h3);
        double sx = fx1 + fx2, sy = fy1 + fy2;
        kxs += WGK[i] * sx; kys += WGK[i] * sy;
        k1s += WGK[i] * (g1 + h1); k3s += WGK[i] * (g3 + h3);
        if (i % 2 == 1) { gxs += WG[i / 2] * sx; gys += WG[i / 2] * sy; }
    }
    k[0] = kxs * h; k[1] = kys * h; k[2] = k1s * h; k[3] = k3s * h;
    ex = std::fabs(k[0] - gxs * h); ey = std::fabs(k[1] - gys * h);
}

inline GaussIP gaussIxyP(double x, double y, double sx, double sy) {
    GaussIP out;
    const double a = 2.0 * sx * sx, b = 2.0 * sy * sy, x2 = x * x, y2 = y * y;
    const double R = std::sqrt(x2 / a + y2 / b);
    std::vector<double> br{0.0};
    for (double cc : {0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0})
        if (R > 0.0 && cc / R < 1.0 && cc / R > br.back()) br.push_back(cc / R);
    br.push_back(1.0);
    struct Seg { double lo, hi, k[4], ex, ey; };
    std::vector<Seg> st;
    double tx = 0, ty = 0;
    for (size_t i = 0; i + 1 < br.size(); ++i) {
        Seg s{br[i], br[i + 1], {0, 0, 0, 0}, 0, 0};
        gk15GaussP(x2, y2, a, b, s.lo, s.hi, s.k, s.ex, s.ey);
        tx += s.k[0]; ty += s.k[1];
        st.push_back(s);
    }
    const double TOL = 1e-11;
    double sum[4] = {0, 0, 0, 0};
    int guard = 0;
    while (!st.empty()) {
        Seg s = st.back(); st.pop_back();
        bool ok = (s.ex <= TOL * std::fabs(tx) + 1e-300 && s.ey <= TOL * std::fabs(ty) + 1e-300)
                  || ++guard > 4000 || s.hi - s.lo < 1e-15;
        if (ok) { for (int q = 0; q < 4; ++q) sum[q] += s.k[q]; continue; }
        double m = 0.5 * (s.lo + s.hi);
        Seg l{s.lo, m, {0, 0, 0, 0}, 0, 0}, r{m, s.hi, {0, 0, 0, 0}, 0, 0};
        gk15GaussP(x2, y2, a, b, l.lo, l.hi, l.k, l.ex, l.ey);
        gk15GaussP(x2, y2, a, b, r.lo, r.hi, r.k, r.ex, r.ey);
        st.push_back(l); st.push_back(r);
    }
    out.Ix = sum[0]; out.Iy = sum[1]; out.P1 = sum[2]; out.P3 = sum[3];
    return out;
}

// sin и cos угла |x| ≤ π/2 рядом Тейлора (Горнер до x²⁸) — только +, ×: на SSE округляется по IEEE одинаково в
// любом процессе. std::sin/cos/tan у mingw-w64 считают на x87, и последний бит зависит от точности x87 хозяина
// (exe — 64 бита, Python — 53): сервер и расширение расходились бы (как pow у ISR, matrix_core.h).
inline void sinCosSeries(double x, double& s, double& c) {
    const double x2 = x * x;
    double ts = 1.0, tc = 1.0;
    for (int k = 14; k >= 1; --k) {                      // sin: x·Σ(−x²)ᵏ/(2k+1)!, cos: Σ(−x²)ᵏ/(2k)!
        ts = 1.0 - x2 / ((2.0 * k) * (2.0 * k + 1.0)) * ts;
        tc = 1.0 - x2 / ((2.0 * k - 1.0) * (2.0 * k)) * tc;
    }
    s = x * ts; c = tc;
}

// exp без x87: x = k·ln2 + r, |r| ≤ ln2/2, e^r рядом Тейлора (Горнер до r¹⁸), 2^k — ldexp (точно). exp у mingw-w64
// тоже зависит от точности x87 процесса-хозяина (редко, в последнем бите) — для срезов это видно в центрах.
inline double expDet(double x) {
    const double LN2_HI = 6.93147180369123816490e-01, LN2_LO = 1.90821492927058770002e-10;
    const double kf = std::nearbyint(x * 1.44269504088896338700);
    const double r = (x - kf * LN2_HI) - kf * LN2_LO;
    double t = 1.0;
    for (int j = 18; j >= 1; --j) t = 1.0 + r * t / j;
    return std::ldexp(t, (int)kf);
}

// Φ(x) стандартного нормального только сложениями, умножениями, делениями и expDet — одинаково в сервере и расширении
// (erfc/log у mingw-w64 — x87, последний бит зависит от процесса-хозяина): Φ = ½ ± φ(x)·Σ |x|^{2k+1}/(2k+1)!!.
// Для |x| ≤ 6 ряд сходится за ≲ 150 членов; абсолютная ошибка ~10⁻¹⁷ (в хвосте — вычитание из ½, это ~10⁻¹⁵ по x).
inline double normCdfSeries(double x) {
    const double ax = std::fabs(x), x2 = ax * ax;
    const double pdf = expDet(-0.5 * x2) * 0.39894228040143267794;
    double term = ax, sum = ax;
    for (int k = 1; k < 400; ++k) {
        term *= x2 / (2.0 * k + 1.0);
        sum += term;
        if (term < 1e-18 * sum) break;
    }
    return x >= 0.0 ? 0.5 + pdf * sum : 0.5 - pdf * sum;
}

// Квантиль: Ньютон от нуля по Φ (монотонно сходится — Φ выпукла слева, вогнута справа) до неподвижной точки.
inline double normInv(double p) {
    double x = 0.0;
    for (int it = 0; it < 200; ++it) {
        const double pdf = expDet(-0.5 * x * x) * 0.39894228040143267794;
        const double dx = (normCdfSeries(x) - p) / pdf;
        x -= dx;
        if (std::fabs(dx) <= 1e-16 * (1.0 + std::fabs(x))) break;
    }
    return x;
}

// Центры тяжести n равнозарядных срезов стандартного гаусса (в σ), голова (больший z) первой:
// между квантилями u_{k−1}, u_k центр = n·(φ(u_{k−1}) − φ(u_k)), φ — плотность.
inline std::vector<double> gaussSlices(int n) {
    std::vector<double> z(n, 0.0);
    if (n <= 1) return z;
    const double r2pi = 1.0 / std::sqrt(2.0 * 3.14159265358979323846);
    double prev = 0.0;
    for (int k = 1; k <= n; ++k) {
        double pdf = 0.0;
        if (k < n) { double u = normInv((double)k / n); pdf = r2pi * expDet(-0.5 * u * u); }
        z[n - k] = n * (prev - pdf);                       // хвост (k = 1) — в конец
        prev = pdf;
    }
    return z;
}

// Доля тока круглого профиля внутри радиуса r, делённая на r² (удар Δp = −K·(x, y)·f(r)/r²):
//   prof 1 — однородный диск радиуса r2; prof 2 — полое кольцо r1 ≤ r ≤ r2 (однородное).
inline double roundFracOverR2(double r2, int prof, double R1, double R2) {
    if (prof == 1) return (r2 <= R2 * R2) ? 1.0 / (R2 * R2) : 1.0 / r2;
    const double a1 = R1 * R1, a2 = R2 * R2;
    if (r2 <= a1) return 0.0;
    if (r2 <= a2) return (r2 - a1) / ((a2 - a1) * r2);
    return 1.0 / r2;
}

// Нелинейная линза Данилова–Нагайцева (MAD-X NLLENS: knll, cnll), потенциал U = Re[ζ/√(1−ζ²)·arcsin ζ], ζ = (x+iy)/c:
// f′(ζ) = (arcsin ζ + ζ√(1−ζ²)) / (1−ζ²)^{3/2};  ∂U/∂x̃ = Re f′, ∂U/∂ỹ = −Im f′. На разрезе (y = 0, |x| > c) поле
// по y меняет знак — там берётся среднее двух сторон (0), как у MAD-X.
inline void dnGrad(double x, double y, double c, double& ux, double& uy) {
    const std::complex<double> z(x / c, y / c);
    // −(z² − 1), а не 1 − z²: знак нуля мнимой части у «double − complex» зависит от реализации библиотеки (libstdc++
    // даёт −0, по букве стандарта +0) — на разрезе (y = 0, x > c) от него зависит ветвь корня. Так — предел y → ±0
    // при любой библиотеке; под libstdc++ значение бит в бит прежнее.
    const std::complex<double> S = std::sqrt(-(z * z - 1.0));
    const std::complex<double> fp = (std::asin(z) + z * S) / (S * S * S);
    ux = fp.real();
    uy = (y == 0.0) ? 0.0 : -fp.imag();
}

} // namespace mc
