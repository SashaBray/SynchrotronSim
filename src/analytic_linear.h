// analytic_linear.h — ЛИНЕЙНАЯ АНАЛИТИКА на C++: порт ring_matrix.py (Python — ЭТАЛОН, как matrix_tracker для ядра).
//
// Матрицы элементов (C, R) по полям Element ядра — те же поля, что отдаёт DESCRIBE и берёт ring_matrix.element_matrix
// (секторный режим: изгиб — край·тело·край, прямой мультиполь — толстая линза, связанные тела — точная экспонента
// аффинного потока), стыки рамок (ring_matrix.junction_matrix), матрицы на выходе каждого элемента и оборот
// (кольцо — замыкание на плоскость; линия — до финиша), функции Твисса по матрицам (ra.twiss_from_matrices /
// ra.twiss_from_initial / ra.twiss0_periodic), замкнутая орбита по C, хроматизм первого порядка и интегралы
// излучения (ring_matrix.radiation_integrals целиком: частица, β0, Js с 1/γ², Qs/φs по η).
//
// Аналитика ТОЧНАЯ (предел nsl → ∞): срезы, излучение и ВЧ ядра на неё не влияют, возмущения (кики, DK…, FSE,
// рассогласования, энергия, частица) — входят через текущие поля узлов. Где Python-эталон не поддерживает элемент
// (линзы-пучки, 6D встречный, сепаратор — у эталона это разности по своим моделям полей), функции возвращают
// статус «не поддержано», и Python-обёртка считает эталоном (ring_matrix: engine="py").
//
// Детерминизм: только +, −, ×, ÷, sqrt и sin/cos/tan/cosh/sinh/atan2 (как у эталона); общая функция для сервера
// (команда ANALYTIC) и модуля (Ring.analytic) ⇒ ext ≡ pipe бит в бит.
#pragma once
#include "matrix_ring.h"
#include <array>
#include <vector>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>

namespace mc {
namespace an {

typedef std::array<double, 36> M6;
typedef std::array<double, 6> V6;
struct Aff { V6 C; M6 R; };                                    // z → C + R·z (5-я координата — абсолютный путь)

constexpr double PI = 3.14159265358979323846;
constexpr double C_LIGHT_ = 299792458.0;
constexpr double C_GAMMA = 8.846273435551005e-5;               // ring_matrix.C_GAMMA, м/ГэВ³
constexpr double C_Q = 3.8319402812e-13;                       // ring_matrix.C_Q, м

// ---------------------------------------------------------------- элементарные функции без x87
// sin/cos/atan2/exp у mingw-w64 местами считаются на x87, и последний бит зависит от режима точности процесса-хозяина
// (сервер ≠ модуль в Python) — см. matrix_core.h (pow_1p5) и lens_field.h (sinCosSeries, expDet). Здесь — только
// сложения, умножения, деления и sqrt: одинаково в сервере и модуле (ext ≡ pipe), к libm эталона — ~1 ULP.
// Коэффициенты рядов — таблицами обратных величин (деления в рядах были основной ценой узлов Гаусса).
constexpr double INV_S[12] = { 0, 1.0 / 6, 1.0 / 20, 1.0 / 42, 1.0 / 72, 1.0 / 110, 1.0 / 156, 1.0 / 210, 1.0 / 272,
                               1.0 / 342, 1.0 / 420, 1.0 / 506 };                       // 1/(2k(2k+1))
constexpr double INV_C[12] = { 0, 1.0 / 2, 1.0 / 12, 1.0 / 30, 1.0 / 56, 1.0 / 90, 1.0 / 132, 1.0 / 182, 1.0 / 240,
                               1.0 / 306, 1.0 / 380, 1.0 / 462 };                       // 1/((2k−1)2k)
constexpr double INV_ODD[14] = { 1.0, -1.0 / 3, 1.0 / 5, -1.0 / 7, 1.0 / 9, -1.0 / 11, 1.0 / 13, -1.0 / 15, 1.0 / 17,
                                 -1.0 / 19, 1.0 / 21, -1.0 / 23, 1.0 / 25, -1.0 / 27 };   // (−1)ᵏ/(2k+1)
constexpr double INV_N[19] = { 0, 1.0, 1.0 / 2, 1.0 / 3, 1.0 / 4, 1.0 / 5, 1.0 / 6, 1.0 / 7, 1.0 / 8, 1.0 / 9, 1.0 / 10,
                               1.0 / 11, 1.0 / 12, 1.0 / 13, 1.0 / 14, 1.0 / 15, 1.0 / 16, 1.0 / 17, 1.0 / 18 };
// Округление к ближайшему (|v| < 2⁵¹) приёмом 1,5·2⁵² — сложения SSE2 (nearbyint у mingw медленный, ~100 нс).
inline double roundNear(double v) { const double M = 6755399441055744.0; volatile double t = v + M; return t - M; }
// 2^k сборкой порядка числа (ldexp у mingw медленный); вне нормального диапазона — ldexp.
inline double pow2i(int k) {
    if (k < -1022 || k > 1023) return std::ldexp(1.0, k);
    uint64_t b = (uint64_t)(k + 1023) << 52; double d; std::memcpy(&d, &b, 8); return d;
}
// e^x: x = k·ln2 + r, |r| ≤ ln2/2, Тейлор до r¹⁸ (как lens_field.h expDet, но умножениями).
inline double expFast(double x) {
    const double LN2_HI = 6.93147180369123816490e-01, LN2_LO = 1.90821492927058770002e-10;
    const double kf = roundNear(x * 1.44269504088896338700);
    const double r = (x - kf * LN2_HI) - kf * LN2_LO;
    double t = 1.0;
    for (int j = 18; j >= 1; --j) t = 1.0 + r * t * INV_N[j];
    return t * pow2i((int)kf);
}
inline void sinCosDet(double x, double& s, double& c) {
    const double PIO2_HI = 1.57079632673412561417e+00, PIO2_LO = 6.07710050650619224932e-11;
    const double kf = roundNear(x * 0.63661977236758134308);
    const double r = (x - kf * PIO2_HI) - kf * PIO2_LO;      // |r| ≤ π/4 (+ доли ULP)
    const double r2 = r * r;
    double ts = 1.0, tc = 1.0;
    for (int k = 11; k >= 1; --k) {                          // r⁴⁴/44! ≪ 1e-17 при |r| ≤ π/4
        ts = 1.0 - r2 * INV_S[k] * ts;                       // 1/(2k(2k+1)), 1/((2k−1)2k) — таблицы (без делений)
        tc = 1.0 - r2 * INV_C[k] * tc;
    }
    const double sr = r * ts, cr = tc;
    switch (((long long)kf) & 3) {
        case 0: s = sr; c = cr; break;
        case 1: s = cr; c = -sr; break;
        case 2: s = -sr; c = -cr; break;
        default: s = -cr; c = sr; break;
    }
}
inline double cosDet(double x) { double s, c; sinCosDet(x, s, c); return c; }
inline double sinDet(double x) { double s, c; sinCosDet(x, s, c); return s; }
inline double tanDet(double x) { double s, c; sinCosDet(x, s, c); return s / c; }
inline void coshSinhDet(double x, double& ch, double& sh) {
    const double e = expFast(x), ei = 1.0 / e;
    ch = 0.5 * (e + ei);
    if (std::fabs(x) < 0.5) {                                // малый x: ряд (без вычитания близких)
        const double x2 = x * x; double t = 1.0;
        for (int k = 10; k >= 1; --k) t = 1.0 + x2 * INV_S[k] * t;
        sh = x * t;
    } else sh = 0.5 * (e - ei);
}
// atan(z), 0 ≤ z ≤ 1: два удвоения угла назад (z → z/(1 + √(1+z²))), затем ряд при z ≤ tg(π/16).
inline double atanUnit(double z) {
    for (int i = 0; i < 2; ++i) z = z / (1.0 + std::sqrt(1.0 + z * z));
    const double z2 = z * z; double t = 0.0;
    for (int k = 13; k >= 1; --k) t = INV_ODD[k] + z2 * t;   // Σ (−1)ᵏ z²ᵏ/(2k+1)
    return 4.0 * z * (1.0 + z2 * t);
}
inline double atan2Det(double y, double x) {
    const double ax = std::fabs(x), ay = std::fabs(y);
    if (ax == 0.0 && ay == 0.0) return (std::signbit(x) ? 3.14159265358979323846 : 0.0) * (std::signbit(y) ? -1.0 : 1.0);
    double a = (ay <= ax) ? atanUnit(ay / ax) : 1.57079632679489661923 - atanUnit(ax / ay);
    if (std::signbit(x)) a = 3.14159265358979323846 - a;
    return std::signbit(y) ? -a : a;
}
inline double asinDet(double x) { return atan2Det(x, std::sqrt((1.0 - x) * (1.0 + x))); }

// ---------------------------------------------------------------- алгебра 6×6
inline M6 eye6() { M6 r{}; for (int i = 0; i < 6; ++i) r[i * 7] = 1.0; return r; }
inline V6 zero6() { V6 v{}; return v; }
// Произведения пропускают нулевые элементы левого множителя: матрицы элементов разрежены, а сумма тех же ненулевых
// слагаемых в том же порядке k — та же (0·x не меняет сумму), т. е. результат как у плотного, в разы быстрее.
inline M6 mul(const M6& A, const M6& B) {
    M6 r{};
    for (int i = 0; i < 6; ++i)
        for (int k = 0; k < 6; ++k) {
            const double a = A[i * 6 + k];
            if (a == 0.0) continue;
            for (int j = 0; j < 6; ++j) r[i * 6 + j] += a * B[k * 6 + j];
        }
    return r;
}
// Только строки 0…3 произведения (x, px, y, py): строкам узлов Гаусса нужны лишь они (Твисс и дисперсия), строки 4, 5
// нулевые; оборот (последняя строка стека) — всегда полной mul.
inline M6 mul4(const M6& A, const M6& B) {
    M6 r{};
    for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 6; ++k) {
            const double a = A[i * 6 + k];
            if (a == 0.0) continue;
            for (int j = 0; j < 6; ++j) r[i * 6 + j] += a * B[k * 6 + j];
        }
    return r;
}
inline V6 mulv(const M6& A, const V6& v) {
    V6 r;
    for (int i = 0; i < 6; ++i) {
        double s = 0.0;
        for (int k = 0; k < 6; ++k) { const double a = A[i * 6 + k]; if (a != 0.0) s += a * v[k]; }
        r[i] = s;
    }
    return r;
}
// Решение 4×4 (A·X = B, 4 столбца правой части) на стеке — Гаусс с выбором ведущего; false — вырождена.
inline bool solve4(double A[16], double B[16]) {
    for (int c = 0; c < 4; ++c) {
        int p = c; double best = std::fabs(A[c * 4 + c]);
        for (int r = c + 1; r < 4; ++r) if (std::fabs(A[r * 4 + c]) > best) { best = std::fabs(A[r * 4 + c]); p = r; }
        if (!(best > 0.0)) return false;
        if (p != c) for (int k = 0; k < 4; ++k) { std::swap(A[c * 4 + k], A[p * 4 + k]); std::swap(B[c * 4 + k], B[p * 4 + k]); }
        for (int r = c + 1; r < 4; ++r) {
            double f = A[r * 4 + c] / A[c * 4 + c];
            if (f == 0.0) continue;
            for (int k = c; k < 4; ++k) A[r * 4 + k] -= f * A[c * 4 + k];
            for (int k = 0; k < 4; ++k) B[r * 4 + k] -= f * B[c * 4 + k];
        }
    }
    for (int c = 3; c >= 0; --c)
        for (int k = 0; k < 4; ++k) {
            double s = B[c * 4 + k];
            for (int j = c + 1; j < 4; ++j) s -= A[c * 4 + j] * B[j * 4 + k];
            B[c * 4 + k] = s / A[c * 4 + c];
        }
    return true;
}
// Композиция аффинных отображений: сначала f, затем s (ring_matrix.compose).
inline Aff compose(const Aff& f, const Aff& s) {
    Aff o; V6 rc = mulv(s.R, f.C);
    for (int i = 0; i < 6; ++i) o.C[i] = s.C[i] + rc[i];
    o.R = mul(s.R, f.R);
    return o;
}

// Решение n×n (n ≤ 16) методом Гаусса с выбором ведущего по столбцу; false — вырождена.
inline bool solveN(int n, std::vector<double> A, std::vector<double>& b, int nrhs = 1) {
    for (int c = 0; c < n; ++c) {
        int p = c; double best = std::fabs(A[c * n + c]);
        for (int r = c + 1; r < n; ++r) if (std::fabs(A[r * n + c]) > best) { best = std::fabs(A[r * n + c]); p = r; }
        if (!(best > 0.0)) return false;
        if (p != c) {
            for (int k = 0; k < n; ++k) std::swap(A[c * n + k], A[p * n + k]);
            for (int k = 0; k < nrhs; ++k) std::swap(b[c * nrhs + k], b[p * nrhs + k]);
        }
        for (int r = c + 1; r < n; ++r) {
            double f = A[r * n + c] / A[c * n + c];
            if (f == 0.0) continue;
            for (int k = c; k < n; ++k) A[r * n + k] -= f * A[c * n + k];
            for (int k = 0; k < nrhs; ++k) b[r * nrhs + k] -= f * b[c * nrhs + k];
        }
    }
    for (int c = n - 1; c >= 0; --c)
        for (int k = 0; k < nrhs; ++k) {
            double s = b[c * nrhs + k];
            for (int j = c + 1; j < n; ++j) s -= A[c * n + j] * b[j * nrhs + k];
            b[c * nrhs + k] = s / A[c * n + c];
        }
    return true;
}

// Экспонента матрицы n×n: масштабирование и возведение в квадрат + ряд Тейлора (‖A/2^s‖₁ ≤ 1/4, до 30 членов).
inline std::vector<double> expmN(const std::vector<double>& A, int n) {
    double nrm = 0.0;
    for (int j = 0; j < n; ++j) { double c = 0.0; for (int i = 0; i < n; ++i) c += std::fabs(A[i * n + j]); nrm = std::max(nrm, c); }
    int s = 0; double sc = 1.0;
    while (nrm * sc > 0.25) { sc *= 0.5; ++s; }
    std::vector<double> X(A), E((size_t)n * n, 0.0), T((size_t)n * n, 0.0), U((size_t)n * n);
    for (double& v : X) v *= sc;
    for (int i = 0; i < n; ++i) { E[i * n + i] = 1.0; T[i * n + i] = 1.0; }
    for (int k = 1; k <= 30; ++k) {
        double tn = 0.0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double acc = 0.0;
                for (int q = 0; q < n; ++q) acc += T[i * n + q] * X[q * n + j];
                U[i * n + j] = acc / k;
            }
        T.swap(U);
        for (int i = 0; i < n * n; ++i) { E[i] += T[i]; tn = std::max(tn, std::fabs(T[i])); }
        if (tn < 1e-20) break;
    }
    for (int q = 0; q < s; ++q) {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double acc = 0.0;
                for (int r = 0; r < n; ++r) acc += E[i * n + r] * E[r * n + j];
                U[i * n + j] = acc;
            }
        E.swap(U);
    }
    return E;
}

// ---------------------------------------------------------------- матрицы элементов (ring_matrix)
inline void focBlock(double k2, double L, double& c, double& s, double& cp, double& sp) {
    if (k2 > 1e-14) {
        double k = std::sqrt(k2);
        double sn, cs; sinCosDet(k * L, sn, cs);
        c = cs; s = sn / k; cp = -k2 * sn / k; sp = cs;
    } else if (k2 < -1e-14) {
        double k = std::sqrt(-k2);
        double ch, sh; coshSinhDet(k * L, ch, sh);
        c = ch; s = sh / k; cp = -k2 * sh / k; sp = ch;
    } else { c = 1.0; s = L; cp = 0.0; sp = 1.0; }
}
inline M6 drift(double L) { M6 R = eye6(); R[0 * 6 + 1] = L; R[2 * 6 + 3] = L; return R; }
inline M6 quad(double L, double K1, double K1v) {
    M6 R = eye6();
    focBlock(K1, L, R[0], R[1], R[6], R[7]);
    focBlock(-K1v, L, R[14], R[15], R[20], R[21]);
    return R;
}
inline M6 sectorBody(double L, double h, double K1) {
    M6 R = eye6();
    double kx2 = h * h + K1, c, s, cp, sp;
    focBlock(kx2, L, c, s, cp, sp);
    R[0] = c; R[1] = s; R[6] = cp; R[7] = sp;
    focBlock(-K1, L, R[14], R[15], R[20], R[21]);
    if (h != 0.0) {
        double d16, d56;
        if (std::fabs(kx2) > 1e-14) { d16 = h * (1 - c) / kx2; d56 = h * h * (L - s) / kx2; }
        else { d16 = h * L * L / 2; d56 = h * h * (L * L * L) / 6; }
        R[0 * 6 + 5] = d16; R[1 * 6 + 5] = h * s;
        R[4 * 6 + 0] = h * s; R[4 * 6 + 1] = d16; R[4 * 6 + 5] = d56;
    }
    return R;
}
inline M6 edgeM(double kE, double kv) { M6 R = eye6(); R[1 * 6 + 0] = kE; R[3 * 6 + 2] = -kv; return R; }
inline M6 solenoidM(double L, double ks) {
    double k = 0.5 * ks;
    M6 R = eye6();
    if (k == 0.0) { R[1] = L; R[2 * 6 + 3] = L; return R; }
    double c, s_; sinCosDet(2 * k * L, s_, c);
    for (int col = 0; col < 4; ++col) {
        double z[4] = {0, 0, 0, 0}; z[col] = 1.0;
        double x = z[0], px = z[1], y = z[2], py = z[3];
        double pix = px + k * y, piy = py - k * x;
        double x1 = x + (pix * s_ + piy * (1 - c)) / (2 * k);
        double y1 = y + (piy * s_ - pix * (1 - c)) / (2 * k);
        double pix1 = pix * c + piy * s_, piy1 = piy * c - pix * s_;
        R[0 * 6 + col] = x1; R[1 * 6 + col] = pix1 - k * y1; R[2 * 6 + col] = y1; R[3 * 6 + col] = piy1 + k * x1;
    }
    return R;
}
inline M6 tiltM(double psi) {
    double c, s_; sinCosDet(psi, s_, c);
    M6 Q = eye6();
    Q[0] = Q[2 * 6 + 2] = Q[1 * 6 + 1] = Q[3 * 6 + 3] = c;
    Q[0 * 6 + 2] = Q[1 * 6 + 3] = -s_;
    Q[2 * 6 + 0] = Q[3 * 6 + 1] = s_;
    return Q;
}

// Точное решение z′ = A·z + c на длине L: (C, R) = (∫e^{A(L−s)}ds·c, e^{AL}) (ring_matrix._affine_flow).
inline void affineFlow(const M6& A, const V6& c, double L, V6& C, M6& R) {
    std::vector<double> G(49, 0.0);
    for (int i = 0; i < 6; ++i) { for (int j = 0; j < 6; ++j) G[i * 7 + j] = A[i * 6 + j] * L; G[i * 7 + 6] = c[i] * L; }
    std::vector<double> E = expmN(G, 7);
    for (int i = 0; i < 6; ++i) { C[i] = E[i * 7 + 6]; for (int j = 0; j < 6; ++j) R[i * 6 + j] = E[i * 7 + j]; }
}
// (C, R) тела с генератором A и силой c (ring_matrix._body_affine). При c ≠ 0 столбец δ у R[:5] — производная C по
// параметру δ ВМЕСТЕ с перекрёстным членом «кик × δ» (дрейф по px/(1+δ), сила δ·A[:,5]). У эталона — разность ±1e-6;
// здесь — точная производная экспоненты (блочная матрица [[G, G′], [0, G]]): расхождение ~1e-10 отн. к C.
inline void bodyAffine(const M6& A, const V6& c, double L, V6& C, M6& R) {
    affineFlow(A, c, L, C, R);
    bool anyc = false;
    for (int i = 0; i < 6; ++i) if (c[i] != 0.0) anyc = true;
    if (!anyc) return;
    const int n = 14;
    std::vector<double> B((size_t)n * n, 0.0);
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 6; ++j) { B[i * n + j] = A[i * 6 + j] * L; B[(i + 7) * n + (j + 7)] = A[i * 6 + j] * L; }
        B[i * n + 6] = c[i] * L; B[(i + 7) * n + 13] = c[i] * L;
        B[i * n + 13] = A[i * 6 + 5] * L;                     // ∂c/∂δ = A[:, 5]
    }
    B[0 * n + 8] = -L; B[2 * n + 10] = -L;                     // ∂A[0,1]/∂δ = ∂A[2,3]/∂δ = −1 (1/(1+δ))
    std::vector<double> E = expmN(B, n);
    for (int i = 0; i < 5; ++i) R[i * 6 + 5] = E[i * n + 13];
}

// Частица кольца и опорный p0c для элементов (ring_matrix._particle_kw).
struct Ctx { double design_mev = 0.0, mass = MC2_MEV, charge = -1.0; bool pp_none = true; };

inline double edgeKv(const Element& e, int i) {                // ring_matrix.edge_kv(m, i) при δ = 0
    double k = (i == 1) ? e.kEdge1 : e.kEdge2, psi = (i == 1) ? e.psi1 : e.psi2, ed = (i == 1) ? e.edge1 : e.edge2;
    return psi != 0.0 ? tanDet(ed - psi / (1.0 + 0.0)) * e.rinv : k;
}
// Краевые линзы с FSE: kE·fs, верт. tg(E − ψ·fs)/ρ·fs (как Element::body_sector при fse ≠ 0).
inline double edgeKvFs(const Element& e, int i, double fs) {
    double k = (i == 1) ? e.kEdge1 : e.kEdge2, psi = (i == 1) ? e.psi1 : e.psi2, ed = (i == 1) ? e.edge1 : e.edge2;
    return (psi * fs != 0.0 ? tanDet(ed - psi * fs / (1.0 + 0.0)) * e.rinv : k) * fs;
}

struct MpLin { double B0 = 0, B1 = 0, A0 = 0, A1 = 0, B2 = 0, A2 = 0; };
inline MpLin mpLinear(const Element& e) {
    MpLin r;
    if (!e.mp_on) return r;
    auto g = [](const std::vector<double>& v, size_t n) { return n < v.size() ? v[n] : 0.0; };
    r.B0 = g(e.mpB, 0); r.B1 = g(e.mpB, 1); r.A0 = g(e.mpA, 0); r.A1 = g(e.mpA, 1);
    r.B2 = g(e.mpB, 2); r.A2 = g(e.mpA, 2);
    return r;
}

// Сводка узла для аналитики: θ0 «ящика» (с hkick у корректора — как ring_cpp._ring_from_engine), флаги тел.
struct ElInfo { double L, th, hk, vk, ks; bool sector, kick; MpLin mp; double fse; };
inline ElInfo elInfo(const Node& nd) {
    const Element& e = nd.phys;
    ElInfo I;
    I.L = e.Leff; I.hk = e.hkick; I.vk = e.vkick; I.ks = e.ks;
    I.sector = e.sector; I.kick = e.kick && !e.sector;
    bool boxed = (e.hkick != 0.0) && !I.sector && !I.kick;
    I.th = boxed ? e.theta0 + e.hkick : e.theta0;
    I.mp = mpLinear(e);
    I.fse = e.fse;
    return I;
}

// Связанный генератор тела изгиба (ring_matrix: скью ks, линейный полином с множителем 1 + h·x; FSE — поле ×fs).
inline void sectorGen(const Element& e, const ElInfo& I, double h, M6& A, V6& c) {
    A = M6{}; c = zero6();
    A[0 * 6 + 1] = A[2 * 6 + 3] = 1.0;
    const MpLin& p = I.mp;
    if (I.fse == 0.0) {
        A[1 * 6 + 0] = -(h * h + e.k1) - p.B1 - p.B0 * h; A[1 * 6 + 5] = h; A[1 * 6 + 2] = -I.ks + p.A1;
        A[3 * 6 + 2] = e.k1 + p.B1; A[3 * 6 + 0] = -I.ks + p.A1 + p.A0 * h;
        A[4 * 6 + 0] = h;
        c[1] = -p.B0; c[3] = p.A0;
    } else {
        const double fs = 1.0 + I.fse;
        A[1 * 6 + 0] = -fs * (h * h + e.k1 + p.B1 + p.B0 * h); A[1 * 6 + 5] = h; A[1 * 6 + 2] = -fs * (I.ks - p.A1);
        A[3 * 6 + 2] = fs * (e.k1 + p.B1); A[3 * 6 + 0] = fs * (-I.ks + p.A1 + p.A0 * h);
        A[4 * 6 + 0] = h;
        c[1] = -I.fse * h - fs * p.B0; c[3] = fs * p.A0;
    }
}
inline bool sectorPlain(const ElInfo& I) {
    return !(I.ks != 0.0 || I.mp.B0 != 0.0 || I.mp.B1 != 0.0 || I.mp.A0 != 0.0 || I.mp.A1 != 0.0 || I.fse != 0.0);
}
inline void kickGen(const Element& e, const ElInfo& I, M6& A, V6& c) {
    A = M6{}; c = zero6();
    const MpLin& p = I.mp;
    double b0 = I.th + I.hk;
    A[0 * 6 + 1] = A[2 * 6 + 3] = 1.0;
    A[1 * 6 + 0] = -e.k1 - p.B1; A[1 * 6 + 2] = -I.ks + p.A1;
    A[3 * 6 + 2] = e.k1v + p.B1; A[3 * 6 + 0] = -I.ks + p.A1;
    c[1] = b0 / I.L - p.B0; c[3] = I.vk / I.L + p.A0;
}
inline bool kickPlain(const ElInfo& I) {
    double b0 = I.th + I.hk;
    return !(I.ks != 0.0 || I.mp.B0 != 0.0 || I.mp.B1 != 0.0 || I.mp.A0 != 0.0 || I.mp.A1 != 0.0 || b0 != 0.0 || I.vk != 0.0);
}
inline void withKick(Aff& a, const Element& e) { if (e.hkick != 0.0 || e.vkick != 0.0) { a.C[1] += e.hkick; a.C[3] += e.vkick; } }

// Вид тела для аналитики: 0 — обычное (по полю), 1 — матричный, 2 — соленоид, 3 — вещество «exp», 4 — вещество dE/dx,
// −1 — не поддержано (линза-пучок, 6D встречный, сепаратор; вещество-экспонента у не-e± — ошибка эталона).
inline int bodyKind(const Node& nd, const Ctx& cx) {
    const Element& e = nd.phys;
    if (nd.kind == "matrix") return 1;
    if (e.sol_ks != 0.0) return 2;
    if (nd.kind == "lens" && (e.lens_K != 0.0 || e.nl_k != 0.0 || e.bb6_K != 0.0)) return -1;
    if (nd.kind == "esep" && (e.es_Ex != 0.0 || e.es_Ey != 0.0)) return -1;
    if (nd.kind == "matter") {
        if (e.matter_dedx > 0.0) return cx.design_mev > 0.0 ? 4 : -1;
        if (e.matter_X0 != 0.0 && e.matter_decay) {
            double thick = e.matter_t >= 0.0 ? e.matter_t : e.Leff;
            if (expFast(-thick / e.matter_X0) != 1.0) return (!cx.pp_none && cx.mass != MC2_MEV) ? -1 : 3;
        }
    }
    return 0;
}
// Ионизационная потеря (ring_matrix._dedx_P1 при P0 = 1): P1 и dP1/dP0; false — частица остановилась.
inline bool dedxP1(const Element& e, const Ctx& cx, double& P1, double& dP) {
    double thick = e.matter_t >= 0.0 ? e.matter_t : e.Leff;
    double dE = e.matter_dedx * thick, pc = cx.design_mev, m = cx.mass;
    double E0 = std::sqrt(pc * pc + m * m), E1 = E0 - dE;
    if (!(E1 > m)) return false;
    P1 = std::sqrt(E1 * E1 - m * m) / pc;
    dP = (E1 / E0) * (1.0 / P1);
    return true;
}

// (C, R) элемента — ring_matrix.element_matrix. Возврат false — не поддержано (эталон считает сам).
inline bool elementMatrix(const Node& nd, const Ctx& cx, Aff& out) {
    const Element& e = nd.phys;
    const ElInfo I = elInfo(nd);
    const double L = I.L;
    V6 C = zero6(); C[4] = L;
    int bk = bodyKind(nd, cx);
    if (bk < 0) return false;
    if (bk == 1) {                                             // матричный элемент: линейная часть
        Aff a; a.C = C; a.R = eye6();
        if (e.mat_on) { for (int i = 0; i < 6; ++i) a.C[i] += e.mC[i]; for (int i = 0; i < 36; ++i) a.R[i] = e.mR[i]; }
        withKick(a, e); out = a; return true;
    }
    if (bk == 2) { Aff a; a.C = C; a.R = solenoidM(L, e.sol_ks); withKick(a, e); out = a; return true; }
    if (bk == 3) {                                             // вещество: дрейф, затем p → f·p
        double thick = e.matter_t >= 0.0 ? e.matter_t : e.Leff;
        double f = expFast(-thick / e.matter_X0);
        M6 S = eye6(); S[1 * 6 + 1] = f; S[3 * 6 + 3] = f; S[5 * 6 + 5] = f;
        Aff a; a.C = C; a.C[5] = f - 1.0; a.R = mul(S, drift(L)); withKick(a, e); out = a; return true;
    }
    if (bk == 4) {
        double P1, dP;
        if (!dedxP1(e, cx, P1, dP)) return false;
        M6 S = eye6(); S[1 * 6 + 1] = P1; S[3 * 6 + 3] = P1; S[5 * 6 + 5] = dP;
        Aff a; a.C = C; a.C[5] = P1 - 1.0; a.R = mul(S, drift(L)); withKick(a, e); out = a; return true;
    }
    const MpLin& p = I.mp;
    if (L <= 0) {                                              // тонкий элемент
        Aff a; a.R = eye6(); a.C = zero6();
        if (e.mp_on) {
            a.R[1 * 6 + 0] = -p.B1; a.R[1 * 6 + 2] = p.A1; a.R[3 * 6 + 0] = p.A1; a.R[3 * 6 + 2] = p.B1;
            a.C[1] = I.hk - p.B0; a.C[3] = I.vk + p.A0;
        } else { a.C[1] = I.th; a.C[3] = I.vk; }
        out = a; return true;
    }
    if (I.sector) {
        double h = -e.theta0 / L;
        if (sectorPlain(I)) {
            M6 e1 = edgeM(e.kEdge1, edgeKv(e, 1)), e2 = edgeM(e.kEdge2, edgeKv(e, 2));
            Aff a; a.C = C; a.R = mul(mul(e2, sectorBody(L, h, e.k1)), e1);
            withKick(a, e); out = a; return true;
        }
        M6 e1, e2;
        if (I.fse == 0.0) { e1 = edgeM(e.kEdge1, edgeKv(e, 1)); e2 = edgeM(e.kEdge2, edgeKv(e, 2)); }
        else {
            double fs = 1.0 + I.fse;
            e1 = edgeM(e.kEdge1 * fs, edgeKvFs(e, 1, fs)); e2 = edgeM(e.kEdge2 * fs, edgeKvFs(e, 2, fs));
        }
        M6 A; V6 c; sectorGen(e, I, h, A, c);
        Aff b; bodyAffine(A, c, L, b.C, b.R);
        Aff f1; f1.C = zero6(); f1.R = e1;
        Aff f2; f2.C = zero6(); f2.R = e2;
        Aff t = compose(compose(f1, b), f2);
        Aff a; a.R = t.R; for (int i = 0; i < 6; ++i) a.C[i] = C[i] + t.C[i];
        withKick(a, e); out = a; return true;
    }
    if (I.kick) {
        if (kickPlain(I)) {
            Aff a; a.C = C; a.R = (e.k1 != 0.0 || e.k1v != 0.0) ? quad(L, e.k1, e.k1v) : drift(L);
            out = a; return true;
        }
        M6 A; V6 c; kickGen(e, I, A, c);
        Aff b; bodyAffine(A, c, L, b.C, b.R);
        Aff a; a.R = b.R; for (int i = 0; i < 6; ++i) a.C[i] = C[i] + b.C[i];
        out = a; return true;
    }
    if (I.th != 0.0 || I.vk != 0.0) {                          // корректор («ящик»): распределённо
        M6 A{}; A[0 * 6 + 1] = A[2 * 6 + 3] = 1.0;
        V6 c = zero6(); c[1] = I.th / L; c[3] = I.vk / L;
        Aff b; bodyAffine(A, c, L, b.C, b.R);
        Aff a; a.R = b.R; for (int i = 0; i < 6; ++i) a.C[i] = C[i] + b.C[i];
        out = a; return true;
    }
    Aff a; a.C = C; a.R = drift(L); out = a; return true;
}

// ---------------------------------------------------------------- стыки (ring_matrix.junction_matrix)
// Возврат false — грани почти параллельны оси пролёта (эталон: ValueError).
inline bool junctionMatrix(const Frame& Aout, const Frame& Bin, bool same_plane, Aff& out) {
    const Vec3 &aP = Aout.p, &aAx = Aout.axis, &aU = Aout.u, &aV = Aout.v;
    const Vec3 &bP = Bin.p, &bAx = Bin.axis, &bU = Bin.u, &bV = Bin.v;
    double t0;
    if (same_plane) t0 = 0.0;
    else {
        double den = dot(bAx, aAx);
        if (std::fabs(den) < 1e-12) return false;
        t0 = dot(bAx, bP - aP) / den;
    }
    Vec3 Q0 = aP + aAx * t0;
    Vec3 rel = Q0 - bP;
    V6 C = { dot(rel, bU), dot(aAx, bU), dot(rel, bV), dot(aAx, bV), t0, 0.0 };
    double den = (t0 != 0.0 || !same_plane) ? dot(bAx, aAx) : 1.0;
    double tx = -dot(bAx, aU) / den, ty = -dot(bAx, aV) / den;
    M6 R{};
    Vec3 dP[4] = { aU, aU * t0, aV, aV * t0 };
    double dt[4] = { tx, t0 * tx, ty, t0 * ty };
    for (int j = 0; j < 4; ++j) {
        Vec3 dQ = dP[j] + aAx * dt[j];
        R[0 * 6 + j] = dot(dQ, bU); R[2 * 6 + j] = dot(dQ, bV);
        R[4 * 6 + j] = dt[j];
    }
    R[1 * 6 + 1] = dot(aU, bU); R[3 * 6 + 1] = dot(aU, bV);
    R[1 * 6 + 3] = dot(aV, bU); R[3 * 6 + 3] = dot(aV, bV);
    R[1 * 6 + 5] = dot(aAx, bU); R[3 * 6 + 5] = dot(aAx, bV);
    R[4 * 6 + 4] = 1.0; R[5 * 6 + 5] = 1.0;
    out.C = C; out.R = R;
    return true;
}

// ---------------------------------------------------------------- Твисс по матрицам (ring_analysis)
// numpy.mod (знак делителя) и numpy.unwrap (период 2π) — та же арифметика.
inline double npmod(double a, double b) {
    double m = std::fmod(a, b);
    if (m != 0.0) { if ((b < 0) != (m < 0)) m += b; }
    else m = std::copysign(0.0, b);
    return m;
}
inline void unwrap(std::vector<double>& p) {
    double corr = 0.0;
    std::vector<double> q(p);
    for (size_t i = 1; i < p.size(); ++i) {
        double dd = q[i] - q[i - 1];
        double ddmod = npmod(dd + PI, 2 * PI) - PI;
        if (ddmod == -PI && dd > 0) ddmod = PI;
        double pc = ddmod - dd;
        if (std::fabs(dd) < PI) pc = 0.0;
        corr += pc;
        p[i] = q[i] + corr;
    }
}

struct Twiss {
    std::vector<double> bx, ax, px, by, ay, py, ex, exp_, ey, eyp;
    double nux = 0, nuy = 0, alphac = 0;
    double t0[8] = {0, 0, 0, 0, 0, 0, 0, 0};                   // начальные функции (линия; периодические — расчёт)
};
// Блоки β, α, ψ по матрицам при начальных b0, a0 (общая часть twiss_from_matrices и twiss_from_initial).
// Потоки OpenMP аналитики (ставит analyticFlat; строки и узлы независимы — результат от числа потоков не зависит).
inline int& anThreads() { static int n = 1; return n; }
inline void twissPlane(const std::vector<M6>& R, int i, double b0, double a0, std::vector<double>& b,
                       std::vector<double>& a, std::vector<double>& ph, bool phases = true) {
    const long n = (long)R.size(); b.resize(n); a.resize(n); ph.resize(n);
    #pragma omp parallel for num_threads(anThreads()) schedule(static) if (n > 4096)
    for (long k = 0; k < n; ++k) {
        const M6& M = R[k];
        double r11 = M[i * 6 + i], r12 = M[i * 6 + i + 1], r21 = M[(i + 1) * 6 + i], r22 = M[(i + 1) * 6 + i + 1];
        double u = r11 * b0 - r12 * a0, v = r21 * b0 - r22 * a0;
        b[k] = (u * u + r12 * r12) / b0;
        a[k] = -(u * v + r12 * r22) / b0;
        if (phases) ph[k] = atan2Det(r12, u);
    }
    if (phases) unwrap(ph); else ph.assign(n, 0.0);
}
inline void dispersion(const std::vector<M6>& R, const double D0[4], Twiss& T) {
    const long n = (long)R.size();
    T.ex.resize(n); T.exp_.resize(n); T.ey.resize(n); T.eyp.resize(n);
    #pragma omp parallel for num_threads(anThreads()) schedule(static) if (n > 4096)
    for (long k = 0; k < n; ++k) {
        double d[4];
        for (int r = 0; r < 4; ++r) {
            double s = 0.0;
            for (int j = 0; j < 4; ++j) s += R[k][r * 6 + j] * D0[j];
            d[r] = s + R[k][r * 6 + 5];
        }
        T.ex[k] = d[0]; T.exp_[k] = d[1]; T.ey[k] = d[2]; T.eyp[k] = d[3];
    }
}
// Периодическое решение по матрице оборота: β0, α0 (по плоскостям) и η0. Возврат 0 — ок, 1/2 — неустойчиво по x/y,
// 3 — I − M вырождена.
inline int periodic0(const M6& M, double out[8]) {
    for (int pl = 0; pl < 2; ++pl) {
        int i = 2 * pl;
        double cmu = 0.5 * (M[i * 6 + i] + M[(i + 1) * 6 + i + 1]);
        if (std::fabs(cmu) >= 1) return 1 + pl;
        double smu = std::copysign(std::sqrt(1 - cmu * cmu), M[i * 6 + i + 1]);
        out[2 * pl] = M[i * 6 + i + 1] / smu;
        out[2 * pl + 1] = (M[i * 6 + i] - M[(i + 1) * 6 + i + 1]) / (2 * smu);
    }
    std::vector<double> A(16), b(4);
    for (int r = 0; r < 4; ++r) { for (int j = 0; j < 4; ++j) A[r * 4 + j] = (r == j ? 1.0 : 0.0) - M[r * 6 + j]; b[r] = M[r * 6 + 5]; }
    if (!solveN(4, A, b)) return 3;
    for (int r = 0; r < 4; ++r) out[4 + r] = b[r];
    return 0;
}
// ra.twiss_from_matrices: периодические функции (кольцо). Возврат как periodic0.
inline int twissRing(const std::vector<M6>& R, double circumference, Twiss& T, bool phases = true) {
    const M6& M = R.back();
    int st = periodic0(M, T.t0);
    if (st) return st;
    twissPlane(R, 0, T.t0[0], T.t0[1], T.bx, T.ax, T.px, phases);
    twissPlane(R, 2, T.t0[2], T.t0[3], T.by, T.ay, T.py, phases);
    T.nux = T.px.back() / (2 * PI); T.nuy = T.py.back() / (2 * PI);
    dispersion(R, T.t0 + 4, T);
    double s = 0.0;
    for (int j = 0; j < 4; ++j) s += M[4 * 6 + j] * T.t0[4 + j];
    T.alphac = (s + M[4 * 6 + 5]) / circumference;
    return 0;
}
// ra.twiss_from_initial: линия от заданных t0 (β, α по x, y; η, η′ по x, y).
inline void twissLine(const std::vector<M6>& R, Twiss& T) {
    twissPlane(R, 0, T.t0[0], T.t0[1], T.bx, T.ax, T.px);
    twissPlane(R, 2, T.t0[2], T.t0[3], T.by, T.ay, T.py);
    T.nux = T.px.back() / (2 * PI); T.nuy = T.py.back() / (2 * PI);
    dispersion(R, T.t0 + 4, T);
    T.alphac = std::numeric_limits<double>::quiet_NaN();
}

// Твисс в одной строке R по начальным t0 — те же формулы, что twissPlane/dispersion (без фазы). Узлам Гаусса строки
// не нужны целиком: точка считается сразу, без стека матриц (он упирался в память).
struct TwPt { double bx, ax, by, ay, ex, exp_, ey, eyp; };
inline TwPt twissAt(const M6& M, const double t0[8]) {
    TwPt o;
    double bb[2], aa[2];
    for (int pl = 0; pl < 2; ++pl) {
        const int i = 2 * pl; const double b0 = t0[2 * pl], a0 = t0[2 * pl + 1];
        double r11 = M[i * 6 + i], r12 = M[i * 6 + i + 1], r21 = M[(i + 1) * 6 + i], r22 = M[(i + 1) * 6 + i + 1];
        double u = r11 * b0 - r12 * a0, v = r21 * b0 - r22 * a0;
        bb[pl] = (u * u + r12 * r12) / b0;
        aa[pl] = -(u * v + r12 * r22) / b0;
    }
    double d[4];
    for (int r = 0; r < 4; ++r) {
        double s = 0.0;
        for (int j = 0; j < 4; ++j) s += M[r * 6 + j] * t0[4 + j];
        d[r] = s + M[r * 6 + 5];
    }
    o.bx = bb[0]; o.ax = aa[0]; o.by = bb[1]; o.ay = aa[1]; o.ex = d[0]; o.exp_ = d[1]; o.ey = d[2]; o.eyp = d[3];
    return o;
}
// Твисс в РАМКЕ ЭЛЕМЕНТА с проектным креном ψ: строка M (рамка элемента) переводится в опорную (Q(ψ)·M), там
// берутся периодические функции, затем обратно: дисперсия поворачивается точно (ηₑ = c·ηx + s·ηy, …), β и α —
// по преобладающей плоскости (|sin ψ| > |cos ψ| — x элемента = y опорной). Точно для ψ, кратных 90°; при прочих ψ
// плоскости связаны и формула первого порядка — оценка. ψ = 0 — twissAt без поворота.
inline TwPt twissElem(const M6& M, const double t0[8], double psi) {
    if (psi == 0.0) return twissAt(M, t0);
    double s, c; sinCosDet(psi, s, c);
    TwPt r = twissAt(mul4(tiltM(psi), M), t0), o = r;
    o.ex = c * r.ex + s * r.ey; o.ey = -s * r.ex + c * r.ey;
    o.exp_ = c * r.exp_ + s * r.eyp; o.eyp = -s * r.exp_ + c * r.eyp;
    if (std::fabs(s) > std::fabs(c)) { o.bx = r.by; o.ax = r.ay; o.by = r.bx; o.ay = r.ax; }
    return o;
}
// Оборот кольца по кускам (сначала — он: периодические t0 нужны до узлов).
inline Aff turnOf(const std::vector<Aff>& J, const std::vector<Aff>& E) {
    Aff acc; acc.C = zero6(); acc.R = eye6();
    for (size_t j = 0; j < E.size(); ++j) acc = compose(compose(acc, J[j]), E[j]);
    return compose(acc, J[E.size()]);
}

// Узлы и веса Гаусса–Лежандра на [−1, 1] (numpy.polynomial.legendre.leggauss: по возрастанию, симметризованы).
inline void legGauss(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(n, 0.0); w.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
        double z = cosDet(PI * (i + 0.75) / (n + 0.5)), pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) { double p3 = p2; p2 = p1; p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j; }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z; z = z1 - p1 / pp;
            if (std::fabs(z - z1) < 1e-16) break;
        }
        double p1 = 1.0, p2 = 0.0;
        for (int j = 1; j <= n; ++j) { double p3 = p2; p2 = p1; p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j; }
        pp = n * (z * p1 - p2) / (z * z - 1.0);
        x[n - 1 - i] = z; w[n - 1 - i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
    std::vector<double> xs(x), ws(w);                          // симметризация, как numpy
    for (int i = 0; i < n; ++i) { x[i] = 0.5 * (xs[i] - xs[n - 1 - i]); w[i] = 0.5 * (ws[i] + ws[n - 1 - i]); }
    double sw = 0.0; for (double v : w) sw += v;
    for (double& v : w) v *= 2.0 / sw;
}

// ---------------------------------------------------------------- сборка линии
struct LineGeom {
    const std::vector<Node>* mags; const Node* plane; const Node* fin;
    const std::vector<double>* tilt; double end_tilt;
};

// Стыки J[j] (перед элементом j; J[n] — к плоскости конца `tail`) и матрицы элементов E[j] — независимы, считаются
// параллельно. Возврат 0 — ок; иначе код первой по ходу ошибки (2 — стык вырожден, 1 — элемент не поддержан).
inline int linePieces(const LineGeom& g, const Ctx& cx, const Frame& tail, std::vector<Aff>& J, std::vector<Aff>& E) {
    const std::vector<Node>& mags = *g.mags;
    const long n = (long)mags.size();
    J.resize(n + 1); E.resize(n);
    std::vector<int> st(n + 1, 0);
    #pragma omp parallel for num_threads(anThreads()) schedule(static)
    for (long j = 0; j <= n; ++j) {
        const Frame& A = j == 0 ? g.plane->fr_out : mags[j - 1].fr_out;
        if (j < n) {
            if (!junctionMatrix(A, mags[j].fr_in, mags[j].same_plane_as_prev, J[j])) st[j] = 2;
            else if (!elementMatrix(mags[j], cx, E[j])) st[j] = 1;
        } else if (!junctionMatrix(A, tail, false, J[j])) st[j] = 2;
    }
    for (int v : st) if (v) return v;
    return 0;
}

// Матрицы от точки наблюдения до выхода каждого элемента и до конца оборота (ring_matrix.line_matrices).
// Строки — в опорной рамке (проектный крен снят). Возврат 0 — ок, 1 — элемент не поддержан, 2 — стык вырожден.
inline int lineMatrices(const LineGeom& g, const Ctx& cx, std::vector<V6>& Cs, std::vector<M6>& Rs, Aff& turn) {
    const std::vector<Node>& mags = *g.mags;
    size_t n = mags.size();
    std::vector<Aff> J, E;
    if (int st = linePieces(g, cx, g.fin->fr_in, J, E)) return st;
    Cs.resize(n + 1); Rs.resize(n + 1);
    Aff acc; acc.C = zero6(); acc.R = eye6();
    for (size_t j = 0; j < n; ++j) {
        acc = compose(compose(acc, J[j]), E[j]);
        double psi = (*g.tilt)[j];
        if (psi != 0.0) { M6 Q = tiltM(psi); Cs[j] = mulv(Q, acc.C); Rs[j] = mul(Q, acc.R); }
        else { Cs[j] = acc.C; Rs[j] = acc.R; }
    }
    acc = compose(acc, J[n]);
    turn = acc;
    if (g.end_tilt != 0.0) { M6 Q = tiltM(g.end_tilt); Cs[n] = mulv(Q, acc.C); Rs[n] = mul(Q, acc.R); }
    else { Cs[n] = acc.C; Rs[n] = acc.R; }
    return 0;
}

// ---------------------------------------------------------------- хроматизм первого порядка (ring_matrix.chromaticity)
// Возмущение первого порядка по δ около дисперсионной орбиты (канонические координаты ядра, точный гамильтониан):
//   тела — ξ = (1/4π)∮(a·β − 2b·α + c·γ)ds, где a, b, c — коэффициенты при δ·X²/2, δ·X·P, δ·P²/2 квадратичной части H:
//     прямое тело (дрейф по √((1+δ)² − p²), мультиполи): c = −1, a_x = K2·ηx − 2A2·ηy, a_y = −a_x;
//     сектор (CSBEND, поле ×fs): a_x = fs((2hK1 + K2)ηx − 2A2ηy), b_x = h·η′x, c = h·ηx − 1, a_y = fs(−(K2 + hK1)ηx + 2A2ηy);
//     соленоид: a = −k², c = −1;
//   тонкие куски (стыки, дрейфы, грани с фринджем и 2-м порядком, тонкие мультиполи, матричный элемент, вещество) —
//     по производной их линейной части dR (с подачей по дисперсии): N = R0⁻¹·dR у входа, dμ = −(ctg μ·tr N + tr(J·N))/2,
//     J = [[α, β], [−γ, −α]].
// Плоскости не связаны (блоки 2×2, как Твисс эталона); оптика тел и узлов — в рамке элемента (без проектного крена).
struct ChromItem {
    int kind;        // 0 — узел тела, 1 — тонкий кусок
    int row;         // строка стека (Твисс у узла / у входа куска)
    int el;          // элемент (−1 — стык)
    int sub;         // тело: 0 — прямое, 1 — сектор, 2 — соленоид; кусок: 0 — стык, 1 — дрейф, 2 — грань входа,
                     //   3 — грань выхода, 4 — тонкий мультиполь, 5 — матричный, 6 — вещество
    double w;        // вес узла (м) или длина дрейфа
    const M6* R0;    // линейная часть куска (стык, вещество, матричный, тонкий мультиполь); дрейф — по w
};

// Производная линейной части грани по δ (блоки 4×4 по x, px, y, py): фриндж tg(E − ψfs/(1+δ)) и 2-й порядок
// TRANSPORT (edge_order = 2) с подачей по дисперсионной орбите на входе грани (ηx, η′x) — как Element::applyEdge2.
inline void edgeDR(const Element& e, int which, const double D[4], double R0[16], double dR[16]) {
    const double fs = 1.0 + e.fse;
    const int i = which < 0 ? 1 : 2;
    double kE = ((i == 1) ? e.kEdge1 : e.kEdge2) * fs;
    double kv = e.fse == 0.0 ? edgeKv(e, i) : edgeKvFs(e, i, fs);
    double psi = (i == 1) ? e.psi1 : e.psi2, ed = (i == 1) ? e.edge1 : e.edge2;
    for (int k = 0; k < 16; ++k) { R0[k] = (k % 5 == 0) ? 1.0 : 0.0; dR[k] = 0.0; }
    R0[1 * 4 + 0] = kE; R0[3 * 4 + 2] = -kv;
    if (psi * fs != 0.0) { double cE = cosDet(ed - psi * fs); dR[3 * 4 + 2] = -(e.rinv * fs * psi * fs / (cE * cE)); }
    if (e.edge_order >= 2) {
        const double h = -e.theta0 / e.Leff;
        const double sg = (h < 0.0) ? -1.0 : 1.0;
        const double ha0 = std::fabs(h), ha = ha0 * fs;
        if (ha != 0.0) {
            double xo = sg * D[0], xpo = sg * D[1];
            double hh = ha, t = kE / ha, t2 = t * t, s2 = 1.0 + t2, n = -e.k1 / (ha0 * ha0), ee = (double)which, h2 = hh * hh;
            double T111 = ee * hh / 2.0 * t2;
            double T211 = (which == -1) ? -n * h2 * t : -h2 * (n + t2 / 2.0) * t;
            double T221 = -ee * hh * t2, T331 = T221, T441 = -T331;
            double T432 = ee * hh * s2;
            double T431 = h2 * (2.0 * n + (which == 1 ? s2 : 0.0)) * t;
            dR[0 * 4 + 0] += 2 * T111 * xo; dR[1 * 4 + 0] += 2 * T211 * xo + T221 * xpo; dR[1 * 4 + 1] += T221 * xo;
            dR[2 * 4 + 2] += T331 * xo; dR[3 * 4 + 3] += T441 * xo; dR[3 * 4 + 2] += T431 * xo + T432 * xpo;
        }
    }
}

// Тело узла: частичная матрица от входной грани (после неё) длиной t.
inline M6 partialBody(const Node& nd, int sub, double t) {
    const Element& e = nd.phys;
    const ElInfo I = elInfo(nd);
    if (sub == 2) return solenoidM(t, e.sol_ks);
    if (sub == 1) {
        double h = -e.theta0 / I.L;
        if (sectorPlain(I)) return sectorBody(t, h, e.k1);
        M6 A; V6 c; sectorGen(e, I, h, A, c); V6 C; M6 R; bodyAffine(A, c, t, C, R); return R;
    }
    if (kickPlain(I)) return (e.k1 != 0.0 || e.k1v != 0.0) ? quad(t, e.k1, e.k1v) : drift(t);
    M6 A; V6 c; kickGen(e, I, A, c); V6 C; M6 R; bodyAffine(A, c, t, C, R); return R;
}
inline M6 entryEdge(const Element& e) {
    if (e.fse == 0.0) return edgeM(e.kEdge1, edgeKv(e, 1));
    double fs = 1.0 + e.fse; return edgeM(e.kEdge1 * fs, edgeKvFs(e, 1, fs));
}

// Хроматизм кольца. Возврат 0 — ок; 1 — элемент не поддержан; 2 — стык вырожден; 3 — Твисс не существует.
inline int chromaticity(const LineGeom& g, const Ctx& cx, int nodes, double /*circumference*/, double& xix, double& xiy) {
    const std::vector<Node>& mags = *g.mags;
    const size_t n = mags.size();
    std::vector<double> un, wn; legGauss(nodes, un, wn);
    std::vector<Aff> J, E;
    if (int st = linePieces(g, cx, g.plane->fr_in, J, E)) return st;
    for (size_t j = 0; j < n; ++j) if (bodyKind(mags[j], cx) < 0) return 1;
    const Aff turn = turnOf(J, E);
    double t0[8];
    if (periodic0(turn.R, t0)) return 3;
    struct Task { int row, el, sub, pre; double t; };          // точка узла = Твисс(часть тела(t) · pres[pre])
    std::vector<TwPt> rows; std::vector<M6> pres; std::vector<ChromItem> items; std::vector<Task> tasks;
    rows.reserve(n * (3 + (size_t)nodes) + 2); items.reserve(n * (3 + (size_t)nodes) + 2);
    rows.push_back(twissAt(eye6(), t0));
    std::vector<char> rswap(1, 0);                             // строка в рамке, повёрнутой ~90°: x элемента = y опорной
    auto swp = [&](double psi) -> char { if (psi == 0.0) return 0; double s_, c_; sinCosDet(psi, s_, c_); return std::fabs(s_) > std::fabs(c_); };
    Aff acc; acc.C = zero6(); acc.R = eye6();
    int iprev = 0;
    for (size_t j = 0; j < n; ++j) {
        const Node& nd = mags[j]; const Element& e = nd.phys;
        items.push_back(ChromItem{1, iprev, -1, 0, 0.0, &J[j].R});
        acc = compose(acc, J[j]);
        rows.push_back(twissElem(acc.R, t0, (*g.tilt)[j])); rswap.push_back(swp((*g.tilt)[j])); const int iin = (int)rows.size() - 1;
        const int bk = bodyKind(nd, cx);
        const ElInfo I = elInfo(nd);
        const double L = I.L;
        if (bk == 1) items.push_back(ChromItem{1, iin, (int)j, 5, 0.0, &E[j].R});
        else if (bk == 3 || bk == 4) items.push_back(ChromItem{1, iin, (int)j, 6, L, &E[j].R});
        else if (bk == 2 || (L > 0 && (I.sector || I.kick))) {
            int sub = bk == 2 ? 2 : (I.sector ? 1 : 0);
            M6 pre = acc.R;
            if (sub == 1) {
                M6 e1 = entryEdge(e);
                items.push_back(ChromItem{1, iin, (int)j, 2, 0.0, nullptr});
                pre = mul(e1, acc.R);
            }
            pres.push_back(pre); const int ip = (int)pres.size() - 1;
            for (int q = 0; q < nodes; ++q) {
                rows.push_back(TwPt{}); rswap.push_back(swp((*g.tilt)[j]));
                tasks.push_back(Task{(int)rows.size() - 1, (int)j, sub, ip, 0.5 * (un[q] + 1.0) * L});
                items.push_back(ChromItem{0, (int)rows.size() - 1, (int)j, sub, 0.5 * wn[q] * L, nullptr});
            }
            if (sub == 1) {
                rows.push_back(TwPt{}); rswap.push_back(swp((*g.tilt)[j]));
                tasks.push_back(Task{(int)rows.size() - 1, (int)j, sub, ip, L});
                items.push_back(ChromItem{1, (int)rows.size() - 1, (int)j, 3, 0.0, nullptr});
            }
        } else if (L <= 0) {
            if (e.mp_on) items.push_back(ChromItem{1, iin, (int)j, 4, 0.0, &E[j].R});
        } else items.push_back(ChromItem{1, iin, (int)j, 1, L, nullptr});
        acc = compose(acc, E[j]);
        rows.push_back(twissElem(acc.R, t0, (*g.tilt)[j])); rswap.push_back(swp((*g.tilt)[j])); iprev = (int)rows.size() - 1;
    }
    items.push_back(ChromItem{1, iprev, -1, 0, 0.0, &J[n].R});
    acc = compose(acc, J[n]);
    const long nt = (long)tasks.size();
    #pragma omp parallel for num_threads(anThreads()) schedule(static)
    for (long k = 0; k < nt; ++k) {
        const Task& tk = tasks[k];
        rows[tk.row] = twissElem(mul4(partialBody(mags[tk.el], tk.sub, tk.t), pres[tk.pre]), t0, (*g.tilt)[tk.el]);
    }

    const M6& M = turn.R;
    double cot[2];
    for (int pl = 0; pl < 2; ++pl) {
        int i = 2 * pl;
        double cmu = 0.5 * (M[i * 6 + i] + M[(i + 1) * 6 + i + 1]);
        double smu = std::copysign(std::sqrt(1 - cmu * cmu), M[i * 6 + i + 1]);
        cot[pl] = cmu / smu;
    }
    const long ni = (long)items.size();
    std::vector<double> cxv(ni, 0.0), cyv(ni, 0.0);
    int bad = 0;
    #pragma omp parallel for num_threads(anThreads()) schedule(static) reduction(|:bad)
    for (long q = 0; q < ni; ++q) {
        const ChromItem& it = items[q];
        const int r = it.row;
        const TwPt& P = rows[r];
        const double bx = P.bx, ax = P.ax, gx = (1.0 + ax * ax) / bx;
        const double by = P.by, ay = P.ay, gy = (1.0 + ay * ay) / by;
        const double ex = P.ex, exp_ = P.exp_, ey = P.ey;
        if (it.kind == 0) {
            const Node& nd = mags[it.el]; const Element& e = nd.phys; const MpLin p = mpLinear(e);
            double axx, bxx = 0.0, cxx, ayy, cyy;
            if (it.sub == 0) {
                double K2 = e.k2 + 2.0 * p.B2;
                axx = K2 * ex - 2.0 * p.A2 * ey; ayy = -axx; cxx = cyy = -1.0;
            } else if (it.sub == 1) {
                double fs = 1.0 + e.fse, h = -e.theta0 / e.Leff, K1 = e.k1 + p.B1, K2 = e.k2 + 2.0 * p.B2;
                axx = fs * ((2.0 * h * K1 + K2) * ex - 2.0 * p.A2 * ey); bxx = h * exp_; cxx = cyy = h * ex - 1.0;
                ayy = fs * (-(K2 + h * K1) * ex + 2.0 * p.A2 * ey);
            } else {
                double k = 0.5 * e.sol_ks; axx = ayy = -k * k; cxx = cyy = -1.0;
            }
            cxv[q] = it.w * (axx * bx - 2.0 * bxx * ax + cxx * gx);
            cyv[q] = it.w * (ayy * by + cyy * gy);
            if (rswap[r]) std::swap(cxv[q], cyv[q]);           // плоскости элемента → опорные
            continue;
        }
        // тонкий кусок: R0 (4×4) и dR
        double R0[16], dR[16];
        for (int k = 0; k < 16; ++k) dR[k] = 0.0;
        auto take = [&](const M6& m) { for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) R0[a * 4 + b] = m[a * 6 + b]; };
        const double D[6] = { ex, exp_, ey, P.eyp, 0.0, 1.0 };
        if (it.sub == 0) {                                     // стык: позиции ∝ наклону px/(1+δ)
            take(*it.R0);
            dR[0 * 4 + 1] = -R0[0 * 4 + 1]; dR[0 * 4 + 3] = -R0[0 * 4 + 3];
            dR[2 * 4 + 1] = -R0[2 * 4 + 1]; dR[2 * 4 + 3] = -R0[2 * 4 + 3];
        } else if (it.sub == 1) {
            take(drift(it.w)); dR[0 * 4 + 1] = -it.w; dR[2 * 4 + 3] = -it.w;
        } else if (it.sub == 2 || it.sub == 3) {
            edgeDR(mags[it.el].phys, it.sub == 2 ? -1 : 1, D, R0, dR);
        } else if (it.sub == 4) {
            const MpLin p = mpLinear(mags[it.el].phys);
            take(*it.R0);
            dR[1 * 4 + 0] = -2.0 * p.B2 * ex + 2.0 * p.A2 * ey; dR[3 * 4 + 2] = 2.0 * p.B2 * ex - 2.0 * p.A2 * ey;
        } else if (it.sub == 5) {
            const Element& e = mags[it.el].phys;
            take(*it.R0);
            if (!e.mT.empty())
                for (int a = 0; a < 4; ++a)
                    for (int b = 0; b < 4; ++b) {
                        double s = 0.0;
                        for (int k = 0; k < 6; ++k) s += (e.mT[(a * 6 + b) * 6 + k] + e.mT[(a * 6 + k) * 6 + b]) * D[k];
                        dR[a * 4 + b] = s;
                    }
        } else {                                               // вещество: дрейф + (dE/dx) df/dδ по импульсам
            const Element& e = mags[it.el].phys;
            take(*it.R0);
            if (e.matter_dedx > 0.0) { double P1 = 1.0, dP = 1.0; dedxP1(e, cx, P1, dP); dR[1 * 4 + 1] = dR[3 * 4 + 3] = dP - P1; }
            dR[0 * 4 + 1] = -it.w; dR[2 * 4 + 3] = -it.w;
        }
        if (!solve4(R0, dR)) { bad = 1; continue; }           // N = R0⁻¹·dR (на месте dR)
        const double* N = dR;
        double trx = N[0] + N[5], tjx = ax * (N[0] - N[5]) + bx * N[4] - gx * N[1];
        double tr_y = N[10] + N[15], tjy = ay * (N[10] - N[15]) + by * N[14] - gy * N[11];
        const int sw = rswap[r] ? 1 : 0;                       // x элемента — y опорной: её ctg μ и её ξ
        cxv[q] = -(cot[sw] * trx + tjx);                       // dμ = −(ctg μ·tr N + tr(J·N))/2; ниже общий 1/4π
        cyv[q] = -(cot[1 - sw] * tr_y + tjy);
        if (sw) std::swap(cxv[q], cyv[q]);
    }
    if (bad) return 3;
    double sx = 0.0, sy = 0.0;
    for (long q = 0; q < ni; ++q) { sx += cxv[q]; sy += cyv[q]; }     // по порядку кусков — как эталон
    xix = sx / (4.0 * PI); xiy = sy / (4.0 * PI);
    return 0;
}

// Есть ли тело с полем под креном, не кратным 90° (плоскости связаны — хроматизм первого порядка лишь оценка).
inline bool tiltCoupled(const std::vector<Node>& mags, const std::vector<double>& tilt) {
    for (size_t j = 0; j < mags.size(); ++j)
        if (tilt[j] != 0.0 && (mags[j].phys.sector || mags[j].phys.kick) && std::fabs(sinDet(2.0 * tilt[j])) > 1e-9) return true;
    return false;
}

// ---------------------------------------------------------------- интегралы излучения
struct RadOut {
    double I[5] = {0, 0, 0, 0, 0}, i4y = 0, i5y = 0; bool coupled = false;
};
// ring_matrix.radiation_integrals (до формул равновесия). Возврат 0 — ок; 1 — не поддержано; 2 — стык;
// 3 — Твисс не существует; 4 — нет изгибов. Узлы — части тел изгибов (Гаусс–Лежандр), грани — входная перед
// линзой, выходная после элемента; строки — в опорной рамке (крен ψ), как у эталона.
inline int radiationIntegrals(const LineGeom& g, const Ctx& cx, int nodes, double /*circumference*/, RadOut& o) {
    const std::vector<Node>& mags = *g.mags;
    const size_t n = mags.size();
    std::vector<double> un, wn; legGauss(nodes, un, wn);
    std::vector<Aff> J, E;
    if (int st = linePieces(g, cx, g.plane->fr_in, J, E)) return st;
    double t0[8];
    std::vector<int> bj;
    for (size_t j = 0; j < n; ++j) if (mags[j].phys.Leff > 0 && mags[j].phys.sector && mags[j].phys.theta0 != 0.0) bj.push_back((int)j);
    if (bj.empty()) return 4;
    if (periodic0(turnOf(J, E).R, t0)) return 3;
    const size_t nb = bj.size();
    std::vector<M6> pres(nb);
    std::vector<TwPt> Te; std::vector<double> fe, pe;
    Aff acc; acc.C = zero6(); acc.R = eye6();
    size_t b = 0;
    for (size_t j = 0; j < n; ++j) {
        const Element& e = mags[j].phys;
        acc = compose(acc, J[j]);
        const bool bend = b < nb && bj[b] == (int)j;
        const double L = e.Leff, psi = (*g.tilt)[j];
        if (bend) {
            const double h = -e.theta0 / L;
            pres[b] = mul(edgeM(e.kEdge1, edgeKv(e, 1)), acc.R);    // грань входа — один раз на изгиб
            if (e.kEdge1 != 0.0) { Te.push_back(twissAt(psi != 0.0 ? mul(tiltM(psi), acc.R) : acc.R, t0)); fe.push_back(h * e.kEdge1); pe.push_back(psi); }
        }
        acc = compose(acc, E[j]);
        if (bend) {
            if (e.kEdge2 != 0.0) {
                Te.push_back(twissAt(psi != 0.0 ? mul(tiltM(psi), acc.R) : acc.R, t0)); fe.push_back((-e.theta0 / L) * e.kEdge2); pe.push_back(psi);
            }
            ++b;
        }
    }
    const long nn = (long)(nb * nodes);
    std::vector<TwPt> Tn(nn);
    std::vector<double> w_(nn), h_(nn), k_(nn), p_(nn);
    #pragma omp parallel for num_threads(anThreads()) schedule(static)
    for (long q = 0; q < nn; ++q) {                             // узлы: часть тела · (грань · вход) [· крен]
        const long bb = q / nodes; const int qq = (int)(q % nodes);
        const Element& e = mags[bj[bb]].phys;
        const double L = e.Leff, h = -e.theta0 / L, psi = (*g.tilt)[bj[bb]];
        const double t = 0.5 * (un[qq] + 1.0) * L;
        M6 Rb = mul4(sectorBody(t, h, e.k1), pres[bb]);
        if (psi != 0.0) Rb = mul4(tiltM(psi), Rb);
        Tn[q] = twissAt(Rb, t0);
        w_[q] = 0.5 * wn[qq] * L; h_[q] = h; k_[q] = e.k1; p_[q] = psi;
    }
    const long ne = (long)Te.size();
    bool tilted = false;
    for (double v : p_) if (v != 0.0) tilted = true;
    for (double v : pe) if (v != 0.0) tilted = true;
    double I1 = 0, I2 = 0, I3 = 0, I4 = 0, I5 = 0;
    if (!tilted) {
        double i4e = 0.0;
        for (long k = 0; k < ne; ++k) i4e += Te[k].ex * fe[k];
        for (long k = 0; k < nn; ++k) {
            double bx = Tn[k].bx, a = Tn[k].ax, eta = Tn[k].ex, etap = Tn[k].exp_, w = w_[k], h = h_[k], ah = std::fabs(h);
            double H = (1.0 + a * a) / bx * eta * eta + 2.0 * a * eta * etap + bx * etap * etap;
            I1 += w * eta * h; I2 += w * h * h; I3 += w * ah * ah * ah;
            I4 += w * eta * h * (h * h + 2.0 * k_[k]); I5 += w * ah * ah * ah * H;
        }
        I4 -= i4e;
        o.i4y = o.i5y = 0.0; o.coupled = false;
    } else {
        double f4x = 0, f4y = 0, i5y = 0, e4x = 0, e4y = 0; bool cpl = false;
        for (long k = 0; k < nn; ++k) {
            double c, s_; sinCosDet(p_[k], s_, c);
            const TwPt& T = Tn[k];
            double a = T.ax, eta = T.ex, etap = T.exp_, w = w_[k], h = h_[k], ah = std::fabs(h);
            double eb = c * eta + s_ * T.ey;
            bool ye = std::fabs(s_) > std::fabs(c);
            double Hx = (1.0 + a * a) / T.bx * eta * eta + 2.0 * a * eta * etap + T.bx * etap * etap;
            double Hy = (1.0 + T.ay * T.ay) / T.by * T.ey * T.ey + 2.0 * T.ay * T.ey * T.eyp + T.by * T.eyp * T.eyp;
            double f4 = w * eb * h * (h * h + 2.0 * k_[k]);
            I1 += w * eb * h; I2 += w * h * h; I3 += w * ah * ah * ah;
            if (ye) f4y += f4; else f4x += f4;
            I5 += w * ah * ah * ah * Hx; i5y += w * ah * ah * ah * Hy;
            if (std::fabs(sinDet(2.0 * p_[k])) > 1e-9) cpl = true;
        }
        for (long k = 0; k < ne; ++k) {
            double c, s_; sinCosDet(pe[k], s_, c);
            double v = (c * Te[k].ex + s_ * Te[k].ey) * fe[k];
            if (std::fabs(s_) > std::fabs(c)) e4y += v; else e4x += v;
        }
        I4 = f4x - e4x; o.i4y = f4y - e4y; o.i5y = i5y; o.coupled = cpl;
    }
    o.I[0] = I1; o.I[1] = I2; o.I[2] = I3; o.I[3] = I4; o.I[4] = I5;
    return 0;
}

// ---------------------------------------------------------------- общий вход (команда ANALYTIC / Ring.analytic)
// what = 1 — матрицы линии + Твисс (+ хроматизм); what = 2 — интегралы излучения и равновесие.
// Вход what = 1: [n наклонов строк] end_tilt tw_mode (0 — кольцо, 1 — линия от t0, 2 — линия, периодические t0)
//   t0[8] (β_x α_x β_y α_y η_x η′_x η_y η′_y) chroma nodes design_mev mass charge circumference.
// Выход what = 1: st_lm st_tw st_chroma nr | C[nr·6] R[nr·36] | βx αx ψx βy αy ψy ηx η′x ηy η′y [10·nr] |
//   νx νy αc орбита[6] t0[8] ξx ξy крен_связь. При st_lm ≠ 0 — только заголовок.
// Вход what = 2: [n наклонов] nodes design_mev mass charge circumference rf_on volt_mv harmonic.
// Выход what = 2: st I1 I2 I3 I4 I5 I4y I5y coupled U0 Jx Jy Js τx τy τδ εx εy σδ αc γt rf_case Qs φs η Sz0
//   (rf_case: 0 — ВЧ нет, 1 — ВЧ не покрывает потери, 2 — η = 0, 3 — синхротрон).
inline std::vector<double> analyticFlat(const std::vector<Node>& mags, const Node& plane, const Node& fin, int what,
                                        const std::vector<double>& in, int nthreads = 1) {
    anThreads() = nthreads > 0 ? nthreads : 1;
    const size_t n = mags.size();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (in.size() < n) throw std::runtime_error("ANALYTIC: короткий вход");
    std::vector<double> tilt(in.begin(), in.begin() + n);
    size_t c = n;
    auto nx = [&]() -> double { if (c >= in.size()) throw std::runtime_error("ANALYTIC: короткий вход"); return in[c++]; };
    Ctx cx;
    if (what == 1) {
        double end_tilt = nx(); int mode = (int)nx();
        double t0[8]; for (double& v : t0) v = nx();
        int chroma = (int)nx(), nodes = (int)nx();
        cx.design_mev = nx(); cx.mass = nx(); cx.charge = nx();
        double circ = nx();
        cx.pp_none = (cx.mass == MC2_MEV && cx.charge == -1.0);
        LineGeom g{ &mags, &plane, &fin, &tilt, end_tilt };
        std::vector<V6> Cs; std::vector<M6> Rs; Aff turn;
        int st = lineMatrices(g, cx, Cs, Rs, turn);
        const size_t nr = n + 1;
        std::vector<double> out;
        out.push_back(st);
        if (st) { out.push_back(-1); out.push_back(-1); out.push_back((double)nr); return out; }
        Twiss T; int stw = 0;
        if (mode == 0) stw = twissRing(Rs, circ, T);
        else {
            if (mode == 2) stw = periodic0(Rs.back(), T.t0);
            else for (int k = 0; k < 8; ++k) T.t0[k] = t0[k];
            if (!stw) twissLine(Rs, T);
        }
        double co[6] = {0, 0, 0, 0, 0, 0};
        if (!stw && mode == 0) {                               // замкнутая орбита (I − R)⁻¹·C по ОБОРОТУ без крена
            std::vector<double> A(16), b(4);
            for (int r = 0; r < 4; ++r) { for (int j = 0; j < 4; ++j) A[r * 4 + j] = (r == j ? 1.0 : 0.0) - turn.R[r * 6 + j]; b[r] = turn.C[r]; }
            if (solveN(4, A, b)) for (int r = 0; r < 4; ++r) co[r] = b[r]; else stw = 3;
        }
        double xix = nan, xiy = nan; int stc = 1;
        if (chroma && mode == 0 && !stw) stc = chromaticity(g, cx, nodes, circ, xix, xiy);
        out.push_back(stw); out.push_back(stc); out.push_back((double)nr);
        out.reserve(4 + nr * 52 + 20);
        for (const V6& v : Cs) out.insert(out.end(), v.begin(), v.end());
        for (const M6& m : Rs) out.insert(out.end(), m.begin(), m.end());
        const std::vector<double>* cols[10] = { &T.bx, &T.ax, &T.px, &T.by, &T.ay, &T.py, &T.ex, &T.exp_, &T.ey, &T.eyp };
        for (auto* v : cols) {
            if (stw) out.insert(out.end(), nr, nan);
            else out.insert(out.end(), v->begin(), v->end());
        }
        out.push_back(stw ? nan : T.nux); out.push_back(stw ? nan : T.nuy); out.push_back(stw ? nan : T.alphac);
        out.insert(out.end(), co, co + 6);
        out.insert(out.end(), T.t0, T.t0 + 8);
        const bool tcp = tiltCoupled(mags, tilt);              // связь креном: несвязанная формула не определена
        out.push_back(tcp ? nan : xix); out.push_back(tcp ? nan : xiy);
        out.push_back(tcp ? 1.0 : 0.0);
        return out;
    }
    if (what == 2) {
        int nodes = (int)nx();
        cx.design_mev = nx(); cx.mass = nx(); cx.charge = nx();
        double circ = nx();
        int rf_on = (int)nx(); double volt = nx(), harm = nx();
        cx.pp_none = (cx.mass == MC2_MEV && cx.charge == -1.0);
        LineGeom g{ &mags, &plane, &plane, &tilt, 0.0 };
        RadOut R;
        int st = radiationIntegrals(g, cx, nodes, circ, R);
        std::vector<double> out(26, nan);
        out[0] = st;
        if (st) return out;
        double I[5] = { R.I[0], R.I[1], R.I[2], R.I[3], R.I[4] }, i4y = R.i4y, i5y = R.i5y;
        const bool coupled = R.coupled;
        const double m = cx.mass;
        const double E_tot = std::sqrt(cx.design_mev * cx.design_mev + m * m), E_gev = E_tot / 1e3;
        const double gamma = std::sqrt(cx.design_mev * cx.design_mev + m * m) / m;
        double u0, cq, Ed, t0, bq;
        const bool el = cx.pp_none;
        const bool is_e = (m == MC2_MEV && std::fabs(cx.charge) == 1.0);
        if (el) {
            u0 = C_GAMMA * (E_gev * E_gev * E_gev * E_gev) * I[1] / (2 * PI) * 1e3;
            cq = C_Q; Ed = E_tot; t0 = circ / C_LIGHT_; bq = 1.0;
        } else {
            double b0 = cx.design_mev / std::sqrt(cx.design_mev * cx.design_mev + m * m);
            double rm = MC2_MEV / m;
            double cg = is_e ? C_GAMMA : C_GAMMA * cx.charge * cx.charge * (rm * rm * rm * rm);
            u0 = cg * (b0 * b0 * b0) * (E_gev * E_gev * E_gev * E_gev) * I[1] / (2 * PI) * 1e3;
            cq = is_e ? C_Q : C_Q * rm; Ed = b0 * b0 * E_tot; t0 = circ / (b0 * C_LIGHT_); bq = b0;
        }
        double jx = 1.0 - I[3] / I[1], jy = 1.0 - i4y / I[1], js = 2.0 + (I[3] + i4y) / I[1];
        if (!el) js += 1.0 / (gamma * gamma);
        if (coupled) { I[3] = I[3] + i4y; I[4] = nan; i4y = i5y = jx = jy = nan; }
        for (int k = 0; k < 5; ++k) out[1 + k] = I[k];
        out[6] = i4y; out[7] = i5y; out[8] = coupled ? 1.0 : 0.0;
        double alphac = I[0] / circ;
        if (el) {
            out[9] = u0; out[10] = jx; out[11] = jy; out[12] = js;
            out[13] = 2 * E_tot * t0 / (jx * u0); out[14] = 2 * E_tot * t0 / (jy * u0); out[15] = 2 * E_tot * t0 / (js * u0);
            out[16] = C_Q * (gamma * gamma) * I[4] / (jx * I[1]);
            out[17] = C_Q * (gamma * gamma) * i5y / (jy * I[1]);
            out[18] = std::sqrt(C_Q * (gamma * gamma) * I[2] / (js * I[1]));
        } else {
            out[9] = u0; out[10] = jx; out[11] = jy; out[12] = js;
            out[13] = 2 * Ed * t0 / (jx * u0); out[14] = 2 * Ed * t0 / (jy * u0); out[15] = 2 * Ed * t0 / (js * u0);
            out[16] = cq * (gamma * gamma) * I[4] / (jx * I[1] * bq);
            out[17] = cq * (gamma * gamma) * i5y / (jy * I[1] * bq);
            out[18] = std::sqrt(cq * (gamma * gamma) * I[2] / (js * I[1] * bq));
        }
        out[19] = alphac;
        out[20] = alphac > 0 ? 1.0 / std::sqrt(alphac) : std::numeric_limits<double>::infinity();
        out[21] = 0;
        if (rf_on) {
            if (!el) volt *= std::fabs(cx.charge);
            if (!(volt > u0 && u0 > 0 && harm > 0)) { out[21] = 1; return out; }
            double eta = alphac - 1.0 / (gamma * gamma);
            if (eta == 0.0) { out[21] = 2; out[24] = eta; return out; }
            double phi_s = eta > 0 ? PI - asinDet(u0 / volt) : asinDet(u0 / volt);
            double b2E = cx.design_mev * cx.design_mev / std::sqrt(cx.design_mev * cx.design_mev + m * m);
            double qs = std::sqrt(harm * std::fabs(eta) * volt * std::fabs(cosDet(phi_s)) / (2 * PI * b2E));
            out[21] = 3; out[22] = qs; out[23] = phi_s * (180.0 / PI); out[24] = eta;
            out[25] = std::fabs(eta) * circ * out[18] / (2 * PI * qs);
        }
        return out;
    }
    throw std::runtime_error("ANALYTIC: what = 1 (матрицы и Твисс) или 2 (интегралы излучения)");
}

} // namespace an
} // namespace mc
