// Ионы остаточного газа (быстрая ионная неустойчивость, FBII) — weak-strong, инструмент 15 обзора.
//
// Сгусток — жёсткий гаусс (σx, σy в точке взаимодействия) с центроидом (xb, yb); ионы — макрочастицы участка длины L
// (вес w — число реальных ионов; линейная плотность w/L). Эталон — synchrotronsim/ions.py (IonPoint, тот же порядок
// операций). Поле гаусса — таблица Бассетти–Эрскина G(ξ, η) = σx·F(σx·ξ, σy·η) на ξ, η ≥ 0 (нечётность по осям)
// до 10·max(σx, σy) по обеим осям; вне таблицы — мультипольный ряд гаусса (точечный заряд + квадруполь (σx² − σy²)
// и выше: у плоского пучка на 10σx квадрупольная поправка ~1 %).
//
// ПРОЛЁТ СГУСТКА b (в порядке времени):
//   1) дрейф ионов на Δt от прошлого пролёта: x += vx·Δt;
//   2) удар по ионам (сорт A): Δv = −2·N_e·r_p·c/A · F(x − xb, y − yb)  (притяжение к пучку);
//      удар по центроиду: Δx'_b = +(2·r_e/γ)·Σ w·F(x − xb, y − yb)       (притяжение к ионам; импульсы равны и
//      противоположны: m_e·r_e = m_p·r_p);
//   3) рождение: на сорт s — n_macro макроионов с весом rate_s·L·N_e/n_macro в (xb + σx·g, yb + σy·g), v = 0
//      (новые ионы удар своего сгустка не получают — как у L. Wang);
//   4) очистка: |x| > clear_x или |y| > clear_y — ион удаляется.
#pragma once
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>

namespace ions {

constexpr double R_E = 2.8179403262e-15;     // классический радиус электрона, м
constexpr double R_P = R_E * (0.51099895069 / 938.27208816);   // классический радиус протона r_e·m_e/m_p, м
constexpr double C_LIGHT = 299792458.0;

// splitmix64 + Бокс–Мюллер (без состояния у распределения — как gaussAt ядра)
struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed = 1) : s(seed) {}
    uint64_t next() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform() { return ((next() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
    bool have = false;
    double spare = 0.0;
    double gauss() {
        if (have) { have = false; return spare; }
        double u1 = uniform(), u2 = uniform();
        double r = std::sqrt(-2.0 * std::log(u1)), t = 6.283185307179586 * u2;
        spare = r * std::sin(t); have = true;
        return r * std::cos(t);
    }
};

struct IonPoint {
    // параметры
    double sx = 1e-5, sy = 1e-5, L = 1.0, gamma = 1.0;
    std::vector<double> A, rate;             // сорт: масса (а.е.м.), ионов на метр на электрон за пролёт (σ·n_газа)
    int n_macro = 10;
    double clear_x = 1e-3, clear_y = 1e-3;
    // таблица G на сетке ξ = i·hx, η = j·hy (i < nx, j < ny), x-компонента и y-компонента, по строкам i·ny + j
    int nx = 0, ny = 0;
    double hx = 0.1, hy = 0.1;
    std::vector<double> Gx, Gy;
    // состояние
    std::vector<double> x, y, vx, vy, w;
    std::vector<int> sp;
    double t_last = 0.0;
    bool started = false;
    Rng rng{1};

    void field(double dx, double dy, double& fx, double& fy) const {
        double ax = std::fabs(dx) / sx, ay = std::fabs(dy) / sy;
        double xi = ax / hx, et = ay / hy;
        if (xi >= nx - 1 || et >= ny - 1) {                   // вне таблицы — мультипольный ряд гаусса:
            // F_x − i·F_y = Σ_n (2n−1)!!·D^n / z^{2n+1}, z = x + iy, D = σx² − σy² (⟨z'^{2n}⟩ гаусса)
            std::complex<double> z(dx, dy), iz = 1.0 / z, iz2 = iz * iz, term = iz, sum = iz;
            const double D = sx * sx - sy * sy;
            for (int k = 1; k <= 5; ++k) { term *= D * double(2 * k - 1) * iz2; sum += term; }
            fx = sum.real(); fy = -sum.imag();
            return;
        }
        int i = (int)xi, j = (int)et;
        double a = xi - i, b = et - j;
        auto at = [&](const std::vector<double>& G, int ii, int jj) { return G[(size_t)ii * ny + jj]; };
        double gx = (1 - a) * (1 - b) * at(Gx, i, j) + a * (1 - b) * at(Gx, i + 1, j) + (1 - a) * b * at(Gx, i, j + 1)
                    + a * b * at(Gx, i + 1, j + 1);
        double gy = (1 - a) * (1 - b) * at(Gy, i, j) + a * (1 - b) * at(Gy, i + 1, j) + (1 - a) * b * at(Gy, i, j + 1)
                    + a * b * at(Gy, i + 1, j + 1);
        fx = (dx < 0 ? -gx : gx) / sx;
        fy = (dy < 0 ? -gy : gy) / sy;
    }

    // Пролёт M сгустков (по времени): t — моменты [с], Ne — электронов, xb, yb — центроиды в точке [м];
    // dxp, dyp — удары по центроидам [рад] (прибавляются).
    void pass(int M, const double* t, const double* Ne, const double* xb, const double* yb, double* dxp, double* dyp) {
        if (A.empty()) throw std::runtime_error("ионы: не заданы сорта (A пуст)");
        if (n_macro <= 0) throw std::runtime_error("ионы: n_macro должен быть > 0");
        const double ke = 2.0 * R_E / gamma;
        for (int b = 0; b < M; ++b) {
            if (Ne[b] <= 0.0) continue;
            double dt = started ? t[b] - t_last : 0.0;
            started = true;
            t_last = t[b];
            size_t n = x.size();
            double sx_ = 0.0, sy_ = 0.0;
            const double ki = 2.0 * Ne[b] * R_P * C_LIGHT;
            for (size_t k = 0; k < n; ++k) {
                x[k] += vx[k] * dt; y[k] += vy[k] * dt;
                double fx, fy;
                field(x[k] - xb[b], y[k] - yb[b], fx, fy);
                double kA = ki / A[sp[k]];
                vx[k] -= kA * fx; vy[k] -= kA * fy;
                sx_ += w[k] * fx; sy_ += w[k] * fy;
            }
            dxp[b] += ke * sx_;
            dyp[b] += ke * sy_;
            for (size_t s = 0; s < A.size(); ++s) {
                if (rate[s] <= 0.0) continue;                      // сорт без рождения (пробные ионы в сверках)
                double wt = rate[s] * L * Ne[b] / n_macro;
                for (int m = 0; m < n_macro; ++m) {
                    x.push_back(xb[b] + sx * rng.gauss());
                    y.push_back(yb[b] + sy * rng.gauss());
                    vx.push_back(0.0); vy.push_back(0.0); w.push_back(wt); sp.push_back((int)s);
                }
            }
            // очистка
            size_t q = 0;
            for (size_t k = 0; k < x.size(); ++k) {
                if (std::fabs(x[k]) > clear_x || std::fabs(y[k]) > clear_y) continue;
                x[q] = x[k]; y[q] = y[k]; vx[q] = vx[k]; vy[q] = vy[k]; w[q] = w[k]; sp[q] = sp[k]; ++q;
            }
            x.resize(q); y.resize(q); vx.resize(q); vy.resize(q); w.resize(q); sp.resize(q);
        }
    }

    double total_ions() const { double s = 0; for (double v : w) s += v; return s; }
    void clear() { x.clear(); y.clear(); vx.clear(); vy.clear(); w.clear(); sp.clear(); started = false; }
};

}  // namespace ions
