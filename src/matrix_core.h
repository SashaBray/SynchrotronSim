// matrix_core.h — ФИЗИЧЕСКИЙ ДВИЖОК матричного ядра SynchrotronSim на C++.
//
// Дословный порт локальной физики Python-ядра matrix_tracker.py (симплектический секторный интегратор —
// порт elegant CSBEND integrate_csbend_ordn — + мультипольный кик KQUAD/KSEXT/KOCT + распределённое
// синхротронное излучение). Канонические координаты (x, px, y, py, t, delta): px,py нормированы на p0,
// delta=Δp/p0. Порядок операций сохранён как в Python, чтобы результат совпадал с эталоном
// (matrix_tracker.py) — см. регрессию test_matrix_core_cpp.py. ИСКЛЮЧЕНИЕ (оптимизация скорости):
// секторный дрейф использует ТОЖДЕСТВО сложения углов (asin/sin/cos → sqrt + прекэш sinA/cosA) — физически
// эквивалентно, но не побитово (расхождение ~1e-14/элемент, ~3e-12/оборот кольца; тесты проходят).
//
// Python-ядро остаётся эталоном для разработки/опытов; нововведения переносятся сюда и валидируются.
#pragma once
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <random>
#include <stdexcept>
#include <memory>
#include <algorithm>
#include "lens_field.h"

namespace mc {

// ---- физические константы ПУЧКА (сурогат) — дословно как bip_matrix.py -------------------------
constexpr double C_LIGHT = 299792458.0;
constexpr double ME      = 9.1093837e-31;     // масса электрона, кг
constexpr double E_CH    = 1.602176634e-19;   // элементарный заряд, Кл
constexpr double Q_E     = -E_CH;             // заряд электрона
constexpr double V_BEAM  = 2.967e8;           // скорость сурогатного пучка, м/с (particle_groups.csv)

// q/p0 (опорная жёсткость). Считается ровно как bip_matrix.QP — beta,gamma,p_mom,QP той же формулой.
inline double qp() {
    double beta  = V_BEAM / C_LIGHT;
    double gamma = 1.0 / std::sqrt(1.0 - beta * beta);
    double p_mom = gamma * ME * V_BEAM;
    return Q_E / p_mom;
}

// ---- константы РАДИАЦИИ — как matrix_tracker.py ------------------------------------------------
constexpr double MC2_MEV       = 0.51099895069;              // энергия покоя электрона, МэВ
constexpr double R_E           = 2.8179403262e-15;           // классический радиус электрона, м
constexpr double RAD_K         = 2.0 / 3.0 * R_E;            // rad_coef = (2/3)·r_e·γ³/ρ²
// ЧАСТИЦА пучка: масса m (МэВ) и заряд q (в e, со знаком; электрон −1). Классический радиус r = q²·r_e·m_e/m,
// приведённая комптоновская длина ∝ 1/m ⇒ коэффициенты СИ: классический ×q²·m_e/m, квантовый ×|q|·m_e/m (γ = E/m).
// Нормированные силы магнитов (k = qB/p) — уже для своей частицы; заряд входит в поле сепаратора, удар ВЧ (|q|·V)
// и рассеяние в веществе (|q|). Электрон — по умолчанию; его арифметика бит в бит прежняя.
inline bool isElectronMass(double m) { return m == MC2_MEV; }
// квантовое возбуждение: isr_coef = ISR_K·γ^2.5/|ρ|^1.5 — дословно matrix_tracker._ISR_K
const double ISR_K = R_E * std::sqrt(55.0 / (24.0 * std::sqrt(3.0)) * 137.0359895);
constexpr double YOSHIDA_BETA  = 1.25992104989487316477;     // 2^(1/3) — расщепление Йошиды 4-го порядка
constexpr int    SECTOR_NSLICES = 5;                        // срезов сектор/кик-тела (_nsl_sector, как elegant N_SLICES=5)

// Дробные степени ISR через sqrt, а не std::pow (2026-11-24). pow у mingw-w64 считает на x87, и его последний
// бит зависит от точности x87, которую задаёт ПРОЦЕСС-хозяин: exe MinGW стартует с 64-битной (cw 0x037F),
// Python (MSVC) — с 53-битной (0x027F). Из-за этого ISR сервера и модуля расширения расходились на ~1e-11.
// sqrt на SSE округляется точно по IEEE — результат один в любом процессе (поэтому и у сервера, и у расширения).
inline double pow_1p5(double x)  { return x * std::sqrt(x); }                              // x^1.5
inline double pow_2p5(double x)  { return x * x * std::sqrt(x); }                          // x^2.5
inline double pow_0p75(double x) { double r = std::sqrt(x); return r * std::sqrt(r); }     // x^0.75, x ≥ 0

struct ParticleLost : std::runtime_error {
    explicit ParticleLost(const std::string& m) : std::runtime_error(m) {}
};

struct State { double x, px, y, py, t, delta; };

// Коэффициенты (дрейф, кик) симплектического расщепления Йошиды порядка 2/4/6 — дословно
// matrix_tracker._yoshida (а тот — из elegant integrate_csbend_ordn). Последний кик шага = 0.
struct Yoshida {
    std::vector<double> d, k;
    explicit Yoshida(int order = 4) {
        if (order == 2) { d = {0.5, 0.5}; k = {1.0, 0.0}; return; }
        if (order == 4) {
            double b = YOSHIDA_BETA;
            d = {0.5 / (2 - b), (1 - b) / (2 - b) / 2, (1 - b) / (2 - b) / 2, 0.5 / (2 - b)};
            k = {1.0 / (2 - b), -b / (2 - b), 1.0 / (2 - b), 0.0};
            return;
        }
        if (order == 6) {
            d = {0.39225680523878, 0.5100434119184585, -0.47105338540975655, 0.0687531682525181,
                 0.0687531682525181, -0.47105338540975655, 0.5100434119184585, 0.39225680523878};
            k = {0.784513610477560, 0.235573213359357, -1.17767998417887, 1.3151863206839063,
                 -1.17767998417887, 0.235573213359357, 0.784513610477560, 0.0};
            return;
        }
        throw std::runtime_error("порядок интегрирования — допустимы 2/4/6");
    }
};
using Yoshida4 = Yoshida;   // прежнее имя (порядок 4 по умолчанию)

// ln x для x ∈ (0, 1] — ровно log mingw-w64 (__logl_internal, libmingwex): |x − 1| ≤ 0,29 — fyl2xp1(x − 1), иначе
// fyl2x(x), множитель ln 2 — fldln2, результат x87 округляется в double. Те же команды прямо в коде — без проверок
// класса числа, вызовов и 80-битных пересылок библиотеки (2026-12-05, ускорение ISR). Точность x87 (53 бита у процесса
// Python, 64 у exe) на fyl2x/fyl2xp1 не действует, x − 1 здесь точен (лемма Стербенца) ⇒ один результат в любом
// процессе. Вне MinGW (glibc, UCRT, MSVC) — std::log: там другой log, и поток шума должен остаться прежним.
#if defined(__MINGW32__) && !defined(_UCRT) && (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__)
#define SS_LOG_X87 1
inline double log01_x87(double x) {
    long double r;
    if (std::fabs(x - 1.0) <= 0.29) {                            // 0,29 — порог mingw (константа limit)
        long double t = (long double)(x - 1.0);
        __asm__("fldln2\n\tfxch %%st(1)\n\tfyl2xp1" : "=t"(r) : "0"(t) : "st(7)");
    } else {
        long double t = (long double)x;
        __asm__("fldln2\n\tfxch %%st(1)\n\tfyl2x" : "=t"(r) : "0"(t) : "st(7)");
    }
    return (double)r;
}
// Самопроверка один раз на процесс: log01_x87 ≡ std::log на 4096 точках обеих ветвей (иная сборка libm — молча
// откат на std::log, поток шума прежний).
inline bool log01_x87_ok() {
    static const bool ok = [] {
        std::mt19937_64 g(20261205);
        for (int i = 0; i < 4096; ++i) {
            const uint64_t u = g();
            double x = (i & 1) ? (double)(u >> 11) * 0x1p-53 : 1.0 - (double)(u >> 11) * 0x1p-55;
            if (!(x > 0.0)) x = 0.5;
            const double a = std::log(x), b = log01_x87(x);
            if (std::memcmp(&a, &b, sizeof(double)) != 0) return false;
        }
        return true;
    }();
    return ok;
}
#endif
inline double log01(double x) {
#ifdef SS_LOG_X87
    static const bool fast = log01_x87_ok();
    if (fast) return log01_x87(x);
#endif
    return std::log(x);
}

// Генератор квантового возбуждения: у каждой частицы свой поток (детерминизм при OpenMP).
// Поток — ровно std::normal_distribution<double>{0, 1} libstdc++ над std::mt19937_64 (полярный метод Марсальи из
// bits/random.tcc; generate_canonical<double, 53> у 64-битного генератора — одна выборка u, double(u)/2⁶⁴, ≥ 1 —
// nextafter(1, 0)), записанный здесь без накладных расходов: ln — log01, перевод u в double — без ветвления (две
// точные 32-битные половины, одно округление — то же, что у компилятора). Бит в бит прежний поток (проверено на 10⁸
// чисел четырёх зёрен и 10⁸ логарифмов, в т. ч. при точности x87 53 бита). alignas — свою строку кэша у генераторов
// соседних частиц (вектор генераторов накопления: хвост одного не делит строку с головой другого).
struct alignas(64) IsrRng {
    std::mt19937_64 gen;
    double saved = 0.0;
    bool saved_on = false;
    explicit IsrRng(uint64_t seed) : gen(seed) {}
    double canon() {
        const uint64_t u = gen();
        const double r = ((double)(u >> 32) * 4294967296.0 + (double)(u & 0xFFFFFFFFULL)) * 0x1p-64;
        return r >= 1.0 ? 0x1.fffffffffffffp-1 : r;
    }
    double operator()() {
        double ret;
        if (saved_on) { saved_on = false; ret = saved; }
        else {
            double x, y, r2;
            do {
                x = 2.0 * canon() - 1.0;
                y = 2.0 * canon() - 1.0;
                r2 = x * x + y * y;
            } while (r2 > 1.0 || r2 == 0.0);
            const double mult = std::sqrt(-2 * log01(r2) / r2);
            saved = x * mult; saved_on = true;
            ret = y * mult;
        }
        return ret * 1.0 + 0.0;                                  // ret·σ + μ при σ = 1, μ = 0 (−0 → +0, как было)
    }
};

// Точный дрейф на длину ell (δ-корректный, канонический) — matrix_tracker._drift.
inline State drift(const State& st, double ell) {
    double arg = (1.0 + st.delta) * (1.0 + st.delta) - st.px * st.px - st.py * st.py;
    if (arg <= 0.0) throw ParticleLost("p_perp>p (drift)");
    double ps = std::sqrt(arg);
    return { st.x + ell * st.px / ps, st.px, st.y + ell * st.py / ps, st.py,
             st.t + ell * (1.0 + st.delta) / ps, st.delta };
}

// Нормированное поле (Fx,Fy) комбинированной функции до 4-го порядка — matrix_tracker._csbend_fields.
inline void csbend_fields(double x, double y, double b1, double b2, double b3, double b4, double h,
                          double& Fx, double& Fy) {
    double h2 = h * h, h3 = h2 * h;
    double x2 = x * x, y2 = y * y;
    Fy = (1.0
          + b1 * x + 0.5 * b2 * x2 + (b3 / 6.0) * x2 * x + (b4 / 24.0) * x2 * x2
          + (-(h * b1) / 2.0 - b2 / 2.0) * y2
          + ((h2 * b1) / 2.0 - (h * b2) / 2.0 - b3 / 2.0) * x * y2
          + (-(h3 * b1) / 2.0 + (h2 * b2) / 2.0 - (h * b3) / 4.0 - b4 / 4.0) * x2 * y2
          + ((h3 * b1) / 24.0 - (h2 * b2) / 24.0 + (h * b3) / 12.0 + b4 / 24.0) * y2 * y2);
    Fx = (b1 * y + b2 * x * y + (b3 / 2.0) * x2 * y + (b4 / 6.0) * x2 * x * y
          + ((h2 * b1) / 6.0 - (h * b2) / 6.0 - b3 / 6.0) * y2 * y
          + (-(h3 * b1) / 3.0 + (h2 * b2) / 3.0 - (h * b3) / 6.0 - b4 / 6.0) * x * y2 * y);
}

// КИК-КАРТА ВСТАВНОГО УСТРОЙСТВА (Эллом, формат RADIA; synchrotronsim.kickmap): таблицы в РАДИАНАХ при опорной
// энергии — kx = Kx/(Bρ)², ky = Ky/(Bρ)² (второй порядок), kx1 = Kx1/Bρ (первый, может отсутствовать); строки по
// y, столбцы по x. Удар Δpx = kx/(1+δ) + kx1 на срез (÷nslice), билинейно — как pyAT IdTablePass; вне таблицы
// частица потеряна.
struct KickMapT {
    std::vector<double> x, y, kx, ky, kx1, ky1;
    int nslice = 1;
    bool at(const std::vector<double>& T, double xx, double yy, double& v) const {
        if (!(xx >= x.front() && xx <= x.back() && yy >= y.front() && yy <= y.back())) return false;
        const size_t nx = x.size(), ny = y.size();
        size_t i = (size_t)(std::lower_bound(x.begin(), x.end(), xx) - x.begin());
        size_t j = (size_t)(std::lower_bound(y.begin(), y.end(), yy) - y.begin());
        i = (i == 0) ? 0 : i - 1; if (i > nx - 2) i = nx - 2;
        j = (j == 0) ? 0 : j - 1; if (j > ny - 2) j = ny - 2;
        double tx = (xx - x[i]) / (x[i + 1] - x[i]), ty = (yy - y[j]) / (y[j + 1] - y[j]);
        v = (1.0 - tx) * (1.0 - ty) * T[j * nx + i] + tx * (1.0 - ty) * T[j * nx + i + 1]
            + (1.0 - tx) * ty * T[(j + 1) * nx + i] + tx * ty * T[(j + 1) * nx + i + 1];
        return true;
    }
};

struct Element {
    // ── ГОЛОВА ЭЛЕМЕНТА (2026-12-05, раскладка ради кэша): всё, что диспетчер body() и секторное/киковое тело читают на
    //    каждом проходе, — подряд в начале (прежде эти поля были разбросаны по ~12 строкам кэша килобайтного элемента, а
    //    кольцо с ондуляторами в L3 не помещается). Флаги видов тел (матрица, соленоид, линзы, вещество, сепаратор, 6D
    //    встречный, мультиполь) описаны ниже, у своих параметров. ──
    bool   mat_on = false, solenoid = false, bb6_on = false, lens_on = false, nl_on = false, matter_on = false,
           es_on = false, mp_on = false;
    bool   sector = false;                                // изгиб (dipole/dq) с theta0≠0 → секторный интегратор
    bool   kick   = false;                                // прямой мультиполь (quad/sext/oct)
    int    nsl  = 5;
    int    edge_order = 1;                                // грани изгиба: 1 — линза (elegant по умолчанию), 2 — + TRANSPORT 2-го порядка
    int    qfringe = 0;                                   // края квадруполя (параметр fringe, см. ниже)
    double Leff = 0.0;
    double theta0 = 0, k1 = 0, k1v = 0, k2 = 0, k3 = 0;   // силы по опорной жёсткости
    double ks = 0;                                        // скью-квадрупольный градиент (связь x↔y)
    double hkick = 0;                                     // однородный ГОР. кик корректора, рад (возмущение/коррекция)
    double vkick = 0;                                     // однородный ВЕРТ. кик корректора, рад
    double fse = 0;                                       // ошибка поля изгиба (FSE elegant CSBEND): поле ×(1+fse) при
                                                          // НЕПОДВИЖНОЙ геометрии (рамки, грани) — рассогласование с энергией
    double rad_coef = 0;                                  // распределённое СИ (классическое)
    double isr_coef = 0;                                  // квантовое возбуждение (ISR), нужен IsrRng
    double kEdge1 = 0, kEdge2 = 0;                        // краевые линзы E1/E2 (гор.; верт. без фринджа)
    // ФРИНДЖ (мягкий спад поля, elegant HGAP/FINT): верт. линза грани tg(E−ψ/(1+δ))/ρ, ψ = L_f/ρ·(1+sin²E)/cosE.
    // ψ=0 ⇒ верт. коэффициент = kEdge (жёсткий край, прежнее поведение бит-в-бит). matrix_tracker._edge_kv.
    double edge1 = 0, edge2 = 0, rinv = 0;                // углы граней (рад, знак БД) и 1/ρ (знак по изгибу)
    double psi1 = 0, psi2 = 0;                            // фриндж-поправки углов граней
    double rho0 = 0, h = 0, b1 = 0, b2 = 0, b3 = 0;       // ПРЕКЭШ сектора: ρ, 1/ρ, bₙ=kₙ·ρ (не пересчитывать в цикле)
    double s_slice = 0;                                   // длина среза Leff/nsl (сектор/кик)
    // ПРЕКЭШ коэффициентов поля сектора (csbend_fields при b4 = 0): постоянные элемента — те же выражения от bₙ, h в том
    // же порядке, посчитанные один раз в precache, а не на каждом кике (9 делений на 6, 24, 12, 3 и ~20 умножений на
    // кик; 2026-12-05). Поле — бит-в-бит прежнее (sectorFields ≡ csbend_fields).
    double cy2 = 0, cy3 = 0, cy5 = 0, cy6 = 0, cy7 = 0, cy8 = 0;   // Fy: при x², x³, y², x·y², x²·y², y⁴
    double cx3 = 0, cx5 = 0, cx6 = 0;                             // Fx: при x²·y, y³, x·y³
    std::shared_ptr<const KickMapT> kmap;                 // кик-карта ИД на элементе без поля (KMAP); пусто — нет
    std::vector<double> sinA, cosA;                       // ПРЕКЭШ sin/cos угла стадии dsh/ρ (замена asin/sin/cos в дрейфе)
    Yoshida ys;
    std::vector<double> mpB, mpA;                         // ПРЕКЭШ Kₙ/n!, Jₙ/n! мультиполя (см. mpK ниже)
    // ── остальное: описание, параметры особых тел ──
    std::string kind;
    double lf1 = 0, lf2 = 0;                              // длины спада поля L_f (для пересчёта ψ в setBend)
    int    nsl_box = 40;                                  // срезов «ящика» из БД (n_slices) — для кика корректора
    // ПАРАМЕТРЫ ЭЛЕМЕНТА (таблица element_params, живая команда PARAM; Element::setParam):
    //   соленоид (вид solenoid; флаг solenoid): Bs — продольное поле, Тл; ks = QP·Bs = Bs/(Bρ0) (KS elegant/MAD-X), 1/м;
    //   края квадруполя (любой элемент с K1): fringe — 1 вход, 2 выход, 3 оба (жёсткий край Ли-Уайтинга; qfringe);
    //   матричный элемент (вид matrix; флаг mat_on): C1…C6, R11…R66, T111…T666 — z′ = C + R·z + Σ T_ijk z_j z_k, путь
    //   t += Leff.
    double sol_B = 0.0, sol_ks = 0.0;
    std::vector<double> mC, mR, mT;                       // 6, 36, 216 (mT пуст — без второго порядка)
    //   линза-пучок (вид lens; lens_field.h): lens_K — сила, м (Δp = −K·g·(X·I_x, Y·I_y), X = x − x0; K > 0
    //   фокусирует; нормирована, как поля магнитов: следует за энергией), lens_sx/lens_sy — σ гаусса, м;
    //   lens_prof — 0 гаусс, 1 однородный диск радиуса lens_r2, 2 полое кольцо lens_r1…lens_r2; lens_x0/lens_y0 —
    //   центр, м; lens_sz/lens_z0 — продольная модуляция g(τ) = exp(−(τ−z0)²/2σz²) (замороженный пространственный
    //   заряд; 0 — без модуляции; энергия не меняется — как у Xsuite SpaceChargeBiGaussian);
    //   нелинейная линза Данилова–Нагайцева (вид lens): nl_k — knll, м; nl_c — cnll, м (≡ MAD-X NLLENS).
    //   Длина > 0 — nsl срезов дрейф·удар/nsl·дрейф. Флаги lens_on (lens_K ≠ 0), nl_on (nl_k ≠ 0) — в голове.
    double lens_K = 0, lens_sx = 0, lens_sy = 0, lens_x0 = 0, lens_y0 = 0, lens_r1 = 0, lens_r2 = 0;
    double lens_sz = 0, lens_z0 = 0, nl_k = 0, nl_c = 0;
    int    lens_prof = 0;
    //   вещество (вид matter; MATTER elegant): matter_X0 — радиационная длина, м; matter_t — толщина вещества, м
    //   (< 0 — длина элемента); matter_decay — средняя потеря импульса p → p·exp(−t/X0) (≡ ENERGY_DECAY elegant;
    //   по умолчанию 1); matter_scatter — многократное рассеяние (Хайленд/PDG, по умолчанию 1):
    //   θ0 = 13,6 МэВ/(βcp)·√(t/X0)·(1 + 0,038·ln(t/(X0·β²))), совместно смещение и угол по длине элемента L:
    //   x += L·θ0·(z1/√12 + z2/2), x′ += θ0·z2 (так же y; PDG «plane»). Случайные удары (SCATTER elegant): scat_x,
    //   scat_xp, scat_y, scat_yp, scat_dp — СКО гауссовых добавок. Случайное — только при шуме (rng ≠ nullptr:
    //   режим излучения quantum), средняя потеря — всегда. design_mev_ — опорная энергия (setRadiation). Флаг matter_on
    //   — в голове.
    double matter_X0 = 0, matter_t = -1.0, scat_x = 0, scat_xp = 0, scat_y = 0, scat_yp = 0, scat_dp = 0;
    bool   matter_decay = true, matter_scatter = true;
    double design_mev_ = 0.0;
    double pmass_ = MC2_MEV, pcharge_ = -1.0;             // частица пучка (масса МэВ, заряд в e) — ставит make/ring
    //   matter_dedx — средняя потеря энергии, МэВ на метр толщины (ионизационная, Бете; для адронов и мюонов, у
    //   которых тормозное излучение p → p·e^{−t/X0} неприменимо); > 0 — вместо экспоненты у любой частицы
    double matter_dedx = 0.0;
    //   электростатический сепаратор (вид esep; MAD-X ELSEPARATOR): es_Ex, es_Ey — поле, МВ/м, в рамке элемента
    //   (наклон — креном элемента). Точное решение: p⊥ = p⊥0 + qE·t, p_s = const (цепная линия), края жёсткие
    //   (потенциал φ = −E·r: на входе меняется только p_s, у выхода энергия возвращается — δ прежний). Флаг es_on — в
    //   голове.
    double es_Ex = 0.0, es_Ey = 0.0;
    //   6D встречный пучок (вид lens; Хирата, BBC): bb6_K — сила всего сгустка, м (> 0 — притяжение, как lens_K);
    //   bb6_sx/bb6_sy — σ сильного пучка в точке встречи; bb6_sz — его σz; bb6_n — равнозарядных срезов; bb6_phi —
    //   половина угла пересечения (в плоскости x элемента; наклон — креном), рад; bb6_bx/bb6_by — β* сильного (0 —
    //   без «песочных часов»), bb6_ax/bb6_ay — α*; bb6_x0/bb6_y0 — смещение сильного. Буст → удары по срезам (точка
    //   встречи S = (z* − z_i*)/2, σ(S), удар по энергии из ∂W/∂S) → обратный буст. Симплектично. Флаг bb6_on — в голове.
    double bb6_K = 0, bb6_sx = 0, bb6_sy = 0, bb6_sz = 0, bb6_phi = 0, bb6_bx = 0, bb6_by = 0, bb6_ax = 0,
           bb6_ay = 0, bb6_x0 = 0, bb6_y0 = 0;
    int    bb6_n = 1;
    std::vector<double> bb6_u{0.0};                       // центры срезов в σz, голова первой (gaussSlices)
    // опорная дуга входа элемента от плоскости старта (ставят построители пути: buildPath, placePlanes): внутри
    // пролёта t ядра = t0 + пройденный путь ⇒ запаздывание по пути у линзы τ = t − lens_s − (путь внутри элемента)
    double lens_s = 0.0;
    // МУЛЬТИПОЛИ ПРОИЗВОЛЬНОГО ПОРЯДКА (конвенция MAD-X): Δpx − iΔpy = −L·Σₙ (Kₙ + i·Jₙ)(x + iy)ⁿ/n!.
    // Нормальные 1–3 и скью-квадруполь у толстого элемента СКЛАДЫВАЮТСЯ в k1/k1v, k2, k3, ks (ks = −J₁) —
    // их видят аналитика, описание и живые DK/DK2/DK3/DSK; сюда идёт остальное (K₀, J₀, J₂, J₃, порядки ≥ 4;
    // у элемента нулевой длины — всё, коэффициенты интегральные: тонкий мультиполь). mpK/mpJ — Kₙ/Jₙ,
    // mpB/mpA (в голове) — ПРЕКЭШ Kₙ/n!, Jₙ/n! (PolynomB/A pyAT), mp_on (в голове) — есть ненулевой член (иначе путь
    // бит-в-бит прежний).
    std::vector<double> mpK, mpJ;

    // Сборка из физкоэф. mat_* (B,G,Gv,S,O — суммы обмоток) + Leff + проектной энергии — как Magnet.__init__.
    // order — порядок схемы Йошиды (2/4/6), isr — квантовое возбуждение (только вместе с sr).
    static Element make(const std::string& kind, double Leff, double B, double G, double Gv,
                        double S, double O, double edge1, double edge2, int nsl,
                        double design_mev, bool sr, int order = 4, bool isr = false, int nsl_box = 40,
                        double lf1 = 0.0, double lf2 = 0.0, double mass_mev = MC2_MEV, double charge = -1.0) {
        // nsl < 1: циклы срезов не выполнялись бы — тело молча превращалось в «только края» с нулевым путём
        if (nsl < 1) throw std::runtime_error("элемент «" + kind + "»: число срезов сектор/кик-тела (nsl) должно быть ≥ 1");
        // силы на единицу длины у элемента нулевой длины не действуют (кик-тело — только при Leff > 0): молча не теряем
        if (Leff == 0.0 && (G != 0.0 || Gv != 0.0 || S != 0.0 || O != 0.0))
            throw std::runtime_error("элемент «" + kind + "» нулевой длины с ненулевыми mat_G/mat_Gv/mat_S/mat_O: "
                                     "тонкий мультиполь задаётся таблицей multipoles (интегральные Kₙ, Jₙ)");
        Element e; e.kind = kind; e.Leff = Leff; e.nsl = nsl; e.ys = Yoshida(order); e.nsl_box = nsl_box;
        // ЕДИНАЯ КОНВЕНЦИЯ: все mat_* абсолютные у любого вида (у «dipole» доли mat_B отменены) — matrix_tracker.py
        double b = B, g = G, gv = Gv, s = S, o = O;
        double QP = qp();
        e.k1 = QP * g; e.k1v = QP * gv; e.k2 = QP * s; e.k3 = QP * o;
        e.lf1 = lf1; e.lf2 = lf2;
        e.pmass_ = mass_mev; e.pcharge_ = charge;
        e.setBend(QP * b * Leff, edge1, edge2, design_mev, sr, isr);
        return e;
    }

    // Параметр элемента по ключу (таблица element_params / команда PARAM). Неизвестный ключ или ключ не для этого
    // вида — ошибка (молча не теряем).
    void setParam(const std::string& key, double v) {
        auto idx = [&](size_t from, int n, int& out) -> bool {    // R11…R66 / T111…T666 / C1…C6: цифры 1…6
            out = 0;
            if (key.size() != from + (size_t)n) return false;
            for (int i = 0; i < n; ++i) {
                char c = key[from + i];
                if (c < '1' || c > '6') return false;
                out = out * 6 + (c - '1');
            }
            return true;
        };
        int k = 0;
        if (key == "Bs") {
            if (kind != "solenoid") throw std::runtime_error("параметр Bs — только у соленоида (вид " + kind + ")");
            sol_B = v; sol_ks = qp() * v; solenoid = true; return;
        }
        if (key == "fringe") {
            int f = (int)v;
            if ((double)f != v || f < 0 || f > 3) throw std::runtime_error("fringe: 0, 1 (вход), 2 (выход), 3 (оба)");
            qfringe = f; return;
        }
        if (key == "es_Ex" || key == "es_Ey") {
            if (kind != "esep")
                throw std::runtime_error("параметр " + key + " — только у сепаратора (вид esep, а не " + kind + ")");
            (key == "es_Ex" ? es_Ex : es_Ey) = v;
            es_on = (es_Ex != 0.0 || es_Ey != 0.0);
            return;
        }
        if (key.rfind("matter_", 0) == 0 || key.rfind("scat_", 0) == 0) {
            if (kind != "matter")
                throw std::runtime_error("параметр " + key + " — только у вещества (вид matter, а не " + kind + ")");
            auto flag = [&](bool& f) {
                if (v != 0.0 && v != 1.0) throw std::runtime_error(key + ": 0 или 1");
                f = (v != 0.0);
            };
            if      (key == "matter_X0") matter_X0 = v;
            else if (key == "matter_t") matter_t = v;
            else if (key == "matter_decay") flag(matter_decay);
            else if (key == "matter_scatter") flag(matter_scatter);
            else if (key == "scat_x") scat_x = v;
            else if (key == "scat_xp") scat_xp = v;
            else if (key == "scat_y") scat_y = v;
            else if (key == "scat_yp") scat_yp = v;
            else if (key == "scat_dp") scat_dp = v;
            else if (key == "matter_dedx") matter_dedx = v;
            else throw std::runtime_error("параметр вещества: неизвестный ключ «" + key + "» (matter_X0, matter_t, "
                                          "matter_decay, matter_dedx, matter_scatter, scat_x, scat_xp, scat_y, scat_yp, "
                                          "scat_dp)");
            matter_on = matter_X0 != 0.0 || scat_x != 0.0 || scat_xp != 0.0 || scat_y != 0.0 || scat_yp != 0.0
                        || scat_dp != 0.0 || matter_dedx != 0.0;
            return;
        }
        if (key.rfind("bb6_", 0) == 0) {
            if (kind != "lens")
                throw std::runtime_error("параметр " + key + " — только у линзы (вид lens, а не " + kind + ")");
            if      (key == "bb6_K")   bb6_K = v;
            else if (key == "bb6_sx")  bb6_sx = v;
            else if (key == "bb6_sy")  bb6_sy = v;
            else if (key == "bb6_sz")  bb6_sz = v;
            else if (key == "bb6_phi") bb6_phi = v;
            else if (key == "bb6_bx")  bb6_bx = v;
            else if (key == "bb6_by")  bb6_by = v;
            else if (key == "bb6_ax")  bb6_ax = v;
            else if (key == "bb6_ay")  bb6_ay = v;
            else if (key == "bb6_x0")  bb6_x0 = v;
            else if (key == "bb6_y0")  bb6_y0 = v;
            else if (key == "bb6_n") {
                int n = (int)v;
                if ((double)n != v || n < 1) throw std::runtime_error("bb6_n: целое ≥ 1 (число срезов)");
                bb6_n = n; bb6_u = gaussSlices(n);
            }
            else throw std::runtime_error("параметр 6D встречного пучка: неизвестный ключ «" + key + "» (bb6_K, "
                                          "bb6_sx, bb6_sy, bb6_sz, bb6_n, bb6_phi, bb6_bx, bb6_by, bb6_ax, bb6_ay, "
                                          "bb6_x0, bb6_y0)");
            bb6_on = (bb6_K != 0.0);
            return;
        }
        if (key.rfind("lens_", 0) == 0 || key.rfind("nl_", 0) == 0) {
            if (kind != "lens")
                throw std::runtime_error("параметр " + key + " — только у линзы (вид lens, а не " + kind + ")");
            if      (key == "lens_K")  lens_K = v;
            else if (key == "lens_sx") lens_sx = v;
            else if (key == "lens_sy") lens_sy = v;
            else if (key == "lens_x0") lens_x0 = v;
            else if (key == "lens_y0") lens_y0 = v;
            else if (key == "lens_r1") lens_r1 = v;
            else if (key == "lens_r2") lens_r2 = v;
            else if (key == "lens_sz") lens_sz = v;
            else if (key == "lens_z0") lens_z0 = v;
            else if (key == "lens_prof") {
                int p = (int)v;
                if ((double)p != v || p < 0 || p > 2)
                    throw std::runtime_error("lens_prof: 0 (гаусс), 1 (однородный диск), 2 (полое кольцо)");
                lens_prof = p;
            }
            else if (key == "nl_k") nl_k = v;
            else if (key == "nl_c") nl_c = v;
            else throw std::runtime_error("параметр линзы: неизвестный ключ «" + key + "» (lens_K, lens_sx, lens_sy, "
                                          "lens_x0, lens_y0, lens_prof, lens_r1, lens_r2, lens_sz, lens_z0, nl_k, nl_c)");
            lens_on = (lens_K != 0.0); nl_on = (nl_k != 0.0);
            return;
        }
        if (key[0] == 'C' || key[0] == 'R' || key[0] == 'T') {
            if (kind != "matrix") throw std::runtime_error("параметр " + key + " — только у матричного элемента");
            initMatrix();
            if (key[0] == 'C' && idx(1, 1, k)) { mC[k] = v; return; }
            if (key[0] == 'R' && idx(1, 2, k)) {
                int i = k / 6, j = k % 6;
                if (j == 4 && v != (i == 4 ? 1.0 : 0.0))
                    throw std::runtime_error("матричный элемент: R" + std::to_string(i + 1) + "5 — зависимость от "
                                             "продольной координаты не поддержана (R55 = 1, Ri5 = 0)");
                mR[k] = v; return;
            }
            if (key[0] == 'T' && idx(1, 3, k)) {
                if (k % 6 == 4 || (k / 6) % 6 == 4)
                    throw std::runtime_error("матричный элемент: T с продольной координатой (j или k = 5) не поддержан");
                if (mT.empty()) mT.assign(216, 0.0);
                mT[k] = v; return;
            }
        }
        throw std::runtime_error("параметр элемента: неизвестный ключ «" + key + "» (Bs, fringe, C1…C6, R11…R66, "
                                 "T111…T666, lens_*, nl_*)");
    }
    // Согласованность параметров (после установки всех ключей элемента и после каждой живой команды): линза с силой —
    // σ гаусса > 0 / радиусы профиля; НЛ-линза — cnll > 0. В теле не проверяется (бросок из цикла трекинга).
    void checkParams() const {
        // края квадруполя (Ли-Уайтинг) применяет только кик-тело; секторное тело их не знает — молча не теряем
        if (qfringe != 0 && sector)
            throw std::runtime_error("fringe: жёсткие края квадруполя — только у прямого элемента (кик-тело); "
                                     "у секторного изгиба с K1 не поддержаны");
        if (lens_on) {
            if (lens_prof == 0 && !(lens_sx > 0.0 && lens_sy > 0.0))
                throw std::runtime_error("линза: σx, σy гаусса (lens_sx, lens_sy) должны быть > 0 — задайте их до силы");
            if (lens_prof != 0 && (!(lens_r2 > 0.0) || (lens_prof == 2 && !(lens_r1 >= 0.0 && lens_r1 < lens_r2))))
                throw std::runtime_error("линза: радиусы профиля — 0 ≤ lens_r1 < lens_r2");
        }
        if (nl_on && !(nl_c > 0.0)) throw std::runtime_error("НЛ-линза: nl_c (cnll) должен быть > 0");
        if (bb6_on) {
            if (!(bb6_sx > 0.0 && bb6_sy > 0.0))
                throw std::runtime_error("6D встречный: σ сильного пучка bb6_sx, bb6_sy > 0 — задайте их до силы");
            if (!(bb6_sz >= 0.0) || !(bb6_bx >= 0.0) || !(bb6_by >= 0.0))
                throw std::runtime_error("6D встречный: bb6_sz, bb6_bx, bb6_by ≥ 0");
            if (!(std::fabs(bb6_phi) < 1.5707963267948966))
                throw std::runtime_error("6D встречный: |bb6_phi| < π/2");
            if (lens_on || nl_on)
                throw std::runtime_error("6D встречный и линза lens_*/nl_* на одном элементе — разделите элементы");
        }
        if (matter_on) {
            if (matter_X0 < 0.0) throw std::runtime_error("вещество: радиационная длина matter_X0 ≥ 0 (0 — нет вещества)");
            if (scat_x < 0 || scat_xp < 0 || scat_y < 0 || scat_yp < 0 || scat_dp < 0)
                throw std::runtime_error("случайные удары: СКО scat_* ≥ 0");
            if (matter_dedx < 0.0) throw std::runtime_error("вещество: matter_dedx ≥ 0 (МэВ/м)");
            if (matter_X0 > 0.0 && matter_decay && matter_dedx == 0.0 && !isElectronMass(pmass_))
                throw std::runtime_error("вещество: потеря p·e^{−t/X0} (тормозное) — только у e±; для этой частицы "
                                         "задайте matter_dedx (ионизационная, МэВ/м) или matter_decay = 0");
        }
    }
    void initMatrix() {
        if (mat_on) return;
        mat_on = true; mC.assign(6, 0.0); mR.assign(36, 0.0);
        for (int i = 0; i < 6; ++i) mR[i * 6 + i] = 1.0;
    }

    // Добавить Δ к мультиполю порядка n (MAD-X: нормальный Kₙ или скью Jₙ, на единицу длины; у Leff = 0 —
    // интегральный). Свёртка в k1/k2/k3/ks у толстого элемента — см. mpK; прекэш заново (флаг кик-тела).
    // Тот же путь у сборки (buildLineFrom) и у живых команд DMN<n>/DMS<n> — matrix_tracker.Magnet.add_multipole.
    void addMultipole(int n, bool skew, double v) {
        if (n < 0) throw std::runtime_error("мультиполь: порядок должен быть ≥ 0");
        if (Leff > 0.0 && !skew && n == 1) { k1 += v; k1v += v; }
        else if (Leff > 0.0 && !skew && n == 2) k2 += v;
        else if (Leff > 0.0 && !skew && n == 3) k3 += v;
        else if (Leff > 0.0 && skew && n == 1) ks -= v;
        else {
            if ((int)mpK.size() <= n) { mpK.resize(n + 1, 0.0); mpJ.resize(n + 1, 0.0); }
            (skew ? mpJ : mpK)[n] += v;
        }
        precache();
    }
    // Полный спектр порядка n (свёрнутые k1/k2/k3/ks + полином) — для описания и ручек.
    double multipole(int n, bool skew) const {
        double p = (n < (int)mpK.size()) ? (skew ? mpJ : mpK)[n] : 0.0;
        if (Leff > 0.0) {
            if (!skew && n == 1) return k1 + p;
            if (!skew && n == 2) return k2 + p;
            if (!skew && n == 3) return k3 + p;
            if (skew && n == 1) return -ks + p;
        }
        return p;
    }
    // S = Σ (Bₙ + i·Aₙ)(x + iy)ⁿ схемой Горнера (как strthinkick pyAT); вещественная арифметика в том же
    // порядке, что matrix_tracker._mpoly (бит-в-бит).
    void mpoly(double x, double y, double& re, double& im) const {
        const int N = (int)mpB.size() - 1;
        re = mpB[N]; im = mpA[N];
        for (int n = N - 1; n >= 0; --n) {
            double tr = re * x - im * y + mpB[n];
            im = im * x + re * y + mpA[n];
            re = tr;
        }
    }

    // Угол изгиба и углы граней → всё производное (1/ρ, краевые линзы, фриндж ψ, сектор/кик, прекэш, СИ).
    // Единый путь для make и для масштаба на ходу (BSCALE: живой зазор ондулятора — поле полюсов ∝ K):
    // с исходными θ/E даёт бит-в-бит тот же элемент. θ=0 у изгиба ⇒ не сектор (тело — дрейф/ящик).
    void setBend(double theta, double e1, double e2, double design_mev, bool sr, bool isr) {
        theta0 = theta;
        double r = (Leff > 0) ? theta0 / Leff : 0.0;
        kEdge1 = std::tan(e1) * r;
        kEdge2 = std::tan(e2) * r;
        edge1 = e1; edge2 = e2; rinv = r;
        psi1 = fringe_psi(lf1, e1, r);
        psi2 = fringe_psi(lf2, e2, r);
        sector = (kind == "dipole" || kind == "dq") && std::fabs(theta0) > 0.0;
        precache();                                                  // флаг kick (по полю, не по виду) + прекэш
        setRadiation(design_mev, sr, isr);
    }

    // Коэффициенты СИ изгиба при опорной энергии design_mev (МэВ): классическое ∝ γ³/ρ², квантовое ∝ γ^2.5/|ρ|^1.5.
    // Отдельно от setBend — для подъёма энергии на ходу (RingModel::setEnergy): та же арифметика ⇒ кольцо,
    // переведённое на энергию E, бит-в-бит равно собранному сразу на E.
    void setRadiation(double design_mev, bool sr, bool isr) {
        rad_coef = 0.0; isr_coef = 0.0; design_mev_ = design_mev;
        if (sector && sr) {                                          // распределённое СИ (классическое)
            const double m = pmass_;
            double gamma = std::sqrt(design_mev * design_mev + m * m) / m;   // design — p0c
            rad_coef = RAD_K * gamma * gamma * gamma / (rho0 * rho0);
            if (isr) isr_coef = ISR_K * pow_2p5(gamma) / pow_1p5(std::fabs(rho0));
            if (!(isElectronMass(m) && std::fabs(pcharge_) == 1.0)) {       // не электрон: r ∝ q²/m, ƛ ∝ 1/m
                const double rm = MC2_MEV / m;
                // потеря импульса Δp/p = −rad_coef·L (формула elegant, выведена при β = 1) даёт ΔE ∝ β²γ⁴; точная
                // (Лармор за время пролёта L/βc) — β³γ⁴ ⇒ ×β0 (у электрона β0 ≈ 1 − 1/2γ², формула прежняя)
                const double b0 = design_mev / std::sqrt(design_mev * design_mev + m * m);
                rad_coef *= pcharge_ * pcharge_ * rm * b0;
                isr_coef *= std::fabs(pcharge_) * rm;
            }
        }
    }

    // ψ = L_f·(1/ρ)·(1+sin²E)/cos E (matrix_tracker._fringe_psi); L_f=0 или прямой элемент ⇒ 0.
    static double fringe_psi(double lf, double edge, double rinv) {
        if (lf == 0.0 || rinv == 0.0) return 0.0;
        double s = std::sin(edge);
        return lf * rinv * (1.0 + s * s) / std::cos(edge);
    }
    // Верт. коэффициент краевой линзы: tg(E − ψ/(1+δ))/ρ; ψ=0 ⇒ kE (без пересчёта tg) — matrix_tracker._edge_kv.
    double edge_kv(double edge, double psi, double kE, double d) const {
        return psi != 0.0 ? std::tan(edge - psi / (1.0 + d)) * rinv : kE;
    }

    // ПРЕКЭШ сектора (ρ, 1/ρ, bₙ, sin/cos стадий) — пересчитывается и у срезов изгиба (_bend_slices).
    // Флаг kick — ПО ПОЛЮ, а не по виду: любой не-изгиб с мультиполями (квад/секступоль/октуполь, в т.ч. kicker
    // или dq с θ0=0) идёт симплектическим кик-телом (matrix_tracker.kick_sector). Пересчёт здесь ⇒ возмущения
    // DK/DK2/DK3/DSK на элементе с нулевым полем тоже действуют (раньше флаг замерзал при сборке).
    void precache() {
        mp_on = false;
        mpB.assign(mpK.size(), 0.0); mpA.assign(mpK.size(), 0.0);
        double fact = 1.0;
        for (size_t n = 0; n < mpK.size(); ++n) {                    // Bₙ = Kₙ/n!, Aₙ = Jₙ/n!
            if (n > 0) fact *= (double)n;
            mpB[n] = mpK[n] / fact; mpA[n] = mpJ[n] / fact;
            if (mpK[n] != 0.0 || mpJ[n] != 0.0) mp_on = true;
        }
        if (!mp_on) { mpB.clear(); mpA.clear(); }
        if (!sector) kick = Leff > 0.0 && (k1 != 0.0 || k1v != 0.0 || k2 != 0.0 || k3 != 0.0 || ks != 0.0 || mp_on);
        if (sector || kick) s_slice = Leff / nsl;
        if (sector) {
            if (theta0 == 0.0) throw std::runtime_error("секторный изгиб: theta0 = 0 (нулевой угол при ненулевой длине)");
            rho0 = -Leff / theta0; h = 1.0 / rho0;                   // ρ>0 (конвенция elegant)
            b1 = k1 * rho0; b2 = k2 * rho0; b3 = k3 * rho0;
            {                                                        // коэффициенты csbend_fields (b4 = 0) — дословно
                const double b4 = 0.0, h2 = h * h, h3 = h2 * h;
                cy2 = 0.5 * b2; cy3 = b3 / 6.0;
                cy5 = -(h * b1) / 2.0 - b2 / 2.0;
                cy6 = (h2 * b1) / 2.0 - (h * b2) / 2.0 - b3 / 2.0;
                cy7 = -(h3 * b1) / 2.0 + (h2 * b2) / 2.0 - (h * b3) / 4.0 - b4 / 4.0;
                cy8 = (h3 * b1) / 24.0 - (h2 * b2) / 24.0 + (h * b3) / 12.0 + b4 / 24.0;
                cx3 = b3 / 2.0;
                cx5 = (h2 * b1) / 6.0 - (h * b2) / 6.0 - b3 / 6.0;
                cx6 = -(h3 * b1) / 3.0 + (h2 * b2) / 3.0 - (h * b3) / 6.0 - b4 / 6.0;
            }
            sinA.assign(ys.d.size(), 0.0); cosA.assign(ys.d.size(), 0.0);
            for (size_t j = 0; j < ys.d.size(); ++j) {              // sin/cos угла стадии a=dsh/ρ=s·d[j]/ρ (постоянно)
                double a = s_slice * ys.d[j] / rho0;
                sinA[j] = std::sin(a); cosA[j] = std::cos(a);
            }
        }
    }

    // Диспетчер тела: изгиб → секторный интегратор; прямой мультиполь → кик; корректор с киком → «ящик»
    // (дрейф–кик–дрейф, n_slices из БД — как box-тело matrix_tracker для θ0 у неизгибающего); иначе дрейф.
    // Элемент кик-карты: nslice раз [дрейф ℓ/2 → удар/n → дрейф ℓ/2], ℓ = Leff/nslice (= kickmap.apply).
    State body_kickmap(const State& st) const {
        const KickMapT& K = *kmap;
        const int n = K.nslice; const double l = Leff / n;
        State p = st;
        for (int i = 0; i < n; ++i) {
            p = drift(p, l / 2.0);
            double ax, ay, bx = 0.0, by = 0.0;
            if (!K.at(K.kx, p.x, p.y, ax) || !K.at(K.ky, p.x, p.y, ay)) throw ParticleLost("kick map: вне таблицы");
            if (!K.kx1.empty()) { K.at(K.kx1, p.x, p.y, bx); K.at(K.ky1, p.x, p.y, by); }
            p.px += (ax / (1.0 + p.delta) + bx) / n;
            p.py += (ay / (1.0 + p.delta) + by) / n;
            // корректор под картой: кик коррекции hkick/vkick и статический θ0 — распределённо, как body_kicker
            // (раньше карта их молча съедала); нулевые — путь бит-в-бит прежний
            if (hkick != 0.0 || theta0 != 0.0) p.px += (hkick + theta0) / n;
            if (vkick != 0.0) p.py += vkick / n;
            p = drift(p, l / 2.0);
        }
        return p;
    }

    // Карта действует, пока у элемента нет поля: вернули полю полюса (снят BSCALE 0) — тело снова полюс, карта ждёт.
    // Кик коррекции hkick/vkick у тел со своей физикой (матрица, соленоид, линзы, вещество, сепаратор) — на выходе
    // тела, как у секторного изгиба (раньше KICK/VKICK на таких элементах принимались и молча не действовали).
    // Нулевые кики — состояние не трогается (бит-в-бит прежнее).
    State withKick(State o) const {
        if (hkick != 0.0) o.px += hkick;
        if (vkick != 0.0) o.py += vkick;
        return o;
    }

    State body(const State& st, IsrRng* rng = nullptr) const {
        if (mat_on) return withKick(body_matrix(st));
        if (solenoid) return withKick(body_solenoid(st));
        if (bb6_on) return withKick(body_bb6(st));
        if (lens_on || nl_on) return withKick(body_lens(st));
        if (matter_on) return withKick(body_matter(st, rng));
        if (es_on) return withKick(body_esep(st));
        if (mp_on && Leff == 0.0) return body_thin(st);
        if (kmap && !sector && !kick) return body_kickmap(st);
        // полевой-свободный корректор (kind=kicker) — отдельным путём дрейф–кик–дрейф: кик коррекции hkick/vkick
        // и/или статический θ0 прямого элемента (mat_B у kicker), как box-тело matrix_tracker
        if ((hkick != 0.0 || vkick != 0.0 || theta0 != 0.0) && !kick && !sector) return body_kicker(st);
        State out = sector ? body_sector(st, rng) : (kick ? body_kick(st) : drift(st, Leff));
        // hkick/vkick на ИЗГИБЕ = доп. дипольный кик на выходе (отклик орбиты на сдвиг/ошибку поля в orbit_infer;
        // срезы изгиба несут его только на последнем — buildPieces). У прямого полевого элемента (кик-тело) он
        // распределён по длине внутри body_kick — как b0 = θ0/L у Python-эталона (ra.kicked) и как у «ящика»
        // корректора: иначе корректор с киком при ЛЮБОМ ks ≠ 0 перескакивал с распределённого кика на кик на
        // выходе (сдвиг θ·L/2 — 0,7 мкм на 10 мкрад — менял орбиту в секступолях и связь).
        if (sector && (hkick != 0.0 || vkick != 0.0)) { out.px += hkick; out.py += vkick; }
        return out;
    }

private:
    // Секторный интегратор изгиба (+ классическое СИ) — matrix_tracker._body_sector_symplectic.
    // ГРАНЬ ВТОРОГО ПОРЯДКА (edge_order ≥ 2) — elegant apply_edge_effects (EDGE_ORDER=2, матрица TRANSPORT
    // Кэри/Брауна; та же, что у MAD-X): в декартовых наклонах грани x′ = px/pz, ρ = (1+δ)ρ0, поле n = −K1/h².
    // Первый порядок — РОВНО коэффициенты ядра (kE по x, kv по y с фринджем), так что линейная часть прежняя;
    // поверх — T111…T441, в т.ч. T432·x′·y: грань видна под углом E − x′ ⇒ вертикальная фокусировка ∝ δ (член,
    // которого нет у линзы первого порядка; MAD-X и pyAT Exact его учитывают). Обратный изгиб (h < 0) —
    // зеркалом x → −x, как elegant (угол > 0, e1 → −e1). which = −1 — вход, +1 — выход. Не симплектична в 3-м
    // порядке (как у elegant).
    // fs = 1 + fse: поле ×fs при неподвижной геометрии ≡ номинальная грань для импульса (1+δ)/fs — кривизна
    // траектории ×fs, tg E и n = −K1/h² прежние (kE, kv приходят уже ×fs). Так у elegant (ρ_actual): совпадение
    // до 1e-17; fs = 1 — бит-в-бит прежнее.
    void applyEdge2(double& x, double& px, double& y, double& py, double d, double kE, double kv, int which,
                    double fs = 1.0) const {
        const double sg = (h < 0.0) ? -1.0 : 1.0;
        const double ha0 = std::fabs(h), ha = ha0 * fs;
        if (ha == 0.0) return;
        double pz2 = (1.0 + d) * (1.0 + d) - px * px - py * py;
        if (pz2 <= 0.0) throw ParticleLost("sector edge: p_perp>p");
        double pz = std::sqrt(pz2);
        double x0 = sg * x, xp0 = sg * px / pz, y0 = y, yp0 = py / pz;
        double hh = ha / (1.0 + d);                                  // кривизна траектории с импульсом
        double t = kE / ha, t2 = t * t, s2 = 1.0 + t2;               // tg и sec² угла грани (из kE = tg E·h)
        double n = -k1 / (ha0 * ha0);                                // показатель спада поля (номинальный)
        double e = (double)which, h2 = hh * hh;
        double R21 = kE / (1.0 + d), R43 = -kv / (1.0 + d);          // = h_δ·tgE и −h_δ·tg(E − ψ) ядра
        double T111 = e * hh / 2.0 * t2, T133 = -e * hh / 2.0 * s2;
        double T211 = (which == -1) ? -n * h2 * t : -h2 * (n + t2 / 2.0) * t;
        double T221 = -e * hh * t2, T331 = T221, T441 = -T331;
        double T233 = (which == -1) ? h2 * (n + 0.5 + t2) * t : h2 * (n - t2 / 2.0) * t;
        double T243 = e * hh * t2, T432 = e * hh * s2;
        double T431 = h2 * (2.0 * n + (which == 1 ? s2 : 0.0)) * t;
        double xn  = x0 + T111 * x0 * x0 + T133 * y0 * y0;
        double xpn = xp0 + R21 * x0 + T211 * x0 * x0 + T221 * x0 * xp0 + T233 * y0 * y0 + T243 * y0 * yp0;
        double yn  = y0 + T331 * x0 * y0;
        double ypn = yp0 + R43 * y0 + T441 * yp0 * x0 + T431 * x0 * y0 + T432 * xp0 * y0;
        double q = std::sqrt(1.0 + xpn * xpn + ypn * ypn);
        x = sg * xn; px = sg * (1.0 + d) * xpn / q; y = yn; py = (1.0 + d) * ypn / q;
    }

    // Поле сектора = csbend_fields(x, y, b1, b2, b3, 0, h) с коэффициентами из прекэша (cy*/cx*): те же слагаемые, те
    // же умножения в том же порядке (члены b4 — нулевые умножения, как прежде) ⇒ бит-в-бит.
    void sectorFields(double x, double y, double& Fx, double& Fy) const {
        const double b4 = 0.0;
        const double x2 = x * x, y2 = y * y;
        Fy = (1.0
              + b1 * x + cy2 * x2 + cy3 * x2 * x + (b4 / 24.0) * x2 * x2
              + cy5 * y2
              + cy6 * x * y2
              + cy7 * x2 * y2
              + cy8 * y2 * y2);
        Fx = (b1 * y + b2 * x * y + cx3 * x2 * y + (b4 / 6.0) * x2 * x * y
              + cx5 * y2 * y
              + cx6 * x * y2 * y);
    }

    State body_sector(const State& st, IsrRng* rng) const {
        double x = st.x, px = st.px, y = st.y, py = st.py, t = st.t, d = st.delta;
                                                   // rho0/h/b1..b3/s_slice/cy*/cx* — ПРЕКЭШ (precache), не пересчёт
        int N = nsl; double s = s_slice;
        const double fs = 1.0 + fse;               // FSE: поле (и краевые линзы — ∝ 1/ρ поля) ×(1+fse), геометрия та же
        if (fse != 0.0) {
            double kE = kEdge1 * fs, kv = edge_kv(edge1, psi1 * fs, kEdge1, d) * fs;
            if (edge_order >= 2) applyEdge2(x, px, y, py, d, kE, kv, -1, fs);
            else { px += kE * x; py -= kv * y; }
        } else if (edge_order >= 2) {
            applyEdge2(x, px, y, py, d, kEdge1, edge_kv(edge1, psi1, kEdge1, d), -1);
        } else {
            px += kEdge1 * x;                      // вход: краевой фокус E1 (+ фриндж ψ1 по вертикали)
            py -= edge_kv(edge1, psi1, kEdge1, d) * y;
        }
        double X = x, QX = px, Y = y, QY = py, DP = d;
        double dist = 0.0;
        const int J = (int)ys.d.size();
        const double ds_isr = Leff / (N * std::max(1, J - 1));       // длина под-шага ISR (nSubsteps−1, как elegant)
        // ШУМ ISR НА КИК ВПЕРЁД (2026-12-05): гауссово число следующего кика тянется в начале текущего шага — генератор от
        // состояния частицы не зависит, и процессор считает его параллельно длинной цепочке sqrt/делений дрейфа и кика
        // (раньше цепочка ждала генератор в конце каждого кика). Порядок и число выборок прежние: K = N·(киков на срез),
        // i-й кик берёт i-ю ⇒ бит-в-бит. Лишние выборки бывают только у частицы, потерянной внутри тела, — её поток
        // дальше не используется.
        const bool isr_on = isr_coef != 0.0 && rng;
        long isr_left = 0; double z_next = 0.0;
        if (isr_on) {
            int nk = 0; while (nk < J && ys.k[nk] != 0.0) ++nk;          // киков на срез (до первого нулевого)
            isr_left = (long)N * nk;
            if (isr_left > 0) z_next = (*rng)();
        }
        // f = √((1+DP)² − QY²) дрейфа зависит только от DP и QY, а их меняет лишь кик: у двух дрейфов подряд (стык срезов
        // — последний дрейф среза и первый следующего) f тот же — берём посчитанный (2026-12-05; то же значение ⇒ бит-в-бит).
        double f_last = 0.0; bool f_ok = false;
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < J; ++j) {
                double z = 0.0;                                       // шум этого кика (если он есть)
                if (isr_on && ys.k[j] != 0.0) { z = z_next; if (--isr_left > 0) z_next = (*rng)(); }
                // -- точный секторный ДРЕЙФ (по кругу); asin/sin/cos → sqrt + сложение углов (прекэш sinA/cosA[j])
                double f;
                if (f_ok) f = f_last;
                else {
                    f = (1.0 + DP) * (1.0 + DP) - QY * QY;
                    if (f <= 0.0) throw ParticleLost("sector: p_perp>p (drift)");
                    f = std::sqrt(f);
                    f_last = f; f_ok = true;
                }
                double sin_phi = QX / f;                              // φ=asin(QX/f)∈[−π/2,π/2]
                if (std::fabs(sin_phi) > 1.0) throw ParticleLost("sector: |QX/f|>1 (drift)");
                double cos_phi = std::sqrt(1.0 - sin_phi * sin_phi);  // =cos(asin(QX/f))
                double sine = sinA[j] * cos_phi + cosA[j] * sin_phi;  // sin(dsh/ρ+φ) — тождество сложения
                double cosi = cosA[j] * cos_phi - sinA[j] * sin_phi;  // cos(dsh/ρ+φ)
                if (cosi == 0.0) throw ParticleLost("sector: cos=0 (drift)");
                QX = f * sine;
                double factor = (rho0 + X) * cos_phi / f * (sine / cosi - sin_phi / cos_phi);
                Y += QY * factor;
                dist += factor * (1.0 + DP);
                double fr = cos_phi / cosi;
                X = rho0 * (fr - 1.0) + fr * X;
                if (ys.k[j] == 0.0) break;
                f_ok = false;                              // кик меняет QY (и DP при излучении)
                double ds = s * ys.k[j];           // -- КИК поля с фактором кривизны (1+X/ρ) --
                double Fx, Fy; sectorFields(X, Y, Fx, Fy);
                if (ks != 0.0) { Fy += rho0 * ks * Y; Fx -= rho0 * ks * X; }   // скью-квадруполь (= кик-тело)
                if (mp_on) {                                  // полином MAD-X (без поправок кривизны, как pyAT)
                    double re, im; mpoly(X, Y, re, im);
                    Fy += rho0 * re; Fx += rho0 * im;
                }
                if (fse != 0.0) { Fx *= fs; Fy *= fs; }
                QX += -ds * (1.0 + X / rho0) * Fy / rho0;
                QY +=  ds * (1.0 + X / rho0) * Fx / rho0;
                if (rad_coef != 0.0 || isr_coef != 0.0) {   // -- РАДИАЦИЯ: классическая + квантовая --
                    double denom = (1.0 + DP) * (1.0 + DP) - QX * QX - QY * QY;
                    if (denom <= 0.0) throw ParticleLost("sector: p_perp>p (radiation)");
                    double ff = (1.0 + X / rho0) / std::sqrt(denom);
                    double xp = QX * ff, yp = QY * ff;
                    double ds_factor = std::sqrt((1.0 + X / rho0) * (1.0 + X / rho0) + xp * xp + yp * yp);
                    double F2 = Fx * Fx + Fy * Fy;
                    double delta_factor = (1.0 + DP) * (1.0 + DP);
                    QX /= (1.0 + DP); QY /= (1.0 + DP);           // канонич. → наклон
                    if (rad_coef != 0.0) DP -= rad_coef * delta_factor * F2 * ds * ds_factor;
                    if (isr_on)                                   // квантовый скачок энергии (гауссов шум z — выше)
                        DP -= isr_coef * delta_factor * pow_0p75(F2)
                              * std::sqrt(ds_isr * ds_factor) * z;
                    QX *= (1.0 + DP); QY *= (1.0 + DP);           // наклон → канонич. при новой энергии
                }
            }
        }
        x = X; px = QX; y = Y; py = QY; d = DP;
        if (fse != 0.0) {
            double kE = kEdge2 * fs, kv = edge_kv(edge2, psi2 * fs, kEdge2, d) * fs;
            if (edge_order >= 2) applyEdge2(x, px, y, py, d, kE, kv, +1, fs);
            else { px += kE * x; py -= kv * y; }
        } else if (edge_order >= 2) {
            applyEdge2(x, px, y, py, d, kEdge2, edge_kv(edge2, psi2, kEdge2, d), +1);
        } else {
            px += kEdge2 * x;                      // выход: краевой фокус E2 (δ — после излучения, как elegant)
            py -= edge_kv(edge2, psi2, kEdge2, d) * y;
        }
        return { x, px, y, py, t + dist, d };
    }

    // Корректор (кик θ у неизгибающего элемента) — box-тело matrix_tracker при θ0≠0 и нулевых мультиполях:
    // n_slices раз дрейф(ds/2) → кик θ/N → дрейф(ds/2). θ0 — статический (mat_B), hkick/vkick — коррекция.
    State body_kicker(const State& st) const {
        State p = st;
        int N = nsl_box; double ds = Leff / N;
        for (int i = 0; i < N; ++i) {
            p = drift(p, ds / 2.0);
            p.px += (hkick + theta0) / N; p.py += vkick / N;
            p = drift(p, ds / 2.0);
        }
        return p;
    }

    // СОЛЕНОИД — точное решение в канонических координатах (жёсткий край входит сам: канонический импульс
    // непрерывен на границе). k = ks/2; кинетический поперечный импульс π = (px + k·y, py − k·x) вращается с
    // частотой 2k/p_z, p_z = √((1+δ)² − π²) сохраняется; путь t += L·(1+δ)/p_z. k = 0 — дрейф.
    State body_solenoid(const State& st) const {
        const double k = 0.5 * sol_ks, L = Leff, P = 1.0 + st.delta;
        if (k == 0.0) return drift(st, L);
        double pix = st.px + k * st.y, piy = st.py - k * st.x;
        double arg = P * P - pix * pix - piy * piy;
        if (arg <= 0.0) throw ParticleLost("p_perp>p (solenoid)");
        double pz = std::sqrt(arg);
        double phi = 2.0 * k * L / pz, c = std::cos(phi), s = std::sin(phi);
        double x = st.x + (pix * s + piy * (1.0 - c)) / (2.0 * k);
        double y = st.y + (piy * s - pix * (1.0 - c)) / (2.0 * k);
        double pix1 = pix * c + piy * s, piy1 = piy * c - pix * s;
        return { x, pix1 - k * y, y, piy1 + k * x, st.t + L * P / pz, st.delta };
    }

    // МАТРИЧНЫЙ ЭЛЕМЕНТ: z′ = C + R·z + Σ T_ijk z_j z_k по (x, px, y, py, δ) — без продольной координаты (её
    // столбцы запрещены в setParam); путь t′ = t + Leff + C5 + Σ R5j z_j + T5jk. Симплектичность — на совести
    // задающего (как EMATRIX elegant, MATRIX MAD-X).
    State body_matrix(const State& st) const {
        const double z[6] = { st.x, st.px, st.y, st.py, 0.0, st.delta };
        double o[6];
        for (int i = 0; i < 6; ++i) {
            double v = mC[i];
            for (int j = 0; j < 6; ++j) if (j != 4) v += mR[i * 6 + j] * z[j];
            if (!mT.empty())
                for (int j = 0; j < 6; ++j) for (int q = 0; q < 6; ++q) v += mT[(i * 6 + j) * 6 + q] * z[j] * z[q];
            o[i] = v;
        }
        return { o[0], o[1], o[2], o[3], st.t + Leff + o[4], o[5] };
    }

    // Край квадруполя «жёсткий» (Ли-Уайтинг; Форест «Beam Dynamics», с. 390; pyAT QuadFringePassP/N): sgn = +1 —
    // вход, −1 — выход; u = sgn·K1/(12(1+δ)). Чисто нелинейный (3-й порядок): линейная оптика не меняется.
    void quadFringe(State& p, double sgn) const {
        if (p.delta <= -1.0) throw ParticleLost("квадрупольный край: частица с нулевым импульсом");
        const double u = sgn * k1 / (12.0 * (1.0 + p.delta));
        const double x2 = p.x * p.x, y2 = p.y * p.y, xy = p.x * p.y;
        const double gx = u * (x2 + 3.0 * y2) * p.x, gy = u * (y2 + 3.0 * x2) * p.y;
        const double dpx = 3.0 * u * (2.0 * xy * p.py - (x2 + y2) * p.px);
        const double dpy = 3.0 * u * (2.0 * xy * p.px - (x2 + y2) * p.py);
        p.t -= (gy * p.py - gx * p.px) / (1.0 + p.delta);
        p.x += gx; p.y -= gy;
        p.px += dpx; p.py -= dpy;
    }

    // Прямой мультиполь (KQUAD/KSEXT/KOCT, а также поле от формы полюсов у любого не-изгиба) —
    // matrix_tracker._body_kick_symplectic. θ0≠0 (mat_B у kicker с мультиполями) — дипольный член кика.
    // fringe — жёсткие края квадруполя на входе/выходе (параметр элемента).
    State body_kick(const State& st) const {
        State p = st;
        if ((qfringe & 1) && k1 != 0.0) quadFringe(p, 1.0);
        int N = nsl; double ds = s_slice;          // Leff/nsl — ПРЕКЭШ
        const double b0 = theta0 / Leff;           // статический дипольный член прямого элемента
        const double hk = hkick / Leff, vk = vkick / Leff;   // доп. кик коррекции/возмущения — распределённо
        const int J = (int)ys.d.size();
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < J; ++j) {
                p = drift(p, ds * ys.d[j]);        // дрейф по слопу
                if (ys.k[j] == 0.0) break;
                double kf = ds * ys.k[j];
                double x = p.x, y = p.y;
                p.px += (-k1 * x - ks * y - 0.5 * k2 * (x * x - y * y)
                         - (k3 / 6.0) * (x * x * x - 3.0 * x * y * y)) * kf;
                p.py += (k1v * y - ks * x + k2 * x * y
                         + (k3 / 6.0) * (3.0 * x * x * y - y * y * y)) * kf;
                if (b0 != 0.0) p.px += b0 * kf;    // θ0=0 у квадов ⇒ не входит (бит-в-бит)
                if (hk != 0.0) p.px += hk * kf;
                if (vk != 0.0) p.py += vk * kf;
                if (mp_on) { double re, im; mpoly(x, y, re, im); p.px -= re * kf; p.py += im * kf; }
            }
        }
        if ((qfringe & 2) && k1 != 0.0) quadFringe(p, -1.0);
        return p;
    }

    // Тонкий мультиполь (Leff = 0, коэффициенты интегральные): Δpx = −Re S, Δpy = +Im S (MULTIPOLE MAD-X,
    // ThinMPolePass pyAT); поверх — кик коррекции hkick/vkick.
    // Удар линзы (доля frac силы): гаусс/диск/кольцо с модуляцией g(τ) и/или НЛ-линза. Без изменения энергии.
    void lensKick(State& p, double frac, double s_local) const {
        if (lens_on) {
            double g = 1.0;
            if (lens_sz > 0.0) {
                double u = (p.t - lens_s - s_local - lens_z0) / lens_sz;
                g = std::exp(-0.5 * u * u);
            }
            const double X = p.x - lens_x0, Y = p.y - lens_y0;
            double fx, fy;
            if (lens_prof == 0) {                              // параметры проверены checkParams при установке
                GaussIxy I = gaussIxy(X, Y, lens_sx, lens_sy);
                fx = I.Ix; fy = I.Iy;
            } else {
                fx = fy = roundFracOverR2(X * X + Y * Y, lens_prof, lens_r1, lens_r2);
            }
            const double k = lens_K * g * frac;
            p.px -= k * X * fx; p.py -= k * Y * fy;
        }
        if (nl_on) {
            double ux, uy;
            dnGrad(p.x, p.y, nl_c, ux, uy);
            const double k = nl_k / nl_c * frac;
            p.px -= k * ux; p.py -= k * uy;
        }
    }

public:
    // Вещество / случайные удары: дрейф по длине, затем (при шуме) рассеяние и удары, затем средняя потеря импульса.
    State body_matter(const State& st, IsrRng* rng) const {
        State p = drift(st, Leff);
        const double thick = (matter_t >= 0.0) ? matter_t : Leff;
        const double tx = (matter_X0 > 0.0) ? thick / matter_X0 : 0.0;
        if (rng) {
            const double P = 1.0 + p.delta;
            if (P <= 0.0) throw ParticleLost("вещество: частица с нулевым или отрицательным импульсом");
            if (tx > 0.0 && matter_scatter) {
                const double pc = design_mev_ * P, beta = pc / std::sqrt(pc * pc + pmass_ * pmass_);
                double th = 13.6 / (beta * pc) * std::sqrt(tx) * (1.0 + 0.038 * std::log(tx / (beta * beta)));
                if (std::fabs(pcharge_) != 1.0) {                      // PDG: ×|z|, логарифм от x·z²/(X0·β²)
                    const double z2 = pcharge_ * pcharge_;
                    th = 13.6 / (beta * pc) * std::fabs(pcharge_) * std::sqrt(tx)
                         * (1.0 + 0.038 * std::log(tx * z2 / (beta * beta)));
                }
                const double r12 = 1.0 / std::sqrt(12.0);
                double z1 = (*rng)(), z2 = (*rng)(), z3 = (*rng)(), z4 = (*rng)();
                p.x += Leff * th * (z1 * r12 + 0.5 * z2);
                p.y += Leff * th * (z3 * r12 + 0.5 * z4);
                p.px += P * th * z2;
                p.py += P * th * z4;
            }
            if (scat_x != 0.0) p.x += scat_x * (*rng)();
            if (scat_xp != 0.0) p.px += P * scat_xp * (*rng)();
            if (scat_y != 0.0) p.y += scat_y * (*rng)();
            if (scat_yp != 0.0) p.py += P * scat_yp * (*rng)();
            if (scat_dp != 0.0) p.delta += scat_dp * (*rng)();
        }
        if (matter_dedx > 0.0) {                           // средняя ионизационная потеря ΔE = dE/dx·t: направление прежнее
            const double P0 = 1.0 + p.delta, pc = design_mev_ * P0;
            const double E1 = std::sqrt(pc * pc + pmass_ * pmass_) - matter_dedx * thick;
            if (!(E1 > pmass_)) throw ParticleLost("вещество: частица остановилась (dE/dx·t ≥ кинетической)");
            const double f = std::sqrt(E1 * E1 - pmass_ * pmass_) / pc;
            p.px *= f; p.py *= f; p.delta = P0 * f - 1.0;
        } else if (tx > 0.0 && matter_decay) {             // p → p·e^{−t/X0}: направление прежнее
            const double f = std::exp(-tx);
            p.px *= f; p.py *= f; p.delta = (1.0 + p.delta) * f - 1.0;
        }
        return p;
    }

    // Сепаратор: κ⃗ = q·E⃗/(p0c) (q — заряд частицы в e; электрон −1), m̂ = mc²/(p0c); вдоль κ⃗: a(s) = A·sh(w0 + κs/p_s), sh w0 = a0/A,
    // A² = m̂² + p_s² + b², b — импульс поперёк κ⃗; смещение вдоль (ê − ê0)/κ, поперёк b·s/p_s; cΔt = (a − a0)/κ;
    // часы ядра t — путь/β ⇒ t += β(δ)·cΔt (δ у выхода прежний). κ → 0 — ровно дрейф ядра.
    State body_esep(const State& st) const {
        const double kx = pcharge_ == -1.0 ? -es_Ex / design_mev_ : pcharge_ * es_Ex / design_mev_;
        const double ky = pcharge_ == -1.0 ? -es_Ey / design_mev_ : pcharge_ * es_Ey / design_mev_;
        const double kap = std::hypot(kx, ky);
        const double ux = kx / kap, uy = ky / kap, m = pmass_ / design_mev_;
        const double P = 1.0 + st.delta, etot = std::sqrt(P * P + m * m);
        const double e_in = etot + kx * st.x + ky * st.y;           // кинетическая у точки входа
        const double pt2 = st.px * st.px + st.py * st.py;
        const double ps2 = e_in * e_in - m * m - pt2;
        if (ps2 <= 0.0) throw ParticleLost("esep: p_s ≤ 0 на входе");
        const double ps = std::sqrt(ps2);
        const double a0 = st.px * ux + st.py * uy, b = -st.px * uy + st.py * ux;
        // sh w0 = a0/A, ch w0 = ê0/A, ê0 = e_in ⇒ без arsh: a1 = a0·ch D + ê0·sh D, ê1 = ê0·ch D + a0·sh D
        const double D = kap * Leff / ps, e0 = e_in;
        const double cD = std::cosh(D), sD = std::sinh(D), cH = std::cosh(0.5 * D), sH = std::sinh(0.5 * D);
        const double a1 = a0 * cD + e0 * sD, e1 = e0 * cD + a0 * sD;
        const double cdt = 2.0 * (e0 * cH + a0 * sH) * sH / kap;          // (a1 − a0)/κ без сокращения
        const double dpar = cdt * (a1 + a0) / (e1 + e0), dperp = b * Leff / ps;
        State p = st;
        p.x += dpar * ux - dperp * uy;
        p.y += dpar * uy + dperp * ux;
        p.px += (a1 - a0) * ux;
        p.py += (a1 - a0) * uy;
        p.t += (P / etot) * cdt;
        return p;
    }

    // 6D встречный пучок (Хирата): z = s − ct = −(запаздывание по пути) — у ядра t − lens_s − путь внутри элемента.
    void bb6Kick(State& p, double s_local) const {
        double s, c;
        sinCosSeries(bb6_phi, s, c);                              // не std::sin/cos: x87 mingw (см. lens_field.h)
        const double t = s / c;
        const double x = p.x, px = p.px, y = p.y, py = p.py, d = p.delta;
        const double z = -(p.t - lens_s - s_local);
        // буст (Лоренц): лобовая встреча
        const double h = (1.0 + d) - std::sqrt((1.0 + d) * (1.0 + d) - px * px - py * py);
        double pxs = (px - h * t) / c, pys = py / c, ds = d - px * t + h * t * t;
        double ps2 = (1.0 + ds) * (1.0 + ds) - pxs * pxs - pys * pys;
        if (!(ps2 > 0.0)) throw ParticleLost("6D встречный: p⊥ > p в бусте");
        double ps = std::sqrt(ps2);
        double hx = pxs / ps, hy = pys / ps, hz = 1.0 - (1.0 + ds) / ps;
        double xs = t * z + (1.0 + hx * s) * x, ys = y + hy * s * x, zs = z / c + hz * s * x;
        // удары по срезам, голова первой
        const double Ki = bb6_K / bb6_n;
        const double sx2 = bb6_sx * bb6_sx, sy2 = bb6_sy * bb6_sy;
        for (int i = 0; i < bb6_n; ++i) {
            const double zl = bb6_sz * bb6_u[i];                  // центр среза в своей рамке
            const double zi = zl / c, xi = zl * t + bb6_x0, yi = bb6_y0;
            const double S = 0.5 * (zs - zi), Sc = S / c;
            double S11 = sx2, dS11 = 0.0, S33 = sy2, dS33 = 0.0;   // σ² сильного в точке встречи («песочные часы»)
            if (bb6_bx > 0.0) {
                const double g = (1.0 + bb6_ax * bb6_ax) / bb6_bx;
                S11 = sx2 * (1.0 - 2.0 * bb6_ax / bb6_bx * Sc + g / bb6_bx * Sc * Sc);
                dS11 = sx2 * (-2.0 * bb6_ax / bb6_bx + 2.0 * g / bb6_bx * Sc) / c;
            }
            if (bb6_by > 0.0) {
                const double g = (1.0 + bb6_ay * bb6_ay) / bb6_by;
                S33 = sy2 * (1.0 - 2.0 * bb6_ay / bb6_by * Sc + g / bb6_by * Sc * Sc);
                dS33 = sy2 * (-2.0 * bb6_ay / bb6_by + 2.0 * g / bb6_by * Sc) / c;
            }
            const double X = xs + S * pxs - xi, Y = ys + S * pys - yi;
            GaussIP I = gaussIxyP(X, Y, std::sqrt(S11), std::sqrt(S33));
            const double sa = std::sqrt(2.0 * S11), sb = std::sqrt(2.0 * S33);
            const double Ix0 = 2.0 / (sa * (sa + sb)), Iy0 = 2.0 / (sb * (sa + sb));
            const double Fx = -(Ki * X * I.Ix), Fy = -(Ki * Y * I.Iy);
            const double Gx = Ki * (-0.5 * I.Ix + X * X * I.P1 + 0.5 * Ix0);
            const double Gy = Ki * (-0.5 * I.Iy + Y * Y * I.P3 + 0.5 * Iy0);
            const double Fz = 0.5 * (Gx * dS11 + Gy * dS33);
            ds += Fz + 0.5 * (Fx * (pxs + 0.5 * Fx) + Fy * (pys + 0.5 * Fy));
            xs -= S * Fx; pxs += Fx;
            ys -= S * Fy; pys += Fy;
        }
        // обратный буст (замкнутая форма: импульсы явно, координаты — линейная система)
        ps2 = (1.0 + ds) * (1.0 + ds) - pxs * pxs - pys * pys;
        if (!(ps2 > 0.0)) throw ParticleLost("6D встречный: p⊥ > p в обратном бусте");
        ps = std::sqrt(ps2);
        hx = pxs / ps; hy = pys / ps; hz = 1.0 - (1.0 + ds) / ps;
        const double hs = (1.0 + ds) - ps;
        const double xn = (xs - s * zs) / (1.0 + hx * s - hz * s * s);
        const double zn = c * (zs - hz * s * xn);
        const double yn = ys - hy * s * xn;
        const double hn = hs * c * c;
        const double pxn = pxs * c + hn * t;
        const double pyn = pys * c;
        const double dn = ds + pxn * t - hn * t * t;
        p.x = xn; p.px = pxn; p.y = yn; p.py = pyn; p.delta = dn;
        p.t -= (zn - z);
    }

    State body_bb6(const State& st) const {
        State p = st;
        if (Leff == 0.0) { bb6Kick(p, 0.0); return p; }
        p = drift(p, 0.5 * Leff); bb6Kick(p, 0.5 * Leff); return drift(p, 0.5 * Leff);
    }

    State body_lens(const State& st) const {
        State p = st;
        if (Leff == 0.0) { lensKick(p, 1.0, 0.0); return p; }
        const int n = std::max(1, nsl);
        const double l = Leff / n;
        for (int i = 0; i < n; ++i) {
            p = drift(p, l / 2.0); lensKick(p, 1.0 / n, (i + 0.5) * l); p = drift(p, l / 2.0);
        }
        return p;
    }

private:
    State body_thin(const State& st) const {
        State p = st;
        double re, im; mpoly(st.x, st.y, re, im);
        p.px -= re; p.py += im;
        if (hkick != 0.0) p.px += hkick;
        if (vkick != 0.0) p.py += vkick;
        return p;
    }
};

} // namespace mc
