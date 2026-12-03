// analytic_map.h — ОТОБРАЖЕНИЕ ОБОРОТА РЯДАМИ на C++: порт ring_map.RingMap.one_turn (Python — ЭТАЛОН, как
// ring_matrix для analytic_linear.h).
//
// Отображение оборота до порядка N методом дифференциальной алгебры: каждая величина — усечённый степенной ряд от
// фазовых координат; ряды складываются, перемножаются, подставляются друг в друга точно до порядка N. Составляющие —
// ровно как у эталона: стык (точный пролёт между гранями над рядами), дрейф, тело элемента (точное решение
// z(L) = exp(L·D)·z по векторному полю ядра — slices = None; или срезовый интегратор ядра — slices = "ring" | n),
// края изгиба (линза 1-го порядка с фринджем; грань 2-го порядка TRANSPORT при edge_order = 2; FSE), края
// квадруполя, соленоид, матричный элемент, вещество, тонкий мультиполь, корректор. Пост-обработка (замкнутая орбита
// рядом, хроматизм, αc, нормальная форма) остаётся в ring_map.py — она дешёвая (~0,1 с на СИЛА-26).
//
// АЛГЕБРА. Ни одна величина ядра не зависит от продольной координаты t, а сама t входит только слагаемым
// (t' = t + путь). Поэтому ряды — от ПЯТИ переменных (x, px, y, py, δ), а у компоненты t хранится лишь приращение g
// (t' = t + g). На выходе — коэффициенты в порядке мономов эталона (ring_map.DA(6, N): степень, внутри — убывающий
// лексикографический порядок показателей по (x, px, y, py, t, δ)); мономы с t — нули, кроме самой t у t'.
//
// ПОДСТАНОВКА тела в состояние c + ε (c — свободный член): сначала точный сдвиг многочлена тела b̃(z) = тело(c + z),
// затем мономы ε без свободного члена (вдвое-втрое меньше произведений). Свободные члены стыков — скалярной
// арифметикой эталона в его порядке операций: у СИЛА-26 орбита оборота — сумма округлений положений граней
// (~1e-11 м), и через подачу она сдвигала бы коэффициенты второго порядка на ~1e-8 отн. Память рядов цепочки — пул
// вызова (куча mingw и thread_local были основной ценой мелких рядов).
//
// ПОРЯДОК ОПЕРАЦИЙ — как у эталона: последовательно «стык → элемент → … → стык», тело — готовый ряд (от тождества),
// ПОДСТАВЛЕННЫЙ в текущее состояние (у состояния есть свободный член — орбита, и усечение подстановки зависит от
// порядка; дерево композиций дало бы другое отображение в последних знаках старших порядков). Параллельно — только
// тела: одинаковые тела (ключ — все параметры) считаются один раз, разные — независимо (результат от числа потоков
// не зависит).
//
// ТОЧНОЕ ТЕЛО. exp(L·D) в базисе мономов (эталон — scipy.linalg.expm матрицы 210×210 при N = 4) здесь применяется
// к самим координатным рядам: exp(L·D) = (exp(h·D))^m, h = L/m (точная степень оператора), exp(h·D)·v — ряд Тейлора
// фиксированной длины N + 26 членов при h·N·‖A‖ ≤ 1/2 (A — линейная часть поля); D·v = Σ fᵥ·∂ᵥv. Нелинейная часть
// D повышает степень и нильпотентна на усечённых рядах — масштаб её членов и есть масштаб ответа.
//
// Детерминизм: +, −, ×, ÷, sqrt и sin/cos/tan рядами analytic_linear.h (без libm x87) ⇒ сервер ≡ модуль бит в бит;
// к эталону (numpy, scipy) — ~1e-15 отн. на коэффициент.
#pragma once
#include "analytic_linear.h"
#include <algorithm>
#include <array>
#include <map>
#include <memory>
#include <mutex>
#include <vector>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <type_traits>

namespace mc {
namespace da {

using an::Ctx;
using an::sinCosDet;

struct DomainErr {};                       // корень из неположительного ряда / деление на нулевой — эталон бросит своё

// ---------------------------------------------------------------- алгебра мономов
// Мономы 5 переменных (x, px, y, py, δ) степени ≤ N; порядок — по степени, внутри — убывающий лексикографический.
struct Alg {
    int N = 0, n = 0, n6 = 0;
    std::vector<std::array<int, 5>> ex;
    std::vector<int> deg, cum;             // cum[d] — число мономов степени ≤ d
    std::vector<int> moff, midx;           // произведение: K(i, j) = midx[moff[i] + j], j < cum[N − deg i]
    std::vector<int> sh;                   // sh[k·5 + v] — индекс eₖ + e_v (−1 — выше порядка)
    std::vector<int> dn;                   // dn[k·5 + v] — индекс eₖ − e_v (−1 — нет такой степени)
    std::vector<int> parent, pvar;         // моном = parent·z_pvar (δ — первым: при чистом δ это сдвиг)
    std::vector<int> to6;                  // индекс в порядке эталона (6 переменных)
    std::vector<int> code;                 // показатели → индекс (основание N + 1)

    int index(const std::array<int, 5>& e) const {
        int c = 0, b = 1;
        for (int v = 0; v < 5; ++v) { c += e[v] * b; b *= (N + 1); }
        return code[c];
    }
    explicit Alg(int order) : N(order) {
        if (N < 1 || N > 8) throw std::runtime_error("ANMAP: порядок 1…8");
        cum.assign(N + 2, 0);
        int tot = 1; for (int v = 0; v < 5; ++v) tot *= (N + 1);
        code.assign(tot, -1);
        for (int d = 0; d <= N; ++d) {      // убывающий лексикографический порядок
            for (int a = d; a >= 0; --a) for (int b = d - a; b >= 0; --b) for (int c = d - a - b; c >= 0; --c)
                for (int e = d - a - b - c; e >= 0; --e) {
                    std::array<int, 5> x = { a, b, c, e, d - a - b - c - e };
                    ex.push_back(x); deg.push_back(d);
                }
            cum[d] = (int)ex.size();
        }
        n = (int)ex.size();
        for (int i = 0; i < n; ++i) {
            int c = 0, b = 1;
            for (int v = 0; v < 5; ++v) { c += ex[i][v] * b; b *= (N + 1); }
            code[c] = i;
        }
        sh.assign((size_t)n * 5, -1);
        for (int i = 0; i < n; ++i)
            if (deg[i] < N) for (int v = 0; v < 5; ++v) { auto e = ex[i]; e[v]++; sh[i * 5 + v] = index(e); }
        dn.assign((size_t)n * 5, -1);
        for (int i = 0; i < n; ++i)
            for (int v = 0; v < 5; ++v) if (ex[i][v]) { auto e = ex[i]; e[v]--; dn[i * 5 + v] = index(e); }
        moff.assign(n + 1, 0);
        for (int i = 0; i < n; ++i) moff[i + 1] = moff[i] + cum[N - deg[i]];
        midx.resize(moff[n]);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < cum[N - deg[i]]; ++j) {
                std::array<int, 5> e;
                for (int v = 0; v < 5; ++v) e[v] = ex[i][v] + ex[j][v];
                midx[moff[i] + j] = index(e);
            }
        parent.assign(n, 0); pvar.assign(n, 0);
        for (int i = 1; i < n; ++i) {
            int v = ex[i][4] ? 4 : 0;
            if (!ex[i][4]) while (!ex[i][v]) ++v;
            auto e = ex[i]; e[v]--;
            parent[i] = index(e); pvar[i] = v;
        }
        // порядок эталона: степени по возрастанию, внутри — убывающий лексикографический по 6 показателям
        to6.assign(n, -1);
        int k6 = 0;
        for (int d = 0; d <= N; ++d)
            for (int a = d; a >= 0; --a) for (int b = d - a; b >= 0; --b) for (int c = d - a - b; c >= 0; --c)
                for (int e = d - a - b - c; e >= 0; --e) for (int t = d - a - b - c - e; t >= 0; --t) {
                    int dl = d - a - b - c - e - t;
                    if (t == 0) to6[index({ a, b, c, e, dl })] = k6;
                    ++k6;
                }
        n6 = k6;
    }
};

// Алгебры по порядку — общие (строятся один раз; таблицы только читаются).
inline const Alg& alg(int N) {
    static std::mutex mu;
    static std::map<int, std::unique_ptr<Alg>> cache;
    std::lock_guard<std::mutex> g(mu);
    auto& p = cache[N];
    if (!p) p.reset(new Alg(N));
    return *p;
}

// ---------------------------------------------------------------- ряды
// Память рядов цепочки оборота — из пула вызова (списки свободных блоков по размеру): оборот создаёт ~10⁶ временных
// рядов, а куча mingw (~100 нс) и thread_local (emutls, ~150 нс на обращение) были большей частью времени. Пул — в
// аллокаторе ряда (указатель; nullptr — обычная куча: тела, считаемые параллельно); один пул — один поток.
struct Pool {
    std::vector<std::pair<size_t, std::vector<void*>>> lists;
    std::vector<void*>& list(size_t n) {
        for (auto& l : lists) if (l.first == n) return l.second;
        lists.emplace_back(n, std::vector<void*>());
        return lists.back().second;
    }
    ~Pool() { for (auto& l : lists) for (void* q : l.second) ::operator delete(q); }
};
template <class T> struct PoolAlloc {
    typedef T value_type;
    typedef std::true_type propagate_on_container_move_assignment;
    typedef std::true_type propagate_on_container_copy_assignment;
    typedef std::true_type propagate_on_container_swap;
    Pool* pl = nullptr;
    PoolAlloc(Pool* q = nullptr) : pl(q) {}
    template <class U> PoolAlloc(const PoolAlloc<U>& o) : pl(o.pl) {}
    T* allocate(size_t n) {
        if (pl) {
            auto& L = pl->list(n);
            if (!L.empty()) { void* q = L.back(); L.pop_back(); return static_cast<T*>(q); }
        }
        return static_cast<T*>(::operator new(n * sizeof(T)));
    }
    void deallocate(T* q, size_t n) { if (pl) pl->list(n).push_back(q); else ::operator delete(q); }
    template <class U> bool operator==(const PoolAlloc<U>& o) const { return pl == o.pl; }
    template <class U> bool operator!=(const PoolAlloc<U>& o) const { return pl != o.pl; }
};
typedef std::vector<double, PoolAlloc<double>> S;
struct Ops {
    const Alg& A;
    Pool* pl = nullptr;                                      // пул рядов (nullptr — куча)
    explicit Ops(const Alg& a, Pool* p = nullptr) : A(a), pl(p) {}
    S mk(double v = 0.0) const { return S(A.n, v, PoolAlloc<double>(pl)); }
    S zero() const { return mk(); }
    S cst(double c) const { S r = mk(); r[0] = c; return r; }
    S var(int v) const { S r = mk(); r[1 + v] = 1.0; return r; }      // мономы степени 1 — сразу за константой
    // c = a·b до степени D (≤ N; выше — нули). Нулевые aᵢ и нулевой свободный член b пропускаются (точно).
    void mulTo(const double* a, const double* b, double* c, int D = -1) const {
        std::memset(c, 0, sizeof(double) * A.n);
        if (D < 0) D = A.N;
        const int j0 = (b[0] == 0.0) ? 1 : 0, iend = A.cum[D];
        for (int i = 0; i < iend; ++i) {
            const double ai = a[i];
            if (ai == 0.0) continue;
            const int* K = A.midx.data() + A.moff[i];
            const int lim = A.cum[D - A.deg[i]];
            for (int j = j0; j < lim; ++j) c[K[j]] += ai * b[j];
        }
    }
    S mul(const S& a, const S& b) const { S c = mk(); mulTo(a.data(), b.data(), c.data()); return c; }
    // ∂a/∂z_v
    S deriv(const S& a, int v) const {
        S r = mk();
        for (int k = 0; k < A.n; ++k) { int s = A.sh[k * 5 + v]; if (s >= 0) r[k] = (A.ex[k][v] + 1) * a[s]; }
        return r;
    }
    // f(a) рядом Тейлора вокруг свободного члена: c[k] = f⁽ᵏ⁾(a₀)/k! (Горнер по ε = a − a₀; шаг k умножается потом
    // на εᵏ, поэтому он нужен лишь до степени N − k — то же отображение, в разы меньше произведений)
    S series(const S& a, const std::vector<double>& c) const {
        S eps(a); eps[0] = 0.0;
        S r = cst(c[A.N]), t = mk();
        for (int k = A.N - 1; k >= 0; --k) { mulTo(r.data(), eps.data(), t.data(), A.N - k); r.swap(t); r[0] += c[k]; }
        return r;
    }
    S inv(const S& a) const {
        const double a0 = a[0];
        if (a0 == 0.0) throw DomainErr();
        std::vector<double> c(A.N + 1);
        c[0] = 1.0 / a0;
        for (int k = 1; k <= A.N; ++k) c[k] = -c[k - 1] / a0;
        return series(a, c);
    }
    S div(const S& a, const S& b) const { return mul(a, inv(b)); }
    S sqrt(const S& a) const {
        const double a0 = a[0];
        if (!(a0 > 0.0)) throw DomainErr();
        std::vector<double> c(A.N + 1);
        c[0] = std::sqrt(a0);
        for (int k = 1; k <= A.N; ++k) c[k] = c[k - 1] * (0.5 - (k - 1)) / (k * a0);
        return series(a, c);
    }
    void sinCos(const S& a, S& s, S& co) const {
        double s0, c0; sinCosDet(a[0], s0, c0);
        std::vector<double> cs(A.N + 1), cc(A.N + 1);
        const double ds[4] = { s0, c0, -s0, -c0 }, dc[4] = { c0, -s0, -c0, s0 };
        double f = 1.0;
        for (int k = 0; k <= A.N; ++k) { if (k) f *= k; cs[k] = ds[k % 4] / f; cc[k] = dc[k % 4] / f; }
        s = series(a, cs); co = series(a, cc);
    }
    // tg ряда: tg⁽ᵏ⁾ = Pₖ(T), T = tg a₀, P₀ = T, Pₖ₊₁ = Pₖ′·(1 + T²)
    S tan(const S& a) const {
        const double T = an::tanDet(a[0]);
        std::vector<double> P = { 0.0, 1.0 }, c(A.N + 1);
        double f = 1.0;
        for (int k = 0; k <= A.N; ++k) {
            if (k) f *= k;
            double v = 0.0;
            for (int q = (int)P.size() - 1; q >= 0; --q) v = v * T + P[q];
            c[k] = v / f;
            std::vector<double> d(P.size() > 1 ? P.size() - 1 : 1, 0.0);
            for (size_t q = 1; q < P.size(); ++q) d[q - 1] = q * P[q];
            std::vector<double> nP(d.size() + 2, 0.0);
            for (size_t q = 0; q < d.size(); ++q) { nP[q] += d[q]; nP[q + 2] += d[q]; }
            P.swap(nP);
        }
        return series(a, c);
    }
};
inline S operator+(const S& a, const S& b) { S r(a); for (size_t i = 0; i < r.size(); ++i) r[i] += b[i]; return r; }
inline S operator-(const S& a, const S& b) { S r(a); for (size_t i = 0; i < r.size(); ++i) r[i] -= b[i]; return r; }
inline S operator-(const S& a) { S r(a); for (double& v : r) v = -v; return r; }
inline S operator*(double s, const S& a) { S r(a); for (double& v : r) v *= s; return r; }
inline S& operator+=(S& a, const S& b) { for (size_t i = 0; i < a.size(); ++i) a[i] += b[i]; return a; }
inline S& operator-=(S& a, const S& b) { for (size_t i = 0; i < a.size(); ++i) a[i] -= b[i]; return a; }
inline S addc(const S& a, double c) { S r(a); r[0] += c; return r; }

// Состояние: (x, px, y, py, g, δ), t' = t + g.
typedef std::array<S, 6> St;
inline St identity(const Ops& o) { return { o.var(0), o.var(1), o.var(2), o.var(3), o.zero(), o.var(4) }; }

// ---------------------------------------------------------------- подстановка (DA.compose эталона)
// Тело — ряды от тождества; новое состояние = тело(состояние). У t тела — t + g_тела ⇒ g' = g + g_тела(состояние).
struct Body { St m; };
// Подстановка через сдвиг: тело(c + ε) = b̃(ε), b̃(z) = тело(c + z) — точный сдвиг многочлена (степень та же, без
// усечения), затем мономы ε без свободного члена: моном степени d начинается со степени d, и произведения на треть.
// Математически — то же усечённое Σ bₘ·(состояние)ᵐ эталона; отличие — только округления.
inline void shiftPoly(const Alg& A, const double* p, double* q, int v, double c, std::vector<double>& pw) {
    const int n = A.n;
    std::memcpy(q, p, sizeof(double) * n);
    pw.assign(A.N + 1, 1.0);
    for (int k = 1; k <= A.N; ++k) pw[k] = pw[k - 1] * c;
    for (int m = 0; m < n; ++m) {
        const int ev = A.ex[m][v];
        if (!ev || p[m] == 0.0) continue;
        int t = m;
        double bin = 1.0;                                            // C(ev, s)
        for (int s = 1; s <= ev; ++s) {
            t = A.dn[t * 5 + v]; bin = bin * (ev - s + 1) / s;
            q[t] += p[m] * bin * pw[s];
        }
    }
}
inline St compose(const Ops& o, const Body& b, const St& st) {
    const Alg& A = o.A;
    const int n = A.n;
    const int zi[5] = { 0, 1, 2, 3, 5 };
    double c0[5];
    for (int v = 0; v < 5; ++v) c0[v] = st[zi[v]][0];
    // b̃ = тело(c + z): сдвиг по переменным с ненулевым c
    thread_local std::vector<double> Bt, tmp, pw, M, E;
    Bt.resize((size_t)6 * n); tmp.resize(n);
    for (int i = 0; i < 6; ++i) {
        double* q = &Bt[(size_t)i * n];
        std::memcpy(q, b.m[i].data(), sizeof(double) * n);
        for (int v = 0; v < 5; ++v) if (c0[v] != 0.0) { shiftPoly(A, q, tmp.data(), v, c0[v], pw); std::memcpy(q, tmp.data(), sizeof(double) * n); }
    }
    // ε = состояние без свободного члена
    E.resize((size_t)5 * n);
    for (int v = 0; v < 5; ++v) { std::memcpy(&E[(size_t)v * n], st[zi[v]].data(), sizeof(double) * n); E[(size_t)v * n] = 0.0; }
    bool dpure = E[(size_t)4 * n + 1 + 4] == 1.0;                    // ε_δ — сама переменная δ
    for (int k = 0; k < n && dpure; ++k) if (k != 1 + 4 && E[(size_t)4 * n + k] != 0.0) dpure = false;
    // нужные мономы: ненулевой коэффициент b̃ (с предками)
    thread_local std::vector<char> need;
    need.assign(n, 0);
    for (int k = n - 1; k >= 1; --k) {
        bool any = need[k] != 0;
        for (int i = 0; i < 6 && !any; ++i) if (Bt[(size_t)i * n + k] != 0.0) any = true;
        if (any) { need[k] = 1; need[A.parent[k]] = 1; }
    }
    if (M.size() < (size_t)n * n) M.resize((size_t)n * n);
    std::memset(M.data(), 0, sizeof(double) * n);
    M[0] = 1.0;
    for (int m = 1; m < n; ++m) {
        if (!need[m]) continue;
        const double* p = &M[(size_t)A.parent[m] * n];
        double* r = &M[(size_t)m * n];
        const int v = A.pvar[m];
        if (v == 4 && dpure) {                                       // ·δ — сдвиг показателя
            std::memset(r, 0, sizeof(double) * n);
            for (int k = 0; k < n; ++k) { int s = A.sh[k * 5 + 4]; if (s >= 0) r[s] = p[k]; }
        } else o.mulTo(p, &E[(size_t)v * n], r);
    }
    St out;
    for (int i = 0; i < 6; ++i) out[i] = (i == 4) ? st[4] : o.zero();
    for (int m = 0; m < n; ++m) {
        if (!need[m]) continue;
        const double* r = &M[(size_t)m * n];
        const int k0 = A.deg[m] ? A.cum[A.deg[m] - 1] : 0;          // моном εᵐ — со степени deg m
        for (int i = 0; i < 6; ++i) {
            const double c = Bt[(size_t)i * n + m];
            if (c == 0.0) continue;
            double* q = out[i].data();
            for (int k = k0; k < n; ++k) q[k] += c * r[k];
        }
    }
    return out;
}

// ---------------------------------------------------------------- составляющие
// Точный дрейф ядра (ring_map.drift).
inline St drift(const Ops& o, const St& st, double L) {
    S one = addc(st[5], 1.0);
    S ips = o.inv(o.sqrt(o.mul(one, one) - o.mul(st[1], st[1]) - o.mul(st[3], st[3])));
    return { st[0] + L * o.mul(st[1], ips), st[1], st[2] + L * o.mul(st[3], ips), st[3], st[4] + L * o.mul(one, ips), st[5] };
}

// Модифицированный дрейф (ring_map.junction) — та же геометрия, алгебраически сокращённая: направление
// dir = (aU·px + aV·py + aAx·ps)/(1+δ), пролёт tt до плоскости с нормалью n (оси параллельны — n = aAx, иначе bAx):
// tt = (n·(bP − P))/(n·dir); путь = tt·|dir|² = tt (|dir| = 1 тождественно и в рядах); x' = (P + dir·tt − bP)·bU.
inline St junction(const Ops& o, const St& st, const Frame& A, const Frame& B, bool same_plane) {
    const Vec3 &aP = A.p, &aAx = A.axis, &aU = A.u, &aV = A.v;
    const Vec3 &bP = B.p, &bAx = B.axis, &bU = B.u, &bV = B.v;
    S one = addc(st[5], 1.0);
    S ps = o.sqrt(o.mul(one, one) - o.mul(st[1], st[1]) - o.mul(st[3], st[3]));
    const Vec3 dP = aP - bP;
    S xb = dot(aU, bU) * st[0] + dot(aV, bU) * st[2]; xb[0] += dot(dP, bU);
    S yb = dot(aU, bV) * st[0] + dot(aV, bV) * st[2]; yb[0] += dot(dP, bV);
    S PX = dot(aU, bU) * st[1] + dot(aV, bU) * st[3] + dot(aAx, bU) * ps;
    S PY = dot(aU, bV) * st[1] + dot(aV, bV) * st[3] + dot(aAx, bV) * ps;
    const bool par = norm(cross(aAx, bAx)) < 1e-4;
    St out;
    if (same_plane) out = { xb, PX, yb, PY, st[4], st[5] };
    else {
        const Vec3 nr = par ? aAx : bAx;
        S num = (-dot(aU, nr)) * st[0] + (-dot(aV, nr)) * st[2]; num[0] += dot(nr, bP - aP);
        S den = dot(aU, nr) * st[1] + dot(aV, nr) * st[3] + dot(aAx, nr) * ps;
        S r = o.mul(num, o.inv(den));
        out = { xb + o.mul(r, PX), PX, yb + o.mul(r, PY), PY, st[4] + o.mul(one, r), st[5] };
    }
    // Свободные члены — скалярной арифметикой эталона в его порядке операций: у большого кольца орбита оборота —
    // сумма округлений положений граней (~1e-11 м у СИЛА-26), и через подачу по высшим порядкам она сдвигает
    // коэффициенты второго порядка на ~1e-8 отн.; так константа — та же, что у эталона (до округлений тел).
    const double x0 = st[0][0], px0 = st[1][0], y0 = st[2][0], py0 = st[3][0], d0 = st[5][0];
    const double one0 = 1.0 + d0;
    const double ps0 = std::sqrt(one0 * one0 - px0 * px0 - py0 * py0), iop0 = 1.0 / one0;
    const double aPa[3] = { aP.x, aP.y, aP.z }, aUa[3] = { aU.x, aU.y, aU.z }, aVa[3] = { aV.x, aV.y, aV.z },
                 aXa[3] = { aAx.x, aAx.y, aAx.z }, bPa[3] = { bP.x, bP.y, bP.z }, bUa[3] = { bU.x, bU.y, bU.z },
                 bVa[3] = { bV.x, bV.y, bV.z }, bXa[3] = { bAx.x, bAx.y, bAx.z };
    double P[3], dv[3], Q[3];
    for (int k = 0; k < 3; ++k) {
        P[k] = aPa[k] + aUa[k] * x0 + aVa[k] * y0;
        dv[k] = (aUa[k] * px0 + aVa[k] * py0 + aXa[k] * ps0) * iop0;
    }
    if (same_plane) for (int k = 0; k < 3; ++k) Q[k] = P[k];
    else {
        const double* nn = par ? aXa : bXa;
        double num = 0.0, den = 0.0;
        for (int k = 0; k < 3; ++k) num = num + nn[k] * (bPa[k] - P[k]);
        for (int k = 0; k < 3; ++k) den = den + nn[k] * dv[k];
        const double tt = num * (1.0 / den);
        for (int k = 0; k < 3; ++k) Q[k] = P[k] + dv[k] * tt;
    }
    double path = 0.0, xr = 0.0, yr = 0.0, du = 0.0, dvv = 0.0;
    for (int k = 0; k < 3; ++k) {
        path = path + (Q[k] - P[k]) * dv[k];
        xr = xr + bUa[k] * (Q[k] - bPa[k]); yr = yr + bVa[k] * (Q[k] - bPa[k]);
        du = du + bUa[k] * dv[k]; dvv = dvv + bVa[k] * dv[k];
    }
    out[0][0] = xr; out[1][0] = one0 * du; out[2][0] = yr; out[3][0] = one0 * dvv;
    out[4][0] = st[4][0] + path;
    return out;
}

// Поле комбинированной функции над рядами (ring_map._csbend_fields, b4 = 0).
inline void csbendF(const Ops& o, const S& X, const S& Y, double b1, double b2, double b3, double h, S& Fx, S& Fy) {
    const double h2 = h * h, h3 = h * h * h;
    S x2 = o.mul(X, X), y2 = o.mul(Y, Y), x3 = o.mul(x2, X), xy2 = o.mul(X, y2);
    Fy = addc(b1 * X + (0.5 * b2) * x2 + (b3 / 6.0) * x3 + (-(h * b1) / 2.0 - b2 / 2.0) * y2
              + ((h2 * b1) / 2.0 - (h * b2) / 2.0 - b3 / 2.0) * xy2
              + (-(h3 * b1) / 2.0 + (h2 * b2) / 2.0 - (h * b3) / 4.0) * o.mul(x2, y2)
              + ((h3 * b1) / 24.0 - (h2 * b2) / 24.0 + (h * b3) / 12.0) * o.mul(y2, y2), 1.0);
    Fx = b1 * Y + b2 * o.mul(X, Y) + (b3 / 2.0) * o.mul(x2, Y)
         + ((h2 * b1) / 6.0 - (h * b2) / 6.0 - b3 / 6.0) * o.mul(y2, Y)
         + (-(h3 * b1) / 3.0 + (h2 * b2) / 3.0 - (h * b3) / 6.0) * o.mul(xy2, Y);
}

// Параметры тела (ключ кэша — все поля): вид 0 — сектор, 1 — кик-тело, 2 — корректор («ящик»).
struct BodyP {
    int type = 0; double L = 0, h = 0, b1 = 0, b2 = 0, b3 = 0, k1 = 0, k1v = 0, k2 = 0, k3 = 0, ks = 0, cx = 0, cy = 0,
    fs = 1.0; std::vector<double> mpB, mpA; bool mp = false;
    int nsl = 0;                                   // 0 — точное тело
    std::vector<double> yd, yk;                    // схема Йошиды срезов
    std::vector<double> key() const {
        std::vector<double> k = { (double)type, L, h, b1, b2, b3, k1, k1v, k2, k3, ks, cx, cy, fs, (double)mp,
                                  (double)nsl, (double)mpB.size(), (double)yd.size() };
        k.insert(k.end(), mpB.begin(), mpB.end()); k.insert(k.end(), mpA.begin(), mpA.end());
        k.insert(k.end(), yd.begin(), yd.end()); k.insert(k.end(), yk.begin(), yk.end());
        return k;
    }
};
struct KeyLess {                                    // побитовое сравнение ключей (−0 ≠ +0 — как разные тела)
    bool operator()(const std::vector<double>& a, const std::vector<double>& b) const {
        if (a.size() != b.size()) return a.size() < b.size();
        return std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) < 0;
    }
};

// Сила сверх нормальных: скью ks и полином (ring_map._extra_force): fx = −ks·Y − Re S, fy = −ks·X + Im S.
inline bool extraForce(const Ops& o, const BodyP& p, const S& X, const S& Y, S& fx, S& fy) {
    if (p.ks == 0.0 && !p.mp) return false;
    fx = (-p.ks) * Y; fy = (-p.ks) * X;
    if (p.mp) {
        const int N = (int)p.mpB.size() - 1;
        S re = o.cst(p.mpB[N]), im = o.cst(p.mpA[N]);
        for (int q = N - 1; q >= 0; --q) {
            S r2 = addc(o.mul(re, X) - o.mul(im, Y), p.mpB[q]);
            S i2 = addc(o.mul(im, X) + o.mul(re, Y), p.mpA[q]);
            re.swap(r2); im.swap(i2);
        }
        fx -= re; fy += im;
    }
    return true;
}

// Векторное поле тела (ring_map.field_sector / field_multipole): f[0..3] — x, px, y, py; f[4] — t.
inline std::array<S, 5> fieldOf(const Ops& o, const BodyP& p) {
    S X = o.var(0), QX = o.var(1), Y = o.var(2), QY = o.var(3), one = addc(o.var(4), 1.0);
    S ps = o.sqrt(o.mul(one, one) - o.mul(QX, QX) - o.mul(QY, QY));
    S ips = o.inv(ps);
    S ex0, ex1;
    const bool ex = extraForce(o, p, X, Y, ex0, ex1);
    if (p.type == 0) {
        const double h = p.h;
        S hx = addc(h * X, 1.0);
        S Fx, Fy; csbendF(o, X, Y, p.b1, p.b2, p.b3, h, Fx, Fy);
        const double hf = h * p.fs;
        S fpx = h * ps - hf * o.mul(hx, Fy), fpy = hf * o.mul(hx, Fx);
        if (ex) { fpx += p.fs * o.mul(hx, ex0); fpy += p.fs * o.mul(hx, ex1); }
        return { o.mul(hx, o.mul(QX, ips)), fpx, o.mul(hx, o.mul(QY, ips)), fpy, o.mul(hx, o.mul(one, ips)) };
    }
    S x2 = o.mul(X, X), y2 = o.mul(Y, Y);
    S fpx = (-p.k1) * X - (0.5 * p.k2) * (x2 - y2) - (p.k3 / 6.0) * (o.mul(x2, X) - 3.0 * o.mul(X, y2));
    S fpy = p.k1v * Y + p.k2 * o.mul(X, Y) + (p.k3 / 6.0) * (3.0 * o.mul(x2, Y) - o.mul(y2, Y));
    if (ex) { fpx += ex0; fpy += ex1; }
    if (p.cx != 0.0) fpx[0] += p.cx;
    if (p.cy != 0.0) fpy[0] += p.cy;
    return { o.mul(QX, ips), fpx, o.mul(QY, ips), fpy, o.mul(one, ips) };
}

// Точное решение z′ = f(z) на длине L (ring_map.flow): exp(L·D) к координатным рядам.
inline St flow(const Ops& o, const std::array<S, 5>& f, double L) {
    const Alg& A = o.A;
    const int n = A.n;
    double nrm = 0.0;                                         // ‖A‖∞ линейной части поля (строки x, px, y, py)
    for (int i = 0; i < 4; ++i) { double s = 0.0; for (int v = 0; v < 5; ++v) s += std::fabs(f[i][1 + v]); nrm = std::max(nrm, s); }
    int m = 1;
    while (std::fabs(L) * A.N * nrm / m > 0.5 && m < (1 << 20)) m *= 2;
    const double hs = L / m;
    const int K = A.N + 26;
    // D·(τ, w) = (0, τ·f_t + Σ fᵥ·∂ᵥw); τ — коэффициент при t (только у ряда t)
    auto D = [&](const S& w, double tau, S& out) {
        out.assign(n, 0.0);
        S d = o.mk(), t = o.mk();
        for (int v = 0; v < 4; ++v) {
            bool any = false;
            for (int k = 0; k < n; ++k) { int s = A.sh[k * 5 + v]; double val = (s >= 0) ? (A.ex[k][v] + 1) * w[s] : 0.0; d[k] = val; if (val != 0.0) any = true; }
            if (!any) continue;
            o.mulTo(f[v].data(), d.data(), t.data());
            for (int k = 0; k < n; ++k) out[k] += t[k];
        }
        if (tau != 0.0) for (int k = 0; k < n; ++k) out[k] += tau * f[4][k];
    };
    St out = identity(o);
    for (int c = 0; c < 5; ++c) {                             // c = 0…3 — x, px, y, py; c = 4 — приращение t
        S acc = (c < 4) ? o.var(c) : o.zero();
        const double tau = (c < 4) ? 0.0 : 1.0;
        for (int step = 0; step < m; ++step) {
            S term = acc, nt;
            double ttau = tau;
            S sum = acc;
            for (int k = 1; k <= K; ++k) {
                D(term, ttau, nt);
                ttau = 0.0;
                const double fk = hs / k;
                bool any = false;
                for (int q = 0; q < n; ++q) { nt[q] *= fk; if (nt[q] != 0.0) any = true; }
                if (!any) break;
                term.swap(nt);
                for (int q = 0; q < n; ++q) sum[q] += term[q];
            }
            acc.swap(sum);
        }
        out[c] = acc;
    }
    return out;
}

// Тело секторного изгиба срезовым интегратором ядра (ring_map.sector_slices).
inline St sectorSlices(const Ops& o, const BodyP& p) {
    const double rho0 = 1.0 / p.h, s = p.L / p.nsl;
    S X = o.var(0), QX = o.var(1), Y = o.var(2), QY = o.var(3), DP = o.var(4);
    S one = addc(DP, 1.0), one2 = o.mul(one, one), dist = o.zero();
    const size_t J = p.yd.size();
    std::vector<double> sA(J), cA(J);
    for (size_t j = 0; j < J; ++j) sinCosDet(s * p.yd[j] / rho0, sA[j], cA[j]);
    for (int i = 0; i < p.nsl; ++i)
        for (size_t j = 0; j < J; ++j) {
            S f = o.sqrt(one2 - o.mul(QY, QY));
            S sphi = o.div(QX, f);
            S cphi = o.sqrt(o.cst(1.0) - o.mul(sphi, sphi));
            S sine = sA[j] * cphi + cA[j] * sphi;
            S icosi = o.inv(cA[j] * cphi - sA[j] * sphi);
            QX = o.mul(f, sine);
            S factor = o.mul(o.div(o.mul(addc(X, rho0), cphi), f), o.mul(sine, icosi) - o.div(sphi, cphi));
            Y += o.mul(QY, factor);
            dist += o.mul(factor, one);
            S fr = o.mul(cphi, icosi);
            X = rho0 * addc(fr, -1.0) + o.mul(fr, X);
            if (p.yk[j] == 0.0) break;
            const double ds = s * p.yk[j];
            S Fx, Fy; csbendF(o, X, Y, p.b1, p.b2, p.b3, p.h, Fx, Fy);
            S hx = addc(p.h * X, 1.0);
            QX -= (ds * p.h * p.fs) * o.mul(hx, Fy);
            QY += (ds * p.h * p.fs) * o.mul(hx, Fx);
            S e0, e1;
            if (extraForce(o, p, X, Y, e0, e1)) { QX += (ds * p.fs) * o.mul(hx, e0); QY += (ds * p.fs) * o.mul(hx, e1); }
        }
    return { X, QX, Y, QY, dist, DP };
}

// Тело прямого мультиполя срезовым интегратором ядра (ring_map.multipole_slices).
inline St multipoleSlices(const Ops& o, const BodyP& p) {
    const double ds = p.L / p.nsl;
    St st = identity(o);
    for (int i = 0; i < p.nsl; ++i)
        for (size_t j = 0; j < p.yd.size(); ++j) {
            st = drift(o, st, ds * p.yd[j]);
            if (p.yk[j] == 0.0) break;
            const double kf = ds * p.yk[j];
            const S &x = st[0], &y = st[2];
            S x2 = o.mul(x, x), y2 = o.mul(y, y);
            st[1] += kf * ((-p.k1) * x - (0.5 * p.k2) * (x2 - y2) - (p.k3 / 6.0) * (o.mul(x2, x) - 3.0 * o.mul(x, y2)));
            st[3] += kf * (p.k1v * y + p.k2 * o.mul(x, y) + (p.k3 / 6.0) * (3.0 * o.mul(x2, y) - o.mul(y2, y)));
            S e0, e1;
            if (extraForce(o, p, st[0], st[2], e0, e1)) { st[1] += kf * e0; st[3] += kf * e1; }
            if (p.cx != 0.0) st[1][0] += kf * p.cx;
            if (p.cy != 0.0) st[3][0] += kf * p.cy;
        }
    return st;
}

// Корректор («ящик») срезами: nsl раз дрейф(ds/2) → кик θ/nsl → дрейф(ds/2) (ring_map.kicker_slices).
inline St kickerSlices(const Ops& o, const BodyP& p) {
    St st = identity(o);
    const double ds = p.L / p.nsl;
    for (int i = 0; i < p.nsl; ++i) {
        st = drift(o, st, ds / 2.0);
        st[1][0] += p.cx / p.nsl; st[3][0] += p.cy / p.nsl;
        st = drift(o, st, ds / 2.0);
    }
    return st;
}

inline Body makeBody(const Ops& o, const BodyP& p) {
    Body b;
    if (p.nsl == 0) {
        if (p.type == 2) {                                    // «ящик» точно: постоянная сила по длине
            BodyP q = p; q.type = 1; q.k1 = q.k1v = q.k2 = q.k3 = q.ks = 0.0; q.mp = false;
            q.cx = p.cx / p.L; q.cy = p.cy / p.L;
            b.m = flow(o, fieldOf(o, q), p.L);
        } else b.m = flow(o, fieldOf(o, p), p.L);
    } else if (p.type == 0) b.m = sectorSlices(o, p);
    else if (p.type == 1) b.m = multipoleSlices(o, p);
    else b.m = kickerSlices(o, p);
    return b;
}

// ---- края изгиба (ядро Element::body_sector: FSE — kE·fs, ψ·fs, kv·fs; edge_order 2 — TRANSPORT applyEdge2)
inline St sectorEdge(const Ops& o, const St& st, const Element& e, int which) {
    const double kE0 = which < 0 ? e.kEdge1 : e.kEdge2, ed = which < 0 ? e.edge1 : e.edge2, psi = which < 0 ? e.psi1 : e.psi2;
    const double fs = 1.0 + e.fse;
    const bool fse = e.fse != 0.0;
    const double kE = fse ? kE0 * fs : kE0, psf = fse ? psi * fs : psi;
    // kv(δ) = tg(E − ψ/(1+δ))/ρ (ψ = 0 — kE без пересчёта), ×fs при FSE
    S kv;
    S one = addc(st[5], 1.0);
    if (psf != 0.0) kv = e.rinv * o.tan(addc((-psf) * o.inv(one), ed));
    else kv = o.cst(kE0);
    if (fse) kv = fs * kv;
    if (e.edge_order < 2) {
        St r = st;
        r[1] = st[1] + kE * st[0];
        r[3] = st[3] - o.mul(kv, st[2]);
        return r;
    }
    const double h = 1.0 / (-e.Leff / e.theta0);              // как ρ0 = −L/θ0 эталона
    const double sg = (h < 0.0) ? -1.0 : 1.0, ha0 = std::fabs(h), ha = ha0 * (fse ? fs : 1.0);
    if (ha == 0.0) return st;
    S pz = o.sqrt(o.mul(one, one) - o.mul(st[1], st[1]) - o.mul(st[3], st[3]));
    S ipz = o.inv(pz), ione = o.inv(one);
    S x0 = sg * st[0], xp0 = sg * o.mul(st[1], ipz), y0 = st[2], yp0 = o.mul(st[3], ipz);
    S hh = ha * ione;
    const double t = kE / ha, t2 = t * t, s2 = 1.0 + t2, nn = -e.k1 / (ha0 * ha0), w = (double)which;
    S h2 = o.mul(hh, hh);
    S R21 = kE * ione, R43 = -o.mul(kv, ione);
    S T111 = (w / 2.0 * t2) * hh, T133 = (-w / 2.0 * s2) * hh;
    S T211 = (which == -1) ? (-nn * t) * h2 : (-(nn + t2 / 2.0) * t) * h2;
    S T221 = (-w * t2) * hh, T331 = T221, T441 = -T331;
    S T233 = (which == -1) ? ((nn + 0.5 + t2) * t) * h2 : ((nn - t2 / 2.0) * t) * h2;
    S T243 = (w * t2) * hh, T432 = (w * s2) * hh;
    S T431 = ((2.0 * nn + (which == 1 ? s2 : 0.0)) * t) * h2;
    S xx = o.mul(x0, x0), yy = o.mul(y0, y0), xy = o.mul(x0, y0);
    S xn = x0 + o.mul(T111, xx) + o.mul(T133, yy);
    S xpn = xp0 + o.mul(R21, x0) + o.mul(T211, xx) + o.mul(T221, o.mul(x0, xp0)) + o.mul(T233, yy)
            + o.mul(T243, o.mul(y0, yp0));
    S yn = y0 + o.mul(T331, xy);
    S ypn = yp0 + o.mul(R43, y0) + o.mul(T441, o.mul(yp0, x0)) + o.mul(T431, xy) + o.mul(T432, o.mul(xp0, y0));
    S iq = o.inv(o.sqrt(addc(o.mul(xpn, xpn) + o.mul(ypn, ypn), 1.0)));
    St r = st;
    r[0] = sg * xn; r[1] = sg * o.mul(one, o.mul(xpn, iq)); r[2] = yn; r[3] = o.mul(one, o.mul(ypn, iq));
    return r;
}

// Жёсткий край квадруполя (ring_map._qfringe).
inline St qfringe(const Ops& o, const St& st, double k1, double sgn) {
    S P = addc(st[5], 1.0);
    S iP = o.inv(P);
    S u = (sgn * k1 / 12.0) * iP;
    const S &x = st[0], &px = st[1], &y = st[2], &py = st[3];
    S x2 = o.mul(x, x), y2 = o.mul(y, y), xy = o.mul(x, y);
    S gx = o.mul(o.mul(u, x2 + 3.0 * y2), x);
    S gy = o.mul(o.mul(u, y2 + 3.0 * x2), y);
    S dpx = 3.0 * o.mul(u, 2.0 * o.mul(xy, py) - o.mul(x2 + y2, px));
    S dpy = 3.0 * o.mul(u, 2.0 * o.mul(xy, px) - o.mul(x2 + y2, py));
    S t = st[4] - o.mul(o.mul(gy, py) - o.mul(gx, px), iP);
    return { x + gx, px + dpx, y - gy, py - dpy, t, st[5] };
}

// Точный соленоид (ring_map._solenoid).
inline St solenoid(const Ops& o, const St& st, double ksol, double L) {
    const double k = 0.5 * ksol;
    S P = addc(st[5], 1.0);
    S pix = st[1] + k * st[2], piy = st[3] - k * st[0];
    S ipz = o.inv(o.sqrt(o.mul(P, P) - o.mul(pix, pix) - o.mul(piy, piy)));
    S phi = (2.0 * k * L) * ipz, s, c;
    o.sinCos(phi, s, c);
    S onec = o.cst(1.0) - c;
    S x1 = st[0] + (1.0 / (2.0 * k)) * (o.mul(pix, s) + o.mul(piy, onec));
    S y1 = st[2] + (1.0 / (2.0 * k)) * (o.mul(piy, s) - o.mul(pix, onec));
    S pix1 = o.mul(pix, c) + o.mul(piy, s), piy1 = o.mul(piy, c) - o.mul(pix, s);
    return { x1, pix1 - k * y1, y1, piy1 + k * x1, st[4] + L * o.mul(P, ipz), st[5] };
}

// Матричный элемент (ring_map._matrix): z′ = C + R·z + Σ T z z (без t), путь t += L + z′₄.
inline St matrixEl(const Ops& o, const St& st, const Element& e) {
    St out;
    const int zi[6] = { 0, 1, 2, 3, -1, 5 };
    for (int i = 0; i < 6; ++i) {
        S v = o.cst(e.mat_on && e.mC.size() == 6 ? e.mC[i] : 0.0);
        for (int j = 0; j < 6; ++j) {
            if (j == 4) continue;
            const double r = (e.mat_on && e.mR.size() == 36) ? e.mR[i * 6 + j] : (i == j ? 1.0 : 0.0);
            if (r != 0.0) v += r * st[zi[j]];
        }
        if (e.mat_on && e.mT.size() == 216)
            for (int j = 0; j < 6; ++j) for (int q = 0; q < 6; ++q) {
                const double T = e.mT[(i * 6 + j) * 6 + q];
                if (T == 0.0 || j == 4 || q == 4) continue;
                v += T * o.mul(st[zi[j]], st[zi[q]]);
            }
        out[i] = v;
    }
    out[4] = addc(st[4] + out[4], e.Leff);
    return out;
}

// Тонкий мультиполь (ring_map._thin).
inline St thin(const Ops& o, const St& st, const Element& e) {
    const size_t NN = std::max(e.mpB.size(), e.mpA.size());
    auto B = [&](size_t q) { return q < e.mpB.size() ? e.mpB[q] : 0.0; };
    auto Aa = [&](size_t q) { return q < e.mpA.size() ? e.mpA[q] : 0.0; };
    const int N = (int)NN - 1;
    S re = o.cst(B(N)), im = o.cst(Aa(N));
    for (int q = N - 1; q >= 0; --q) {
        S r2 = addc(o.mul(re, st[0]) - o.mul(im, st[2]), B(q));
        S i2 = addc(o.mul(im, st[0]) + o.mul(re, st[2]), Aa(q));
        re.swap(r2); im.swap(i2);
    }
    St r = st;
    r[1] = addc(st[1] - re, e.hkick); r[3] = addc(st[3] + im, e.vkick);
    return r;
}

inline void kickOut(St& st, const Element& e) {               // кик коррекции на выходе тела (Element::withKick)
    if (e.hkick != 0.0 || e.vkick != 0.0) { st[1][0] += e.hkick; st[3][0] += e.vkick; }
}

// Параметры тела узла (ring_map._body_map / _kicker_map); false — тело не нужно (не сектор, не кик, не «ящик»).
inline bool bodyParams(const Node& nd, int slices, BodyP& p) {
    const Element& e = nd.phys;
    const an::ElInfo I = an::elInfo(nd);
    const double L = e.Leff;
    if (I.sector) {
        p.type = 0; p.L = L;
        const double rho0 = -L / e.theta0;
        p.h = 1.0 / rho0; p.b1 = e.k1 * rho0; p.b2 = e.k2 * rho0; p.b3 = e.k3 * rho0;
        p.fs = 1.0 + e.fse;
    } else if (I.kick) {
        p.type = 1; p.L = L; p.k1 = e.k1; p.k1v = e.k1v; p.k2 = e.k2; p.k3 = e.k3;
        p.cx = (e.theta0 + e.hkick) / L; p.cy = e.vkick / L;
    } else if ((I.th != 0.0 || I.vk != 0.0) && L != 0.0) {
        p.type = 2; p.L = L; p.cx = I.th; p.cy = I.vk;
        p.nsl = slices == 0 ? 0 : (slices < 0 ? e.nsl_box : slices);
        if (p.nsl <= 0 && slices != 0) p.nsl = 40;
        return true;
    } else return false;
    if (p.type <= 1) {
        p.ks = e.ks;
        if (e.mp_on) { p.mp = true; p.mpB = e.mpB; p.mpA = e.mpA; }
        if (slices != 0) {
            p.nsl = slices < 0 ? e.nsl : slices;
            p.yd = e.ys.d; p.yk = e.ys.k;
        }
    }
    return true;
}

// ---------------------------------------------------------------- оборот
// Вход: N slices design_mev mass charge (slices: 0 — точные тела, −1 — срезы трекера, n > 0 — n срезов у всех).
// Выход: st j N n6 | 6·n6 коэффициентов (x, px, y, py, t, δ) в порядке мономов эталона; st: 0 — ок, 1 — элемент j
// не поддержан (линза-пучок, 6D встречный, сепаратор, экспонента вещества у не-e±), 2 — ряд вне области (корень из
// неположительного, деление на нуль у элемента j; j = n — стык к финишу). При st ≠ 0 — только заголовок.
inline std::vector<double> oneTurnFlat(const std::vector<Node>& mags, const Node& plane, const Node& fin,
                                       const std::vector<double>& in, int nthreads = 1) {
    if (in.size() < 5) throw std::runtime_error("ANMAP: ожидается N slices design_mev mass charge");
    const int N = (int)in[0], slices = (int)in[1];
    Ctx cx; cx.design_mev = in[2]; cx.mass = in[3]; cx.charge = in[4];
    cx.pp_none = (cx.mass == MC2_MEV && cx.charge == -1.0);
    const Alg& A = alg(N);
    Pool chainPool;                                          // пул рядов цепочки (один поток); тела — кучей
    const Ops ob(A), o(A, &chainPool);
    const long n = (long)mags.size();
    auto head = [&](int st, long j) { return std::vector<double>{ (double)st, (double)j, (double)N, (double)A.n6 }; };
    // тела: уникальные ключи в порядке появления, затем параллельно
    std::vector<int> bodyOf(n, -1);
    std::vector<BodyP> uniq;
    std::map<std::vector<double>, int, KeyLess> seen;
    for (long j = 0; j < n; ++j) {
        const Node& nd = mags[j];
        int bk = an::bodyKind(nd, cx);
        if (bk < 0) return head(1, j);
        if (bk != 0) continue;
        if (nd.phys.mp_on && nd.phys.Leff == 0.0) continue;
        BodyP p;
        if (!bodyParams(nd, slices, p)) continue;
        auto key = p.key();
        auto it = seen.find(key);
        if (it == seen.end()) { it = seen.emplace(key, (int)uniq.size()).first; uniq.push_back(p); }
        bodyOf[j] = it->second;
    }
    std::vector<Body> bodies(uniq.size());
    std::vector<char> bad(uniq.size(), 0);
    #pragma omp parallel for num_threads(nthreads > 0 ? nthreads : 1) schedule(dynamic, 1)
    for (long u = 0; u < (long)uniq.size(); ++u) {
        try { bodies[u] = makeBody(ob, uniq[u]); } catch (const DomainErr&) { bad[u] = 1; }
    }
    for (long j = 0; j < n; ++j) if (bodyOf[j] >= 0 && bad[bodyOf[j]]) return head(2, j);
    St st = identity(o);
    long j = 0;
    try {
        const Frame* prev = &plane.fr_out;
        for (j = 0; j < n; ++j) {
            const Node& nd = mags[j];
            const Element& e = nd.phys;
            st = junction(o, st, *prev, nd.fr_in, nd.same_plane_as_prev);
            prev = &nd.fr_out;
            const int bk = an::bodyKind(nd, cx);
            if (bk == 1) { st = matrixEl(o, st, e); kickOut(st, e); continue; }
            if (bk == 2) { st = solenoid(o, st, e.sol_ks, e.Leff); kickOut(st, e); continue; }
            if (bk == 3) {                                           // вещество: p → f·p
                const double thick = e.matter_t >= 0.0 ? e.matter_t : e.Leff;
                const double f = an::expFast(-thick / e.matter_X0);
                st = drift(o, st, e.Leff);
                st[1] = f * st[1]; st[3] = f * st[3]; st[5] = addc(f * st[5], f - 1.0);
                kickOut(st, e); continue;
            }
            if (bk == 4) {                                           // ионизационная потеря ΔE
                const double thick = e.matter_t >= 0.0 ? e.matter_t : e.Leff;
                const double dE = e.matter_dedx * thick, pc = cx.design_mev, m = cx.mass;
                st = drift(o, st, e.Leff);
                S P0 = addc(st[5], 1.0);
                S E1 = addc(o.sqrt(addc((pc * pc) * o.mul(P0, P0), m * m)), -dE);
                S P1 = (1.0 / pc) * o.sqrt(addc(o.mul(E1, E1), -(m * m)));
                S f = o.mul(P1, o.inv(P0));
                st[1] = o.mul(f, st[1]); st[3] = o.mul(f, st[3]); st[5] = addc(P1, -1.0);
                kickOut(st, e); continue;
            }
            if (e.mp_on && e.Leff == 0.0) { st = thin(o, st, e); continue; }
            const an::ElInfo I = an::elInfo(nd);
            if (I.sector) {
                st = sectorEdge(o, st, e, -1);
                st = compose(o, bodies[bodyOf[j]], st);
                st = sectorEdge(o, st, e, +1);
                kickOut(st, e); continue;
            }
            if (I.kick) {
                const int fr = e.k1 != 0.0 ? e.qfringe : 0;
                if (fr & 1) st = qfringe(o, st, e.k1, 1.0);
                st = compose(o, bodies[bodyOf[j]], st);
                if (fr & 2) st = qfringe(o, st, e.k1, -1.0);
                continue;
            }
            if (I.th != 0.0 || I.vk != 0.0) {
                if (e.Leff == 0.0) { st[1][0] += I.th; st[3][0] += I.vk; continue; }
                st = compose(o, bodies[bodyOf[j]], st);
                continue;
            }
            st = drift(o, st, e.Leff);
        }
        st = junction(o, st, *prev, fin.fr_in, false);
    } catch (const DomainErr&) { return head(2, j); }
    std::vector<double> out = head(0, -1);
    const size_t off = out.size();
    out.resize(off + 6 * (size_t)A.n6, 0.0);
    for (int i = 0; i < 6; ++i) {
        double* q = out.data() + off + (size_t)i * A.n6;
        for (int k = 0; k < A.n; ++k) q[A.to6[k]] = st[i][k];
    }
    out[off + 4 * (size_t)A.n6 + 1 + 4] = 1.0;                       // t' = t + g
    return out;
}

} // namespace da
} // namespace mc
