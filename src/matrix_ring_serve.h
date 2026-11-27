// matrix_ring_serve.h — СЕРВЕР КОЛЬЦА для анализа (ring_analysis / сверка с elegant) на C++-ядре.
//
// Дословный порт ring_analysis.Ring (Python): кольцо из решётки БД в её собственном порядке, плоскость
// наблюдения перед первым магнитом (start_before_first_m), оборот = плоскость → все магниты → плоскость,
// время t после оборота — запаздывание относительно света, ВЧ как RFCA elegant с FIDUCIAL="light".
// Поверх — пакетные запросы: трек N оборотов, пооборотные координаты у плоскости, координаты на выходе
// каждого магнита, координаты после каждого среза изгиба (для диффузии квантового излучения). Частицы
// независимы и считаются параллельно (OpenMP); у каждой свой генератор квантового возбуждения.
//
// Протокол (stdin/stdout, двоичный): строка-команда, затем полезная нагрузка — float64 little-endian.
//   TRACK n turns        + n·6 чисел     → OK m + m чисел (NaN у потерянных)
//   TBT n turns limit    + n·6           → OK m + n·(turns+1)·6 (NaN после потери; limit ≤ 0 — без порога)
//   ELEM n               + n·6           → OK m + n·(n_mag+1)·6 (выход каждого магнита + плоскость)
//   PIECES n             + n·6           → OK m + n·(n_pieces+1)·6 (старт + после каждого куска)
//   JUNCTION n           + 24 + n·6      → OK m + n·6 (стык плоскостей A→B: p, axis, u, v каждой)
//   PIECEMETA / INFO                     → OK k + k текстовых строк
//   DESCRIBE                             → OK m + описание узлов (DESCRIBE_COLS × n_mag + 24 числа плоскости)
//   KICK j theta | VKICK j theta | YAW j alpha | DK j dk | DKV j dk | DSK j dk | DK2 j dk | DK3 j dk | RESET → OK 0
//     (DK — k1 и k1v вместе, как возбуждение квадруполя; DKV — только вертикальный k1v)
//   BSCALE j f → OK 0: угол и грани изгиба j = f × исходные, рамки заново (живой зазор: поле полюсов ИД ∝ K)
//   RF on volt_mv harmonic phase_deg freq_hz → OK 0 (параметры ВЧ на лету; переживает RESET)
// Срезы (PIECES/PIECEMETA) — копии магнитов: возмущения KICK..DK3 помечают их устаревшими, и они лениво
// пересобираются перед следующим PIECES/PIECEMETA (YAW меняет только рамки магнита — их срезы читают напрямую).
//
// РЕЗОНАТОРЫ УСТАНОВКИ (rf_cavities.csv по lattice_id, как beam_injection.load_cavities). Нет строк ⇒ ВЧ на
// плоскости наблюдения в конце оборота (как всегда). Есть ⇒ при включённом ВЧ кик на каждом резонаторе в своём
// промежутке (часы: запаздывание τ = t0 + Σ Δt_raw/β − (s_c/C)·C_RF) и в конце оборота — только резонатор
// в плоскости наблюдения. Одиночные пролёты ELEM/PIECES применяют резонаторы внутри пути (иначе 6D-орбита
// после резонатора неверна), конец оборота — только turn().
//
// ИСТОЧНИК РЕШЁТКИ. Сервер читает таблицы ws (readLineSpec/readCavities). Модуль расширения (src/py_engine.cpp)
// может задать RingModel::spec/cav_spec — описание линии из Python-модели Machine: тогда build() (и RESET)
// собирает кольцо из памяти, без чтения диска. Узлы в обоих случаях строит одна функция buildLineFrom.
//
// ЧАСТОТА ВЧ. freq_hz ≤ 0 ⇒ f_RF = h·c/C (резонатор настроен на геометрический периметр — как было всегда).
// freq_hz > 0 ⇒ «длина ВЧ-оборота» C_RF = h·c/f_RF: за оборот опорные часы уходят на C_RF (не на C), фаза
// 2πh·t/C_RF. Расстройка Δf сдвигает равновесную энергию δ ≈ −Δf/(η·f) — ВЧ-частота становится актуатором.
#pragma once
#include "matrix_ring.h"
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace mc {

struct RingConfig {
    int lattice = 1;
    double lead = std::numeric_limits<double>::quiet_NaN();   // NaN ⇒ половина замыкающего промежутка
    double design_mev = 6000.0;
    bool sr = false, isr = false;
    int nsl = SECTOR_NSLICES, order = 4;
    bool rf = false; double volt_mv = 0, harmonic = 0, phase_deg = 0;
    double freq_hz = 0;                              // ≤ 0 ⇒ f_RF = h·c/C (C_RF = периметр); > 0 ⇒ C_RF = h·c/f_RF
    uint64_t seed = 12345;
};

struct Piece { int mag; bool junction; Element el; };

// ОПИСАНИЕ УЗЛОВ (команда DESCRIBE, модуль: Ring.describe_flat) — ТЕКУЩЕЕ состояние ядра для Python-описания
// магнитов (ring_cpp.CppRing.mags/plane): аналитика видит ровно то кольцо, которое трекает ядро, со всеми
// возмущениями, без второй сборки решётки. Плоский массив: n_mag строк по столбцам DESCRIBE_COLS («имя:ширина»,
// ширина 1 опускается; рамка — p, axis, u, v по 3), затем 24 числа плоскости наблюдения (fr_in, fr_out).
// Разбор — ring_cpp.parse_describe. Флаги и целые — как double.
constexpr const char* DESCRIBE_COLS =
    "center:3 axis:3 uhat:3 vhat:3 entry:3 exit:3 fr_in:12 fr_out:12 Leff theta0 k1 k1v k2 k3 ks hkick vkick "
    "edge1 edge2 kEdge1 kEdge2 psi1 psi2 rinv rad_coef isr_coef lf1 lf2 theta0_0 edge1_0 edge2_0 "
    "sector kick same_plane_as_prev nsl nsl_box";

struct RingModel {
    RingConfig cfg;
    std::string ws;
    bool nsl_dev_explicit = false;                   // true ⇒ срезы по типу из nsl_dev (расширение), иначе env SS_NSL_DEV
    std::map<std::string, int> nsl_dev;
    // Источник решётки: spec задан ⇒ магниты и резонаторы из него (модуль расширения, Python-модель Machine),
    // RESET/build() пересобирает кольцо из памяти без чтения диска; иначе — таблицы ws (как всегда).
    std::shared_ptr<const LineSpec> spec;
    std::shared_ptr<const std::vector<CavitySpec>> cav_spec;
    std::vector<Node> mags;
    Node plane;
    std::vector<double> s_in, s_out;
    double circumference = 0.0;
    double c_rf = 0.0;                               // длина ВЧ-оборота: периметр или h·c/f_RF (setRf)
    std::vector<Piece> pieces;                       // читать через currentPieces(): после возмущения устаревают
    bool pieces_stale = false;
    std::vector<std::vector<Node>> cav_before;       // резонаторы в промежутке ПЕРЕД mags[j]
    std::vector<Node> cav_tail;                      // после последнего магнита, до плоскости
    double end_share = -1.0;                         // доля резонаторов в плоскости наблюдения (< 0 ⇒ нет)
    bool has_cav = false;
    uint64_t requests = 0;
    // Потоков OpenMP на пакетный запрос: 0 — все доступные (как всегда). Копии машины, работающие параллельно
    // (столбцы отклика по клонам), ставят себе долю потоков, чтобы не забивать ядра процессора друг другу.
    int threads = 0;
    int nthreads() const {
#ifdef _OPENMP
        return threads > 0 ? threads : omp_get_max_threads();
#else
        return 1;
#endif
    }

    void build() {
        Settings stg;
        if (spec)
            mags = buildLineFrom(*spec, cfg.design_mev, cfg.sr || cfg.isr, stg, cfg.nsl, cfg.order, cfg.isr,
                                 nsl_dev_explicit ? nsl_dev : nslByDev());
        else
            mags = buildLine(ws, cfg.lattice, cfg.design_mev, cfg.sr || cfg.isr, stg, cfg.nsl, cfg.order, cfg.isr,
                             nsl_dev_explicit ? &nsl_dev : nullptr);
        if (mags.empty()) throw std::runtime_error("решётка пуста");
        const Node& m0 = mags.front(); const Node& m1 = mags.back();
        double gap = dot(m0.fr_in.p - m1.fr_out.p, m1.fr_out.axis);
        double d0 = std::isnan(cfg.lead) ? gap / 2.0 : cfg.lead;
        plane = makePlane(m0.fr_in.p - m0.fr_in.axis * d0, m0.fr_in.axis);
        s_in.clear(); s_out.clear();
        double s = d0;
        for (size_t j = 0; j < mags.size(); ++j) {
            if (j) s += dot(mags[j].fr_in.p - mags[j - 1].fr_out.p, mags[j - 1].fr_out.axis);
            s_in.push_back(s); s += mags[j].phys.Leff; s_out.push_back(s);
        }
        circumference = s + dot(plane.fr_in.p - m1.fr_out.p, m1.fr_out.axis);
        updateRf();
        setupCavities();
        buildPieces();
    }

    // Резонаторы установки на кольце — те же правила, что beam_injection.build_path (старт = плоскость наблюдения).
    void setupCavities() {
        cav_before.assign(mags.size(), {}); cav_tail.clear(); end_share = -1.0; has_cav = false;
        std::vector<CavitySpec> cav = cav_spec ? *cav_spec : (spec ? std::vector<CavitySpec>() : readCavities(ws, cfg.lattice));
        if (cav.empty()) return;
        ExpPlanes ep; ep.start.c = plane.center; ep.start.n = plane.axis; ep.has_finish = false;
        Injection path = buildPath(mags, ep, cav, Settings(), true);
        size_t j = 0;
        for (const Node& nd : path.ordered) {
            if (nd.cavity) { if (j < mags.size()) cav_before[j].push_back(nd); else cav_tail.push_back(nd); }
            else ++j;
        }
        end_share = path.end_share; has_cav = true;
    }

    // Длина ВЧ-оборота из конфига: без частоты — ровно периметр (бит-в-бит прежнее поведение).
    void updateRf() {
        c_rf = (cfg.freq_hz > 0) ? cfg.harmonic * C_LIGHT / cfg.freq_hz : circumference;
    }

    // RF on V h φ f — параметры ВЧ на лету (контур ВЧ-частоты); живут в cfg ⇒ переживают RESET.
    void setRf(bool on, double volt_mv, double harmonic, double phase_deg, double freq_hz) {
        if (on && !(harmonic > 0)) throw std::runtime_error("RF: кратность h должна быть > 0");
        cfg.rf = on; cfg.volt_mv = volt_mv; cfg.harmonic = harmonic; cfg.phase_deg = phase_deg;
        cfg.freq_hz = freq_hz;
        updateRf();
    }

    // Изгиб → его срезы (копии с L/N, θ/N, одним срезом и краями только на крайних) — ring_analysis._bend_slices.
    // Доп. кик hkick/vkick body() кладёт ПОСЛЕ тела ⇒ у срезов — только на последнем (иначе он вошёл бы N раз).
    void buildPieces() {
        pieces.clear();
        for (size_t j = 0; j < mags.size(); ++j) {
            const Element& m = mags[j].phys;
            if (m.sector) {
                int N = m.nsl;
                for (int i = 0; i < N; ++i) {
                    Element c = m;
                    c.Leff = m.Leff / N; c.theta0 = m.theta0 / N; c.nsl = 1;
                    c.kEdge1 = (i == 0) ? m.kEdge1 : 0.0;
                    c.kEdge2 = (i == N - 1) ? m.kEdge2 : 0.0;
                    c.psi1 = (i == 0) ? m.psi1 : 0.0;          // фриндж грани — тоже только на крайних срезах
                    c.psi2 = (i == N - 1) ? m.psi2 : 0.0;
                    c.hkick = (i == N - 1) ? m.hkick : 0.0;
                    c.vkick = (i == N - 1) ? m.vkick : 0.0;
                    c.precache();
                    pieces.push_back({ (int)j, i == 0, c });
                }
            } else {
                pieces.push_back({ (int)j, true, m });
            }
        }
        pieces_stale = false;
    }

    // Срезы по ТЕКУЩИМ магнитам: после KICK/VKICK/DK/DKV/BSCALE/DSK/DK2/DK3 копии в pieces устарели — пересобрать.
    // Число кусков от возмущений не меняется (изгиб определяет θ0, его они не трогают) ⇒ READY n_pieces верен.
    const std::vector<Piece>& currentPieces() {
        if (pieces_stale) buildPieces();
        return pieces;
    }

    // Раскладка — DESCRIBE_COLS (70 чисел на узел) + 24 числа плоскости.
    std::vector<double> describeFlat() const {
        std::vector<double> out;
        out.reserve(mags.size() * 70 + 24);
        auto v3 = [&](const Vec3& v) { out.push_back(v.x); out.push_back(v.y); out.push_back(v.z); };
        auto fr = [&](const Frame& f) { v3(f.p); v3(f.axis); v3(f.u); v3(f.v); };
        for (const Node& nd : mags) {
            const Element& e = nd.phys;
            v3(nd.center); v3(nd.axis); v3(nd.uhat); v3(nd.vhat); v3(nd.entry); v3(nd.exit);
            fr(nd.fr_in); fr(nd.fr_out);
            const double s[] = { e.Leff, e.theta0, e.k1, e.k1v, e.k2, e.k3, e.ks, e.hkick, e.vkick, e.edge1, e.edge2,
                                 e.kEdge1, e.kEdge2, e.psi1, e.psi2, e.rinv, e.rad_coef, e.isr_coef, e.lf1, e.lf2,
                                 nd.theta0_0, nd.edge1_0, nd.edge2_0,
                                 e.sector ? 1.0 : 0.0, e.kick ? 1.0 : 0.0, nd.same_plane_as_prev ? 1.0 : 0.0,
                                 (double)e.nsl, (double)e.nsl_box };
            out.insert(out.end(), std::begin(s), std::end(s));
        }
        fr(plane.fr_in); fr(plane.fr_out);
        return out;
    }

    double beta(double d) const {
        double pc = cfg.design_mev * (1.0 + d);
        return pc / std::sqrt(pc * pc + MC2_MEV * MC2_MEV);
    }

    // RFCA: ΔE = e·V·share·sin(φ + 2πh·t/C_RF); канонические поперечные импульсы не меняются — Ring.rf_kick.
    double rfKick(double t, double d, double share = 1.0) const {
        const double PI = 3.14159265358979323846;
        double dE = (cfg.volt_mv * share) * std::sin(cfg.phase_deg * PI / 180.0 + 2.0 * PI * cfg.harmonic * t / c_rf);
        double pc = cfg.design_mev * (1.0 + d);
        double E = std::sqrt(pc * pc + MC2_MEV * MC2_MEV) + dE;
        return std::sqrt(E * E - MC2_MEV * MC2_MEV) / cfg.design_mev - 1.0;
    }

    static bool finite(const State& s) {
        return std::isfinite(s.x) && std::isfinite(s.px) && std::isfinite(s.y) && std::isfinite(s.py)
            && std::isfinite(s.t) && std::isfinite(s.delta);
    }

    // Резонатор внутри пролёта: отрезок до него → запаздывание τ, кик δ (t остаётся «сырым» путём) — Ring._kick_at.
    void cavKick(State& s, const Node& c, RfClock& k) const {
        k.acc = k.acc + (s.t - k.raw) / beta(s.delta); k.raw = s.t; k.fired = true;
        double tau = k.t0 + k.acc - (c.s_c / circumference) * c_rf;
        s.delta = rfKick(tau, s.delta, c.cav_share);
    }
    // Дрейф prev → резонаторы промежутка перед mags[j] (j = n — хвост до плоскости) с киками.
    void passCavities(State& s, const Frame*& prev, size_t j, RfClock& k) const {
        const std::vector<Node>& cs = (j < mags.size()) ? cav_before[j] : cav_tail;
        for (const Node& c : cs) { s = modified_drift(s, *prev, c.fr_in, false); cavKick(s, c, k); prev = &c.fr_out; }
    }
    bool cavOn() const { return has_cav && cfg.rf; }

    // Один оборот — Ring.turn. false ⇒ частица потеряна.
    bool turn(State& st, IsrRng* rng) const {
        double t0 = st.t;
        if (cavOn()) {
            RfClock k; k.start(t0);
            try {
                State s = st; const Frame* prev = &plane.fr_out;
                for (size_t j = 0; j < mags.size(); ++j) {
                    passCavities(s, prev, j, k);
                    s = modified_drift(s, *prev, mags[j].fr_in, mags[j].same_plane_as_prev);
                    s = mags[j].body(s, rng); prev = &mags[j].fr_out;
                }
                passCavities(s, prev, mags.size(), k);
                s = modified_drift(s, *prev, plane.fr_in, false);
                s.t = k.fired ? t0 + (k.acc + (s.t - k.raw) / beta(s.delta)) - c_rf
                              : t0 + (s.t - t0) / beta(s.delta) - c_rf;
                if (end_share > 0) s.delta = rfKick(s.t, s.delta, end_share);
                if (!finite(s)) return false;
                st = s;
                return true;
            } catch (const ParticleLost&) {
                return false;
            }
        }
        try {
            State s = modified_drift(st, plane.fr_out, mags[0].fr_in, mags[0].same_plane_as_prev);
            s = mags[0].body(s, rng);
            for (size_t j = 1; j < mags.size(); ++j) {
                s = modified_drift(s, mags[j - 1].fr_out, mags[j].fr_in, mags[j].same_plane_as_prev);
                s = mags[j].body(s, rng);
            }
            s = modified_drift(s, mags.back().fr_out, plane.fr_in, false);
            s.t = t0 + (s.t - t0) / beta(s.delta) - (cfg.rf ? c_rf : circumference);   // запаздывание от часов ВЧ
            if (cfg.rf) s.delta = rfKick(s.t, s.delta);
            if (!finite(s)) return false;
            st = s;
            return true;
        } catch (const ParticleLost&) {
            return false;
        }
    }

    // ОСТАТОК оборота с выхода элемента k (строка k track_elements) до плоскости + конец оборота как в turn():
    // ВЧ в конце пролёта, резонаторы только ПОСЛЕ k. st — в рамке выхода mags[k]; st.t — сырой путь, как его
    // пишет track_elements; t0 — время начала этого оборота (у частицы, стартовавшей с плоскости, — её t).
    // Нужен локальному импульсному аксептансу: частица «рождается» в точке k со скачком δ и дальше обходит
    // кольцо как обычно. false ⇒ потеряна.
    bool turnFrom(State& st, size_t k, double t0, IsrRng* rng) const {
        if (k >= mags.size()) return false;
        try {
            State s = st; const Frame* prev = &mags[k].fr_out;
            if (cavOn()) {
                RfClock kc; kc.start(t0);
                kc.acc = (s.t - t0) / beta(s.delta); kc.raw = s.t;     // путь до k часы ВЧ считают пройденным
                for (size_t j = k + 1; j < mags.size(); ++j) {
                    passCavities(s, prev, j, kc);
                    s = modified_drift(s, *prev, mags[j].fr_in, mags[j].same_plane_as_prev);
                    s = mags[j].body(s, rng); prev = &mags[j].fr_out;
                }
                passCavities(s, prev, mags.size(), kc);
                s = modified_drift(s, *prev, plane.fr_in, false);
                s.t = t0 + (kc.acc + (s.t - kc.raw) / beta(s.delta)) - c_rf;
                if (end_share > 0) s.delta = rfKick(s.t, s.delta, end_share);
            } else {
                for (size_t j = k + 1; j < mags.size(); ++j) {
                    s = modified_drift(s, *prev, mags[j].fr_in, mags[j].same_plane_as_prev);
                    s = mags[j].body(s, rng); prev = &mags[j].fr_out;
                }
                s = modified_drift(s, *prev, plane.fr_in, false);
                s.t = t0 + (s.t - t0) / beta(s.delta) - (cfg.rf ? c_rf : circumference);
                if (cfg.rf) s.delta = rfKick(s.t, s.delta);
            }
            if (!finite(s)) return false;
            st = s;
            return true;
        } catch (const ParticleLost&) {
            return false;
        }
    }

    uint64_t particleSeed(size_t p) const {        // splitmix64 от (seed, номер запроса, номер частицы)
        uint64_t z = cfg.seed + 0x9E3779B97F4A7C15ULL * (requests * 1000003ULL + p + 1);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }

    // ---- пакетные запросы ------------------------------------------------------------------------
    std::vector<double> track(const std::vector<State>& in, int turns) {
        ++requests;
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        std::vector<double> out(in.size() * 6, NaN);
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
        for (long p = 0; p < (long)in.size(); ++p) {
            IsrRng rng(particleSeed(p)); IsrRng* r = cfg.isr ? &rng : nullptr;
            State s = in[p]; bool ok = true;
            for (int k = 0; k < turns && ok; ++k) ok = turn(s, r);
            if (ok) { double* o = &out[p * 6]; o[0] = s.x; o[1] = s.px; o[2] = s.y; o[3] = s.py; o[4] = s.t; o[5] = s.delta; }
        }
        return out;
    }

    std::vector<double> tbt(const std::vector<State>& in, int turns, double limit) {
        ++requests;
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        size_t row = (size_t)(turns + 1) * 6;
        std::vector<double> out(in.size() * row, NaN);
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
        for (long p = 0; p < (long)in.size(); ++p) {
            IsrRng rng(particleSeed(p)); IsrRng* r = cfg.isr ? &rng : nullptr;
            State s = in[p];
            auto put = [&](int k, const State& q) {
                double* o = &out[p * row + (size_t)k * 6];
                o[0] = q.x; o[1] = q.px; o[2] = q.y; o[3] = q.py; o[4] = q.t; o[5] = q.delta;
            };
            put(0, s);
            for (int k = 0; k < turns; ++k) {
                if (!turn(s, r)) break;
                if (limit > 0 && (std::fabs(s.x) > limit || std::fabs(s.y) > limit)) break;
                put(k + 1, s);
            }
        }
        return out;
    }

    // Пооборотный трек со стартом с ВЫХОДА элемента k: строка 0 — начальное состояние (рамка выхода k), строка 1 —
    // плоскость после остатка оборота (turnFrom), далее — полные обороты. Как tbt: NaN после потери/выхода за limit.
    std::vector<double> tbtFrom(const std::vector<State>& in, size_t k, double t0, int turns, double limit) {
        ++requests;
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        size_t row = (size_t)(turns + 2) * 6;
        std::vector<double> out(in.size() * row, NaN);
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
        for (long p = 0; p < (long)in.size(); ++p) {
            IsrRng rng(particleSeed(p)); IsrRng* r = cfg.isr ? &rng : nullptr;
            State s = in[p];
            auto put = [&](int i, const State& q) {
                double* o = &out[p * row + (size_t)i * 6];
                o[0] = q.x; o[1] = q.px; o[2] = q.y; o[3] = q.py; o[4] = q.t; o[5] = q.delta;
            };
            put(0, s);
            if (!turnFrom(s, k, t0, r)) continue;
            if (limit > 0 && (std::fabs(s.x) > limit || std::fabs(s.y) > limit)) continue;
            put(1, s);
            for (int i = 0; i < turns; ++i) {
                if (!turn(s, r)) break;
                if (limit > 0 && (std::fabs(s.x) > limit || std::fabs(s.y) > limit)) break;
                put(i + 2, s);
            }
        }
        return out;
    }

    std::vector<double> elements(const std::vector<State>& in) {
        ++requests;
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        size_t n = mags.size(), row = (n + 1) * 6;
        std::vector<double> out(in.size() * row, NaN);
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
        for (long p = 0; p < (long)in.size(); ++p) {
            auto put = [&](size_t k, const State& q) {
                double* o = &out[p * row + k * 6];
                o[0] = q.x; o[1] = q.px; o[2] = q.y; o[3] = q.py; o[4] = q.t; o[5] = q.delta;
            };
            if (cavOn()) {                            // с резонаторами внутри: кики по пути (конец оборота — turn)
                try {
                    RfClock k; k.start(in[p].t);
                    State s = in[p]; const Frame* prev = &plane.fr_out; bool ok = true;
                    for (size_t j = 0; j < n && ok; ++j) {
                        passCavities(s, prev, j, k);
                        s = modified_drift(s, *prev, mags[j].fr_in, mags[j].same_plane_as_prev);
                        s = mags[j].body(s); prev = &mags[j].fr_out;
                        ok = finite(s);
                        if (ok) put(j, s);
                    }
                    if (ok) {
                        passCavities(s, prev, n, k);
                        State e = modified_drift(s, *prev, plane.fr_in, false);
                        if (finite(e)) put(n, e);
                    }
                } catch (const ParticleLost&) {}
                continue;
            }
            try {                                     // Ring.track_elements: выход каждого магнита, затем плоскость
                State s = modified_drift(in[p], plane.fr_out, mags[0].fr_in, mags[0].same_plane_as_prev);
                s = mags[0].body(s);
                if (!finite(s)) continue;
                put(0, s);
                bool ok = true;
                for (size_t j = 1; j < n && ok; ++j) {
                    s = modified_drift(s, mags[j - 1].fr_out, mags[j].fr_in, mags[j].same_plane_as_prev);
                    s = mags[j].body(s);
                    ok = finite(s);
                    if (ok) put(j, s);
                }
                if (ok) {
                    State e = modified_drift(s, mags.back().fr_out, plane.fr_in, false);
                    if (finite(e)) put(n, e);
                }
            } catch (const ParticleLost&) {}
        }
        return out;
    }

    std::vector<double> piecesTrack(const std::vector<State>& in) {
        ++requests;
        const std::vector<Piece>& pcs = currentPieces();             // пересборка до параллельного цикла
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        size_t n = pcs.size(), row = (n + 1) * 6;
        std::vector<double> out(in.size() * row, NaN);
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
        for (long p = 0; p < (long)in.size(); ++p) {
            auto put = [&](size_t k, const State& q) {
                double* o = &out[p * row + k * 6];
                o[0] = q.x; o[1] = q.px; o[2] = q.y; o[3] = q.py; o[4] = q.t; o[5] = q.delta;
            };
            State s = in[p]; put(0, s);
            const Frame* prev = &plane.fr_out;
            RfClock k; k.start(s.t); bool cav = cavOn();
            try {
                for (size_t q = 0; q < n; ++q) {
                    const Piece& pc = pcs[q];
                    if (pc.junction) {
                        if (cav) passCavities(s, prev, (size_t)pc.mag, k);
                        s = modified_drift(s, *prev, mags[pc.mag].fr_in, mags[pc.mag].same_plane_as_prev);
                        prev = &mags[pc.mag].fr_out;
                    }
                    s = pc.el.body(s);
                    if (!finite(s)) break;
                    put(q + 1, s);
                }
            } catch (const ParticleLost&) {}
        }
        return out;
    }

    // ---- возмущения (как ring_analysis: кик корректора, поворот магнита) --------------------------
    // Каждое полевое возмущение меняет mags[j].phys ⇒ копии в pieces устарели (pieces_stale, currentPieces).
    void kick(int j, double theta) {                 // доп. гор. кик; body() применяет его к любому элементу
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("KICK: нет магнита");
        mags[j].phys.hkick = theta;                  // (включая секторные — для отклика DQ/диполей в orbit_infer)
        pieces_stale = true;
    }
    void vkick(int j, double theta) {                // доп. верт. кик (корректор орбиты; и отклик секторных)
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("VKICK: нет магнита");
        mags[j].phys.vkick = theta;
        pieces_stale = true;
    }
    void dk(int j, double dq) {                       // BBA: транзитно изменить нормальный градиент k1 (обе плоскости)
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("DK: нет магнита");
        mags[j].phys.k1 += dq; mags[j].phys.k1v += dq;
        mags[j].phys.precache();                      // у секторного обновит b1=k1·ρ (body_sector читает прекэш)
        pieces_stale = true;
    }
    void dkv(int j, double dq) {                      // фокус ондулятора от зазора: ТОЛЬКО вертикальный градиент k1v
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("DKV: нет магнита");
        mags[j].phys.k1v += dq;                       // киковое тело читает k1v напрямую (секторное k1v не берёт)
        mags[j].phys.precache();                      // флаг кикового тела — по полю
        pieces_stale = true;
    }
    // Срезы сектор/кик-тела элемента j на лету (инструмент сходимости срезов): то же, что собрать кольцо с
    // nsl_dev для его типа (precache пересчитывает длину среза и sin/cos стадий), но без пересборки.
    void setNsl(int j, int n) {
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("NSL: нет магнита");
        if (n < 1) throw std::runtime_error("NSL: срезов должно быть ≥ 1");
        mags[j].phys.nsl = n;
        mags[j].phys.precache();
        pieces_stale = true;
    }
    void bscale(int j, double f) {                    // живой зазор ИД: угол и грани изгиба = f × исходные
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("BSCALE: нет магнита");
        Node& nd = mags[j];
        if (nd.kind != "dipole" && nd.kind != "dq") throw std::runtime_error("BSCALE: не изгиб");
        nd.phys.setBend(f * nd.theta0_0, f * nd.edge1_0, f * nd.edge2_0, cfg.design_mev, cfg.sr || cfg.isr, cfg.isr);
        nd.sector = nd.phys.sector;
        setFrames(nd);                                // опорная дуга следует за полем: рамки заново
        pieces_stale = true;
    }
    void dsk(int j, double dq) {                       // коррекция связи: транзитно изменить скью-градиент ks
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("DSK: нет магнита");
        mags[j].phys.ks += dq;                         // киковый путь читает ks напрямую, прекэш не нужен
        mags[j].phys.precache();
        pieces_stale = true;
    }
    void dk2(int j, double dq) {                       // нелинейный тюнер: транзитно изменить секступольную силу k2
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("DK2: нет магнита");
        mags[j].phys.k2 += dq;                         // у секторного precache обновит b2=k2·ρ
        mags[j].phys.precache();
        pieces_stale = true;
    }
    void dk3(int j, double dq) {                       // нелинейный тюнер: транзитно изменить октупольную силу k3
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("DK3: нет магнита");
        mags[j].phys.k3 += dq;                         // у секторного precache обновит b3=k3·ρ
        mags[j].phys.precache();
        pieces_stale = true;
    }
    void yaw(int j, double alpha) {                  // ring_analysis.yaw_element: поворот рамок вокруг v входа
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("YAW: нет магнита");
        Node& m = mags[j];
        if (m.phys.sector) throw std::runtime_error("YAW: поворот секторного изгиба не поддержан");
        Vec3 P = m.fr_in.p, ax = m.fr_in.axis, u = m.fr_in.u, v = m.fr_in.v;
        Vec3 ax2 = rot(ax, v, alpha), u2 = rot(u, v, alpha);
        m.fr_in = { P, ax2, u2, v };
        m.fr_out = { P + ax2 * m.phys.Leff, ax2, u2, v };
    }
};

// ---- цикл сервера -----------------------------------------------------------------------------------
inline bool readStates(std::vector<State>& st, long n) {
    std::vector<double> buf((size_t)n * 6);
    if (n > 0 && std::fread(buf.data(), sizeof(double), buf.size(), stdin) != buf.size()) return false;
    st.resize((size_t)n);
    for (long p = 0; p < n; ++p) {
        const double* b = &buf[(size_t)p * 6];
        st[p] = { b[0], b[1], b[2], b[3], b[4], b[5] };
    }
    return true;
}

inline void sendDoubles(const std::vector<double>& v) {
    std::fprintf(stdout, "OK %zu\n", v.size());
    if (!v.empty()) std::fwrite(v.data(), sizeof(double), v.size(), stdout);
    std::fflush(stdout);
}

inline void sendText(const std::vector<std::string>& lines) {
    std::fprintf(stdout, "OK %zu\n", lines.size());
    for (auto& l : lines) std::fprintf(stdout, "%s\n", l.c_str());
    std::fflush(stdout);
}

inline int serveRing(RingModel& R) {
    R.build();
    std::fprintf(stdout, "READY %zu %.17g %zu\n", R.mags.size(), R.circumference, R.pieces.size());
    std::fflush(stdout);
    char line[512];
    std::vector<State> st;
    while (std::fgets(line, sizeof(line), stdin)) {
        std::istringstream is(line); std::string cmd; is >> cmd;
        try {
            if (cmd == "QUIT" || cmd.empty()) break;
            if (cmd == "TRACK") {
                long n; int turns; is >> n >> turns;
                if (!readStates(st, n)) break;
                sendDoubles(R.track(st, turns));
            } else if (cmd == "TBT") {
                long n; int turns; double limit; is >> n >> turns >> limit;
                if (!readStates(st, n)) break;
                sendDoubles(R.tbt(st, turns, limit));
            } else if (cmd == "ELEM") {
                long n; is >> n;
                if (!readStates(st, n)) break;
                sendDoubles(R.elements(st));
            } else if (cmd == "PIECES") {
                long n; is >> n;
                if (!readStates(st, n)) break;
                sendDoubles(R.piecesTrack(st));
            } else if (cmd == "JUNCTION") {              // стык двух произвольных плоскостей (проверка матриц стыков)
                long n; is >> n;
                double fb[24];
                if (std::fread(fb, sizeof(double), 24, stdin) != 24) break;
                if (!readStates(st, n)) break;
                Frame A{ {fb[0], fb[1], fb[2]}, {fb[3], fb[4], fb[5]}, {fb[6], fb[7], fb[8]}, {fb[9], fb[10], fb[11]} };
                Frame B{ {fb[12], fb[13], fb[14]}, {fb[15], fb[16], fb[17]}, {fb[18], fb[19], fb[20]}, {fb[21], fb[22], fb[23]} };
                std::vector<double> out(st.size() * 6, std::numeric_limits<double>::quiet_NaN());
                for (size_t p = 0; p < st.size(); ++p) {
                    try {
                        State q = modified_drift(st[p], A, B, false);
                        double* o = &out[p * 6]; o[0] = q.x; o[1] = q.px; o[2] = q.y; o[3] = q.py; o[4] = q.t; o[5] = q.delta;
                    } catch (const ParticleLost&) {}
                }
                sendDoubles(out);
            } else if (cmd == "INFO") {
                std::vector<std::string> out;
                char b[512];
                for (size_t j = 0; j < R.mags.size(); ++j) {
                    const Element& e = R.mags[j].phys;
                    std::snprintf(b, sizeof(b), "%zu %.17g %.17g %.17g %s %s", j, R.s_in[j], R.s_out[j], e.Leff,
                                  R.mags[j].kind.empty() ? "-" : R.mags[j].kind.c_str(),
                                  R.mags[j].dev.empty() ? "-" : R.mags[j].dev.c_str());
                    out.push_back(b);
                }
                sendText(out);
            } else if (cmd == "DESCRIBE") {              // описание узлов (текущее состояние) — см. DESCRIBE_COLS
                sendDoubles(R.describeFlat());
            } else if (cmd == "PIECEMETA") {
                std::vector<std::string> out;
                char b[512];
                for (auto& pc : R.currentPieces()) {         // срезы по текущим (возмущённым) магнитам
                    std::snprintf(b, sizeof(b), "%d %d %d %.17g %.17g %.17g %.17g %.17g", pc.mag, pc.junction ? 1 : 0,
                                  pc.el.sector ? 1 : 0, pc.el.Leff, pc.el.theta0, pc.el.k1, pc.el.k2, pc.el.k3);
                    out.push_back(b);
                }
                sendText(out);
            } else if (cmd == "KICK") {
                int j; double th; is >> j >> th; R.kick(j, th); sendText({});
            } else if (cmd == "VKICK") {
                int j; double th; is >> j >> th; R.vkick(j, th); sendText({});
            } else if (cmd == "YAW") {
                int j; double a; is >> j >> a; R.yaw(j, a); sendText({});
            } else if (cmd == "DK") {                        // транзитно изменить градиент квадруполя (для BBA)
                int j; double dk; is >> j >> dk; R.dk(j, dk); sendText({});
            } else if (cmd == "DKV") {                       // только вертикальный градиент (фокус ИД от зазора)
                int j; double dk; is >> j >> dk; R.dkv(j, dk); sendText({});
            } else if (cmd == "BSCALE") {                    // масштаб изгиба полюса (живой зазор ондулятора)
                int j; double f; is >> j >> f; R.bscale(j, f); sendText({});
            } else if (cmd == "DSK") {                       // транзитно изменить скью-градиент (коррекция связи)
                int j; double dk; is >> j >> dk; R.dsk(j, dk); sendText({});
            } else if (cmd == "DK2") {                       // транзитно изменить секступольную силу (нелин. тюнер)
                int j; double dk; is >> j >> dk; R.dk2(j, dk); sendText({});
            } else if (cmd == "DK3") {                       // транзитно изменить октупольную силу (нелин. тюнер)
                int j; double dk; is >> j >> dk; R.dk3(j, dk); sendText({});
            } else if (cmd == "RF") {                        // параметры ВЧ на лету (частота — актуатор энергии)
                int on; double v, h, ph, f; is >> on >> v >> h >> ph >> f;
                if (is.fail()) throw std::runtime_error("RF: ожидается on volt_mv harmonic phase_deg freq_hz");
                R.setRf(on != 0, v, h, ph, f); sendText({});
            } else if (cmd == "RESET") {
                R.build(); sendText({});
            } else {
                std::fprintf(stdout, "ERR неизвестная команда %s\n", cmd.c_str()); std::fflush(stdout);
            }
        } catch (const std::exception& e) {
            std::fprintf(stdout, "ERR %s\n", e.what()); std::fflush(stdout);
        }
    }
    return 0;
}

} // namespace mc
