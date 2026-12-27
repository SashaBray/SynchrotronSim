// py_engine.cpp — модуль расширения CPython `synchrotronsim._engine` (nanobind) над ядром кольца.
//
// Шаги 0 и 2 плана docs/LIBRARY_ARCHITECTURE.md: то же ядро, что у сервера MatrixTracker --ring-serve
// (mc::RingModel из matrix_ring_serve.h), но в процессе Python — без канала stdin/stdout. Решётка — либо
// из таблиц ws (как сервер), либо из массивов Python-модели Machine (spec + cavities: диск не читается ни при
// сборке, ни при RESET). Снимок/откат (snapshot/restore/reset_to) и клон (clone) — копии mc::RingModel.
//
// Правила границы:
//   * каждый вызов трекинга — пакет частиц; на время счёта GIL отпущен, частицы параллельно (OpenMP);
//   * вход копируется в std::vector<State> ДО отпуска GIL, numpy-выход создаётся ПОСЛЕ — без копии
//     (буфер передаётся массиву вместе с владельцем-капсулой);
//   * у кольца свой мьютекс: одно кольцо из двух потоков Python — по очереди; разные кольца — параллельно.
// Результаты бит-в-бит совпадают с сервером при той же последовательности запросов (номер запроса входит в
// зерно ISR — RingModel::particleSeed).
#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/tuple.h>

#include <mutex>
#include <tuple>

#include "matrix_ring_serve.h"
#include "ions.h"

namespace nb = nanobind;
using namespace nb::literals;

namespace {

using StatesIn = nb::ndarray<const double, nb::shape<-1, 6>, nb::c_contig, nb::device::cpu>;
using FramesIn = nb::ndarray<const double, nb::shape<12>, nb::c_contig, nb::device::cpu>;
using NpD = nb::ndarray<nb::numpy, double>;
using ApIn = nb::ndarray<const double, nb::shape<-1, 5>, nb::c_contig, nb::device::cpu>;

// std::vector → numpy без копии: буфер живёт, пока жив массив (владелец — капсула).
NpD to_numpy(std::vector<double>&& v, std::initializer_list<size_t> shape) {
    auto* p = new std::vector<double>(std::move(v));
    nb::capsule owner(p, [](void* q) noexcept { delete static_cast<std::vector<double>*>(q); });
    return NpD(p->data(), shape, owner);
}

std::vector<mc::State> to_states(const StatesIn& a) {
    const size_t n = a.shape(0);
    const double* d = a.data();
    std::vector<mc::State> st(n);
    for (size_t p = 0; p < n; ++p) {
        const double* b = d + p * 6;
        st[p] = { b[0], b[1], b[2], b[3], b[4], b[5] };
    }
    return st;
}

mc::Frame to_frame(const FramesIn& a) {
    const double* f = a.data();
    return { {f[0], f[1], f[2]}, {f[3], f[4], f[5]}, {f[6], f[7], f[8]}, {f[9], f[10], f[11]} };
}

using Col = nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

std::vector<double> col_of(const nb::dict& d, const char* key, size_t n) {
    if (!d.contains(key)) throw std::runtime_error(std::string("spec: нет столбца ") + key);
    Col a = nb::cast<Col>(d[key]);
    if (a.shape(0) != n) throw std::runtime_error(std::string("spec: столбец ") + key + " другой длины");
    return std::vector<double>(a.data(), a.data() + n);
}

// Описание линии из словаря столбцов (synchrotronsim.engine.line_spec(Machine)): обмотки уже сложены.
std::shared_ptr<const mc::LineSpec> spec_of(const nb::dict& d) {
    auto L = std::make_shared<mc::LineSpec>();
    L->dev = nb::cast<std::vector<std::string>>(d["dev"]);
    L->kind = nb::cast<std::vector<std::string>>(d["kind"]);
    const size_t n = L->dev.size();
    L->x = col_of(d, "x", n); L->y = col_of(d, "y", n); L->z = col_of(d, "z", n);
    L->yaw = col_of(d, "yaw", n); L->pitch = col_of(d, "pitch", n); L->roll = col_of(d, "roll", n);
    L->leff = col_of(d, "leff", n);
    L->B = col_of(d, "B", n); L->G = col_of(d, "G", n); L->Gv = col_of(d, "Gv", n);
    L->S = col_of(d, "S", n); L->O = col_of(d, "O", n);
    L->e1 = col_of(d, "e1", n); L->e2 = col_of(d, "e2", n); L->lf1 = col_of(d, "lf1", n); L->lf2 = col_of(d, "lf2", n);
    L->nsl_box = nb::cast<std::vector<int>>(d["nsl_box"]);
    if (d.contains("pr_ptr")) {                    // параметры элементов (необязательно): CSR ключ/значение
        L->pr_ptr = nb::cast<std::vector<int>>(d["pr_ptr"]);
        L->pr_key = nb::cast<std::vector<std::string>>(d["pr_key"]);
        L->pr_val = nb::cast<std::vector<double>>(d["pr_val"]);
    }
    if (d.contains("mp_ptr")) {                    // мультиполи (необязательно): CSR в единицах mat_*
        L->mp_ptr = nb::cast<std::vector<int>>(d["mp_ptr"]);
        if (!L->mp_ptr.empty()) {
            const size_t m = (size_t)L->mp_ptr.back();
            L->mp_n = col_of(d, "mp_n", m); L->mp_s = col_of(d, "mp_s", m);
        }
    }
    L->check();
    return L;
}

// Резонаторы: [(id, x, y, z, nx, ny, nz, volt_share)] — как CavitySpec из rf_cavities.csv.
using CavTuple = std::tuple<std::string, double, double, double, double, double, double, double, double, double,
                            double, double>;    // id, точка, нормаль, доля, свои V (МВ), φ (°), h (NaN — общие), краб ψ (рад)
std::shared_ptr<const std::vector<mc::CavitySpec>> cavs_of(const std::vector<CavTuple>& cs) {
    auto out = std::make_shared<std::vector<mc::CavitySpec>>();
    for (const auto& c : cs) {
        mc::CavitySpec s; s.id = std::get<0>(c);
        s.pl.c = { std::get<1>(c), std::get<2>(c), std::get<3>(c) };
        s.pl.n = { std::get<4>(c), std::get<5>(c), std::get<6>(c) };
        if (!(mc::norm(s.pl.n) > 0)) throw std::runtime_error("резонатор " + s.id + ": нулевая нормаль");
        s.share = std::get<7>(c);
        s.volt = std::get<8>(c); s.phase = std::get<9>(c); s.harm = std::get<10>(c); s.crab = std::get<11>(c);
        out->push_back(s);
    }
    return out;
}

// Импульсные кикеры: [(id, shape, D, rise, θx, θy, delay, period, cx, cy, cz, nx, ny nz, ext)] — как строка PULSES
// сервера; shape 0 — полусинус, 1 — трапеция, 2 — сигнал; period ≤ 0 — один импульс. ext — [] или
// [σ_a, σ_t, зерно, плоский сигнал…] (шум от импульса к импульсу и сигнал формы wave, synchrotronsim.modes).
using KickTuple = std::tuple<std::string, int, double, double, double, double, double, double,
                             double, double, double, double, double, double, std::vector<double>>;
std::vector<mc::KickerPulse> kicks_of(const std::vector<KickTuple>& ks) {
    std::vector<mc::KickerPulse> out;
    for (const auto& t : ks) {
        mc::KickerPulse k; k.id = std::get<0>(t); k.shape = std::get<1>(t); k.D = std::get<2>(t);
        k.rise = std::get<3>(t); k.thx = std::get<4>(t); k.thy = std::get<5>(t); k.delay = std::get<6>(t);
        k.period = std::get<7>(t) > 0 ? std::get<7>(t) : -1.0;
        k.pl.c = { std::get<8>(t), std::get<9>(t), std::get<10>(t) };
        k.pl.n = { std::get<11>(t), std::get<12>(t), std::get<13>(t) };
        const std::vector<double>& e = std::get<14>(t);
        if (!e.empty()) {
            if (e.size() < 3) throw std::runtime_error("кикер " + k.id + ": ext — [σ_a, σ_t, зерно, сигнал…]");
            k.amp_jit = e[0]; k.time_jit = e[1]; k.jit_seed = (uint64_t)e[2];
            if (e.size() > 3) k.wave = mc::waveFromFlat(e.data() + 3, e.size() - 3);
        }
        out.push_back(k);
    }
    return out;
}

// Снимок живого состояния кольца (магниты с возмущениями, срезы, ВЧ) — копия модели; номер запроса не входит.
struct Snapshot { mc::RingModel R; };

struct Ring {
    mc::RingModel R;
    std::mutex mu;

    void configure(int lattice, double lead, double design_mev, bool sr, bool isr, int nsl, int order,
                   bool rf, double volt_mv, double harmonic, double phase_deg, uint64_t seed,
                   std::map<std::string, int> nsl_dev, bool nsl_dev_explicit) {
        R.cfg.lattice = lattice; R.cfg.lead = lead; R.cfg.design_mev = design_mev;
        R.cfg.sr = sr; R.cfg.isr = isr; R.cfg.nsl = nsl; R.cfg.order = order;
        R.cfg.rf = rf; R.cfg.volt_mv = volt_mv; R.cfg.harmonic = harmonic; R.cfg.phase_deg = phase_deg;
        R.cfg.seed = seed;
        R.nsl_dev = std::move(nsl_dev); R.nsl_dev_explicit = nsl_dev_explicit;
    }

    // из таблиц рабочей папки ws (как сервер)
    Ring(int lattice, std::string ws, double lead, double design_mev, bool sr, bool isr, int nsl, int order,
         bool rf, double volt_mv, double harmonic, double phase_deg, uint64_t seed,
         std::map<std::string, int> nsl_dev, bool nsl_dev_explicit) {
        if (!ws.empty() && ws.back() != '/' && ws.back() != '\\') ws += '/';
        R.ws = ws;
        configure(lattice, lead, design_mev, sr, isr, nsl, order, rf, volt_mv, harmonic, phase_deg, seed,
                  std::move(nsl_dev), nsl_dev_explicit);
        nb::gil_scoped_release nogil;
        R.build();
    }

    // из массивов Python-модели (шаг 2): диск не читается ни при сборке, ни при RESET
    Ring(nb::dict spec, std::vector<CavTuple> cavities, int lattice, double lead, double design_mev, bool sr,
         bool isr, int nsl, int order, bool rf, double volt_mv, double harmonic, double phase_deg, uint64_t seed,
         std::map<std::string, int> nsl_dev, bool nsl_dev_explicit, double finish) {
        R.spec = spec_of(spec);
        R.cav_spec = cavs_of(cavities);
        configure(lattice, lead, design_mev, sr, isr, nsl, order, rf, volt_mv, harmonic, phase_deg, seed,
                  std::move(nsl_dev), nsl_dev_explicit);
        R.cfg.finish = finish;                     // линия — до первой сборки (резонаторы на пути линии)
        nb::gil_scoped_release nogil;
        R.build();
    }

    explicit Ring(const mc::RingModel& m) : R(m) {}

    // Независимая копия: магниты, возмущения, ВЧ. Номер запроса (зерно ISR) — с нуля, как у копии-процесса сервера
    // (pipe): копии обоих бэкендов дают одни числа и в режиме quantum.
    Ring* clone() {
        std::lock_guard<std::mutex> g(mu);
        Ring* c = new Ring(R);
        c->R.requests = 0;
        return c;
    }
    Snapshot* snapshot() {
        std::lock_guard<std::mutex> g(mu);
        return new Snapshot{ R };
    }
    // Номер запроса (зерно ISR) и число потоков (настройка исполнения, не состояние машины) не откатываются.
    void restore(const Snapshot& s) {
        std::lock_guard<std::mutex> g(mu);
        uint64_t rq = R.requests; int th = R.threads;
        R = s.R;
        R.requests = rq; R.threads = th;
    }
    // RESET без пересборки: магниты и срезы — из снимка свежего кольца, а ВЧ (cfg) и импульсные кикеры — текущие,
    // как у команды RESET сервера (параметры ВЧ и кикеры опыта переживают RESET).
    void reset_to(const Snapshot& s) {
        std::lock_guard<std::mutex> g(mu);
        uint64_t rq = R.requests; int th = R.threads;
        mc::RingConfig cfg = R.cfg;
        auto ks = R.kick_spec; auto ap = R.ap_spec; bool ap_set = R.ap_set;
        auto cs = R.cav_spec;                                        // параметры резонаторов (CAV) переживают RESET
        mc::RfMod rm = R.rfmod;                                     // модуляция ВЧ — как ВЧ, переживает RESET
        auto km = R.kmaps;
        auto pm = R.params;                                         // параметры элементов (PARAM) переживают RESET
        R = s.R;
        R.requests = rq; R.cfg = cfg; R.threads = th; R.rfmod = std::move(rm);
        R.updateRf();
        for (auto& m : R.mags) m.phys.edge_order = R.cfg.edge_order;   // порядок граней (cfg) — поверх снимка
        R.refreshRadiation();                                          // опорная энергия и частица (cfg) — поверх снимка
        R.kmaps = km;                                                  // кик-карты переживают откат
        for (auto& kv : R.kmaps)
            if (kv.first >= 0 && kv.first < (int)R.mags.size()) R.mags[kv.first].phys.kmap = kv.second;
        R.params = pm;
        for (auto& kv : R.params)
            if (kv.first >= 0 && kv.first < (int)R.mags.size())
                for (auto& q : kv.second) R.mags[kv.first].phys.setParam(q.first, q.second);
        R.pieces_stale = true;
        bool fin_changed = !(std::isnan(R.cfg.finish) && std::isnan(s.R.cfg.finish)) && !(R.cfg.finish == s.R.cfg.finish);
        if (fin_changed) R.placePlanes();                            // линия/финиш (cfg) — поверх снимка
        bool cav_changed = R.cav_spec != cs;
        if (cav_changed) R.cav_spec = cs;
        if (R.kick_spec != ks || fin_changed || cav_changed) { R.kick_spec = ks; R.setupEvents(); }
        if (R.ap_spec != ap || R.ap_set != ap_set) {                // камеры, заданные после снимка, переживают RESET
            R.ap_spec = ap; R.ap_set = ap_set;
            if (ap_set) mc::applyApertures(R.mags, ap ? *ap : std::vector<mc::Aperture>());
        }
    }
    // Камеры магнитов: (n_mag, 5) — shape (0 нет, 1 эллипс, 2 прямоугольник), ax, ay, dx, dy в м; (0, 5) — снять.
    void set_apertures(const ApIn& a) {
        std::vector<mc::Aperture> v(a.shape(0));
        const double* d = a.data();
        for (size_t i = 0; i < v.size(); ++i) {
            v[i].shape = (int)d[i * 5]; v[i].ax = d[i * 5 + 1]; v[i].ay = d[i * 5 + 2];
            v[i].dx = d[i * 5 + 3]; v[i].dy = d[i * 5 + 4];
        }
        std::lock_guard<std::mutex> g(mu); R.setApertures(std::move(v));
    }
    NpD apertures() {                                              // текущие камеры (n_mag, 5)
        std::lock_guard<std::mutex> g(mu);
        size_t n = R.mags.size(); std::vector<double> out(n * 5);
        for (size_t j = 0; j < n; ++j) {
            const mc::Aperture& q = R.mags[j].ap;
            out[j * 5] = q.shape; out[j * 5 + 1] = q.ax; out[j * 5 + 2] = q.ay; out[j * 5 + 3] = q.dx; out[j * 5 + 4] = q.dy;
        }
        return to_numpy(std::move(out), { n, 5 });
    }
    void set_kickers(const std::vector<KickTuple>& ks) {
        auto k = kicks_of(ks);
        std::lock_guard<std::mutex> g(mu); R.setKickers(std::move(k));
    }

    // ---- пакетный трекинг (GIL отпущен на время счёта) -------------------------------------------
    // turn0 — номер первого оборота от начала отсчёта часов импульсных кикеров (без кикеров не влияет)
    NpD track(const StatesIn& a, int turns, long turn0) {
        auto st = to_states(a); std::vector<double> out;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu); out = R.track(st, turns, turn0); }
        return to_numpy(std::move(out), { st.size(), 6 });
    }
    NpD tbt(const StatesIn& a, int turns, double limit, long turn0) {
        auto st = to_states(a); std::vector<double> out;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu); out = R.tbt(st, turns, limit, turn0); }
        return to_numpy(std::move(out), { st.size(), (size_t)turns + 1, 6 });
    }
    NpD tbt_from(const StatesIn& a, long k, double t0, int turns, double limit, long turn0) {   // старт с выхода k
        if (k < 0 || (size_t)k >= R.mags.size()) throw nb::index_error("tbt_from: номер элемента вне кольца");
        auto st = to_states(a); std::vector<double> out;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu);
          out = R.tbtFrom(st, (size_t)k, t0, turns, limit, turn0); }
        return to_numpy(std::move(out), { st.size(), (size_t)turns + 2, 6 });
    }
    NpD track_loss(const StatesIn& a, int turns, double limit, long turn0) {   // финал + место потери, (n, 11)
        auto st = to_states(a); std::vector<double> out;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu); out = R.trackLoss(st, turns, limit, turn0); }
        return to_numpy(std::move(out), { st.size(), 11 });
    }
    NpD bpm_tbt(const StatesIn& a, int turns, const std::vector<long>& rows, long turn0) {   // (n, turns, |rows|, 6)
        auto st = to_states(a); std::vector<double> out;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu); out = R.bpmTbt(st, turns, rows, turn0); }
        return to_numpy(std::move(out), { st.size(), (size_t)turns, rows.size(), 6 });
    }
    NpD bpm_moments(const StatesIn& a, int turns, const std::vector<long>& rows, long turn0) {   // (turns, |rows|, 28)
        auto st = to_states(a); std::vector<double> out;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu); out = R.bpmMoments(st, turns, rows, turn0); }
        return to_numpy(std::move(out), { (size_t)turns, rows.size(), 28 });
    }
    // Серия с накоплением по строкам и расписанием (RingModel::trackAccum = команда ACCUM): (потери (n, 11), суммы
    // (|rows|, W), опорная точка (n_mag+1, 2), TbT (turns, |tbt|, 3)). Расписание — плоско: имена, j, id, длины, значения.
    nb::tuple track_accum(const StatesIn& a, int turns, const std::vector<long>& rows, const std::vector<long>& tbt,
                          int what, long every, double limit, long turn0, int ref_mode, const Col& ref, const Col& rot,
                          const std::vector<std::string>& sch_names, const std::vector<long>& sch_j,
                          const std::vector<std::string>& sch_id, const std::vector<long>& sch_len, const Col& sch_v) {
        auto st = to_states(a);
        std::vector<double> rf(ref.data(), ref.data() + ref.shape(0)), rt(rot.data(), rot.data() + rot.shape(0));
        mc::Schedule S = mc::makeSchedule(sch_names, sch_j, sch_id, sch_len, sch_v.data(), sch_v.shape(0));
        mc::RingModel::AccumOut o; size_t nm = 0;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu);
          o = R.trackAccum(st, turns, rows, tbt, what, every, limit, turn0, ref_mode, rf, rt, S); nm = R.mags.size(); }
        const size_t n = st.size(), W = o.W;
        return nb::make_tuple(to_numpy(std::move(o.loss), { n, 11 }), to_numpy(std::move(o.sums), { rows.size(), W }),
                              to_numpy(std::move(o.ref), { nm + 1, 2 }),
                              to_numpy(std::move(o.tbt), { (size_t)(turns > 0 ? turns : 0), tbt.size(), 3 }));
    }
    NpD elements(const StatesIn& a, long turn0) {
        auto st = to_states(a); std::vector<double> out; size_t n = 0;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu); out = R.elements(st, turn0); n = R.mags.size(); }
        return to_numpy(std::move(out), { st.size(), n + 1, 6 });
    }
    NpD pieces(const StatesIn& a) {
        auto st = to_states(a); std::vector<double> out; size_t n = 0;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu);
          out = R.piecesTrack(st); n = R.currentPieces().size(); }
        return to_numpy(std::move(out), { st.size(), n + 1, 6 });
    }
    NpD junction(const StatesIn& a, const FramesIn& fa, const FramesIn& fb) {   // как команда JUNCTION
        auto st = to_states(a); mc::Frame A = to_frame(fa), B = to_frame(fb);
        std::vector<double> out(st.size() * 6, std::numeric_limits<double>::quiet_NaN());
        {
            nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu);
            for (size_t p = 0; p < st.size(); ++p) {
                try {
                    mc::State q = mc::modified_drift(st[p], A, B, false);
                    double* o = &out[p * 6]; o[0] = q.x; o[1] = q.px; o[2] = q.y; o[3] = q.py; o[4] = q.t; o[5] = q.delta;
                } catch (const mc::ParticleLost&) {}
            }
        }
        return to_numpy(std::move(out), { st.size(), 6 });
    }

    // ---- полное описание узлов (шаг 3): ТЕКУЩЕЕ состояние ядра — рамки, силы, флаги тела ------------
    // Плоский массив RingModel::describeFlat (раскладка — в matrix_ring_serve.h, разбор — ring_cpp.parse_describe);
    // та же функция отвечает на команду DESCRIBE сервера.
    NpD describe_flat() {
        std::vector<double> out;
        { std::lock_guard<std::mutex> g(mu); out = R.describeFlat(); }
        size_t n = out.size();
        return to_numpy(std::move(out), { n });
    }

    // линейная аналитика — RingModel::analytic (= команда ANALYTIC; раскладка — an::analyticFlat)
    NpD analytic(int what, const std::vector<double>& in) {
        std::vector<double> out;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu); out = R.analytic(what, in); }
        size_t n = out.size();
        return to_numpy(std::move(out), { n });
    }

    // отображение оборота рядами — RingModel::analyticMap (= команда ANMAP; раскладка — da::oneTurnFlat)
    NpD analytic_map(const std::vector<double>& in) {
        std::vector<double> out;
        { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu); out = R.analyticMap(in); }
        size_t n = out.size();
        return to_numpy(std::move(out), { n });
    }

    // полиномы мультиполей узлов — RingModel::multipolesFlat (= команда MPOLES)
    NpD multipoles_flat() {
        std::vector<double> out;
        { std::lock_guard<std::mutex> g(mu); out = R.multipolesFlat(); }
        size_t n = out.size();
        return to_numpy(std::move(out), { n });
    }

    // ---- описание (как INFO / PIECEMETA сервера, но числами, без текста) ----------------------------
    nb::dict info() {
        std::lock_guard<std::mutex> g(mu);
        size_t n = R.mags.size();
        std::vector<double> s_in(R.s_in), s_out(R.s_out), leff(n);
        std::vector<std::string> kinds(n), names(n);
        for (size_t j = 0; j < n; ++j) {
            leff[j] = R.mags[j].phys.Leff; kinds[j] = R.mags[j].kind; names[j] = R.mags[j].dev;
        }
        nb::dict d;
        d["s_in"] = to_numpy(std::move(s_in), { n });
        d["s_out"] = to_numpy(std::move(s_out), { n });
        d["leff"] = to_numpy(std::move(leff), { n });
        d["kinds"] = kinds; d["names"] = names;
        return d;
    }
    std::vector<std::tuple<int, bool, bool, double, double, double, double, double>> piece_meta() {
        std::lock_guard<std::mutex> g(mu);
        std::vector<std::tuple<int, bool, bool, double, double, double, double, double>> out;
        for (const auto& pc : R.currentPieces())
            out.emplace_back(pc.mag, pc.junction, pc.el.sector, pc.el.Leff, pc.el.theta0, pc.el.k1, pc.el.k2, pc.el.k3);
        return out;
    }

    // ---- живые возмущения (как команды KICK..BSCALE, RF, RESET) -----------------------------------
    void kick(int j, double v)   { std::lock_guard<std::mutex> g(mu); R.kick(j, v); }
    void vkick(int j, double v)  { std::lock_guard<std::mutex> g(mu); R.vkick(j, v); }
    void yaw(int j, double v)    { std::lock_guard<std::mutex> g(mu); R.yaw(j, v); }
    void dk(int j, double v)     { std::lock_guard<std::mutex> g(mu); R.dk(j, v); }
    void dkv(int j, double v)    { std::lock_guard<std::mutex> g(mu); R.dkv(j, v); }
    void dsk(int j, double v)    { std::lock_guard<std::mutex> g(mu); R.dsk(j, v); }
    void dk2(int j, double v)    { std::lock_guard<std::mutex> g(mu); R.dk2(j, v); }
    void dk3(int j, double v)    { std::lock_guard<std::mutex> g(mu); R.dk3(j, v); }
    void dmp(int j, int n, bool skew, double v) { std::lock_guard<std::mutex> g(mu); R.dmp(j, n, skew, v); }
    void bscale(int j, double v) { std::lock_guard<std::mutex> g(mu); R.bscale(j, v); }
    void fse(int j, double v)    { std::lock_guard<std::mutex> g(mu); R.fse(j, v); }
    void misalign(int j, int c, double v) { std::lock_guard<std::mutex> g(mu); R.misalign(j, c, v); }
    void set_nsl(const std::vector<int>& idx, int n) {
        std::lock_guard<std::mutex> g(mu);
        for (int j : idx) R.setNsl(j, n);
    }
    void set_rf(bool on, double volt_mv, double harmonic, double phase_deg, double freq_hz) {
        std::lock_guard<std::mutex> g(mu); R.setRf(on, volt_mv, harmonic, phase_deg, freq_hz);
    }
    // Модуляция ВЧ: плоские сигналы фазы (градусы) и относительной амплитуды; пустые — снять.
    void set_kickmap(int j, const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& kx,
                     const std::vector<double>& ky, const std::vector<double>& kx1, const std::vector<double>& ky1,
                     int nslice) {
        std::lock_guard<std::mutex> g(mu);
        if (x.empty()) { R.setKickMap(j, nullptr); return; }
        auto k = std::make_shared<mc::KickMapT>();
        k->x = x; k->y = y; k->kx = kx; k->ky = ky; k->kx1 = kx1; k->ky1 = ky1; k->nslice = nslice;
        R.setKickMap(j, k);
    }
    void set_cavity(const std::string& id, double v, double ph, double hc, double freq_hz) {
        std::lock_guard<std::mutex> g(mu); R.setCavity(id, v, ph, hc, freq_hz);
    }
    void set_cavity_error(const std::string& id, double dz, double yaw, double pitch, double field) {
        std::lock_guard<std::mutex> g(mu); R.setCavityError(id, dz, yaw, pitch, field);
    }
    void set_param(int j, const std::string& key, double v) {
        std::lock_guard<std::mutex> g(mu); R.setParam(j, key, v);
    }
    void set_param_live(int j, const std::string& key, double v) {
        std::lock_guard<std::mutex> g(mu); R.setParamLive(j, key, v);
    }
    void set_finish(double d) {
        std::lock_guard<std::mutex> g(mu); R.setFinish(d);
    }
    void set_edge_order(int k) {
        std::lock_guard<std::mutex> g(mu); R.setEdgeOrder(k);
    }
    void set_energy(double mev) {
        std::lock_guard<std::mutex> g(mu); R.setEnergy(mev);
    }
    double energy() {
        std::lock_guard<std::mutex> g(mu); return R.cfg.design_mev;
    }
    void set_particle(double mass_mev, double charge) {
        std::lock_guard<std::mutex> g(mu); R.setParticle(mass_mev, charge);
    }
    std::pair<double, double> particle() {
        std::lock_guard<std::mutex> g(mu); return {R.cfg.mass_mev, R.cfg.charge};
    }
    void set_rf_ideal(bool on, double delta) {
        std::lock_guard<std::mutex> g(mu); R.setRfIdeal(on, delta);
    }
    void set_rf_harm(double n, double volt_mv, double phase_deg) {
        std::lock_guard<std::mutex> g(mu); R.setRfHarm(n, volt_mv, phase_deg);
    }
    void set_rf_mod(const std::vector<double>& phase, const std::vector<double>& amp) {
        mc::RfMod m;
        if (!phase.empty()) m.phase = mc::waveFromFlat(phase.data(), phase.size());
        if (!amp.empty()) m.amp = mc::waveFromFlat(amp.data(), amp.size());
        std::lock_guard<std::mutex> g(mu); R.setRfMod(std::move(m));
    }
    void reset() { nb::gil_scoped_release nogil; std::lock_guard<std::mutex> g(mu); R.build(); }
};

int omp_threads() {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

} // namespace

NB_MODULE(_engine, m) {
    m.doc() = "SynchrotronSim: C++-ядро кольца (mc::RingModel) как модуль расширения; шаг 0 плана библиотеки";
    m.def("omp_threads", &omp_threads, "Число потоков OpenMP, доступных ядру");
    m.attr("DESCRIBE_COLS") = nb::str(mc::DESCRIBE_COLS);    // раскладка Ring.describe_flat (= команда DESCRIBE)
    m.attr("build_info") = nb::str(
#if defined(__clang__)
        "clang " __clang_version__
#elif defined(__GNUC__)
        "gcc " __VERSION__
#elif defined(_MSC_VER)
        "msvc"
#else
        "unknown"
#endif
#ifdef _OPENMP
        ", openmp"
#endif
    );

    nb::class_<Snapshot>(m, "RingSnapshot", "Снимок живого состояния кольца (Ring.snapshot / Ring.restore)");

    // ---- ионы остаточного газа (src/ions.h; эталон synchrotronsim/ions.py)
    using Vec = nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
    nb::class_<ions::IonPoint>(m, "IonPoint", "Точка взаимодействия сгустков с ионами (weak-strong, src/ions.h)")
        .def(nb::init<>())
        .def_rw("sx", &ions::IonPoint::sx).def_rw("sy", &ions::IonPoint::sy).def_rw("L", &ions::IonPoint::L)
        .def_rw("gamma", &ions::IonPoint::gamma).def_rw("n_macro", &ions::IonPoint::n_macro)
        .def_rw("clear_x", &ions::IonPoint::clear_x).def_rw("clear_y", &ions::IonPoint::clear_y)
        .def_rw("A", &ions::IonPoint::A).def_rw("rate", &ions::IonPoint::rate)
        .def("seed", [](ions::IonPoint& p, uint64_t s) { p.rng = ions::Rng(s); })
        .def("set_table", [](ions::IonPoint& p, Vec gx, Vec gy, int nx, int ny, double hx, double hy) {
            if ((size_t)nx * ny != gx.shape(0) || gx.shape(0) != gy.shape(0))
                throw std::runtime_error("IonPoint.set_table: размер таблицы ≠ nx·ny");
            p.nx = nx; p.ny = ny; p.hx = hx; p.hy = hy;
            p.Gx.assign(gx.data(), gx.data() + gx.shape(0));
            p.Gy.assign(gy.data(), gy.data() + gy.shape(0));
        }, "Gx"_a, "Gy"_a, "nx"_a, "ny"_a, "hx"_a, "hy"_a)
        .def("field", [](const ions::IonPoint& p, double dx, double dy) {
            double fx, fy; p.field(dx, dy, fx, fy); return std::make_tuple(fx, fy);
        })
        .def("pass_bunches", [](ions::IonPoint& p, Vec t, Vec Ne, Vec xb, Vec yb) {
            const size_t M = t.shape(0);
            if (Ne.shape(0) != M || xb.shape(0) != M || yb.shape(0) != M)
                throw std::runtime_error("IonPoint.pass_bunches: массивы разной длины");
            std::vector<double> dx(M, 0.0), dy(M, 0.0);
            {
                nb::gil_scoped_release rel;
                p.pass((int)M, t.data(), Ne.data(), xb.data(), yb.data(), dx.data(), dy.data());
            }
            return std::make_tuple(to_numpy(std::move(dx), {M}), to_numpy(std::move(dy), {M}));
        }, "t"_a, "Ne"_a, "xb"_a, "yb"_a, "Пролёт сгустков по времени; возврат ударов по центроидам (dxp, dyp)")
        .def("state", [](const ions::IonPoint& p) {
            const size_t n = p.x.size();
            std::vector<double> o(6 * n);
            for (size_t k = 0; k < n; ++k) {
                o[6 * k] = p.x[k]; o[6 * k + 1] = p.y[k]; o[6 * k + 2] = p.vx[k]; o[6 * k + 3] = p.vy[k];
                o[6 * k + 4] = p.w[k]; o[6 * k + 5] = p.sp[k];
            }
            return to_numpy(std::move(o), {n, 6});
        }, "Ионы: (n, 6) — x, y, vx, vy, вес, сорт")
        .def("total_ions", &ions::IonPoint::total_ions)
        .def("add_ion", [](ions::IonPoint& p, double x, double y, double vx, double vy, double w, int sp) {
            p.x.push_back(x); p.y.push_back(y); p.vx.push_back(vx); p.vy.push_back(vy); p.w.push_back(w);
            p.sp.push_back(sp);
        }, "x"_a, "y"_a, "vx"_a, "vy"_a, "w"_a, "sp"_a, "Пробный ион (для сверок)")
        .def("clear", &ions::IonPoint::clear);

    nb::class_<Ring>(m, "Ring", "Кольцо (порт ring_analysis.Ring) — то же ядро, что MatrixTracker --ring-serve")
        .def(nb::init<int, std::string, double, double, bool, bool, int, int, bool, double, double, double,
                      uint64_t, std::map<std::string, int>, bool>(),
             "lattice"_a, "ws"_a, "lead"_a, "design_mev"_a, "sr"_a, "isr"_a, "nsl"_a, "order"_a,
             "rf"_a, "volt_mv"_a, "harmonic"_a, "phase_deg"_a, "seed"_a, "nsl_dev"_a, "nsl_dev_explicit"_a)
        .def(nb::init<nb::dict, std::vector<CavTuple>, int, double, double, bool, bool, int, int, bool, double,
                      double, double, uint64_t, std::map<std::string, int>, bool, double>(),
             "spec"_a, "cavities"_a, "lattice"_a, "lead"_a, "design_mev"_a, "sr"_a, "isr"_a, "nsl"_a, "order"_a,
             "rf"_a, "volt_mv"_a, "harmonic"_a, "phase_deg"_a, "seed"_a, "nsl_dev"_a, "nsl_dev_explicit"_a,
             "finish"_a = std::numeric_limits<double>::quiet_NaN())
        .def("clone", &Ring::clone, nb::rv_policy::take_ownership)
        .def("snapshot", &Ring::snapshot, nb::rv_policy::take_ownership)
        .def("restore", &Ring::restore, "snapshot"_a)
        .def("reset_to", &Ring::reset_to, "snapshot"_a)
        .def_prop_ro("from_spec", [](Ring& r) { return (bool)r.R.spec; })
        .def("track", &Ring::track, "states"_a, "turns"_a, "turn0"_a = 0)
        .def("track_tbt", &Ring::tbt, "states"_a, "turns"_a, "limit"_a, "turn0"_a = 0)
        .def("track_tbt_from", &Ring::tbt_from, "states"_a, "k"_a, "t0"_a, "turns"_a, "limit"_a, "turn0"_a = 0,
             "Пооборотный трек со стартом с выхода элемента k (локальный импульсный аксептанс)")
        .def("track_elements", &Ring::elements, "states"_a, "turn0"_a = 0)
        .def("set_kickers", &Ring::set_kickers, "kickers"_a,
             "импульсные кикеры: [(id, shape, D, rise, θx, θy, delay, period, cx, cy, cz, nx, ny, nz, ext)]; [] — убрать")
        .def_prop_ro("n_kickers", [](Ring& r) { return r.R.kickers.size(); })
        .def("track_bpm_moments", &Ring::bpm_moments, "states"_a, "turns"_a, "rows"_a, "turn0"_a = 0,
             "пооборотные моменты пучка в строках rows (возрастают): (turns, |rows|, 28) — число живых, среднее (6), "
             "центральные вторые моменты (21, верхний треугольник 6×6); свёртка в ядре, не зависит от числа потоков")
        .def("track_accum", &Ring::track_accum, "states"_a, "turns"_a, "rows"_a, "tbt_rows"_a, "what"_a, "every"_a,
             "limit"_a, "turn0"_a, "ref_mode"_a, "ref"_a, "rot"_a, "sch_names"_a, "sch_j"_a, "sch_id"_a, "sch_len"_a,
             "sch_v"_a,
             "серия с накоплением сумм по строкам (живые·обороты) и расписанием параметров по оборотам (= команда ACCUM): "
             "(потери (n, 11), суммы (|rows|, W), опорная точка (n_mag+1, 2), TbT (turns, |tbt|, 3))")
        .def("track_bpm", &Ring::bpm_tbt, "states"_a, "turns"_a, "rows"_a, "turn0"_a = 0,
             "Пооборотные состояния в строках rows (возрастают; как строки track_elements): (n, turns, |rows|, 6), NaN после потери")
        .def("track_loss", &Ring::track_loss, "states"_a, "turns"_a, "limit"_a, "turn0"_a = 0,
             "трек с местом потери: (n, 11) — финал 6, оборот, магнит, где (1 вход, 2 выход, 3 численно, 4 порог), x, y")
        .def("set_apertures", &Ring::set_apertures, "apertures"_a,
             "камеры магнитов (n_mag, 5): shape 0/1/2 (нет/эллипс/прямоугольник), ax, ay, dx, dy в м; (0, 5) — снять")
        .def("apertures", &Ring::apertures)
        .def("track_pieces", &Ring::pieces, "states"_a)
        .def("junction", &Ring::junction, "states"_a, "A"_a, "B"_a)
        .def("info", &Ring::info)
        .def("describe_flat", &Ring::describe_flat)
        .def("piece_meta", &Ring::piece_meta)
        .def("kick", &Ring::kick, "j"_a, "theta"_a)
        .def("vkick", &Ring::vkick, "j"_a, "theta"_a)
        .def("yaw", &Ring::yaw, "j"_a, "alpha"_a)
        .def("dk", &Ring::dk, "j"_a, "dk"_a)
        .def("dkv", &Ring::dkv, "j"_a, "dk"_a)
        .def("dsk", &Ring::dsk, "j"_a, "dk"_a)
        .def("dk2", &Ring::dk2, "j"_a, "dk"_a)
        .def("dk3", &Ring::dk3, "j"_a, "dk"_a)
        .def("dmp", &Ring::dmp, "j"_a, "n"_a, "skew"_a, "dk"_a,
             "добавить Δ к мультиполю порядка n (MAD-X Kₙ или скью Jₙ; = команды DMN<n>/DMS<n> сервера)")
        .def("multipoles_flat", &Ring::multipoles_flat)
        .def("analytic", &Ring::analytic, "what"_a, "payload"_a,
             "линейная аналитика по текущему состоянию (what 1 — матрицы/Твисс/хроматизм, 2 — интегралы СИ); "
             "плоский массив, разбор — ring_matrix")
        .def("analytic_map", &Ring::analytic_map, "payload"_a,
             "отображение оборота рядами по текущему состоянию (вход N slices design_mev mass charge); плоский массив, "
             "разбор — ring_map")
        .def("bscale", &Ring::bscale, "j"_a, "f"_a)
        .def("fse", &Ring::fse, "j"_a, "v"_a, "ошибка поля секторного изгиба ×(1+v), геометрия неподвижна (FSE)")
        .def("misalign", &Ring::misalign, "j"_a, "comp"_a, "v"_a,
             "живое рассогласование элемента j: comp 0..5 = dx dy dz dyaw dpitch droll — ЗАДАТЬ (от номинала, в своей "
             "рамке, как errors.py)")
        .def("set_nsl", &Ring::set_nsl, "indices"_a, "n"_a,
             "срезы сектор/кик-тела у элементов (на лету, как nsl_dev при сборке)")
        .def("set_rf", &Ring::set_rf, "on"_a, "volt_mv"_a, "harmonic"_a, "phase_deg"_a, "freq_hz"_a)
        .def("set_kickmap", &Ring::set_kickmap, "j"_a, "x"_a, "y"_a, "kx"_a, "ky"_a, "kx1"_a, "ky1"_a, "nslice"_a,
             "кик-карта ИД на магните j (таблицы в рад, ny·nx); пустой x — снять")
        .def("set_param_live", &Ring::set_param_live, "j"_a, "key"_a, "value"_a,
             "Параметр элемента j транзитно (RESET снимает) — ручки и отклик")
        .def("set_param", &Ring::set_param, "j"_a, "key"_a, "value"_a,
             "Параметр элемента j на ходу (Bs, fringe, C/R/T…); переживает RESET")
        .def("set_cavity", &Ring::set_cavity, "id"_a, "volt_mv"_a, "phase_deg"_a, "harmonic"_a, "freq_hz"_a,
             "свои параметры резонатора id: V, φ, h, частота Гц (NaN — общие ВЧ / по кратности); переживает RESET")
        .def("set_cavity_error", &Ring::set_cavity_error, "id"_a, "dz"_a, "yaw"_a, "pitch"_a, "field"_a,
             "неточности резонатора id (= CAVERR сервера): dz, м; рыскание, тангаж оси, рад; field — V·(1+field); "
             "нули — снять; переживает RESET")
        .def("set_finish", &Ring::set_finish, "d"_a,
             "открытая линия: финиш в d м за выходом последнего магнита (nan — кольцо); переживает RESET")
        .def("set_edge_order", &Ring::set_edge_order, "k"_a,
             "порядок граней изгибов: 1 — линза (elegant по умолчанию), 2 — + TRANSPORT 2-го порядка")
        .def("set_energy", &Ring::set_energy, "mev"_a,
             "опорная энергия на ходу (подъём энергии): СИ изгибов, удар ВЧ, β часов; переживает RESET")
        .def("energy", &Ring::energy, "текущая опорная энергия, МэВ")
        .def("set_particle", &Ring::set_particle, "mass_mev"_a, "charge"_a,
             "частица пучка: масса, МэВ, и заряд в e со знаком (электрон 0.51099895069, −1); переживает RESET")
        .def("particle", &Ring::particle, "(масса, МэВ; заряд, e) частицы пучка")
        .def("set_rf_ideal", &Ring::set_rf_ideal, "on"_a, "delta"_a,
             "идеальный ВЧ: на резонаторах δ ← delta (энергия после резонатора задана; без синхротронных колебаний)")
        .def("set_rf_harm", &Ring::set_rf_harm, "n"_a, "volt_mv"_a, "phase_deg"_a,
             "гармонический резонатор: ΔE += V_h·sin(φ_h + 2π·n·h·t/C_RF); n = 0 — снять")
        .def("set_rf_mod", &Ring::set_rf_mod, "phase"_a, "amp"_a,
             "модуляция ВЧ по абсолютному времени: плоские сигналы фазы (град) и отн. амплитуды; [] — снять")
        .def_prop_ro("rf_mod_on", [](Ring& r) { return r.R.rfmod.on(); })
        .def("reset", &Ring::reset)
        .def_prop_ro("n_mag", [](Ring& r) { return r.R.mags.size(); })
        .def_prop_ro("n_pieces", [](Ring& r) { return r.R.pieces.size(); })
        .def_prop_ro("circumference", [](Ring& r) { return r.R.circumference; })
        .def_prop_ro("c_rf", [](Ring& r) { return r.R.c_rf; })
        .def_prop_ro("requests", [](Ring& r) { return r.R.requests; })
        .def_prop_rw("threads", [](Ring& r) { return r.R.threads; },
                     [](Ring& r, int n) { std::lock_guard<std::mutex> g(r.mu); r.R.threads = n < 0 ? 0 : n; },
                     "потоков OpenMP на пакетный запрос (0 — все)");
}
