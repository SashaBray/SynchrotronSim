// matrix_ring.h — АВТОНОМНЫЙ слой кольца матричного ядра (C++): чтение БД, глобальная геометрия,
// инжекция пучка, стыковочные дрейфы, цикл оборотов + ВЧ. Поверх физдвижка matrix_core.h.
//
// Дословный порт геометрии Python-эталона (matrix_tracker.frame/_rot/build_line/check_junctions/
// modified_drift + beam_injection: явные старт/финиш-плоскости опыта, пучок в рамке старта, резонаторы). xref/ref_bow НЕ нужны — их использует только box-тело,
// которого в секторном режиме нет. Валидация — test_matrix_core_ring.py (бит-в-бит с Python).
#pragma once
#include "matrix_core.h"
#include <vector>
#include <string>
#include <map>
#include <cstdlib>
#include <array>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <limits>

namespace mc {

// ---- 3D вектор (операции как numpy: dot=@, cross, norm) ----------------------------------------
struct Vec3 {
    double x = 0, y = 0, z = 0;
    Vec3() {}
    Vec3(double a, double b, double c) : x(a), y(b), z(c) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
};
inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return { a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x };
}
inline double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
inline Vec3 normalize(const Vec3& a) { double n = norm(a); return (n > 0) ? a * (1.0 / n) : a; }

// Поворот вектора v вокруг ЕДИНИЧНОЙ оси n на угол a (Родриг) — matrix_tracker._rot.
inline Vec3 rot(const Vec3& v, const Vec3& n, double a) {
    double c = std::cos(a), s = std::sin(a);
    return v * c + cross(n, v) * s + n * (dot(n, v) * (1.0 - c));
}
// Ортонормальная тройка (axis,u,v) из углов установки (Tait-Bryan yaw→pitch→roll) — matrix_tracker.frame.
inline void frame(double yaw, double pitch, double roll, Vec3& axis, Vec3& u, Vec3& v) {
    axis = {1, 0, 0}; u = {0, 1, 0}; v = {0, 0, 1};
    if (yaw)   { Vec3 a2 = rot(axis, v, yaw),   u2 = rot(u, v, yaw);   axis = a2; u = u2; }
    if (pitch) { Vec3 a2 = rot(axis, u, pitch), v2 = rot(v, u, pitch); axis = a2; v = v2; }
    if (roll)  { Vec3 u2 = rot(u, axis, roll),  v2 = rot(v, axis, roll); u = u2; v = v2; }
}

struct Frame { Vec3 p, axis, u, v; };

// Параметры ядра прогона (matrix_tracker.Settings): дефолты = matrix_tracker.Settings.DEFAULTS.
struct Settings {
    double loss_radius_m     = 0.012;
    double plane_same_tol_m  = 1e-4;    // плоскости ближе — одна (снап, без пролёта)
    double plane_parallel_tol = 1e-9;   // |axis_A × axis_B| ниже — нормали параллельны
    int    n_slices          = 40;      // фолбэк box-модели (сектор/кик всегда 5)
    int    edge_order        = 1;       // грани изгибов: 1 — линза (elegant по умолчанию), 2 — + 2-й порядок TRANSPORT
    double mass_mev          = MC2_MEV; // частица пучка: масса, МэВ (электрон по умолчанию)
    double charge            = -1.0;    // заряд в e со знаком
};

// АПЕРТУРА (вакуумная камера) узла. Форма 0 — нет, 1 — эллипс (x−dx)²/ax² + (y−dy)²/ay² ≤ 1, 2 — прямоугольник
// |x−dx| ≤ ax и |y−dy| ≤ ay; x, y — отклонение от опорной орбиты в рамке узла (у сектора — от опорной дуги), м.
// Проверка — на входе и выходе тела (как MAXAMP elegant — на концах элемента): между концами длинного магнита
// траектория не проверяется. Нечисло — снаружи.
// Камера: 0 нет, 1 эллипс, 2 прямоугольник (полуоси ax, ay > 0, может быть ∞ — без ограничения по оси; центр dx, dy);
// лезвия скрепера (SCRAPER elegant): 3 blade+x — теряется x > ax, 4 blade-x — x < ax, 5 blade+y — y > ay,
// 6 blade-y — y < ay (ax/ay — координата края со знаком, dx/dy не используются).
struct Aperture {
    int shape = 0; double ax = 0, ay = 0, dx = 0, dy = 0;
    bool inside(double x, double y) const {
        switch (shape) {
            case 0: return true;
            case 3: return x <= ax;
            case 4: return x >= ax;
            case 5: return y <= ay;
            case 6: return y >= ay;
            default: break;
        }
        double u = (x - dx) / ax, v = (y - dy) / ay;
        return shape == 1 ? (u * u + v * v <= 1.0) : (std::fabs(u) <= 1.0 && std::fabs(v) <= 1.0);
    }
    bool valid() const {
        if (shape == 0) return true;
        if (shape == 1 || shape == 2) return ax > 0 && ay > 0;
        if (shape == 3 || shape == 4) return std::isfinite(ax);
        if (shape == 5 || shape == 6) return std::isfinite(ay);
        return false;
    }
};

// Где потеряна частица: where 0 — жива, 1 — апертура на входе элемента elem, 2 — на его выходе, 3 — численно
// (p⊥ > p, нечисло; elem — где это случилось, n_mag — у плоскости), 4 — порог limit у плоскости наблюдения.
// turn — оборот потери, x, y — координаты в рамке узла в момент потери.
struct Loss { long turn = -1; long elem = -1; int where = 0; double x = 0, y = 0; };

// Узел кольца: физэлемент (тело) + глобальная геометрия. Плоскость инжекции — тоже узел (is_plane, тело=id).
// РАСКЛАДКА (2026-12-05, ради кэша): поля, которые оборот читает на каждом узле (флаги, рамки стыковки, камера, затем
// горячая голова физэлемента — см. Element), идут подряд в начале узла; описание и прочая геометрия — после. Кольцо с
// ондуляторами (~10⁴ узлов по ~1,7 КБ) в L3 не помещается, и разбросанные по узлу поля стоили промахов на каждом узле.
struct Node {
    bool   is_plane = false, monitor = false, sector = false, same_plane_as_prev = false;
    Frame  fr_in, fr_out;                            // рамки стыковки (у сектора — криволинейные)
    Aperture ap;                                     // камера узла (форма 0 — нет)
    Element phys;
    std::string dev, kind;
    Vec3   center, axis, uhat, vhat, entry, exit;   // «ящик» (для стыков)
    double theta0_0 = 0, edge1_0 = 0, edge2_0 = 0;   // исходные угол/грани изгиба (база BSCALE — живой зазор ИД)
    Vec3   center_0, axis_0, uhat_0, vhat_0;         // номинальный «ящик» (база живых сдвигов/поворотов DX…DROLL)
    double mis[6] = {0, 0, 0, 0, 0, 0};              // живое рассогласование в своей рамке: dx dy dz dyaw dpitch droll
    double yaw_a = 0;                                // накопленный поворот рамок YAW (вокруг v входа; не секторный)
    bool   cavity = false;                           // узел-резонатор пути (плоскость, кик делает трекер ВЧ)
    double cav_share = 0, s_c = 0;                   // доля напряжения, опорная дуга от старт-плоскости
    // свои параметры резонатора: напряжение (МВ), фаза (°), кратность, частота (Гц);
    // NaN — общие ВЧ (V·доля, φ, h) / частота по кратности и общей ВЧ
    double cav_v = std::numeric_limits<double>::quiet_NaN(), cav_ph = std::numeric_limits<double>::quiet_NaN(), cav_h = std::numeric_limits<double>::quiet_NaN();
    double cav_freq = std::numeric_limits<double>::quiet_NaN();
    bool cavOwn() const { return !(std::isnan(cav_v) && std::isnan(cav_ph) && std::isnan(cav_h) && std::isnan(cav_freq)); }
    double cav_crab = std::numeric_limits<double>::quiet_NaN();   // краб: плоскость отклонения ψ, рад; NaN — ускоряющий
    bool crab() const { return !std::isnan(cav_crab); }
    // неточности резонатора (CavitySpec::setErr): узел стоит в s_c = s_ном + cav_dz (фаза — по номинальному месту
    // s_c − cav_dz), толчок энергии ×cav_scale = (1 + field)·n_a, поперечный удар Δpx = Δδ·cav_tx, Δpy = Δδ·cav_ty
    bool   cav_err = false;
    double cav_dz = 0, cav_tx = 0, cav_ty = 0, cav_scale = 1.0;
    bool   kicker = false; int kick_idx = -1;        // узел-импульсный кикер (индекс в Injection::kickers)
    // Плоскость инжекции — тело=тождество; иначе физдвижок (Element::body сам даёт дрейф для не-sector/не-kick).
    State  body(const State& s, IsrRng* rng = nullptr) const { return is_plane ? s : phys.body(s, rng); }
};

// Проверка апертуры узла j: снаружи ⇒ запись в L и потеря (ParticleLost).
inline void checkAperture(const Node& nd, const State& s, int where, Loss* L, long j) {
    if (nd.ap.shape == 0 || nd.ap.inside(s.x, s.y)) return;
    if (L) { L->elem = j; L->where = where; L->x = s.x; L->y = s.y; }
    throw ParticleLost("aperture");
}

// ---- CSV (';' разделитель, EU-запятая→точка, срез кавычек/пробелов) — как src/main.cpp ---------
struct Table {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    int col(const std::string& name) const {
        for (size_t i = 0; i < header.size(); ++i) if (header[i] == name) return (int)i;
        return -1;
    }
};
inline std::vector<std::string> splitCSV(const std::string& line) {
    std::vector<std::string> row; std::stringstream ss(line); std::string val;
    while (std::getline(ss, val, ';')) {
        val.erase(0, val.find_first_not_of(" \t\r\n\""));
        size_t e = val.find_last_not_of(" \t\r\n\"");
        val = (e == std::string::npos) ? "" : val.substr(0, e + 1);
        for (char& c : val) if (c == ',') c = '.';
        row.push_back(val);
    }
    return row;
}
inline Table readTable(const std::string& path) {
    Table t; std::ifstream f(path); std::string line;
    if (std::getline(f, line)) t.header = splitCSV(line);
    while (std::getline(f, line)) { if (!line.empty()) t.rows.push_back(splitCSV(line)); }
    return t;
}
inline std::string cell(const std::vector<std::string>& r, int c) {
    return (c >= 0 && c < (int)r.size()) ? r[c] : std::string();
}
inline double cellD(const std::vector<std::string>& r, int c, double def = 0.0) {
    std::string s = cell(r, c);
    if (s.empty() || s == "-") return def;
    try { return std::stod(s); } catch (...) { return def; }
}

// ---- ПЛОСКОСТЬ ИНЖЕКЦИИ (PlaneMagnet) ---------------------------------------------------------
inline Node makePlane(const Vec3& center, const Vec3& axisIn) {
    Node n; n.is_plane = true; n.dev = "INJ_PLANE"; n.kind = "";
    Vec3 a = normalize(axisIn);
    Vec3 u{ -a.y, a.x, 0.0 };
    double nu = norm(u); u = (nu > 1e-9) ? u * (1.0 / nu) : Vec3{0, 1, 0};
    Vec3 v = cross(a, u);
    n.center = center; n.axis = a; n.uhat = u; n.vhat = v; n.entry = center; n.exit = center;
    n.fr_in = { center, a, u, v }; n.fr_out = { center, a, u, v };
    return n;
}

// Срезы сектор/кик-тела ПО ТИПУ УСТРОЙСТВА: env SS_NSL_DEV="dev=n,dev=n" перекрывает nsl_sector для
// перечисленных device_type_id (например, короткие слабые полюса ондуляторов — 1 срез). Нет переменной —
// всё как было. Python-эталон читает ту же переменную (matrix_tracker._nsl_by_dev) — паритет бит-в-бит.
inline std::map<std::string, int> nslByDev() {
    std::map<std::string, int> m;
    const char* env = std::getenv("SS_NSL_DEV");
    if (!env) return m;
    std::string s(env);
    size_t i = 0;
    while (i <= s.size()) {
        size_t j = s.find(',', i); if (j == std::string::npos) j = s.size();
        std::string tok = s.substr(i, j - i);
        size_t e = tok.find('=');
        if (e != std::string::npos) {
            int n = std::atoi(tok.c_str() + e + 1);
            if (n > 0) m[tok.substr(0, e)] = n;
        }
        i = j + 1;
    }
    return m;
}

// Рамки стыковки узла: у сектора — криволинейные (грань ⊥ касательной опорной дуги), иначе ⊥ оси ящика.
// Общая для buildLine и BSCALE (смена угла полюса на ходу — рамки следуют за опорной).
inline void setFrames(Node& nd) {
    double Leff = nd.phys.Leff;
    if (nd.sector) {                                            // криволинейные рамки (⊥ касательной дуги)
        double rho = Leff / nd.phys.theta0;
        Vec3 Oc = nd.center + nd.uhat * rho;                    // центр кривизны
        double th2 = nd.phys.theta0 / 2.0;
        Vec3 entry_pt = Oc + rot(nd.center - Oc, nd.vhat, -th2);
        Vec3 exit_pt  = Oc + rot(nd.center - Oc, nd.vhat,  th2);
        nd.fr_in  = { entry_pt, rot(nd.axis, nd.vhat, -th2), rot(nd.uhat, nd.vhat, -th2), nd.vhat };
        nd.fr_out = { exit_pt,  rot(nd.axis, nd.vhat,  th2), rot(nd.uhat, nd.vhat,  th2), nd.vhat };
    } else {
        nd.fr_in  = { nd.entry, nd.axis, nd.uhat, nd.vhat };
        nd.fr_out = { nd.exit,  nd.axis, nd.uhat, nd.vhat };
    }
}

// Поворот рамок стыковки на alpha вокруг v входа (YAW, ring_analysis.yaw_element): ящик не трогается.
inline void applyYaw(Node& nd, double alpha) {
    Vec3 P = nd.fr_in.p, ax = nd.fr_in.axis, u = nd.fr_in.u, v = nd.fr_in.v;
    Vec3 ax2 = rot(ax, v, alpha), u2 = rot(u, v, alpha);
    nd.fr_in = { P, ax2, u2, v };
    nd.fr_out = { P + ax2 * nd.phys.Leff, ax2, u2, v };
}

// Живое рассогласование элемента (DX/DY/DZ/DYAW/DPITCH/DROLL): от НОМИНАЛЬНОГО ящика, в его собственной рамке —
// ровно как errors.perturbed_workspace: центр += dx·u + dy·v + dz·ось; повороты вокруг центра — рыскание вокруг v,
// тангаж вокруг u, крен вокруг оси (в этом порядке, каждый — вокруг уже повёрнутой тройки); рамки заново.
// Кольцо с живым рассогласованием ≡ собранному из таблиц с той же ошибкой (до округления углов установки).
inline void applyMisalign(Node& nd) {
    const double* d = nd.mis;
    Vec3 a = nd.axis_0, u = nd.uhat_0, v = nd.vhat_0;
    nd.center = nd.center_0 + u * d[0] + v * d[1] + a * d[2];
    if (d[3]) { Vec3 a2 = rot(a, v, d[3]), u2 = rot(u, v, d[3]); a = a2; u = u2; }
    if (d[4]) { Vec3 a2 = rot(a, u, d[4]), v2 = rot(v, u, d[4]); a = a2; v = v2; }
    if (d[5]) { Vec3 u2 = rot(u, a, d[5]), v2 = rot(v, a, d[5]); u = u2; v = v2; }
    nd.axis = a; nd.uhat = u; nd.vhat = v;
    nd.entry = nd.center - a * (0.5 * nd.phys.Leff);
    nd.exit  = nd.center + a * (0.5 * nd.phys.Leff);
    setFrames(nd);
    if (nd.yaw_a != 0.0 && !nd.sector) applyYaw(nd, nd.yaw_a);   // YAW живёт в рамках — вернуть поверх новых
}

// ---- ОПИСАНИЕ ЛИНИИ: магниты в порядке пучка, обмотки уже сложены ------------------------------------
// Два поставщика: readLineSpec (CSV таблиц БД — как всегда) и Python-модель Machine.elements (модуль
// расширения, шаг 2 docs/LIBRARY_ARCHITECTURE.md). Сборка узлов buildLineFrom — одна для обоих.
struct LineSpec {
    std::vector<std::string> dev, kind;
    std::vector<double> x, y, z, yaw, pitch, roll, leff, B, G, Gv, S, O, e1, e2, lf1, lf2;
    std::vector<int> nsl_box;                       // n_slices box-тела из БД (≤ 0 ⇒ 40)
    std::vector<std::string> inst;                  // instance_id первой обмотки (апертуры inst:…); может быть пуст
    // Мультиполи сверх mat_B/G/Gv/S/O (скью-столбцы mat_Bs/Gs/Ss/Os и таблица multipoles), обмотки сложены, в
    // единицах mat_* (поле при суррогатной энергии): элемент k — порядки 0..len−1 в mp_n/mp_s[mp_ptr[k]:mp_ptr[k+1]].
    // mp_ptr пуст ⇒ мультиполей нет ни у кого (прежние решётки бит-в-бит).
    std::vector<int> mp_ptr;
    std::vector<double> mp_n, mp_s;
    // Параметры элементов (таблица element_params: Bs, fringe, C/R/T…): элемент k — pr_key/pr_val[pr_ptr[k]:
    // pr_ptr[k+1]]; pr_ptr пуст ⇒ параметров нет ни у кого (прежние решётки бит-в-бит).
    std::vector<int> pr_ptr;
    std::vector<std::string> pr_key;
    std::vector<double> pr_val;
    size_t size() const { return dev.size(); }
    void check() const {                            // все столбцы одной длины
        const size_t n = dev.size();
        const size_t lens[] = { kind.size(), x.size(), y.size(), z.size(), yaw.size(), pitch.size(), roll.size(),
                                leff.size(), B.size(), G.size(), Gv.size(), S.size(), O.size(), e1.size(),
                                e2.size(), lf1.size(), lf2.size(), nsl_box.size() };
        for (size_t L : lens) if (L != n) throw std::runtime_error("LineSpec: столбцы разной длины");
        if (n == 0) throw std::runtime_error("решётка пуста");
        if (!mp_ptr.empty()) {
            if (mp_ptr.size() != n + 1 || mp_ptr[0] != 0 || (size_t)mp_ptr[n] != mp_n.size()
                || mp_n.size() != mp_s.size())
                throw std::runtime_error("LineSpec: мультиполи — mp_ptr длины n+1 от 0 до len(mp_n) = len(mp_s)");
            for (size_t k = 0; k < n; ++k)
                if (mp_ptr[k + 1] < mp_ptr[k]) throw std::runtime_error("LineSpec: mp_ptr не возрастает");
        }
        if (!pr_ptr.empty()) {
            if (pr_ptr.size() != n + 1 || pr_ptr[0] != 0 || (size_t)pr_ptr[n] != pr_key.size()
                || pr_key.size() != pr_val.size())
                throw std::runtime_error("LineSpec: параметры — pr_ptr длины n+1 от 0 до len(pr_key) = len(pr_val)");
            for (size_t k = 0; k < n; ++k)
                if (pr_ptr[k + 1] < pr_ptr[k]) throw std::runtime_error("LineSpec: pr_ptr не возрастает");
        }
    }
};

// Параметры обмотки (instance_id) из element_params.csv: lattice_id;instance_id;key;value — в порядке файла.
// Нет файла ⇒ пусто (synchrotronsim.db — те же правила).
inline std::map<std::string, std::vector<std::pair<std::string, double>>> readParamRows(const std::string& ws,
                                                                                        int lattice) {
    std::map<std::string, std::vector<std::pair<std::string, double>>> out;
    std::string path = ws + "tables/element_params.csv";
    { std::ifstream f(path); if (!f) return out; }
    Table t = readTable(path);
    int cLat = t.col("lattice_id"), cInst = t.col("instance_id"), cK = t.col("key"), cV = t.col("value");
    if (cLat < 0 || cInst < 0 || cK < 0 || cV < 0)
        throw std::runtime_error("element_params.csv: нужны столбцы lattice_id;instance_id;key;value");
    for (auto& r : t.rows) {
        if (cell(r, cLat) != std::to_string(lattice)) continue;
        out[cell(r, cInst)].push_back({ cell(r, cK), cellD(r, cV) });
    }
    return out;
}

// Параметры элемента k описания линии → физэлемент (после Element::make и мультиполей).
inline void applySpecParams(Element& e, const LineSpec& L, size_t k) {
    if (L.pr_ptr.empty()) return;
    for (int q = L.pr_ptr[k]; q < L.pr_ptr[k + 1]; ++q) e.setParam(L.pr_key[q], L.pr_val[q]);
    e.checkParams();
}

// Мультиполи обмотки (instance_id) из таблицы multipoles.csv: lattice_id;instance_id;order;normal;skew — в
// порядке файла. Нет файла ⇒ пусто. Порядок < 0 или нечисловой — ошибка (synchrotronsim.db — те же правила).
struct MpRow { int order; double normal, skew; };
inline std::map<std::string, std::vector<MpRow>> readMultipoleRows(const std::string& ws, int lattice) {
    std::map<std::string, std::vector<MpRow>> out;
    std::string path = ws + "tables/multipoles.csv";
    { std::ifstream f(path); if (!f) return out; }
    Table t = readTable(path);
    int cLat = t.col("lattice_id"), cInst = t.col("instance_id"), cOrd = t.col("order"),
        cN = t.col("normal"), cS = t.col("skew");
    if (cLat < 0 || cInst < 0 || cOrd < 0)
        throw std::runtime_error("multipoles.csv: нужны столбцы lattice_id;instance_id;order;normal;skew");
    for (auto& r : t.rows) {
        if (cell(r, cLat) != std::to_string(lattice)) continue;
        std::string so = cell(r, cOrd);
        char* end = nullptr; long o = std::strtol(so.c_str(), &end, 10);
        if (so.empty() || *end != '\0' || o < 0)
            throw std::runtime_error("multipoles.csv: порядок «" + so + "» у " + cell(r, cInst) + " (целое ≥ 0)");
        out[cell(r, cInst)].push_back({ (int)o, cellD(r, cN), cellD(r, cS) });
    }
    return out;
}

// CSV → описание линии (build_line): порядок — instance_id как целое, подряд идущие строки с одинаковыми
// СТРОКАМИ x, y, z — обмотки одного магнита (mat_* складываются).
inline LineSpec readLineSpec(const std::string& ws, int lattice) {
    Table lc = readTable(ws + "tables/lattice_configs.csv");
    Table cn = readTable(ws + "tables/element_connectivity.csv");
    int cLat = lc.col("lattice_id"), cInst = lc.col("instance_id");
    int cx = lc.col("x"), cy = lc.col("y"), cz = lc.col("z"), cyaw = lc.col("yaw"),
        cpit = lc.col("pitch"), crol = lc.col("roll"), cdev = lc.col("device_type_id"),
        cB = lc.col("mat_B"), cG = lc.col("mat_G"), cGv = lc.col("mat_Gv"), cS = lc.col("mat_S"),
        cO = lc.col("mat_O"), cLeff = lc.col("eff_length"), cKind = lc.col("kind"),
        cNsl = lc.col("n_slices"), cE1 = lc.col("edge1"), cE2 = lc.col("edge2"),
        cLf1 = lc.col("lf1"), cLf2 = lc.col("lf2");             // L_f торцов (фриндж); нет столбца ⇒ 0
    // скью-компоненты порядков 0..3 (вертикальный диполь, скью-квадруполь, -секступоль, -октуполь); нет столбца ⇒ 0
    const int cSkew[4] = { lc.col("mat_Bs"), lc.col("mat_Gs"), lc.col("mat_Ss"), lc.col("mat_Os") };
    auto mprows = readMultipoleRows(ws, lattice);
    auto prrows = readParamRows(ws, lattice);                   // параметры элементов (element_params.csv)
    std::vector<std::vector<std::pair<std::string, double>>> el_p;
    std::map<std::string, int> pseen;
    std::map<std::string, int> seen;                            // instance_id таблицы, попавшие в линию
    bool any_mp = false;
    std::vector<std::vector<double>> el_n, el_s;                 // по элементам: суммы обмоток по порядкам
    // индекс lattice_configs по instance_id (в пределах решётки)
    std::map<std::string, const std::vector<std::string>*> conf;
    for (auto& r : lc.rows) if (cell(r, cLat) == std::to_string(lattice)) conf[cell(r, cInst)] = &r;
    // порядок из element_connectivity (сортировка по instance_id как int)
    int nLat = cn.col("lattice_id"), nInst = cn.col("instance_id");
    std::vector<std::string> order;
    for (auto& r : cn.rows) if (cell(r, nLat) == std::to_string(lattice)) order.push_back(cell(r, nInst));
    std::sort(order.begin(), order.end(), [](const std::string& a, const std::string& b) {
        return std::stoi(a) < std::stoi(b);
    });
    LineSpec L;
    size_t i = 0;
    while (i < order.size()) {
        const auto* r0 = conf[order[i]];
        if (!r0) { ++i; continue; }
        L.inst.push_back(order[i]);
        // сумма обмоток с НУЛЯ, как matrix_tracker.Magnet (0.0 + x): ячейка «-0» даёт +0, а не −0 — тогда знак
        // нуля у сил совпадает с Python-моделью (на трекинг не влияет, но описание срезов — бит-в-бит)
        double B = 0.0 + cellD(*r0, cB), G = 0.0 + cellD(*r0, cG);
        double Gv = 0.0 + (cell(*r0, cGv).empty() ? cellD(*r0, cG) : cellD(*r0, cGv));
        double S = 0.0 + cellD(*r0, cS), O = 0.0 + cellD(*r0, cO);
        std::string kx = cell(*r0, cx), ky = cell(*r0, cy), kz = cell(*r0, cz);   // ключ со-локации (СТРОКИ)
        // обмотки одного магнита: та же точка и совместимый вид (пустой kind — как у соседа); разные непустые виды
        // в одной точке (BPM и корректор нулевой длины подряд) — разные магниты
        std::string kk = cell(*r0, cKind);
        // мультиполи обмотки: сначала скью-столбцы (0..3), затем строки таблицы в порядке файла; только ненулевые
        std::vector<double> mn, ms;
        auto addMp = [&](std::vector<double>& v, int n, double x) {
            if (x == 0.0) return;
            if ((int)v.size() <= n) v.resize(n + 1, 0.0);
            v[n] += x;
        };
        auto windingMp = [&](const std::vector<std::string>& r, const std::string& id) {
            for (int n = 0; n < 4; ++n) if (cSkew[n] >= 0) addMp(ms, n, cellD(r, cSkew[n]));
            auto it = mprows.find(id);
            if (it != mprows.end()) {
                seen[id] = 1;
                for (const MpRow& m : it->second) { addMp(mn, m.order, m.normal); addMp(ms, m.order, m.skew); }
            }
        };
        windingMp(*r0, order[i]);
        std::vector<std::pair<std::string, double>> pr;          // параметры всех обмоток магнита, по порядку
        auto windingPr = [&](const std::string& id) {
            auto it = prrows.find(id);
            if (it != prrows.end()) { pseen[id] = 1; pr.insert(pr.end(), it->second.begin(), it->second.end()); }
        };
        windingPr(order[i]);
        while (i + 1 < order.size()) {                                            // суммируем со-локованные обмотки
            const auto* rn = conf[order[i + 1]];
            const std::string kn = rn ? cell(*rn, cKind) : std::string();
            if (rn && cell(*rn, cx) == kx && cell(*rn, cy) == ky && cell(*rn, cz) == kz
                && (kn.empty() || kk.empty() || kn == kk)) {
                if (kk.empty()) kk = kn;
                B += cellD(*rn, cB); G += cellD(*rn, cG);
                Gv += cell(*rn, cGv).empty() ? cellD(*rn, cG) : cellD(*rn, cGv);
                S += cellD(*rn, cS); O += cellD(*rn, cO);
                windingMp(*rn, order[i + 1]);
                windingPr(order[i + 1]);
                ++i;
            } else break;
        }
        size_t len = std::max(mn.size(), ms.size());
        mn.resize(len, 0.0); ms.resize(len, 0.0);
        if (len) any_mp = true;
        el_n.push_back(std::move(mn)); el_s.push_back(std::move(ms));
        el_p.push_back(std::move(pr));
        L.dev.push_back(cell(*r0, cdev)); L.kind.push_back(cell(*r0, cKind));
        L.x.push_back(cellD(*r0, cx)); L.y.push_back(cellD(*r0, cy)); L.z.push_back(cellD(*r0, cz));
        L.yaw.push_back(cellD(*r0, cyaw)); L.pitch.push_back(cellD(*r0, cpit)); L.roll.push_back(cellD(*r0, crol));
        L.leff.push_back(cellD(*r0, cLeff));
        L.B.push_back(B); L.G.push_back(G); L.Gv.push_back(Gv); L.S.push_back(S); L.O.push_back(O);
        L.e1.push_back(cellD(*r0, cE1)); L.e2.push_back(cellD(*r0, cE2));
        L.lf1.push_back(cellD(*r0, cLf1)); L.lf2.push_back(cellD(*r0, cLf2));
        L.nsl_box.push_back((int)cellD(*r0, cNsl, 40.0));
        ++i;
    }
    for (const auto& kv : mprows)
        if (!seen.count(kv.first))
            throw std::runtime_error("multipoles.csv: instance_id " + kv.first + " нет в решётке " +
                                     std::to_string(lattice));
    for (const auto& kv : prrows)
        if (!pseen.count(kv.first))
            throw std::runtime_error("element_params.csv: instance_id " + kv.first + " нет в решётке " +
                                     std::to_string(lattice));
    if (!prrows.empty()) {
        L.pr_ptr.assign(1, 0);
        for (const auto& pr : el_p) {
            for (const auto& kv : pr) { L.pr_key.push_back(kv.first); L.pr_val.push_back(kv.second); }
            L.pr_ptr.push_back((int)L.pr_key.size());
        }
    }
    if (any_mp) {
        L.mp_ptr.assign(1, 0);
        for (size_t k = 0; k < el_n.size(); ++k) {
            L.mp_n.insert(L.mp_n.end(), el_n[k].begin(), el_n[k].end());
            L.mp_s.insert(L.mp_s.end(), el_s[k].begin(), el_s[k].end());
            L.mp_ptr.push_back((int)L.mp_n.size());
        }
    }
    return L;
}

// Мультиполи описания линии → элемент (единицы mat_* → MAD-X Kₙ/Jₙ): Kₙ = QP·normalₙ (n ≥ 1), K₀ = −QP·normal₀
// (нормальный «диполь» таблицы значит то же, что mat_B: Δpx = +QP·mat·L), Jₙ = QP·skewₙ (J₀: Δpy = +QP·mat·L).
// Порядок операций — matrix_tracker.Magnet._apply_multipoles (бит-в-бит).
inline void applySpecMultipoles(Element& e, const LineSpec& L, size_t k) {
    if (L.mp_ptr.empty()) return;
    const double QP = qp();
    const int a = L.mp_ptr[k], b = L.mp_ptr[k + 1];
    for (int q = a; q < b; ++q) {
        const int n = q - a;
        if (L.mp_n[q] != 0.0) e.addMultipole(n, false, n == 0 ? -QP * L.mp_n[q] : QP * L.mp_n[q]);
        if (L.mp_s[q] != 0.0) e.addMultipole(n, true, QP * L.mp_s[q]);
    }
}

// ---- СБОРКА КОЛЬЦА (build_line + check_junctions) ------------------------------------------------
// nsl/order — срезы и порядок сектор/кик-тела (по умолчанию как elegant: 5 и 4); isr — квантовое возбуждение;
// nsl_dev — срезы сектор/кик-тела по типу устройства (перекрывают nsl_sector).
inline std::vector<Node> buildLineFrom(const LineSpec& L, double design_mev, bool sr, const Settings& stg,
                                       int nsl_sector, int yoshida_order, bool isr,
                                       const std::map<std::string, int>& nsl_dev) {
    L.check();
    std::vector<Node> mags;
    mags.reserve(L.size());
    for (size_t k = 0; k < L.size(); ++k) {
        Node nd;
        nd.dev = L.dev[k]; nd.kind = L.kind[k];
        double Leff = L.leff[k];
        int nsl = nsl_sector;       // сектор/кик-тело (_nsl_sector); n_slices из БД — для box-тела (кик корректора)
        { auto it = nsl_dev.find(nd.dev); if (it != nsl_dev.end()) nsl = it->second; }   // SS_NSL_DEV по типу
        int nsl_box = L.nsl_box[k];
        nd.phys = Element::make(nd.kind, Leff, L.B[k], L.G[k], L.Gv[k], L.S[k], L.O[k], L.e1[k], L.e2[k], nsl,
                                design_mev, sr, yoshida_order, isr, nsl_box > 0 ? nsl_box : 40, L.lf1[k], L.lf2[k],
                                stg.mass_mev, stg.charge);
        applySpecMultipoles(nd.phys, L, k);
        applySpecParams(nd.phys, L, k);
        nd.phys.edge_order = stg.edge_order;
        nd.sector = nd.phys.sector; nd.monitor = (nd.kind == "monitor");
        nd.center = { L.x[k], L.y[k], L.z[k] };
        frame(L.yaw[k], L.pitch[k], L.roll[k], nd.axis, nd.uhat, nd.vhat);
        nd.entry = nd.center - nd.axis * (0.5 * Leff);
        nd.exit  = nd.center + nd.axis * (0.5 * Leff);
        nd.theta0_0 = nd.phys.theta0; nd.edge1_0 = nd.phys.edge1; nd.edge2_0 = nd.phys.edge2;
        nd.center_0 = nd.center; nd.axis_0 = nd.axis; nd.uhat_0 = nd.uhat; nd.vhat_0 = nd.vhat;
        setFrames(nd);
        mags.push_back(nd);
    }
    // check_junctions: снап совпадающих плоскостей (same_plane_as_prev) — по «ящику» (axis/entry/exit).
    for (size_t j = 1; j < mags.size(); ++j) {
        Vec3 nA = mags[j - 1].axis, nB = mags[j].axis, pA = mags[j - 1].exit, pB = mags[j].entry;
        double gap = std::fabs(dot(nB, pA - pB));
        double s = norm(cross(nA, nB));
        mags[j].same_plane_as_prev = (s < stg.plane_parallel_tol) && (gap < stg.plane_same_tol_m);
    }
    return mags;
}

// Кольцо из БД (CSV). nsl_dev_in — срезы по типу устройства ЯВНО (модуль расширения: окружение процесса у
// него общее с интерпретатором и не годится для настройки одного кольца); nullptr — из env SS_NSL_DEV.
inline std::vector<Node> buildLine(const std::string& ws, int lattice, double design_mev, bool sr,
                                   const Settings& stg, int nsl_sector = SECTOR_NSLICES, int yoshida_order = 4,
                                   bool isr = false, const std::map<std::string, int>* nsl_dev_in = nullptr) {
    const std::map<std::string, int> nsl_dev = nsl_dev_in ? *nsl_dev_in : nslByDev();
    return buildLineFrom(readLineSpec(ws, lattice), design_mev, sr, stg, nsl_sector, yoshida_order, isr, nsl_dev);
}

// ---- АПЕРТУРЫ ИЗ БД ----------------------------------------------------------------------------------
// apertures.csv: lattice_id;match;shape;ax_mm;ay_mm;dx_mm;dy_mm;note. match — inst:<instance_id> | <device_type_id> |
// kind:<kind> | * (приоритет в этом порядке); shape — ellipse | rect | none (none — снять камеру у этих элементов).
// Нет файла или строк решётки ⇒ апертур нет (как прежде). Python — synchrotronsim/apertures.py, те же правила.
inline int apertureShape(std::string sh) {
    for (auto& ch : sh) ch = (char)std::tolower((unsigned char)ch);
    if (sh == "none" || sh.empty()) return 0;
    if (sh == "ellipse") return 1;
    if (sh == "rect") return 2;
    if (sh == "blade+x") return 3;
    if (sh == "blade-x") return 4;
    if (sh == "blade+y") return 5;
    if (sh == "blade-y") return 6;
    throw std::runtime_error("apertures: форма " + sh + " (допустимо ellipse, rect, blade±x, blade±y, none)");
}

inline std::vector<Aperture> readApertures(const std::string& ws, int lattice, const LineSpec& L) {
    std::vector<Aperture> out(L.size());
    std::string path = ws + "tables/apertures.csv";
    { std::ifstream f(path); if (!f) return out; }
    Table t = readTable(path);
    int cl = t.col("lattice_id"), cm = t.col("match"), cs = t.col("shape"), cx = t.col("ax_mm"), cy = t.col("ay_mm"),
        cdx = t.col("dx_mm"), cdy = t.col("dy_mm");
    if (cl < 0 || cm < 0 || cs < 0) throw std::runtime_error("apertures.csv: нужны столбцы lattice_id, match, shape");
    std::map<std::string, Aperture> by;                      // ключ match → апертура
    for (auto& r : t.rows) {
        if (cell(r, cl) != std::to_string(lattice)) continue;
        std::string m = cell(r, cm);
        if (m.empty()) throw std::runtime_error("apertures.csv: пустой match");
        if (by.count(m)) throw std::runtime_error("apertures.csv: решётка " + std::to_string(lattice) + ", match " + m + " дважды");
        Aperture a; a.shape = apertureShape(cell(r, cs));
        if (a.shape) {
            a.ax = cellD(r, cx) * 1e-3; a.ay = cellD(r, cy) * 1e-3;
            a.dx = cellD(r, cdx) * 1e-3; a.dy = cellD(r, cdy) * 1e-3;
            if (!a.valid()) throw std::runtime_error("apertures.csv: match " + m + " — полуоси ax_mm, ay_mm > 0 "
                                                     "(лезвие — конечный край)");
        }
        by[m] = a;
    }
    if (by.empty()) return out;
    for (size_t k = 0; k < L.size(); ++k) {
        const std::string keys[] = { L.inst.empty() ? std::string() : "inst:" + L.inst[k], L.dev[k], "kind:" + L.kind[k], "*" };
        for (const auto& key : keys) {
            if (key.empty()) continue;
            auto it = by.find(key);
            if (it != by.end()) { out[k] = it->second; break; }
        }
    }
    return out;
}

inline void applyApertures(std::vector<Node>& mags, const std::vector<Aperture>& ap) {
    if (ap.empty()) { for (auto& m : mags) m.ap = Aperture(); return; }
    if (ap.size() != mags.size()) throw std::runtime_error("апертуры: их число не равно числу магнитов");
    for (size_t j = 0; j < mags.size(); ++j) mags[j].ap = ap[j];
}

// ---- СТЫКОВОЧНЫЙ ДРЕЙФ (modified_drift) --------------------------------------------------------
constexpr double PARA_TOL = 1e-4;   // |axis_A × axis_B| ниже ⇒ оси параллельны (matrix_tracker._PARA_TOL)
inline State modified_drift(const State& st, const Frame& A, const Frame& B, bool same_plane) {
    Vec3 aP = A.p, aAx = A.axis, aU = A.u, aV = A.v;
    Vec3 bP = B.p, bAx = B.axis, bU = B.u, bV = B.v;
    double d = st.delta;
    Vec3 P = aP + aU * st.x + aV * st.y;
    double ps = std::sqrt((1.0 + d) * (1.0 + d) - st.px * st.px - st.py * st.py);
    Vec3 dir = (aU * st.px + aV * st.py + aAx * ps) * (1.0 / (1.0 + d));
    Vec3 Q;
    if (same_plane) {
        Q = P;
    } else if (norm(cross(aAx, bAx)) < PARA_TOL) {                  // оси параллельны ⇒ чистый дрейф
        Q = P + dir * (dot(bP - P, aAx) / dot(dir, aAx));
    } else {
        double denom = dot(bAx, dir);                              // клин (диполь → элемент под углом)
        if (denom <= 1e-9) throw ParticleLost("beam won't reach next plane");
        double tt = dot(bAx, bP - P) / denom;
        if (tt < -1e-4) throw ParticleLost("next entry plane behind particle");
        Q = P + dir * tt;
    }
    double tt = dot(Q - P, dir);
    Vec3 rel = Q - bP;
    return { dot(rel, bU), (1.0 + d) * dot(dir, bU), dot(rel, bV), (1.0 + d) * dot(dir, bV), st.t + tt, d };
}

// ---- ОПЫТ: пучок в рамке старт-плоскости, явные плоскости, резонаторы установки ----------------
// Порт beam_injection (Python-эталон): particle_groups — локальные (x, xp, y, yp, ct, delta) в рамке старта,
// experiments — start_x..start_nz / finish_x..finish_nz (пустой финиш ⇒ кольцо), rf_cavities — плоскости ВЧ.
struct LocalPart { double x = 0, xp = 0, y = 0, yp = 0, ct = 0, delta = 0, m = 0, q = 0; };

inline std::vector<LocalPart> loadGroup(const std::string& ws, int group) {
    Table pg = readTable(ws + "tables/particle_groups.csv");
    if (pg.col("xp") < 0)
        throw std::runtime_error("particle_groups.csv в старом формате — запустите migrate_explicit_planes.py");
    int g = pg.col("group_id"), cx = pg.col("x"), cxp = pg.col("xp"), cy = pg.col("y"), cyp = pg.col("yp"),
        cct = pg.col("ct"), cd = pg.col("delta"), cm = pg.col("m"), cq = pg.col("q");
    std::vector<LocalPart> out;
    for (auto& r : pg.rows) if (cell(r, g) == std::to_string(group)) {
        LocalPart p;
        p.x = cellD(r, cx); p.xp = cellD(r, cxp); p.y = cellD(r, cy); p.yp = cellD(r, cyp);
        p.ct = cellD(r, cct); p.delta = cellD(r, cd); p.m = cellD(r, cm); p.q = cellD(r, cq);
        out.push_back(p);
    }
    return out;
}

// (x, xp, y, yp, ct, δ) → канонические (x, px, y, py, t, δ): px = (1+δ)·xp/√(1+xp²+yp²) — local_to_canonical.
inline State localToCanonical(const LocalPart& p) {
    double k = (1.0 + p.delta) / std::sqrt(1.0 + p.xp * p.xp + p.yp * p.yp);
    return { p.x, k * p.xp, p.y, k * p.yp, p.ct, p.delta };
}

inline double gamma_of(double v) { return 1.0 / std::sqrt(1.0 - (v / C_LIGHT) * (v / C_LIGHT)); }
// опорный импульс P0 = bm.P_MOM = γ₀·m_e·v₀ (сурогат) — как bip_matrix.
inline double p0_ref() { return gamma_of(V_BEAM) * ME * V_BEAM; }

struct PlaneSpec { Vec3 c, n; };

// Плоскость из 6 ячеек (точка, нормаль): все пусты ⇒ false; заполнены частично / нулевая нормаль ⇒ ошибка.
inline bool readPlane(const Table& t, const std::vector<std::string>& r, const std::string& pre,
                      const char* const cols[6], PlaneSpec& out) {
    double v[6]; int filled = 0;
    for (int k = 0; k < 6; ++k) {
        std::string s = cell(r, t.col(pre + cols[k]));
        if (!s.empty() && s != "-") { v[k] = std::stod(s); ++filled; } else v[k] = 0.0;
    }
    if (filled == 0) return false;
    if (filled != 6) throw std::runtime_error("плоскость " + pre + ": заполнены не все 6 столбцов");
    out.c = { v[0], v[1], v[2] }; out.n = { v[3], v[4], v[5] };
    if (!(norm(out.n) > 0)) throw std::runtime_error("плоскость " + pre + ": нулевая нормаль");
    return true;
}

struct ExpPlanes { PlaneSpec start, finish; bool has_finish = false; };

inline ExpPlanes readExpPlanes(const Table& ex, const std::vector<std::string>& r) {
    static const char* const C6[6] = { "x", "y", "z", "nx", "ny", "nz" };
    if (ex.col("start_x") < 0)
        throw std::runtime_error("experiments.csv в старом формате (p1..p3/dir) — запустите migrate_explicit_planes.py");
    ExpPlanes p;
    if (!readPlane(ex, r, "start_", C6, p.start))
        throw std::runtime_error("опыт: не задана старт-плоскость (start_x..start_nz) — exp_planes.py --start-s 0");
    p.has_finish = readPlane(ex, r, "finish_", C6, p.finish);
    return p;
}

struct CavitySpec { std::string id; PlaneSpec pl; double share = 1.0;
                    double volt = std::numeric_limits<double>::quiet_NaN(), phase = std::numeric_limits<double>::quiet_NaN(), harm = std::numeric_limits<double>::quiet_NaN();   // свои V (МВ), φ (°), h; NaN — общие
                    double freq = std::numeric_limits<double>::quiet_NaN();   // своя частота резонатора, Гц; NaN — по общей ВЧ и кратности
                    double crab = std::numeric_limits<double>::quiet_NaN();   // краб (ВЧ-дефлектор): плоскость отклонения ψ, рад
                    // неточности (CAVERR): сдвиг вдоль пучка dz (м), рыскание/тангаж оси (рад), ошибка напряжения field
                    double dz = 0, yaw = 0, pitch = 0, field = 0;
                    double tx = 0, ty = 0, scale = 1.0; bool err = false;     // производные — setErr
                    bool own() const { return !(std::isnan(volt) && std::isnan(phase) && std::isnan(harm) && std::isnan(freq)) || !std::isnan(crab); }
                    void setErr(double dz_, double yaw_, double pitch_, double field_); };

// НЕТОЧНОСТИ РЕЗОНАТОРА (тонкий: в точке s_c частица получает ΔE = |q|·V·sin(φ + 2πh·τ/C_RF) вдоль оси резонатора n).
// dz — резонатор стоит на dz дальше по ходу пучка (узел пути сдвинут вдоль номинальной нормали), а фаза выставлена по
// номинальному месту: часы τ отсчитываются от s_c − dz ⇒ ошибка фазы 2πh·dz/C_RF (частица прилетает позже на dz).
// yaw, pitch — ось n повёрнута в рамке узла (a — вдоль пучка, u — поперёк горизонтально, v = a × u; рыскание вокруг
// v, затем тангаж вокруг повёрнутой u — порядок поз магнитов): n = (cos θ·cos ψ)·a + (cos θ·sin ψ)·u − sin θ·v;
// энергия ×n_a, поперечный удар Δpx = Δδ·n_u/n_a, Δpy = Δδ·n_v/n_a (Δδ — изменение δ в этом резонаторе; ось к +u
// ⇒ удар к +x, положительный тангаж опускает ось ⇒ удар вниз). field — V·(1 + field). Синус/косинус — рядом
// (sinCosSeries: без x87, ext ≡ pipe), |ψ|, |θ| < π/2. Без неточностей — прежняя арифметика бит в бит.
inline void CavitySpec::setErr(double dz_, double yaw_, double pitch_, double field_) {
    const double v[4] = { dz_, yaw_, pitch_, field_ };
    for (double x : v)
        if (!std::isfinite(x)) throw std::runtime_error("CAVERR " + id + ": неточности — конечные числа");
    const double HALF_PI = 1.57079632679489661923;
    if (!(std::fabs(yaw_) < HALF_PI) || !(std::fabs(pitch_) < HALF_PI))
        throw std::runtime_error("CAVERR " + id + ": рыскание и тангаж оси резонатора — по модулю меньше π/2");
    if (!std::isnan(crab) && (dz_ != 0.0 || yaw_ != 0.0 || pitch_ != 0.0 || field_ != 0.0))
        throw std::runtime_error("CAVERR " + id + ": краб-резонатор — неточности не поддержаны");
    dz = dz_; yaw = yaw_; pitch = pitch_; field = field_;
    err = dz != 0.0 || yaw != 0.0 || pitch != 0.0 || field != 0.0;
    if (yaw == 0.0 && pitch == 0.0) { tx = 0.0; ty = 0.0; scale = 1.0 + field; return; }
    double sa, ca, sb, cb;
    sinCosSeries(yaw, sa, ca); sinCosSeries(pitch, sb, cb);
    const double na = cb * ca, nu = cb * sa, nv = -sb;
    tx = nu / na; ty = nv / na; scale = (1.0 + field) * na;
}

// Опорная дуга часов резонатора: номинальное место (у сдвинутого dz — s_c − dz; без сдвига — s_c как было).
inline double cavRefArc(const Node& c) { return c.cav_dz != 0.0 ? c.s_c - c.cav_dz : c.s_c; }
// Поперечный удар повёрнутой оси резонатора: d0 — δ до резонатора, s.delta — после.
inline void cavTilt(State& s, const Node& c, double d0) {
    if (c.cav_tx == 0.0 && c.cav_ty == 0.0) return;
    const double dd = s.delta - d0;
    if (c.cav_tx != 0.0) s.px += dd * c.cav_tx;
    if (c.cav_ty != 0.0) s.py += dd * c.cav_ty;
}

// КРАБ-РЕЗОНАТОР (ВЧ-дефлектор, тонкий): θ = φ + 2πh·τ/C_RF; поперечный удар Δp⊥ = V/(p0c)·sin θ вдоль ψ
// (x·cos ψ + y·sin ψ), продольный — по Панофскому–Венцелю ΔE = −V·k·x_ψ·cos θ, k = 2πh/C_RF; δ — из энергии точно
// (как у ускоряющего). V — МВ, design — p0c, МэВ. Симплектичен (производящая U = −(V/p0c)·x_ψ·sin θ).
inline void crabKick(State& s, double V, double ph_rad, double hc, double c_rf, double design, double psi,
                     double tau, double mass = MC2_MEV, double qabs = 1.0) {
    const double PI = 3.14159265358979323846;
    if (qabs != 1.0) V *= qabs;                                  // удар ∝ |q|·V
    const double k = 2.0 * PI * hc / c_rf, th = ph_rad + k * tau;
    const double cs = std::cos(psi), sn = std::sin(psi), a = V / design * std::sin(th);
    const double xc = s.x * cs + s.y * sn;
    s.px += a * cs; s.py += a * sn;
    const double dE = -V * k * xc * std::cos(th);
    const double pc = design * (1.0 + s.delta);
    const double E = std::sqrt(pc * pc + mass * mass) + dE;
    s.delta = std::sqrt(E * E - mass * mass) / design - 1.0;
}

// Резонаторы установки (rf_cavities.csv; нет файла ⇒ нет резонаторов). Пустой volt_share ⇒ 1/N.
inline std::vector<CavitySpec> readCavities(const std::string& ws, int lattice) {
    std::vector<CavitySpec> out;
    std::ifstream probe(ws + "tables/rf_cavities.csv");
    if (!probe) return out;
    probe.close();
    static const char* const C6[6] = { "x", "y", "z", "nx", "ny", "nz" };
    Table t = readTable(ws + "tables/rf_cavities.csv");
    int ci = t.col("cavity_id"), cl = t.col("lattice_id"), cs = t.col("volt_share");
    int cvv = t.col("volt_mv"), cvp = t.col("phase_deg"), cvh = t.col("harmonic");   // необязательные: свои V, φ, h
    int ccr = t.col("crab_deg");                                                   // необязательный: краб (плоскость, °)
    auto opt = [&](const std::vector<std::string>& r, int c) {
        std::string v = c >= 0 ? cell(r, c) : std::string();
        return (v.empty() || v == "-") ? std::numeric_limits<double>::quiet_NaN() : std::stod(v);
    };
    std::vector<const std::vector<std::string>*> mine;
    for (auto& r : t.rows) if (cell(r, cl) == std::to_string(lattice)) mine.push_back(&r);
    for (auto* r : mine) {
        CavitySpec c; c.id = cell(*r, ci);
        if (!readPlane(t, *r, "", C6, c.pl)) throw std::runtime_error("rf_cavities: у резонатора " + c.id + " нет плоскости");
        std::string s = cell(*r, cs);
        c.share = (s.empty() || s == "-") ? 1.0 / (double)mine.size() : std::stod(s);
        c.volt = opt(*r, cvv); c.phase = opt(*r, cvp); c.harm = opt(*r, cvh);
        c.crab = opt(*r, ccr);
        if (!std::isnan(c.crab)) c.crab *= 3.14159265358979323846 / 180.0;   // crab_deg → рад
        out.push_back(c);
    }
    return out;
}

// ---- Сигналы во времени (synchrotronsim.waveforms.Wave — дословно та же арифметика) -------------------------
// w(t) = env(t)·[Σ_i A_i·sin(2π(f_i·τ_i + ½·ḟ_i·τ_i²) + φ_i) + table(t)],  τ_i = t − t_ref,i;  t — секунды.
// env — окно (t_on, rise, flat, fall): 0 до t_on, подъём за rise, плато flat, спад за fall, 0 после; подъём и спад
// линейные (env = 1) или «приподнятый косинус» sin²(π/2·u) (env = 2); env = 0 — окна нет (≡ 1).
// table — равномерная сетка (t0, dt, v[0..n−1]), линейная интерполяция; вне сетки 0, periodic — по модулю n·dt.
// Плоская упаковка (Python Wave.flat ↔ waveFromFlat): [n_tone, (A, f, ḟ, φ, t_ref)×n_tone, env, t_on, rise, flat,
// fall, n_v, t0, dt, periodic, v…].
struct Wave {
    std::vector<double> tone;                        // по 5 на тон: A, f (Гц), ḟ (Гц/с), φ (рад), t_ref (с)
    int env = 0; double t_on = 0, rise = 0, flat = 0, fall = 0;
    double t0 = 0, dt = 0; bool periodic = false; std::vector<double> v;
    bool empty() const { return tone.empty() && v.empty(); }
    double envelope(double t) const {
        if (env == 0) return 1.0;
        const double PI = 3.14159265358979323846;
        double u = t - t_on, e;
        if (u < 0.0) return 0.0;
        if (u < rise) e = u / rise;
        else if (u <= rise + flat) return 1.0;
        else if (u < rise + flat + fall) e = 1.0 - (u - rise - flat) / fall;
        else return 0.0;
        if (env == 2) { double s = std::sin(0.5 * PI * e); return s * s; }
        return e;
    }
    double table(double t) const {
        size_t n = v.size();
        if (n == 0) return 0.0;
        double u = (t - t0) / dt;
        if (periodic) {
            u = std::fmod(u, (double)n);
            if (u < 0.0) u = u + (double)n;
            double fi = std::floor(u); size_t i = (size_t)fi; if (i >= n) i = n - 1;
            double fr = u - fi; size_t j = (i + 1) % n;
            return v[i] + (v[j] - v[i]) * fr;
        }
        if (!(u >= 0.0) || u > (double)(n - 1)) return 0.0;
        double fi = std::floor(u); size_t i = (size_t)fi;
        if (i >= n - 1) return v[n - 1];
        return v[i] + (v[i + 1] - v[i]) * (u - fi);
    }
    double operator()(double t) const {
        const double PI = 3.14159265358979323846;
        double e = envelope(t);
        if (e == 0.0) return 0.0;
        double s = 0.0;
        for (size_t k = 0; k + 4 < tone.size(); k += 5) {
            double tau = t - tone[k + 4];
            s = s + tone[k] * std::sin(2.0 * PI * (tone[k + 1] * tau + 0.5 * tone[k + 2] * tau * tau) + tone[k + 3]);
        }
        if (!v.empty()) s = s + table(t);
        return e * s;
    }
};

inline Wave waveFromFlat(const double* a, size_t n) {
    Wave w; size_t p = 0;
    auto need = [&](size_t k) { if (p + k > n) throw std::runtime_error("сигнал: обрыв плоской упаковки"); };
    need(1); size_t nt = (size_t)a[p++];
    need(5 * nt); w.tone.assign(a + p, a + p + 5 * nt); p += 5 * nt;
    need(5); w.env = (int)a[p]; w.t_on = a[p + 1]; w.rise = a[p + 2]; w.flat = a[p + 3]; w.fall = a[p + 4]; p += 5;
    if (w.env < 0 || w.env > 2) throw std::runtime_error("сигнал: окно 0 (нет), 1 (линейное), 2 (косинус)");
    if (w.env && (w.rise < 0 || w.flat < 0 || w.fall < 0)) throw std::runtime_error("сигнал: подъём/плато/спад < 0");
    need(4); size_t nv = (size_t)a[p]; w.t0 = a[p + 1]; w.dt = a[p + 2]; w.periodic = a[p + 3] != 0.0; p += 4;
    need(nv); w.v.assign(a + p, a + p + nv); p += nv;
    if (nv && !(w.dt > 0)) throw std::runtime_error("сигнал: шаг таблицы dt должен быть > 0");
    if (p != n) throw std::runtime_error("сигнал: лишние числа в плоской упаковке");
    return w;
}

// Безсостоятельный нормальный шум: g(seed, i) — Бокс–Мюллер из двух равномерных splitmix64(seed, 2i), (…, 2i+1).
// Одно правило у ядра и Python (synchrotronsim.waveforms.gauss_at): шум кикеров от импульса к импульсу.
inline uint64_t splitmix64(uint64_t z) {
    z = z + 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
inline double unitAt(uint64_t seed, uint64_t i) {                     // (0, 1), шаг 2⁻⁵³
    return ((double)(splitmix64(seed ^ (0xD1B54A32D192ED03ULL * (i + 1))) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}
inline double gaussAt(uint64_t seed, uint64_t i) {
    const double PI = 3.14159265358979323846;
    double u1 = unitAt(seed, 2 * i), u2 = unitAt(seed, 2 * i + 1);
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
}

// Таблица сигналов БД (waveforms.csv: wave_id; kind tone|chirp|table; amp; freq_hz; freq_end_hz; phase_deg; t_ref_s;
// duration_s; env none|linear|cosine; t_on_s; rise_s; flat_s; fall_s; samples_file; periodic) — как
// synchrotronsim.waveforms.load_waves. Строки одного wave_id складываются; окно — общее для сигнала.
// chirp: частота f → f_end за duration_s от t_ref (ḟ = (f_end − f)/duration). table: файл отсчётов
// tables/<samples_file> (столбцы t_s;value, шаг равномерный). Нет файла таблицы ⇒ пусто.
inline std::map<std::string, Wave> readWaves(const std::string& ws) {
    std::map<std::string, Wave> out;
    std::ifstream probe(ws + "tables/waveforms.csv");
    if (!probe) return out;
    probe.close();
    const double PI = 3.14159265358979323846;
    Table t = readTable(ws + "tables/waveforms.csv");
    auto num = [](const std::string& s, double d) { return (s.empty() || s == "-") ? d : std::stod(s); };
    std::map<std::string, std::vector<double>> envs;
    for (auto& r : t.rows) {
        std::string id = cell(r, t.col("wave_id"));
        if (id.empty()) continue;
        Wave& w = out[id];
        std::string kind = cell(r, t.col("kind"));
        for (auto& ch : kind) ch = (char)std::tolower((unsigned char)ch);
        double A = num(cell(r, t.col("amp")), 0.0), f = num(cell(r, t.col("freq_hz")), 0.0);
        double ph = num(cell(r, t.col("phase_deg")), 0.0) * PI / 180.0, tr = num(cell(r, t.col("t_ref_s")), 0.0);
        if (kind == "tone" || kind == "chirp") {
            double fd = 0.0;
            if (kind == "chirp") {
                double T = num(cell(r, t.col("duration_s")), 0.0);
                if (!(T > 0)) throw std::runtime_error("waveforms: у chirp " + id + " duration_s должна быть > 0");
                fd = (num(cell(r, t.col("freq_end_hz")), f) - f) / T;
            }
            double tn[5] = { A, f, fd, ph, tr };
            w.tone.insert(w.tone.end(), tn, tn + 5);
        } else if (kind == "table") {
            if (!w.v.empty()) throw std::runtime_error("waveforms: у сигнала " + id + " больше одной таблицы");
            std::string fn = cell(r, t.col("samples_file"));
            Table s = readTable(ws + "tables/" + fn);
            int ct = s.col("t_s"), cv = s.col("value");
            if (ct < 0 || cv < 0 || s.rows.size() < 2)
                throw std::runtime_error("waveforms: таблица " + fn + " — нужны столбцы t_s;value и ≥ 2 отсчёта");
            double a0 = std::stod(cell(s.rows[0], ct)), a1 = std::stod(cell(s.rows[1], ct));
            w.t0 = a0; w.dt = a1 - a0;
            if (!(w.dt > 0)) throw std::runtime_error("waveforms: таблица " + fn + " — шаг по времени ≤ 0");
            double sc = (cell(r, t.col("amp")).empty() || cell(r, t.col("amp")) == "-") ? 1.0 : A;
            for (auto& q : s.rows) w.v.push_back(sc * std::stod(cell(q, cv)));
            std::string per = cell(r, t.col("periodic"));
            w.periodic = (per == "1" || per == "true" || per == "yes");
        } else {
            throw std::runtime_error("waveforms: сигнал " + id + " — неизвестный вид " + kind + " (tone, chirp, table)");
        }
        std::string en = cell(r, t.col("env"));
        for (auto& ch : en) ch = (char)std::tolower((unsigned char)ch);
        if (!en.empty() && en != "none" && en != "-") {
            int ek = (en == "linear") ? 1 : (en == "cosine" ? 2 : -1);
            if (ek < 0) throw std::runtime_error("waveforms: окно " + en + " (none, linear, cosine)");
            std::vector<double> e = { (double)ek, num(cell(r, t.col("t_on_s")), 0.0), num(cell(r, t.col("rise_s")), 0.0),
                                      num(cell(r, t.col("flat_s")), 0.0), num(cell(r, t.col("fall_s")), 0.0) };
            auto it = envs.find(id);
            if (it != envs.end() && it->second != e)
                throw std::runtime_error("waveforms: у сигнала " + id + " разные окна в строках");
            envs[id] = e;
            w.env = ek; w.t_on = e[1]; w.rise = e[2]; w.flat = e[3]; w.fall = e[4];
        }
    }
    return out;
}

// Модуляция ВЧ опыта: фаза (градусы, к φ) и относительная амплитуда (V·(1 + a)) по абсолютному времени опыта T/c.
// Источник — rf_modulation.csv (exp_id; channel phase_deg|amp_rel; wave_id) или клиент (RFMOD / Ring.set_rf_mod).
struct RfMod {
    Wave phase, amp;
    bool on() const { return !phase.empty() || !amp.empty(); }
};

inline RfMod readRfMod(const std::string& ws, int exp) {
    RfMod m;
    std::ifstream probe(ws + "tables/rf_modulation.csv");
    if (!probe || exp < 0) return m;
    probe.close();
    Table t = readTable(ws + "tables/rf_modulation.csv");
    std::map<std::string, Wave> waves;
    bool loaded = false, has_ph = false, has_am = false;
    for (auto& r : t.rows) {
        if (cell(r, t.col("exp_id")) != std::to_string(exp)) continue;
        if (!loaded) { waves = readWaves(ws); loaded = true; }
        std::string ch = cell(r, t.col("channel")), id = cell(r, t.col("wave_id"));
        auto it = waves.find(id);
        if (it == waves.end()) throw std::runtime_error("rf_modulation: нет сигнала " + id + " в waveforms.csv");
        if (ch == "phase_deg") { if (has_ph) throw std::runtime_error("rf_modulation: два сигнала фазы у опыта"); m.phase = it->second; has_ph = true; }
        else if (ch == "amp_rel") { if (has_am) throw std::runtime_error("rf_modulation: два сигнала амплитуды у опыта"); m.amp = it->second; has_am = true; }
        else throw std::runtime_error("rf_modulation: канал " + ch + " (phase_deg, amp_rel)");
    }
    return m;
}

// ---- Импульсные кикеры (beam_injection.KickerNode / load_kickers) ----------------------------------------
// «Железо» — pulsed_kickers.csv (по lattice_id: плоскость, shape half_sine|trapezoid|wave, duration_s, rise_s), импульс —
// kicker_timing.csv (по exp_id: theta_x_rad, theta_y_rad, delay_s, period_s; wave_id — сигнал формы wave;
// amp_jitter, time_jitter_s, jitter_seed — шум от импульса к импульсу). Удар (elegant KICKER при L = 0):
// px += θx·f(τ), py += θy·f(τ), τ = T/c − delay (с периодом — по модулю), T — абсолютное время опыта (c·t, м).
// wave: f(τ) = w(τ) на [0, D] (AC-диполь, свип частоты, произвольная форма). Шум импульса n (n = ⌊τ/period⌋,
// один импульс — 0): τ ← τ − σ_t·g(seed, 2n+1), f ← f·(1 + σ_a·g(seed, 2n)) — gaussAt, одинаково с Python.
inline double pulseShape(int shape, double D, double rise, double tau) {
    const double PI = 3.14159265358979323846;
    if (tau < 0.0 || tau > D) return 0.0;
    if (shape == 0) return std::sin(PI * tau / D);                     // half_sine
    if (rise > 0.0) {                                                   // trapezoid
        if (tau < rise) return tau / rise;
        if (tau > D - rise) return (D - tau) / rise;
    }
    return 1.0;
}

struct KickerPulse {
    std::string id; PlaneSpec pl; int shape = 0;                        // 0 half_sine, 1 trapezoid, 2 wave
    double D = 0, rise = 0, thx = 0, thy = 0, delay = 0, period = -1.0, s_k = 0;   // period ≤ 0 — один импульс
    Wave wave;                                                          // форма wave: f(τ) = w(τ) на [0, D]
    double amp_jit = 0.0, time_jit = 0.0; uint64_t jit_seed = 0;        // σ_a (отн.), σ_t (с), зерно
    double amplitude(double T) const {
        double tau = T / C_LIGHT - delay;
        uint64_t n = 0;
        if (period > 0) {
            if (tau < 0.0) return 0.0;
            if (amp_jit != 0.0 || time_jit != 0.0) n = (uint64_t)std::floor(tau / period);
            tau = std::fmod(tau, period);
        }
        if (time_jit != 0.0) tau = tau - time_jit * gaussAt(jit_seed, 2 * n + 1);
        double f;
        if (shape == 2) f = (tau < 0.0 || tau > D) ? 0.0 : wave(tau);
        else f = pulseShape(shape, D, rise, tau);
        if (amp_jit != 0.0 && f != 0.0) f = f * (1.0 + amp_jit * gaussAt(jit_seed, 2 * n));
        return f;
    }
    void apply(State& s, double T) const {
        double f = amplitude(T);
        if (f == 0.0) return;
        s.px = s.px + thx * f; s.py = s.py + thy * f;
    }
};

// Импульсы опыта exp: строки kicker_timing.csv + «железо» pulsed_kickers.csv[lattice]. Нет файлов/строк ⇒ пусто.
inline std::vector<KickerPulse> readKickers(const std::string& ws, int lattice, int exp) {
    std::vector<KickerPulse> out;
    if (exp < 0) return out;
    auto exists = [&](const std::string& p) { std::ifstream f(p); return (bool)f; };
    std::string ptim = ws + "tables/kicker_timing.csv", pkik = ws + "tables/pulsed_kickers.csv";
    if (!exists(ptim)) return out;
    Table tm = readTable(ptim);
    int te = tm.col("exp_id"), tk = tm.col("kicker_id"), tx = tm.col("theta_x_rad"), ty = tm.col("theta_y_rad"),
        td = tm.col("delay_s"), tp = tm.col("period_s");
    std::vector<const std::vector<std::string>*> mine;
    for (auto& r : tm.rows) if (cell(r, te) == std::to_string(exp)) mine.push_back(&r);
    if (mine.empty()) return out;
    if (!exists(pkik)) throw std::runtime_error("kicker_timing: у опыта есть импульсы, но нет pulsed_kickers.csv");
    Table hw = readTable(pkik);
    int hk = hw.col("kicker_id"), hl = hw.col("lattice_id"), hs = hw.col("shape"), hd = hw.col("duration_s"),
        hr = hw.col("rise_s");
    static const char* const C6[6] = { "x", "y", "z", "nx", "ny", "nz" };
    auto num = [](const std::string& s, double dflt) { return (s.empty() || s == "-") ? dflt : std::stod(s); };
    std::map<std::string, Wave> waves; bool waves_loaded = false;
    for (auto* r : mine) {
        KickerPulse k; k.id = cell(*r, tk);
        const std::vector<std::string>* h = nullptr;
        for (auto& rr : hw.rows) if (cell(rr, hk) == k.id && cell(rr, hl) == std::to_string(lattice)) { h = &rr; break; }
        if (!h) throw std::runtime_error("kicker_timing: опыт включает кикер " + k.id + ", которого нет у решётки в pulsed_kickers.csv");
        if (!readPlane(hw, *h, "", C6, k.pl)) throw std::runtime_error("pulsed_kickers: у кикера " + k.id + " нет плоскости");
        std::string sh = cell(*h, hs);
        for (auto& ch : sh) ch = (char)std::tolower((unsigned char)ch);
        if (sh.empty() || sh == "half_sine") k.shape = 0;
        else if (sh == "trapezoid") k.shape = 1;
        else if (sh == "wave") k.shape = 2;
        else throw std::runtime_error("pulsed_kickers: кикер " + k.id + " — неизвестная форма " + sh);
        if (k.shape == 2) {                                          // сигнал опыта (waveforms.csv)
            std::string wid = cell(*r, tm.col("wave_id"));
            if (wid.empty()) throw std::runtime_error("kicker_timing: кикер " + k.id + " формы wave — нужен wave_id");
            if (!waves_loaded) { waves = readWaves(ws); waves_loaded = true; }
            auto it = waves.find(wid);
            if (it == waves.end()) throw std::runtime_error("kicker_timing: нет сигнала " + wid + " в waveforms.csv");
            k.wave = it->second;
        }
        k.amp_jit = num(cell(*r, tm.col("amp_jitter")), 0.0);
        k.time_jit = num(cell(*r, tm.col("time_jitter_s")), 0.0);
        { std::string js = cell(*r, tm.col("jitter_seed")); k.jit_seed = (js.empty() || js == "-") ? 0 : (uint64_t)std::stoull(js); }
        k.D = num(cell(*h, hd), 0.0);
        if (!(k.D > 0)) throw std::runtime_error("pulsed_kickers: кикер " + k.id + " — duration_s должна быть > 0");
        k.rise = num(cell(*h, hr), 0.0);
        if (k.shape == 1 && (k.rise < 0 || 2.0 * k.rise > k.D))
            throw std::runtime_error("pulsed_kickers: кикер " + k.id + " — rise_s вне [0; duration_s/2]");
        k.thx = num(cell(*r, tx), 0.0); k.thy = num(cell(*r, ty), 0.0); k.delay = num(cell(*r, td), 0.0);
        std::string ps = cell(*r, tp);
        if (!(ps.empty() || ps == "-")) {
            k.period = std::stod(ps);
            if (!(k.period >= k.D)) throw std::runtime_error("kicker_timing: кикер " + k.id + " — период короче импульса");
        }
        out.push_back(k);
    }
    return out;
}

// Зерно квантового возбуждения частицы p в запросе request: splitmix64 от (seed, request, p). Одно правило у сервера
// кольца (RingModel::particleSeed, request — номер пакетного запроса с 1) и у трекера опытов (--track/--full —
// один запрос, request = 1): при равных зерне, частице и порядке тел на пути шум ISR бит-в-бит одинаков.
inline uint64_t isrSeed(uint64_t seed, uint64_t request, size_t p) {
    uint64_t z = seed + 0x9E3779B97F4A7C15ULL * (request * 1000003ULL + p + 1);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// Часы импульсных кикеров — matrix_traj_export.KickClock: T = T0 + Σ Δt_raw/β(δ) по отрезкам между узлами-событиями
// (кикеры и резонаторы, до кика резонатора); конец пролёта — плюс остаток. β по проектной энергии опыта.
struct KickClock {
    double design = 6000.0, T0 = 0, raw = 0, acc = 0, mass = MC2_MEV;
    double beta(double d) const { double pc = design * (1.0 + d); return pc / std::sqrt(pc * pc + mass * mass); }
    void start(const State& s, double T) { T0 = T; raw = s.t; acc = 0.0; }
    double advance(const State& s) { acc = acc + (s.t - raw) / beta(s.delta); raw = s.t; return T0 + acc; }
    double end(const State& s) const { return T0 + (acc + (s.t - raw) / beta(s.delta)); }
};

// Положение плоскости в линии — beam_injection.locate_plane: slot k — промежуток ПОСЛЕ mags[k] (N−1 — шов
// или луч после последнего), −1 — луч ДО первого; along — путь от выхода mags[k] (у −1 — от входа mags[0]).
// use_rays — искать и на лучах (только у ОТКРЫТОЙ линии; у кольца путь — одни промежутки, луч дал бы место вне его).
inline void locatePlane(const std::vector<Node>& mags, const PlaneSpec& pl, int& slot, double& along,
                        bool use_rays = true) {
    Vec3 n = normalize(pl.n), c = pl.c;
    int N = (int)mags.size(); bool found = false; double bdist = 0;
    for (int i = 0; i < N; ++i) {
        Vec3 A = mags[i].exit, B = mags[(i + 1) % N].entry, AB = B - A;
        double L = norm(AB);
        if (L < 1e-9) continue;
        Vec3 axis = AB * (1.0 / L);
        double denom = dot(n, AB);
        if (std::fabs(denom) < 1e-12 || dot(n, axis) <= 0) continue;
        double t = dot(n, c - A) / denom;
        if (t >= -1e-9 && t <= 1.0 + 1e-9) {
            double dist = norm(A + AB * t - c);
            if (!found || dist < bdist) { found = true; bdist = dist; slot = i; along = t * L; }
        }
    }
    if (!found && use_rays) {                                          // открытая линия: лучи
        struct Ray { int slot; Vec3 P, ax; int sign; };
        Ray rays[2] = { { -1, mags[0].entry, mags[0].axis, -1 }, { N - 1, mags[N - 1].exit, mags[N - 1].axis, +1 } };
        for (auto& ry : rays) {
            double d = dot(n, ry.ax);
            if (d <= 1e-12) continue;
            double s = dot(n, c - ry.P) / d;
            if (ry.sign * s >= 0) {
                double dist = norm(ry.P + ry.ax * s - c);
                if (!found || dist < bdist) { found = true; bdist = dist; slot = ry.slot; along = s; }
            }
        }
    }
    if (!found) throw std::runtime_error("плоскость не пересекает опорную орбиту по направлению нормали "
                                         "ни в одном промежутке (внутри элемента или против хода?)");
}

// Линия — кольцо: шов (выход последнего → вход первого) — прямой промежуток вдоль их осей (beam_injection.SEAM_TOL).
inline bool seamIsDrift(const std::vector<Node>& mags) {
    const double TOL = 1e-3;
    Vec3 A = mags.back().fr_out.p, B = mags.front().fr_in.p, AB = B - A;   // концы дуги (у изгиба ящик ≠ дуга)
    double L = norm(AB);
    if (L < 1e-9) return true;
    Vec3 ax = AB * (1.0 / L);
    // касательные на выходе последнего и входе первого (у изгиба ось ящика в центре повёрнута на пол-угла)
    const Vec3& a1 = mags.back().fr_out.axis; const Vec3& a0 = mags.front().fr_in.axis;
    return dot(ax, a1) > 0 && norm(cross(ax, a1)) < TOL && norm(cross(ax, a0)) < TOL;
}

// Совпадение плоскостей — matrix_tracker._plane_relation(...) == 'same' и нормали сонаправлены.
inline bool samePlane(const PlaneSpec& p, const PlaneSpec& q, const Settings& stg) {
    Vec3 nA = normalize(p.n), nB = normalize(q.n);
    double gap = std::fabs(dot(nB, p.c - q.c));
    return norm(cross(nA, nB)) < stg.plane_parallel_tol && gap < stg.plane_same_tol_m && dot(nA, nB) > 0;
}

// Результат сборки опыта: старт, путь (элементы + узлы-резонаторы), финиш, канон. состояния, кольцо/линия,
// опорная длина пролёта, дуги входов. end_share — доля резонаторов в плоскости финиша (< 0 ⇒ нет);
// end_cav — отдельные резонаторы в этой плоскости со своими параметрами/ошибками (не сводятся в end_share).
// kickers — импульсы на пути (узлы ordered ссылаются по kick_idx), kick_begin/kick_end — индексы кикеров в старте
// разомкнутой линии (начало пролёта) / в плоскости финиша (конец пролёта); design — энергия часов кикеров.
struct Injection { Node plane; std::vector<Node> ordered; Node finish; std::vector<State> states;
                   bool closed; double ring_len = 0.0; std::vector<double> entry_arc;
                   double end_share = -1.0; std::vector<Node> end_cav; int n_cav = 0; std::vector<std::string> skipped;
                   std::vector<KickerPulse> kickers; std::vector<int> kick_begin, kick_end; int n_kick = 0;
                   std::vector<std::string> kick_skipped; double design = 6000.0;
                   double mass = MC2_MEV, qabs = 1.0; };                 // частица (масса МэВ, |q| в e)

// Путь опыта без пучка — beam_injection.build_path: старт/финиш, элементы (с переходом через шов кольца),
// резонаторы cav и импульсные кикеры kick в своих промежутках или в плоскостях финиша/старта. rf ⇒ при пустом
// cav ВЧ в конце пролёта.
inline Injection buildPath(const std::vector<Node>& mags, const ExpPlanes& ep, const std::vector<CavitySpec>& cav,
                           const Settings& stg, bool rf, const std::vector<KickerPulse>& kick = {}) {
    if (mags.empty()) throw std::runtime_error("решётка пуста");
    int N = (int)mags.size();
    Injection inj;
    inj.plane = makePlane(ep.start.c, ep.start.n);
    inj.closed = !ep.has_finish || samePlane(ep.start, ep.finish, stg);
    const bool rays = !inj.closed;                                     // лучи линии — только у открытого пути
    int ks = 0; double as = 0; locatePlane(mags, ep.start, ks, as, rays);
    std::vector<int> order; int kf = ks; double af = as;
    if (inj.closed) {
        if (!seamIsDrift(mags)) throw std::runtime_error("финиш не задан (кольцо), но линия решётки не замкнута");
        inj.finish = inj.plane;
        for (int i = 0; i < N; ++i) order.push_back(((ks + 1 + i) % N + N) % N);
    } else {
        inj.finish = makePlane(ep.finish.c, ep.finish.n);
        locatePlane(mags, ep.finish, kf, af, rays);
        if (kf > ks || (kf == ks && af > as)) {
            for (int i = ks + 1; i <= kf; ++i) order.push_back(i);
        } else {
            if (!seamIsDrift(mags)) throw std::runtime_error("финиш раньше старта, а линия не замкнута");
            for (int i = ks + 1; i < N; ++i) order.push_back(i);
            for (int i = 0; i <= kf; ++i) order.push_back(i);
        }
    }
    if (order.empty()) throw std::runtime_error("на пути старт → финиш нет ни одного элемента");
    // резонаторы установки (только с ВЧ): в своих промежутках пути или в плоскости финиша (конец пролёта)
    std::vector<int> slot_of_gap; slot_of_gap.push_back(ks);
    for (int i : order) slot_of_gap.push_back(i);
    size_t G = order.size();
    std::vector<std::vector<std::pair<double, Node>>> ins(G + 1);
    // где плоскость события на пути: −2 — финиш, −3 — старт разомкнутой линии, −1 — вне пути, g ≥ 0 — промежуток g
    auto place = [&](const PlaneSpec& pl, double& along) -> long {
        if (samePlane(pl, inj.closed ? ep.start : ep.finish, stg)) return -2;
        if (!inj.closed && samePlane(pl, ep.start, stg)) return -3;
        int kc = 0; double ac = 0; locatePlane(mags, pl, kc, ac, rays);
        for (size_t g = 0; g <= G; ++g) {
            if (slot_of_gap[g] != kc) continue;
            double lo = (g == 0) ? as : -INFINITY, hi = (g == G) ? af : INFINITY;
            if (lo < ac && ac < hi) { along = ac; return (long)g; }
        }
        return -1;
    };
    if (rf && cav.empty()) inj.end_share = 1.0;                        // прежнее правило: ВЧ в конце пролёта
    for (auto& cv : cav) {
        double ac = 0; long hit;
        PlaneSpec pl = cv.pl;                                          // неточность dz — резонатор дальше по ходу
        if (cv.dz != 0.0) pl.c = pl.c + normalize(pl.n) * cv.dz;
        try { hit = place(pl, ac); }
        catch (const std::exception& e) { throw std::runtime_error("резонатор " + cv.id + ": " + e.what()); }
        if (hit == -2) {
            // Резонатор в плоскости наблюдения — отдельный узел конца пролёта: его можно адресно
            // настраивать (V/φ/h/freq, ошибки), а не сворачивать в общую долю end_share.
            Node nd = makePlane(pl.c, pl.n);
            nd.cavity = true; nd.cav_share = cv.share; nd.dev = "RF_CAVITY_" + cv.id;
            nd.cav_v = cv.volt; nd.cav_ph = cv.phase; nd.cav_h = cv.harm; nd.cav_freq = cv.freq;
            nd.cav_crab = cv.crab;
            if (cv.err) { nd.cav_err = true; nd.cav_dz = cv.dz; nd.cav_tx = cv.tx; nd.cav_ty = cv.ty; nd.cav_scale = cv.scale; }
            inj.end_cav.push_back(nd);
            continue;
        }
        if (hit < 0) { inj.skipped.push_back(cv.id); continue; }        // вне пути или в старте разомкнутой линии
        Node nd = makePlane(pl.c, pl.n);
        nd.cavity = true; nd.cav_share = cv.share; nd.dev = "RF_CAVITY_" + cv.id;
        nd.cav_v = cv.volt; nd.cav_ph = cv.phase; nd.cav_h = cv.harm; nd.cav_freq = cv.freq; nd.cav_crab = cv.crab;
        if (cv.err) { nd.cav_err = true; nd.cav_dz = cv.dz; nd.cav_tx = cv.tx; nd.cav_ty = cv.ty; nd.cav_scale = cv.scale; }
        ins[hit].push_back({ ac, nd });
    }
    for (auto& kp : kick) {
        double ak = 0; long hit;
        try { hit = place(kp.pl, ak); }
        catch (const std::exception& e) { throw std::runtime_error("кикер " + kp.id + ": " + e.what()); }
        if (hit == -1) { inj.kick_skipped.push_back(kp.id); continue; }
        int idx = (int)inj.kickers.size(); inj.kickers.push_back(kp);
        if (hit == -2) { inj.kick_end.push_back(idx); continue; }
        if (hit == -3) { inj.kick_begin.push_back(idx); continue; }
        Node nd = makePlane(kp.pl.c, kp.pl.n);
        nd.kicker = true; nd.kick_idx = idx; nd.dev = "PULSE_KICKER_" + kp.id;
        ins[hit].push_back({ ak, nd });
    }
    if (rf && !cav.empty() && inj.end_share < 0 && inj.end_cav.empty()) {
        bool any = false; for (auto& v : ins) for (auto& pr : v) if (pr.second.cavity) any = true;
        if (!any) throw std::runtime_error("ни один резонатор установки (rf_cavities.csv) не стоит на пути старт → финиш");
    }
    for (size_t g = 0; g <= G; ++g) {
        std::stable_sort(ins[g].begin(), ins[g].end(),
                         [](const std::pair<double, Node>& a, const std::pair<double, Node>& b) { return a.first < b.first; });
        for (auto& pr : ins[g]) { inj.ordered.push_back(pr.second); if (pr.second.kicker) ++inj.n_kick; else ++inj.n_cav; }
        if (g < G) inj.ordered.push_back(mags[order[g]]);
    }
    // опорная арк-длина входа каждого узла (entry_arc) + длина пролёта (ring_len) — как beam_injection.build_path.
    auto& O = inj.ordered;
    inj.entry_arc.resize(O.size());
    inj.entry_arc[0] = dot(O[0].fr_in.p - inj.plane.fr_out.p, inj.plane.fr_out.axis);   // gap_in
    auto mark = [&](size_t j) {
        O[j].phys.lens_s = inj.entry_arc[j];                   // линза: τ модуляции = t − опорная дуга
        if (O[j].cavity) O[j].s_c = inj.entry_arc[j];
        if (O[j].kicker) inj.kickers[O[j].kick_idx].s_k = inj.entry_arc[j];
    };
    mark(0);
    for (size_t j = 1; j < O.size(); ++j) {
        double ord_gap = dot(O[j].fr_in.p - O[j - 1].fr_out.p, O[j - 1].fr_out.axis);
        inj.entry_arc[j] = inj.entry_arc[j - 1] + O[j - 1].phys.Leff + ord_gap;
        mark(j);
    }
    double gap_out = dot(inj.finish.fr_in.p - O.back().fr_out.p, O.back().fr_out.axis);
    inj.ring_len = inj.entry_arc.back() + O.back().phys.Leff + gap_out;
    for (int i : inj.kick_begin) inj.kickers[i].s_k = 0.0;
    for (int i : inj.kick_end) inj.kickers[i].s_k = inj.ring_len;
    return inj;
}

// Опыт → путь + канонические состояния пучка (rf ⇒ резонаторы установки встают в путь; exp ≥ 0 ⇒ импульсные
// кикеры опыта из kicker_timing.csv; isr ⇒ изгибы с квантовым возбуждением — шум даёт IsrRng трекера).
inline Injection inject(const std::string& ws, int lattice, int group, const ExpPlanes& ep, double design_mev,
                        bool sr, const Settings& stg, bool rf = false, int exp = -1, bool isr = false) {
    LineSpec L = readLineSpec(ws, lattice);
    std::vector<Node> mags = buildLineFrom(L, design_mev, sr || isr, stg, SECTOR_NSLICES, 4, isr, nslByDev());
    // частица — из stg (масса, заряд): часы, ВЧ, излучение
    applyApertures(mags, readApertures(ws, lattice, L));           // камеры (apertures.csv; нет — нет)
    std::vector<LocalPart> parts = loadGroup(ws, group);
    if (parts.empty()) throw std::runtime_error("beam group not found");
    Injection inj = buildPath(mags, ep, rf ? readCavities(ws, lattice) : std::vector<CavitySpec>(), stg, rf,
                              readKickers(ws, lattice, exp));
    inj.design = design_mev; inj.mass = stg.mass_mev; inj.qabs = std::fabs(stg.charge);
    for (auto& p : parts) inj.states.push_back(localToCanonical(p));
    return inj;
}

// ---- ВЧ опыта: none | ideal | sine; резонаторы — узлы пути (cavity, s_c, cav_share) и/или конец пролёта ----
// Часы (дословный порт matrix_traj_export.SineRF): внутри пролёта t — «сырой» путь; на резонаторе запаздывание
// τ = t0 + Σ Δt_raw/β(δ) − (s_c/L)·C_RF, ΔE = V·share·sin(φ + 2πh·τ/C_RF); в конце пролёта
// t ← t0 + Σ Δt_raw/β(δ) − C_RF. Без резонаторов внутри — прежнее t ← t0 + путь/β(δ) − C_RF.
// ideal: δ ← ideal_delta — заданная энергия после резонатора (radiation_params.rf_ideal_energy_mev; пусто — проектная,
// δ = 0), какой бы частица ни прилетела (на каждом резонаторе и в конце, если там резонатор).
struct RfClock { double t0 = 0, raw = 0, acc = 0; bool fired = false;
                 void start(double t) { t0 = t; raw = t; acc = 0.0; fired = false; } };

struct RfSpec {
    enum Type { NONE = 0, IDEAL = 1, SINE = 2 } type = NONE;
    double volt = 0, h = 0, design = 6000.0, c_rf = 0, phase = 0, U0 = 0, L = 0, end_share = -1.0;
    std::vector<Node> end_cav;                        // резонаторы в плоскости финиша со своими параметрами/ошибками
    double mass = MC2_MEV, qabs = 1.0;                // частица: масса, МэВ; |q|, e (удар |q|·V)
    double ideal_delta = 0.0;                        // ideal: δ после резонатора = E_ideal/E_design − 1
    double hn = 0, hvolt = 0, hphase = 0;            // активный гармонический резонатор: n, V_h (МВ), φ_h (рад)
    bool auto_phase = false;
    bool below_transition = false;                   // auto: η < 0 (ниже критической энергии)
    RfMod mod;                                       // модуляция фазы/амплитуды по абсолютному времени (sine)
    const char* name() const { return type == IDEAL ? "ideal" : (type == SINE ? "sine" : "none"); }
    double beta(double d) const { double pc = design * (1.0 + d); return pc / std::sqrt(pc * pc + mass * mass); }
    bool modOn() const { return type == SINE && mod.on(); }
    void prepare(const Injection& inj, double freq_hz, bool phase_auto, double phase_deg);
    // Tabs — абсолютное время опыта (c·t, м) в момент прохода резонатора; нужно лишь при модуляции.
    // scale — неточности резонатора (1 + field)·n_a (CavitySpec::setErr): множитель толчка узла; 1 — прежняя арифметика.
    double kick(double d, double tau, double share, double Tabs = 0.0, double scale = 1.0) const {
        const double PI = 3.14159265358979323846;
        double dE;
        if (mod.on()) {
            double ts = Tabs / C_LIGHT;
            double ph = phase + (mod.phase.empty() ? 0.0 : mod.phase(ts) * PI / 180.0);
            double V = mod.amp.empty() ? volt : volt * (1.0 + mod.amp(ts));
            dE = (V * share) * std::sin(ph + 2.0 * PI * h * tau / c_rf);
        } else {
            dE = (volt * share) * std::sin(phase + 2.0 * PI * h * tau / c_rf);
        }
        if (hn > 0 && hvolt != 0.0) dE += (hvolt * share) * std::sin(hphase + 2.0 * PI * hn * h * tau / c_rf);
        if (scale != 1.0) dE *= scale;
        double pc = design * (1.0 + d);
        if (qabs != 1.0) dE *= qabs;
        double E = std::sqrt(pc * pc + mass * mass) + dE;
        return std::sqrt(E * E - mass * mass) / design - 1.0;
    }
    // Резонатор со своими параметрами: ΔE = V_c·sin(φ_c + 2π·h_c·τ/C_RF) (NaN — общие V·доля, φ, h); модуляция ВЧ
    // действует и на него; активная гармоника RFH — только у резонаторов без своих параметров.
    double kickOwn(double d, double tau, const Node& c, double Tabs = 0.0) const {
        const double PI = 3.14159265358979323846;
        double V = std::isnan(c.cav_v) ? volt * c.cav_share : c.cav_v;
        double ph = std::isnan(c.cav_ph) ? phase : c.cav_ph * PI / 180.0;
        double hc = std::isnan(c.cav_h) ? h : c.cav_h;
        if (mod.on()) {
            double ts = Tabs / C_LIGHT;
            ph += mod.phase.empty() ? 0.0 : mod.phase(ts) * PI / 180.0;
            V = mod.amp.empty() ? V : V * (1.0 + mod.amp(ts));
        }
        const double w = !std::isnan(c.cav_freq) ? 2.0 * PI * c.cav_freq / C_LIGHT : 2.0 * PI * hc / c_rf;
        double dE = V * std::sin(ph + w * tau);
        if (c.cav_scale != 1.0) dE *= c.cav_scale;                  // неточности резонатора: (1 + field)·n_a
        double pc = design * (1.0 + d);
        if (qabs != 1.0) dE *= qabs;
        double E = std::sqrt(pc * pc + mass * mass) + dE;
        return std::sqrt(E * E - mass * mass) / design - 1.0;
    }
    // Неточности резонатора (узел c.cav_err): часы от номинального места (cavRefArc), толчок ×cav_scale, удар
    // повёрнутой оси cavTilt; у идеального δ ← ideal_delta, удар — от изменения δ в нём (dz, field на δ не влияют).
    void atCavity(State& s, const Node& c, RfClock& k, double Tabs = 0.0) const {
        if (type == IDEAL) { double d0 = s.delta; s.delta = ideal_delta; if (c.cav_err) cavTilt(s, c, d0); return; }
        if (type != SINE) return;
        k.acc = k.acc + (s.t - k.raw) / beta(s.delta); k.raw = s.t; k.fired = true;
        double tau = k.t0 + k.acc - (cavRefArc(c) / L) * c_rf;
        if (c.crab()) { kickCrab(s, tau, c, Tabs); return; }
        double d0 = s.delta;
        s.delta = c.cavOwn() ? kickOwn(s.delta, tau, c, Tabs) : kick(s.delta, tau, c.cav_share, Tabs, c.cav_scale);
        if (c.cav_err) cavTilt(s, c, d0);
    }
    void kickCrab(State& s, double tau, const Node& c, double Tabs = 0.0) const {
        const double PI = 3.14159265358979323846;
        double V = std::isnan(c.cav_v) ? 0.0 : c.cav_v;
        double ph = std::isnan(c.cav_ph) ? phase : c.cav_ph * PI / 180.0;
        double hc = std::isnan(c.cav_h) ? h : c.cav_h;
        if (mod.on()) {
            double ts = Tabs / C_LIGHT;
            ph += mod.phase.empty() ? 0.0 : mod.phase(ts) * PI / 180.0;
            V = mod.amp.empty() ? V : V * (1.0 + mod.amp(ts));
        }
        crabKick(s, V, ph, hc, c_rf, design, c.cav_crab, tau, mass, qabs);
    }
    void endPass(State& s, RfClock& k, double Tabs = 0.0) const {
        if (type == IDEAL) { if (end_share > 0 || !end_cav.empty()) s.delta = ideal_delta; return; }
        if (type != SINE) return;
        if (k.fired) s.t = k.t0 + (k.acc + (s.t - k.raw) / beta(s.delta)) - c_rf;
        else s.t = k.t0 + (s.t - k.t0) / beta(s.delta) - c_rf;
        if (end_share > 0) s.delta = kick(s.delta, s.t, end_share, Tabs);
        for (const Node& c : end_cav) {
            const double d0 = s.delta;
            s.delta = c.cavOwn() ? kickOwn(s.delta, s.t, c, Tabs) : kick(s.delta, s.t, c.cav_share, Tabs, c.cav_scale);
            if (c.cav_err) cavTilt(s, c, d0);
        }
    }
};

// Один пролёт старт → путь → финиш; rf != nullptr ⇒ кики резонаторов на пути (конец пролёта — RfSpec::endPass);
// kc != nullptr ⇒ часы и удары импульсных кикеров на пути (начало/конец пролёта — kickPassBegin/kickPassEnd);
// rng != nullptr ⇒ квантовое возбуждение в изгибах (у которых isr_coef ≠ 0).
inline State lineTurn(const Injection& inj, State s, const RfSpec* rf = nullptr, RfClock* k = nullptr,
                      KickClock* kc = nullptr, IsrRng* rng = nullptr, Loss* L = nullptr) {
    const Frame* prev = &inj.plane.fr_out;
    long g = 0;
    for (const Node& nd : inj.ordered) {
        if (L) L->elem = g;                                    // где считаем сейчас (для численной потери)
        s = modified_drift(s, *prev, nd.fr_in, nd.same_plane_as_prev);
        checkAperture(nd, s, 1, L, g);
        s = nd.body(s, rng);
        checkAperture(nd, s, 2, L, g);
        ++g;
        double T = 0.0;
        if (kc && (nd.kicker || nd.cavity)) {                  // часы кикеров — до кика резонатора
            T = kc->advance(s);
            if (nd.kicker) inj.kickers[nd.kick_idx].apply(s, T);
        }
        if (nd.cavity && rf) rf->atCavity(s, nd, *k, T);       // T — абсолютное время (модуляция ВЧ)
        prev = &nd.fr_out;
    }
    if (L) L->elem = g;
    return modified_drift(s, *prev, inj.finish.fr_in, inj.finish.same_plane_as_prev);
}

// Начало пролёта: часы кикеров с абсолютного времени T + удары кикеров в старте разомкнутой линии.
inline void kickPassBegin(const Injection& inj, State& s, KickClock& kc, double T) {
    kc.start(s, T);
    for (int i : inj.kick_begin) inj.kickers[i].apply(s, T);
}
// Конец пролёта (до ВЧ): T в плоскости финиша + удары кикеров в ней; возврат — T старта следующего пролёта.
inline double kickPassEnd(const Injection& inj, State& s, const KickClock& kc) {
    double T = kc.end(s);
    for (int i : inj.kick_end) inj.kickers[i].apply(s, T);
    return T;
}

// Длина ВЧ-оборота и (при auto) синхронная фаза φs = π − asin(U0/V) по потере опорной частицы (нули).
inline void RfSpec::prepare(const Injection& inj, double freq_hz, bool phase_auto, double phase_deg) {
    const double PI = 3.14159265358979323846;
    L = inj.ring_len; end_share = inj.end_share; end_cav = inj.end_cav;
    // f_RF по умолчанию = h·β0c/L (у электрона — h·c/L: прежнее соглашение, β0 ≈ 1)
    const bool el = (mass == MC2_MEV && qabs == 1.0);
    c_rf = (freq_hz > 0) ? h * C_LIGHT / freq_hz : (el ? inj.ring_len : inj.ring_len / beta(0.0));
    auto_phase = phase_auto;
    if (phase_auto) {
        State z{ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
        double d1 = lineTurn(inj, z).delta;
        double pc0 = design, pc1 = design * (1.0 + d1);
        U0 = std::sqrt(pc0 * pc0 + mass * mass) - std::sqrt(pc1 * pc1 + mass * mass);
        if (qabs != 1.0) U0 /= qabs;                               // в единицах напряжения: |q|·V·sin φs = U0
        // с гармоническим резонатором синхронная фаза основной ВЧ — из V·sin φ + V_h·sin φ_h = U0
        double need = U0 - ((hn > 0) ? hvolt * std::sin(hphase) : 0.0);
        if (!(std::fabs(need) < volt)) throw std::runtime_error("ВЧ sine: напряжения не хватает на потерю за оборот");
        // знак коэффициента скольжения η по времени пролёта частиц с ±δ (T = путь/β): выше перехода (η > 0) —
        // спад синуса φs = π − asin, ниже (η < 0, у адронов до γₜ) — подъём φs = asin
        const double dd = 1e-7;
        State zp{ 0.0, 0.0, 0.0, 0.0, 0.0, dd }, zm{ 0.0, 0.0, 0.0, 0.0, 0.0, -dd };
        const double Tp = lineTurn(inj, zp).t / beta(dd), Tm = lineTurn(inj, zm).t / beta(-dd);
        below_transition = Tp < Tm;
        phase = below_transition ? std::asin(need / volt) : PI - std::asin(need / volt);
    } else {
        phase = phase_deg * PI / 180.0;
    }
}

// ---- ТРЕК: N пролётов (старт → путь → финиш; у разомкнутой линии — ПОРТАЛ: финиш → старт) + ВЧ -------
struct TrackResult { State final_state; int surv_turns; bool lost; };

inline TrackResult trackParticle(const Injection& inj, const State& st0, int n_turns, const RfSpec& rf,
                                 IsrRng* rng = nullptr) {
    State s = st0; int done = 0; RfClock k;
    bool kick = !inj.kickers.empty() || rf.modOn();            // часы — у кикеров и у модуляции ВЧ
    KickClock kc; kc.design = inj.design; kc.mass = inj.mass; double T = s.t;      // T — абсолютное время
    try {
        for (int turn = 0; turn < n_turns; ++turn) {
            k.start(s.t);
            if (kick) kickPassBegin(inj, s, kc, T);
            s = lineTurn(inj, s, &rf, &k, kick ? &kc : nullptr, rng);
            if (kick) T = kickPassEnd(inj, s, kc);
            rf.endPass(s, k, T);
            done = turn + 1;
        }
    } catch (const ParticleLost&) {
        return { s, done, true };
    }
    return { s, done, false };
}

// ДЛИННЫЙ трек: состояние (x,px,y,py) у плоскости старта РАЗ ЗА ОБОРОТ (как long_trajectories: tt[0]=старт,
// tt[k]=после k-го оборота, ≤n_turns+1 точек). Для вывода в .npz анализатору.
struct LongResult { std::vector<std::array<double, 4>> tt; int surv_turns = 0; State final_state; bool lost = false;
                    Loss loss; };

inline LongResult trackLong(const Injection& inj, const State& st0, int n_turns, const RfSpec& rf,
                            IsrRng* rng = nullptr) {
    LongResult r; State s = st0; RfClock k; Loss* L = &r.loss;
    bool kick = !inj.kickers.empty() || rf.modOn();            // часы — у кикеров и у модуляции ВЧ
    KickClock kc; kc.design = inj.design; kc.mass = inj.mass; double T = s.t;      // T — абсолютное время
    r.tt.push_back({ s.x, s.px, s.y, s.py });
    try {
        for (int turn = 0; turn < n_turns; ++turn) {
            k.start(s.t);
            if (kick) kickPassBegin(inj, s, kc, T);
            L->turn = turn;
            s = lineTurn(inj, s, &rf, &k, kick ? &kc : nullptr, rng, L);
            if (kick) T = kickPassEnd(inj, s, kc);
            rf.endPass(s, k, T);
            r.tt.push_back({ s.x, s.px, s.y, s.py });
            r.surv_turns = turn + 1;
        }
        L->turn = -1; L->elem = -1;
    } catch (const ParticleLost&) {
        r.lost = true;
        if (L->where == 0) { L->where = 3; L->x = s.x; L->y = s.y; }
    }
    r.final_state = s;
    return r;
}

// Локальные (x,y) в рамке fr → глобальные XYZ (matrix_traj_export.gp).
inline void gp(const Frame& fr, double x, double y, double& X, double& Y, double& Z) {
    Vec3 p = fr.p + fr.u * x + fr.v * y; X = p.x; Y = p.y; Z = p.z;
}

// ПОЛНЫЙ трек: запись (S,x,px,y,py,ct,delta,elem)+глоб.XYZ на ГРАНИЦАХ каждого элемента за все обороты
// (для анализа x(S)/спектра/тюнов) с равномерным прореживанием до target точек. БЕЗ ВЧ — как local_trajectories.
struct FullResult {
    std::vector<double> S, x, px, y, py, ct, delta, X, Y, Z;
    std::vector<int64_t> elem;
    int surv_turns = 0;
    size_t size() const { return S.size(); }
};

inline FullResult trackFull(const Injection& inj, const State& st0, int n_turns, int target,
                            IsrRng* rng = nullptr) {
    FullResult r; State st = st0;
    const auto& O = inj.ordered; const auto& ea = inj.entry_arc;
    auto rec = [&](double s, const State& p, int64_t el, const Frame& fr) {
        r.S.push_back(s); r.x.push_back(p.x); r.px.push_back(p.px); r.y.push_back(p.y);
        r.py.push_back(p.py); r.ct.push_back(p.t); r.delta.push_back(p.delta); r.elem.push_back(el);
        double X, Y, Z; gp(fr, p.x, p.y, X, Y, Z); r.X.push_back(X); r.Y.push_back(Y); r.Z.push_back(Z);
    };
    bool kick = !inj.kickers.empty(); KickClock kc; kc.design = inj.design; kc.mass = inj.mass; double T = st.t;  // часы кикеров
    auto event = [&](const Node& nd) {                                   // удар импульсного кикера после тела узла
        if (!kick || !(nd.kicker || nd.cavity)) return;
        double Tn = kc.advance(st);
        if (nd.kicker) inj.kickers[nd.kick_idx].apply(st, Tn);
    };
    rec(0.0, st, 0, inj.plane.fr_out);                                   // старт у плоскости
    try {
        for (int turn = 0; turn < n_turns; ++turn) {
            double base = turn * inj.ring_len;
            if (kick) kickPassBegin(inj, st, kc, T);
            st = modified_drift(st, inj.plane.fr_out, O[0].fr_in, O[0].same_plane_as_prev);
            rec(base + ea[0], st, 1, O[0].fr_in);                        // вход эл.0
            checkAperture(O[0], st, 1, nullptr, 0);
            st = O[0].body(st, rng); event(O[0]);
            checkAperture(O[0], st, 2, nullptr, 0);
            rec(base + ea[0] + O[0].phys.Leff, st, 1, O[0].fr_out);      // выход эл.0
            for (size_t j = 1; j < O.size(); ++j) {
                st = modified_drift(st, O[j - 1].fr_out, O[j].fr_in, O[j].same_plane_as_prev);
                rec(base + ea[j], st, (int64_t)(j + 1), O[j].fr_in);
                checkAperture(O[j], st, 1, nullptr, (long)j);
                st = O[j].body(st, rng); event(O[j]);
                checkAperture(O[j], st, 2, nullptr, (long)j);
                rec(base + ea[j] + O[j].phys.Leff, st, (int64_t)(j + 1), O[j].fr_out);
            }
            // финиш — явная плоскость опыта (кольцо: = старт, элемент 0; линия: элемент N+1, дальше портал)
            st = modified_drift(st, O.back().fr_out, inj.finish.fr_in, inj.finish.same_plane_as_prev);
            if (kick) T = kickPassEnd(inj, st, kc);
            rec(base + inj.ring_len, st, inj.closed ? 0 : (int64_t)(O.size() + 1), inj.finish.fr_in);
            r.surv_turns = turn + 1;
        }
    } catch (const ParticleLost&) {}
    size_t n = r.size();                                                 // равномерное прореживание (шаг ceil(n/target))
    if (target > 0 && (int)n > target) {
        size_t step = (n + (size_t)target - 1) / (size_t)target;
        FullResult ds; ds.surv_turns = r.surv_turns;
        for (size_t i = 0; i < n; i += step) {
            ds.S.push_back(r.S[i]); ds.x.push_back(r.x[i]); ds.px.push_back(r.px[i]); ds.y.push_back(r.y[i]);
            ds.py.push_back(r.py[i]); ds.ct.push_back(r.ct[i]); ds.delta.push_back(r.delta[i]);
            ds.elem.push_back(r.elem[i]); ds.X.push_back(r.X[i]); ds.Y.push_back(r.Y[i]); ds.Z.push_back(r.Z[i]);
        }
        return ds;
    }
    return r;
}

} // namespace mc
