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
//   TRACK n turns [turn0]        + n·6 чисел → OK m + m чисел (NaN у потерянных)
//   TBT n turns limit [turn0]    + n·6       → OK m + n·(turns+1)·6 (NaN после потери; limit ≤ 0 — без порога)
//   ELEM n [turn0]               + n·6       → OK m + n·(n_mag+1)·6 (выход каждого магнита + плоскость)
//   PULSES n + n строк «id shape D rise θx θy delay period cx cy cz nx ny nz» → OK 0 (импульсные кикеры)
//   APERTURES n + n·5 чисел (shape ax ay dx dy на магнит; n = 0 — снять)  → OK 0 (камеры, см. ниже)
//   LOSS n turns limit [turn0] + n·6 → OK m + n·11 (финал 6 — NaN у потерянных; оборот, магнит, где, x, y потери)
//   BPMTBT n turns k [turn0] + k номеров строк (возрастают; как строки ELEM) + n·6 → OK m + n·turns·k·6
//     (пооборотные состояния в строках: оборот — как TRACK, с ВЧ и часами; NaN после потери)
//   ACCUM n turns k nt what every limit turn0 refmode nrot nsch — серия с накоплением сумм по строкам (см. ниже
//     «НАКОПЛЕНИЕ»): затем nsch текстовых строк расписания «имя j id len» (id «-» — нет), затем двоично: k строк
//     накопления, nt строк TbT (возрастают), nrot чисел поворота (0 или (n_mag+1)·2: cos, sin на строку), опорная
//     точка ((n_mag+1)·2: x, y; только refmode 2), значения расписания (Σlen), n·6 состояний →
//     OK m + n·11 (как LOSS) + k·W сумм (W = 3/5/6 при what 1/2/3) + (n_mag+1)·2 опорной точки + turns·nt·3 TbT
//   PIECES n             + n·6           → OK m + n·(n_pieces+1)·6 (старт + после каждого куска)
//   JUNCTION n           + 24 + n·6      → OK m + n·6 (стык плоскостей A→B: p, axis, u, v каждой)
//   PIECEMETA / INFO                     → OK k + k текстовых строк
//   DESCRIBE                             → OK m + описание узлов (DESCRIBE_COLS × n_mag + 48 чисел плоскостей)
//   KICK j theta | VKICK j theta | YAW j alpha | DK j dk | DKV j dk | DSK j dk | DK2 j dk | DK3 j dk | RESET → OK 0
//     (DK — k1 и k1v вместе, как возбуждение квадруполя; DKV — только вертикальный k1v)
//   BSCALE j f → OK 0: угол и грани изгиба j = f × исходные, рамки заново (живой зазор: поле полюсов ИД ∝ K)
//   RF on volt_mv harmonic phase_deg freq_hz → OK 0 (параметры ВЧ на лету; переживает RESET)
//   RFH n volt_mv phase_deg → OK 0 (гармонический резонатор: кратность n, напряжение, фаза; переживает RESET)
//   KMAP j nx ny nslice has1 + двоичные x[nx] y[ny] kx ky [kx1 ky1] (ny·nx, рад) → OK 0 (кик-карта ИД; nx = 0 — снять)
//   EDGE k → OK 0 (порядок граней изгибов: 1 — линза elegant, 2 — + TRANSPORT 2-го порядка; переживает RESET)
//   CAV id V φ h → OK 0 (свои напряжение МВ, фаза °, кратность резонатора id; nan — общие ВЧ; переживает RESET)
//   CAVERR id dz yaw pitch field → OK 0 (неточности резонатора id: сдвиг вдоль пучка, м — узел дальше по ходу, фаза по
//     номинальному месту; рыскание/тангаж оси, рад — энергия ×n_a, удар Δp⊥ = Δδ·n⊥/n_a; напряжение ×(1 + field);
//     «задать», нули — снять; переживает RESET и CAV; краб — ошибка; см. CavitySpec::setErr в matrix_ring.h)
//   FINISH d → OK 0 (ОТКРЫТАЯ ЛИНИЯ: финишная плоскость в d м за выходом последнего магнита; nan — кольцо; переживает
//     RESET). Оборот линии = старт → магниты → финиш; финиш — портал: частица выходит из него и входит в старт с
//     теми же локальными координатами (следующий «оборот» — снова линия). Замыкающего стыка нет.
//   FSE j v → OK 0 (ошибка поля секторного изгиба: поле и краевые линзы ×(1+v), рамки и грани неподвижны — FSE elegant)
//   ENERGY E → OK 0 (опорная энергия, МэВ, на ходу: СИ изгибов, удар ВЧ, β часов; подъём энергии; переживает RESET)
//   PARTICLE m q → OK 0 (частица пучка: масса, МэВ, и заряд в e со знаком; СИ, β часов, удар ВЧ, вещество, сепаратор;
//     переживает RESET; электрон — 0.51099895069 −1)
//   RFMOD np na + np + na чисел (плоские сигналы фазы, град, и отн. амплитуды; 0 0 — снять) → OK 0 (модуляция ВЧ)
//   ANALYTIC what m + m чисел → OK k + k чисел: линейная аналитика по ТЕКУЩЕМУ состоянию (analytic_linear.h,
//     RingModel::analytic; раскладка — an::analyticFlat): what 1 — матрицы, Твисс, хроматизм; 2 — интегралы СИ
//   ANMAP m + m чисел → OK k + k чисел: отображение оборота рядами (ДА) по ТЕКУЩЕМУ состоянию (analytic_map.h,
//     RingModel::analyticMap; раскладка — da::oneTurnFlat): вход N slices design_mev mass charge
// Срезы (PIECES/PIECEMETA) — копии магнитов: возмущения KICK..DK3 помечают их устаревшими, и они лениво
// пересобираются перед следующим PIECES/PIECEMETA (YAW меняет только рамки магнита — их срезы читают напрямую).
//
// РЕЗОНАТОРЫ УСТАНОВКИ (rf_cavities.csv по lattice_id, как beam_injection.load_cavities). Нет строк ⇒ ВЧ на
// плоскости наблюдения в конце оборота (как всегда). Есть ⇒ при включённом ВЧ кик на каждом резонаторе в своём
// промежутке (часы: запаздывание τ = t0 + Σ Δt_raw/β − (s_c/C)·C_RF) и в конце оборота — только резонатор
// в плоскости наблюдения. Одиночные пролёты ELEM/PIECES применяют резонаторы внутри пути (иначе 6D-орбита
// после резонатора неверна), конец оборота — только turn(). Неточности резонатора (CAVERR) — только у узлов пути:
// резонатор с неточностями в плоскости наблюдения — ошибка (как свой резонатор там).
//
// ИМПУЛЬСНЫЕ КИКЕРЫ (опыт: pulsed_kickers.csv + kicker_timing.csv, как трекер опытов --track; задаёт клиент —
// команда PULSES / Ring.set_kickers). Удар px += θx·f(τ), py += θy·f(τ) по АБСОЛЮТНОМУ времени T (c·t, м) —
// часы KickClock, как у трекера опытов. turn0 запроса — номер оборота от начала отсчёта: T в начале оборота
// = turn0·L + t (L = C_RF при ВЧ, иначе периметр; у трекера опытов T = n·C_RF + t — то же правило), дальше
// T копится по пролётам. Кикер в плоскости наблюдения бьёт в конце оборота. shape 0 — полусинус, 1 — трапеция;
// period ≤ 0 — один импульс. PIECES кикеров не видит (срезы — для диффузии квантового излучения).
// shape 2 — сигнал (Wave): строка PULSES продолжается «aj tj seed nw», затем nw чисел плоского сигнала двоично;
// aj/tj/seed — шум от импульса к импульсу (σ амплитуды отн., σ времени с, зерно; см. KickerPulse).
//
// МОДУЛЯЦИЯ ВЧ (RFMOD / Ring.set_rf_mod): фаза φ + w_φ(T/c) (градусы) и напряжение V·(1 + w_a(T/c)) на каждом
// проходе резонатора по абсолютному времени опыта — тем же часам, что у кикеров (turn0 запроса — номер оборота).
// Пустые сигналы — ВЧ дословно прежний. Переживает RESET.
// Кикеры и резонаторы — одна лента «событий» промежутка в порядке хода (часы кикеров — до кика резонатора).
//
// АПЕРТУРЫ (камеры): у каждого магнита эллипс/прямоугольник в его рамке, проверка на входе и выходе тела
// (matrix_ring.h: Aperture, checkAperture). Источник: заданы клиентом (APERTURES / Ring.set_apertures) — они;
// иначе при чтении таблиц ws — apertures.csv (readApertures; нет файла — камер нет). Переживают RESET. Учёт
// потерь — запрос LOSS: оборот, магнит (n_mag — плоскость) и место (1 — вход, 2 — выход, 3 — численно,
// 4 — порог limit у плоскости), координаты в момент потери. ELEM после потери даёт NaN (датчик без сигнала).
//
// ИСТОЧНИК РЕШЁТКИ. Сервер читает таблицы ws (readLineSpec/readCavities). Модуль расширения (src/py_engine.cpp)
// может задать RingModel::spec/cav_spec — описание линии из Python-модели Machine: тогда build() (и RESET)
// собирает кольцо из памяти, без чтения диска. Узлы в обоих случаях строит одна функция buildLineFrom.
//
// ЧАСТОТА ВЧ. freq_hz ≤ 0 ⇒ f_RF = h·c/C (резонатор настроен на геометрический периметр — как было всегда).
// freq_hz > 0 ⇒ «длина ВЧ-оборота» C_RF = h·c/f_RF: за оборот опорные часы уходят на C_RF (не на C), фаза
// 2πh·t/C_RF. Расстройка Δf сдвигает равновесную энергию δ ≈ −Δf/(η·f) — ВЧ-частота становится актуатором.
//
// НАКОПЛЕНИЕ (ACCUM / Ring.track_accum; docs/SIMULATOR_ARCHITECTURE.md п. 4–5). Серия turns оборотов как LOSS (потери,
// камеры, порог limit у плоскости, ВЧ, излучение, кикеры, часы turn0) и по ходу — суммы на выбранных строках (строка
// j — выход магнита j, n_mag — плоскость, как ELEM/BPMTBT) по ЖИВЫМ частицам и оборотам серии, у которых
// (turn0 + k) mod every = 0: N (живых·оборотов), Σdx, Σdy; what ≥ 2 — + Σdx², Σdy²; what 3 — + Σdx·dy;
// dx = x − x_ref строки (опорная точка: refmode 0 — ноль, 1 — центр пучка на входе, проведённый первым оборотом
// серии без ISR, 2 — заданная клиентом). Поворот (cos, sin) строки — координаты в опорной рамке (проектный крен:
// x' = c·x − s·y, y' = s·x + c·y) до вычитания. TbT — на каждом обороте у строк nt: N, Σdx, Σdy. Свёртка: частицы
// разбиты на блоки по номеру (число блоков — от n и числа строк, не от потоков), у блока свои суммы, частицы блока
// — по порядку, блоки сводятся по порядку ⇒ бит в бит при любом числе потоков. Обороты между правками расписания —
// один параллельный сегмент: блок проходит их подряд без барьера на каждом обороте, TbT блока — в буфер оборота, свод
// по блокам после сегмента (у каждой частицы своё состояние, генератор ISR и часы — как LOSS: финал ≡ LOSS бит в бит).
// РАСПИСАНИЕ (строки «имя j id len» + значения): на обороте k серии строка даёт значение min(k, len−1) (короче
// серии — последнее держится). DK/DKV/DSK/DK2/DK3 j — ПРИРАЩЕНИЯ к значению на начало серии (как команды),
// KICK/VKICK j — угол, FSE/BSCALE j — ошибка поля / масштаб изгиба, DX…DROLL j — положение (все — задать, как
// одноимённые команды), RF_VOLT/RF_PHASE — общие V (МВ), φ (°) ВЧ, CAV_VOLT/CAV_PHASE id — свои V/φ
// резонатора (задать, как CAV). Ставится в начале оборота, одинаково для всех частиц (между параллельными
// участками); цель с неизменным значением не трогается. После серии кольцо — в состоянии последнего оборота (свои
// V/φ резонаторов — в описании, как после CAV). Ступенька в таблице ≡ команде между двумя сериями бит в бит.
#pragma once
#include "matrix_ring.h"
#include "analytic_linear.h"
#include "analytic_map.h"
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
    double finish = std::numeric_limits<double>::quiet_NaN(); // NaN ⇒ кольцо; иначе открытая линия: финиш в finish м
                                                              //   за выходом последнего магнита (портал)
    double design_mev = 6000.0;
    double mass_mev = MC2_MEV, charge = -1.0;        // частица пучка (масса, МэВ; заряд, e); переживает RESET
    bool sr = false, isr = false;
    int nsl = SECTOR_NSLICES, order = 4;
    int edge_order = 1;                              // грани изгибов: 1 — линза (elegant), 2 — + TRANSPORT 2-го порядка
    bool rf = false; double volt_mv = 0, harmonic = 0, phase_deg = 0;
    double freq_hz = 0;                              // ≤ 0 ⇒ f_RF = h·c/C (C_RF = периметр); > 0 ⇒ C_RF = h·c/f_RF
    // активный гармонический резонатор (двойная ВЧ): ΔE += V_h·share·sin(φ_h + 2π·n·h·t/C_RF); n = 0 — нет
    double harm_n = 0, harm_volt_mv = 0, harm_phase_deg = 0;
    // идеальный ВЧ (RFIDEAL): на каждом ускоряющем резонаторе (и в плоскости, если резонатор там) δ ← ideal_delta —
    // заданная энергия, какой бы частица ни прилетела: потери возмещены, синхротронных колебаний нет (как RfSpec IDEAL)
    bool rf_ideal = false; double ideal_delta = 0;
    uint64_t seed = 12345;
};

struct Piece { int mag; bool junction; Element el; };

// ОПИСАНИЕ УЗЛОВ (команда DESCRIBE, модуль: Ring.describe_flat) — ТЕКУЩЕЕ состояние ядра для Python-описания
// магнитов (ring_cpp.CppRing.mags/plane): аналитика видит ровно то кольцо, которое трекает ядро, со всеми
// возмущениями, без второй сборки решётки. Плоский массив: n_mag строк по столбцам DESCRIBE_COLS («имя:ширина»,
// ширина 1 опускается; рамка — p, axis, u, v по 3), затем 48 чисел: плоскость наблюдения и конец оборота
// (fr_in, fr_out каждой). Разбор — ring_cpp.parse_describe. Флаги и целые — как double.
constexpr const char* DESCRIBE_COLS =
    "center:3 axis:3 uhat:3 vhat:3 entry:3 exit:3 fr_in:12 fr_out:12 Leff theta0 k1 k1v k2 k3 ks hkick vkick "
    "edge1 edge2 kEdge1 kEdge2 psi1 psi2 rinv rad_coef isr_coef lf1 lf2 theta0_0 edge1_0 edge2_0 "
    "sector kick same_plane_as_prev nsl nsl_box fse";

// РАСПИСАНИЕ ПАРАМЕТРОВ ПО ОБОРОТАМ СЕРИИ (см. шапку «РАСПИСАНИЕ»): строка — канал (код, элемент j или резонатор id)
// и значения по оборотам v[off … off+len). Только чтение во время оборота.
// Каналы расписания. Элементы (цель — номер магнита j): DK…DK3 — приращения к значению на начало серии; KICK, VKICK,
// FSE, BSCALE, DX…DROLL — задать (как одноимённые команды). Затем общий ВЧ и свои V/φ резонаторов.
enum SchedCode { SC_DK, SC_DKV, SC_DSK, SC_DK2, SC_DK3, SC_KICK, SC_VKICK, SC_FSE, SC_BSCALE, SC_DX, SC_DY, SC_DZ,
                 SC_DYAW, SC_DPITCH, SC_DROLL, SC_RF_VOLT, SC_RF_PHASE, SC_RF_FREQ, SC_CAV_VOLT, SC_CAV_PHASE,
                 SC_CAV_FREQ, SC_COUNT };
constexpr const char* SCHED_NAMES[SC_COUNT] = { "DK", "DKV", "DSK", "DK2", "DK3", "KICK", "VKICK", "FSE", "BSCALE",
                                                "DX", "DY", "DZ", "DYAW", "DPITCH", "DROLL", "RF_VOLT",
                                                "RF_PHASE", "RF_FREQ", "CAV_VOLT", "CAV_PHASE", "CAV_FREQ" };
struct SchedRow { int code = 0; long j = -1; std::string id; size_t off = 0, len = 0; };
struct Schedule {
    std::vector<SchedRow> rows;
    std::vector<double> v;                                   // значения строк подряд
    bool empty() const { return rows.empty(); }
    size_t col(const SchedRow& r, long k) const { return r.off + (size_t)std::min<long>(k, (long)r.len - 1); }
};
// Расписание из плоских массивов — одна функция модуля и сервера: имена каналов, элементы j (−1 — нет), id
// резонаторов ("" или "-" — нет), длины строк, значения подряд.
inline Schedule makeSchedule(const std::vector<std::string>& names, const std::vector<long>& js,
                             const std::vector<std::string>& ids, const std::vector<long>& lens,
                             const double* v, size_t nv) {
    Schedule S;
    if (js.size() != names.size() || ids.size() != names.size() || lens.size() != names.size())
        throw std::runtime_error("расписание: имена, элементы, id и длины — одной длины");
    size_t off = 0;
    for (size_t i = 0; i < names.size(); ++i) {
        SchedRow r;
        r.code = -1;
        for (int c = 0; c < SC_COUNT; ++c) if (names[i] == SCHED_NAMES[c]) r.code = c;
        if (r.code < 0) throw std::runtime_error("расписание: канал " + names[i] + " неизвестен (DK DKV DSK DK2 DK3 KICK "
                                                 "VKICK FSE BSCALE DX DY DZ DYAW DPITCH DROLL RF_VOLT RF_PHASE RF_FREQ "
                                                 "CAV_VOLT CAV_PHASE CAV_FREQ)");
        if (lens[i] < 1) throw std::runtime_error("расписание: у строки " + names[i] + " нет значений");
        r.j = js[i]; r.id = (ids[i] == "-") ? std::string() : ids[i];
        r.off = off; r.len = (size_t)lens[i]; off += r.len;
        S.rows.push_back(r);
    }
    if (off != nv) throw std::runtime_error("расписание: число значений ≠ сумме длин строк");
    S.v.assign(v, v + nv);
    for (double x : S.v)
        if (!std::isfinite(x)) throw std::runtime_error("расписание: значение — не конечное число");
    return S;
}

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
    Node fin;                                        // плоскость конца оборота: у кольца = plane, у линии — финиш
    std::vector<double> s_in, s_out;
    double circumference = 0.0;
    double c_rf = 0.0;                               // длина ВЧ-оборота: периметр или h·c/f_RF (setRf)
    std::vector<Piece> pieces;                       // читать через currentPieces(): после возмущения устаревают
    bool pieces_stale = false;
    std::vector<std::vector<Node>> ev_before;        // события (резонаторы, кикеры) в промежутке ПЕРЕД mags[j]
    std::vector<Node> ev_tail;                       // после последнего магнита, до плоскости
    double end_share = -1.0;                         // доля резонаторов в плоскости наблюдения (< 0 ⇒ нет)
    std::vector<Node> end_cav;                       // отдельные резонаторы в плоскости наблюдения
    bool has_cav = false;
    std::shared_ptr<const std::vector<KickerPulse>> kick_spec;   // импульсные кикеры опыта; переживают RESET
    std::vector<KickerPulse> kickers;                // на кольце (узлы ev_* ссылаются по kick_idx)
    std::vector<int> kick_end;                       // кикеры в плоскости наблюдения — удар в конце оборота
    RfMod rfmod;                                     // модуляция фазы/амплитуды ВЧ (RFMOD); переживает RESET
    std::map<int, std::shared_ptr<const KickMapT>> kmaps;   // кик-карты ИД по индексу магнита (KMAP); переживают RESET
    std::map<int, std::vector<std::pair<std::string, double>>> params;   // PARAM j key v — поверх описания; переживают RESET
    std::shared_ptr<const std::vector<Aperture>> ap_spec;   // камеры от клиента (ap_set; пусто — без камер)
    bool ap_set = false;                             // false ⇒ из apertures.csv при чтении таблиц ws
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
        stg.edge_order = cfg.edge_order;
        stg.mass_mev = cfg.mass_mev; stg.charge = cfg.charge;
        std::vector<Aperture> csv_ap;
        if (spec) {
            mags = buildLineFrom(*spec, cfg.design_mev, cfg.sr || cfg.isr, stg, cfg.nsl, cfg.order, cfg.isr,
                                 nsl_dev_explicit ? nsl_dev : nslByDev());
        } else {                                      // = buildLine, плюс камеры из apertures.csv
            LineSpec L = readLineSpec(ws, cfg.lattice);
            mags = buildLineFrom(L, cfg.design_mev, cfg.sr || cfg.isr, stg, cfg.nsl, cfg.order, cfg.isr,
                                 nsl_dev_explicit ? nsl_dev : nslByDev());
            if (!ap_set) csv_ap = readApertures(ws, cfg.lattice, L);
        }
        if (mags.empty()) throw std::runtime_error("решётка пуста");
        applyApertures(mags, ap_set ? (ap_spec ? *ap_spec : std::vector<Aperture>()) : csv_ap);
        placePlanes();
        updateRf();
        setupEvents();
        for (auto& kv : kmaps)                      // кик-карты — поверх пересобранных магнитов
            if (kv.first >= 0 && kv.first < (int)mags.size()) mags[kv.first].phys.kmap = kv.second;
        for (auto& kv : params)                     // параметры элементов на ходу — поверх описания
            if (kv.first >= 0 && kv.first < (int)mags.size())
                for (auto& p : kv.second) mags[kv.first].phys.setParam(p.first, p.second);
        buildPieces();
    }
    bool open() const { return !std::isnan(cfg.finish); }
    // Плоскости старта и конца оборота, s и длина оборота — по текущим рамкам магнитов и cfg.lead/cfg.finish.
    // Кольцо: старт в lead м перед первым магнитом (NaN — половина замыкающего промежутка), конец = старт.
    // Линия: конец — финиш в finish м за выходом последнего магнита по его оси; длина оборота — длина линии.
    void placePlanes() {
        const Node& m0 = mags.front(); const Node& m1 = mags.back();
        double gap = dot(m0.fr_in.p - m1.fr_out.p, m1.fr_out.axis);
        if (open() && std::isnan(cfg.lead))
            throw std::runtime_error("открытая линия: задайте старт (lead — расстояние от старта до первого магнита)");
        double d0 = std::isnan(cfg.lead) ? gap / 2.0 : cfg.lead;
        plane = makePlane(m0.fr_in.p - m0.fr_in.axis * d0, m0.fr_in.axis);
        fin = open() ? makePlane(m1.fr_out.p + m1.fr_out.axis * cfg.finish, m1.fr_out.axis) : plane;
        s_in.clear(); s_out.clear();
        double s = d0;
        for (size_t j = 0; j < mags.size(); ++j) {
            if (j) s += dot(mags[j].fr_in.p - mags[j - 1].fr_out.p, mags[j - 1].fr_out.axis);
            s_in.push_back(s); mags[j].phys.lens_s = s;        // линза: τ модуляции = t − опорная дуга
            s += mags[j].phys.Leff; s_out.push_back(s);
        }
        circumference = s + dot(fin.fr_in.p - m1.fr_out.p, m1.fr_out.axis);
        pieces_stale = true;
    }
    // FINISH d: открытая линия (финиш в d м за последним магнитом) или кольцо (NaN). Живёт в cfg ⇒ переживает
    // RESET. Ставить сразу после сборки — плоскости ложатся по текущим рамкам магнитов.
    void setFinish(double d) {
        if (!std::isnan(d) && !(d >= 0.0)) throw std::runtime_error("FINISH: расстояние до финиша ≥ 0 (nan — кольцо)");
        double old = cfg.finish;
        cfg.finish = d;
        // сбой (плоскости или события на новом пути) — модель целиком прежняя: финиш, длина оборота, события
        try { placePlanes(); updateRf(); setupEvents(); }
        catch (...) { cfg.finish = old; placePlanes(); updateRf(); setupEvents(); throw; }
        pieces_stale = true;
    }
    // KMAP: кик-карта на магните j (элемент без поля: дрейф, корректор, полюс ИД после BSCALE 0); пусто — снять.
    void setKickMap(int j, std::shared_ptr<const KickMapT> k) {
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("KMAP: нет магнита");
        if (k) {
            const Element& e = mags[j].phys;
            if (e.sector || e.kick) throw std::runtime_error("KMAP: кик-карта — только на элементе без поля "
                                                             "(полюса ИД сперва BSCALE 0)");
            if (k->x.size() < 2 || k->y.size() < 2 || k->kx.size() != k->x.size() * k->y.size()
                || k->ky.size() != k->kx.size() || k->nslice < 1
                // таблицы первого порядка: обе или ни одной, того же размера (иначе body_kickmap читает за границей)
                || k->kx1.size() != k->ky1.size() || (!k->kx1.empty() && k->kx1.size() != k->kx.size()))
                throw std::runtime_error("KMAP: размеры таблиц");
            kmaps[j] = k;
        } else {
            kmaps.erase(j);
        }
        mags[j].phys.kmap = k;
        pieces_stale = true;
    }

    // Узлы в НОМИНАЛЬНОЙ геометрии (без живых рассогласований DX…DROLL и масштаба изгиба BSCALE) — для пути событий:
    // резонаторы и кикеры стоят на своих местах в зале, и их путь не зависит ни от того, сдвинуты ли сейчас соседние
    // магниты, ни от порядка команд (CAV/CAVERR после сдвига пересобирали путь по сдвинутым рамкам).
    std::vector<Node> nominalNodes() const {
        std::vector<Node> m = mags;
        for (Node& nd : m) {
            bool mis = false;
            for (double v : nd.mis) if (v != 0.0) mis = true;
            const bool bs = (nd.kind == "dipole" || nd.kind == "dq") && nd.phys.theta0 != nd.theta0_0;
            if (bs) {
                nd.phys.setBend(nd.theta0_0, nd.edge1_0, nd.edge2_0, cfg.design_mev, false, false);
                nd.sector = nd.phys.sector;
            }
            if (mis) for (double& v : nd.mis) v = 0.0;
            if (mis || bs) applyMisalign(nd);           // центр, оси и рамки — от номинального ящика (YAW — поверх)
        }
        return m;
    }

    // Резонаторы установки и импульсные кикеры на кольце — те же правила, что beam_injection.build_path
    // (старт = плоскость наблюдения, финиш = старт): события в своих промежутках в порядке хода (по номинальной
    // геометрии — nominalNodes).
    void setupEvents() {
        ev_before.assign(mags.size(), {}); ev_tail.clear(); end_share = -1.0; end_cav.clear(); has_cav = false;
        kickers.clear(); kick_end.clear();
        std::vector<CavitySpec> cav = cav_spec ? *cav_spec : (spec ? std::vector<CavitySpec>() : readCavities(ws, cfg.lattice));
        std::vector<KickerPulse> kk = kick_spec ? *kick_spec : std::vector<KickerPulse>();
        if (cav.empty() && kk.empty()) return;
        ExpPlanes ep; ep.start.c = plane.center; ep.start.n = plane.axis; ep.has_finish = open();
        if (open()) { ep.finish.c = fin.center; ep.finish.n = fin.axis; }
        Injection path = buildPath(nominalNodes(), ep, cav, Settings(), true, kk);
        if (!path.kick_skipped.empty() || !path.kick_begin.empty())
            throw std::runtime_error("кикер " + (path.kick_skipped.empty() ? std::string("?") : path.kick_skipped[0])
                                     + ": плоскость не на кольце");
        if (path.closed && !path.skipped.empty())     // у кольца путь — все промежутки: резонатор мимо — ошибка места
            throw std::runtime_error("резонатор " + path.skipped[0] + ": плоскость не на кольце");
        size_t j = 0;
        for (const Node& nd : path.ordered) {
            if (nd.cavity || nd.kicker) { if (j < mags.size()) ev_before[j].push_back(nd); else ev_tail.push_back(nd); }
            else ++j;
        }
        if (!cav.empty()) { end_share = path.end_share; end_cav = path.end_cav; has_cav = true; }
        kickers = path.kickers; kick_end = path.kick_end;
    }

    // Импульсные кикеры опыта (замена набора; пусто — убрать). Магниты и их возмущения не трогаются.
    void setKickers(std::vector<KickerPulse> k) {
        for (const KickerPulse& p : k) {
            if (p.shape < 0 || p.shape > 2) throw std::runtime_error("кикер " + p.id + ": форма 0 (half_sine), 1 (trapezoid) или 2 (wave)");
            if (p.shape == 2 && p.wave.empty()) throw std::runtime_error("кикер " + p.id + ": форма wave без сигнала");
            if (!(p.D > 0)) throw std::runtime_error("кикер " + p.id + ": длительность должна быть > 0");
            if (p.shape == 1 && (p.rise < 0 || 2.0 * p.rise > p.D)) throw std::runtime_error("кикер " + p.id + ": фронт вне [0; D/2]");
            if (p.period > 0 && !(p.period >= p.D)) throw std::runtime_error("кикер " + p.id + ": период короче импульса");
            if (!(norm(p.pl.n) > 0)) throw std::runtime_error("кикер " + p.id + ": нулевая нормаль");
            const double num[] = { p.D, p.rise, p.thx, p.thy, p.delay, p.period, p.pl.c.x, p.pl.c.y, p.pl.c.z,
                                   p.pl.n.x, p.pl.n.y, p.pl.n.z, p.amp_jit, p.time_jit };
            for (double v : num)                     // NaN/inf молча испортили бы трек (NaN у всех частиц)
                if (!std::isfinite(v)) throw std::runtime_error("кикер " + p.id + ": нечисловой параметр");
        }
        auto old = kick_spec;                        // сбой размещения — прежние кикеры и события, не «без событий»
        kick_spec = k.empty() ? nullptr : std::make_shared<const std::vector<KickerPulse>>(std::move(k));
        try { setupEvents(); } catch (...) { kick_spec = old; setupEvents(); throw; }
    }
    bool kickOn() const { return !kickers.empty(); }
    bool rfModOn() const { return cfg.rf && rfmod.on(); }
    // Абсолютные часы опыта нужны кикерам и модуляции ВЧ.
    bool clockOn() const { return kickOn() || rfModOn(); }
    void setRfMod(RfMod m) { rfmod = std::move(m); }
    // Камеры магнитов (по одной на магнит; пусто — снять). Заменяют apertures.csv; переживают RESET.
    void setApertures(std::vector<Aperture> a) {
        if (!a.empty() && a.size() != mags.size()) throw std::runtime_error("APERTURES: нужна одна камера на магнит");
        for (const Aperture& x : a)
            if (!x.valid())
                throw std::runtime_error("APERTURES: форма 0…6 (лезвия 3…6 — конечный край), полуоси эллипса/"
                                         "прямоугольника > 0");
        ap_spec = std::make_shared<const std::vector<Aperture>>(std::move(a)); ap_set = true;
        applyApertures(mags, *ap_spec);
    }
    // Численная потеря (исключение тела/стыка или нечисло): место — последний начатый магнит.
    static bool lostNumeric(Loss* L, const State& s) {
        if (L && L->where == 0) { L->where = 3; L->x = s.x; L->y = s.y; }
        return false;
    }
    // Длина «часового» оборота: на неё сдвигается t за оборот (ВЧ — C_RF, без ВЧ — периметр); T = turn0·L + t.
    // Длина оборота опорной частицы для часов, м: c·T0 = C/β0. У электрона — периметр (прежнее соглашение: часы
    // и ВЧ по умолчанию на β = 1; разница C/(2γ²)); у прочих частиц β0 < 1 существенна — C/β0.
    bool electron() const { return cfg.mass_mev == MC2_MEV && (cfg.charge == -1.0 || cfg.charge == 1.0); }
    double revLen() const { return electron() ? circumference : circumference / beta(0.0); }
    double clockLen() const { return cfg.rf ? c_rf : revLen(); }

    // Длина ВЧ-оборота из конфига: без частоты — ровно периметр (бит-в-бит прежнее поведение).
    void updateRf() {
        c_rf = (cfg.freq_hz > 0) ? cfg.harmonic * C_LIGHT / cfg.freq_hz : revLen();   // f_RF = h·β0c/C
    }

    // RF on V h φ f — параметры ВЧ на лету (контур ВЧ-частоты); живут в cfg ⇒ переживают RESET.
    void setRf(bool on, double volt_mv, double harmonic, double phase_deg, double freq_hz) {
        if (on && !(harmonic > 0)) throw std::runtime_error("RF: кратность h должна быть > 0");
        cfg.rf = on; cfg.volt_mv = volt_mv; cfg.harmonic = harmonic; cfg.phase_deg = phase_deg;
        cfg.freq_hz = freq_hz;
        updateRf();
    }
    // EDGE k — порядок граней изгибов (1 — линза elegant, 2 — + TRANSPORT 2-го порядка); живёт в cfg ⇒ переживает RESET.
    void setEdgeOrder(int k) {
        if (k < 1 || k > 2) throw std::runtime_error("EDGE: порядок граней 1 или 2");
        cfg.edge_order = k;
        for (auto& m : mags) m.phys.edge_order = k;
        pieces_stale = true;
    }
    // ENERGY E — опорная энергия кольца на ходу (подъём энергии, synchrotronsim.ramp): коэффициенты СИ изгибов,
    // нормировка удара ВЧ, β(δ) часов и кикеров берут новую E. Поля магнитов нормированы (k = QP·mat_* по
    // суррогатной жёсткости) ⇒ магниты «идеально следуют» энергии; рассогласование — возмущениями. Живёт в cfg ⇒
    // переживает RESET (сервер пересобирает на cfg.design_mev; модуль после отката к снимку — refreshRadiation).
    void setEnergy(double mev) {
        if (!(mev > 0.0)) throw std::runtime_error("ENERGY: опорный импульс p0c (МэВ) должен быть > 0");
        cfg.design_mev = mev;
        updateRf();                                  // f_RF по умолчанию = h·β0c/C (у не-электрона β0 зависит от E)
        refreshRadiation();
    }
    // PARTICLE m q — частица пучка (масса, МэВ; заряд, e); живёт в cfg ⇒ переживает RESET.
    void setParticle(double mass_mev, double charge) {
        if (!(mass_mev > 0.0) || !std::isfinite(mass_mev)) throw std::runtime_error("PARTICLE: масса > 0, МэВ");
        if (!(charge != 0.0) || !std::isfinite(charge)) throw std::runtime_error("PARTICLE: заряд ≠ 0, e");
        cfg.mass_mev = mass_mev; cfg.charge = charge;
        updateRf();                                  // f_RF по умолчанию = h·β0c/C — от массы
        for (auto& m : mags) {
            m.phys.pmass_ = mass_mev; m.phys.pcharge_ = charge;
            if (m.phys.matter_on) m.phys.checkParams();
        }
        refreshRadiation();
    }
    void refreshRadiation() {
        for (auto& m : mags) { m.phys.pmass_ = cfg.mass_mev; m.phys.pcharge_ = cfg.charge; }
        for (auto& m : mags) m.phys.setRadiation(cfg.design_mev, cfg.sr || cfg.isr, cfg.isr);
        pieces_stale = true;
    }
    // RFH n V_h φ_h — гармонический резонатор (кратность n к основной ВЧ); живёт в cfg ⇒ переживает RESET.
    void setRfIdeal(bool on, double delta) { cfg.rf_ideal = on; cfg.ideal_delta = delta; }
    void setRfHarm(double n, double volt_mv, double phase_deg) {
        if (n < 0) throw std::runtime_error("RFH: кратность n должна быть ≥ 0");
        cfg.harm_n = n; cfg.harm_volt_mv = volt_mv; cfg.harm_phase_deg = phase_deg;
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

    // Раскладка — DESCRIBE_COLS (71 число на узел) + 48 чисел плоскостей (наблюдения и конца оборота).
    std::vector<double> describeFlat() const {
        std::vector<double> out;
        out.reserve(mags.size() * 71 + 48);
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
                                 (double)e.nsl, (double)e.nsl_box, e.fse };
            out.insert(out.end(), std::begin(s), std::end(s));
        }
        fr(plane.fr_in); fr(plane.fr_out);
        fr(fin.fr_in); fr(fin.fr_out);                   // конец оборота (у кольца = плоскость)
        return out;
    }

    double beta(double d) const {
        double pc = cfg.design_mev * (1.0 + d);
        return pc / std::sqrt(pc * pc + cfg.mass_mev * cfg.mass_mev);
    }

    // RFCA: ΔE = e·V·share·sin(φ + 2πh·t/C_RF); канонические поперечные импульсы не меняются — Ring.rf_kick.
    // Tabs — абсолютное время прохода (c·t, м): при модуляции φ ← φ + w_φ(Tabs/c), V ← V·(1 + w_a(Tabs/c)).
    // scale — неточности резонатора-узла (1 + field)·n_a (CavitySpec::setErr): множитель всего толчка узла (с долей
    // RFH, сидящей в том же узле); 1 — прежняя арифметика бит в бит.
    double rfKick(double t, double d, double share = 1.0, double Tabs = 0.0, double scale = 1.0) const {
        if (cfg.rf_ideal) return cfg.ideal_delta;           // идеальный ВЧ: энергия после резонатора задана
        const double PI = 3.14159265358979323846;
        double dE;
        if (rfmod.on()) {
            double ts = Tabs / C_LIGHT;
            double ph = cfg.phase_deg + (rfmod.phase.empty() ? 0.0 : rfmod.phase(ts));
            double V = rfmod.amp.empty() ? cfg.volt_mv : cfg.volt_mv * (1.0 + rfmod.amp(ts));
            dE = (V * share) * std::sin(ph * PI / 180.0 + 2.0 * PI * cfg.harmonic * t / c_rf);
        } else {
            dE = (cfg.volt_mv * share) * std::sin(cfg.phase_deg * PI / 180.0 + 2.0 * PI * cfg.harmonic * t / c_rf);
        }
        if (cfg.harm_n > 0 && cfg.harm_volt_mv != 0.0)           // гармонический резонатор (модуляция его не трогает)
            dE += (cfg.harm_volt_mv * share) * std::sin(cfg.harm_phase_deg * PI / 180.0
                                                        + 2.0 * PI * cfg.harm_n * cfg.harmonic * t / c_rf);
        if (scale != 1.0) dE *= scale;
        double pc = cfg.design_mev * (1.0 + d);
        if (cfg.charge != -1.0 && cfg.charge != 1.0) dE *= std::fabs(cfg.charge);   // удар |q|·V
        double E = std::sqrt(pc * pc + cfg.mass_mev * cfg.mass_mev) + dE;
        return std::sqrt(E * E - cfg.mass_mev * cfg.mass_mev) / cfg.design_mev - 1.0;
    }

    // Резонатор со своими параметрами (RfSpec::kickOwn): V_c, φ_c, h_c (NaN — общие V·доля, φ, h); без RFH.
    double rfKickOwn(double t, double d, const Node& c, double Tabs = 0.0) const {
        const double PI = 3.14159265358979323846;
        double V = std::isnan(c.cav_v) ? cfg.volt_mv * c.cav_share : c.cav_v;
        double ph = std::isnan(c.cav_ph) ? cfg.phase_deg : c.cav_ph;
        double hc = std::isnan(c.cav_h) ? cfg.harmonic : c.cav_h;
        if (rfmod.on()) {
            double ts = Tabs / C_LIGHT;
            ph += rfmod.phase.empty() ? 0.0 : rfmod.phase(ts);
            V = rfmod.amp.empty() ? V : V * (1.0 + rfmod.amp(ts));
        }
        const bool own_freq = !std::isnan(c.cav_freq);
        const double w = own_freq ? 2.0 * PI * c.cav_freq / C_LIGHT : 2.0 * PI * hc / c_rf;
        double dE = V * std::sin(ph * PI / 180.0 + w * t);
        if (c.cav_scale != 1.0) dE *= c.cav_scale;                // неточности резонатора: (1 + field)·n_a
        double pc = cfg.design_mev * (1.0 + d);
        if (cfg.charge != -1.0 && cfg.charge != 1.0) dE *= std::fabs(cfg.charge);   // удар |q|·V
        double E = std::sqrt(pc * pc + cfg.mass_mev * cfg.mass_mev) + dE;
        return std::sqrt(E * E - cfg.mass_mev * cfg.mass_mev) / cfg.design_mev - 1.0;
    }
    // CAV id V φ h f — свои параметры резонатора id (NaN — общие ВЧ / частота по общей ВЧ); переживает RESET.
    void setCavity(const std::string& id, double v, double ph, double hc, double freq_hz = std::numeric_limits<double>::quiet_NaN()) {
        std::vector<CavitySpec> cav = cav_spec ? *cav_spec : (spec ? std::vector<CavitySpec>() : readCavities(ws, cfg.lattice));
        bool hit = false;
        for (auto& c : cav) if (c.id == id) { c.volt = v; c.phase = ph; c.harm = hc; c.freq = freq_hz; hit = true; }
        if (!hit) throw std::runtime_error("CAV: нет резонатора " + id);
        auto old = cav_spec;                         // сбой (свой резонатор в плоскости наблюдения) — прежние события
        cav_spec = std::make_shared<const std::vector<CavitySpec>>(std::move(cav));
        try { setupEvents(); } catch (...) { cav_spec = old; setupEvents(); throw; }
    }
    // CAVERR id dz yaw pitch field — неточности резонатора id (CavitySpec::setErr; «задать», нули — снять); живут в
    // описании резонаторов ⇒ переживают RESET и CAV. Узлы пути — заново (сбой — прежние неточности и события).
    void setCavityError(const std::string& id, double dz, double yaw, double pitch, double field) {
        std::vector<CavitySpec> cav = cav_spec ? *cav_spec : (spec ? std::vector<CavitySpec>() : readCavities(ws, cfg.lattice));
        bool hit = false;
        for (auto& c : cav) if (c.id == id) { c.setErr(dz, yaw, pitch, field); hit = true; }
        if (!hit) throw std::runtime_error("CAVERR: нет резонатора " + id);
        auto old = cav_spec;
        cav_spec = std::make_shared<const std::vector<CavitySpec>>(std::move(cav));
        try { setupEvents(); } catch (...) { cav_spec = old; setupEvents(); throw; }
    }

    static bool finite(const State& s) {
        return std::isfinite(s.x) && std::isfinite(s.px) && std::isfinite(s.y) && std::isfinite(s.py)
            && std::isfinite(s.t) && std::isfinite(s.delta);
    }

    // Резонатор внутри пролёта: отрезок до него → запаздывание τ, кик δ (t остаётся «сырым» путём) — Ring._kick_at.
    // Неточности (узел c.cav_err, CavitySpec::setErr): часы от номинального места (cavRefArc), толчок ×cav_scale,
    // поперечный удар повёрнутой оси (cavTilt); у идеального δ ← ideal_delta, удар — от изменения δ в нём.
    void cavKick(State& s, const Node& c, RfClock& k, double Tabs = 0.0) const {
        k.acc = k.acc + (s.t - k.raw) / beta(s.delta); k.raw = s.t; k.fired = true;
        double tau = k.t0 + k.acc - (cavRefArc(c) / circumference) * c_rf;
        if (c.crab()) {                              // краб-резонатор: поперечный удар + Панофский–Венцель
            const double PI = 3.14159265358979323846;
            double V = std::isnan(c.cav_v) ? 0.0 : c.cav_v;
            double ph = std::isnan(c.cav_ph) ? cfg.phase_deg : c.cav_ph;
            double hc = std::isnan(c.cav_h) ? cfg.harmonic : c.cav_h;
            if (rfmod.on()) {
                double ts = Tabs / C_LIGHT;
                ph += rfmod.phase.empty() ? 0.0 : rfmod.phase(ts);
                V = rfmod.amp.empty() ? V : V * (1.0 + rfmod.amp(ts));
            }
            crabKick(s, V, ph * PI / 180.0, hc, c_rf, cfg.design_mev, c.cav_crab, tau, cfg.mass_mev, std::fabs(cfg.charge));
            return;
        }
        double d0 = s.delta;
        if (cfg.rf_ideal) {                                         // идеальный ВЧ — и у резонаторов со своими V/φ/h
            s.delta = cfg.ideal_delta;
            if (c.cav_err) cavTilt(s, c, d0);
            return;
        }
        s.delta = c.cavOwn() ? rfKickOwn(tau, s.delta, c, Tabs) : rfKick(tau, s.delta, c.cav_share, Tabs, c.cav_scale);
        if (c.cav_err) cavTilt(s, c, d0);
    }
    // Дрейф prev → события промежутка перед mags[j] (j = n — хвост до плоскости): резонаторы (при включённом ВЧ)
    // с киками и импульсные кикеры (kc ≠ nullptr) с ударами — порядок и часы как lineTurn трекера опытов.
    // Выключенный ВЧ / трек без часов кикеров — узел не останавливает (дрейф идёт мимо, как без него).
    void passEvents(State& s, const Frame*& prev, size_t j, RfClock& k, KickClock* kc) const {
        const std::vector<Node>& es = (j < mags.size()) ? ev_before[j] : ev_tail;
        for (const Node& e : es) {
            if (e.cavity ? !cavOn() : !kc) continue;
            s = modified_drift(s, *prev, e.fr_in, false); prev = &e.fr_out;
            double T = 0.0;
            if (kc) { T = kc->advance(s); if (e.kicker) kickers[e.kick_idx].apply(s, T); }
            if (e.cavity) cavKick(s, e, k, T);
        }
    }
    bool cavOn() const { return has_cav && cfg.rf; }
    // Конец оборота у плоскости: запаздывание от часов ВЧ (или периметра) и ВЧ в плоскости — как прежде.
    void endTurn(State& s, double t0, const RfClock& k, double Tabs = 0.0) const {
        if (cavOn()) {
            s.t = k.fired ? t0 + (k.acc + (s.t - k.raw) / beta(s.delta)) - c_rf
                          : t0 + (s.t - t0) / beta(s.delta) - c_rf;
            if (end_share > 0) s.delta = rfKick(s.t, s.delta, end_share, Tabs);
            for (const Node& c : end_cav) {
                const double d0 = s.delta;
                s.delta = c.cavOwn() ? rfKickOwn(s.t, s.delta, c, Tabs)
                                     : rfKick(s.t, s.delta, c.cav_share, Tabs, c.cav_scale);
                if (c.cav_err) cavTilt(s, c, d0);
            }
        } else {
            s.t = t0 + (s.t - t0) / beta(s.delta) - clockLen();   // запаздывание от часов ВЧ
            if (cfg.rf) s.delta = rfKick(s.t, s.delta, 1.0, Tabs);
        }
    }
    // Удары кикеров в плоскости наблюдения (конец оборота, до ВЧ); T ← время начала следующего оборота.
    void kickEnd(State& s, const KickClock& kc, double* T) const {
        double Te = kc.end(s);
        for (int i : kick_end) kickers[i].apply(s, Te);
        *T = Te;
    }

    // Запись состояний в выбранных строках за оборот (BPMTBT): строка j < n_mag — выход магнита j, j = n_mag —
    // плоскость до конца оборота (как строка плоскости ELEM: кикеры плоскости уже ударили, ВЧ плоскости и сдвига
    // часов ещё нет). rows возрастают; нечисловое состояние не пишется (остаётся NaN).
    struct Rec {
        const long* rows; size_t n, i; double* out;
        void at(long j, const State& s) {
            while (i < n && rows[i] < j) ++i;
            if (i < n && rows[i] == j) {
                if (finite(s)) { double* o = out + i * 6; o[0] = s.x; o[1] = s.px; o[2] = s.y; o[3] = s.py; o[4] = s.t; o[5] = s.delta; }
                ++i;
            }
        }
    };

    // Один оборот — Ring.turn. false ⇒ частица потеряна. T ≠ nullptr при кикерах — абсолютное время начала оборота
    // (на выходе — начала следующего).
    // L ≠ nullptr — записать место потери (магнит, вход/выход/численно, координаты).
    // rec ≠ nullptr — записать состояния в строках rec->rows (BPMTBT).
    bool turn(State& st, IsrRng* rng, double* T = nullptr, Loss* L = nullptr, Rec* rec = nullptr) const {
        return turnR(st, rng, T, L, rec);
    }
    // Тот же оборот с любым регистратором строк R (метод at(j, s) после выхода магнита j и у плоскости — как Rec):
    // накопление ACCUM (AccRec), опорная частица (RefRec). Регистратор только читает состояние.
    template <class R>
    bool turnR(State& st, IsrRng* rng, double* T, Loss* L, R* rec) const {
        double t0 = st.t;
        KickClock kc; KickClock* kp = nullptr;
        if (T && clockOn()) { kc.design = cfg.design_mev; kc.mass = cfg.mass_mev; kc.start(st, *T); kp = &kc; }
        State s = st;
        const long n = (long)mags.size();
        if (cavOn() || kp) {
            RfClock k; k.start(t0);
            try {
                const Frame* prev = &plane.fr_out;
                for (long j = 0; j < n; ++j) {
                    if (L) L->elem = j;
                    passEvents(s, prev, (size_t)j, k, kp);
                    s = modified_drift(s, *prev, mags[j].fr_in, mags[j].same_plane_as_prev);
                    checkAperture(mags[j], s, 1, L, j);
                    s = mags[j].body(s, rng); prev = &mags[j].fr_out;
                    checkAperture(mags[j], s, 2, L, j);
                    if (rec) rec->at(j, s);
                }
                if (L) L->elem = n;
                passEvents(s, prev, mags.size(), k, kp);
                s = modified_drift(s, *prev, fin.fr_in, false);
                if (kp) kickEnd(s, kc, T);
                if (rec) rec->at(n, s);
                endTurn(s, t0, k, kp ? *T : 0.0);
                if (!finite(s)) return lostNumeric(L, s);
                st = s;
                return true;
            } catch (const ParticleLost&) {
                return lostNumeric(L, s);
            }
        }
        try {
            if (L) L->elem = 0;
            s = modified_drift(st, plane.fr_out, mags[0].fr_in, mags[0].same_plane_as_prev);
            checkAperture(mags[0], s, 1, L, 0);
            s = mags[0].body(s, rng);
            checkAperture(mags[0], s, 2, L, 0);
            if (rec) rec->at(0, s);
            for (long j = 1; j < n; ++j) {
                if (L) L->elem = j;
                s = modified_drift(s, mags[j - 1].fr_out, mags[j].fr_in, mags[j].same_plane_as_prev);
                checkAperture(mags[j], s, 1, L, j);
                s = mags[j].body(s, rng);
                checkAperture(mags[j], s, 2, L, j);
                if (rec) rec->at(j, s);
            }
            if (L) L->elem = n;
            s = modified_drift(s, mags.back().fr_out, fin.fr_in, false);
            if (rec) rec->at(n, s);
            s.t = t0 + (s.t - t0) / beta(s.delta) - clockLen();   // запаздывание от часов ВЧ
            if (cfg.rf) s.delta = rfKick(s.t, s.delta);
            if (!finite(s)) return lostNumeric(L, s);
            st = s;
            return true;
        } catch (const ParticleLost&) {
            return lostNumeric(L, s);
        }
    }

    // ОСТАТОК оборота с выхода элемента k (строка k track_elements) до плоскости + конец оборота как в turn():
    // ВЧ в конце пролёта, резонаторы только ПОСЛЕ k. st — в рамке выхода mags[k]; st.t — сырой путь, как его
    // пишет track_elements; t0 — время начала этого оборота (у частицы, стартовавшей с плоскости, — её t).
    // Нужен локальному импульсному аксептансу: частица «рождается» в точке k со скачком δ и дальше обходит
    // кольцо как обычно. false ⇒ потеряна.
    // T ≠ nullptr при кикерах — абсолютное время начала ЭТОГО оборота (на выходе — следующего); кикеры до k в этом
    // обороте не бьют (частица «рождается» в k).
    bool turnFrom(State& st, size_t k, double t0, IsrRng* rng, double* T = nullptr, Loss* L = nullptr) const {
        if (k >= mags.size()) return false;
        State s = st;
        try {
            const Frame* prev = &mags[k].fr_out;
            KickClock kk; KickClock* kp = nullptr;
            if (T && clockOn()) {                                 // путь до k часы кикеров считают пройденным
                kk.design = cfg.design_mev; kk.mass = cfg.mass_mev; kk.T0 = *T; kk.acc = (s.t - t0) / beta(s.delta); kk.raw = s.t; kp = &kk;
            }
            if (cavOn() || kp) {
                RfClock kc; kc.start(t0);
                kc.acc = (s.t - t0) / beta(s.delta); kc.raw = s.t;     // путь до k часы ВЧ считают пройденным
                kc.fired = true;                                       // конец оборота — по накопленным часам
                for (size_t j = k + 1; j < mags.size(); ++j) {
                    if (L) L->elem = (long)j;
                    passEvents(s, prev, j, kc, kp);
                    s = modified_drift(s, *prev, mags[j].fr_in, mags[j].same_plane_as_prev);
                    checkAperture(mags[j], s, 1, L, (long)j);
                    s = mags[j].body(s, rng); prev = &mags[j].fr_out;
                    checkAperture(mags[j], s, 2, L, (long)j);
                }
                if (L) L->elem = (long)mags.size();
                passEvents(s, prev, mags.size(), kc, kp);
                s = modified_drift(s, *prev, fin.fr_in, false);
                if (kp) kickEnd(s, kk, T);
                endTurn(s, t0, kc, kp ? *T : 0.0);
            } else {
                for (size_t j = k + 1; j < mags.size(); ++j) {
                    if (L) L->elem = (long)j;
                    s = modified_drift(s, *prev, mags[j].fr_in, mags[j].same_plane_as_prev);
                    checkAperture(mags[j], s, 1, L, (long)j);
                    s = mags[j].body(s, rng); prev = &mags[j].fr_out;
                    checkAperture(mags[j], s, 2, L, (long)j);
                }
                if (L) L->elem = (long)mags.size();
                s = modified_drift(s, *prev, fin.fr_in, false);
                s.t = t0 + (s.t - t0) / beta(s.delta) - clockLen();
                if (cfg.rf) s.delta = rfKick(s.t, s.delta);
            }
            if (!finite(s)) return lostNumeric(L, s);
            st = s;
            return true;
        } catch (const ParticleLost&) {
            return lostNumeric(L, s);
        }
    }

    uint64_t particleSeed(size_t p) const {        // splitmix64 от (seed, номер запроса, номер частицы) — isrSeed
        return isrSeed(cfg.seed, requests, p);
    }

    // ---- пакетные запросы ------------------------------------------------------------------------
    // turn0 — номер первого оборота от начала отсчёта часов кикеров (T = turn0·clockLen() + t); без кикеров не влияет.
    std::vector<double> track(const std::vector<State>& in, int turns, long turn0 = 0) {
        if (turns < 0) throw std::runtime_error("TRACK: turns < 0");
        ++requests;
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        std::vector<double> out(in.size() * 6, NaN);
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
        for (long p = 0; p < (long)in.size(); ++p) {
            IsrRng rng(particleSeed(p)); IsrRng* r = cfg.isr ? &rng : nullptr;
            State s = in[p]; bool ok = true;
            double T = (double)turn0 * clockLen() + s.t; double* Tp = clockOn() ? &T : nullptr;
            for (int k = 0; k < turns && ok; ++k) ok = turn(s, r, Tp);
            if (ok) { double* o = &out[p * 6]; o[0] = s.x; o[1] = s.px; o[2] = s.y; o[3] = s.py; o[4] = s.t; o[5] = s.delta; }
        }
        return out;
    }

    std::vector<double> tbt(const std::vector<State>& in, int turns, double limit, long turn0 = 0) {
        if (turns < 0) throw std::runtime_error("TBT: turns < 0");   // иначе строка (turns+1)·6 ≤ 0 — запись за границу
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
            double T = (double)turn0 * clockLen() + s.t; double* Tp = clockOn() ? &T : nullptr;
            for (int k = 0; k < turns; ++k) {
                if (!turn(s, r, Tp)) break;
                if (limit > 0 && (std::fabs(s.x) > limit || std::fabs(s.y) > limit)) break;
                put(k + 1, s);
            }
        }
        return out;
    }

    // Пооборотный трек со стартом с ВЫХОДА элемента k: строка 0 — начальное состояние (рамка выхода k), строка 1 —
    // плоскость после остатка оборота (turnFrom), далее — полные обороты. Как tbt: NaN после потери/выхода за limit.
    std::vector<double> tbtFrom(const std::vector<State>& in, size_t k, double t0, int turns, double limit,
                                long turn0 = 0) {
        if (turns < 0) throw std::runtime_error("TBT_FROM: turns < 0");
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
            double T = (double)turn0 * clockLen() + t0; double* Tp = clockOn() ? &T : nullptr;
            if (!turnFrom(s, k, t0, r, Tp)) continue;
            if (limit > 0 && (std::fabs(s.x) > limit || std::fabs(s.y) > limit)) continue;
            put(1, s);
            for (int i = 0; i < turns; ++i) {
                if (!turn(s, r, Tp)) break;
                if (limit > 0 && (std::fabs(s.x) > limit || std::fabs(s.y) > limit)) break;
                put(i + 2, s);
            }
        }
        return out;
    }

    // Трек с учётом потерь: на частицу 11 чисел — финал (6; NaN у потерянных), оборот потери (turn0 + номер; −1 —
    // жива), магнит (n_mag — плоскость; −1), где (Loss::where), x, y в момент потери. limit > 0 — порог у плоскости.
    std::vector<double> trackLoss(const std::vector<State>& in, int turns, double limit, long turn0 = 0) {
        if (turns < 0) throw std::runtime_error("LOSS: turns < 0");   // иначе живые помечены потерянными
        ++requests;
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        const size_t W = 11;
        std::vector<double> out(in.size() * W, NaN);
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
        for (long p = 0; p < (long)in.size(); ++p) {
            IsrRng rng(particleSeed(p)); IsrRng* r = cfg.isr ? &rng : nullptr;
            State s = in[p]; Loss L;
            double T = (double)turn0 * clockLen() + s.t; double* Tp = clockOn() ? &T : nullptr;
            int k = 0;
            for (; k < turns; ++k) {
                if (!turn(s, r, Tp, &L)) break;
                if (limit > 0 && (std::fabs(s.x) > limit || std::fabs(s.y) > limit)) {
                    L.elem = (long)mags.size(); L.where = 4; L.x = s.x; L.y = s.y; break;
                }
            }
            double* o = &out[p * W];
            if (k == turns) {
                o[0] = s.x; o[1] = s.px; o[2] = s.y; o[3] = s.py; o[4] = s.t; o[5] = s.delta;
                o[6] = -1.0; o[7] = -1.0; o[8] = 0.0;
            } else {
                o[6] = (double)(turn0 + k); o[7] = (double)L.elem; o[8] = (double)L.where; o[9] = L.x; o[10] = L.y;
            }
        }
        return out;
    }

    // Пооборотные состояния в строках rows (возрастают; j < n_mag — выход магнита j, n_mag — плоскость, как
    // строки elements) за turns оборотов: n·turns·|rows|·6, NaN после потери (в обороте потери строки до места
    // потери записаны). Оборот — turn() (ВЧ, часы, кикеры, ISR), так что оборот 0 ≡ elements, а оборот k ≡
    // elements от состояния после k оборотов TRACK. Это показания BPM по оборотам (turn-by-turn).
    std::vector<double> bpmTbt(const std::vector<State>& in, int turns, const std::vector<long>& rows, long turn0 = 0) {
        ++requests;
        for (size_t i = 0; i < rows.size(); ++i) {
            if (rows[i] < 0 || rows[i] > (long)mags.size()) throw std::runtime_error("BPMTBT: строка вне кольца");
            if (i && rows[i] <= rows[i - 1]) throw std::runtime_error("BPMTBT: строки должны возрастать");
        }
        if (turns < 0) throw std::runtime_error("BPMTBT: turns < 0");
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        const size_t nr = rows.size(), W = (size_t)turns * nr * 6;
        std::vector<double> out(in.size() * W, NaN);
        #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
        for (long p = 0; p < (long)in.size(); ++p) {
            IsrRng rng(particleSeed(p)); IsrRng* r = cfg.isr ? &rng : nullptr;
            State s = in[p];
            double T = (double)turn0 * clockLen() + s.t; double* Tp = clockOn() ? &T : nullptr;
            for (int k = 0; k < turns; ++k) {
                Rec rec{ rows.data(), nr, 0, &out[p * W + (size_t)k * nr * 6] };
                if (!turn(s, r, Tp, nullptr, &rec)) break;
            }
        }
        return out;
    }

    // Пооборотные МОМЕНТЫ пучка в строках rows (как bpmTbt, но свёртка в ядре — через границу не идут частицы):
    // на оборот и строку — 28 чисел: число живых частиц, среднее (x, px, y, py, t, δ), центральные вторые моменты
    // (верхний треугольник 6×6 по строкам: xx, x·px, …, δδ; делитель — число частиц). Обороты — внешний цикл,
    // частицы — параллельно (у каждой своё состояние, генератор ISR и часы, как в bpmTbt); свёртка блоками по CH
    // частиц: внутри блока — Уэлфорд по порядку частиц, блоки — слиянием Чана по порядку. Порядок суммирования
    // фиксирован ⇒ результат не зависит от числа потоков; центрирование — без потери точности на орбите ≫ σ.
    std::vector<double> bpmMoments(const std::vector<State>& in, int turns, const std::vector<long>& rows,
                                   long turn0 = 0) {
        ++requests;
        for (size_t i = 0; i < rows.size(); ++i) {
            if (rows[i] < 0 || rows[i] > (long)mags.size()) throw std::runtime_error("BPMMOM: строка вне кольца");
            if (i && rows[i] <= rows[i - 1]) throw std::runtime_error("BPMMOM: строки должны возрастать");
        }
        if (turns < 0) throw std::runtime_error("BPMMOM: turns < 0");
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        const size_t n = in.size(), nr = rows.size(), W = 28, CH = 4096;
        std::vector<double> out((size_t)turns * nr * W, 0.0);
        std::vector<State> st(in);
        std::vector<IsrRng> rng; rng.reserve(n);
        for (size_t p = 0; p < n; ++p) rng.emplace_back(particleSeed((long)p));
        std::vector<double> T(n);
        for (size_t p = 0; p < n; ++p) T[p] = (double)turn0 * clockLen() + st[p].t;
        std::vector<char> alive(n, 1);
        std::vector<double> buf(std::min(n, CH) * nr * 6);
        for (int k = 0; k < turns; ++k) {
            for (size_t c0 = 0; c0 < n; c0 += CH) {
                const size_t c1 = std::min(n, c0 + CH), m = c1 - c0;
                std::fill(buf.begin(), buf.begin() + m * nr * 6, NaN);
                #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
                for (long p = (long)c0; p < (long)c1; ++p) {
                    if (!alive[p]) continue;
                    IsrRng* r = cfg.isr ? &rng[p] : nullptr;
                    double* Tp = clockOn() ? &T[p] : nullptr;
                    Rec rec{ rows.data(), nr, 0, &buf[((size_t)p - c0) * nr * 6] };
                    if (!turn(st[p], r, Tp, nullptr, &rec)) alive[p] = 0;
                }
                #pragma omp parallel for schedule(static) num_threads(nthreads())
                for (long i = 0; i < (long)nr; ++i) {
                    double cnt = 0.0, mu[6] = {0, 0, 0, 0, 0, 0}, M[21] = {0};
                    for (size_t q = 0; q < m; ++q) {            // блок: Уэлфорд по порядку частиц
                        const double* x = &buf[(q * nr + (size_t)i) * 6];
                        bool ok = true;
                        for (int a = 0; a < 6; ++a) ok = ok && std::isfinite(x[a]);
                        if (!ok) continue;
                        cnt += 1.0;
                        double d[6];
                        for (int a = 0; a < 6; ++a) { d[a] = x[a] - mu[a]; mu[a] += d[a] / cnt; }
                        for (int a = 0, u = 0; a < 6; ++a)
                            for (int b = a; b < 6; ++b, ++u) M[u] += d[a] * (x[b] - mu[b]);
                    }
                    if (cnt == 0.0) continue;
                    double* o = &out[((size_t)k * nr + (size_t)i) * W];
                    const double n0 = o[0], nn = n0 + cnt;           // слияние с накопленным (Чан)
                    double dl[6];
                    for (int a = 0; a < 6; ++a) dl[a] = mu[a] - o[1 + a];
                    for (int a = 0, u = 0; a < 6; ++a)
                        for (int b = a; b < 6; ++b, ++u) o[7 + u] += M[u] + dl[a] * dl[b] * n0 * cnt / nn;
                    for (int a = 0; a < 6; ++a) o[1 + a] += dl[a] * cnt / nn;
                    o[0] = nn;
                }
            }
        }
        for (size_t c = 0; c < (size_t)turns * nr; ++c) {        // суммы квадратов отклонений → моменты
            double* o = &out[c * W];
            if (o[0] > 0.0) { for (int u = 0; u < 21; ++u) o[7 + u] /= o[0]; }
            else { for (int a = 1; a < (int)W; ++a) o[a] = NaN; }
        }
        return out;
    }

    // ---- расписание параметров по оборотам серии (ACCUM; см. шапку «РАСПИСАНИЕ») --------------------------
    // Исполнитель на серию. Конструктор проверяет строки и запоминает исходное состояние целей (до первой правки —
    // при ошибке кольцо не тронуто); apply(k) — в начале оборота k (последовательная часть, между параллельными):
    // цель, у которой значение какой-либо её строки сменилось, возвращается к исходному состоянию и получает
    // команды строк по порядку — ровно как команды между сериями (dk/dkv/dsk/dk2/dk3 прибавляют, нулевое
    // приращение — без команды; kick/vkick задают). finish() — свои V/φ резонаторов в описание (setCavity).
    struct SchedRun {
        struct ElT { long j; bool add; Element base; std::vector<size_t> rows; };
        struct CavT { std::string id; Node* nd; std::vector<size_t> rows; };
        RingModel& R; const Schedule& S;
        std::vector<ElT> el; std::vector<CavT> cav; std::vector<size_t> rf;
        bool applied = false;
        SchedRun(RingModel& R_, const Schedule& S_) : R(R_), S(S_) {
            const long nm = (long)R.mags.size();
            for (size_t i = 0; i < S.rows.size(); ++i) {
                const SchedRow& r = S.rows[i];
                if (r.len < 1 || r.off + r.len > S.v.size()) throw std::runtime_error("расписание: длина строки");
                if (r.code <= SC_DROLL) {                          // элементы
                    if (r.j < 0 || r.j >= nm) throw std::runtime_error(std::string("расписание: ") + SCHED_NAMES[r.code]
                                                                       + " — нет магнита " + std::to_string(r.j));
                    ElT* t = nullptr;
                    for (auto& e : el) if (e.j == r.j) t = &e;
                    if (!t) { el.push_back({ r.j, false, Element(), {} }); t = &el.back(); }
                    t->rows.push_back(i);
                    if (r.code <= SC_DK3) t->add = true;
                } else if (r.code <= SC_RF_FREQ) {                 // общий ВЧ
                    if (!R.cfg.rf) throw std::runtime_error("расписание ВЧ: кольцо без ВЧ");
                    rf.push_back(i);
                } else {                                            // резонатор id: узел пути
                    if (!R.cfg.rf) throw std::runtime_error("расписание резонатора: кольцо без ВЧ");
                    CavT* t = nullptr;
                    for (auto& c : cav) if (c.id == r.id) t = &c;
                    if (!t) {
                        Node* nd = nullptr;
                        const std::string dev = "RF_CAVITY_" + r.id;
                        for (auto& es : R.ev_before) for (auto& e : es) if (e.cavity && e.dev == dev) nd = &e;
                        for (auto& e : R.ev_tail) if (e.cavity && e.dev == dev) nd = &e;
                        for (auto& e : R.end_cav) if (e.cavity && e.dev == dev) nd = &e;
                        if (!nd) throw std::runtime_error("расписание: нет резонатора " + r.id + " на пути");
                        cav.push_back({ r.id, nd, {} }); t = &cav.back();
                    }
                    t->rows.push_back(i);
                }
            }
            for (auto& t : el) if (t.add) t.base = R.mags[t.j].phys;   // исходное состояние аддитивных целей
        }
        static bool same(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }
        bool changed(const std::vector<size_t>& rows, long k) const {
            if (k == 0) return true;
            for (size_t i : rows) {
                const SchedRow& r = S.rows[i];
                if (!same(S.v[S.col(r, k)], S.v[S.col(r, k - 1)])) return true;
            }
            return false;
        }
        // Меняет ли apply(k) что-нибудь — ровно те же условия, что в apply (иначе apply(k) пуст). Границы сегментов
        // серии без барьеров (trackAccum).
        bool anyChange(long k) const {
            for (const auto& t : el) if (changed(t.rows, k)) return true;
            if (!rf.empty() && changed(rf, k)) return true;
            for (const auto& t : cav) if (changed(t.rows, k)) return true;
            return false;
        }
        void apply(long k) {
            applied = true;
            for (auto& t : el) {
                if (!changed(t.rows, k)) continue;
                if (t.add) R.mags[t.j].phys = t.base;
                for (size_t i : t.rows) {
                    const SchedRow& r = S.rows[i];
                    const double v = S.v[S.col(r, k)];
                    switch (r.code) {
                        case SC_DK:  if (v != 0.0) R.dk(r.j, v); break;
                        case SC_DKV: if (v != 0.0) R.dkv(r.j, v); break;
                        case SC_DSK: if (v != 0.0) R.dsk(r.j, v); break;
                        case SC_DK2: if (v != 0.0) R.dk2(r.j, v); break;
                        case SC_DK3: if (v != 0.0) R.dk3(r.j, v); break;
                        case SC_KICK: R.kick(r.j, v); break;
                        case SC_VKICK: R.vkick(r.j, v); break;
                        case SC_FSE: R.fse(r.j, v); break;
                        case SC_BSCALE: R.bscale(r.j, v); break;
                        default: R.misalign(r.j, r.code - SC_DX, v); break;     // DX…DROLL: компонента 0…5
                    }
                }
            }
            if (!rf.empty() && changed(rf, k))
                for (size_t i : rf) {
                    const SchedRow& r = S.rows[i];
                    if (r.code == SC_RF_VOLT) R.cfg.volt_mv = S.v[S.col(r, k)];
                    else if (r.code == SC_RF_PHASE) R.cfg.phase_deg = S.v[S.col(r, k)];
                    else { R.cfg.freq_hz = S.v[S.col(r, k)]; R.updateRf(); }
                }
            for (auto& t : cav) {
                if (!changed(t.rows, k)) continue;
                for (size_t i : t.rows) {
                    const SchedRow& r = S.rows[i];
                    if (r.code == SC_CAV_VOLT) t.nd->cav_v = S.v[S.col(r, k)];
                    else if (r.code == SC_CAV_PHASE) t.nd->cav_ph = S.v[S.col(r, k)];
                    else t.nd->cav_freq = S.v[S.col(r, k)];
                }
            }
        }
        void finish() {                                     // узлы пути пересобираются — указатели больше не нужны
            if (!applied) return;
            std::vector<std::array<double, 4>> vals;
            for (auto& t : cav) vals.push_back({ t.nd->cav_v, t.nd->cav_ph, t.nd->cav_h, t.nd->cav_freq });
            for (size_t i = 0; i < cav.size(); ++i)
                R.setCavity(cav[i].id, vals[i][0], vals[i][1], vals[i][2], vals[i][3]);
            cav.clear();
        }
    };

    // Регистратор строк серии ACCUM: строка j → номер строки накопления ai[j] / TbT ti[j] (−1 — нет); у блока частиц
    // свои суммы acc (W на строку) и TbT-суммы tb (3 на строку). Нечисловое состояние (частица теряется) не пишется.
    struct AccRec {
        const int* ai; const int* ti; const double* ref; const double* rot;
        double* acc; double* tb; size_t W; bool on;
        void at(long j, const State& s) {
            const int a = on ? ai[j] : -1, b = ti[j];
            if ((a < 0 && b < 0) || !finite(s)) return;
            double x = s.x, y = s.y;
            if (rot) { const double c = rot[2 * j], sn = rot[2 * j + 1]; const double xr = c * x - sn * y; y = sn * x + c * y; x = xr; }
            const double dx = x - ref[2 * j], dy = y - ref[2 * j + 1];
            if (a >= 0) {
                double* o = acc + (size_t)a * W;
                o[0] += 1.0; o[1] += dx; o[2] += dy;
                if (W > 3) { o[3] += dx * dx; o[4] += dy * dy; if (W > 5) o[5] += dx * dy; }
            }
            if (b >= 0) { double* o = tb + (size_t)b * 3; o[0] += 1.0; o[1] += dx; o[2] += dy; }
        }
    };
    // Опорная частица: x, y (в опорной рамке при rot) на каждой строке кольца; не дошла — 0.
    struct RefRec {
        double* ref; const double* rot;
        void at(long j, const State& s) {
            if (!finite(s)) return;
            double x = s.x, y = s.y;
            if (rot) { const double c = rot[2 * j], sn = rot[2 * j + 1]; const double xr = c * x - sn * y; y = sn * x + c * y; x = xr; }
            ref[2 * j] = x; ref[2 * j + 1] = y;
        }
    };

    // Итог серии ACCUM: потери (n·11, как trackLoss), суммы строк (|rows|·W), опорная точка строк кольца
    // ((n_mag+1)·2), TbT (turns·|tbt|·3: N, Σdx, Σdy). flat() — ответ команды ACCUM (в этом порядке).
    struct AccumOut {
        std::vector<double> loss, sums, ref, tbt; size_t W = 3;
        std::vector<double> flat() const {
            std::vector<double> o;
            o.reserve(loss.size() + sums.size() + ref.size() + tbt.size());
            o.insert(o.end(), loss.begin(), loss.end()); o.insert(o.end(), sums.begin(), sums.end());
            o.insert(o.end(), ref.begin(), ref.end()); o.insert(o.end(), tbt.begin(), tbt.end());
            return o;
        }
    };

    // Серия с накоплением (шапка «НАКОПЛЕНИЕ»). rows/tbt_rows возрастают (0…n_mag); what 1/2/3; every ≥ 1; ref_mode 0
    // (ноль) | 1 (центр пучка первым оборотом) | 2 (ref_in, (n_mag+1)·2); rot — пусто или (n_mag+1)·2 (cos, sin).
    AccumOut trackAccum(const std::vector<State>& in, int turns, const std::vector<long>& rows,
                        const std::vector<long>& tbt_rows, int what, long every, double limit, long turn0,
                        int ref_mode, const std::vector<double>& ref_in, const std::vector<double>& rot,
                        const Schedule& S) {
        const size_t n = in.size(), NR = mags.size() + 1, nr = rows.size(), nt = tbt_rows.size();
        if (turns < 0) throw std::runtime_error("ACCUM: turns < 0");
        if (what < 1 || what > 3) throw std::runtime_error("ACCUM: what 1 (среднее), 2 (+ σ) или 3 (+ xy)");
        if (every < 1) throw std::runtime_error("ACCUM: every ≥ 1");
        if (ref_mode < 0 || ref_mode > 2) throw std::runtime_error("ACCUM: опорная точка 0 (ноль), 1 (центр пучка), 2 (своя)");
        std::vector<int> ai(NR, -1), ti(NR, -1);
        auto index = [&](const std::vector<long>& rs, std::vector<int>& idx, const char* what_) {
            for (size_t i = 0; i < rs.size(); ++i) {
                if (rs[i] < 0 || rs[i] >= (long)NR) throw std::runtime_error(std::string("ACCUM: ") + what_ + " вне кольца");
                if (i && rs[i] <= rs[i - 1]) throw std::runtime_error(std::string("ACCUM: ") + what_ + " должны возрастать");
                idx[(size_t)rs[i]] = (int)i;
            }
        };
        index(rows, ai, "строки"); index(tbt_rows, ti, "строки TbT");
        if (ref_mode == 2 && ref_in.size() != NR * 2) throw std::runtime_error("ACCUM: опорная точка — (n_mag+1)·2 чисел");
        if (!rot.empty() && rot.size() != NR * 2) throw std::runtime_error("ACCUM: поворот строк — (n_mag+1)·2 чисел");
        for (double v : ref_in) if (!std::isfinite(v)) throw std::runtime_error("ACCUM: опорная точка — не число");
        for (double v : rot) if (!std::isfinite(v)) throw std::runtime_error("ACCUM: поворот строк — не число");
        SchedRun run(*this, S);                                  // проверка расписания — до первой правки кольца
        ++requests;
        const double NaN = std::numeric_limits<double>::quiet_NaN();
        const size_t W = what == 1 ? 3 : what == 2 ? 5 : 6;
        AccumOut o; o.W = W;
        o.loss.assign(n * 11, NaN); o.sums.assign(nr * W, 0.0); o.tbt.assign((size_t)turns * nt * 3, 0.0);
        o.ref = (ref_mode == 2) ? ref_in : std::vector<double>(NR * 2, 0.0);
        const double* rp = rot.empty() ? nullptr : rot.data();
        // блоки частиц: число — от n и строк (не от потоков); у блока свои суммы (строка кэша — своя)
        const size_t per = nr * 6 + nt * 3 + 1;
        size_t NB = std::min<size_t>(n, std::min<size_t>(256, std::max<size_t>(16, ((size_t)1 << 22) / per)));
        if (NB == 0) NB = 1;
        const size_t BW = (nr * W + 7) / 8 * 8, TW = (nt * 3 + 7) / 8 * 8;
        std::vector<size_t> lo(NB + 1);
        for (size_t b = 0; b <= NB; ++b) lo[b] = b * n / NB;
        std::vector<double> acc(NB * BW, 0.0), tb(NB * TW, 0.0);
        std::vector<State> st(in);
        std::vector<IsrRng> rng; rng.reserve(n);
        for (size_t p = 0; p < n; ++p) rng.emplace_back(particleSeed((long)p));
        std::vector<double> T(n);
        for (size_t p = 0; p < n; ++p) T[p] = (double)turn0 * clockLen() + st[p].t;
        std::vector<char> alive(n, 1);
        std::vector<Loss> L(n);
        std::vector<long> lost_at(n, -1);
        if (turns > 0 && !S.empty()) run.apply(0);
        if (ref_mode == 1) {                                     // центр пучка (по порядку частиц) — один оборот без ISR
            State c = { 0, 0, 0, 0, 0, 0 }; double m = 0.0;
            for (const State& s : in)
                if (finite(s)) { m += 1.0; c.x += s.x; c.px += s.px; c.y += s.y; c.py += s.py; c.t += s.t; c.delta += s.delta; }
            if (m > 0.0) {
                c.x /= m; c.px /= m; c.y /= m; c.py /= m; c.t /= m; c.delta /= m;
                double Tc = (double)turn0 * clockLen() + c.t;
                RefRec rr{ o.ref.data(), rp };
                turnR(c, nullptr, clockOn() ? &Tc : nullptr, nullptr, &rr);
            }
        }
        // СЕГМЕНТЫ БЕЗ БАРЬЕРОВ (2026-12-05): обороты, между которыми расписание кольцо не меняет (apply(k) пуст —
        // SchedRun::anyChange), идут одним параллельным участком — блок частиц проходит все обороты сегмента подряд, без
        // ожидания остальных блоков в конце каждого оборота (раньше — барьер на каждом обороте: простой потоков на
        // самом медленном блоке и перенос сумм блока между ядрами). Порядок сложений тот же: у блока — обороты по
        // порядку, внутри — частицы по порядку; TbT блока пишется в свой буфер оборота и сводится по блокам по порядку
        // после сегмента; правка кольца — в начале сегмента, когда все блоки на одном обороте ⇒ бит в бит. Буфер TbT
        // сегмента ≤ 2²¹ чисел (16 МБ) — длиннее сегмент режется. Место потери — в локальной копии Loss частицы (раньше
        // L[p] писался на каждом элементе прямо в общий вектор — соседние частицы делили строку кэша).
        const size_t TSEG = nt > 0 ? std::max<size_t>(1, ((size_t)1 << 21) / (NB * TW)) : (size_t)std::max(turns, 1);
        if (nt > 0) tb.assign(std::min<size_t>(TSEG, (size_t)std::max(turns, 1)) * NB * TW, 0.0);
        for (int k0 = 0; k0 < turns;) {
            if (k0 > 0 && !S.empty()) run.apply(k0);
            int k1 = k0 + 1;
            while (k1 < turns && (size_t)(k1 - k0) < TSEG && (S.empty() || !run.anyChange(k1))) ++k1;
            #pragma omp parallel for schedule(dynamic) num_threads(nthreads())
            for (long b = 0; b < (long)NB; ++b) {
                for (int k = k0; k < k1; ++k) {
                    long ph = (turn0 + k) % every; if (ph < 0) ph += every;
                    const bool on = (ph == 0) && nr > 0;
                    double* tbk = nt > 0 ? &tb[((size_t)(k - k0) * NB + (size_t)b) * TW] : nullptr;
                    AccRec rec{ ai.data(), ti.data(), o.ref.data(), rp, &acc[(size_t)b * BW], tbk, W, on };
                    for (size_t p = lo[b]; p < lo[b + 1]; ++p) {
                        if (!alive[p]) continue;
                        IsrRng* r = cfg.isr ? &rng[p] : nullptr;
                        double* Tp = clockOn() ? &T[p] : nullptr;
                        State& s = st[p];
                        Loss Lp = L[p];
                        const bool ok = turnR(s, r, Tp, &Lp, &rec);
                        L[p] = Lp;
                        if (!ok) { alive[p] = 0; lost_at[p] = k; continue; }
                        if (limit > 0 && (std::fabs(s.x) > limit || std::fabs(s.y) > limit)) {
                            L[p].elem = (long)mags.size(); L[p].where = 4; L[p].x = s.x; L[p].y = s.y;
                            alive[p] = 0; lost_at[p] = k;
                        }
                    }
                }
            }
            if (nt > 0) {                                        // TbT оборотов сегмента: блоки по порядку
                const long m3 = (long)(k1 - k0) * (long)(nt * 3);
                #pragma omp parallel for schedule(static) num_threads(nthreads())
                for (long q = 0; q < m3; ++q) {
                    const size_t kk = (size_t)q / (nt * 3), i = (size_t)q % (nt * 3);
                    double* to = &o.tbt[(size_t)(k0 + (int)kk) * nt * 3];
                    for (size_t b = 0; b < NB; ++b) { double& x = tb[(kk * NB + b) * TW + i]; to[i] += x; x = 0.0; }
                }
            }
            k0 = k1;
        }
        run.finish();
        #pragma omp parallel for schedule(static) num_threads(nthreads())
        for (long i = 0; i < (long)(nr * W); ++i)                // суммы строк: блоки по порядку
            for (size_t b = 0; b < NB; ++b) o.sums[(size_t)i] += acc[b * BW + (size_t)i];
        for (size_t p = 0; p < n; ++p) {
            double* q = &o.loss[p * 11];
            if (alive[p]) {
                const State& s = st[p];
                q[0] = s.x; q[1] = s.px; q[2] = s.y; q[3] = s.py; q[4] = s.t; q[5] = s.delta;
                q[6] = -1.0; q[7] = -1.0; q[8] = 0.0;
            } else {
                q[6] = (double)(turn0 + lost_at[p]); q[7] = (double)L[p].elem; q[8] = (double)L[p].where;
                q[9] = L[p].x; q[10] = L[p].y;
            }
        }
        return o;
    }

    std::vector<double> elements(const std::vector<State>& in, long turn0 = 0) {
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
            if (cavOn() || clockOn()) {               // события внутри: кики по пути (конец оборота — turn)
                try {
                    RfClock k; k.start(in[p].t);
                    KickClock kc; KickClock* kp = nullptr; double T = 0.0;
                    if (clockOn()) { kc.design = cfg.design_mev; kc.mass = cfg.mass_mev; kc.start(in[p], (double)turn0 * clockLen() + in[p].t); kp = &kc; }
                    State s = in[p]; const Frame* prev = &plane.fr_out; bool ok = true;
                    for (size_t j = 0; j < n && ok; ++j) {
                        passEvents(s, prev, j, k, kp);
                        s = modified_drift(s, *prev, mags[j].fr_in, mags[j].same_plane_as_prev);
                        checkAperture(mags[j], s, 1, nullptr, (long)j);
                        s = mags[j].body(s); prev = &mags[j].fr_out;
                        checkAperture(mags[j], s, 2, nullptr, (long)j);
                        ok = finite(s);
                        if (ok) put(j, s);
                    }
                    if (ok) {
                        passEvents(s, prev, n, k, kp);
                        State e = modified_drift(s, *prev, fin.fr_in, false);
                        if (kp) kickEnd(e, kc, &T);                // кикер в плоскости — в строке плоскости
                        if (finite(e)) put(n, e);
                    }
                } catch (const ParticleLost&) {}
                continue;
            }
            try {                                     // Ring.track_elements: выход каждого магнита, затем плоскость
                State s = modified_drift(in[p], plane.fr_out, mags[0].fr_in, mags[0].same_plane_as_prev);
                checkAperture(mags[0], s, 1, nullptr, 0);
                s = mags[0].body(s);
                checkAperture(mags[0], s, 2, nullptr, 0);
                if (!finite(s)) continue;
                put(0, s);
                bool ok = true;
                for (size_t j = 1; j < n && ok; ++j) {
                    s = modified_drift(s, mags[j - 1].fr_out, mags[j].fr_in, mags[j].same_plane_as_prev);
                    checkAperture(mags[j], s, 1, nullptr, (long)j);
                    s = mags[j].body(s);
                    checkAperture(mags[j], s, 2, nullptr, (long)j);
                    ok = finite(s);
                    if (ok) put(j, s);
                }
                if (ok) {
                    State e = modified_drift(s, mags.back().fr_out, fin.fr_in, false);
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
                        if (cav) passEvents(s, prev, (size_t)pc.mag, k, nullptr);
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
    // PARAM j key v: параметр элемента на ходу (Bs, fringe, C/R/T…) — сразу и при каждой пересборке (RESET).
    void setParam(int j, const std::string& key, double v) {
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("PARAM: нет магнита");
        Element e = mags[j].phys;                     // ошибка ключа/согласованности — до записи (на копии)
        e.setParam(key, v); e.checkParams();
        mags[j].phys = e;
        auto& lst = params[j];
        bool hit = false;
        for (auto& p : lst) if (p.first == key) { p.second = v; hit = true; }
        if (!hit) lst.push_back({ key, v });
        pieces_stale = true;
    }
    // PARAMT j key v: параметр на ходу ТРАНЗИТНО — без записи в переопределения: RESET его снимает (ручки, отклик).
    void setParamLive(int j, const std::string& key, double v) {
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("PARAMT: нет магнита");
        Element e = mags[j].phys;
        e.setParam(key, v); e.checkParams();
        mags[j].phys = e;
        pieces_stale = true;
    }
    void fse(int j, double v) {                       // ошибка поля изгиба: поле ×(1+v) при неподвижной геометрии (ЗАДАТЬ)
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("FSE: нет магнита");
        if (!mags[j].phys.sector) throw std::runtime_error("FSE: не секторный изгиб");
        mags[j].phys.fse = v;
        pieces_stale = true;
    }
    void bscale(int j, double f) {                    // живой зазор ИД: угол и грани изгиба = f × исходные
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("BSCALE: нет магнита");
        Node& nd = mags[j];
        if (nd.kind != "dipole" && nd.kind != "dq") throw std::runtime_error("BSCALE: не изгиб");
        if (nd.yaw_a != 0.0 && f * nd.theta0_0 != 0.0)   // полюс снова изгиб, а поворот (YAW) у сектора не поддержан
            throw std::runtime_error("BSCALE: магнит повёрнут YAW — поворот секторного изгиба не поддержан");
        Element was = nd.phys;
        nd.phys.setBend(f * nd.theta0_0, f * nd.edge1_0, f * nd.edge2_0, cfg.design_mev, cfg.sr || cfg.isr, cfg.isr);
        // параметры, заданные полюсу при BSCALE 0 (fringe…), у вернувшегося изгиба молча не теряем — ошибка и откат
        try { nd.phys.checkParams(); } catch (...) { nd.phys = was; throw; }
        nd.sector = nd.phys.sector;
        setFrames(nd);                                // опорная дуга следует за полем: рамки заново
        if (nd.yaw_a != 0.0) applyYaw(nd, nd.yaw_a);  // YAW (не сектор) — поверх новых рамок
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
    // Мультиполь произвольного порядка (команды DMN<n>/DMS<n>): транзитно ДОБАВИТЬ Δ к нормальному Kₙ / скью Jₙ
    // (MAD-X, на единицу длины; у элемента нулевой длины — интегральный). Нормальные 1–3 и скью-1 у толстого
    // элемента ≡ DK/DK2/DK3/−DSK (Element::addMultipole сворачивает их в k1/k2/k3/ks).
    void dmp(int j, int n, bool skew, double dq) {
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("DMN/DMS: нет магнита");
        mags[j].phys.addMultipole(n, skew, dq);
        pieces_stale = true;
    }
    // Полиномы мультиполей узлов (команда MPOLES, Ring.multipoles_flat): по узлу [N, K₀…K_{N−1}, J₀…J_{N−1}] —
    // только несвёрнутая часть (mpK/mpJ), свёрнутая — в описании (k1, k2, k3, ks).
    std::vector<double> multipolesFlat() const {
        std::vector<double> out;
        for (const Node& nd : mags) {
            const Element& e = nd.phys;
            out.push_back((double)e.mpK.size());
            out.insert(out.end(), e.mpK.begin(), e.mpK.end());
            out.insert(out.end(), e.mpJ.begin(), e.mpJ.end());
        }
        return out;
    }
    void dk3(int j, double dq) {                       // нелинейный тюнер: транзитно изменить октупольную силу k3
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("DK3: нет магнита");
        mags[j].phys.k3 += dq;                         // у секторного precache обновит b3=k3·ρ
        mags[j].phys.precache();
        pieces_stale = true;
    }
    // Живое рассогласование: comp 0..5 = dx dy dz dyaw dpitch droll — ЗАДАТЬ компоненту (от номинала, в своей рамке
    // элемента, как errors.py), геометрия и рамки заново; признак «та же плоскость» у стыков j и j+1 — как при сборке.
    // Периметр, s и места резонаторов остаются номинальными (меняется только путь по сдвинутым рамкам).
    void misalign(int j, int comp, double v) {
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("DX…DROLL: нет магнита");
        if (comp < 0 || comp > 5) throw std::runtime_error("DX…DROLL: компонента 0..5");
        Node& nd = mags[j];
        nd.mis[comp] = v;
        applyMisalign(nd);
        Settings stg;
        for (int k = std::max(1, j); k <= std::min(j + 1, (int)mags.size() - 1); ++k) {
            Vec3 nA = mags[k - 1].axis, nB = mags[k].axis, pA = mags[k - 1].exit, pB = mags[k].entry;
            double gap = std::fabs(dot(nB, pA - pB));
            double s = norm(cross(nA, nB));
            mags[k].same_plane_as_prev = (s < stg.plane_parallel_tol) && (gap < stg.plane_same_tol_m);
        }
        // pieces не устаревают: в кусках — только физика элемента (Element), рамки трекинг берёт из живых узлов
        // (mags[pc.mag].fr_in/fr_out) — смена положения на каждом обороте не пересобирает срезы всего кольца
    }
    // ЛИНЕЙНАЯ АНАЛИТИКА (ring_matrix на C++): матрицы элементов и линии, Твисс, хроматизм, интегралы излучения по
    // текущим узлам — общая функция команды ANALYTIC и модуля (Ring.analytic) ⇒ ext ≡ pipe. См. analytic_linear.h.
    std::vector<double> analytic(int what, const std::vector<double>& in) const {
        return an::analyticFlat(mags, plane, fin, what, in, nthreads());
    }
    // ОТОБРАЖЕНИЕ ОБОРОТА РЯДАМИ (ring_map.RingMap.one_turn на C++) по текущим узлам — общая функция команды ANMAP и
    // модуля (Ring.analytic_map) ⇒ ext ≡ pipe. См. analytic_map.h.
    std::vector<double> analyticMap(const std::vector<double>& in) const {
        return da::oneTurnFlat(mags, plane, fin, in, nthreads());
    }
    void yaw(int j, double alpha) {                  // ring_analysis.yaw_element: поворот рамок вокруг v входа
        if (j < 0 || j >= (int)mags.size()) throw std::runtime_error("YAW: нет магнита");
        Node& m = mags[j];
        if (m.phys.sector) throw std::runtime_error("YAW: поворот секторного изгиба не поддержан");
        m.yaw_a += alpha;                            // угол хранится: DX…DROLL/BSCALE пересобирают рамки и вернут его
        applyYaw(m, alpha);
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
                long n; int turns; long turn0 = 0; is >> n >> turns;
                if (!(is >> turn0)) turn0 = 0;                // необязательный номер оборота от начала отсчёта
                if (!readStates(st, n)) break;
                sendDoubles(R.track(st, turns, turn0));
            } else if (cmd == "TBT") {
                long n; int turns; double limit; long turn0 = 0; is >> n >> turns >> limit;
                if (!(is >> turn0)) turn0 = 0;
                if (!readStates(st, n)) break;
                sendDoubles(R.tbt(st, turns, limit, turn0));
            } else if (cmd == "ELEM") {
                long n; long turn0 = 0; is >> n;
                if (!(is >> turn0)) turn0 = 0;
                if (!readStates(st, n)) break;
                sendDoubles(R.elements(st, turn0));
            } else if (cmd == "APERTURES") {                  // камеры: n·5 чисел (shape ax ay dx dy), n = 0 — снять
                long n; is >> n;
                std::vector<double> b((size_t)n * 5);
                if (n > 0 && std::fread(b.data(), sizeof(double), b.size(), stdin) != b.size()) break;
                std::vector<Aperture> a((size_t)n);
                for (long i = 0; i < n; ++i) {
                    a[i].shape = (int)b[i * 5]; a[i].ax = b[i * 5 + 1]; a[i].ay = b[i * 5 + 2];
                    a[i].dx = b[i * 5 + 3]; a[i].dy = b[i * 5 + 4];
                }
                R.setApertures(std::move(a)); sendText({});
            } else if (cmd == "LOSS") {
                long n; int turns; double limit; long turn0 = 0; is >> n >> turns >> limit;
                if (!(is >> turn0)) turn0 = 0;
                if (!readStates(st, n)) break;
                sendDoubles(R.trackLoss(st, turns, limit, turn0));
            } else if (cmd == "BPMTBT") {                     // пооборотные состояния в строках (BPM)
                long n; int turns; long k; long turn0 = 0; is >> n >> turns >> k;
                if (!(is >> turn0)) turn0 = 0;
                std::vector<double> rb((size_t)k);
                if (k > 0 && std::fread(rb.data(), sizeof(double), rb.size(), stdin) != rb.size()) break;
                std::vector<long> rows((size_t)k);
                for (long i = 0; i < k; ++i) rows[i] = (long)rb[i];
                if (!readStates(st, n)) break;
                sendDoubles(R.bpmTbt(st, turns, rows, turn0));
            } else if (cmd == "BPMMOM") {                     // пооборотные моменты пучка в строках (свёртка в ядре)
                long n; int turns; long k; long turn0 = 0; is >> n >> turns >> k;
                if (!(is >> turn0)) turn0 = 0;
                std::vector<double> rb((size_t)k);
                if (k > 0 && std::fread(rb.data(), sizeof(double), rb.size(), stdin) != rb.size()) break;
                std::vector<long> rows((size_t)k);
                for (long i = 0; i < k; ++i) rows[i] = (long)rb[i];
                if (!readStates(st, n)) break;
                sendDoubles(R.bpmMoments(st, turns, rows, turn0));
            } else if (cmd == "ACCUM") {                      // серия с накоплением сумм по строкам + расписание
                long n, k, nt, every, turn0, nrot, nsch; int turns, what, refmode; double limit;
                is >> n >> turns >> k >> nt >> what >> every >> limit >> turn0 >> refmode >> nrot >> nsch;
                if (is.fail() || n < 0 || k < 0 || nt < 0 || nrot < 0 || nsch < 0)
                    throw std::runtime_error("ACCUM: ожидается n turns k nt what every limit turn0 refmode nrot nsch");
                std::vector<std::string> names, ids; std::vector<long> js, lens;
                std::string err; bool ok = true; char sl[512];
                for (long i = 0; i < nsch; ++i) {              // строки расписания «имя j id len»; ошибка — после
                    if (!std::fgets(sl, sizeof(sl), stdin)) { ok = false; break; }   // дочитывания запроса
                    std::istringstream ss(sl); std::string nm, id; long j = -1, len = 0;
                    ss >> nm >> j >> id >> len;
                    if (ss.fail() || len < 0) { len = 0; if (err.empty()) err = "ACCUM: строка расписания — имя j id len"; }
                    names.push_back(nm); js.push_back(j); ids.push_back(id); lens.push_back(len);
                }
                if (!ok) break;
                size_t nv = 0; for (long v : lens) nv += (size_t)v;
                const size_t nref = refmode == 2 ? (R.mags.size() + 1) * 2 : 0;
                std::vector<double> b((size_t)k + (size_t)nt + (size_t)nrot + nref + nv);
                if (!b.empty() && std::fread(b.data(), sizeof(double), b.size(), stdin) != b.size()) break;
                if (!readStates(st, n)) break;
                if (!err.empty()) throw std::runtime_error(err);
                const double* q = b.data();
                std::vector<long> rows((size_t)k), tbt((size_t)nt);
                for (long i = 0; i < k; ++i) rows[i] = (long)*q++;
                for (long i = 0; i < nt; ++i) tbt[i] = (long)*q++;
                std::vector<double> rot(q, q + nrot); q += nrot;
                std::vector<double> ref(q, q + nref); q += nref;
                mc::Schedule S = makeSchedule(names, js, ids, lens, q, nv);
                sendDoubles(R.trackAccum(st, turns, rows, tbt, what, every, limit, turn0, refmode, ref, rot, S).flat());
            } else if (cmd == "PULSES") {                     // импульсные кикеры: n строк, см. шапку
                long n; is >> n;
                if (is.fail() || n < 0) throw std::runtime_error("PULSES: ожидается число кикеров n ≥ 0");
                std::vector<KickerPulse> ks;
                char pl[1024]; bool ok = true;
                std::string err;                              // первая ошибка; запрос дочитывается до конца (иначе
                for (long i = 0; i < n; ++i) {                // хвост строк и сигналов ушёл бы следующими командами)
                    if (!std::fgets(pl, sizeof(pl), stdin)) { ok = false; break; }
                    std::vector<std::string> tok;             // 18-й токен — число точек двоичного сигнала за строкой
                    { std::istringstream ts(pl); std::string w; while (ts >> w) tok.push_back(w); }
                    long nw = 0;
                    if (tok.size() > 17) {
                        char* e = nullptr; nw = std::strtol(tok[17].c_str(), &e, 10);
                        if (*e != '\0' || nw < 0) { nw = 0; if (err.empty()) err = "PULSES: число точек сигнала — целое ≥ 0"; }
                    }
                    std::vector<double> wb((size_t)nw);
                    if (nw > 0 && std::fread(wb.data(), sizeof(double), wb.size(), stdin) != wb.size()) { ok = false; break; }
                    if (!err.empty()) continue;
                    try {
                        std::istringstream ps(pl); KickerPulse k;
                        ps >> k.id >> k.shape >> k.D >> k.rise >> k.thx >> k.thy >> k.delay >> k.period
                           >> k.pl.c.x >> k.pl.c.y >> k.pl.c.z >> k.pl.n.x >> k.pl.n.y >> k.pl.n.z;
                        if (ps.fail()) throw std::runtime_error("PULSES: строка кикера — id shape D rise θx θy delay period cx cy cz nx ny nz");
                        if (!(k.period > 0)) k.period = -1.0;
                        double seed = 0; long nw2 = 0;
                        if (tok.size() > 14) {                // шум и сигнал (необязательно): заданы — обязаны читаться
                            if (!(ps >> k.amp_jit >> k.time_jit >> seed >> nw2))
                                throw std::runtime_error("PULSES: хвост строки кикера — aj tj seed nw");
                            k.jit_seed = (uint64_t)seed;
                            if (nw > 0) k.wave = waveFromFlat(wb.data(), wb.size());
                        } else { k.amp_jit = 0.0; k.time_jit = 0.0; }
                        ks.push_back(k);
                    } catch (const std::exception& e) { err = e.what(); }
                }
                if (!ok) break;
                if (!err.empty()) throw std::runtime_error(err);
                R.setKickers(std::move(ks)); sendText({});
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
            } else if (cmd == "MPOLES") {                // полиномы мультиполей узлов — RingModel::multipolesFlat
                sendDoubles(R.multipolesFlat());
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
                int j; double th; is >> j >> th;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v (число; nan/inf — нет)");
                R.kick(j, th); sendText({});
            } else if (cmd == "VKICK") {
                int j; double th; is >> j >> th;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v (число; nan/inf — нет)");
                R.vkick(j, th); sendText({});
            } else if (cmd == "YAW") {
                int j; double a; is >> j >> a;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v (число; nan/inf — нет)");
                R.yaw(j, a); sendText({});
            } else if (cmd == "DX" || cmd == "DY" || cmd == "DZ" || cmd == "DYAW" || cmd == "DPITCH" || cmd == "DROLL") {
                int j; double v; is >> j >> v;                // живое рассогласование элемента (задать компоненту)
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v");
                int c = cmd == "DX" ? 0 : cmd == "DY" ? 1 : cmd == "DZ" ? 2 : cmd == "DYAW" ? 3 : cmd == "DPITCH" ? 4 : 5;
                R.misalign(j, c, v); sendText({});
            } else if (cmd == "DK") {                        // транзитно изменить градиент квадруполя (для BBA)
                int j; double dk; is >> j >> dk;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v (число; nan/inf — нет)");
                R.dk(j, dk); sendText({});
            } else if (cmd == "DKV") {                       // только вертикальный градиент (фокус ИД от зазора)
                int j; double dk; is >> j >> dk;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v (число; nan/inf — нет)");
                R.dkv(j, dk); sendText({});
            } else if (cmd == "BSCALE") {                    // масштаб изгиба полюса (живой зазор ондулятора)
                int j; double f; is >> j >> f;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v (число; nan/inf — нет)");
                R.bscale(j, f); sendText({});
            } else if (cmd == "DSK") {                       // транзитно изменить скью-градиент (коррекция связи)
                int j; double dk; is >> j >> dk;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v (число; nan/inf — нет)");
                R.dsk(j, dk); sendText({});
            } else if (cmd == "DK2") {                       // транзитно изменить секступольную силу (нелин. тюнер)
                int j; double dk; is >> j >> dk;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v (число; nan/inf — нет)");
                R.dk2(j, dk); sendText({});
            } else if (cmd == "DK3") {                       // транзитно изменить октупольную силу (нелин. тюнер)
                int j; double dk; is >> j >> dk;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j v (число; nan/inf — нет)");
                R.dk3(j, dk); sendText({});
            } else if ((cmd.rfind("DMN", 0) == 0 || cmd.rfind("DMS", 0) == 0) && cmd.size() > 3) {   // DMN<n>/DMS<n> j Δ
                char* end = nullptr; long n = std::strtol(cmd.c_str() + 3, &end, 10);
                if (*end != '\0' || n < 0) throw std::runtime_error(cmd + ": порядок — целое ≥ 0 (DMN3, DMS0…)");
                int j; double dk; is >> j >> dk;
                if (is.fail()) throw std::runtime_error(cmd + ": ожидается j Δ");
                R.dmp(j, (int)n, cmd[2] == 'S', dk); sendText({});
            } else if (cmd == "RF") {                        // параметры ВЧ на лету (частота — актуатор энергии)
                int on; double v, h, ph, f; is >> on >> v >> h >> ph >> f;
                if (is.fail()) throw std::runtime_error("RF: ожидается on volt_mv harmonic phase_deg freq_hz");
                R.setRf(on != 0, v, h, ph, f); sendText({});
            } else if (cmd == "EDGE") {                      // порядок граней изгибов: 1 | 2
                int k; is >> k;
                if (is.fail()) throw std::runtime_error("EDGE: ожидается порядок 1 или 2");
                R.setEdgeOrder(k); sendText({});
            } else if (cmd == "FINISH") {                    // открытая линия: финиш в d м за последним магнитом
                std::string tok; is >> tok;
                if (is.fail()) throw std::runtime_error("FINISH: ожидается расстояние, м (nan — кольцо)");
                R.setFinish(tok == "nan" ? std::numeric_limits<double>::quiet_NaN() : std::stod(tok)); sendText({});
            } else if (cmd == "CAV") {                       // свои параметры резонатора: id V φ h [f] (nan — общие)
                std::string id, a, b, c, d; is >> id >> a >> b >> c;
                if (is.fail()) throw std::runtime_error("CAV: ожидается id V φ h [freq_hz] (nan — общие ВЧ)");
                if (!(is >> d)) d = "nan";
                auto num = [](const std::string& x) { return x == "nan" ? std::numeric_limits<double>::quiet_NaN() : std::stod(x); };
                R.setCavity(id, num(a), num(b), num(c), num(d)); sendText({});
            } else if (cmd == "CAVERR") {                    // неточности резонатора: id dz yaw pitch field
                std::string id; double dz, yaw, pitch, field; is >> id >> dz >> yaw >> pitch >> field;
                if (is.fail()) throw std::runtime_error("CAVERR: ожидается id dz yaw pitch field (м, рад, рад, отн.)");
                R.setCavityError(id, dz, yaw, pitch, field); sendText({});
            } else if (cmd == "PARAM") {                   // параметр элемента: j key v
                int j; std::string key; double v; is >> j >> key >> v;
                if (is.fail()) throw std::runtime_error("PARAM: ожидается j key value");
                R.setParam(j, key, v); sendText({});
            } else if (cmd == "PARAMT") {                    // параметр элемента транзитно: j key v
                int j; std::string key; double v; is >> j >> key >> v;
                if (is.fail()) throw std::runtime_error("PARAMT: ожидается j key value");
                R.setParamLive(j, key, v); sendText({});
            } else if (cmd == "FSE") {                       // ошибка поля изгиба при неподвижной геометрии
                int j; double v; is >> j >> v;
                if (is.fail()) throw std::runtime_error("FSE: ожидается j v");
                R.fse(j, v); sendText({});
            } else if (cmd == "PARTICLE") {                  // частица пучка: масса, МэВ; заряд, e
                double m, q; is >> m >> q;
                if (is.fail()) throw std::runtime_error("PARTICLE: ожидается масса, МэВ, и заряд, e");
                R.setParticle(m, q); sendText({});
            } else if (cmd == "ENERGY") {                    // опорная энергия на ходу (подъём энергии), МэВ
                double e; is >> e;
                if (is.fail()) throw std::runtime_error("ENERGY: ожидается энергия, МэВ");
                R.setEnergy(e); sendText({});
            } else if (cmd == "RFIDEAL") {                   // идеальный ВЧ: on δ (энергия после резонатора)
                int on; double d; is >> on >> d;
                if (is.fail()) throw std::runtime_error("RFIDEAL: ожидается on delta");
                R.setRfIdeal(on != 0, d); sendText({});
            } else if (cmd == "RFH") {                       // гармонический резонатор: n V_h φ_h
                double n, v, ph; is >> n >> v >> ph;
                if (is.fail()) throw std::runtime_error("RFH: ожидается n volt_mv phase_deg");
                R.setRfHarm(n, v, ph); sendText({});
            } else if (cmd == "KMAP") {                      // кик-карта: j nx ny nslice has1 + двоичные таблицы
                int j; long nx, ny; int ns, h1; is >> j >> nx >> ny >> ns >> h1;
                if (is.fail() || nx < 0 || ny < 0) throw std::runtime_error("KMAP: ожидается j nx ny nslice has1");
                if (nx == 0) { R.setKickMap(j, nullptr); sendText({}); continue; }
                size_t m = (size_t)(nx * ny);
                std::vector<double> b((size_t)nx + (size_t)ny + 2 * m * (h1 ? 2 : 1));
                if (std::fread(b.data(), sizeof(double), b.size(), stdin) != b.size()) break;
                auto k = std::make_shared<KickMapT>();
                const double* q = b.data();
                k->x.assign(q, q + nx); q += nx; k->y.assign(q, q + ny); q += ny;
                k->kx.assign(q, q + m); q += m; k->ky.assign(q, q + m); q += m;
                if (h1) { k->kx1.assign(q, q + m); q += m; k->ky1.assign(q, q + m); }
                k->nslice = ns;
                R.setKickMap(j, k); sendText({});
            } else if (cmd == "RFMOD") {                     // модуляция ВЧ: плоские сигналы фазы и амплитуды
                long np_, na; is >> np_ >> na;
                if (is.fail() || np_ < 0 || na < 0) throw std::runtime_error("RFMOD: ожидается np na");
                std::vector<double> b((size_t)(np_ + na));
                if (!b.empty() && std::fread(b.data(), sizeof(double), b.size(), stdin) != b.size()) break;
                RfMod m;
                if (np_ > 0) m.phase = waveFromFlat(b.data(), (size_t)np_);
                if (na > 0) m.amp = waveFromFlat(b.data() + np_, (size_t)na);
                R.setRfMod(std::move(m)); sendText({});
            } else if (cmd == "ANALYTIC") {                  // линейная аналитика: what m + m чисел
                int what; long m; is >> what >> m;
                if (is.fail() || m < 0) throw std::runtime_error("ANALYTIC: ожидается what m");
                std::vector<double> b((size_t)m);
                if (m > 0 && std::fread(b.data(), sizeof(double), b.size(), stdin) != b.size()) break;
                sendDoubles(R.analytic(what, b));
            } else if (cmd == "ANMAP") {                     // отображение оборота рядами: m + m чисел
                long m; is >> m;
                if (is.fail() || m < 0) throw std::runtime_error("ANMAP: ожидается m");
                std::vector<double> b((size_t)m);
                if (m > 0 && std::fread(b.data(), sizeof(double), b.size(), stdin) != b.size()) break;
                sendDoubles(R.analyticMap(b));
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
