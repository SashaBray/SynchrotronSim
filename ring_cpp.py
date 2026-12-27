# -*- coding: utf-8 -*-
"""Кольцо на продакшн-ядре C++ (MatrixTracker --ring-serve) с интерфейсом ring_analysis.Ring.

Трекинг — только в C++: оборот, пооборотные координаты, выходы магнитов, срезы изгибов считает сервер
кольца (src/matrix_ring_serve.h), частицы параллельно (OpenMP). Python здесь — лишь транспорт и
анализ. Для аналитического механизма (ring_matrix, ring_response, ring_map) нужны описания магнитов
(атрибуты mags/plane) — с шага 3 (docs/LIBRARY_ARCHITECTURE.md) они берутся ИЗ ЯДРА (команда DESCRIBE /
Ring.describe_flat: рамки, силы, флаги тела — текущее состояние со всеми возмущениями), без второй сборки
решётки в Python и без сверки геометрии двух моделей.

  CppRing(lattice, start_before_first_m, sr, isr, rf, design_mev, nsl, order, seed, radiation, kickers)
    track(states, n_turns, turn0)     → (n, 6), NaN у потерянных
    track_elements(states, turn0)     → (n, n_mag+1, 6): строка j — выход магнита j, строка n_mag — плоскость
    track_tbt(states, n_turns, limit, turn0) → (n, n_turns+1, 6)
    set_kickers(kickers)              → импульсные кикеры опыта (beam_injection.load_kickers), переживают RESET
    track_loss(states, n_turns, limit, turn0) → dict: финал, живые, оборот/элемент/место/координаты потери
    set_apertures(a)                  → камеры элементов (n, 5); по умолчанию apertures="db" — из apertures.csv
    track_pieces(states)              → (n, n_pieces+1, 6) — после каждого среза изгиба
    with_kick(j, θ) / with_yaw(j, α)  → новое кольцо с возмущением (C++ и описание магнитов)
    perturbed(kicks, yaws)            → то же для нескольких возмущений
    apply_perturb(kicks, …, dk3s)     → транзитные возмущения на том же сервере (RESET + набор)
    set_rf(volt_mv=…, freq_hz=…)      → параметры ВЧ на лету (частота ВЧ — актуатор энергии), переживает RESET
    set_rf_mod(phase, amp)            → модуляция фазы (град) и амплитуды ВЧ по абсолютному времени (waveforms.Wave)
    set_cavity_error(id, dz, dyaw, dpitch, field) → неточности резонатора (CAVERR ядра: сдвиг вдоль пучка, поворот
                                        оси, ошибка напряжения); переживают RESET, копии наследуют
    track_accum(states, n_turns, rows, what, every, limit, turn0, ref, tbt_rows, schedule)
                                      → серия с накоплением средних (± σ, xy) по строкам и оборотам в ядре и
                                        расписанием параметров по оборотам (см. ниже «НАКОПЛЕНИЕ»)
    junction(states, A, B)            → стык двух произвольных плоскостей (проверка матриц стыков)

rf = dict(volt_mv, harmonic, phase_deg[, freq_hz][, harm_n, harm_volt_mv, harm_phase_deg][, ideal_delta]) — ideal_delta —
идеальный ВЧ (на резонаторах δ ← ideal_delta, без синхротронных колебаний; RFIDEAL); harm_* — активный
гармонический резонатор (двойная ВЧ: ΔE += V_h·sin(φ_h + 2π·n·h·t/C_RF)); без freq_hz f_RF = h·c/C (как всегда); с freq_hz —
расстроенный резонатор, C_RF = h·c/f_RF (см. шапку src/matrix_ring_serve.h).

radiation = off | mean | quantum — режим излучения вместо флагов sr/isr (mean — классическое СИ, quantum — плюс
квантовое возбуждение). В квантовом режиме трек стохастичен: замкнутая орбита и матрицы оборота
(ring_analysis.closed_orbit / one_turn_matrix) отказываются работать — их считают на кольце с radiation="mean".

ИМПУЛЬСНЫЕ КИКЕРЫ (kickers= / set_kickers): удар по абсолютному времени, как у трекера опытов --track; turn0
трек-запроса — номер оборота от начала отсчёта (T = turn0·L + t, L = C_RF при ВЧ, иначе периметр). Форма wave —
сигнал synchrotronsim.waveforms (AC-диполь, свип частоты, произвольный импульс), шум от импульса к импульсу.

МОДУЛЯЦИЯ ВЧ (rf_mod=(фаза, амплитуда) / set_rf_mod): φ ← φ + w_φ(T/c) (градусы), V ← V·(1 + w_a(T/c)) на каждом
проходе резонатора по тем же абсолютным часам (turn0). Переживает RESET, копии наследуют.

АПЕРТУРЫ (apertures=): "db" (по умолчанию) — камеры из apertures.csv (synchrotronsim/apertures.py; сервер читает
таблицу сам), None — без камер, массив (n_mag, 5) — свои. Проверка на входе и выходе каждого элемента; потерянная
частица — NaN в track/track_tbt/track_elements, место потери — track_loss.

Возмущения двух сортов: «базовые» (with_*/perturbed — часть кольца, переживают RESET, копии их наследуют) и
транзитные (apply_perturb — заменяются его следующим вызовом). Описание магнитов mags/plane всегда по обоим.

НАКОПЛЕНИЕ (track_accum; docs/SIMULATOR_ARCHITECTURE.md п. 4–5): серия n_turns оборотов как track_loss (потери, камеры,
ВЧ, излучение, кикеры) — ядро копит на строках rows ("all" — все строки track_elements, "monitors" — датчики, список)
по живым частицам и оборотам суммы N, Σx, Σy (± Σx², Σy², Σxy — what="sigma"/"xy") относительно опорной точки строки
(ref="auto" — центр пучка, проведённый первым оборотом; массив (n_mag+1, 2|6) — свой, например track_elements
замкнутой орбиты; None — ноль), каждый every-й оборот ((turn0 + k) mod every = 0). tbt_rows — центры по оборотам.
schedule=[(канал, цель, значения по оборотам)] — расписание на серию: DK/DKV/DSK/DK2/DK3 j — приращения к значению
на начало серии, KICK/VKICK j — угол, FSE/BSCALE j — ошибка поля / масштаб изгиба, DX…DROLL j — положение элемента
(задать, как команды), RF_VOLT/RF_PHASE (цель None) — V (МВ), φ (°) ВЧ, CAV_VOLT/CAV_PHASE id — свои
V/φ резонатора; на обороте k — значение min(k, len−1). После серии кольцо — в состоянии последнего оборота (транзитные
команды/ВЧ/резонаторы записаны, как если бы их поставили командами). Бит в бит при любом числе потоков, ext ≡ pipe.

Протокол сервера — в шапке src/matrix_ring_serve.h.

БЭКЕНДЫ (одно C++-ядро, одни числа бит-в-бит; шаг 2 docs/LIBRARY_ARCHITECTURE.md):
  * "ext"  — модуль расширения synchrotronsim._engine В ПРОЦЕССЕ Python: решётка из модели Machine
             (synchrotronsim.db, ws ⇒ overlay), RESET — откат к снимку свежего кольца (~6 мс против ~0,3 с),
             копии with_*/perturbed — клон (~30 мс против ~1 с запуска процесса), GIL отпущен на трекинге;
  * "pipe" — сервер MatrixTracker --ring-serve в своём процессе (изоляция падений, сторож timeout).
Выбор: аргумент backend= → env SS_ENGINE=ext|pipe → по умолчанию "ext", если модуль собран и timeout не задан
(сторож убивает зависший ПРОЦЕСС — у расширения его нет), иначе "pipe".
"""
import os, re, copy, math, subprocess, atexit, weakref
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(ROOT, "build", "MatrixTracker.exe")
MC2_MEV = 0.51099895069
_LIVE = weakref.WeakSet()
BACKENDS = ("ext", "pipe")
# Живое рассогласование элемента (команды ядра DX…DROLL): «задать» компоненту от номинала в своей рамке элемента
# (как errors.perturbed_workspace) — канал apply_perturb/set_misalign → номер компоненты ядра.
MISALIGN = {"DX": 0, "DY": 1, "DZ": 2, "DYAW": 3, "DPITCH": 4, "DROLL": 5}
MISALIGN_KW = {"dxs": "DX", "dys": "DY", "dzs": "DZ", "dyaws": "DYAW", "dpitches": "DPITCH", "drolls": "DROLL"}


def _misalign_cmds(channels):
    """{dxs: [(j, v)], …} → [(команда, j, v)]; неизвестный канал — ValueError."""
    out = []
    for name, pairs in channels.items():
        cmd = MISALIGN_KW.get(name)
        if cmd is None:
            raise ValueError(f"рассогласование: канал {name} неизвестен (допустимы {sorted(MISALIGN_KW)})")
        out += [(cmd, int(j), float(v)) for j, v in pairs]
    return out


def _i32(v, name):
    """Целое для строки команды сервера: int/long ядра 32-битные (Windows) — вне диапазона сервер молча взял бы 0."""
    v = int(v)
    if not -2 ** 31 <= v < 2 ** 31:
        raise ValueError(f"{name} = {v}: вне 32-битного целого ядра")
    return v


def _check_finite(cmds):
    """Значения команд возмущений — числа: NaN/inf ядро ext приняло бы (NaN у всех частиц), а сервер pipe не разобрал."""
    for cmd, j, v in cmds:
        if not math.isfinite(float(v)):
            raise ValueError(f"{cmd} {j}: значение {v!r} — не конечное число")


# Срезы для ЛИНЕЙНОЙ ОПТИКИ (тюны, β, η) — как паспорт facility_report. Дефолт 5 (ниже) — конвенция паритета
# с elegant (N_SLICES=5 в .lte); он смещает тюн СИЛА-26 на ~0,03 (νy 33,367 вместо 33,398, ошибка ∝ 1/N⁴,
# в основном DQ1B/D с √|K1|·L = 1,43) и ηx у ондуляторов на ~4%. Кто считает оптику — передаёт nsl явно.
OPTICS_NSL = 40


def _default_slices():
    """Срезы и порядок по умолчанию — как у Python-ядра: env SS_SECTOR_NSL/SS_SECTOR_ORDER или 5 и 4.
    5 — ради побитной сверки с elegant; для тюнов/оптики передавайте nsl=OPTICS_NSL."""
    return (int(os.environ.get("SS_SECTOR_NSL", "") or 5), int(os.environ.get("SS_SECTOR_ORDER", "") or 4))


def _ext_available():
    try:
        import synchrotronsim
        return bool(synchrotronsim.ENGINE_AVAILABLE)
    except Exception:
        return False


def choose_backend(backend=None, timeout=None):
    """Бэкенд кольца: явный → env SS_ENGINE → "ext" (если собран и нет timeout) → "pipe"."""
    b = (backend or os.environ.get("SS_ENGINE") or "").strip().lower()
    if b and b not in BACKENDS:
        raise ValueError(f"backend: {BACKENDS}, не {b!r}")
    if b == "ext" and not _ext_available():
        raise RuntimeError("backend='ext': модуль synchrotronsim._engine не собран (см. docs/MANUAL.md)")
    if b:
        return b
    return "ext" if (not timeout and _ext_available()) else "pipe"


# Раскладка описания узлов — DESCRIBE_COLS в src/matrix_ring_serve.h (команда DESCRIBE, Ring.describe_flat);
# совпадение строки с C++ проверяет тест. «имя:ширина», ширина 1 опускается; затем 48 чисел плоскостей.
DESCRIBE_COLS = ("center:3 axis:3 uhat:3 vhat:3 entry:3 exit:3 fr_in:12 fr_out:12 Leff theta0 k1 k1v k2 k3 ks "
                 "hkick vkick edge1 edge2 kEdge1 kEdge2 psi1 psi2 rinv rad_coef isr_coef lf1 lf2 theta0_0 edge1_0 "
                 "edge2_0 sector kick same_plane_as_prev nsl nsl_box fse")


_MP_RE = re.compile(r"^DM([NS])(\d+)$")
ADDITIVE_CMDS = ("DK", "DKV", "DSK", "DK2", "DK3")              # аддитивные (прибавляют); DMN<n>/DMS<n> — тоже


def mp_cmd(cmd):
    """Команда мультиполя DMN<n>/DMS<n> → (n, skew) или None. Аддитивная: Δ к нормальному Kₙ / скью Jₙ (MAD-X,
    на единицу длины; у элемента нулевой длины — интегральный)."""
    m = _MP_RE.match(str(cmd))
    return (int(m.group(2)), m.group(1) == "S") if m else None


def mp_command(n, skew):
    """(порядок, скью?) → имя команды ядра: DMN<n> | DMS<n>."""
    if int(n) < 0:
        raise ValueError("мультиполь: порядок должен быть ≥ 0")
    return f"DM{'S' if skew else 'N'}{int(n)}"


def is_additive(cmd):
    return cmd in ADDITIVE_CMDS or mp_cmd(cmd) is not None


def mpole_cmds(mpoles):
    """[(j, n, skew, Δ)] → команды ядра [(DMN<n>|DMS<n>, j, Δ)]."""
    return [(mp_command(n, sk), int(j), float(v)) for j, n, sk, v in mpoles]


def _matrix_of(pr):
    """Параметры матричного элемента (C1…, R11…, T111…) → (C (6,), R (6, 6), T (6, 6, 6) | None)."""
    C = np.zeros(6); R = np.eye(6); T = None
    for k, v in pr.items():
        if k[0] == "C" and len(k) == 2:
            C[int(k[1]) - 1] = v
        elif k[0] == "R" and len(k) == 3:
            R[int(k[1]) - 1, int(k[2]) - 1] = v
        elif k[0] == "T" and len(k) == 4:
            if T is None:
                T = np.zeros((6, 6, 6))
            T[int(k[1]) - 1, int(k[2]) - 1, int(k[3]) - 1] = v
    return C, R, T


def parse_multipoles(flat, n):
    """Плоский ответ MPOLES/Ring.multipoles_flat → [(K, J)] по узлам: несвёрнутая часть мультиполей (MAD-X Kₙ, Jₙ;
    свёрнутые нормальные 1–3 и скью-1 — в k1/k2/k3/ks описания)."""
    flat = np.asarray(flat, float)
    out, c = [], 0
    for _ in range(n):
        m = int(flat[c]); c += 1
        out.append((flat[c:c + m].copy(), flat[c + m:c + 2 * m].copy())); c += 2 * m
    if c != flat.size:
        raise RuntimeError("MPOLES: раскладка C++ и Python разошлась")
    return out


def parse_describe(flat, n):
    """Плоское описание узлов ядра → {столбец: массив} (векторы (n,3), рамки (n,4,3), скаляры (n,)) + рамки
    плоскости наблюдения plane_fr_in/plane_fr_out (4,3)."""
    cols = []
    for tok in DESCRIBE_COLS.split():
        name, _, w = tok.partition(":")
        cols.append((name, int(w or 1)))
    width = sum(w for _, w in cols)
    flat = np.asarray(flat, float)
    old_fse = flat.size != n * width + 48 and flat.size == n * (width - 1) + 48
    if old_fse:                                         # ядро, собранное до столбца fse (до пересборки): fse = 0
        cols, width = cols[:-1], width - 1
    elif flat.size not in (n * width + 24, n * width + 48):
        raise RuntimeError(f"DESCRIBE: {flat.size} чисел, ожидалось {n}×{width}+48 — раскладка C++ и Python разошлась")
    rows = flat[: n * width].reshape(n, width)
    out, c = {}, 0
    for name, w in cols:
        a = rows[:, c:c + w]
        out[name] = a.reshape(n, 4, 3) if w == 12 else (a if w > 1 else a[:, 0].copy())
        c += w
    if old_fse:
        out["fse"] = np.zeros(n)
    out["plane_fr_in"] = flat[n * width:n * width + 12].reshape(4, 3)
    out["plane_fr_out"] = flat[n * width + 12:n * width + 24].reshape(4, 3)
    if flat.size == n * width + 48:                     # конец оборота (у кольца = плоскость, у линии — финиш)
        out["finish_fr_in"] = flat[n * width + 24:n * width + 36].reshape(4, 3)
        out["finish_fr_out"] = flat[n * width + 36:].reshape(4, 3)
    return out


# ---- накопление по строкам и расписание параметров по оборотам (track_accum, команда ядра ACCUM) ----------------
ACCUM_WHAT = {"mean": 1, "sigma": 2, "xy": 3}                  # что копить: N, Σx, Σy | + Σx², Σy² | + Σxy
ACCUM_WIDTH = {1: 3, 2: 5, 3: 6}
SCHED_ADDITIVE = ("DK", "DKV", "DSK", "DK2", "DK3")             # приращения к значению на начало серии
SCHED_SET = ("KICK", "VKICK", "FSE", "BSCALE", "DX", "DY", "DZ", "DYAW", "DPITCH", "DROLL")   # задать (как команды)
SCHED_RF = ("RF_VOLT", "RF_PHASE", "RF_FREQ")                   # общие V (МВ), φ (°), частота (Гц) ВЧ — задать
SCHED_CAV = ("CAV_VOLT", "CAV_PHASE", "CAV_FREQ")               # свои V, φ, частота (Гц) резонатора id — задать
SCHED_CHANNELS = SCHED_ADDITIVE + SCHED_SET + SCHED_RF + SCHED_CAV


def accum_rows(rows, n_mag, kinds):
    """Строки накопления → (уникальные возрастающие, обратный индекс): "all" — все строки track_elements (выходы
    элементов и плоскость n_mag), "monitors" — датчики (kind monitor), список — свои (повторы и порядок — как у
    track_bpm)."""
    from synchrotronsim.modes import bpm_rows
    if isinstance(rows, str):
        if rows == "all":
            rows = np.arange(int(n_mag) + 1)
        elif rows == "monitors":
            rows = np.array([j for j, k in enumerate(kinds) if k == "monitor"], int)
        else:
            raise ValueError(f"track_accum: строки — 'all', 'monitors' или список, не {rows!r}")
    return bpm_rows(rows, n_mag)


def accum_ref(ref, n_mag):
    """Опорная точка строк → (режим ядра, массив (n_mag+1)·2): "auto" — центр пучка первым оборотом (1), None — ноль
    (0), массив (n_mag+1, 2) или (n_mag+1, 6) (x, y — столбцы 0, 2: выход track_elements) — свой (2)."""
    if isinstance(ref, str):
        if ref != "auto":
            raise ValueError(f"track_accum: ref — 'auto', None или массив, не {ref!r}")
        return 1, np.zeros(0)
    if ref is None:
        return 0, np.zeros(0)
    a = np.asarray(ref, float)
    if a.ndim != 2 or a.shape[0] != int(n_mag) + 1 or a.shape[1] not in (2, 6):
        raise ValueError(f"track_accum: ref — ({int(n_mag) + 1}, 2) или ({int(n_mag) + 1}, 6), а не {a.shape}")
    a = a[:, [0, 2]] if a.shape[1] == 6 else a
    if not np.all(np.isfinite(a)):
        raise ValueError("track_accum: опорная точка — не конечные числа")
    return 2, np.ascontiguousarray(a, float).ravel()


def schedule_flat(schedule, n_mag):
    """Расписание [(канал, цель, значения по оборотам)] → (имена, j, id, длины, значения подряд) для ядра. Цель: номер
    элемента у DK…VKICK, None у RF_*, id резонатора у CAV_*. Значения — 1D, ≥ 1, конечные; на обороте k серии —
    значение min(k, len−1)."""
    names, js, ids, lens, vals = [], [], [], [], []
    for row in schedule or ():
        if len(row) != 3:
            raise ValueError("schedule: строка — (канал, цель, значения по оборотам)")
        ch, tgt, v = row
        ch = str(ch).upper()
        if ch not in SCHED_CHANNELS:
            raise ValueError(f"schedule: канал {ch} неизвестен (допустимы {', '.join(SCHED_CHANNELS)})")
        v = np.ascontiguousarray(np.asarray(v, float).ravel())
        if v.size < 1 or not np.all(np.isfinite(v)):
            raise ValueError(f"schedule: {ch} {tgt} — значения по оборотам (≥ 1 конечное число)")
        j, cid = -1, "-"
        if ch in SCHED_RF:
            if tgt is not None:
                raise ValueError(f"schedule: {ch} — цель None (общий ВЧ)")
        elif ch in SCHED_CAV:
            cid = str(tgt)
            if not cid or any(c.isspace() for c in cid):
                raise ValueError(f"schedule: {ch} — id резонатора без пробелов, а не {tgt!r}")
        else:
            j = int(tgt)
            if not 0 <= j < int(n_mag):
                raise ValueError(f"schedule: {ch} — нет элемента #{j} (элементов {int(n_mag)})")
        names.append(ch); js.append(j); ids.append(cid); lens.append(int(v.size)); vals.append(v)
    return names, js, ids, lens, (np.concatenate(vals) if vals else np.zeros(0))


def schedule_last(sch, n_turns):
    """Значения расписания на последнем обороте серии: [(канал, j, id, значение)] в порядке строк."""
    names, js, ids, lens, vals = sch
    out, off = [], 0
    for nm, j, cid, L in zip(names, js, ids, lens):
        out.append((nm, j, cid, float(vals[off + min(int(n_turns) - 1, L - 1)])))
        off += L
    return out


def accum_result(loss, sums, ref_all, tbt, u, inv, tu, tinv, s_in, s_out, circumference):
    """Ответ ядра ACCUM → dict: final (n, 6), alive, loss (как track_loss), rows (строки в порядке запроса), n —
    живых·оборотов на строке, sums (|rows|, W) — N, Σdx, Σdy[, Σdx², Σdy²[, Σdx·dy]] (dx = x − ref), ref (|rows|, 2),
    mean (|rows|, 2) — средние x, y; при what ≥ sigma — var, std (|rows|, 2); при xy — cov_xy (|rows|,);
    ref_all (n_mag+1, 2); tbt — dict(rows, n (оборот, строка), mean (оборот, строка, 2)) или None. Нет живых — NaN."""
    from synchrotronsim.apertures import losses
    L = losses(loss, s_in, s_out, circumference)
    ref_all = np.asarray(ref_all, float)
    S = np.asarray(sums, float)[inv]
    rows = np.asarray(u, int)[inv]
    ref = ref_all[rows]
    N = S[:, 0]
    with np.errstate(invalid="ignore", divide="ignore"):
        m = S[:, 1:3] / N[:, None]
        out = dict(final=L["final"], alive=L["alive"], loss=L, rows=rows, n=N, sums=S, ref=ref, mean=ref + m,
                   ref_all=ref_all, tbt=None)
        if S.shape[1] >= 5:
            var = S[:, 3:5] / N[:, None] - m * m
            out["var"] = var
            out["std"] = np.sqrt(np.clip(var, 0.0, None))                # отрицательное — только округление
        if S.shape[1] >= 6:
            out["cov_xy"] = S[:, 5] / N - m[:, 0] * m[:, 1]
        if len(tu):
            T = np.asarray(tbt, float)[:, tinv, :]
            tr = np.asarray(tu, int)[tinv]
            out["tbt"] = dict(rows=tr, n=T[..., 0], mean=ref_all[tr][None, :, :] + T[..., 1:] / T[..., :1])
    return out


class _PipeBackend:
    """Сервер MatrixTracker --ring-serve: свой процесс, двоичный протокол stdin/stdout."""
    kind = "pipe"

    def __init__(self, ring):
        if not os.path.exists(EXE):
            raise FileNotFoundError(f"нет {EXE}: соберите cmake --build build --target MatrixTracker")
        self.timeout = ring.timeout
        rf = ring.rf or {}
        args = [EXE, "--ring-serve", str(ring.lattice),
                "nan" if ring.lead is None else repr(float(ring.lead)), repr(ring.design_mev),
                "1" if ring.sr else "0", "1" if ring.isr else "0", str(ring.nsl), str(ring.order),
                "1" if ring.rf else "0", repr(float(rf.get("volt_mv", 0.0))), repr(float(rf.get("harmonic", 0.0))),
                repr(float(rf.get("phase_deg", 0.0))), str(ring.seed)]
        if ring.ws:                             # возмущённая рабочая папка (ансамбли ошибок) — 13-й аргумент
            args.append(ring.ws)
        env = dict(os.environ)
        env.pop("SS_NSL_DEV", None)
        env.pop("SS_FINISH", None)
        if getattr(ring, "finish_m", None) is not None:             # линия — до первой сборки сервера
            env["SS_FINISH"] = repr(float(ring.finish_m))
        if ring.nsl_dev:
            env["SS_NSL_DEV"] = ring._nsl_dev_env()
        self._proc = subprocess.Popen(args, cwd=ROOT, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                      stderr=subprocess.DEVNULL, bufsize=0, env=env)
        head = self._proc.stdout.readline().decode("utf-8", "replace").split()
        if not head or head[0] != "READY":
            raise RuntimeError(f"сервер кольца не поднялся: {' '.join(head)}")
        self.n_mag, self.circumference, self.n_pieces = int(head[1]), float(head[2]), int(head[3])
        if getattr(ring, "finish_m", None) is not None:             # открытая линия (порталы)
            self._text("FINISH " + repr(float(ring.finish_m)))
        info = self._text("INFO")
        self.s_in = np.array([float(l.split()[1]) for l in info])
        self.s_out = np.array([float(l.split()[2]) for l in info])
        if getattr(ring, "finish_m", None) is not None:
            self.circumference = float(self.s_out[-1]) + float(ring.finish_m)
        self.kinds = [l.split()[4] if l.split()[4] != "-" else "" for l in info]
        self.names = [l.split()[5] for l in info]

    # ---- протокол ---------------------------------------------------------------------------------
    def _watch(self):
        """Сторож: таймер, убивающий процесс через timeout с, если команда зависла (защита ансамбля
        от патологичной машины — убитый процесс даёт EOF, чтение падает, ансамбль метит машину неустойчивой).
        Возврат таймера (его .cancel() по завершении команды) или None, если таймаут не задан."""
        if not self.timeout:
            return None
        import threading
        t = threading.Timer(self.timeout, lambda p=self._proc: p.kill())
        t.daemon = True; t.start()
        return t

    def _send(self, line, payload=None):
        payload = b"" if payload is None else np.ascontiguousarray(payload, dtype="<f8").tobytes()
        self._proc.stdin.write(line.encode() + b"\n" + payload); self._proc.stdin.flush()
        head = self._proc.stdout.readline().decode("utf-8", "replace").split()
        if not head or head[0] != "OK":
            raise RuntimeError(f"сервер кольца: {' '.join(head)}")
        return int(head[1])

    def _doubles(self, line, payload):
        w = self._watch()
        try:
            m = self._send(line, payload)
            need = m * 8; buf = bytearray()
            while len(buf) < need:
                chunk = self._proc.stdout.read(need - len(buf))
                if not chunk:
                    raise RuntimeError("сервер кольца оборвал ответ")
                buf += chunk
        finally:
            if w:
                w.cancel()
        return np.frombuffer(bytes(buf), dtype="<f8")

    def _text(self, line):
        w = self._watch()
        try:
            k = self._send(line)
            out = [self._proc.stdout.readline().decode("utf-8", "replace").rstrip("\n") for _ in range(k)]
        finally:
            if w:
                w.cancel()
        return out

    # ---- операции ---------------------------------------------------------------------------------
    def cmd(self, cmd, j, v):
        if cmd.startswith("PARAM:"):                                 # параметр элемента транзитно (ручки, отклик)
            self._text(f"PARAMT {int(j)} {cmd[6:]} {float(v)!r}")
            return
        self._text(f"{cmd} {j} {v!r}")

    def reset(self):
        self._text("RESET")

    def rf(self, on, volt, harm, phase, freq):
        self._text(f"RF {1 if on else 0} {float(volt)!r} {float(harm)!r} {float(phase)!r} {float(freq)!r}")

    def rf_harm(self, n, volt, phase):
        self._text(f"RFH {float(n)!r} {float(volt)!r} {float(phase)!r}")

    def rf_ideal(self, on, delta):
        self._text(f"RFIDEAL {1 if on else 0} {float(delta)!r}")

    def edge_order(self, k):
        self._text(f"EDGE {int(k)}")

    def cavity(self, cid, v, ph, h, freq_hz=None):
        f = lambda x: "nan" if x is None else repr(float(x))
        self._text(f"CAV {cid} {f(v)} {f(ph)} {f(h)} {f(freq_hz)}")

    def cavity_error(self, cid, dz, yaw, pitch, field):
        self._text(f"CAVERR {cid} {float(dz)!r} {float(yaw)!r} {float(pitch)!r} {float(field)!r}")

    def param(self, j, key, v):
        self._text(f"PARAM {int(j)} {key} {float(v)!r}")

    def finish(self, d):
        self._text("FINISH " + ("nan" if d is None else repr(float(d))))

    def energy(self, mev):
        self._text(f"ENERGY {float(mev)!r}")

    def particle(self, mass_mev, charge):
        self._text(f"PARTICLE {float(mass_mev)!r} {float(charge)!r}")

    def kickers(self, tup):
        """Команда PULSES: n строк «id shape D rise θx θy delay period cx cy cz nx ny nz [aj tj seed nw]», за строкой
        с nw > 0 — nw чисел плоского сигнала двоично."""
        body = b""
        for t in tup:
            ext = list(t[14]) if len(t) > 14 else []
            line = " ".join([str(t[0]).replace(" ", "_")] + [repr(int(t[1]))] + [repr(float(v)) for v in t[2:14]])
            if ext:
                wave = ext[3:]
                line += f" {float(ext[0])!r} {float(ext[1])!r} {float(ext[2])!r} {len(wave)}"
            body += (line + "\n").encode()
            if ext and len(ext) > 3:
                body += np.ascontiguousarray(ext[3:], dtype="<f8").tobytes()
        w = self._watch()
        try:
            self._proc.stdin.write(f"PULSES {len(tup)}\n".encode() + body); self._proc.stdin.flush()
            head = self._proc.stdout.readline().decode("utf-8", "replace").split()
            if not head or head[0] != "OK":
                raise RuntimeError(f"сервер кольца: {' '.join(head)}")
        finally:
            if w:
                w.cancel()

    def kickmap(self, j, tables, nslice):
        """Команда KMAP j nx ny nslice has1 + двоичные x, y, kx, ky [kx1, ky1] (tables=None — снять)."""
        if tables is None:
            self._text(f"KMAP {int(j)} 0 0 0 0")
            return
        x, y, kx, ky, kx1, ky1 = tables
        h1 = kx1 is not None
        parts = [x, y, np.ravel(kx), np.ravel(ky)] + ([np.ravel(kx1), np.ravel(ky1)] if h1 else [])
        pay = np.concatenate([np.asarray(a, float) for a in parts])
        w = self._watch()
        try:
            self._send(f"KMAP {int(j)} {len(x)} {len(y)} {int(nslice)} {1 if h1 else 0}", pay)
        finally:
            if w:
                w.cancel()

    def rf_mod(self, phase, amp):
        """Команда RFMOD np na + плоские сигналы фазы и амплитуды (0 0 — снять)."""
        pay = np.concatenate([np.asarray(phase, float), np.asarray(amp, float)])
        w = self._watch()
        try:
            self._send(f"RFMOD {len(phase)} {len(amp)}", pay if len(pay) else None)
        finally:
            if w:
                w.cancel()

    def track(self, a, n_turns, turn0=0):
        return self._doubles(f"TRACK {len(a)} {_i32(n_turns, 'n_turns')} {_i32(turn0, 'turn0')}", a).reshape(len(a), 6)

    def track_tbt(self, a, n_turns, lim, turn0=0):
        return self._doubles(f"TBT {len(a)} {_i32(n_turns, 'n_turns')} {lim!r} {_i32(turn0, 'turn0')}", a).reshape(len(a), int(n_turns) + 1, 6)

    def track_elements(self, a, turn0=0):
        return self._doubles(f"ELEM {len(a)} {_i32(turn0, 'turn0')}", a).reshape(len(a), self.n_mag + 1, 6)

    def track_loss(self, a, n_turns, lim, turn0=0):
        return self._doubles(f"LOSS {len(a)} {_i32(n_turns, 'n_turns')} {lim!r} {_i32(turn0, 'turn0')}", a).reshape(len(a), 11)

    def track_bpm(self, a, n_turns, rows, turn0=0):
        k = len(rows)
        pay = np.concatenate([np.asarray(rows, float), np.ascontiguousarray(a, float).ravel()])
        return self._doubles(f"BPMTBT {len(a)} {_i32(n_turns, 'n_turns')} {k} {_i32(turn0, 'turn0')}", pay).reshape(len(a), int(n_turns), k, 6)

    def track_bpm_moments(self, a, n_turns, rows, turn0=0):
        k = len(rows)
        pay = np.concatenate([np.asarray(rows, float), np.ascontiguousarray(a, float).ravel()])
        return self._doubles(f"BPMMOM {len(a)} {_i32(n_turns, 'n_turns')} {k} {_i32(turn0, 'turn0')}", pay).reshape(int(n_turns), k, 28)

    def track_accum(self, a, n_turns, rows, tbt_rows, what, every, lim, turn0, ref_mode, ref, rot, sch):
        """Команда ACCUM (шапка src/matrix_ring_serve.h): строки расписания текстом, остальное двоично; ответ —
        (потери (n, 11), суммы (|rows|, W), опорная точка (n_mag+1, 2), TbT (turns, |tbt|, 3))."""
        names, js, ids, lens, vals = sch
        n, k, nt, nr = len(a), len(rows), len(tbt_rows), self.n_mag + 1
        T = max(int(n_turns), 0)
        line = (f"ACCUM {n} {_i32(n_turns, 'n_turns')} {k} {nt} {int(what)} {_i32(every, 'every')} {float(lim)!r} "
                f"{_i32(turn0, 'turn0')} {int(ref_mode)} {len(rot)} {len(names)}")
        if names:
            line += "\n" + "\n".join(f"{nm} {int(j)} {cid} {int(L)}" for nm, j, cid, L in zip(names, js, ids, lens))
        pay = np.concatenate([np.asarray(rows, float), np.asarray(tbt_rows, float), np.asarray(rot, float),
                              np.asarray(ref, float) if int(ref_mode) == 2 else np.zeros(0),
                              np.asarray(vals, float), np.ascontiguousarray(a, float).ravel()])
        flat = self._doubles(line, pay if pay.size else None)
        W = ACCUM_WIDTH[int(what)]
        c = np.cumsum([0, n * 11, k * W, nr * 2, T * nt * 3])
        if flat.size != c[-1]:
            raise RuntimeError("ACCUM: раскладка ответа ядра и Python разошлась")
        return (flat[c[0]:c[1]].reshape(n, 11), flat[c[1]:c[2]].reshape(k, W), flat[c[2]:c[3]].reshape(nr, 2),
                flat[c[3]:c[4]].reshape(T, nt, 3))

    def apertures(self, arr):
        a = np.ascontiguousarray(arr, dtype="<f8").reshape(-1, 5)
        self._text_payload(f"APERTURES {len(a)}", a)

    def _text_payload(self, line, payload):
        w = self._watch()
        try:
            self._send(line, payload)
        finally:
            if w:
                w.cancel()

    def track_pieces(self, a):
        # число срезов — по ответу: BSCALE 0 (полюс ИД — не изгиб) и NSL меняют его после READY
        out = self._doubles(f"PIECES {len(a)}", a)
        return out.reshape(len(a), -1, 6) if len(a) else out.reshape(0, self.n_pieces + 1, 6)

    def piece_meta(self):
        out = []
        for l in self._text("PIECEMETA"):
            v = l.split()
            out.append((int(v[0]), v[1] == "1", v[2] == "1", *map(float, v[3:8])))
        return out

    def junction(self, a, fr):
        m = self._send(f"JUNCTION {len(a)}", np.concatenate([fr, a.ravel()]))
        buf = bytearray()
        while len(buf) < m * 8:
            chunk = self._proc.stdout.read(m * 8 - len(buf))
            if not chunk:
                raise RuntimeError("сервер кольца оборвал ответ")
            buf += chunk
        return np.frombuffer(bytes(buf), dtype="<f8").reshape(len(a), 6)

    def describe(self):
        return parse_describe(self._doubles("DESCRIBE", None), self.n_mag)

    def multipoles(self):
        return parse_multipoles(self._doubles("MPOLES", None), self.n_mag)

    def analytic(self, what, payload):
        """Команда ANALYTIC: линейная аналитика ядра (src/analytic_linear.h) — плоский ответ, разбор в ring_matrix."""
        pay = np.ascontiguousarray(payload, dtype=float)
        return self._doubles(f"ANALYTIC {int(what)} {pay.size}", pay if pay.size else None)

    def analytic_map(self, payload):
        """Команда ANMAP: отображение оборота рядами (src/analytic_map.h) — плоский ответ, разбор в ring_map."""
        pay = np.ascontiguousarray(payload, dtype=float)
        return self._doubles(f"ANMAP {pay.size}", pay if pay.size else None)

    def fresh_copy(self, ring):
        return _PipeBackend(ring)

    def close(self):
        p = getattr(self, "_proc", None)
        if p and p.poll() is None:
            try:
                p.stdin.write(b"QUIT\n"); p.stdin.flush(); p.wait(timeout=5)
            except Exception:
                p.kill()
        self._proc = None


class _ExtBackend:
    """Модуль расширения synchrotronsim._engine в процессе Python (synchrotronsim.engine.ExtRing)."""
    kind = "ext"
    _CMD = {"KICK": "kick", "VKICK": "vkick", "YAW": "yaw", "DK": "dk", "DKV": "dkv", "DSK": "dsk",
            "DK2": "dk2", "DK3": "dk3", "BSCALE": "bscale", "FSE": "fse"}

    def __init__(self, ring=None, _ext=None):
        from synchrotronsim.engine import ExtRing
        self.x = _ext if _ext is not None else ExtRing(
            lattice=ring.lattice, start_before_first_m=ring.lead, sr=ring.sr, isr=ring.isr,
            rf=dict(ring.rf) if ring.rf else None, design_mev=ring.design_mev, nsl=ring.nsl, order=ring.order,
            seed=ring.seed, ws=ring.ws, nsl_dev=dict(ring.nsl_dev), machine=ring.machine,
            apertures="db" if _is_db(ring.apertures_spec) else None,     # явные камеры шлёт CppRing._start
            finish_m=getattr(ring, "finish_m", None), nsl_el=dict(getattr(ring, "nsl_el", None) or {}))
        # кикеры шлёт CppRing._start (общий путь обоих бэкендов и копий)
        x = self.x
        self.n_mag, self.circumference, self.n_pieces = x.n_mag, x.circumference, x.n_pieces
        self.s_in, self.s_out, self.kinds, self.names = x.s_in, x.s_out, list(x.kinds), list(x.names)

    def cmd(self, cmd, j, v):
        if cmd.startswith("PARAM:"):                                 # параметр элемента транзитно (ручки, отклик)
            self.x._r.set_param_live(int(j), cmd[6:], float(v))
            return
        c = MISALIGN.get(cmd)
        if c is not None:                                            # живое рассогласование DX…DROLL
            self.x._r.misalign(int(j), c, float(v))
            return
        mp = mp_cmd(cmd)
        if mp is not None:                                           # мультиполь DMN<n>/DMS<n>
            self.x._r.dmp(int(j), mp[0], mp[1], float(v))
            return
        getattr(self.x._r, self._CMD[cmd])(int(j), float(v))

    def reset(self):
        self.x.reset()

    def rf(self, on, volt, harm, phase, freq):
        self.x._r.set_rf(bool(on), float(volt), float(harm), float(phase), float(freq))

    def rf_harm(self, n, volt, phase):
        self.x._r.set_rf_harm(float(n), float(volt), float(phase))

    def rf_ideal(self, on, delta):
        self.x._r.set_rf_ideal(bool(on), float(delta))

    def edge_order(self, k):
        self.x._r.set_edge_order(int(k))

    def cavity(self, cid, v, ph, h, freq_hz=None):
        nan = float("nan")
        self.x._r.set_cavity(str(cid), nan if v is None else float(v), nan if ph is None else float(ph),
                             nan if h is None else float(h),
                             nan if freq_hz is None else float(freq_hz))

    def cavity_error(self, cid, dz, yaw, pitch, field):
        self.x._r.set_cavity_error(str(cid), float(dz), float(yaw), float(pitch), float(field))

    def param(self, j, key, v):
        self.x._r.set_param(int(j), str(key), float(v))

    def finish(self, d):
        self.x._r.set_finish(float("nan") if d is None else float(d))

    def energy(self, mev):
        self.x.set_energy(float(mev))

    def particle(self, mass_mev, charge):
        self.x._r.set_particle(float(mass_mev), float(charge))

    def kickers(self, tup):
        self.x._r.set_kickers(tup)

    def rf_mod(self, phase, amp):
        self.x._r.set_rf_mod(list(phase), list(amp))

    def kickmap(self, j, tables, nslice):
        if tables is None:
            self.x._r.set_kickmap(int(j), [], [], [], [], [], [], 1)
            return
        x, y, kx, ky, kx1, ky1 = tables
        f = lambda a: [] if a is None else np.ravel(np.asarray(a, float)).tolist()
        self.x._r.set_kickmap(int(j), f(x), f(y), f(kx), f(ky), f(kx1), f(ky1), int(nslice))

    def apertures(self, arr):
        self.x._r.set_apertures(np.ascontiguousarray(arr, dtype=float).reshape(-1, 5))

    def track_loss(self, a, n_turns, lim, turn0=0):
        return self.x._r.track_loss(a, int(n_turns), float(lim), int(turn0))

    def track(self, a, n_turns, turn0=0):
        return self.x.track(a, n_turns, turn0)

    def track_tbt(self, a, n_turns, lim, turn0=0):
        return self.x.track_tbt(a, n_turns, lim, turn0)

    def track_tbt_from(self, a, k, n_turns, lim, t0, turn0=0):
        return self.x.track_tbt_from(a, k, n_turns, lim, t0, turn0)

    def track_elements(self, a, turn0=0):
        return self.x.track_elements(a, turn0)

    def track_bpm(self, a, n_turns, rows, turn0=0):
        return self.x._r.track_bpm(a, int(n_turns), [int(v) for v in rows], int(turn0))

    def track_bpm_moments(self, a, n_turns, rows, turn0=0):
        return self.x._r.track_bpm_moments(a, int(n_turns), [int(v) for v in rows], int(turn0))

    def track_accum(self, a, n_turns, rows, tbt_rows, what, every, lim, turn0, ref_mode, ref, rot, sch):
        names, js, ids, lens, vals = sch
        f = lambda v: np.ascontiguousarray(np.asarray(v, float).ravel())
        return self.x._r.track_accum(a, int(n_turns), [int(v) for v in rows], [int(v) for v in tbt_rows], int(what),
                                     int(every), float(lim), int(turn0), int(ref_mode), f(ref), f(rot), list(names),
                                     [int(v) for v in js], list(ids), [int(v) for v in lens], f(vals))

    def track_pieces(self, a):
        return self.x.track_pieces(a)

    def piece_meta(self):
        return self.x.piece_meta()

    def junction(self, a, fr):
        return self.x.junction(a, fr[:12], fr[12:])

    def describe(self):
        return parse_describe(self.x._r.describe_flat(), self.n_mag)

    def multipoles(self):
        return parse_multipoles(self.x._r.multipoles_flat(), self.n_mag)

    def analytic(self, what, payload):
        return self.x.analytic(what, payload)

    def analytic_map(self, payload):
        return self.x.analytic_map(payload)

    def fresh_copy(self, ring):
        """Новое кольцо той же конфигурации без возмущений: клон + откат к свежему (без сборки, ~30 мс)."""
        c = self.x.clone(); c.reset()
        return _ExtBackend(_ext=c)

    def close(self):
        self.x = None


def _is_db(spec):
    return isinstance(spec, str) and spec == "db"


class CppRing:
    label = "SynchrotronSim"

    def __init__(self, lattice=1, start_before_first_m=None, settings=None, sr=False, isr=False, rf=None,
                 design_mev=6000.0, nsl=None, order=None, seed=12345, ws=None, timeout=None, nsl_dev=None,
                 backend=None, machine=None, radiation=None, kickers=None, apertures="db", rf_mod=None,
                 edge_order=1, finish_m=None, twiss0=None, orbit0=None, particle=None, nsl_el=None):
        self.backend = choose_backend(backend, timeout)   # "ext" (в процессе) | "pipe" (сервер) — см. шапку
        dn, do = _default_slices()
        # машина (synchrotronsim.model.Machine): готовый документ — ядро ext строится из него, таблиц не читает;
        # None — по номеру решётки из таблиц (ws ⇒ overlay), как раньше
        if machine is not None and self.backend == "pipe" and str(machine.source).startswith("document:"):
            raise ValueError("CppRing: бэкенд pipe (сервер) читает таблицы сам; машина из документа — только ext")
        if machine is not None and self.backend == "pipe":
            # сервер строит решётку из таблиц ws по номеру: машина допустима, только если она и есть эти таблицы
            # (source — папка таблиц ws), иначе молча трекалась бы другая решётка БД с тем же номером
            from synchrotronsim.db import Repository
            rp = Repository(overlay=ws)
            want = os.path.normcase(os.path.abspath(rp.overlay_dir or rp.tables_dir))
            src = str(getattr(machine, "source", "") or "")
            if not (src and os.path.isdir(src) and os.path.normcase(os.path.abspath(src)) == want):
                raise ValueError(f"CppRing: бэкенд pipe читает таблицы {want} сам, а машина — из {src or '?'}; "
                                 "машина из памяти (конструктор, правки) — только backend='ext'")
        self.lattice = int(machine.lattice_id) if machine is not None else int(lattice)
        self._machine = machine
        # открытая линия (порталы): старт в start_before_first_m перед первым магнитом, финиш в finish_m за последним;
        # не заданы — из паспорта машины (MachineMeta.start_m/finish_m, конструктор решётки), иначе кольцо
        meta = getattr(machine, "meta", None) if machine is not None else None
        if start_before_first_m is None and meta is not None and getattr(meta, "start_m", None) is not None:
            start_before_first_m = float(meta.start_m)
        if finish_m is None and meta is not None and getattr(meta, "finish_m", None) is not None:
            finish_m = float(meta.finish_m)
        if finish_m is not None and start_before_first_m is None:
            raise ValueError("открытая линия (finish_m): задайте и start_before_first_m — расстояние до первого магнита")
        self.lead = start_before_first_m
        self.finish_m = None if finish_m is None else float(finish_m)
        # линия: начальные функции Твисса {beta_x, alpha_x, beta_y, alpha_y[, eta_x, eta_xp, eta_y, eta_yp]} и вход
        # пучка (6 координат у старта) — опорные для оптики/откликов вместо периодического решения кольца
        self.twiss0 = dict(twiss0) if twiss0 else None
        self.orbit0 = None if orbit0 is None else np.array(orbit0, float).reshape(6)
        from synchrotronsim.modes import radiation_flags
        sr, isr = radiation_flags(radiation, sr, isr)                # radiation=off|mean|quantum — вместо флагов
        self.sr, self.isr, self.rf, self.design_mev = bool(sr or isr), bool(isr), rf, float(design_mev)
        # частица пучка (synchrotronsim.particles): аргумент → паспорт машины (MachineMeta.particle) → электрон
        from synchrotronsim import particles as _pt
        if particle is None and meta is not None and getattr(meta, "particle", None):
            particle = meta.particle
        self.particle = _pt.get(particle)
        self.kickers = list(kickers or [])                           # импульсные кикеры опыта (переживают RESET)
        if int(edge_order) not in (1, 2):
            raise ValueError("edge_order: 1 (линза, как elegant) или 2 (+ TRANSPORT 2-го порядка)")
        self.edge_order = int(edge_order)                            # порядок граней изгибов (переживает RESET)
        self._kmaps = {}                                             # кик-карты ИД {j: (таблицы в рад, nslice)}
        self.rf_mod = tuple(rf_mod) if rf_mod else (None, None)      # модуляция ВЧ (фаза, амплитуда): waveforms.Wave
        if any(w is not None for w in self.rf_mod) and not rf:
            raise ValueError("CppRing: модуляция ВЧ без ВЧ (rf=None)")
        if not (_is_db(apertures) or apertures is None):             # камеры: "db" | None | массив (n, 5)
            apertures = np.ascontiguousarray(np.asarray(apertures, float).reshape(-1, 5))
        self.apertures_spec = apertures
        self.nsl = int(nsl or dn); self.order = int(order or do); self.seed = int(seed)
        # срезы сектор/кик-тела по типу устройства {device_type_id: n} (env SS_NSL_DEV у C++ и Python-описания);
        # не задано — как у Python-эталона: из окружения SS_NSL_DEV (по умолчанию пусто — всё как было)
        if nsl_dev is None:
            nsl_dev = dict(t.split("=", 1) for t in (os.environ.get("SS_NSL_DEV") or "").split(",") if "=" in t)
        self.nsl_dev = {}
        for k, v in nsl_dev.items():
            try:
                n = int(v)
            except (TypeError, ValueError):
                continue
            if k and n > 0:
                self.nsl_dev[str(k)] = n
        # срезы сектор/кик-тела ОТДЕЛЬНЫХ элементов {j: n} поверх nsl/nsl_dev (facility.Model, срезы по адресу):
        # часть свежего кольца (переживают RESET, копии наследуют); только бэкенд ext
        from synchrotronsim.engine import _nsl_el_from
        self.nsl_el = _nsl_el_from(nsl_el)
        if self.nsl_el and self.backend != "ext":
            raise ValueError("CppRing: срезы отдельных элементов (nsl_el) — только бэкенд ext")
        self.ws = ws                            # путь к workspace с ВОЗМУЩЁННОЙ решёткой (ансамбли ошибок); None — обычная БД
        self.timeout = timeout                  # сторож: команда дольше timeout с → убить процесс (защита от зависаний)
        self.settings = settings
        self._perturb = []                      # базовые [(cmd, j, value)] — with_*/perturbed: переживают RESET
        self._transient = []                    # транзитные — от последнего apply_perturb
        self._py = None
        self.rf_cavities = self._cavity_key() if rf else ()      # резонаторы установки — для отпечатка кэша откликов
        self._start()
        self._apply_machine_kickmaps()

    def _apply_machine_kickmaps(self):
        """Кик-карты ИД машины (Machine.kickmaps, таблица kick_maps) — на свои элементы (как set_kickmap). Машина БД
        грузится, только если в таблицах есть карты этой решётки."""
        M = self._machine
        if M is None:
            from synchrotronsim.db import Repository
            t = Repository(overlay=self.ws).table("kick_maps", required=False)
            if not t.where("lattice_id", str(self.lattice)):
                return
            M = self.machine
        specs = getattr(M, "kickmaps", ()) or ()
        if not specs:
            return
        j_of = {}
        for j in range(len(M.elements)):
            for iid in M.instances.instance_id[M.elements.members(j)]:
                j_of[str(iid)] = j
        for sp in specs:
            self.set_kickmap(j_of[sp.instance_id], sp.kickmap(), sp.nslice)

    @property
    def machine(self):
        """Машина этого кольца (Machine): заданная при создании или из таблиц по номеру решётки (ws ⇒ overlay)."""
        if self._machine is None:
            from synchrotronsim.db import Repository
            self._machine = Repository(overlay=self.ws).machine(self.lattice)
        return self._machine

    def _cavity_key(self):
        """Резонаторы машины (id, точка, нормаль, доля) — для отпечатка кэша откликов; () — нет."""
        return tuple((c.cavity_id, *(repr(float(v)) for v in c.point), *(repr(float(v)) for v in c.normal),
                      repr(float(c.volt_share))) for c in self.machine.cavities)

    # ---- бэкенд ядра (ext — в процессе, pipe — сервер) ---------------------------------------------
    def _start(self):
        parent = self.__dict__.pop("_be_parent", None)          # копия (_spawn): бэкенд родителя — шаблон
        if parent is not None and parent.kind == self.backend:
            self._be = parent.fresh_copy(self)
        elif self.backend == "ext":
            self._be = _ExtBackend(self)
        else:
            self._be = _PipeBackend(self)
        be = self._be
        pt_ = getattr(self, "particle", None)
        if pt_ is not None and not (pt_.mass_mev == MC2_MEV and pt_.charge == -1.0):   # не электрон — PARTICLE
            be.particle(pt_.mass_mev, pt_.charge)
        self.n_mag, self.circumference, self.n_pieces = be.n_mag, be.circumference, be.n_pieces
        self.s_in, self.s_out, self.kinds, self.names = be.s_in, be.s_out, list(be.kinds), list(be.names)
        if self.rf and float(self.rf.get("freq_hz") or 0.0) > 0:     # расстроенный ВЧ: частота — командой RF
            self._send_rf()
        if self.rf and float(self.rf.get("harm_n") or 0.0) > 0:      # двойная ВЧ: гармонический резонатор — RFH
            self._send_rf_harm()
        if self.rf and self.rf.get("ideal_delta") is not None:       # идеальный ВЧ: δ после резонатора — RFIDEAL
            self._be.rf_ideal(True, float(self.rf["ideal_delta"]))
        if getattr(self, "edge_order", 1) != 1:                      # грани изгибов 2-го порядка — EDGE
            self._be.edge_order(self.edge_order)
        self._kmaps = dict(getattr(self, "_kmaps", {}))
        self._kmaps_pending = dict(self._kmaps)                      # кик-карты — после базовых возмущений (BSCALE)
        if self.kickers:
            self._send_kickers()
        cav_over = dict(getattr(self, "_cav_over", {}) or {})
        cav_freq = dict(getattr(self, "_cav_freq", {}) or {})
        for cid in sorted(set(cav_over) | set(cav_freq)):             # свои параметры резонаторов
            v, ph, h = cav_over.get(cid, (None, None, None))
            self._be.cavity(cid, v, ph, h, cav_freq.get(cid))
        for cid, e in dict(getattr(self, "_cav_err", {})).items():           # неточности резонаторов
            self._be.cavity_error(cid, *e)
        for (j, key), v in dict(getattr(self, "_param_over", {})).items():   # параметры элементов на ходу
            self._be.param(j, key, v)
        if any(w is not None for w in self.rf_mod):
            self._send_rf_mod()
        if not _is_db(self.apertures_spec):                          # явные камеры или None («снять») — обоим бэкендам
            from synchrotronsim.apertures import as_array
            self._be.apertures(as_array(self.apertures_spec, self.n_mag))
        self._replay(self._perturb + self._transient)
        for j, (tables, ns) in getattr(self, "_kmaps_pending", {}).items():   # кик-карты — после BSCALE полюсов
            self._be.kickmap(j, tables, ns)
        self._kmaps_pending = {}
        _LIVE.add(self)

    def _send_kickers(self):
        from synchrotronsim.modes import kicker_tuples
        self._be.kickers(kicker_tuples(self.kickers))

    def set_kickmap(self, j, km, nslice=1):
        """Кик-карта ИД (synchrotronsim.kickmap.KickMap, Т²·м² / Т·м) на магните j — элементе без поля (полюса ИД
        сперва выключить: set_base/apply_perturb bscales=[(j, 0.0)]). Удар нормируется на опорную энергию кольца,
        как pyAT IdTablePass: Δpx = K/((Bρ)²(1+δ)) + K1/Bρ. nslice — число ударов по длине элемента. Переживает
        RESET и копии кольца. Карта действует, только пока у магнита нет поля: если базовые возмущения заменить
        без BSCALE 0 (полюс снова изгиб), магнит идёт своим телом, а карта ждёт. Возврат self."""
        kx, ky, k1x, k1y = km.scaled(self.design_mev, getattr(self, "particle", None))
        tables = (np.asarray(km.x, float), np.asarray(km.y, float), kx, ky, k1x, k1y)
        self._be.kickmap(int(j), tables, int(nslice))
        self._kmaps[int(j)] = (tables, int(nslice))
        self._py = None
        return self

    def cavities(self):
        """Резонаторы машины с ДЕЙСТВУЮЩИМИ параметрами: [{id, share, volt_mv, phase_deg, harmonic, freq_hz, own}] —
        свои (set_cavity / таблица) или общие ВЧ кольца (V·доля, φ, h, частота по общей ВЧ и кратности)."""
        rf = self.rf or {}
        main_h = float(rf.get("harmonic", 0.0) or 0.0)
        f_rf = float(self.rf_frequency()) if self.rf else 0.0
        out = []
        for c in getattr(self.machine, "cavities", ()):
            v, ph, h = getattr(self, "_cav_over", {}).get(c.cavity_id, (c.volt_mv, c.phase_deg, c.harmonic))
            f = getattr(self, "_cav_freq", {}).get(c.cavity_id)
            h_eff = float(rf.get("harmonic", 0.0)) if h is None else float(h)
            h_nom = (c.harmonic if c.harmonic is not None else main_h)
            freq_nom = f_rf * float(h_nom) / main_h if main_h > 0 else 0.0
            out.append(dict(id=c.cavity_id, share=float(c.volt_share),
                            volt_mv=float(rf.get("volt_mv", 0.0)) * float(c.volt_share) if v is None else float(v),
                            phase_deg=float(rf.get("phase_deg", 0.0)) if ph is None else float(ph),
                            harmonic=h_eff,
                            freq_hz=freq_nom if f is None else float(f),
                            own=any(x is not None for x in (v, ph, h, f)),
                            crab_deg=getattr(c, "crab_deg", None)))
        return out

    def set_cavity(self, cavity_id, volt_mv=..., phase_deg=..., harmonic=..., freq_hz=...):
        """Свои параметры резонатора cavity_id на ходу: напряжение (МВ), фаза (°), кратность, частота (Гц);
        ... — оставить как есть, None — вернуть общий ВЧ / частоту по кратности. Переживает RESET и копии."""
        ids = [c.cavity_id for c in getattr(self.machine, "cavities", ())]
        if str(cavity_id) not in ids:
            raise ValueError(f"нет резонатора {cavity_id} (есть: {', '.join(ids) or 'нет'})")
        if not self.rf:
            raise ValueError("set_cavity: кольцо без ВЧ (rf=None)")
        cid = str(cavity_id)
        m = {c.cavity_id: c for c in self.machine.cavities}[cid]
        old = getattr(self, "_cav_over", {}).get(cid, (m.volt_mv, m.phase_deg, m.harmonic))
        new = tuple(o if x is ... else x for o, x in zip(old, (volt_mv, phase_deg, harmonic)))
        f_old = getattr(self, "_cav_freq", {}).get(cid)
        f_new = f_old if freq_hz is ... else (None if freq_hz is None else float(freq_hz))
        self._be.cavity(cid, new[0], new[1], new[2], f_new)
        self._cav_over = dict(getattr(self, "_cav_over", {}), **{cid: new})
        cf = dict(getattr(self, "_cav_freq", {}))
        if f_new is None:
            cf.pop(cid, None)
        else:
            cf[cid] = f_new
        self._cav_freq = cf
        self._py = None
        return self

    def set_cavity_error(self, cavity_id, dz=0.0, dyaw=0.0, dpitch=0.0, field=0.0):
        """Неточности резонатора cavity_id (команда ядра CAVERR; «задать», все нули — снять): dz — резонатор стоит
        на dz м дальше по ходу пучка (узел пути сдвинут, фаза выставлена по номинальному месту ⇒ ошибка фазы
        360°·h·dz/C_RF); dyaw, dpitch — поворот оси резонатора в его рамке (рыскание вокруг вертикали — ось к +x при
        dyaw > 0, тангаж вокруг поперечной — положительный опускает ось; порядок поз магнитов), рад: энергия ×n_a,
        удар Δpx = Δδ·n_x/n_a, Δpy = Δδ·n_y/n_a (Δδ — изменение δ в резонаторе; у идеального — delta − δ_до);
        field — напряжение V·(1 + field). Тонкий резонатор: сдвиги поперёк и крен не действуют (их здесь нет).
        Краб-резонатор и резонатор в плоскости наблюдения — ошибка. Действует при включённом ВЧ; переживает RESET
        и копии. Возврат self."""
        cid = str(cavity_id)
        cs = {c.cavity_id: c for c in getattr(self.machine, "cavities", ())}
        if cid not in cs:
            raise ValueError(f"нет резонатора {cavity_id} (есть: {', '.join(cs) or 'нет'})")
        e = (float(dz), float(dyaw), float(dpitch), float(field))
        if not all(math.isfinite(v) for v in e):
            raise ValueError(f"set_cavity_error {cid}: неточности — конечные числа, а не {e}")
        if any(e) and getattr(cs[cid], "crab_deg", None) is not None:
            raise ValueError(f"set_cavity_error {cid}: краб-резонатор — неточности не поддержаны")
        self._be.cavity_error(cid, *e)
        d = dict(getattr(self, "_cav_err", {}))
        if any(e):
            d[cid] = e
        else:
            d.pop(cid, None)
        self._cav_err = d
        self._py = None
        return self

    def cavity_errors(self):
        """Заданные неточности резонаторов: {id: (dz, dyaw, dpitch, field)} (set_cavity_error)."""
        return dict(getattr(self, "_cav_err", {}))

    def set_param(self, j, key, value):
        """Параметр элемента j на ходу — ключи ядра (src/matrix_core.h Element::setParam): Bs — поле соленоида, Тл;
        fringe — края квадруполя 0…3; C1…C6, R11…R66, T111…T666 — матричный элемент. Переживает RESET и копии;
        аналитика (ring_matrix, ring_map) видит новое значение. Возврат self."""
        j = int(j)
        if not 0 <= j < self.n_mag:
            raise ValueError(f"set_param: нет магнита #{j} (магнитов {self.n_mag})")
        self._be.param(j, str(key), float(value))
        d = dict(getattr(self, "_param_over", {}))
        d[(j, str(key))] = float(value)
        self._param_over = d
        self._py = None
        return self

    def element_params(self, j=None):
        """Параметры элемента j (или список по всем): из машины (element_params) + заданные на ходу (set_param)."""
        base = (self.machine.element_param_dicts() if hasattr(self.machine, "element_param_dicts")
                else [{} for _ in range(self.n_mag)])
        out = [dict(d) for d in base]
        for (jj, k), v in getattr(self, "_param_over", {}).items():
            out[jj][k] = v
        for cmd, jj, v in list(self._perturb) + list(self._transient):   # транзитные PARAM:<ключ> (ручки, отклик)
            if str(cmd).startswith("PARAM:"):
                out[int(jj)][str(cmd)[6:]] = float(v)
        return out if j is None else out[int(j)]

    def set_energy(self, mev):
        """Опорная энергия на ходу — импульс p0c, МэВ, как у ядра (synchrotronsim.energy; подъём энергии —
        synchrotronsim.ramp): СИ изгибов, удар ВЧ, β(δ) часов и
        кикеров следуют E; поля магнитов нормированы на опорную жёсткость (идеальное слежение — рассогласование
        задаётся возмущениями). Кик-карты ИД (поле постоянно) пересчитываются на новую жёсткость: K/(Bρ)² и K1/Bρ.
        Переживает RESET и копии. Возврат self."""
        mev = float(mev)
        if not mev > 0.0:
            raise ValueError("set_energy: опорный импульс p0c (МэВ) должен быть > 0")
        p_old, p_new = float(self.design_mev), mev
        self._be.energy(mev)
        self.design_mev = mev
        if self._kmaps:
            r = p_old / p_new
            for j, (tables, ns) in list(self._kmaps.items()):
                x, y, kx, ky, k1x, k1y = tables
                t = (x, y, kx * r * r, ky * r * r, None if k1x is None else k1x * r, None if k1y is None else k1y * r)
                self._be.kickmap(j, t, ns)
                self._kmaps[j] = (t, ns)
        self._py = None
        return self

    def remove_kickmap(self, j):
        self._be.kickmap(int(j), None, 1)
        self._kmaps.pop(int(j), None)
        self._py = None
        return self

    def _send_rf_mod(self):
        from synchrotronsim.modes import rf_mod_flats
        self._be.rf_mod(*rf_mod_flats(*self.rf_mod))

    def set_rf_mod(self, phase=None, amp=None):
        """Модуляция ВЧ на ТОМ ЖЕ кольце: phase — сигнал фазы (градусы, к φ), amp — относительной амплитуды
        (V·(1 + a)); synchrotronsim.waveforms.Wave, None — канал выключен (оба None — снять). Время сигнала —
        абсолютное время опыта T/c (turn0 трек-запросов). Переживает RESET, копии наследуют. Возврат self."""
        if (phase is not None or amp is not None) and not self.rf:
            raise ValueError("set_rf_mod: кольцо построено без ВЧ (rf=None)")
        self.rf_mod = (phase, amp)
        self._send_rf_mod()
        return self

    @property
    def radiation(self):
        """Режим излучения кольца: off | mean | quantum."""
        from synchrotronsim.modes import radiation_mode
        return radiation_mode(self.sr, self.isr)

    def set_apertures(self, apertures):
        """Камеры элементов на ТОМ ЖЕ кольце: (n_mag, 5) — shape (0 нет, 1 эллипс, 2 прямоугольник), ax, ay, dx, dy
        в м; None — снять. Заменяют apertures.csv, переживают RESET, копии наследуют. Возврат self."""
        from synchrotronsim.apertures import as_array
        a = as_array(apertures, self.n_mag)
        self._be.apertures(a)
        self.apertures_spec = a if len(a) else None
        return self

    def aperture_array(self):
        """Текущие камеры элементов (n_mag, 5): правила машины ("db"), явный массив или нули (камер нет)."""
        from synchrotronsim.apertures import for_machine
        spec = self.apertures_spec
        if spec is None:
            return np.zeros((self.n_mag, 5))
        if _is_db(spec):
            return for_machine(self.machine) if self.machine is not None else np.zeros((self.n_mag, 5))
        return np.array(spec, float).reshape(-1, 5)

    def apertures_key(self):
        """Короткий отпечаток камер кольца — для ключей кэшей (ДА, потери): "none" | "db:<sha1>" (правила машины)
        | "arr:<sha1>" (явный массив)."""
        import hashlib
        spec = self.apertures_spec
        if spec is None:
            return "none"
        if _is_db(spec):
            body = repr(sorted((r.match, r.shape, *(repr(float(v)) for v in (r.ax, r.ay, r.dx, r.dy)))
                               for r in (self.machine.apertures or ())))
            return "db:" + hashlib.sha1(body.encode()).hexdigest()[:12]
        return "arr:" + hashlib.sha1(np.ascontiguousarray(spec, float).tobytes()).hexdigest()[:12]

    def track_loss(self, states, n_turns, limit=None, turn0=0):
        """Трек с учётом потерь: dict — final (n, 6; NaN у потерянных), alive, turn (оборот потери, −1 у живых),
        elem (элемент; n_mag — плоскость), where (1 вход, 2 выход, 3 численно, 4 порог limit у плоскости), x, y в
        момент потери и s — место по опорной орбите."""
        from synchrotronsim.apertures import losses
        raw = self._be.track_loss(self._states(states), int(n_turns), float(limit) if limit else 0.0, int(turn0))
        e = self.end_tilt
        if e:                                               # финал на финише линии — в опорной рамке, как track
            raw = np.array(raw, float, copy=True)          # (x, y места потери — в рамке, где сработала камера)
            raw[:, :6] = self._rot_xy(raw[:, :6], math.cos(e), math.sin(e))
        return losses(raw, self.s_in, self.s_out, self.circumference)

    def set_kickers(self, kickers):
        """Импульсные кикеры опыта (список dict, как beam_injection.load_kickers; [] — убрать) на ТОМ ЖЕ кольце:
        удар по абсолютному времени T = turn0·L + t (L — C_RF при ВЧ, иначе периметр), как у трекера опытов.
        Переживают RESET/apply_perturb, копии их наследуют. Возврат self."""
        from synchrotronsim.modes import kicker_tuples
        tup = kicker_tuples(kickers)                                   # проверка формы до отправки
        self._be.kickers(tup)
        self.kickers = list(kickers or [])
        return self

    def _send_rf(self):
        rf = self.rf or {}
        self._be.rf(bool(self.rf), float(rf.get("volt_mv", 0.0)), float(rf.get("harmonic", 0.0)),
                    float(rf.get("phase_deg", 0.0)), float(rf.get("freq_hz") or 0.0))

    def _send_rf_harm(self):
        """Гармонический резонатор (rf: harm_n, harm_volt_mv, harm_phase_deg): ΔE += V_h·sin(φ_h + 2π·n·h·t/C_RF)."""
        rf = self.rf or {}
        n = float(rf.get("harm_n") or 0.0)
        if n and not ("harm_volt_mv" in rf and "harm_phase_deg" in rf):
            raise ValueError("rf: harm_n задан — нужны harm_volt_mv и harm_phase_deg")
        self._be.rf_harm(n, float(rf.get("harm_volt_mv") or 0.0), float(rf.get("harm_phase_deg") or 0.0))

    def set_rf(self, **kw):
        """Сменить параметры ВЧ НА ЛЕТУ (volt_mv/harmonic/phase_deg/freq_hz) на том же кольце, без RESET:
        состояние магнитов и возмущения не трогаются, переживает apply_perturb. freq_hz ≤ 0/None ⇒ f_RF = h·c/C.
        Новый dict (копии кольца со старым rf не задеваются). Возврат self."""
        if not self.rf:
            raise ValueError("set_rf: кольцо построено без ВЧ (rf=None)")
        self.rf = {**self.rf, **kw}
        self._send_rf()
        if any(k.startswith("harm_") for k in kw) or float(self.rf.get("harm_n") or 0.0) > 0:
            self._send_rf_harm()
        if "ideal_delta" in kw:                                       # идеальный ВЧ вкл./выкл. (None — выкл.)
            d = self.rf.get("ideal_delta")
            self._be.rf_ideal(d is not None, float(d or 0.0))
        return self

    def rf_circumference(self):
        """Длина ВЧ-оборота C_RF (м): h·c/f_RF при заданной частоте, иначе периметр."""
        f = float((self.rf or {}).get("freq_hz") or 0.0)
        return self.rf["harmonic"] * 299792458.0 / f if f > 0 else self.rev_length()

    def _mass_charge(self):
        p = getattr(self, "particle", None)
        return (MC2_MEV, -1.0) if p is None else (p.mass_mev, p.charge)

    def rev_length(self):
        """c·T0 опорной частицы, м: периметр у электрона (соглашение β = 1), C/β0 у прочих частиц."""
        m, q = self._mass_charge()
        if m == MC2_MEV and abs(q) == 1.0:
            return self.circumference
        return self.circumference / self.beta(0.0)

    def rf_frequency(self):
        """Текущая частота ВЧ, Гц: заданная freq_hz или h·c/C (резонатор на геометрическом периметре)."""
        f = float((self.rf or {}).get("freq_hz") or 0.0)
        return f if f > 0 else self.rf["harmonic"] * 299792458.0 / self.rev_length()

    def _replay(self, perturb):
        _check_finite(perturb)                       # до первой команды: ядро не остаётся с половиной набора
        for cmd, j, v in perturb:
            self._be.cmd(cmd, j, v)

    def close(self):
        be = self.__dict__.get("_be")
        if be is not None:
            be.close()
        self._be = None

    def __del__(self):
        try:
            self.close()
        except Exception:
            pass

    # ---- интерфейс трекера (как ring_analysis.Ring) -------------------------------------------------
    @staticmethod
    def _states(states):
        a = np.asarray(states, float)
        return np.ascontiguousarray(a.reshape(-1, 6))

    # turn0 — номер первого оборота от начала отсчёта часов импульсных кикеров (без кикеров не влияет)
    def track(self, states, n_turns=1, turn0=0):
        out = self._be.track(self._states(states), int(n_turns), int(turn0))
        if self.end_tilt:                                   # финиш линии — в опорной рамке
            out = self._rot_xy(np.asarray(out, float), math.cos(self.end_tilt), math.sin(self.end_tilt))
        return out

    def track_tbt(self, states, n_turns, limit=None, turn0=0):
        out = self._be.track_tbt(self._states(states), int(n_turns), float(limit) if limit else 0.0, int(turn0))
        return self._finish_to_ref(out, 1)

    def _finish_to_ref(self, Z, k0):
        """Строки Z[:, k0:] — состояния на финише линии → опорная рамка (как track); строки до k0 — старт и прочее."""
        e = self.end_tilt
        if not e:
            return Z
        Z = np.array(Z, float, copy=True)
        Z[:, k0:] = self._rot_xy(Z[:, k0:], math.cos(e), math.sin(e))
        return Z

    # ---- строки в опорной рамке: проектный крен элемента (TILT) снимается -----------------------------------
    @property
    def row_tilt(self):
        """Проектный крен магнитов, рад (Machine.element_tilts: TILT конструктора/.lte; ошибки установки сюда не
        входят). Строки track_elements/track_bpm выдаются в ОПОРНОЙ рамке (как elegant после элемента с TILT): у
        повёрнутого изгиба x — по-прежнему горизонталь опорной орбиты, а не ось изгиба. Нули — без поворота."""
        t = getattr(self, "_row_tilt", None)
        if t is None:
            try:
                t = np.asarray(self.machine.element_tilts(), float)
            except Exception:
                t = np.zeros(self.n_mag)
            if len(t) != self.n_mag:
                t = np.zeros(self.n_mag)
            self._row_tilt = t
        return t

    @property
    def tilt_aware(self) -> bool:
        """Машина знает опорную рамку 3D (столбец tilt: конструктор с TILT/плоскостями поворота)."""
        v = getattr(self, "_tilt_aware", None)
        if v is None:
            try:
                v = getattr(self.machine, "tilts", None) is not None
            except Exception:
                v = False
            self._tilt_aware = v
        return v

    def frame_rolls(self):
        """Скачки опорной рамки (плоскости поворота SROT), рад, n_mag + 1 значений: [j] — перед элементом j (угол
        вокруг оси пучка от опорной рамки на выходе предыдущего элемента, у первого — плоскость старта, до опорной на
        входе элемента j), [n] — хвост: у линии — крен финиша по паспорту (finish_roll), у кольца — от последнего
        элемента до плоскости наблюдения. Нули — у машин без опорной рамки 3D."""
        n = self.n_mag
        out = np.zeros(n + 1)
        if not self.tilt_aware:
            return out
        D = self.describe()
        t = self.row_tilt

        def ref_u(F, psi):
            u, v = np.asarray(F[2], float), np.asarray(F[3], float)
            return math.cos(psi) * u - math.sin(psi) * v
        prev = np.asarray(D["plane_fr_out"][2], float)
        for j in range(n):
            ax = np.asarray(D["fr_in"][j][1], float)
            ui = ref_u(D["fr_in"][j], float(t[j]))
            up = prev - (prev @ ax) * ax
            up /= np.linalg.norm(up)
            r = math.atan2(float(np.cross(up, ui) @ ax), float(up @ ui))
            out[j] = 0.0 if abs(r) < 1e-12 else r                 # численный шум переноса — не поворот
            prev = ref_u(D["fr_out"][j], float(t[j]))
        if getattr(self, "finish_m", None) is not None:
            meta = getattr(self.machine, "meta", None)
            out[n] = float(getattr(meta, "finish_roll", None) or 0.0)
        else:
            ax, up_ = np.asarray(D["plane_fr_in"][1], float), np.asarray(D["plane_fr_in"][2], float)
            q = prev - (prev @ ax) * ax
            q /= np.linalg.norm(q)
            r = math.atan2(float(np.cross(q, up_) @ ax), float(q @ up_))
            out[n] = 0.0 if abs(r) < 1e-12 else r
        return out

    @property
    def end_tilt(self):
        """Крен рамки плоскости конца ЛИНИИ (финиш ядра строится «по уровню»: u горизонтальна) относительно опорной
        рамки, перенесённой по элементам, рад: после наклонного изгиба (TILT не кратен 90°) или пары «вертикальный,
        затем горизонтальный» опорная рамка накатывается. Состояния на финише переводятся в опорную (как elegant).
        У кольца — 0 (замкнутый обход возвращает опорную рамку к стартовой); без проектного крена — 0."""
        t = getattr(self, "_end_tilt", None)
        if t is None:
            t = 0.0
            if self.tilt_aware and getattr(self, "finish_m", None) is not None:
                D = self.describe()
                j = self.n_mag - 1
                a, u, v = (np.asarray(D["fr_out"][j][q], float) for q in (1, 2, 3))
                psi = float(self.row_tilt[j])
                u_ref = math.cos(psi) * u - math.sin(psi) * v         # опорная u на выходе последнего элемента
                F = D["finish_fr_in"] if "finish_fr_in" in D else D["plane_fr_in"]
                ax, uf = np.asarray(F[1], float), np.asarray(F[2], float)
                u_ref = u_ref - (u_ref @ ax) * ax
                u_ref /= np.linalg.norm(u_ref)
                meta = getattr(self.machine, "meta", None)
                fr = float(getattr(meta, "finish_roll", None) or 0.0)   # плоскости поворота за последним магнитом
                if fr:
                    u_ref = math.cos(fr) * u_ref + math.sin(fr) * np.cross(ax, u_ref)
                t = math.atan2(float(np.cross(u_ref, uf) @ ax), float(u_ref @ uf))
            self._end_tilt = t
        return t

    @staticmethod
    def _rot_xy(Z, c, s):
        """(x, px, y, py) рамки элемента (повёрнутой на ψ) → опорная: x' = c·x − s·y, y' = s·x + c·y."""
        out = np.array(Z, float, copy=True)
        for a, b in ((0, 2), (1, 3)):
            x, y = Z[..., a], Z[..., b]
            out[..., a] = c * x - s * y
            out[..., b] = s * x + c * y
        return out

    def _rows_to_ref(self, Z, rows, axis=-2, sign=1.0):
        """Состояния Z (…, |rows|, …, 6) в строках rows → опорная рамка (sign=−1 — обратно в рамку элемента)."""
        t = self.row_tilt
        rows = np.asarray(rows, int)
        e = self.end_tilt
        psi = np.array([t[r] if r < self.n_mag else e for r in rows], float) * sign
        if not np.any(psi):
            return Z
        Zm = np.moveaxis(np.asarray(Z, float), axis, -2)          # (…, |rows|, 6)
        out = self._rot_xy(Zm, np.cos(psi), np.sin(psi))
        return np.moveaxis(out, -2, axis)

    def track_tbt_from(self, states, k, n_turns, limit=None, t0=0.0, turn0=0):
        """Пооборотный трек со стартом с ВЫХОДА элемента k: (n, n_turns+2, 6) — строка 0 — старт, 1 — плоскость
        после остатка оборота, далее полные обороты (NaN после потери). Только бэкенд ext (у сервера команды нет).
        Для локального импульсного аксептанса: состояние из track_elements([co])[0][k] + скачок δ."""
        if not hasattr(self._be, "track_tbt_from"):
            raise NotImplementedError("track_tbt_from — только бэкенд ext (собранное расширение _engine)")
        st = self._states(states)
        if np.any(self.row_tilt) and 0 <= int(k) < self.n_mag and self.row_tilt[int(k)]:
            st = np.ascontiguousarray(self._rows_to_ref(st[:, None, :], [int(k)], sign=-1.0)[:, 0, :])
        out = self._be.track_tbt_from(st, int(k), int(n_turns), float(limit) if limit else 0.0, float(t0),
                                      int(turn0))
        return self._finish_to_ref(out, 1)                  # строки 1… — финиш линии (строка 0 — старт с выхода k)

    def track_elements(self, states, turn0=0):
        out = self._be.track_elements(self._states(states), int(turn0))
        if np.any(self.row_tilt) or self.end_tilt:         # строки — в опорной рамке (проектный крен снят)
            out = self._rows_to_ref(out, np.arange(self.n_mag + 1))
        return out

    def track_bpm(self, states, n_turns, rows, turn0=0):
        """Пооборотные состояния в строках rows (как строки track_elements) за n_turns оборотов: (n, n_turns, |rows|, 6),
        NaN после потери. Оборот — как track (ВЧ, часы, кикеры, камеры); оборот 0 ≡ track_elements. Оба бэкенда."""
        from synchrotronsim.modes import bpm_rows
        u, inv = bpm_rows(rows, self.n_mag)
        out = self._be.track_bpm(self._states(states), int(n_turns), u, int(turn0))
        if np.any(self.row_tilt) or self.end_tilt:
            out = self._rows_to_ref(out, u)
        return out[:, :, inv, :] if len(u) != len(inv) or np.any(inv != np.arange(len(inv))) else out

    _UPPER = [(a, b) for a in range(6) for b in range(a, 6)]

    def track_bpm_moments(self, states, n_turns, rows, turn0=0):
        """Пооборотные МОМЕНТЫ пучка в строках rows (как track_bpm, но свёртка в ядре — частицы через границу не идут):
        dict(n — число живых (n_turns, |rows|), mean — среднее (…, 6), cov — центральные вторые моменты (…, 6, 6),
        делитель — число частиц). Нет живых — NaN. Не зависит от числа потоков. Оба бэкенда."""
        from synchrotronsim.modes import bpm_rows
        u, inv = bpm_rows(rows, self.n_mag)
        out = np.asarray(self._be.track_bpm_moments(self._states(states), int(n_turns), u, int(turn0)), float)
        if len(u) != len(inv) or np.any(inv != np.arange(len(inv))):
            out = out[:, inv, :]
        cov = np.empty(out.shape[:2] + (6, 6))
        for k, (a, b) in enumerate(self._UPPER):
            cov[..., a, b] = cov[..., b, a] = out[..., 7 + k]
        mean = out[..., 1:7]
        if np.any(self.row_tilt) or self.end_tilt:         # опорная рамка: среднее и ковариация поворотом Q
            rows = [u[i] for i in inv] if len(u) != len(inv) or np.any(inv != np.arange(len(inv))) else list(u)
            mean = self._rows_to_ref(mean, rows)
            for r_i, r in enumerate(rows):
                psi = float(self.row_tilt[r]) if r < self.n_mag else float(self.end_tilt)
                if psi:
                    Q = self._rot_xy(np.eye(6), math.cos(psi), math.sin(psi)).T   # столбцы — образы ортов
                    cov[:, r_i] = Q @ cov[:, r_i] @ Q.T
        return {"n": out[..., 0], "mean": mean, "cov": cov}

    def track_accum(self, states, n_turns, rows="all", what="mean", every=1, limit=None, turn0=0, ref="auto",
                    tbt_rows=None, schedule=None):
        """Серия n_turns оборотов с накоплением в ядре (docs/SIMULATOR_ARCHITECTURE.md п. 4–5; шапка модуля
        «НАКОПЛЕНИЕ»). Трек — как track_loss (камеры, порог limit у плоскости, ВЧ, излучение, кикеры, turn0 — номер
        оборота часов); финал ≡ track_loss бит в бит при той же истории запросов. По ходу на строках rows ("all" —
        все строки track_elements: выход элемента j и плоскость n_mag; "monitors"; список) копятся по ЖИВЫМ частицам
        и оборотам с (turn0 + k) mod every = 0 суммы N, Σdx, Σdy (what="mean"), + Σdx², Σdy² ("sigma"), + Σdx·dy
        ("xy"); dx = x − x_ref строки, ref — "auto" (центр пучка, проведённый первым оборотом серии без ISR), None
        (ноль) или массив (n_mag+1, 2|6) (например track_elements замкнутой орбиты). Строки — в опорной рамке (как
        track_elements). tbt_rows — центры на этих строках по оборотам (каждый оборот). schedule — расписание на
        серию [(канал, цель, значения по оборотам)]: DK/DKV/DSK/DK2/DK3 j — приращения к значению на начало серии,
        KICK/VKICK j — угол, FSE/BSCALE/DX…DROLL j — задать (как команды), RF_VOLT/RF_PHASE None — V (МВ)/φ (°) ВЧ,
        CAV_VOLT/CAV_PHASE id — свои V/φ резонатора;
        на обороте k серии — значение min(k, len−1). После серии кольцо — в состоянии последнего оборота: значения
        записаны транзитными командами / ВЧ / резонаторами (RESET-повтор, копии и описание это видят).
        Возврат — dict (ring_cpp.accum_result): final, alive, loss, rows, n, sums, ref, mean[, var, std][, cov_xy],
        ref_all, tbt. Память — O(строк); бит в бит при любом числе потоков; ext ≡ pipe."""
        if what not in ACCUM_WHAT:
            raise ValueError(f"track_accum: what — {', '.join(ACCUM_WHAT)}, не {what!r}")
        if int(every) < 1:
            raise ValueError("track_accum: every ≥ 1")
        u, inv = accum_rows(rows, self.n_mag, self.kinds)
        tu, tinv = accum_rows(tbt_rows, self.n_mag, self.kinds) if tbt_rows is not None else (np.zeros(0, int),) * 2
        mode, ref_arr = accum_ref(ref, self.n_mag)
        sch = schedule_flat(schedule, self.n_mag)
        if any(nm in SCHED_RF + SCHED_CAV for nm in sch[0]) and not self.rf:
            raise ValueError("track_accum: расписание ВЧ — кольцо построено без ВЧ (rf=None)")
        rot = np.zeros(0)
        if np.any(self.row_tilt) or self.end_tilt:              # строки — в опорной рамке (проектный крен снят)
            psi = np.append(np.asarray(self.row_tilt, float), float(self.end_tilt))
            rot = np.column_stack([np.cos(psi), np.sin(psi)]).ravel()
        loss, sums, ref_all, tbt = self._be.track_accum(self._states(states), int(n_turns), u, tu, ACCUM_WHAT[what],
                                                        int(every), float(limit) if limit else 0.0, int(turn0), mode,
                                                        ref_arr, rot, sch)
        if sch[0] and int(n_turns) > 0:
            self._schedule_done(sch, int(n_turns))
        e = self.end_tilt
        if e:                                               # финал на финише линии — в опорной рамке, как track
            loss = np.array(loss, float, copy=True)
            loss[:, :6] = self._rot_xy(loss[:, :6], math.cos(e), math.sin(e))
        return accum_result(loss, sums, ref_all, tbt, u, inv, tu, tinv, self.s_in, self.s_out, self.circumference)

    def _schedule_done(self, sch, n_turns):
        """Ядро после серии с расписанием — в состоянии последнего оборота: то же — в описание кольца, как если бы
        значения поставили командами (приращения DK… ≠ 0 и задающие KICK…DROLL — транзитными, ВЧ — в rf, резонаторы —
        в свои параметры)."""
        new, rf_kw, cav, cav_f = [], {}, {}, {}
        for nm, j, cid, v in schedule_last(sch, n_turns):
            if nm in SCHED_ADDITIVE:
                if v != 0.0:
                    new.append((nm, int(j), v))
            elif nm in SCHED_SET:
                new.append((nm, int(j), v))
            elif nm == "RF_VOLT":
                rf_kw["volt_mv"] = v
            elif nm == "RF_PHASE":
                rf_kw["phase_deg"] = v
            elif nm == "RF_FREQ":
                rf_kw["freq_hz"] = v
            elif nm == "CAV_FREQ":
                cav_f[cid] = v
            else:
                cav.setdefault(cid, {})[0 if nm == "CAV_VOLT" else 1] = v
        if new:
            self._record_transient(new)
        if rf_kw:
            self.rf = {**self.rf, **rf_kw}
        if cav:
            over = dict(getattr(self, "_cav_over", {}))
            mc_ = {c.cavity_id: c for c in self.machine.cavities}
            for cid, d in cav.items():
                m = mc_.get(cid)
                old = over.get(cid, (m.volt_mv, m.phase_deg, m.harmonic) if m is not None else (None, None, None))
                over[cid] = (d.get(0, old[0]), d.get(1, old[1]), old[2])
            self._cav_over = over
        if cav_f:
            cf = dict(getattr(self, "_cav_freq", {}))
            cf.update(cav_f)
            self._cav_freq = cf
        self._py = None

    def track_pieces(self, states):
        return self._be.track_pieces(self._states(states))

    def piece_meta(self):
        """[(магнит, стык перед куском, изгиб, Leff, θ0, k1, k2, k3)] — срезы изгибов и прочие магниты."""
        return self._be.piece_meta()

    def beta(self, delta):
        pc = self.design_mev * (1.0 + delta)
        m = self.particle.mass_mev
        return pc / math.sqrt(pc * pc + m * m)

    def _nsl_dev_env(self):
        return ",".join(f"{k}={v}" for k, v in sorted(self.nsl_dev.items()))

    # ---- описание магнитов для аналитического механизма (без трекинга) ----------------------------
    def _python_ring(self):
        """Python-описание кольца (ring_analysis.Ring с магнитами matrix_tracker.Magnet) для аналитики
        (ring_matrix, ring_response, ring_map, оптика). Шаг 3 docs/LIBRARY_ARCHITECTURE.md: состояние магнитов —
        ИЗ ЯДРА (команда DESCRIBE): рамки, силы, грани, фриндж, флаги тела и стыков — ровно то, что трекает C++,
        со всеми текущими возмущениями. Вторая сборка решётки и повторное проигрывание возмущений в Python
        больше не нужны, сверять геометрию не с чем. Из модели Machine берутся только то, чего у ядра нет:
        углы установки yaw/pitch/roll, обмотки devs, sensor_id, n_slices box-тела, edge_ff (kEdge).
        Как и прежде, описание — БЕЗ излучения и ВЧ (rad_coef = isr_coef = 0, rf = None): аналитика линейной
        оптики считается вокруг проектной орбиты."""
        if self._py is None:
            self._py = self._ring_from_engine()
        return self._py

    def _ring_from_engine(self):
        import ring_analysis as ra
        import matrix_tracker as mt
        from beam_injection import PlaneMagnet
        D = self._be.describe()
        MP = self._be.multipoles()
        n = self.n_mag
        M = self.machine
        E = M.elements
        if len(E) != n or [str(d) or "-" for d in E.device_type] != [str(d) or "-" for d in self.names]:
            raise RuntimeError("порядок магнитов модели Machine и C++-ядра разошёлся")   # не геометрия — индексы
        nsl_default = (self.settings.n_slices if self.settings is not None else mt.Settings().n_slices)
        prm = self.element_params()
        weak = os.environ.get("SS_WEAK_FOCUS", "") == "1"
        ydk = mt._yoshida(self.order)
        mags = []
        for j in range(n):
            m = object.__new__(mt.Magnet)
            dev = str(E.device_type[j]); kind = str(E.kind[j])
            m.dev, m.kind = dev, kind
            sl = E.members(j)
            m.devs = [str(d) for d in M.instances.device_type[sl]]
            m.sensor_id = str(E.instance_id[j]); m.monitor = (kind == "monitor")
            m.yaw, m.pitch, m.roll = float(E.yaw[j]), float(E.pitch[j]), float(E.roll[j])
            m.center, m.axis, m.uhat, m.vhat = (D[k][j].copy() for k in ("center", "axis", "uhat", "vhat"))
            m.entry, m.exit = D["entry"][j].copy(), D["exit"][j].copy()
            m.fr_in = tuple(D["fr_in"][j][q].copy() for q in range(4))
            m.fr_out = tuple(D["fr_out"][j][q].copy() for q in range(4))
            m.Leff = m.L = float(D["Leff"][j])
            m.nsl = int(E.n_slices[j]) or nsl_default
            m.edge1, m.edge2 = float(D["edge1"][j]), float(D["edge2"][j])
            m.lf1, m.lf2 = float(D["lf1"][j]), float(D["lf2"][j])
            th = float(D["theta0"][j])
            m.k1, m.k1v, m.k2, m.k3 = (float(D[k][j]) for k in ("k1", "k1v", "k2", "k3"))
            m.ks, m.hkick, m.vkick = float(D["ks"][j]), float(D["hkick"][j]), float(D["vkick"][j])
            m.fse = float(D["fse"][j])                      # ошибка поля изгиба (FSE): поле ×(1+fse), геометрия та же
            m._nsl_box = int(D["nsl_box"][j])               # срезов «ящика» ядра (body_kicker) — ring_map slices="ring"
            m.edge_order = self.edge_order                  # грани изгибов 1 | 2 — как у ядра (EDGE)
            m.mpK, m.mpJ = [float(v) for v in MP[j][0]], [float(v) for v in MP[j][1]]
            m._mp_precache()                                # полином мультиполей (несвёрнутая часть) — как ядро
            m._bend0 = (float(D["theta0_0"][j]), float(D["edge1_0"][j]), float(D["edge2_0"][j]))
            m.kEdge1, m.kEdge2, m.rinv = float(D["kEdge1"][j]), float(D["kEdge2"][j]), float(D["rinv"][j])
            m.psi1, m.psi2 = float(D["psi1"][j]), float(D["psi2"][j])
            dt = M.devices.get(dev)
            m.kEdge = (dt.edge_ff if dt else 0.0) * th ** 2 / m.Leff if m.Leff > 0 else 0.0
            m.wkfoc = m.rinv * m.rinv if weak else 0.0
            m.sector = bool(D["sector"][j]); m.kick_sector = bool(D["kick"][j]) and not m.sector
            m.rad_coef = m.isr_coef = 0.0                   # описание без излучения (как прежде)
            if m.sector or m.kick_sector:
                m._nsl_sector = int(D["nsl"][j]); m._yoshida_dk = ydk
            if m.sector:
                m.entry_pt, m.exit_pt = m.fr_in[0], m.fr_out[0]
            m.same_plane_as_prev = bool(D["same_plane_as_prev"][j])
            m.row_tilt = float(self.row_tilt[j])           # строки аналитики — в опорной рамке
            pr = prm[j]                                     # параметры элемента (машина + set_param)
            m.params = pr
            m.qfringe = int(pr.get("fringe", 0))
            m.sol_ks = float(mt.QP) * float(pr["Bs"]) if kind == "solenoid" and "Bs" in pr else 0.0
            m.mat = _matrix_of(pr) if kind == "matrix" else None
            m.bb6 = None                                                    # 6D встречный пучок (Хирата)
            if kind == "lens" and pr.get("bb6_K"):
                import lens_field as _lf6
                m.bb6, m.lens_s = _lf6.bb6_params(pr), float(self.s_in[j])
            if kind == "lens" and (pr.get("lens_K") or pr.get("nl_k")):     # линза-пучок / НЛ-линза (lens_field)
                import lens_field as _lf
                m.lens, m.lens_nsl = _lf.lens_params(pr), int(D["nsl"][j])
                m.lens_s = float(self.s_in[j])                          # опорная дуга входа (τ модуляции)
            else:
                m.lens = None
            m.esep = None                                                   # сепаратор: (Ex, Ey, E0)
            if kind == "esep" and (pr.get("es_Ex") or pr.get("es_Ey")):
                m.esep = (float(pr.get("es_Ex", 0.0)), float(pr.get("es_Ey", 0.0)), float(self.design_mev))
            m.matter_f = 1.0                                                # вещество: средняя потеря импульса
            if kind == "matter" and pr.get("matter_X0") and pr.get("matter_decay", 1.0):
                th = float(pr.get("matter_t", -1.0))
                m.matter_f = math.exp(-(th if th >= 0 else float(D["Leff"][j])) / float(pr["matter_X0"]))
            # гор. кик «ящика» (не изгиб, без поля — корректор) = его θ0 box-тела, как ra.kicked; у изгиба и
            # полевого элемента θ0 не трогается (у изгиба это кривизна h для ring_matrix), кик — в hkick/vkick
            boxed = bool(m.hkick) and not m.sector and not m.kick_sector
            m.theta0 = th + m.hkick if boxed else th
            m.xref = m.xref_in = m.xref_out = None
            if not boxed and th and any((m.k1, m.k1v, m.k2, m.k3, m.kEdge1, m.kEdge2)):
                m.xref, m.xref_in, m.xref_out = m._ref_bow()
            # верт. кик корректора (VKICK) «ящик» не кладёт в θ0 — он тоже включает тело (иначе дрейф без кика)
            m.nonzero = m.mp_on or any(abs(v) > 0 for v in (m.theta0, m.k1, m.k1v, m.k2, m.k3, m.kEdge, m.kEdge1,
                                                            m.kEdge2, m.wkfoc, m.vkick)) or bool(m.sol_ks) or m.mat is not None \
                or m.lens is not None or m.matter_f != 1.0 or m.esep is not None or m.bb6 is not None
            mags.append(m)
        r = object.__new__(ra.Ring)
        r.mags = mags
        pin, pout = D["plane_fr_in"], D["plane_fr_out"]
        pl = PlaneMagnet(pin[0].copy(), pin[1].copy())
        pl.uhat, pl.vhat = pin[2].copy(), pin[3].copy()           # рамка плоскости — ровно ядра
        pl.fr_in = tuple(pin[q].copy() for q in range(4)); pl.fr_out = tuple(pout[q].copy() for q in range(4))
        r.plane = pl
        r.finish = pl                                             # конец оборота: кольцо — та же плоскость
        r.end_tilt = float(self.end_tilt)                       # финиш линии — в опорную рамку
        if getattr(self, "finish_m", None) is not None and "finish_fr_in" in D:
            fin_, fout = D["finish_fr_in"], D["finish_fr_out"]   # открытая линия — финиш ядра
            fp = PlaneMagnet(fin_[0].copy(), fin_[1].copy())
            fp.uhat, fp.vhat = fin_[2].copy(), fin_[3].copy()
            fp.fr_in = tuple(fin_[q].copy() for q in range(4)); fp.fr_out = tuple(fout[q].copy() for q in range(4))
            r.finish = fp
        r.sr, r.isr, r.rf, r.design_mev = False, False, None, float(self.design_mev)
        r.set_particle(self.particle, rescale=False)               # коэффициенты СИ — уже из ядра
        r.lattice = self.lattice
        r.s_in, r.s_out = np.array(self.s_in, float), np.array(self.s_out, float)
        r.circumference = float(self.circumference)
        r.names = [m.dev for m in mags]; r.kinds = [m.kind for m in mags]
        r._cav_before = {}; r._cav_tail = []; r._end_share = None; r.rf_cavities = ()
        return r

    @property
    def mags(self):
        return self._python_ring().mags

    @property
    def plane(self):
        return self._python_ring().plane

    # ---- возмущения --------------------------------------------------------------------------------
    def _copy_with(self, cmd, j, value):
        return self._spawn([(cmd, int(j), float(value))])

    def _spawn(self, extra):
        """Новое кольцо (свой процесс) = это кольцо КАК ЕСТЬ (базовые + транзитные возмущения) + extra; всё
        это — базовые возмущения копии (порядок сохранён, переживают её RESET)."""
        r = copy.copy(self)
        r._be_parent, r._be = self._be, None    # копия не делит бэкенд (её close не тронет родителя)
        r._perturb = list(self._perturb) + list(self._transient) + list(extra)
        r._transient = []
        r._py = None
        r._start()
        return r

    def with_kick(self, j, theta):
        """Кольцо с однородным ГОР. киком θ в магните j (корректор; дрейф–кик–дрейф по n_slices из БД)."""
        return self._copy_with("KICK", j, theta)

    def with_vkick(self, j, theta):
        """Кольцо с однородным ВЕРТ. киком θ в магните j (корректор орбиты по y)."""
        return self._copy_with("VKICK", j, theta)

    def with_yaw(self, j, alpha):
        """Кольцо с магнитом j, повёрнутым на α вокруг вертикали входа (ring_analysis.yaw_element)."""
        return self._copy_with("YAW", j, alpha)

    def apply_perturb(self, kicks=(), vkicks=(), dks=(), dsks=(), dk2s=(), dk3s=(), dkvs=(), bscales=(), fses=(),
                      mpoles=(), **misalign):
        """Применить возмущения НА ТОМ ЖЕ сервере (RESET + KICK/VKICK/DK/DSK/DK2/DK3), без нового процесса. Для
        матрицы отклика, коррекции орбиты, BBA, коррекции связи и нелинейного тюнера. RESET пересобирает кольцо
        из ws (ошибки рассогласования СОХРАНЯЮТСЯ), затем возвращаются базовые возмущения кольца (with_*/
        perturbed) — сбрасываются только транзитные от прежнего apply_perturb. dks=[(j,dk)] — k1 квадруполя
        (BBA); dsks=[(j,ks)] — скью (связь); dk2s=[(j,dk2)]/dk3s=[(j,dk3)] — секступ./октуп. силы (нелинейный
        тюнер ν(δ)); dkvs=[(j,dk1v)] — ТОЛЬКО вертикальный градиент; bscales=[(j,f)] — масштаб изгиба полюса
        (угол и грани = f × исходные, рамки заново: живой зазор ондулятора); fses=[(j, v)] — ошибка поля секторного
        изгиба ×(1+v) при НЕПОДВИЖНОЙ геометрии (FSE elegant; рассогласование с энергией — synchrotronsim.ramp).
        dxs/dys/dzs/dyaws/dpitches/drolls=[(j, v)] — живое рассогласование элемента от номинала в своей рамке
        (сдвиги в м, повороты в рад; как errors.perturbed_workspace, без пересборки).
        mpoles=[(j, n, skew, Δ)] — мультиполь любого порядка (MAD-X: Δ к Kₙ или скью Jₙ, на единицу длины; у
        элемента нулевой длины — интегральный); нормальные 1–3 и скью-1 толстого элемента ≡ dks/dk2s/dk3s/−dsks.
        Описание mags/plane следует за ними. apply_perturb() — вернуть кольцо в исходное. Возврат self."""
        new = [(cmd, int(j), float(v)) for cmd, pairs in (("KICK", kicks), ("VKICK", vkicks), ("DK", dks),
                                                          ("DSK", dsks), ("DK2", dk2s), ("DK3", dk3s),
                                                          ("DKV", dkvs), ("BSCALE", bscales), ("FSE", fses))
               for j, v in pairs] + mpole_cmds(mpoles) + _misalign_cmds(misalign)
        self._py = None
        self._transient = []                    # до RESET: при сбое описание не припишет кольцу чужих возмущений
        self._be.reset()
        self._replay(self._perturb)
        self._replay(new)
        self._transient = new
        return self

    _ADDITIVE = {"dks": "DK", "dkvs": "DKV", "dsks": "DSK", "dk2s": "DK2", "dk3s": "DK3"}

    def add_perturb(self, **channels):
        """Доложить АДДИТИВНЫЕ транзитные возмущения поверх текущих БЕЗ RESET: dks/dkvs/dsks/dk2s/dk3s=[(j, Δ)].
        Дёшево (одна команда на элемент, без пересборки кольца, против ~0,1 с у apply_perturb) — для живых
        медленных каналов, меняющихся каждый такт (фокус ИД от движущегося зазора). Кики (KICK/VKICK — «задать»,
        а не «прибавить») сюда не входят. Следующий apply_perturb, как обычно, сбрасывает все транзитные. Возврат self."""
        new = []
        for name, pairs in channels.items():
            if name == "mpoles":                                     # [(j, n, skew, Δ)] — мультиполи любого порядка
                new += mpole_cmds(pairs)
                continue
            cmd = self._ADDITIVE.get(name)
            if cmd is None:
                raise ValueError(f"add_perturb: канал {name} не аддитивный (допустимы {sorted(self._ADDITIVE)}, mpoles)")
            new += [(cmd, int(j), float(v)) for j, v in pairs]
        self._push_transient(new)
        return self

    def set_kicks(self, kicks=(), vkicks=()):
        """Задать доп. кики KICK/VKICK (гор./верт.) поверх текущих БЕЗ RESET: команда «задаёт», а не прибавляет,
        поэтому для смены корректоров (FOFB) пересборка кольца не нужна — только новые значения изменившихся
        (миллисекунды против ~0,3 с RESET у apply_perturb). Снять кик — задать 0. Возврат self."""
        self._push_transient([("KICK", int(j), float(v)) for j, v in kicks]
                             + [("VKICK", int(j), float(v)) for j, v in vkicks])
        return self

    def set_misalign(self, **channels):
        """Живое рассогласование элементов поверх текущих БЕЗ RESET: dxs/dys/dzs/dyaws/dpitches/drolls=[(j, v)] —
        «задаёт» компоненту от номинала (0 — номинал), в своей рамке элемента (как errors.py). Возврат self."""
        self._push_transient(_misalign_cmds(channels))
        return self

    def set_bend_scale(self, pairs=()):
        """Масштаб изгиба полюсов BSCALE j f (угол и грани = f × исходные, рамки заново) поверх текущих БЕЗ
        RESET: «задаёт», а не прибавляет (f=1 — исходный полюс). Живой зазор ондулятора: поле полюсов ∝ K,
        фокусировка граней ∝ K² и нулевая горизонталь получаются сами. Возврат self."""
        self._push_transient([("BSCALE", int(j), float(f)) for j, f in pairs])
        return self

    def _push_transient(self, new):
        """Отправить команды серверу и дописать их в транзитные (описание mags следует за ними). Длинный хвост
        сворачивается: аддитивные (DK/DKV/…) — суммой на (команда, j), «задающие» (KICK/VKICK) — последним."""
        if not new:
            return
        self._py = None
        self._replay(new)
        self._record_transient(new)

    def _record_transient(self, new):
        """Дописать в транзитные команды, которые ядро уже исполнило (команды, расписание track_accum); длинный хвост
        сворачивается: аддитивные — суммой на (команда, j), «задающие» — последним."""
        self._py = None
        tr = list(self._transient) + list(new)
        if len(tr) > 4096:
            add, last = {}, {}
            for cmd, j, v in tr:
                if is_additive(cmd):
                    add[(cmd, j)] = add.get((cmd, j), 0.0) + v
                else:
                    last[(cmd, j)] = v
            tr = [(c, j, v) for (c, j), v in last.items()] + [(c, j, v) for (c, j), v in add.items()]
        self._transient = tr

    # ---- живое состояние: доложить, снять снимок, откатить (synchrotronsim.response) ----------------------
    PUSHABLE = ("KICK", "VKICK", "DK", "DKV", "DSK", "DK2", "DK3", "BSCALE", "FSE") + tuple(MISALIGN)

    def push_perturb(self, cmds):
        """Доложить команды ядра [(cmd, j, v)] поверх текущего состояния БЕЗ RESET (транзитные: следующий
        apply_perturb их сбросит). Аддитивные DK/DKV/DSK/DK2/DK3 прибавляют, остальные (KICK, VKICK, BSCALE, FSE,
        DX…DROLL) задают. Возврат self."""
        new = [(str(c) if str(c).startswith("PARAM:") else str(c).upper(), int(j), float(v)) for c, j, v in cmds]
        bad = [c for c, _, _ in new if c not in self.PUSHABLE and mp_cmd(c) is None and not c.startswith("PARAM:")]
        if bad:
            raise ValueError(f"push_perturb: команда {bad[0]} не поддержана (допустимы {', '.join(self.PUSHABLE)})")
        self._push_transient(new)
        return self

    def set_values(self):
        """Текущие значения «задающих» команд {(cmd, j): v} — последнее из базовых, затем транзитных (как их
        проиграло ядро). Чего нет — номинал (кик 0, BSCALE 1, FSE 0, рассогласование 0)."""
        out = {}
        for cmd, j, v in list(self._perturb) + list(self._transient):
            if not is_additive(cmd):
                out[(cmd, int(j))] = float(v)
        return out

    def save_state(self):
        """Снимок живого состояния для отката без пересборки: базовые и транзитные возмущения, ВЧ, энергия."""
        return dict(base=list(self._perturb), transient=list(self._transient),
                    rf=dict(self.rf) if self.rf else None, mev=float(self.design_mev))

    def restore_state(self, st):
        """Откат к снимку save_state(): RESET (у ext — откат к свежему кольцу, миллисекунды) + базовые + транзитные;
        ВЧ и энергия — как в снимке. Возврат self."""
        if float(self.design_mev) != float(st["mev"]):
            self.set_energy(st["mev"])
        rf = st["rf"]
        if rf is not None and rf != (dict(self.rf) if self.rf else None):
            harm_was = float((self.rf or {}).get("harm_n") or 0.0) > 0
            self.rf = dict(rf)                                       # заменить целиком (set_rf сливает со старым)
            self._send_rf()
            if harm_was or float(self.rf.get("harm_n") or 0.0) > 0:
                self._send_rf_harm()
            d = self.rf.get("ideal_delta")
            self._be.rf_ideal(d is not None, float(d or 0.0))
        self._py = None
        self._transient = []
        self._perturb = list(st["base"])
        self._be.reset()
        self._replay(self._perturb)
        self._replay(st["transient"])
        self._transient = list(st["transient"])
        return self

    def describe(self):
        """Описание узлов ядра в ТЕКУЩЕМ состоянии (со всеми возмущениями): {столбец: массив} — DESCRIBE_COLS
        (центры, оси, рамки, Leff, θ0, k1, k1v, k2, k3, ks, hkick, vkick, грани, флаги…). Один вызов ядра, без
        сборки Python-описания кольца (`mags`) — для живых ручек (synchrotronsim.knobs)."""
        return self._be.describe()

    def analytic_flat(self, what, payload):
        """Линейная аналитика ядра по ТЕКУЩЕМУ состоянию (src/analytic_linear.h, команда ANALYTIC / Ring.analytic):
        плоский массив; раскладку входа и выхода разбирает ring_matrix (engine="cpp"). Модуль, собранный до
        аналитики, — AttributeError/RuntimeError (ring_matrix тогда считает Python-эталоном)."""
        return np.asarray(self._be.analytic(int(what), np.asarray(payload, float)), float)

    def analytic_map_flat(self, payload):
        """Отображение оборота рядами по ТЕКУЩЕМУ состоянию ядра (src/analytic_map.h, команда ANMAP /
        Ring.analytic_map): плоский массив; раскладку разбирает ring_map (engine="cpp"). Модуль/сервер, собранный до
        этой команды, — AttributeError/RuntimeError (ring_map тогда считает Python-эталоном)."""
        return np.asarray(self._be.analytic_map(np.asarray(payload, float)), float)

    def fingerprint(self):
        """Отпечаток ТЕКУЩЕГО состояния ядра: описание всех узлов (геометрия, силы, кики, грани — со всеми
        возмущениями), ВЧ, энергия, излучение, срезы, кик-карты. Ключ кэшей, зависящих от состояния."""
        import hashlib
        D = self._be.describe()
        h = hashlib.md5()
        for k in sorted(D):
            if k == "fse" and not np.any(D[k]):          # без FSE — прежний отпечаток (кэши откликов те же)
                continue
            h.update(k.encode())
            h.update(np.ascontiguousarray(np.asarray(D[k], float)).tobytes())
        # то, чего нет в описании ядра, — только когда задано (машины без этого: отпечаток прежний):
        prm = self.element_params()                     # параметры элементов (машина + set_param + PARAM:)
        if any(prm):
            h.update(b"PARAMS" + repr([sorted((k, repr(float(v))) for k, v in d.items()) for d in prm]).encode())
        cav = getattr(self, "_cav_over", {})            # свои параметры резонаторов (set_cavity)
        if cav:
            h.update(b"CAV" + repr(sorted(cav.items())).encode())
        cf = getattr(self, "_cav_freq", {})             # свои частоты резонаторов
        if cf:
            h.update(b"CAVF" + repr(sorted(cf.items())).encode())
        cer = getattr(self, "_cav_err", {})             # неточности резонаторов (set_cavity_error)
        if cer:
            h.update(b"CAVERR" + repr(sorted(cer.items())).encode())
        if self._kmaps:                                 # содержимое кик-карт ИД, не только номера магнитов
            h.update(b"KMAPS")
            for j in sorted(self._kmaps):
                tables, ns = self._kmaps[j]
                h.update(repr((j, ns)).encode())
                for a in tables:
                    h.update(b"-" if a is None else np.ascontiguousarray(np.asarray(a, float)).tobytes())
        MP = self._be.multipoles()
        if any(len(K) for K, _ in MP):                   # без мультиполей — прежний отпечаток (кэши откликов те же)
            h.update(b"MPOLES")
            for K, J in MP:
                h.update(np.asarray([len(K)], float).tobytes()); h.update(K.tobytes()); h.update(J.tobytes())
        h.update(repr((self.lattice, self.sr, self.isr, self.rf, repr(float(self.design_mev)), self.nsl, self.order,
                       sorted(self.nsl_dev.items()), sorted(self._kmaps), self.edge_order,
                       self.rf_cavities)).encode())
        if getattr(self, "nsl_el", None):              # без срезов по элементам — прежний отпечаток
            h.update(b"NSLEL" + repr(sorted(self.nsl_el.items())).encode())
        return h.hexdigest()[:16]

    def multipoles(self):
        """Мультиполи узлов СЕЙЧАС (со всеми возмущениями): [(K, J)] — полные спектры MAD-X (свёрнутые k1/k2/k3/ks
        + полином), массивы длины max(4, N). У элемента нулевой длины — интегральные."""
        D = self._be.describe()
        out = []
        for j, (Kp, Jp) in enumerate(self._be.multipoles()):
            N = max(4, len(Kp))
            K = np.zeros(N); J = np.zeros(N)
            K[:len(Kp)] += Kp; J[:len(Jp)] += Jp
            if float(D["Leff"][j]) > 0.0:
                K[1] += D["k1"][j]; K[2] += D["k2"][j]; K[3] += D["k3"][j]; J[1] -= D["ks"][j]
            out.append((K, J))
        return out

    def knob(self, spec, relative=None):
        """Живая ручка по адресу — synchrotronsim.knobs.knob(self, spec): get/set/add/reset векторно, без RESET."""
        from synchrotronsim.knobs import knob
        return knob(self, spec, relative=relative)

    def response(self, knobs, observables, **kw):
        """Матрица отклика наблюдаемых на ручки — synchrotronsim.response.response(self, knobs, observables, **kw)."""
        from synchrotronsim.response import response
        return response(self, knobs, observables, **kw)

    def perturbed(self, kicks=(), yaws=(), vkicks=()):
        """Кольцо с несколькими возмущениями сразу: kicks=[(j, θ)] (гор.), vkicks=[(j, θ)] (верт.),
        yaws=[(j, α)] — один процесс сервера."""
        return self._spawn([("KICK", int(j), float(v)) for j, v in kicks]
                           + [("VKICK", int(j), float(v)) for j, v in vkicks]
                           + [("YAW", int(j), float(v)) for j, v in yaws])

    # ---- копии для параллельной работы (шаг 6) ---------------------------------------------------
    def clone(self):
        """Независимая копия кольца в ТЕКУЩЕМ состоянии: базовые (with_*) и транзитные (apply_perturb) возмущения
        и ВЧ те же, семантика RESET та же. ext — копия модели в памяти (~30 мс); pipe — новый процесс сервера
        с проигрыванием возмущений (~1 с). Для параллельных столбцов отклика, сканов, ансамблей."""
        r = copy.copy(self)
        r._perturb, r._transient = list(self._perturb), list(self._transient)
        r.rf = dict(self.rf) if self.rf else self.rf
        r.kickers = list(self.kickers)
        r.rf_mod = tuple(self.rf_mod)
        r._kmaps = dict(self._kmaps)                                 # кик-карты: свой словарь (ядро копирует сами)
        r._py = None
        if self.backend == "ext":
            r._be = _ExtBackend(_ext=self._be.x.clone())
            _LIVE.add(r)
        else:
            r._be = None
            r._start()
        return r

    def add_base(self, cmd, j, v):
        """Добавить БАЗОВОЕ возмущение на том же кольце (сразу в ядро; переживает apply_perturb и RESET): правка
        проекта на горячую — DK/DKV/DK2/DK3 (Δk = QP·Δполе). Описание магнитов (`mags`) пересоберётся."""
        cmd = str(cmd).upper()
        if (cmd not in ("KICK", "VKICK", "DK", "DKV", "DSK", "DK2", "DK3", "BSCALE", "FSE") and cmd not in MISALIGN
                and mp_cmd(cmd) is None):
            raise ValueError(f"add_base: {cmd} не базовое возмущение")
        _check_finite([(cmd, j, v)])
        self._perturb.append((cmd, int(j), float(v)))
        self._be.cmd(cmd, int(j), float(v))
        self._py = None
        return self

    def commit(self):
        """Транзитные команды (живые ручки, push_perturb, apply_perturb) → БАЗОВЫЕ: переживают следующий
        apply_perturb и RESET (начальное состояние опыта, synchrotronsim.experiment.Experiment.setup). Возврат self."""
        tr = list(self._transient)
        self._py = None
        self._perturb, self._transient = list(self._perturb) + tr, []
        self._be.reset()
        self._replay(self._perturb)
        return self

    def set_base(self, perturb):
        """ЗАМЕНИТЬ базовые возмущения целиком: perturb=[(cmd, j, v)] (KICK/VKICK/DK/DKV/DSK/DK2/DK3/BSCALE). RESET +
        новые базовые + прежние транзитные (кики коррекции сохраняются). Для ступенчатых сценариев (подъём
        секступолей при наладке), где следующий apply_perturb не должен их сбросить. Возврат self."""
        new = [(str(c).upper(), int(j), float(v)) for c, j, v in perturb]
        bad = [c for c, _, _ in new if c not in ("KICK", "VKICK", "DK", "DKV", "DSK", "DK2", "DK3", "BSCALE", "FSE")
               and c not in MISALIGN and mp_cmd(c) is None]
        if bad:
            raise ValueError(f"set_base: {bad[0]} не базовое возмущение")
        tr = list(self._transient)
        self._py = None
        self._perturb, self._transient = new, []
        self._be.reset()
        self._replay(self._perturb)
        self._replay(tr)
        self._transient = tr
        return self

    def set_threads(self, n):
        """Потоков OpenMP на пакетный запрос этого кольца (0 — все). Только ext (у сервера — все потоки)."""
        if self.backend == "ext":
            self._be.x._r.threads = int(n)
        return self

    def junction(self, states, A, B):
        """Стык плоскостей C++-ядра: выход рамки A → вход рамки B (рамки — (p, axis, u, v))."""
        a = self._states(states)
        fr = np.concatenate([np.asarray(v, float).ravel() for v in (*A, *B)])
        if fr.size != 24:
            raise ValueError("рамка — четыре 3-вектора")
        return self._be.junction(a, fr)


@atexit.register
def _shutdown():
    for r in list(_LIVE):
        try:
            r.close()
        except Exception:
            pass
