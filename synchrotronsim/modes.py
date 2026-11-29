# -*- coding: utf-8 -*-
"""Режим излучения и импульсные кикеры — общие правила кольца ядра (ext и сервер) без зависимости от модуля
расширения: их берут и ring_cpp.CppRing (бэкенд pipe работает без собранного _engine), и engine.ExtRing."""
import numpy as np


# ---- режим излучения: off | mean | quantum -------------------------------------------------------------------
# off — без СИ; mean — классическое СИ (средние потери, затухание); quantum — СИ + квантовое возбуждение (шум
# в изгибах). То же у трекера опытов: нет строки radiation_params — off, строка с isr = 0 — mean, isr = 1 — quantum.
RADIATION = ("off", "mean", "quantum")


def radiation_flags(radiation=None, sr=False, isr=False):
    """(sr, isr) ядра. radiation=None — по флагам sr/isr, как прежде; иначе режим, и флаги не должны ему
    противоречить."""
    if radiation is None:
        return bool(sr or isr), bool(isr)
    r = str(radiation).strip().lower()
    if r not in RADIATION:
        raise ValueError(f"radiation: {' | '.join(RADIATION)}, не {radiation!r}")
    flags = (r != "off", r == "quantum")
    if (sr and not flags[0]) or (isr and not flags[1]):
        raise ValueError(f"radiation={r!r} противоречит sr={sr}, isr={isr}")
    return flags


def radiation_mode(sr, isr):
    """Обратное radiation_flags: режим излучения по флагам ядра."""
    return "quantum" if isr else ("mean" if sr else "off")


# ---- импульсные кикеры ------------------------------------------------------------------------------------
PULSE_SHAPES = ("half_sine", "trapezoid", "wave")


def kicker_tuples(kickers):
    """Импульсные кикеры опыта — список dict, как beam_injection.load_kickers (kicker_id, center, normal, shape,
    duration, rise, theta_x, theta_y, delay, period[, wave, amp_jitter, time_jitter, jitter_seed]) → кортежи ядра
    (id, shape 0/1/2, D, rise, θx, θy, delay, period (≤ 0 — один импульс), cx, cy, cz, nx, ny, nz, ext);
    ext — [] или [σ_a, σ_t, зерно, плоский сигнал…] (форма wave — synchrotronsim.waveforms.Wave). Проверки
    длительности и фронта — в ядре."""
    out = []
    for k in kickers or ():
        shape = str(k.get("shape") or "half_sine").strip().lower()
        if shape not in PULSE_SHAPES:
            raise ValueError(f"кикер {k.get('kicker_id')}: форма {shape!r} (допустимо: {', '.join(PULSE_SHAPES)})")
        c = [float(v) for v in k["center"]]; n = [float(v) for v in k["normal"]]
        per = k.get("period")
        wave = k.get("wave")
        if shape == "wave" and (wave is None or wave.empty()):
            raise ValueError(f"кикер {k.get('kicker_id')}: форма wave без сигнала")
        aj, tj = float(k.get("amp_jitter") or 0.0), float(k.get("time_jitter") or 0.0)
        seed = int(k.get("jitter_seed") or 0)
        if seed >= 1 << 53:
            raise ValueError(f"кикер {k.get('kicker_id')}: зерно шума < 2^53 (передаётся числом double)")
        ext = []
        if shape == "wave" or aj or tj:
            ext = [aj, tj, float(seed)] + (wave.flat() if shape == "wave" else [])
        out.append((str(k["kicker_id"]), PULSE_SHAPES.index(shape), float(k["duration"]), float(k.get("rise") or 0.0),
                    float(k.get("theta_x") or 0.0), float(k.get("theta_y") or 0.0), float(k.get("delay") or 0.0),
                    float(per) if per is not None else -1.0, *c, *n, ext))
    return out


def rf_mod_flats(phase=None, amp=None):
    """Модуляция ВЧ (сигналы synchrotronsim.waveforms.Wave фазы в градусах и относительной амплитуды; None —
    нет) → плоские упаковки для ядра ([] — канал выключен)."""
    f = lambda w: [] if (w is None or w.empty()) else w.flat()
    return f(phase), f(amp)

# ---- строки пооборотных показаний (track_bpm) ----------------------------------------------------------------
def bpm_rows(rows, n_mag):
    """Строки для track_bpm: (уникальные возрастающие строки, обратный индекс) — ядро берёт возрастающие строки,
    ответ раскладывается обратно в порядке запроса (повторы разрешены). Строка j < n_mag — выход магнита j,
    n_mag — плоскость (как у track_elements)."""
    r = np.asarray(rows, dtype=np.int64).ravel()
    if r.size and (r.min() < 0 or r.max() > int(n_mag)):
        raise IndexError(f"track_bpm: строка вне 0..{int(n_mag)}")
    u, inv = np.unique(r, return_inverse=True)
    return u, inv
