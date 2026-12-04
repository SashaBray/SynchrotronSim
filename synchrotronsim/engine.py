# -*- coding: utf-8 -*-
"""Кольцо на C++-ядре В ПРОЦЕССЕ Python (модуль расширения `_engine`) с интерфейсом `ring_cpp.CppRing`.

Шаг 0 плана библиотеки (docs/LIBRARY_ARCHITECTURE.md): то же ядро и те же числа, что у сервера
`MatrixTracker --ring-serve`, но без процесса и канала stdin/stdout. На время трекинга GIL отпущен,
поэтому разные кольца (`ExtRing`) можно гонять из разных потоков Python параллельно — это и есть
«параллелизм по копиям машины» для задач с одной частицей (замкнутая орбита, столбцы отклика).

Совпадение с сервером бит-в-бит — при одинаковой последовательности запросов трекинга: номер запроса
входит в зерно квантового излучения (ISR), как у сервера.

Шаг 2: решётка по умолчанию приходит из модели `Machine` (`synchrotronsim.db`) МАССИВАМИ (`line_spec`) — C++ не
читает диск ни при сборке, ни при RESET; RESET — откат к снимку свежего кольца (~6 мс против ~0,3 с пересборки).
`source="csv"` — C++ читает таблицы сам (как сервер; для сверок). Обычный вход в проект — `ring_cpp.CppRing`
(бэкенд "ext" поверх этого класса, с описаниями `mags`/`plane` и копиями `with_*`/`perturbed`).

  ExtRing(lattice, start_before_first_m, sr, isr, rf, design_mev, nsl, order, seed, ws, nsl_dev, machine, source,
          radiation, kickers)
    track(states, n_turns, turn0)     → (n, 6), NaN у потерянных
    track_tbt(states, n_turns, limit, turn0) → (n, n_turns+1, 6)
    track_elements(states, turn0)     → (n, n_mag+1, 6): строка j — выход магнита j, строка n_mag — плоскость
    track_bpm(states, n_turns, rows, turn0) → (n, n_turns, |rows|, 6): пооборотные состояния в строках (BPM)
    track_accum(states, n_turns, rows, what, every, limit, turn0, ref, tbt_rows, schedule) → dict: кусок с накоплением
                                      средних (± σ, xy) по строкам и оборотам в ядре + расписание параметров по оборотам
    set_kickers(kickers)              — импульсные кикеры опыта (по абсолютному времени; turn0 — номер оборота)
    track_loss(states, n_turns, limit, turn0) → dict: финал, живые, оборот/элемент/место/координаты потери
    set_apertures(a)                  — камеры элементов (n, 5); apertures="db" — из apertures.csv
    track_pieces(states)              → (n, n_pieces+1, 6)
    piece_meta(), junction(states, A, B)
    apply_perturb(...), add_perturb(...), set_kicks(...), set_bend_scale(...), set_rf(...), reset()
    snapshot() / restore(snap)        — снимок и откат живого состояния (магниты с возмущениями, срезы, ВЧ)
    clone()                           — независимая копия (параллельная работа в потоках Python)
"""
import math
import os

import numpy as np

from . import _engine as _eng_mod
from .modes import (RADIATION, PULSE_SHAPES, radiation_flags, radiation_mode,  # noqa: F401
                    kicker_tuples, bpm_rows, rf_mod_flats)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKSPACE = os.path.join(ROOT, "workspace")
MC2_MEV = 0.51099895069
C_LIGHT = 299792458.0


def _default_slices():
    """Как ring_cpp._default_slices: env SS_SECTOR_NSL/SS_SECTOR_ORDER или 5 и 4."""
    return (int(os.environ.get("SS_SECTOR_NSL", "") or 5), int(os.environ.get("SS_SECTOR_ORDER", "") or 4))


def _nsl_dev_from(nsl_dev):
    """Срезы по типу устройства {device_type_id: n}; None — из env SS_NSL_DEV (как CppRing)."""
    if nsl_dev is None:
        nsl_dev = dict(t.split("=", 1) for t in (os.environ.get("SS_NSL_DEV") or "").split(",") if "=" in t)
    out = {}
    for k, v in nsl_dev.items():
        try:
            n = int(v)
        except (TypeError, ValueError):
            continue
        if k and n > 0:
            out[str(k)] = n
    return out


def _nsl_el_from(nsl_el):
    """Срезы отдельных элементов {j: n} (номер элемента ядра → срезов сектор/кик-тела, n ≥ 1)."""
    out = {}
    for j, n in dict(nsl_el or {}).items():
        j, n = int(j), int(n)
        if n < 1:
            raise ValueError(f"срезы элемента {j}: n ≥ 1, а не {n}")
        out[j] = n
    return out


def omp_threads():
    return _eng_mod.omp_threads()


def line_spec(machine):
    """Описание линии для C++ (`mc::LineSpec`) из `Machine.elements`: магниты в порядке пучка, обмотки сложены.
    n_slices = 0 («из настроек опыта») уходит как есть — ядро кольца берёт 40, как у сервера."""
    E = machine.elements
    f = lambda a: np.ascontiguousarray(a, dtype=np.float64)
    d = {"dev": [str(s) for s in E.device_type], "kind": [str(s) for s in E.kind],
         "x": f(E.x), "y": f(E.y), "z": f(E.z), "yaw": f(E.yaw), "pitch": f(E.pitch), "roll": f(E.roll),
         "leff": f(E.eff_length), "B": f(E.mat_B), "G": f(E.mat_G), "Gv": f(E.mat_Gv), "S": f(E.mat_S),
         "O": f(E.mat_O), "e1": f(E.edge1), "e2": f(E.edge2), "lf1": f(E.lf1), "lf2": f(E.lf2),
         "nsl_box": [int(v) for v in E.n_slices]}
    ptr, mn, ms = machine.element_multipoles() if hasattr(machine, "element_multipoles") else (None, None, None)
    if ptr is not None:                                  # мультиполи сверх mat_* (CSR, единицы mat_*)
        d["mp_ptr"] = [int(v) for v in ptr]; d["mp_n"] = f(mn); d["mp_s"] = f(ms)
    pp, pk, pv = machine.element_params() if hasattr(machine, "element_params") else (None, None, None)
    if pp is not None:                                   # параметры элементов (соленоид, матрица, края…)
        d["pr_ptr"] = [int(v) for v in pp]; d["pr_key"] = [str(k) for k in pk]; d["pr_val"] = [float(v) for v in pv]
    return d


def cavity_specs(machine):
    """Резонаторы установки для C++: [(id, x, y, z, nx, ny, nz, доля напряжения, свои V, φ, h — NaN: общие)]."""
    nan = float("nan")
    f = lambda v: nan if v is None else float(v)
    import math
    cr = lambda v: nan if v is None else math.radians(float(v))
    return [(c.cavity_id, *map(float, c.point), *map(float, c.normal), float(c.volt_share),
             f(getattr(c, "volt_mv", None)), f(getattr(c, "phase_deg", None)), f(getattr(c, "harmonic", None)),
             cr(getattr(c, "crab_deg", None)))
            for c in machine.cavities]


class ExtRing:
    label = "SynchrotronSim (расширение)"

    def __init__(self, lattice=1, start_before_first_m=None, sr=False, isr=False, rf=None,
                 design_mev=6000.0, nsl=None, order=None, seed=12345, ws=None, nsl_dev=None,
                 machine=None, source="db", _ring=None, radiation=None, kickers=None, apertures="db",
                 rf_mod=None, finish_m=None, nsl_el=None):
        """source="db" (по умолчанию) — решётка из модели `Machine` (`synchrotronsim.db`, ws ⇒ overlay):
        C++ получает массивы и не читает диск ни при сборке, ни при RESET; machine= — готовая Machine.
        source="csv" — C++ сам читает таблицы ws (как сервер; для сверок).
        radiation — off | mean | quantum (вместо флагов sr/isr); kickers — импульсные кикеры опыта
        (beam_injection.load_kickers), переживают RESET. apertures — камеры: "db" (по умолчанию) — apertures.csv
        (source="csv" — читает C++, иначе synchrotronsim.apertures по модели); None — без камер; массив (n, 5).
        finish_m — ОТКРЫТАЯ ЛИНИЯ: финиш в finish_m за выходом последнего магнита (портал; нужен и
        start_before_first_m); None — кольцо. nsl_el — срезы сектор/кик-тела отдельных элементов {j: n} поверх
        nsl/nsl_dev (часть свежего кольца: переживают RESET, копии наследуют)."""
        dn, do = _default_slices()
        self.lattice = int(machine.lattice_id if machine is not None else lattice)
        self.lead = start_before_first_m
        self.finish_m = None if finish_m is None else float(finish_m)
        if self.finish_m is not None and self.lead is None:
            raise ValueError("открытая линия (finish_m): задайте и start_before_first_m — расстояние до первого магнита")
        sr, isr = radiation_flags(radiation, sr, isr)
        self.sr, self.isr, self.rf, self.design_mev = bool(sr or isr), bool(isr), rf, float(design_mev)
        self.kickers = list(kickers or [])
        self.rf_mod = tuple(rf_mod) if rf_mod else (None, None)      # модуляция ВЧ (фаза, амплитуда): waveforms.Wave
        self.nsl = int(nsl or dn); self.order = int(order or do); self.seed = int(seed)
        self.nsl_dev = _nsl_dev_from(nsl_dev)
        self.nsl_el = _nsl_el_from(nsl_el)
        self.ws = ws
        self.source = "machine" if machine is not None else source
        if _ring is not None:                                        # clone(): готовое C++-кольцо
            self._r = _ring
            self.machine = None
            self._read_info()
            return
        rf_ = rf or {}
        common = dict(lead=float("nan") if self.lead is None else float(self.lead), design_mev=self.design_mev,
                      sr=self.sr, isr=self.isr, nsl=self.nsl, order=self.order,
                      rf=bool(rf), volt_mv=float(rf_.get("volt_mv", 0.0)), harmonic=float(rf_.get("harmonic", 0.0)),
                      phase_deg=float(rf_.get("phase_deg", 0.0)), seed=self.seed,
                      nsl_dev=self.nsl_dev, nsl_dev_explicit=True)
        if self.source == "csv":
            self.machine = None
            self._r = _eng_mod.Ring(lattice=self.lattice, ws=os.path.abspath(ws or WORKSPACE), **common)
        elif self.source in ("db", "machine"):
            if machine is None:
                from .db import Repository
                machine = Repository(overlay=ws).machine(self.lattice)
            self.machine = machine
            self._r = _eng_mod.Ring(spec=line_spec(machine), cavities=cavity_specs(machine),
                                    lattice=self.lattice, **common,
                                    finish=float("nan") if self.finish_m is None else self.finish_m)
        else:
            raise ValueError(f"ExtRing: source = db | csv, не {source!r}")
        if self.finish_m is not None:                                # открытая линия — до снимка свежего кольца
            self._r.set_finish(self.finish_m)
        for n in sorted(set(self.nsl_el.values())):                  # срезы отдельных элементов — до снимка
            self._r.set_nsl([j for j, m in sorted(self.nsl_el.items()) if m == n], n)
        self._fresh = self._r.snapshot()                            # свежее кольцо: RESET = откат к нему (мс)
        if self.rf and float(self.rf.get("freq_hz") or 0.0) > 0:     # как CppRing: частота — командой после сборки
            self._send_rf()
        if self.kickers:                                             # кикеры опыта переживают RESET (reset_to)
            self._r.set_kickers(kicker_tuples(self.kickers))
        if any(w is not None for w in self.rf_mod):                  # модуляция ВЧ — тоже
            if not self.rf:
                raise ValueError("ExtRing: модуляция ВЧ без ВЧ (rf=None)")
            self._r.set_rf_mod(*rf_mod_flats(*self.rf_mod))
        self._read_info()
        if isinstance(apertures, str) and apertures == "db":
            if self.source != "csv":                                 # csv — C++ прочёл apertures.csv сам
                from .apertures import for_machine
                a = for_machine(self.machine)                    # правила машины (таблица или документ)
                if np.any(a[:, 0]):
                    self._r.set_apertures(np.ascontiguousarray(a))
        else:
            self.set_apertures(apertures)

    @property
    def radiation(self):
        """Режим излучения кольца: off | mean | quantum."""
        return radiation_mode(self.sr, self.isr)

    def set_apertures(self, apertures):
        """Камеры элементов: (n_mag, 5) — shape (0 нет, 1 эллипс, 2 прямоугольник), ax, ay, dx, dy в м; None —
        снять. Заменяют apertures.csv, переживают RESET. Возврат self."""
        from .apertures import as_array
        self._r.set_apertures(as_array(apertures, self.n_mag))
        return self

    def apertures(self):
        """Текущие камеры элементов (n_mag, 5)."""
        return self._r.apertures()

    def track_loss(self, states, n_turns, limit=None, turn0=0):
        """Трек с учётом потерь: dict (synchrotronsim.apertures.losses) — final, alive, turn, elem, where, x, y, s."""
        from .apertures import losses
        raw = self._r.track_loss(self._states(states), int(n_turns), float(limit) if limit else 0.0, int(turn0))
        return losses(raw, self.s_in, self.s_out, self.circumference)

    def set_kickers(self, kickers):
        """Импульсные кикеры опыта (список dict, как beam_injection.load_kickers; [] — убрать). Удар — по
        абсолютному времени T = turn0·L + t (L — C_RF или периметр); переживают RESET. Возврат self."""
        tup = kicker_tuples(kickers)
        self._r.set_kickers(tup)
        self.kickers = list(kickers or [])
        return self

    def set_rf_mod(self, phase=None, amp=None):
        """Модуляция ВЧ (synchrotronsim.waveforms.Wave фазы в градусах и относительной амплитуды; None — канал
        выключен) по абсолютному времени опыта; переживает RESET. Возврат self."""
        if (phase is not None or amp is not None) and not self.rf:
            raise ValueError("set_rf_mod: кольцо построено без ВЧ (rf=None)")
        self._r.set_rf_mod(*rf_mod_flats(phase, amp))
        self.rf_mod = (phase, amp)
        return self

    # ---- копии и откат ----------------------------------------------------------------------------
    def clone(self):
        """Независимая копия кольца со всеми текущими возмущениями и ВЧ (для параллельной работы в потоках)."""
        import copy
        c = copy.copy(self)
        c.rf = dict(self.rf) if self.rf else self.rf
        c._r = self._r.clone()
        return c

    def snapshot(self):
        """Снимок живого состояния (магниты с возмущениями, срезы, ВЧ, кикеры, опорная энергия); вернуть — restore(snap)."""
        return (self._r.snapshot(), dict(self.rf) if self.rf else self.rf, list(self.kickers), tuple(self.rf_mod),
                self.design_mev)

    def restore(self, snap):
        """Откат к снимку без пересборки. Номер запроса (зерно ISR) не откатывается."""
        s, rf = snap[0], snap[1]
        self._r.restore(s)
        self.rf = dict(rf) if rf else rf
        if len(snap) > 2:
            self.kickers = list(snap[2])
        if len(snap) > 3:
            self.rf_mod = tuple(snap[3])
        if len(snap) > 4:
            self.design_mev = float(snap[4])
        return self

    def _read_info(self):
        r = self._r
        self.n_mag, self.circumference, self.n_pieces = int(r.n_mag), float(r.circumference), int(r.n_pieces)
        inf = r.info()
        self.s_in, self.s_out = inf["s_in"], inf["s_out"]
        self.kinds = list(inf["kinds"])
        self.names = [n if n else "-" for n in inf["names"]]

    # ---- ВЧ ---------------------------------------------------------------------------------------
    def _send_rf(self):
        rf = self.rf or {}
        self._r.set_rf(True, float(rf.get("volt_mv", 0.0)), float(rf.get("harmonic", 0.0)),
                       float(rf.get("phase_deg", 0.0)), float(rf.get("freq_hz") or 0.0))

    def set_rf(self, **kw):
        if not self.rf:
            raise ValueError("set_rf: кольцо построено без ВЧ (rf=None)")
        self.rf = {**self.rf, **kw}
        self._send_rf()
        return self

    # ---- опорная энергия (подъём энергии, synchrotronsim.ramp) --------------------------------------
    def set_energy(self, mev):
        """Опорная энергия кольца на ходу, МэВ: коэффициенты СИ изгибов (∝ γ³ и γ^2.5), нормировка удара ВЧ, β(δ)
        часов и кикеров. Поля магнитов нормированы на опорную жёсткость ⇒ магниты идеально следуют энергии.
        Переживает RESET; кольцо на E бит-в-бит равно собранному сразу на E. Возврат self."""
        self._r.set_energy(float(mev))
        self.design_mev = float(mev)
        return self

    def rf_circumference(self):
        f = float((self.rf or {}).get("freq_hz") or 0.0)
        return self.rf["harmonic"] * C_LIGHT / f if f > 0 else self.rev_length()

    def _mass_charge(self):
        return tuple(self._r.particle())

    def rev_length(self):
        """c·T0 опорной частицы, м: периметр у электрона (соглашение β = 1), C/β0 у прочих частиц."""
        m, q = self._mass_charge()
        if m == MC2_MEV and abs(q) == 1.0:
            return self.circumference
        return self.circumference / self.beta(0.0)

    def rf_frequency(self):
        f = float((self.rf or {}).get("freq_hz") or 0.0)
        return f if f > 0 else self.rf["harmonic"] * C_LIGHT / self.rev_length()

    # ---- трекинг (пакеты; GIL отпущен внутри) -------------------------------------------------------
    @staticmethod
    def _states(states):
        return np.ascontiguousarray(np.asarray(states, float).reshape(-1, 6))

    # turn0 — номер первого оборота от начала отсчёта часов импульсных кикеров (без кикеров не влияет)
    def track(self, states, n_turns=1, turn0=0):
        return self._r.track(self._states(states), int(n_turns), int(turn0))

    def track_tbt(self, states, n_turns, limit=None, turn0=0):
        return self._r.track_tbt(self._states(states), int(n_turns), float(limit) if limit else 0.0, int(turn0))

    def track_tbt_from(self, states, k, n_turns, limit=None, t0=0.0, turn0=0):
        """Пооборотный трек со стартом с ВЫХОДА элемента k (строка k track_elements): строка 0 — старт, 1 —
        плоскость после остатка оборота, далее полные обороты; t0 — время начала оборота (у состояний из
        track_elements частицы с t = 0 на плоскости — 0)."""
        return self._r.track_tbt_from(self._states(states), int(k), float(t0), int(n_turns),
                                      float(limit) if limit else 0.0, int(turn0))

    def track_elements(self, states, turn0=0):
        return self._r.track_elements(self._states(states), int(turn0))

    def track_bpm(self, states, n_turns, rows, turn0=0):
        """Пооборотные состояния в строках rows (как строки track_elements: j — выход магнита j, n_mag — плоскость)
        за n_turns оборотов: (n, n_turns, |rows|, 6), NaN после потери (в обороте потери — строки до места потери).
        Оборот — как track (ВЧ, часы, кикеры, камеры): оборот 0 ≡ track_elements, оборот k ≡ track_elements от
        состояния после k оборотов. Показания BPM по оборотам для режима первого оборота и захвата ВЧ."""
        u, inv = bpm_rows(rows, self.n_mag)
        out = self._r.track_bpm(self._states(states), int(n_turns), u.tolist(), int(turn0))
        return out[:, :, inv, :] if len(u) != len(inv) or np.any(inv != np.arange(len(inv))) else out

    def track_accum(self, states, n_turns, rows="all", what="mean", every=1, limit=None, turn0=0, ref="auto",
                    tbt_rows=None, schedule=None):
        """Кусок с накоплением средних по строкам и оборотам в ядре и расписанием параметров по оборотам — как
        ring_cpp.CppRing.track_accum (тот же разбор, ring_cpp.accum_result), строки в рамке элементов (без поворота
        в опорную). После куска с расписанием ВЧ кольца (rf) — значения последнего оборота."""
        from ring_cpp import (ACCUM_WHAT, SCHED_RF, SCHED_CAV, accum_rows, accum_ref, schedule_flat, schedule_last,
                              accum_result)
        if what not in ACCUM_WHAT:
            raise ValueError(f"track_accum: what — {', '.join(ACCUM_WHAT)}, не {what!r}")
        u, inv = accum_rows(rows, self.n_mag, self.kinds)
        tu, tinv = accum_rows(tbt_rows, self.n_mag, self.kinds) if tbt_rows is not None else (np.zeros(0, int),) * 2
        mode, ref_arr = accum_ref(ref, self.n_mag)
        names, js, ids, lens, vals = sch = schedule_flat(schedule, self.n_mag)
        if any(nm in SCHED_RF + SCHED_CAV for nm in names) and not self.rf:
            raise ValueError("track_accum: расписание ВЧ — кольцо построено без ВЧ (rf=None)")
        f = lambda v: np.ascontiguousarray(np.asarray(v, float).ravel())
        loss, sums, ref_all, tbt = self._r.track_accum(
            self._states(states), int(n_turns), [int(v) for v in u], [int(v) for v in tu], ACCUM_WHAT[what],
            int(every), float(limit) if limit else 0.0, int(turn0), mode, f(ref_arr), np.zeros(0), list(names),
            [int(v) for v in js], list(ids), [int(v) for v in lens], f(vals))
        if names and int(n_turns) > 0:
            kw = {("volt_mv" if nm == "RF_VOLT" else "phase_deg"): v
                  for nm, _, _, v in schedule_last(sch, int(n_turns)) if nm in SCHED_RF}
            if kw:
                self.rf = {**self.rf, **kw}
        return accum_result(loss, sums, ref_all, tbt, u, inv, tu, tinv, self.s_in, self.s_out, self.circumference)

    def track_pieces(self, states):
        return self._r.track_pieces(self._states(states))

    def piece_meta(self):
        return [tuple(t) for t in self._r.piece_meta()]

    def junction(self, states, A, B):
        fa = np.ascontiguousarray(np.asarray(A, float).reshape(12))
        fb = np.ascontiguousarray(np.asarray(B, float).reshape(12))
        return self._r.junction(self._states(states), fa, fb)

    def beta(self, delta):
        pc = self.design_mev * (1.0 + delta)
        m = self._r.particle()[0]                                  # частица кольца (set_particle; электрон по умолчанию)
        return pc / math.sqrt(pc * pc + m * m)

    def set_particle(self, mass_mev, charge):
        """Частица пучка: масса, МэВ, и заряд в e со знаком (synchrotronsim.particles); переживает RESET и копии."""
        self._r.set_particle(float(mass_mev), float(charge))
        return self

    # ---- возмущения (семантика CppRing) ----------------------------------------------------------
    _CMD = {"KICK": "kick", "VKICK": "vkick", "YAW": "yaw", "DK": "dk", "DKV": "dkv", "DSK": "dsk",
            "DK2": "dk2", "DK3": "dk3", "BSCALE": "bscale", "FSE": "fse"}
    _ADDITIVE = {"dks": "DK", "dkvs": "DKV", "dsks": "DSK", "dk2s": "DK2", "dk3s": "DK3"}

    # живое рассогласование элемента: команда → номер компоненты ядра (dx dy dz dyaw dpitch droll)
    MISALIGN = {"DX": 0, "DY": 1, "DZ": 2, "DYAW": 3, "DPITCH": 4, "DROLL": 5}
    MISALIGN_KW = {"dxs": "DX", "dys": "DY", "dzs": "DZ", "dyaws": "DYAW", "dpitches": "DPITCH", "drolls": "DROLL"}

    def _apply(self, cmds):
        from ring_cpp import mp_cmd
        for cmd, j, v in cmds:
            c = self.MISALIGN.get(cmd)
            mp = None if c is not None else mp_cmd(cmd)
            if c is not None:
                self._r.misalign(int(j), c, float(v))
            elif mp is not None:                              # мультиполь DMN<n>/DMS<n> (аддитивный)
                self._r.dmp(int(j), mp[0], mp[1], float(v))
            else:
                getattr(self._r, self._CMD[cmd])(int(j), float(v))

    def _misalign_cmds(self, channels):
        out = []
        for name, pairs in channels.items():
            cmd = self.MISALIGN_KW.get(name)
            if cmd is None:
                raise ValueError(f"рассогласование: канал {name} неизвестен (допустимы {sorted(self.MISALIGN_KW)})")
            out += [(cmd, int(j), float(v)) for j, v in pairs]
        return out

    def set_misalign(self, **channels):
        """Живое рассогласование поверх текущего БЕЗ RESET: dxs/dys/dzs/dyaws/dpitches/drolls=[(j, v)] — «задать»
        компоненту от номинала в своей рамке элемента (как errors.py). Возврат self."""
        self._apply(self._misalign_cmds(channels))
        return self

    def reset(self):
        """RESET: магниты свежего кольца (откат к снимку после сборки, без пересборки), ВЧ — текущий."""
        self._r.reset_to(self._fresh)
        return self

    def apply_perturb(self, kicks=(), vkicks=(), dks=(), dsks=(), dk2s=(), dk3s=(), dkvs=(), bscales=(), fses=(),
                      mpoles=(), **misalign):
        """RESET + новый набор транзитных возмущений — как CppRing.apply_perturb (ВЧ переживает RESET);
        dxs/dys/dzs/dyaws/dpitches/drolls — живое рассогласование элементов; mpoles=[(j, n, skew, Δ)] — мультиполи."""
        from ring_cpp import mpole_cmds
        new = [(cmd, int(j), float(v)) for cmd, pairs in (("KICK", kicks), ("VKICK", vkicks), ("DK", dks),
                                                          ("DSK", dsks), ("DK2", dk2s), ("DK3", dk3s),
                                                          ("DKV", dkvs), ("BSCALE", bscales), ("FSE", fses))
               for j, v in pairs] + mpole_cmds(mpoles) + self._misalign_cmds(misalign)
        self.reset()
        self._apply(new)
        return self

    def add_perturb(self, **channels):
        from ring_cpp import mpole_cmds
        new = []
        for name, pairs in channels.items():
            if name == "mpoles":
                new += mpole_cmds(pairs)
                continue
            cmd = self._ADDITIVE.get(name)
            if cmd is None:
                raise ValueError(f"add_perturb: канал {name} не аддитивный (допустимы {sorted(self._ADDITIVE)})")
            new += [(cmd, int(j), float(v)) for j, v in pairs]
        self._apply(new)
        return self

    def set_kicks(self, kicks=(), vkicks=()):
        self._apply([("KICK", j, v) for j, v in kicks] + [("VKICK", j, v) for j, v in vkicks])
        return self

    def set_bend_scale(self, pairs=()):
        self._apply([("BSCALE", j, f) for j, f in pairs])
        return self

    def analytic(self, what, payload):
        """Линейная аналитика ядра (src/analytic_linear.h; = команда ANALYTIC сервера): плоский массив, разбор —
        ring_matrix (engine="cpp")."""
        return self._r.analytic(int(what), [float(v) for v in np.asarray(payload, float).ravel()])

    def analytic_map(self, payload):
        """Отображение оборота рядами (src/analytic_map.h; = команда ANMAP сервера): плоский массив, разбор —
        ring_map (engine="cpp")."""
        return self._r.analytic_map([float(v) for v in np.asarray(payload, float).ravel()])

    def close(self):                           # совместимость с CppRing (процесса нет)
        self._r = None
