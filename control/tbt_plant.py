# -*- coding: utf-8 -*-
"""НЕЛИНЕЙНЫЙ plant: реальный пучок в радиационном кольце СИЛА-26 за тем же интерфейсом Plant.

В отличие от RingPlant (линейная матрица орбиты — для БЫСТРЫХ опытов с ОС), здесь динамика настоящая:
кольцо с СИ+ВЧ (фаза 165°, пучок живёт тысячи оборотов), пучок из NP частиц ведём track_tbt чанками
по STRIDE оборотов (самосогласованный z), а показания сенсоров снимаем СНИМКОМ track_elements —
центроид пучка вдоль линии (готча: выход track_elements НЕ переносим в следующий чанк, его z = путь).
Проверенный рецепт из fofb_sim.py ([[dynamics-time-domain-foundation]]), обёрнутый в контракт Plant,
чтобы ТОТ ЖЕ планировщик и ТЕ ЖЕ плагины гоняли против реальной нелинейной машины (режимы 2/3).

Ключевое разделение:
  • ДИНАМИКА — нелинейная, на 6D-кольце с СИ+ВЧ (track_tbt);
  • МОДЕЛЬ регулятора (build_response) — ЛИНЕЙНАЯ матрица отклика с RingModel (4D), как на реальной
    машине: SVD-петля обращает линейную модель и применяет её к нелинейной реальности. Зазор
    модель↔реальность — ровно предмет опытов режима 2.

Актуаторы (schema): кики корректоров hkick/vkick; opt-in (rf_actuator=True) — ЧАСТОТА ВЧ `rf.freq` (Δf от
номинала h·c/C, Гц: актуатор энергии пучка, контур control/controllers/rf_frequency.py); opt-in
(rf_phase_actuator=True) — ФАЗА ВЧ `rf.phase` (Δφ, градусы: динамический актуатор — синхротронные колебания,
петля фазы; на замкнутую орбиту не влияет, квазистатического отклика нет). Возмущение длины
кольца (disturbance quantity=circumference, ΔC) plant вносит как эквивалентную длину ВЧ-оборота C_RF − ΔC; шум
фазы и амплитуды ВЧ (quantity=rf_phase / rf_amp): тоны — непрерывной модуляцией ВЧ в ядре (часы опыта: turn0 —
номер оборота от t = 0), блуждания — сдвигом на такт.
Сенсоры (observables): ebpm.x/ebpm.y (орбита в
мониторах), photon.x/photon.y (центроид фотонного пучка в прямых промежутках, x+d·x'); history хранит
снимок (x, px, y, py) во всех мониторах → фазовый портрет и датчики плоскости для режима 2. Возмущение —
feed-down квадруполей по фикс. пространственному паттерну (амплитуда статична/медленна); опц. впрыск
пользователя через state.dynamics (режим 5).
"""
import math
import os
from collections import deque

os.environ.setdefault("SS_SECTOR", "1")

import numpy as np

import ring_cpp
import ring_analysis as ra
import disturbance as dist

from .state import Schema, History, BeamSnapshot, UndulatorConfig, OpticsView
from .controller import ResponseMatrix
from .ring_model import RingModel, ID_POLE_DEVS, id_devices
from .observer import Observer, ObsContext

STRIDE = 15                                                   # оборотов в одном базовом такте планировщика
NP = 12                                                       # частиц в пучке
PHASE_DEG = 165.0                                             # фаза ВЧ для 6D-трекинга ([[dynamics-time-domain-foundation]])
# Полюса ондуляторов (короткие секторные диполи-«жёсткий край», θ ≈ 3e-4): им хватает 1 среза — на СИЛА-26 это
# 2280 из 4882 элементов и половина цены трекинга. С 1 срезом против 8: тюн −2e-8, орбита 5e-12, частица через
# 200 оборотов (СИ+ВЧ) 2e-5 от амплитуды; трекинг вдвое быстрее. Включается id_pole_nsl (клиент — по умолчанию 1).


def _check_planes(who, actuators, observables, hk_ids, vk_ids):
    """Орбитный отклик есть только у своей плоскости: ebpm.x ← hkick, ebpm.y ← vkick. Без проверки контур с
    актуаторами «corr.» получал для vkick столбцы hkick (матрица [Hc | Hc]) и делил коррекцию x поровну с
    вертикальными корректорами."""
    own = {("ebpm.x",): set(hk_ids), ("ebpm.y",): set(vk_ids)}.get(tuple(observables))
    if own is None:
        return
    bad = [a for a in actuators if a not in own]
    if bad:
        raise ValueError(f"{who}: у {observables[0]} нет отклика на актуаторы другой плоскости: {bad[:4]}"
                         f"{' …' if len(bad) > 4 else ''} (задайте actuator контура — hkick для x, vkick для y)")


class TbtPlant:
    def __init__(self, lattice=26, nsl=8, n_part=NP, stride=STRIDE, dist_amp=0.3e-6,
                 dist_rho=1.0, meas_noise=0.0, settle_turns=300, seed=1, dist_seed=11, n_photon=8,
                 avg_chunks=9, resp_dims=4, sr=True, disturbance_spec=None, gap_mm=5.0, observer=None,
                 relative_orbit=False, rf_actuator=False, center_bunch=None, id_pole_nsl=None, nsl_dev=None,
                 machine=None, rf_phase_actuator=False, beam=None, order=4, edge_order=1, radiation=None,
                 apertures="db", rf_phase_deg=None, particle=None):
        if machine is None:                                   # машина — документ (docs/DATA_PROTOCOL.md); нет — из хранилища
            from synchrotronsim.store import open_store
            machine = open_store().machine(lattice)
        if particle is not None:                              # частица пучка поверх паспорта (synchrotronsim.particles):
            from synchrotronsim.model import with_particle    # в паспорт машины — её берут оба кольца (RingModel, 6D)
            machine = with_particle(machine, particle)
        self.machine = machine
        lattice = int(machine.lattice_id)
        # срезы сектор/кик-тела по типу устройства: nsl_dev — полный набор (напр. рекомендация nsl_convergence.py),
        # id_pole_nsl — короткий путь «полюса ИД на N срезах»; оба — поверх nsl
        nsl_dev = dict(nsl_dev or {})
        if id_pole_nsl:
            from synchrotronsim.machines import family
            poles = set(ID_POLE_DEVS) | {str(d) for d in machine.elements.device_type
                                         if family(str(d)) in ID_POLE_DEVS}   # und_UPP_2… — второй тип ИД
            nsl_dev.update({d: int(id_pole_nsl) for d in sorted(poles)})
        nsl_dev = nsl_dev or None
        self.stride = stride
        self.gap_mm = float(gap_mm)                           # стартовый зазор ондуляторов (мм); живёт в state.undulators
        self.sr = bool(sr)                                    # СИ вкл/выкл (режим 2: затухание vs сохранение)
        self.meas_noise = meas_noise
        self.settle_turns = settle_turns
        self.avg_chunks = avg_chunks                          # окно усреднения орбиты ≈ такт (бетатрон усредняется)
        self.lattice = lattice; self.nsl = nsl
        self.resp_dims = resp_dims                            # 4 — модель контура 4D (δ=0); 6 — на своём 6D-кольце (LOCO-подобно)
        self._seed = seed
        self._rng = np.random.default_rng(seed)

        # --- индексы/источники/K1L из RingModel (его 4D-кольцо) + матрицы отклика 4D-модели
        model = RingModel(lattice=lattice, nsl=nsl, n_photon=n_photon, machine=machine)
        self.corr = model.corr; self.mon = model.mon; self.quads = model.quads
        self.K1L = np.asarray(model.K1L, float)
        self.hk_ids = list(model.hk_ids); self.vk_ids = list(model.vk_ids)
        self.SIDX = np.asarray(model.photon_rows, int)                 # источники ИД (как в каскаде B)
        self.DVEC = float(model.photon_d)                              # плечо источник→экран, м
        self.bpm = model.bpm                                           # карта имён BPM ↔ индексов орбиты
        self.correctors = model.correctors                             # карта имён корректоров ↔ индексов актуаторов
        self.magnets = model.magnets                                   # карта имён ВСЕХ магнитов ↔ индексов элементов
        if resp_dims == 4:
            self.Hc = model.response(self.hk_ids, ["ebpm.x"])["ebpm.x"]    # 4D-модель корректор→орбита (δ=0)
            self.Hcy = model.response(self.vk_ids, ["ebpm.y"])["ebpm.y"]
        alphac0 = None                                        # αc 4D-кольца — фаза ВЧ по умолчанию у не-электрона
        if rf_phase_deg is None and not machine.particle.is_electron:
            alphac0 = float(ra.twiss(model.ring)["alphac"])
        model.close()
        self._col = {p: i for i, p in enumerate(self.hk_ids)}
        self._col.update({p: i for i, p in enumerate(self.vk_ids)})
        self.n_mon = len(self.mon); self.n_corr = len(self.corr); self.n_quad = len(self.quads)
        self.mon_ids = [f"ebpm.{j:03d}" for j in range(self.n_mon)]

        # --- нелинейное кольцо (6D, СИ+ВЧ): динамика пучка
        from synchrotronsim.machines import info_of
        inf = info_of(machine)                                # паспорт — из документа машины
        # настройки ядра (Experiment.kernel): порядок сектор/кик-тела, грани 2-го порядка, излучение off|mean|quantum
        # (поверх sr), камеры (apertures.csv машины | None | массив), фаза ВЧ (по умолчанию PHASE_DEG)
        if radiation is not None:
            self.sr = radiation != "off"
        from synchrotronsim import particles as _pt
        self.particle = _pt.get(getattr(machine.meta, "particle", None) if machine.meta is not None else None)
        if rf_phase_deg is None:
            rf_phase_deg = PHASE_DEG                          # электрон (выше критической энергии) — прежняя фаза
            if not self.particle.is_electron:                 # прочие частицы: ниже перехода (η < 0) устойчива
                from synchrotronsim.energy import slip_factor  # зеркальная фаза 180° − φ (тот же sin — тот же
                eta = float(slip_factor(alphac0, float(inf["energy_mev"]), self.particle))   # баланс U₀)
                if eta < 0.0:
                    rf_phase_deg = 180.0 - PHASE_DEG
        self.ring = ring_cpp.CppRing(lattice=lattice, sr=self.sr, machine=machine,
            rf={"volt_mv": inf["rf"][0], "harmonic": inf["rf"][1], "phase_deg": float(rf_phase_deg)},
            design_mev=inf["energy_mev"], nsl=nsl, nsl_dev=nsl_dev, order=int(order), edge_order=int(edge_order),
            radiation=radiation, apertures=apertures)
        if resp_dims == 6:                                    # модель контура снята на 6D-равновесии своего кольца
            self.Hc = self._build_resp_6d("ebpm.x", "hkick")  # (дисперсия/энергия в горизонтали учтены — как LOCO)
            self.Hcy = self._build_resp_6d("ebpm.y", "vkick")
        self.CO = ra.closed_orbit(self.ring, dims=6)
        # --- ВЧ: номинальная частота h·c/C; opt-in актуатор rf.freq (Δf, Гц) + возмущение длины кольца ΔC
        self._rf0 = dict(self.ring.rf)                        # исходный ВЧ (для точного возврата к номиналу)
        self.F0 = float(self.ring.rf_frequency())             # номинал f_RF = h·c/C, Гц
        self.rf_ids = ["rf.freq"] if rf_actuator else []
        self.rf_phase_ids = ["rf.phase"] if rf_phase_actuator else []   # фаза ВЧ: Δφ, градусы
        self._rf_key = (0.0, 0.0, 0.0, 0.0); self.rf_df = 0.0; self.rf_dC = 0.0   # применённые Δf (Гц) и ΔC (м)
        self.rf_dphase = 0.0; self.rf_damp = 0.0                     # применённые Δφ (град) и ΔV/V
        self.rf_manual_df = 0.0                               # ручной сдвиг частоты резонатора, Гц (окно «Резонатор ВЧ»)
        # потеря энергии за оборот U₀ (МэВ) — энергобаланс равновесной частицы на резонаторе (конец пролёта):
        # V·sin(φ + 2πh·t_co/C_RF) = U₀ (δ_co ≈ 0); от ВЧ не зависит — для ямы при любых V, φ, f
        self.U0_mev = float(self._rf0["volt_mv"]) * math.sin(math.radians(float(self._rf0["phase_deg"])) +
                                                             2.0 * math.pi * float(self._rf0["harmonic"]) *
                                                             float(self.CO[4]) / float(self.ring.rf_circumference()))
        if abs(self.particle.charge) != 1.0:                  # энергия частицы заряда q: |q|·V·sin(…)
            self.U0_mev *= abs(self.particle.charge)
        self._u0_co = np.asarray(self.CO, float).copy()       # орбита последнего решения U₀ (тёплый старт)
        self._u0_key = None                                   # машина, для которой решён U₀ (None — сборочная)
        self.long_tbt = None                                  # (частица, оборот, [t, δ]) последнего такта — портрет ВЧ
        self.long_rf = None                                   # (φ_прог, h, C_RF) ВЧ, с которым трекался этот такт
        self.TREV = float(inf.get("t_rev", 0.0)) or self._trev_from_ring()
        # ондуляторы: полюса устройства (s-порядок ↔ group_id) — им живой зазор масштабирует изгиб (BSCALE); якорь —
        # выходной полюс (остаточный орбитный кик от неидеального замыкания I1, привязка сцены)
        self._und_poles = dict(id_devices(self.ring.mags))
        self._und_anchor = {gid: poles[-1] for gid, poles in self._und_poles.items()}
        try:
            import undulator_sr as _sr
            self._und_sr = _sr; self._und_Kref = float(_sr.K_of_B0(_sr.B0_of_gap(_sr.P.gap_ref)))
        except Exception:
            self._und_sr = None; self._und_Kref = None
        # машина конструктора несёт тип КАЖДОГО ондулятора: масштаб полюсов — по закону зазора его типа
        self._und_fn = {}
        if getattr(machine, "undulator_types", ()):
            from synchrotronsim.response import _gap_scale_fn
            for gid in self._und_poles:
                p = machine.undulator_params(gid)
                if p is not None:
                    self._und_fn[gid] = _gap_scale_fn(p)

        # --- многоканальное возмущение из disturbance_spec (режим 4): plant владеет Disturbance,
        #     вливаем её в kick_lists каждый шаг. При spec=None — прежний скалярный путь PATX/PATY.
        self.dist_seed = dist_seed
        self._dist_spec0 = disturbance_spec                   # закон из конструктора — для пересборки в reset
        self.dist = dist.Disturbance(disturbance_spec, self.ring, seed=dist_seed) if disturbance_spec else None
        self._noise_rev = None                               # ревизия ЖИВОГО закона шума (state.noise), подхват на лету
        self._applied = {}                                   # последнее применённое возмущение (offsets/field) — read-only для state.machine
        self._t = 0.0; self._dt = self.stride * self.TREV    # время/шаг для временных законов возмущения
        self._turn_origin = 0                                 # оборот, принятый за t = 0 часов ядра (после settle)
        rb = np.random.default_rng(seed + 4)
        if beam:                                              # пучок опыта (synchrotronsim.beam.from_spec) вокруг CO
            from synchrotronsim.beam import from_spec
            self._bunch0 = np.ascontiguousarray(from_spec(beam, ring=self.ring, orbit=self.CO, seed=seed + 4))
        else:
            self._bunch0 = np.array([self.CO + np.array(
                [rb.normal(0, 5e-6), 0, rb.normal(0, 5e-6), 0, 0, rb.normal(0, 1e-3)]) for _ in range(n_part)])

        # --- возмущение: фикс. пространственный паттерн feed-down (СКО = dist_amp), амплитуда во времени
        rp = np.random.default_rng(dist_seed)
        self.PATX = rp.normal(0, 1, self.n_quad); self.PATX *= 1.0 / np.std(self.PATX)
        self.PATY = rp.normal(0, 1, self.n_quad); self.PATY *= 1.0 / np.std(self.PATY)
        self.dist_amp = dist_amp; self.dist_rho = dist_rho
        self._amp = dist_amp

        self.bunch = None; self.alive = True; self.turn = 0
        self._last_kick = None                                # кэш применённого набора (пропуск apply_perturb)
        self.centroid_tbt = []                                # пооборотный центроид (x,px,y,py) — фазовый портрет
        self._buf = deque(maxlen=self.avg_chunks)             # окно орбит для усреднения бетатрона (как такт в fofb_sim)
        self._snap_buf = deque(maxlen=self.avg_chunks)        # окно снимков ВСЕЙ линии → state.beam (снимок+среднее)
        # Observer собирает наблюдаемые из усреднённого сырья; дефолт — орбита (+ свет, если есть источники)
        subs = ["ebpm.x", "ebpm.y"] + (["photon.x", "photon.y"] if self.SIDX.size else [])
        self.observer = observer or Observer(subscribe=subs)
        self._rf_waves_key = None

        # опорная (golden) орбита на BPM: невозмущённое кольцо (design), замкнутая орбита в мониторах.
        # При relative_orbit показания BPM отдаём ОТНОСИТЕЛЬНО неё → отклонения (≈0 на невозмущённой машине;
        # возмущение/коррекция видны как уход от нуля). НЕ трогает трекинг/карты/токи — только отчёт о показании.
        self.relative_orbit = bool(relative_orbit)
        self.ref_x = np.zeros(self.n_mon); self.ref_y = np.zeros(self.n_mon)
        # center_bunch: центроид пучка — ТОЧНО на замкнутую орбиту (убираем КОГЕРЕНТНЫЙ стартовый сдвиг центроида
        # по энергии ~σ_δ/√N ≈ 350 ppm при N=8 → через дисперсию горизонт. синхротронный переходник ±10 мкм,
        # затухающий ~τ_δ ≈ 4660 об). Разброс по частицам (размер пучка) сохраняется. None → как раньше: только
        # при relative_orbit (кокпит — старт у нуля, без долгого звона); True — и при абсолютных BPM.
        self.center_bunch = self.relative_orbit if center_bunch is None else bool(center_bunch)
        if self.center_bunch:
            self._bunch0 = self._bunch0 - (self._bunch0.mean(axis=0) - self.CO)
        if self.relative_orbit:
            try:                                                  # ТОЙ ЖЕ измерит. цепью, что _measure, но без возмущения:
                self.ring.apply_perturb()                         # design (корректоры=0, возмущение off)
                self._last_kick = None
                rb = self._bunch0.copy()
                for _ in range(max(0, int(round(self.settle_turns / self.stride)))):   # декогеренция бетатрона
                    rb = np.asarray(self.ring.track_tbt(rb.tolist(), self.stride))[:, self.stride, :]
                snaps = [np.mean(np.asarray(self.ring.track_elements(rb.tolist())), axis=0)
                         for _ in range(max(1, self.avg_chunks))]  # усреднение окна ≈ такт (как BPM-показание)
                ref = np.mean(snaps, axis=0)
                self.ref_x = ref[self.mon, 0].copy(); self.ref_y = ref[self.mon, 2].copy()
            except Exception:
                pass

    def _trev_from_ring(self):
        C = float(getattr(self.ring, "circumference", 1110.089))
        p = getattr(self, "particle", None)
        if p is not None and not p.is_electron and hasattr(self.ring, "rev_length"):
            C = float(self.ring.rev_length())                 # период обращения C/(β0·c) у не-электрона
        return C / 2.99792458e8

    # --- контракт Plant --------------------------------------------------------------------------
    def schema(self):
        return Schema(self.hk_ids + self.vk_ids + self.rf_ids + self.rf_phase_ids)

    def history(self):
        return History(self.mon_ids, moments=("x", "px", "y", "py"))

    def build_response(self, actuators, observables):
        if list(actuators) == self.rf_ids and self.rf_ids:     # частота ВЧ → наблюдаемые (через Observer)
            return self._build_rf_resp(list(observables))
        if self.rf_phase_ids and list(actuators) == self.rf_phase_ids:
            raise ValueError("TbtPlant: у фазы ВЧ (rf.phase) нет квазистатического отклика орбиты — актуатор "
                             "динамический (петля фазы по пооборотным данным)")
        _check_planes("TbtPlant", actuators, observables, self.hk_ids, self.vk_ids)
        cols = [self._col[a] for a in actuators]
        if tuple(observables) == ("ebpm.x",):
            return ResponseMatrix(self.Hc[:, cols], self.mon_ids, actuators)
        if tuple(observables) == ("ebpm.y",):
            return ResponseMatrix(self.Hcy[:, cols], self.mon_ids, actuators)
        raise ValueError(f"TbtPlant: наблюдаемая {observables} не поддержана (линейная модель знает ebpm.x/y)")

    def fingerprint(self):
        return ("tbt", self.resp_dims, self.Hc.shape)

    # --- ВЧ-частота: применение и отклик --------------------------------------------------------------
    def _set_rf(self, df, dC, dph=0.0, dam=0.0):
        """Резонатор на f = F0 + Δf при длине кольца, растянутой на ΔC. Растяжение = лишний путь ΔC за оборот
        ⇔ часы ВЧ уходят на C_RF − ΔC: f_eff = h·c/(h·c/f − ΔC). Фаза φ0 + Δφ (град), напряжение V0·(1 + Δa).
        Все нули ⇒ ровно исходный ВЧ (бит-в-бит)."""
        base = dict(self._rf0)
        if dph:
            base["phase_deg"] = float(self._rf0["phase_deg"]) + float(dph)
        if dam:
            base["volt_mv"] = float(self._rf0["volt_mv"]) * (1.0 + float(dam))
        if df == 0.0 and dC == 0.0:
            self.ring.rf = base; self.ring._send_rf()
        else:
            hc = float(self._rf0["harmonic"]) * 2.99792458e8
            dCt = dC                                          # лишний путь ΔC — лишнее время ΔC/(β0·c)
            if dC and not self.particle.is_electron:
                dCt = dC / float(self.ring.beta(0.0))
            self.ring.rf = dict(base, freq_hz=hc / (hc / (self.F0 + df) - dCt)); self.ring._send_rf()
        self.rf_df, self.rf_dC = float(df), float(dC)
        self.rf_dphase, self.rf_damp = float(dph), float(dam)

    def _apply_rf(self, state):
        """Частота ВЧ (актуатор rf.freq) + возмущение длины кольца → резонатор. ΔC зовём РАЗ за такт (walk)."""
        df = float(state.actual["rf.freq"] + state.dynamics["rf.freq"]) if self.rf_ids else 0.0
        df += self.rf_manual_df                                   # ручной сдвиг частоты (поверх контура ВЧ)
        dC = self.dist.circumference(self._t, self._dt) if self.dist is not None else 0.0
        dph = float(state.actual["rf.phase"] + state.dynamics["rf.phase"]) if self.rf_phase_ids else 0.0
        wph, wam = self.dist.rf_offsets(self._t, self._dt) if self.dist is not None else (0.0, 0.0)
        dph += wph
        if (df, dC, dph, wam) != self._rf_key:
            self._set_rf(df, dC, dph, wam)
            self._rf_key = (df, dC, dph, wam)

    def set_cavity(self, volt_mv=None, phase_deg=None, df_hz=None):
        """Неидеальный резонатор на ходу: амплитуда V (МВ), фаза φ (град), ручной сдвиг частоты Δf (Гц, поверх
        контура ВЧ). Применяется на следующем шаге (команда RF ядру, без пересборки); пучок отвечает синхротронными
        колебаниями вокруг новой синхронной точки."""
        if volt_mv is not None:
            self._rf0["volt_mv"] = float(volt_mv)
        if phase_deg is not None:
            self._rf0["phase_deg"] = float(phase_deg)
        if df_hz is not None:
            self.rf_manual_df = float(df_hz)
        self._rf_key = None                                       # заставить _apply_rf переслать ВЧ

    def _apply_rf_waves(self):
        """Тоны шума ВЧ (disturbance quantity=rf_phase/rf_amp, форма tone) → непрерывная модуляция ВЧ в ядре."""
        ph, am = self.dist.rf_waves() if self.dist is not None else (None, None)
        key = (None if ph is None else tuple(ph.flat()), None if am is None else tuple(am.flat()))
        if key != self._rf_waves_key:
            self.ring.set_rf_mod(phase=ph, amp=am)
            self._rf_waves_key = key

    def u0_now(self, max_iter=3, eps=1e-8, step_tol=1e-7):
        """Потеря энергии за оборот U₀ (МэВ) ТЕКУЩЕЙ машины — зазоры ондуляторов (один на 5 мм ≈ 14,5 кэВ/об на
        реш. 26), кики, ряби поля, частота ВЧ (сдвиг энергии δs меняет излучение). Энергобаланс одного оборота
        частицы у замкнутой 6D-орбиты: удар резонатора в ядре точный по полной энергии (конец пролёта), поэтому
            U₀ = V·sin(φ + 2πh·t_вых/C_RF) − [E(δ_вых) − E(δ_вх)],  E(δ) = √((E₀(1+δ))² + m²).
        На самой орбите скобка = 0 и это прежняя формула V·sin φ(t_co). Пересчёт — только когда машина в кольце
        сменилась; точка — прежняя орбита, уточняемая шагом Ньютона (тот же оборот 7 частиц, ~10 мс; после смены
        зазора — 2–3 шага). Точка нужна лишь близкой к орбите (излучение зависит от δ и поперечной орбиты, не от t):
        шаг < step_tol = 1e-7 даёт ошибку U₀ < 0,1 эВ, а пол шума 6D-орбиты ~1e-10…1e-9 м. Без ямы (V ≤ U₀) 6D-орбиты
        нет: шаг расходится и не делается, баланс берётся у прежней
        орбиты — это по-прежнему потеря на излучение текущей машины."""
        last = self._last_kick
        rf = self.ring.rf
        key = ((tuple(sorted(last[0].items())), tuple(sorted(last[1].items())), last[2]) if last is not None else None,
               tuple(sorted((getattr(self, "_bs_applied", None) or {}).items())),
               float(rf["volt_mv"]), float(rf["phase_deg"]), float(self.ring.rf_circumference()))
        if key == self._u0_key:
            return self.U0_mev
        self._u0_key = key
        V, h = float(rf["volt_mv"]), float(rf["harmonic"])
        p0, crf = math.radians(float(rf["phase_deg"])), float(self.ring.rf_circumference())
        E0, m2 = float(self.ring.design_mev), float(self.particle.mass_mev) ** 2   # электрон — 0.51099895069²
        if abs(self.particle.charge) != 1.0:                  # удар ВЧ частице заряда q — |q|·V
            V *= abs(self.particle.charge)
        Etot = lambda d: math.sqrt((E0 * (1.0 + float(d))) ** 2 + m2)
        z = self._u0_co.copy()
        u = None
        try:
            for _ in range(max(1, int(max_iter))):
                pts = [z] + [z + eps * e for e in np.eye(6)]
                fin = np.asarray(self.ring.track(pts), float)[:, :6]
                u = V * math.sin(p0 + 2.0 * math.pi * h * fin[0, 4] / crf) - (Etot(fin[0, 5]) - Etot(z[5]))
                J = ((fin[1:] - fin[0]) / eps).T
                step = np.linalg.solve(J - np.eye(6), fin[0] - z)
                # численная защита Ньютона (не физика): нет неподвижной точки — шаг уходит на метры/NaN
                if not np.all(np.isfinite(step)) or float(np.max(np.abs(step))) > 0.1:
                    break
                z = z - step
                if float(np.max(np.abs(step))) < step_tol:
                    break
        except Exception:                                         # noqa: BLE001
            pass
        if u is not None and math.isfinite(u):
            self.U0_mev, self._u0_co = float(u), z
        try:
            rad = self._rad_geometry()
            # продольная мода матрицы оборота 6D (4-точечная схема, ra.FD_EPS): τs и νs совпадают со спадом
            # амплитуды при трекинге ~1 % и от шага не зависят. Поперечные моды матрицы здесь НЕ берём: их декременты
            # ~4·10⁻⁴ за оборот тонут в шуме разностных производных (τx «гуляет» от шага в разы) — Jx, Jy окно
            # получает по теореме Робинсона для плоского кольца (longitudinal.derived).
            _, M = ra.one_turn_matrix(self.ring, orbit=self._u0_co)
            if np.all(np.isfinite(M)):
                rad["damping"] = {"s": ra.damping_from_matrix(M, float(self.ring.circumference))["s"]}
            self._rad = rad
        except Exception:                                         # noqa: BLE001
            self._rad = None
        return self.U0_mev

    def radiation_now(self):
        """Излучение и затухание ТЕКУЩЕЙ машины (окно «Резонатор ВЧ»): I₂, I₃ изгибов (в т.ч. полюсов ИД — I2_id) при
        текущих зазорах, число ИД, продольная мода матрицы оборота 6D (`ra.damping_from_matrix`: τs оборотов, νs).
        Пересчёт вместе с U₀ — только при смене машины."""
        self.u0_now()
        return getattr(self, "_rad", None)

    def _rad_geometry(self):
        """I₂ = Σθ²/L, I₃ = Σ|θ|³/L² по изгибам кольца (секторные тела, как ring_matrix.radiation_integrals) с
        текущим масштабом полюсов ИД (жёсткий край, как в ядре); I2_id — вклад полюсов ИД."""
        bs = getattr(self, "_bs_applied", None) or {}
        poles = {j for p in self._und_poles.values() for j in p}
        if getattr(self, "_bends", None) is None:
            # изгибы (номер, θ проектный, L) — один раз: `ring.mags` после смены киков пересобирается (~0,5 с), а
            # проектная кривизна секторных тел от киков не зависит; зазоры ИД — масштабом полюсов ниже
            th0 = lambda m: float((getattr(m, "_bend0", None) or (getattr(m, "theta0", 0.0),))[0] or 0.0)  # без BSCALE
            self._bends = [(j, th0(m), float(getattr(m, "Leff", 0.0) or 0.0))
                           for j, m in enumerate(self.ring.mags)
                           if getattr(m, "sector", False) and float(getattr(m, "Leff", 0.0) or 0.0) > 0 and th0(m)]
        I2 = I3 = I2id = 0.0
        for j, th, L in self._bends:
            th *= float(bs.get(j, 1.0))
            i2 = th * th / L
            I2 += i2; I3 += abs(th) ** 3 / L ** 2
            if j in poles:
                I2id += i2
        return {"I2": I2, "I3": I3, "I2_id": I2id, "n_id": len(self._und_poles)}

    def _build_rf_resp(self, observables, eps=5.0):
        """Отклик наблюдаемых на Δf (центральная разность ±eps Гц) на 6D-равновесии СОБСТВЕННОГО кольца (СИ+ВЧ):
        замкнутая орбита → снимок → та же цепь, что в такте (relative_orbit, Observer из provides() контуров).
        Кэш на диск по контентному отпечатку кольца. Кольцо на входе чистое (корректоры=0, ВЧ номинал)."""
        import hashlib, pickle
        from .observer import ObsContext
        from .response import ring_fingerprint, CACHE_DIR
        self.ring.apply_perturb(); self._last_kick = None        # чистое кольцо (отпечаток без транзитных)
        self._set_rf(0.0, 0.0); self._rf_key = (0.0, 0.0, 0.0, 0.0)
        import orbit_infer as oi                                 # строки мониторов/источников — в ключе кэша
        rows = (oi.ROWS_TAG, tuple(int(r) for r in self.mon), tuple(int(r) for r in self.SIDX))
        tag = hashlib.md5(repr((ring_fingerprint(self.ring), "rfresp", self.relative_orbit, list(observables),
                                eps, rows)).encode()).hexdigest()[:12]
        path = os.path.join(CACHE_DIR, f"resp_{tag}.pkl")
        if os.path.exists(path):
            try:
                with open(path, "rb") as f:
                    R = pickle.load(f)
                return ResponseMatrix(R, [f"{o}.{i}" for o in observables for i in range(R.shape[0])], self.rf_ids)
            except Exception:
                pass

        def read(df):
            self._set_rf(df, 0.0)
            co = ra.closed_orbit(self.ring, dims=6)
            snap = np.asarray(self.ring.track_elements([co]))[0]
            ex = snap[self.mon, 0] - (self.ref_x if self.relative_orbit else 0.0)
            ey = snap[self.mon, 2] - (self.ref_y if self.relative_orbit else 0.0)
            ctx = ObsContext(None, self, ring=self.ring, intermediates=self.observer.intermediates)
            ctx.set("orbit_x", ex).set("orbit_y", ey)
            out = self.observer.compute(ctx, observables)
            return np.concatenate([np.ravel(np.asarray(out[o], float)) for o in observables])

        try:
            R = ((read(+eps) - read(-eps)) / (2.0 * eps)).reshape(-1, 1)
        finally:
            self._set_rf(0.0, 0.0); self._rf_key = (0.0, 0.0, 0.0, 0.0)
        os.makedirs(CACHE_DIR, exist_ok=True)
        with open(path, "wb") as f:
            pickle.dump(R, f)
        return ResponseMatrix(R, [f"{o}.{i}" for o in observables for i in range(R.shape[0])], self.rf_ids)

    def _build_resp_6d(self, obs, kind):
        """Матрица отклика корректор→орбита, снятая с СОБСТВЕННОГО 6D-кольца (СИ+ВЧ, dims=6): дисперсия и
        энергия учтены — это модель «как на машине» (аналог измеренной LOCO). Кэш по контентному отпечатку
        кольца (опция 5) — строится раз. Кольцо на входе чистое (вызов в __init__ до возмущений)."""
        from . import response as rsp
        acts = self.hk_ids if kind == "hkick" else self.vk_ids
        idx = {a: int(self.corr[j]) for j, a in enumerate(acts)}
        xcol = 0 if obs.endswith(".x") else 2

        def applier(ring, aid, eps):
            ring.apply_perturb(**{("kicks" if kind == "hkick" else "vkicks"): [(idx[aid], eps)]})

        def reader(_oid, orbit):
            return orbit[self.mon, xcol]

        import orbit_infer as oi
        key = (self.lattice, self.nsl, "tbt6d", kind, oi.ROWS_TAG, tuple(int(r) for r in self.mon))
        return rsp.cached_build(key, self.ring, list(acts), [obs], applier, reader, dims=6)[obs]

    # --- живой подхват настроек из доски (бесконечный режим) -------------------------------------
    def _sync_noise(self, state):
        """Подхватить ЖИВОЙ закон шума из state.noise: при смене ревизии ПЕРЕСОБРАТЬ Disturbance.
        state.noise=None → оставить возмущение из конструктора (обратная совместимость)."""
        nm = getattr(state, "noise", None)
        if nm is None or nm.rev == self._noise_rev:
            return
        self.dist = dist.Disturbance(nm.spec, self.ring, seed=self.dist_seed) if nm.spec else None
        self._noise_rev = nm.rev
        self._apply_rf_waves()
        self._last_kick = None                               # закон изменился — форсируем повторный apply_perturb

    def _meas_noise(self, state):
        """СКО шума измерения e-BPM: из живых настроек state.sensors['ebpm'], иначе дефолт plant'а."""
        sc = state.sensors.get("ebpm") if getattr(state, "sensors", None) else None
        if sc is not None and sc.meas_noise is not None:
            return sc.meas_noise
        return self.meas_noise

    def set_drive_speed(self, state, corrector, slew, plane="both"):
        """ЖИВО изменить скорость привода (slew, ед/с) КОНКРЕТНОГО корректора — подхват на следующем такте
        (Scheduler зовёт state.limits.apply каждый такт, читая slew заново; кэша нет — rev не нужен).
        corrector: имя SP03.COR05 | sensor_id | индекс (self.correctors). plane: 'x'/'h', 'y'/'v', 'both'.
        slew=inf → мгновенный привод (без ограничения). Возврат — индекс корректора."""
        i = self.correctors.index(corrector)
        if plane in ("x", "h", "both"):
            state.limits.set(f"corr.{i:03d}.hkick", slew=slew)
        if plane in ("y", "v", "both"):
            state.limits.set(f"corr.{i:03d}.vkick", slew=slew)
        return i

    # --- возмущение + актуация -------------------------------------------------------------------
    def _advance_dist(self):
        if self.dist_rho < 1.0:                               # медленный дрейф амплитуды (AR(1))
            a = np.sqrt(1.0 - self.dist_rho ** 2)
            self._amp = self.dist_rho * self._amp + a * self.dist_amp * self._rng.standard_normal()
        # dist_rho == 1 → статичная амплитуда (статическое искажение орбиты)

    def kick_lists(self, state):
        """Полный ТЕКУЩИЙ набор возмущений машины (корректоры + впрыск + feed-down/поле возмущений) как
        аргументы apply_perturb: (kk, vv, extra), где extra — dict прочих каналов (dks/dk2s/dk3s/dsks).
        Это 'конфигурация машины' для анализа (режим 3): тот же набор можно отдать построителю 4D-кольца.

        Возмущение: при spec=None — прежний фикс. паттерн feed-down квадруполей (скалярная амплитуда _amp);
        при заданном disturbance_spec — многоканальная Disturbance (offsets→feed-down квадруполей,
        field→прямые каналы apply_perturb), вычисляется во времени (self._t, self._dt)."""
        th = state.actual.select(self.hk_ids) + state.dynamics.select(self.hk_ids)
        tv = state.actual.select(self.vk_ids) + state.dynamics.select(self.vk_ids)
        kk = [(self.corr[j], float(th[j])) for j in range(self.n_corr)]
        vv = [(self.corr[j], float(tv[j])) for j in range(self.n_corr)]
        extra = {}
        if self.dist is None:                                 # скалярный путь (дефолт)
            dkx = self.K1L * (self.PATX * self._amp); dky = -self.K1L * (self.PATY * self._amp)
            kk += [(self.quads[j], float(dkx[j])) for j in range(self.n_quad)]
            vv += [(self.quads[j], float(dky[j])) for j in range(self.n_quad)]
            self._applied = {}
        else:                                                 # многоканальная Disturbance (режим 4)
            dx, dy = self.dist.offsets(self._t, self._dt)     # сдвиги магнитов [м] → feed-down квадруполей
            fld = self.dist.field(self._t, self._dt)          # рябь поля (вызвать РАЗ: walk продвигает интегратор)
            kk += [(self.quads[j], float(self.K1L[j] * dx[self.quads[j]])) for j in range(self.n_quad)]
            vv += [(self.quads[j], float(-self.K1L[j] * dy[self.quads[j]])) for j in range(self.n_quad)]
            for key, vec in fld.items():                      # рябь поля: прямые каналы apply_perturb
                rows = [(int(i), float(vec[i])) for i in np.nonzero(vec)[0]]
                if key == "kicks":
                    kk += rows
                elif key == "vkicks":
                    vv += rows
                else:
                    extra[key] = extra.get(key, []) + rows
            self._applied = {"dx": dx, "dy": dy, "field": fld}   # read-only снимок возмущения для state.machine
        for gid, idx in self._und_anchor.items():             # остаточный кик орбиты от зазора ондулятора (неид. замыкание)
            u = state.undulators.get(gid)
            if u is not None:
                k = u.orbit_kick_rad()
                if k:
                    vv.append((idx, float(k)))
        bs = self._und_bscale(state)                          # поле полюсов ИД от зазора → орбита-качка, фокусировка, СИ
        if bs:
            extra["bscales"] = bs
        # KICK/VKICK ядра «задают», а не прибавляют: вклады одного элемента (корректор + рябь поля + кик зазора) и
        # БАЗОВЫЙ кик начального состояния опыта (Experiment.setup → ring.commit/add_base) складываем здесь, иначе
        # последний вклад молча затирал остальные, а корректоры контуров (0) — базовый кик опыта.
        base = {"KICK": {}, "VKICK": {}}
        for cmd, j, v in getattr(self.ring, "_perturb", ()) or ():
            if cmd in base:
                base[cmd][int(j)] = float(v)                  # задающая команда: действует последняя
        kk = self._sum_kicks(kk, base["KICK"])
        vv = self._sum_kicks(vv, base["VKICK"])
        return kk, vv, extra

    @staticmethod
    def _sum_kicks(pairs, base):
        d = dict(base)
        for j, v in pairs:
            d[int(j)] = d.get(int(j), 0.0) + float(v)
        return list(d.items())

    UND_F_QUANT = 5e-4     # шаг квантования f = K/K_ref: фокусировка ∝ f² ⇒ Δνy ≤ ~1e-7 на ИД

    def _und_bscale(self, state):
        """Масштаб изгиба полюсов ИД от живых зазоров: [(индекс полюса, f)], f = K/K_ref квантованный UND_F_QUANT.
        Поле полюсов ∝ K ⇒ угол и грани θ/2 ∝ f (рамки заново на сервере): вертикальная фокусировка граней ∝ f²,
        горизонталь — дрейф. На опорном зазоре (сборки, 5 мм) — пусто ⇒ прогоны без смены зазора как раньше."""
        und_fn = getattr(self, "_und_fn", {})            # нет — объект собран без конструктора (только общая модель)
        if not (self._und_Kref or und_fn) or not getattr(state, "undulators", None):
            return []
        out = []
        q = self.UND_F_QUANT
        for gid, poles in self._und_poles.items():
            u = state.undulators.get(gid)
            if u is None:
                continue
            if gid in und_fn:                             # тип этого ондулятора (машина конструктора)
                f = und_fn[gid](float(u.gap_mm))
            elif self._und_Kref:
                f = self._und_sr.K_of_B0(self._und_sr.B0_of_gap(float(u.gap_mm))) / self._und_Kref
            else:
                continue
            f = round(f / q) * q
            if abs(f - 1.0) > 0.5 * q:
                out.extend((j, f) for j in poles)
        return out

    def _apply(self, state):
        """Применить текущий набор возмущений к кольцу. Полный apply_perturb дорог (RESET + набор, ~0,3 с) —
        зовём его ТОЛЬКО когда изменились «прочие» каналы (dks/dk2s/dk3s/dsks — ряби поля, feed-down через
        градиент). Кики KICK/VKICK (корректоры FOFB, раз в цикл) «задают», а не прибавляют, — шлём только
        изменившиеся (set_kicks, без RESET). Масштаб полюсов ИД от зазора (bscales) меняется почти каждый такт,
        пока едут челюсти, — шлём только изменившиеся полюса (set_bend_scale). Оба дешёвых пути — миллисекунды."""
        kk, vv, extra = self.kick_lists(state)
        self._apply_rf(state)                                 # частота ВЧ + длина кольца (дёшево: команда RF)
        bs = dict(extra.pop("bscales", []))                   # масштаб изгиба полюсов ИД (set-семантика, база 1)
        kd, vd = dict(kk), dict(vv)                           # последний выигрывает — как при replay сервера
        xkey = tuple(sorted((k, tuple(v)) for k, v in extra.items()))
        last = self._last_kick
        if last is None or last[2] != xkey:
            self.ring.apply_perturb(kicks=kk, vkicks=vv, bscales=sorted(bs.items()), **extra)
            self._last_kick = (kd, vd, xkey); self._bs_applied = bs
            return
        okd, ovd, _ = last
        ch_h = [(j, kd.get(j, 0.0)) for j in sorted(set(kd) | set(okd)) if kd.get(j, 0.0) != okd.get(j, 0.0)]
        ch_v = [(j, vd.get(j, 0.0)) for j in sorted(set(vd) | set(ovd)) if vd.get(j, 0.0) != ovd.get(j, 0.0)]
        if ch_h or ch_v:
            self.ring.set_kicks(kicks=ch_h, vkicks=ch_v)
            self._last_kick = (kd, vd, xkey)
        old = getattr(self, "_bs_applied", {})
        ch = [(j, bs.get(j, 1.0)) for j in sorted(set(bs) | set(old)) if bs.get(j, 1.0) != old.get(j, 1.0)]
        if ch:
            self.ring.set_bend_scale(ch)
            self._bs_applied = bs

    @staticmethod
    def _live_mean(a):
        """Среднее по частицам (ось 0) только по живым: потерянная частица в ядре — NaN, и простое среднее
        делало NaN всех показаний (а затем — NaN-кики корректоров и гибель пучка). Все потеряны — NaN."""
        a = np.asarray(a, float)
        ok = np.isfinite(a)
        n = ok.sum(axis=0)
        s = np.where(ok, a, 0.0).sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(n > 0, s / np.maximum(n, 1), np.nan)

    def _snapshot(self):
        """Центроид пучка вдоль линии (track_elements, read-only — выход НЕ переносим), по живым частицам."""
        return self._live_mean(self.ring.track_elements(self.bunch.tolist(), turn0=self.turn - self._turn_origin))

    def _measure(self, state, snap):
        self._snap_buf.append(snap)                           # окно снимков ВСЕЙ линии → state.beam (снимок+среднее)
        # history — МГНОВЕННЫЙ истинный снимок пучка (бетатрон виден): фазовый портрет и плоскостные датчики
        state.history.data[:, 0] = snap[self.mon, 0]; state.history.data[:, 1] = snap[self.mon, 1]
        state.history.data[:, 2] = snap[self.mon, 2]; state.history.data[:, 3] = snap[self.mon, 3]
        # BPM-показание — орбита (+ электронный шум), УСРЕДНЁННАЯ по окну ≈ такт: бетатрон и шум сбиваются
        ex = snap[self.mon, 0].copy(); ey = snap[self.mon, 2].copy()
        if self.relative_orbit:                               # показания ОТНОСИТЕЛЬНО опорной (golden) орбиты
            ex -= self.ref_x; ey -= self.ref_y
        mn = self._meas_noise(state)                          # живой шум датчика из state.sensors, иначе дефолт
        if mn:
            ex += mn * self._rng.standard_normal(self.n_mon)
            ey += mn * self._rng.standard_normal(self.n_mon)
        phx = snap[self.SIDX, 0] + snap[self.SIDX, 1] * self.DVEC if self.SIDX.size else None
        phy = snap[self.SIDX, 2] + snap[self.SIDX, 3] * self.DVEC if self.SIDX.size else None
        self._buf.append((ex, ey, phx, phy))
        # усреднённое сырьё (сенсорная модель выше) → в ObsContext; наблюдаемые собирает Observer
        ctx = ObsContext(state, self, ring=self.ring, intermediates=self.observer.intermediates)
        ctx.set("orbit_x", np.mean([e[0] for e in self._buf], axis=0))
        ctx.set("orbit_y", np.mean([e[1] for e in self._buf], axis=0))
        if self.SIDX.size:
            ctx.set("photon_x", np.mean([e[2] for e in self._buf], axis=0))
            ctx.set("photon_y", np.mean([e[3] for e in self._buf], axis=0))
        self.observer.update(state, ctx)

    def _track(self):
        """Провести пучок stride оборотов; накопить пооборотный центроид (фазовый портрет)."""
        adv = np.asarray(self.ring.track_tbt(self.bunch.tolist(), self.stride,     # (NP, stride+1, 6); часы ядра:
                                             turn0=self.turn - self._turn_origin))  # t = 0 — конец settle
        self.bunch = adv[:, self.stride, :]
        self.long_tbt = adv[:, 1:, 4:6].copy()                # продольные (t, δ) по оборотам — портрет ВЧ
        rf = self.ring.rf
        self.long_rf = (float(rf["phase_deg"]), float(rf["harmonic"]), float(self.ring.rf_circumference()))
        cen = self._live_mean(adv[:, 1:, :])                  # центроид по живым частицам, обороты 1..stride
        self.centroid_tbt.extend(cen[:, [0, 1, 2, 3]].tolist())
        self.turn += self.stride
        if not np.any(np.all(np.isfinite(self.bunch), axis=1)):   # потерян весь пучок
            self.alive = False

    # --- такты -----------------------------------------------------------------------------------
    def reset(self, state):
        self.bunch = self._bunch0.copy(); self.alive = True; self.turn = 0
        self._last_kick = None; self.centroid_tbt = []; self._amp = self.dist_amp
        self._buf.clear(); self._snap_buf.clear(); self._t = 0.0   # возмущение держим в t=0 на время декогеренции
        # проход с нуля повторяем: ГСЧ шума BPM и возмущение (его блуждания/ГСЧ) — заново от своих зёрен
        self._rng = np.random.default_rng(self._seed)
        spec0 = self._dist_spec0
        self.dist = dist.Disturbance(spec0, self.ring, seed=self.dist_seed) if spec0 else None
        self._noise_rev = None
        self._sync_noise(state)                               # подхватить закон шума из доски (state.noise)
        self._apply_rf_waves()                                # тоны шума ВЧ — непрерывно в ядре
        self._apply(state)                                    # корректоры=0 + возмущение
        n_settle = max(0, int(round(self.settle_turns / self.stride)))
        self._turn_origin = n_settle * self.stride            # t = 0 часов ядра — конец декогеренции
        for _ in range(n_settle):                             # декогеренция бетатрона к искажённой орбите
            self._track()
        self._measure(state, self._snapshot())
        state.beam = BeamSnapshot(self._snap_buf, self.magnets)    # пучок по всей линии (снимок+среднее), окно обновляется на месте
        state.machine = MachineView(self)                          # lazy-доступ к положению/полю магнитов
        self._seed_undulators(state)                               # живые зазоры ондуляторов на доску (видят контуры)
        try:                                                       # линейная оптика на доску (β/η/тюн) — статический снимок
            state.optics = OpticsView(ra.twiss(self.ring), s_out=np.asarray(self.ring.s_out, float), magnets=self.magnets)
        except Exception:
            pass

    def _seed_undulators(self, state):
        """Заполнить state.undulators живыми зазорами по group_id ондуляторов (дефолт self.gap_mm).
        Контуры видят их через StateView.undulators; зазор правится на лету и читается рекордерами."""
        try:
            from synchrotronsim.machines import groups_of
            for g in groups_of(self.machine):
                gid = g.get("group_id")
                if gid and gid not in state.undulators:
                    state.undulators[gid] = UndulatorConfig(self.gap_mm, name=gid)
        except Exception:
            pass

    def step(self, state, dt):
        self._t = float(state.t); self._dt = float(dt)        # время/шаг для временных законов Disturbance
        self._sync_noise(state)                               # живой подхват закона шума (бесконечный режим)
        for c in state.undulators.values():                   # привод зазора: реализованный зазор едет к уставке ≤ slew
            c.advance(dt)
        self._advance_dist()
        self._apply(state)                                    # перезовёт apply_perturb лишь при смене киков
        self._measure(state, self._snapshot())                # сенсоры ПЕРЕД продвижением (задержка в такт)
        self._track()

    def close(self):
        try:
            self.ring.apply_perturb(); self.ring.close()
        except Exception:
            pass


class MachineView:
    """Lazy-доступ к состоянию МАГНИТОВ для контура: позиция и поле на ТЕКУЩИЙ такт, по имени/индексу.
    Считает ТОЛЬКО запрошенное из живых данных plant'а (кольцо + последнее применённое возмущение) —
    ничего не материализуется заранее. Адресация через карту plant.magnets (SP<nn>.<dev>)."""

    _FKEY = {"theta0": "kicks", "k1": "dks", "k2": "dk2s", "k3": "dk3s"}   # поле → канал возмущения

    def __init__(self, plant):
        self._p = plant

    def index(self, magnet):
        return self._p.magnets.index(magnet)

    def position(self, magnet):
        """Положение магнита (x, y, z), м: номинальное выравнивание + динамический сдвиг возмущения."""
        i = self.index(magnet)
        c = [float(v) for v in getattr(self._p.ring.mags[i], "center", [0.0, 0.0, 0.0])]
        ap = self._p._applied
        if ap:
            c[0] += float(ap["dx"][i]); c[1] += float(ap["dy"][i])
        return tuple(c)

    def field(self, magnet):
        """Силы магнита на текущий такт: {theta0,k1,k2,k3} = номинал + применённая Δ (рябь поля возмущения)."""
        i = self.index(magnet); m = self._p.ring.mags[i]
        out = {k: float(getattr(m, k, 0.0) or 0.0) for k in self._FKEY}
        fld = (self._p._applied or {}).get("field", {})
        for k, chan in self._FKEY.items():
            if chan in fld:
                out[k] += float(fld[chan][i])
        return out

    def orientation(self, magnet):
        """Углы ориентации прибора (yaw, pitch, roll), рад, из решётки: yaw — азимут (куда смотрит элемент
        в глобальной раме, накапливается по кольцу), pitch/tilt — наклоны (0 у идеальной выставки, ненулевые
        при разъюстировке). Базовое возмущение правит только dx/dy/поле, не ориентацию, — поэтому статично."""
        i = self.index(magnet); m = self._p.ring.mags[i]
        return {k: float(getattr(m, k, 0.0) or 0.0) for k in ("yaw", "pitch", "roll")}
