# -*- coding: utf-8 -*-
"""Опыт (`Experiment`) — что делаем с машиной: слой 2 модели данных (docs/LIBRARY_ARCHITECTURE.md, раздел 3.4;
шаг 5). Один и тот же объект строят блокнот, `mode4_run` (из таблиц fb_*) и кокпит; его исполняет стандартный
цикл `synchrotronsim.simulation` (`build_session`, `Simulation.run`), а его полная копия ложится в паспорт прогона.

    exp = Experiment.from_fb(3)                       # опыт ОС из БД (fb_experiments + fb_loops + …)
    exp = Experiment.cockpit(lattice=26, optics=True)  # живой кокпит (те же параметры, что раньше в build_session)
    exp.record.append(Watch("obs.ebpm.x:rms"))         # что записывать
    exp.to_json("my_exp.json"); Experiment.from_json("my_exp.json")
    exp.to_toml("my_exp.toml"); Experiment.from_file("my_exp.toml")   # текстовая форма — писать руками (как .ele)
    exp.save_bundle("sila26_exp3.zip")                 # опыт + таблицы его машины одним файлом (для Colab/статьи)

Параметры конструктора plant'а хранятся ДОСЛОВНО (`plant.kwargs`): опыт воспроизводит прежнюю сборку бит-в-бит,
без «нормализации», которая могла бы незаметно поменять числа.
"""
from __future__ import annotations

import io
import json
import os
import zipfile
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional, Union

from .run import Watch, _jsonable

PLANT_KINDS = ("tbt", "optics", "composite")
LOOP_KINDS = ("integral_svd", "pid_svd", "rf_frequency", "optics_tune", "optics_chroma", "optics_adts", "code")
# темп контура: "auto" — раз в окно усреднения plant'а; "cycle" — раз в управляющий цикл (run.steps_per_cycle);
# "optics" — медленный оптический темп (run.optics_period_ticks); число — Гц модельного времени
RATES = ("auto", "cycle", "optics")


@dataclass
class LoopSpec:
    """Контур управления: класс (kind), датчик, актуатор, усиление, порог SVD, уставка, темп, включён ли.
    None — значение по умолчанию класса контура (у оптических контуров датчик/актуатор/уставка зашиты в класс);
    ref "" — явно без уставки (как пустая ячейка fb_loops). kind="code" — свой класс из хранилища: code — ссылка
    «code:<sha256>» на связку исходников (synchrotronsim.code), params — аргументы конструктора (кроме name).
    kind="pid_svd" — ПИД по SVD (control.controllers.pid_svd): params kp, ki, kd, d_filter (на шаг контура; gain —
    это ki, ручка оператора)."""
    name: str
    kind: str = "integral_svd"
    sensor: Optional[str] = None
    actuator: Optional[str] = None
    gain: Optional[float] = None
    rcond: Optional[float] = None
    ref: Optional[str] = None
    rate: Union[str, float] = "auto"
    enabled: bool = True
    code: Optional[str] = None
    params: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        if self.kind not in LOOP_KINDS:
            raise ValueError(f"контур {self.name}: вид {self.kind!r}, допустимы {LOOP_KINDS}")
        if (self.kind == "code") != bool(self.code):
            raise ValueError(f"контур {self.name}: code (ссылка code:<sha>) задаётся ровно у вида «code»")
        self.params = dict(self.params or {})
        if isinstance(self.rate, str) and self.rate not in RATES:
            self.rate = float(self.rate)


@dataclass
class PlantSpec:
    """Объект управления: вид (tbt — нелинейное 6D-кольцо turn-by-turn; optics — квазистатика тюна/хроматизма;
    composite — оба: орбита + линеаризованная оптика) и ДОСЛОВНЫЕ аргументы конструктора (без lattice и
    observer'ов). observer: "loops" — наблюдатель из provides() контуров; "default" — встроенный plant'а.
    extra_sensors — датчики сверх контуров (напр. "rf.delta": записать энергию без контура ВЧ)."""
    kind: str = "tbt"
    kwargs: Dict[str, Any] = field(default_factory=dict)
    observer: str = "loops"
    extra_sensors: List[str] = field(default_factory=list)

    def __post_init__(self):
        if self.kind not in PLANT_KINDS:
            raise ValueError(f"plant: вид {self.kind!r}, допустимы {PLANT_KINDS}")


@dataclass
class RunLimits:
    """Сколько и как гонять. steps — шагов планировщика (шаг = stride оборотов у tbt), None — без конца (кокпит);
    max_turns — лимит оборотов (кокпит: стоп или новый проход при repeat); steps_per_cycle — управляющий цикл,
    тактов (темп "cycle"); optics_period_ticks — оптический темп, тактов; record_mesh — сетка экрана рекордера."""
    steps: Optional[int] = None
    max_turns: Optional[int] = None
    repeat: bool = False
    steps_per_cycle: int = 9
    optics_period_ticks: int = 90
    record_mesh: int = 121
    save_every: Optional[int] = None   # контрольная точка прогона каждые N окон рекордеров (checkpoint.npz); None — нет


@dataclass
class Experiment:
    """Опыт: машина (номер решётки; отпечаток — в паспорте прогона), объект управления, контуры, возмущения,
    приводы, подписка на запись, лимиты. noise — закон шума на ДОСКЕ (state.noise, как в режиме 4); шум,
    заданный самому plant'у, — в plant.kwargs["disturbance_spec"] (как в кокпите). drive_profile — профиль
    приводов (slew/лаг/ОДЗ) по типам; None — мгновенные приводы; "default" — DRIVE_PROFILE_DEFAULTS."""
    name: str
    lattice_id: int = 26
    plant: PlantSpec = field(default_factory=PlantSpec)
    loops: List[LoopSpec] = field(default_factory=list)
    noise: Optional[List[Dict[str, Any]]] = None
    drive_profile: Optional[Union[str, Dict[str, Any]]] = None
    record: List[Watch] = field(default_factory=list)
    run: RunLimits = field(default_factory=RunLimits)
    seed: int = 1
    note: str = ""
    source: str = ""
    machine_rev: str = ""          # ревизия машины (отпечаток); "" — последняя (docs/DATA_PROTOCOL.md)
    program: List[Dict[str, Any]] = field(default_factory=list)   # уставки по времени (synchrotronsim.program)
    setup: Dict[str, Any] = field(default_factory=dict)    # начальное состояние: {адрес ручки: значение} (apply_setup)
    beam: Dict[str, Any] = field(default_factory=dict)     # пучок опыта (synchrotronsim.beam.from_spec): kind, n, …
    kernel: Dict[str, Any] = field(default_factory=dict)   # ядро: nsl, order, nsl_dev, radiation, edge_order,
    #                                                        apertures, rf_phase_deg — поверх аргументов plant;
    #                                                        particle — частица пучка (имя/словарь; поверх паспорта)
    machine_file: str = ""         # машина файлом .ssmachine (путь — относительно файла опыта); "" — из хранилища
    models: Union[str, Dict[str, Any]] = ""   # 3D-модели элементов (synchrotronsim.models3d): файл набора
    #                                           (относительно файла опыта) или сам набор (ModelSet.to_dict); "" — нет

    def __post_init__(self):
        if self.program:
            from .program import check_program
            self.program = check_program(self.program)
        if self.kernel and self.kernel.get("particle") is not None:   # частица — в JSON/TOML-виде (имя | словарь)
            self.kernel = dict(self.kernel, particle=particle_spec(self.kernel["particle"]))

    def machine_ref(self):
        """Ссылка на машину опыта: machine:<lattice_id>[@ревизия]."""
        from .store import Ref
        return Ref("machine", str(self.lattice_id), self.machine_rev or "")

    # ---- из БД: опыт ОС режима 4 -------------------------------------------------------------------
    @classmethod
    def from_fb(cls, fb_exp_id: int, smoke: bool = False) -> "Experiment":
        """Опыт ОС из таблиц fb_* (control.fb_config.load) — та же сборка, что прежний mode4_run.
        smoke — короткий прогон (как `mode4_run smoke`): ≤ 36 шагов (optics ≤ 8), осадка ≤ 120, сетка экрана 81."""
        from control import fb_config
        cfg = fb_config.load(fb_exp_id)
        steps = min(cfg.steps, 8 if cfg.plant == "optics" else 36) if smoke else cfg.steps
        settle = min(cfg.settle, 120) if smoke else cfg.settle
        loops = [LoopSpec(name=l.name, kind="rf_frequency" if l.sensor == "rf.delta" else "integral_svd",
                          sensor=l.sensor, actuator=l.actuator_key, gain=float(l.gain), rcond=float(l.rcond),
                          ref=l.ref or "", rate=l.rate_hz, enabled=True) for l in cfg.enabled_loops()]
        if cfg.plant == "optics":
            plant = PlantSpec("optics", dict(nsl=cfg.nsl, observe=("tune", "chroma", "adts"),
                                             drift_k1=cfg.drift[0], drift_k2=cfg.drift[1], drift_k3=cfg.drift[2],
                                             rho=1.0, seed=cfg.seed), observer="default")
            noise = None
        else:
            rf_act = any(l.actuator.startswith("rf.") for l in loops)
            extra = ["rf.delta"] if any(r.signal == "rf" for r in cfg.enabled_records()) else []
            plant = PlantSpec("tbt", dict(nsl=cfg.nsl, sr=cfg.sr, stride=cfg.stride, settle_turns=settle,
                                          seed=cfg.seed, dist_seed=cfg.seed, n_photon=8,
                                          relative_orbit=cfg.relative_orbit, center_bunch=cfg.center_bunch,
                                          rf_actuator=rf_act), observer="loops", extra_sensors=extra)
            noise = list(cfg.disturbance_spec)
        from .addresses import is_address
        record = []
        for r in cfg.enabled_records():                       # имя рекордера или адрес; прочее (sf) — пропуск
            if _is_recorder(r.signal):
                record.append(Watch(r.signal, cadence=r.cadence, params=r.params, recorder=r.signal))
            elif is_address(r.signal):
                record.append(Watch(r.signal, cadence=_CADENCE.get(r.cadence, r.cadence), params=r.params))
        prof = (cfg.drive_profile or "default") if cfg.realistic_drives else None
        return cls(name=f"fb_exp_{cfg.fb_exp_id}", lattice_id=cfg.lattice_id, plant=plant, loops=loops, noise=noise,
                   drive_profile=prof, record=record,
                   run=RunLimits(steps=steps, record_mesh=81 if smoke else 121), seed=cfg.seed,
                   note=(cfg.note or "") + (" [smoke]" if smoke else ""), source=f"fb_exp_id={cfg.fb_exp_id}")

    # ---- живой кокпит ----------------------------------------------------------------------------
    @classmethod
    def cockpit(cls, lattice: int = 26, nsl: int = 8, settle_turns: int = 250, fofb: bool = True,
                disturbance_spec=None, gap_mm: float = 5.0, steps_per_cycle: int = 9, meas_noise: float = 1e-7,
                n_photon: int = 1, optics: bool = False, optics_drift=(1e-3, 1e-2, 3e-2), optics_order: int = 4,
                optics_period_ticks: int = 90, optics_nsl: int = 2, rf: bool = False, id_pole_nsl: int = 1,
                **plant_kw) -> "Experiment":
        """Опыт живого кокпита — дословно параметры прежнего `client.engine.build_session` (контуры добавлены
        ВЫКЛ; оператор включает панелью). optics=True — composite (орбита + линеаризованная оптика)."""
        loops = []
        if fofb:
            loops += [LoopSpec("fofb_x", sensor="ebpm.x", actuator="hkick", gain=0.5, rcond=1e-2, rate="cycle",
                               enabled=False),
                      LoopSpec("fofb_y", sensor="ebpm.y", actuator="vkick", gain=0.5, rcond=1e-2, rate="cycle",
                               enabled=False)]
        if optics:
            loops += [LoopSpec("tune", kind="optics_tune", rate="optics", enabled=False),
                      LoopSpec("chroma", kind="optics_chroma", rate="optics", enabled=False),
                      LoopSpec("adts", kind="optics_adts", rate="optics", enabled=False)]
        if rf:
            loops += [LoopSpec("rf", kind="rf_frequency", rate="cycle", enabled=False)]
        kw = dict(nsl=nsl, settle_turns=settle_turns, meas_noise=meas_noise, n_photon=n_photon, gap_mm=gap_mm,
                  disturbance_spec=disturbance_spec, rf_actuator=rf, id_pole_nsl=id_pole_nsl, **plant_kw)
        if optics:
            kw.update(drift=optics_drift, order=optics_order, optics_nsl=optics_nsl)
            plant = PlantSpec("composite", kw, observer="loops")
        else:
            plant = PlantSpec("tbt", kw, observer="loops" if rf else "default")
        return cls(name="cockpit", lattice_id=lattice, plant=plant, loops=loops,
                   run=RunLimits(steps_per_cycle=steps_per_cycle, optics_period_ticks=optics_period_ticks),
                   source="cockpit")

    def cockpit_params(self) -> Dict[str, Any]:
        """Обратное к `Experiment.cockpit`: параметры, из которых этот опыт кокпита собирается заново
        (`Experiment.cockpit(**exp.cockpit_params())` даёт тот же опыт; флаги «контур включён» — отдельно)."""
        kw = dict(self.plant.kwargs)
        p = dict(lattice=self.lattice_id, nsl=kw.pop("nsl", 8), settle_turns=kw.pop("settle_turns", 250),
                 fofb=any(l.name in ("fofb_x", "fofb_y") for l in self.loops),
                 disturbance_spec=kw.pop("disturbance_spec", None), gap_mm=kw.pop("gap_mm", 5.0),
                 steps_per_cycle=self.run.steps_per_cycle, meas_noise=kw.pop("meas_noise", 1e-7),
                 n_photon=kw.pop("n_photon", 1), optics=self.plant.kind == "composite",
                 optics_period_ticks=self.run.optics_period_ticks, rf=bool(kw.pop("rf_actuator", False)),
                 id_pole_nsl=kw.pop("id_pole_nsl", 1))
        if p["optics"]:
            p.update(optics_drift=tuple(kw.pop("drift", (1e-3, 1e-2, 3e-2))), optics_order=kw.pop("order", 4),
                     optics_nsl=kw.pop("optics_nsl", 2))
        p.update(kw)                                           # прочее (n_part, stride, relative_orbit, nsl_dev…)
        return p

    # ---- сериализация ----------------------------------------------------------------------------
    def to_dict(self) -> Dict[str, Any]:
        d = _jsonable(asdict(self))
        for k in ("program", "setup", "machine_file", "beam", "kernel", "models"):   # без них — прежняя запись
            if not d.get(k):
                d.pop(k, None)
        if (d.get("run") or {}).get("save_every") is None:
            (d.get("run") or {}).pop("save_every", None)
        _defaults = {"kind": "", "period": None, "on_change": False, "keep": None, "video": False, "window": 1}
        for w in d.get("record") or []:                  # поля самописца по умолчанию — прежняя запись
            for k, v in _defaults.items():
                if w.get(k, v) == v:
                    w.pop(k, None)
        for l in d.get("loops") or []:                   # контур без кода — прежняя запись (и отпечаток опыта)
            if l.get("code") is None:
                l.pop("code", None)
            if not l.get("params"):
                l.pop("params", None)
        return d

    def code_refs(self) -> List[str]:
        """Связки кода, на которые ссылаются контуры опыта."""
        return sorted({l.code for l in self.loops if l.code})

    @classmethod
    def from_dict(cls, d: Dict[str, Any]) -> "Experiment":
        d = dict(d)
        p = d.get("plant") or {}
        kw = dict(p.get("kwargs") or {})
        for k in ("observe", "drift"):                       # кортежи, ставшие списками в JSON
            if isinstance(kw.get(k), list):
                kw[k] = tuple(kw[k])
        return cls(name=d["name"], lattice_id=int(d.get("lattice_id", 26)),
                   plant=PlantSpec(p.get("kind", "tbt"), kw, p.get("observer", "loops"),
                                   list(p.get("extra_sensors") or [])),
                   loops=[LoopSpec(**l) for l in d.get("loops") or []], noise=d.get("noise"),
                   drive_profile=d.get("drive_profile"),
                   record=[Watch(**w) for w in d.get("record") or []], run=RunLimits(**(d.get("run") or {})),
                   seed=int(d.get("seed", 1)), note=d.get("note", ""), source=d.get("source", ""),
                   machine_rev=str(d.get("machine_rev", "") or ""), program=list(d.get("program") or []),
                   setup=dict(d.get("setup") or {}), machine_file=str(d.get("machine_file", "") or ""),
                   beam=dict(d.get("beam") or {}), kernel=dict(d.get("kernel") or {}),
                   models=d.get("models") or "")

    def to_json(self, path: str) -> str:
        with open(path, "w", encoding="utf-8") as f:
            json.dump(self.to_dict(), f, ensure_ascii=False, indent=1)
        return path

    @classmethod
    def from_json(cls, path: str) -> "Experiment":
        with open(path, encoding="utf-8") as f:
            return cls.from_dict(json.load(f))

    TOML_HEADER = ("Опыт SynchrotronSim — текстовая форма (synchrotronsim.textform; читается Experiment.from_file).\n"
                   "Поля — как Experiment.to_dict: lattice_id — решётка, [plant] — объект управления (tbt | optics |\n"
                   "composite) и его аргументы [plant.kwargs], [[loops]] — контуры (kind, sensor, actuator, gain, rcond,\n"
                   "ref, rate: auto | cycle | optics | Гц; kind = \"code\" — свой класс: code = \"code:<sha>\", params),\n"
                   "[[record]] — подписка на запись (addr, cadence, every, store, recorder, params), [run] — лимиты.\n"
                   "Не указанный ключ — значение по умолчанию; _none = [...] — ключи со значением None.")

    def to_toml(self, path: Optional[str] = None) -> str:
        """Текстовая форма TOML (без потерь: from_toml(to_toml()) ≡ опыт). path — записать в файл и вернуть путь,
        иначе — вернуть текст."""
        from .textform import dumps
        text = dumps(self.to_dict(), header=self.TOML_HEADER,       # свободные словари: None значим (kernel:
                     keep_none=("plant.kwargs", "noise", "drive_profile",   # apertures = None — «без камер»)
                                "kernel", "beam", "setup", "program", "loops.params"))
        if path is None:
            return text
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            f.write(text)
        return path

    @classmethod
    def from_toml(cls, path_or_text: str) -> "Experiment":
        from .textform import loads
        s = str(path_or_text)
        if "\n" not in s and os.path.exists(s):
            with open(s, encoding="utf-8") as f:
                s = f.read()
        return cls.from_dict(loads(s))

    @classmethod
    def from_file(cls, path: str) -> "Experiment":
        """Опыт из файла по расширению: .toml — текстовая форма, иначе JSON."""
        return cls.from_toml(path) if str(path).lower().endswith(".toml") else cls.from_json(path)

    # ---- пакет опыта: опыт + таблицы его машины ----------------------------------------------------
    BUNDLE_TABLES = ("lattice_configs", "element_connectivity", "element_groups", "rf_cavities", "pulsed_kickers",
                     "bpm_config", "screens")                       # строки ЭТОЙ решётки (по lattice_id)
    BUNDLE_LIBRARY = ("hardware_library", "element_transforms", "field_maps")   # строки использованных типов

    # ---- опыт без БД: файл, папка, хранилище ----------------------------------------------------------
    def machine_path(self) -> Optional[str]:
        """Абсолютный путь файла машины (machine_file относительно файла опыта, из которого он прочитан)."""
        if not self.machine_file:
            return None
        if os.path.isabs(self.machine_file):
            return self.machine_file
        return os.path.join(getattr(self, "_base", "") or os.getcwd(), self.machine_file)

    def model_set(self):
        """3D-модели опыта (ModelSet) или None: файл набора — относительно файла опыта, из которого он прочитан."""
        if not self.models:
            return None
        from .models3d import as_model_set
        return as_model_set(self.models, base=getattr(self, "_base", "") or os.getcwd())

    def _pack_models(self, exp, folder: str, stem: str):
        """Набор моделей опыта → файл набора в folder (сетки скопированы в folder/<stem>/); exp.models — имя файла."""
        ms = self.model_set()
        if ms is None:
            return
        packed = ms.pack(folder, sub=stem)
        packed.save(os.path.join(folder, stem + ".toml"))
        exp.models = stem + ".toml"

    def save(self, path: str, machine=None, root: Optional[str] = None) -> str:
        """Опыт без БД:
          *.ssexp / *.zip — ОДИН файл: опыт + документ машины + исходники контуров (save_bundle);
          *.toml / *.json — текст опыта; машина (если дана) — рядом «<имя>.ssmachine», в опыте machine_file;
          иначе — ПАПКА: experiment.toml + machine.ssmachine + code/*.sscode.
        machine — документ Machine (конструктор, документ, БД); не дана — machine_file опыта или хранилище."""
        import copy
        from .documents import save_machine
        low = path.lower()
        if machine is None and self.machine_file:
            from .documents import load_machine
            machine = load_machine(self.machine_path())
        if low.endswith((".ssexp", ".zip")):
            return self.save_bundle(path, root=root, machine=machine)
        exp = copy.copy(self)
        if low.endswith((".toml", ".json")):
            base = os.path.dirname(os.path.abspath(path))
            os.makedirs(base, exist_ok=True)
            stem = os.path.splitext(os.path.basename(path))[0]
            if machine is not None:
                mf = stem + ".ssmachine"
                save_machine(machine, os.path.join(base, mf))
                exp.machine_file = mf
            self._pack_models(exp, base, stem + ".models")
            return exp.to_toml(path) if low.endswith(".toml") else exp.to_json(path)
        os.makedirs(path, exist_ok=True)
        if machine is not None:
            save_machine(machine, os.path.join(path, "machine.ssmachine"))
            exp.machine_file = "machine.ssmachine"
        self._pack_models(exp, path, "models")
        if self.code_refs():
            from . import code as _code
            os.makedirs(os.path.join(path, "code"), exist_ok=True)
            for r in self.code_refs():
                b = _code.get(r)
                with open(os.path.join(path, "code", f"{b.sha}.sscode"), "wb") as f:
                    f.write(_code.sscode_bytes(b))
        exp.to_toml(os.path.join(path, "experiment.toml"))
        return path

    @classmethod
    def load(cls, path: str, trust_code: bool = False):
        """Опыт из файла/папки → (Experiment, Machine | None): .ssexp/.zip — пакет (open_bundle); .toml/.json —
        текст (machine_file — относительно файла); папка — experiment.toml (+ machine.ssmachine, code/*.sscode)."""
        low = path.lower()
        if low.endswith((".ssexp", ".zip")):
            return cls.open_bundle(path, trust_code=trust_code)
        if os.path.isdir(path):
            code_dir = os.path.join(path, "code")
            if os.path.isdir(code_dir):
                from . import code as _code
                for fn in sorted(os.listdir(code_dir)):
                    if fn.endswith(".sscode"):
                        with open(os.path.join(code_dir, fn), "rb") as f:
                            _code.register(_code.bundle_from_sscode(f.read(), os.path.join(code_dir, fn)),
                                           trusted=trust_code)
            fn = next((os.path.join(path, n) for n in ("experiment.toml", "experiment.json")
                       if os.path.exists(os.path.join(path, n))), None)
            if fn is None:
                raise FileNotFoundError(f"{path}: нет experiment.toml/experiment.json")
            path = fn
        exp = cls.from_file(path)
        object.__setattr__(exp, "_base", os.path.dirname(os.path.abspath(path)))
        m = None
        if exp.machine_file:
            from .documents import load_machine
            m = load_machine(exp.machine_path())
        return exp, m

    def to_store(self, store=None, machine=None, note: str = "", id: Optional[str] = None):
        """Опыт в хранилище ревизий: машина (если дана или из machine_file) — ревизией документа (pin), опыт
        ссылается на неё (machine_rev); возврат ссылки на ревизию опыта."""
        import copy
        if store is None:
            from .store import open_store
            store = open_store()
        if machine is None and self.machine_file:
            from .documents import load_machine
            machine = load_machine(self.machine_path())
        exp = copy.copy(self)
        if machine is not None:
            ref = store.pin(machine, note=note or f"машина опыта {self.name}")
            exp.machine_rev = ref.rev
            exp.lattice_id = int(machine.lattice_id)
            exp.machine_file = ""
        return store.commit("experiment", id or self.name, exp, note=note)

    def save_bundle(self, path: str, root: Optional[str] = None, machine=None) -> str:
        """Один zip: experiment.json + документ машины `machine.ssd` (synchrotronsim.documents — по нему модель
        считает без БД, `open_bundle`) + манифест (отпечаток) + таблицы БД только этой машины (её строки решётки и
        использованные типы устройств — для людей и импорта). Карты поля не кладутся (киковому ядру не нужны).
        machine — готовый документ (иначе — из хранилища по ссылке опыта)."""
        import csv
        from .db import Repository
        from .documents import machine_to_bytes
        db = Repository(root)
        if machine is None:
            from .store import open_store
            ref = self.machine_ref()
            machine = open_store(root=root).get("machine", ref.id, ref.rev or None)
        import copy
        m = machine
        devs = set(m.devices)
        exp = copy.copy(self)
        exp.machine_file = ""                                    # машина пакета — machine.ssd, а не файл рядом с опытом
        ms = self.model_set()
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
            if ms is not None:                                   # 3D-модели: набор + сетки в models/
                import tempfile
                with tempfile.TemporaryDirectory(prefix="ss_models_") as tmp:
                    ms.pack(tmp, sub="models").save(os.path.join(tmp, "models", "models.toml"))
                    for fn in sorted(os.listdir(os.path.join(tmp, "models"))):
                        z.write(os.path.join(tmp, "models", fn), f"models/{fn}")
                exp.models = "models/models.toml"
            z.writestr("experiment.json", json.dumps(exp.to_dict(), ensure_ascii=False, indent=1))
            z.writestr("machine.ssd", machine_to_bytes(m, machine_id=str(m.lattice_id)))
            if self.code_refs():                                 # исходники контуров — в пакет (воспроизводимость)
                from . import code as _code
                for r in self.code_refs():
                    b = _code.get(r)
                    z.writestr(f"code/{b.sha}.sscode", _code.sscode_bytes(b))
            z.writestr("bundle.json", json.dumps({"format": "synchrotronsim.bundle/1", "lattice_id": m.lattice_id,
                                                  "fingerprint": m.fingerprint,
                                                  "label": m.meta.label if m.meta else None},
                                                 ensure_ascii=False, indent=1))
            for name in self.BUNDLE_TABLES + self.BUNDLE_LIBRARY:
                if not db.exists(name):
                    continue
                t = db.table(name)
                if name in self.BUNDLE_TABLES:
                    rows = t.where("lattice_id", str(m.lattice_id))
                else:
                    rows = [r for r in t.rows if t.cell(r, "device_type_id") in devs]
                buf = io.StringIO()
                w = csv.writer(buf, delimiter=";", lineterminator="\n")
                w.writerow(t.header); w.writerows(rows)
                z.writestr(f"tables/{name}.csv", buf.getvalue())
        return path

    @staticmethod
    def open_bundle(path: str, trust_code: bool = False):
        """Пакет → (Experiment, Machine) БЕЗ распаковки таблиц: модель считает по документу машины
        (`Simulation(exp, machine=m).run()`, кокпит `--experiment пакет.zip`). Отпечаток сверяется. Исходники
        контуров пакета (code/*.sscode) регистрируются в процессе; выполнять их можно только с trust_code=True
        (чужой код) — иначе контур вида «code» откажет при сборке с перечнем модулей."""
        from .documents import machine_from_bytes
        with zipfile.ZipFile(path) as z:
            exp = Experiment.from_dict(json.loads(z.read("experiment.json").decode("utf-8")))
            for n in z.namelist():
                if n.startswith("code/") and n.endswith(".sscode"):
                    from . import code as _code
                    b = _code.bundle_from_sscode(z.read(n), f"{path}:{n}")
                    if n != f"code/{b.sha}.sscode":
                        raise RuntimeError(f"пакет {path}: {n} — содержимое с отпечатком {b.sha[:12]}")
                    _code.register(b, trusted=trust_code)
            missing = [r for r in exp.code_refs() if not any(n.endswith(".sscode") and r.split(":")[-1] in n
                                                             for n in z.namelist())]
            if missing:
                raise RuntimeError(f"пакет {path}: нет исходников контуров {missing}")
            info = json.loads(z.read("bundle.json").decode("utf-8"))
            if "machine.ssd" not in z.namelist():
                raise RuntimeError(f"пакет {path} старого формата (без machine.ssd) — load_bundle(путь, папка)")
            m = machine_from_bytes(z.read("machine.ssd"), source=f"document:{path}")
            if exp.models and isinstance(exp.models, str) and exp.models.startswith("models/"):
                exp.models = _extract_models(z, path)          # сетки пакета → папка кэша (по содержимому)
        if m.fingerprint != info["fingerprint"]:
            raise RuntimeError(f"пакет {path}: документ машины {m.fingerprint[:12]} ≠ манифест {info['fingerprint'][:12]}")
        return exp, m

    @staticmethod
    def load_bundle(path: str, dest: str):
        """Распаковать пакет в папку dest (dest/tables/*.csv) → (Experiment, Repository(dest)). Отпечаток
        собранной из пакета машины сверяется с записанным — пакет либо воспроизводит машину, либо ошибка."""
        from .db import Repository
        os.makedirs(dest, exist_ok=True)
        with zipfile.ZipFile(path) as z:
            for n in z.namelist():
                if n.startswith("tables/") and n.endswith(".csv") and "/" not in n[len("tables/"):]:
                    z.extract(n, dest)
            exp = Experiment.from_dict(json.loads(z.read("experiment.json").decode("utf-8")))
            info = json.loads(z.read("bundle.json").decode("utf-8"))
        db = Repository(dest)
        fp = db.machine(info["lattice_id"]).fingerprint
        if fp != info["fingerprint"]:
            raise RuntimeError(f"пакет {path}: машина не воспроизвелась (отпечаток {fp[:12]} ≠ {info['fingerprint'][:12]})")
        return exp, db


_CADENCE = {"per_turn": "per_step", "snapshot": "final", "post": "final"}   # прежние слова fb_record


def _is_recorder(signal: str) -> bool:
    from control.recorders import REGISTRY
    return signal in REGISTRY


def _extract_models(z: "zipfile.ZipFile", path: str) -> str:
    """Распаковать models/ пакета в папку кэша (имя — хэш содержимого: повторное открытие не пишет заново);
    вернуть абсолютный путь файла набора."""
    import hashlib
    import tempfile
    names = sorted(n for n in z.namelist() if n.startswith("models/") and not n.endswith("/"))
    h = hashlib.sha256()
    for n in names:
        h.update(n.encode("utf-8")); h.update(z.read(n))
    dest = os.path.join(tempfile.gettempdir(), "synchrotronsim_models", h.hexdigest()[:16])
    if not os.path.exists(os.path.join(dest, "models", "models.toml")):
        for n in names:
            if ".." in n.split("/"):
                raise RuntimeError(f"пакет {path}: недопустимое имя {n}")
            z.extract(n, dest)
    return os.path.join(dest, "models", "models.toml")


def particle_spec(p):
    """Частица опыта (kernel["particle"]) в JSON/TOML-виде: имя пресета («proton», «electron» — явный электрон поверх
    паспорта) или словарь {name, mass_mev, charge, anomaly, spin}. Неизвестное имя — ошибка сразу (не на сборке)."""
    from . import particles as _pt
    from .model import particle_json
    P = _pt.get(p)                                       # проверка: имя/словарь/Particle
    if isinstance(p, str):
        return p
    v = particle_json(P)
    return "electron" if v is None else v
