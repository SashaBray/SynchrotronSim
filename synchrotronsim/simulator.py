# -*- coding: utf-8 -*-
"""Симулятор (Simulator), состояние пучка (BeamState) и актёры (docs/SIMULATOR_ARCHITECTURE.md, п. 4, 9; этап В).

    sim = lt.Simulator(facility, model, backend="local")     # установка + модель → кольцо ядра (строится один раз)
    beam, board = sim.run(board, lt.Beam.equilibrium(facility, model, n=100), turns=1000)   # первая серия
    beam, board = sim.run(board, beam, turns=1000)           # следующая: beam — lt.BeamState прошлой серии
    beam, board = sim.step(board, beam, 1000, actors=[program, loop], recorders=[rec])    # шаг целиком

ШАГ (порядок зафиксирован): актёры пишут в доску (update(board)) → симулятор строит расписание параметров по
оборотам серии (уставка + возмущения доски на моментах оборотов; скорость изменений НЕ ограничивается — модель
источника, если нужна, у актёра: SupplyModel) → ядро считает серию (CppRing.track_accum: накопление средних по
строкам, TbT, потери) → доска получает результаты, фактические значения, время → ящики пишут. step делает это одним
вызовом; run — без актёров и ящиков. Актёр — любой объект с update(board): контур обратной связи, программа,
оператор; он живёт вне симулятора и пишет в доску между сериями (уставки действуют до следующей записи).

ПУЧОК. Вход run: lt.Beam (описание — частицы по нему, Beam.particles(установка, модель)), массив (n, 6) состояний
ядра или lt.BeamState. Выход — ВСЕГДА lt.BeamState: частицы (n, 6) в плоскости старта (потерянные — NaN, число
частиц не меняется: номер частицы = номер строки), оборот, на котором состояние задано (= board.turn), и
летопись потерь (оборот, элемент ядра, s). BeamState другого оборота, чем доска, — ValueError (пучок другого времени
— передайте массивом). Продолжение серий без изменений параметров ≡ одной длинной серии бит в бит (излучение off
и mean; квантовое излучение: зерно ядра — от (seed, номер запроса, частица), поэтому разрезка на серии даёт другую,
статистически равноценную реализацию шума; при том же зерне и той же последовательности серий у свежего симулятора
результат повторяется бит в бит).

ЯДРО И ДОСКИ. Симулятор помнит, какое значение каждого параметра сейчас в его ядре (единицы доски), и перед серией
доводит ядро до доски. ВСЕ параметры меняются по оборотам (расписание ядра): приращения DK/DK2/DK3 к значению на
начало серии, углы KICK/VKICK сверх проекта, V/φ ВЧ и резонаторов, задающие команды — положения DX…DROLL и FSE
(неточность установки + значение доски), BSCALE (множитель поля вставки; зазор ондулятора — масштаб полюсов по закону
типа). Постоянное на серию задающее значение ставится одной транзитной командой до серии (без расписания). Смена
положения пересчитывает только рамки элемента (соседние промежутки — точный переход между рамками, матриц дрейфов
нет). Одним симулятором можно считать разные доски (ветвление board.copy()): ядро следует за той доской, что пришла.

backend: "local" — ядро в процессе (synchrotronsim._engine); удалённый счёт и GPU — позже."""
from __future__ import annotations

import hashlib
from typing import Iterable, Optional, Sequence

import numpy as np

from .board import POSE, Board, catalog

BACKENDS = ("local",)
COORDS = ("x", "px", "y", "py", "t", "delta")


# ================================================================================================ состояние пучка
class BeamState:
    """Состояние пучка между сериями: particles (n, 6) — состояния ядра в плоскости старта (x, px, y, py, t — путь, м,
    δ; потерянные — NaN), turn — номер оборота, на котором оно задано, летопись потерь: lost_turn (оборот потери,
    −1 — жива), lost_elem (элемент ядра, n_mag — плоскость старта; −1), lost_s (s потери, м; −1), source — описание
    исходного пучка (Beam.to_dict()) или None. copy() — для ветвления; summary() — сводка; save/load — npz."""
    __slots__ = ("particles", "turn", "lost_turn", "lost_elem", "lost_s", "source")

    def __init__(self, particles, turn: int = 0, lost_turn=None, lost_elem=None, lost_s=None, source=None):
        Z = np.array(particles, float)
        if Z.ndim != 2 or Z.shape[1] != 6:
            Z = Z.reshape(-1, 6)
        n = len(Z)
        self.particles = Z
        self.turn = int(turn)
        self.lost_turn = np.full(n, -1, np.int64) if lost_turn is None else np.array(lost_turn, np.int64)
        self.lost_elem = np.full(n, -1, np.int64) if lost_elem is None else np.array(lost_elem, np.int64)
        self.lost_s = np.full(n, -1.0) if lost_s is None else np.array(lost_s, float)
        self.source = source
        if not (len(self.lost_turn) == len(self.lost_elem) == len(self.lost_s) == n):
            raise ValueError("BeamState: летопись потерь — по числу частиц")

    @property
    def n(self) -> int:
        return len(self.particles)

    @property
    def alive(self) -> np.ndarray:
        return np.all(np.isfinite(self.particles), axis=1)

    @property
    def n_alive(self) -> int:
        return int(self.alive.sum())

    def copy(self) -> "BeamState":
        return BeamState(self.particles, self.turn, self.lost_turn, self.lost_elem, self.lost_s,
                         None if self.source is None else dict(self.source))

    def summary(self) -> dict:
        """{n, n_alive, mean (6), std (6)} по живым частицам (нет живых — NaN)."""
        return _summary(self.particles)

    def save(self, path: str) -> str:
        """npz: частицы, оборот, летопись потерь (описание исходного пучка — JSON-строкой). Возврат пути."""
        import json
        import os
        os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
        np.savez(path, format=np.array("synchrotronsim.beamstate/1"), particles=self.particles,
                 turn=np.array(self.turn), lost_turn=self.lost_turn, lost_elem=self.lost_elem, lost_s=self.lost_s,
                 source=np.array(json.dumps(self.source, ensure_ascii=False)))
        return path if str(path).endswith(".npz") else str(path) + ".npz"

    @classmethod
    def load(cls, path: str) -> "BeamState":
        import json
        with np.load(path, allow_pickle=False) as z:
            if str(z["format"]) != "synchrotronsim.beamstate/1":
                raise ValueError(f"{path}: не состояние пучка SynchrotronSim")
            return cls(z["particles"], int(z["turn"]), z["lost_turn"], z["lost_elem"], z["lost_s"],
                       json.loads(str(z["source"])))

    def __repr__(self):
        return f"BeamState({self.n_alive}/{self.n} живых, оборот {self.turn})"


def _summary(Z) -> dict:
    Z = np.asarray(Z, float)
    ok = np.all(np.isfinite(Z), axis=1)
    if ok.any():
        A = Z[ok]
        mean, std = A.mean(axis=0), A.std(axis=0)
    else:
        mean = std = np.full(6, np.nan)
    return {"n": int(len(Z)), "n_alive": int(ok.sum()), "mean": mean, "std": std}


POSE_CMD = ("DX", "DY", "DZ", "DYAW", "DPITCH", "DROLL")


def facility_fingerprint(fac) -> str:
    """Отпечаток установки ПО ФИЗИКЕ — 16 знаков sha256: машина ядра (решётка с устройствами, старт, резонаторы,
    экраны — Machine.physics_fingerprint: знак нуля не различается), режим ВЧ резонаторов, неточности, имя. От записи
    мест не зависит (S05 или адрес дрейфа, center или число): паспорт установки туда-обратно — тот же отпечаток."""
    parts = [str(fac.machine().physics_fingerprint()), repr(sorted(fac.rf_mode.items())),
             repr(fac.errors._key()) if fac.errors is not None else "", str(fac.name)]
    prof = []
    for what in ("undulators", "devices"):
        s = getattr(fac, what, None)
        for g in (getattr(s, "groups", ()) or ()):
            pr = getattr(g.type, "profile", None)
            if pr is not None:
                prof.append((what, g.type.name, pr.kind, pr.key()))
    if prof:
        parts.append(repr(sorted(prof)))
    return hashlib.sha256("|".join(parts).encode("utf-8")).hexdigest()[:16]


# ================================================================================================ симулятор
class Simulator:
    """Движок: установка + модель расчёта → кольцо ядра (Facility.ring(model), строится при первой серии и
    кэшируется); run/step — серия оборотов доски и пучка (шапка модуля). close() — освободить ядро."""

    def __init__(self, facility, model, backend: str = "local"):
        from .facility import Facility, Model
        if not isinstance(facility, Facility):
            raise TypeError(f"Simulator: установка — lt.Facility, а не {type(facility).__name__}")
        if not isinstance(model, Model):
            raise TypeError(f"Simulator: модель — lt.Model, а не {type(model).__name__}")
        b = str(backend).strip().lower()
        if b not in BACKENDS:
            raise ValueError(f"Simulator: backend — {' | '.join(BACKENDS)} (в процессе); удалённый счёт и GPU — позже")
        self.facility, self.model, self.backend = facility, model, b
        self._cat = catalog(facility)
        self._ring = None
        self._applied = {}            # адрес → значение параметра в ядре сейчас (единицы доски)
        self._base = {}               # (команда, j) → значение «задающей» команды после сборки (неточности)
        self._rf0 = {}                # проект ВЧ кольца модели: rf.volt, rf.phase, rf.<резонатор>.volt|phase
        self._gap_knobs = {}
        self._rows = {}               # (DX…DROLL, j) → положение элемента в ядре сейчас (неточность + доска + вставка)
        self._pose_tab = None         # положения элементов (не нулевые) для средних серии — кэш, пока не менялись
        self._fac_fp = None           # отпечаток установки — один раз (установка в симуляторе не меняется)

    @property
    def ring(self):
        """Кольцо ядра (CppRing) — строится при первом обращении."""
        if self._ring is None:
            r = self.facility.ring(self.model)
            self._base = dict(r.set_values())
            if self.facility.rf_mode["kind"] == "sine" and r.rf:
                self._rf0 = {"rf.volt": float(r.rf["volt_mv"]), "rf.phase": float(r.rf["phase_deg"]),
                             "rf.freq": float(r.rf_frequency())}
                for c in r.cavities():
                    self._rf0[f"rf.{c['id']}.volt"] = float(c["volt_mv"])
                    self._rf0[f"rf.{c['id']}.phase"] = float(c["phase_deg"])
                    self._rf0[f"rf.{c['id']}.freq"] = float(c["freq_hz"])
            self._ring = r
        return self._ring

    def close(self):
        if self._ring is not None:
            self._ring.close()
        self._ring = None
        self._applied = {}
        self._rows = {}
        self._pose_tab = None

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()
        return False

    def __repr__(self):
        return f"Simulator({self.facility.name!r}, {self.model!r}, backend={self.backend!r})"

    # ---- шаг
    def step(self, board: Board, beam, turns: int, actors: Sequence = (), recorders: Sequence = ()):
        """Шаг целиком: актёры (update(board)) → серия (run) → ящики (write(board)). Возврат (BeamState, доска)."""
        for a in actors:
            a.update(board)
        out = self.run(board, beam, turns)
        for r in recorders:
            r.write(board)
        return out

    def run(self, board: Board, beam, turns: int):
        """Серия turns оборотов: расписание по доске → ядро → результаты, фактические значения, приводы и время — на
        доску (та же доска меняется и возвращается). beam — lt.Beam | массив (n, 6) | lt.BeamState. Возврат
        (BeamState, доска)."""
        if not isinstance(board, Board):
            raise TypeError(f"Simulator.run: доска — lt.Board, а не {type(board).__name__}")
        if isinstance(turns, bool) or int(turns) != turns or int(turns) < 1:
            raise ValueError(f"Simulator.run: turns — целое ≥ 1, а не {turns!r}")
        turns = int(turns)
        if board.facility is not self.facility and board.facility._key() != self.facility._key():
            raise ValueError("Simulator.run: доска другой установки (решётка/устройства не совпадают)")
        ring = self.ring
        cat = self._cat
        if self._rf0:
            board._bind_rf(self._rf0)
        prev = self._beam_in(beam, board)
        plan, dist_last = board._plan(turns, extra=self._applied.keys())
        sched, steps, newapp, rowcmds, rowlast, rowmean = self._schedule(plan)
        need = board.needs
        mon = cat.monitors
        all_rows = "averages" in need or "losses" in need
        rows = "all" if all_rows else (mon if "bpm" in need else [])
        what = "xy" if "averages" in need else "mean"
        tbt_rows, tbt_addr = [], []
        tbt6_rows, tbt6_addr = [], []
        for x in sorted(n for n in need if n.startswith("tbt:") or n.startswith("tbt6:")):
            prefix = "tbt6:" if x.startswith("tbt6:") else "tbt:"
            rows_out, addr_out = (tbt6_rows, tbt6_addr) if prefix == "tbt6:" else (tbt_rows, tbt_addr)
            for a in x[len(prefix):].split(","):
                a = a.strip()
                if a not in addr_out:
                    addr_out.append(a)
                    rows_out.append(cat.row(a))
        # постоянная уставка (даже не равная проектной) допустима; мешает только меняющееся внутри серии расписание
        if tbt6_rows and any(np.ptp(np.asarray(v, float)) > 0.0 for _, _, v in sched):
            raise ValueError("tbt6: полный 6D TBT поддерживается только для постоянных настроек серии "
                             "(без расписания меняющихся параметров)")
        self._apply_steps(steps, rowcmds)                 # ступеньки — до серии (транзит ядра)
        out = ring.track_accum(prev.particles, turns, rows=rows, what=what, every=board.every, turn0=board.turn,
                               ref="auto", tbt_rows=tbt_rows or None, schedule=sched or None)
        tbt6_out = None
        if tbt6_rows:                                     # полные 6D-средние в запрошенных строках
            tbt6_out = ring.track_bpm_moments(prev.particles, turns, tbt6_rows, turn0=board.turn)
        self._applied.update(newapp)
        if rowlast:
            self._rows.update(rowlast)
            self._pose_tab = None
        new = self._beam_out(prev, out, turns)
        res = self._results(need, out, rows, mon, tbt_addr, tbt6_addr, tbt6_out, prev, new,
                            board.turn, turns, board.every)
        if "averages" in need:                           # средние — в рамках элементов; экранам нужны их положения
            res["pose"] = self._pose_table(rowmean)
        if self._fac_fp is None:                         # строковый отпечаток 10⁴ элементов — ~0,1 с: не на каждой серии
            self._fac_fp = facility_fingerprint(self.facility)
        ctx = {"model": self.model.to_dict(), "backend": self.backend, "facility": self._fac_fp,
               "beam": prev.source}
        board._commit(plan, dist_last, turns, res, ctx)
        return new, board

    # ---- пучок
    def _beam_in(self, beam, board) -> BeamState:
        from .beam import Beam
        if isinstance(beam, BeamState):
            if beam.turn != board.turn:
                raise ValueError(f"Simulator.run: пучок задан на обороте {beam.turn}, а доска — на {board.turn} (пучок "
                                 f"другого времени — передайте частицы массивом: beam.particles)")
            return beam
        if isinstance(beam, Beam):
            Z = beam.particles(self.facility, self.model)
            return BeamState(Z, board.turn, source=beam.to_dict())
        Z = np.asarray(beam, float)
        if Z.ndim != 2 or Z.shape[1] != 6:
            raise ValueError(f"Simulator.run: пучок — lt.Beam, lt.BeamState или массив (n, 6), а не форма {Z.shape}")
        return BeamState(Z, board.turn, source={"kind": "particles", "n": int(len(Z))})

    def _beam_out(self, prev: BeamState, out, turns: int) -> BeamState:
        L = out["loss"]
        new = prev.alive & ~np.asarray(out["alive"], bool)
        lt_, le, ls = prev.lost_turn.copy(), prev.lost_elem.copy(), prev.lost_s.copy()
        lt_[new] = np.asarray(L["turn"])[new]
        le[new] = np.asarray(L["elem"])[new]
        ls[new] = np.asarray(L["s"])[new]
        return BeamState(np.asarray(out["final"], float), prev.turn + turns, lt_, le, ls, prev.source)

    # ---- расписание
    def _design0(self, p) -> float:
        """Значение параметра в ядре после сборки (единицы доски)."""
        if p.mode in ("rf", "cav", "cavf"):
            v = self._rf0.get(p.addr)
            if v is None:
                raise ValueError(f"Simulator: {p.addr} — у кольца нет этого ВЧ (нужны настоящие резонаторы установки; "
                                 f"сейчас {self.facility.rf_mode['kind'] or 'резонаторов нет'})")
            return v
        return float(p.design)

    def _schedule(self, plan):
        """План доски → расписание ядра [(канал, цель, значения по оборотам)], ступеньки [(параметр, значение)],
        значения доски после серии, команды положений до серии [(DX…, j, значение)] и положения в ядре после серии."""
        cat = self._cat
        sched, steps, newapp = [], [], {}
        pose, dev = {}, {}
        for a, (v0, arr) in plan.items():
            p = cat.param(a)
            if p.mode == "dpose" or (p.mode == "step" and p.cmd in POSE_CMD):
                x = v0 if arr is None else arr                 # положения — ниже, все вместе (вставка + элементы)
                if p.mode == "dpose":
                    dev.setdefault(p.target, {})[p.name] = x
                else:
                    pose[(p.cmd, int(p.target))] = x
                newapp[a] = v0 if arr is None else float(arr[-1])
                continue
            app = self._applied.get(a)
            if app is None:
                app = self._design0(p)
            if p.mode in ("step", "gap", "dfield"):
                if arr is None:                            # постоянно на серию — одной командой до серии
                    if v0 != app:
                        steps.append((p, v0))
                    continue
                sched += self._set_rows(p, arr)            # меняется внутри серии — расписание по оборотам
                newapp[a] = float(arr[-1])
                continue
            if arr is None and v0 == app:
                continue
            x = arr if arr is not None else np.array([v0])
            if p.mode == "add":
                vals = x - app
            elif p.mode == "kick":
                vals = x - p.design
            else:
                self._design0(p)                           # проверка: у кольца есть этот ВЧ
                vals = x
            sched.append((p.cmd, p.target, np.ascontiguousarray(vals, float)))
            newapp[a] = float(x[-1])
        rows, rowcmds, rowlast, rowmean = self._pose_rows(pose, dev) if (pose or dev) else ([], [], {}, {})
        return sched + rows, steps, newapp, rowcmds, rowlast, rowmean

    def _pose_table(self, means):
        """Положения элементов в ядре (неточность + доска + вставка целиком) — у кого не нули: {"rows": j, "pose":
        (n, 6) dx…droll}; меняющиеся в серии — среднее за серию (как средние пучка). Средние пучка на строке j — в
        рамке элемента j: по положению их переводят в его номинальную рамку (экраны: свет летит по пространству)."""
        if not means and self._pose_tab is not None:
            return self._pose_tab
        js = sorted({j for (c, j) in self._base if c in POSE_CMD} | {j for (_, j) in self._rows})
        cur = lambda c, j: means.get((c, j), self._rows.get((c, j), float(self._base.get((c, j), 0.0))))
        P = np.array([[cur(c, j) for c in POSE_CMD] for j in js], float).reshape(-1, 6)
        keep = np.any(P != 0.0, axis=1)
        tab = {"rows": np.asarray(js, np.int64)[keep], "pose": P[keep]}
        if not means:
            self._pose_tab = tab
        return tab

    def _pose_rows(self, pose, dev):
        """Положения элементов DX…DROLL: в ядре = неточность (после сборки) + значение доски элемента; у элементов
        вставки с положением на доске — затем вставка целиком (жёстко, facility._rigid_compose). Меняется в серии —
        строки расписания; постоянно — команда до серии (только если отличается от того, что в ядре). Возврат
        (строки, команды, положения после серии, средние за серию у меняющихся)."""
        from .facility import _rigid_compose
        cat = self._cat
        base = lambda c, j: float(self._base.get((c, j), 0.0))
        tot = {key: base(*key) + x for key, x in pose.items()}
        for inst, d in dev.items():
            vals = [d.get(k, 0.0) for k in POSE]
            if not any(np.any(np.asarray(x) != 0.0) for x in vals):
                for j in cat.dev_rows[inst]:                   # вставка на месте — у элементов только своё
                    for c in POSE_CMD:
                        tot.setdefault((c, j), base(c, j))
                continue
            js = cat.dev_rows[inst]
            g = cat.dev_geo(inst)
            T = max(int(np.size(x)) for x in vals + [tot.get((c, j), 0.0) for j in js for c in POSE_CMD])
            devp = np.array([np.broadcast_to(np.asarray(x, float), (T,)) for x in vals])
            own = np.array([[np.broadcast_to(np.asarray(tot.get((c, j), base(c, j)), float), (T,)) for c in POSE_CMD]
                            for j in js])
            out = _rigid_compose(g["el"], own, devp, g["C"], g["A"], g["U"], g["V"])
            for i, j in enumerate(js):
                for k, c in enumerate(POSE_CMD):
                    tot[(c, j)] = out[i, k] if T > 1 else float(out[i, k, 0])
        rows, cmds, last, mean = [], [], {}, {}
        for (c, j), x in tot.items():
            x = np.asarray(x, float)
            if x.ndim and np.all(x == x[0]):
                x = x[0]
            if x.ndim:
                rows.append((c, int(j), np.ascontiguousarray(x)))
                last[(c, j)] = float(x[-1])
                mean[(c, j)] = float(np.mean(x))
                continue
            v = float(x)
            if v != self._rows.get((c, j), base(c, j)):
                cmds.append((c, int(j), v))
            last[(c, j)] = v
        return rows, cmds, last, mean

    def _gap_knob(self, name):
        gid = self._cat.und_gid[name]
        k = self._gap_knobs.get(gid)
        if k is None:
            k = self._gap_knobs[gid] = self.ring.knob(f"undulator.{gid}.gap")
        return k

    def _set_rows(self, p, arr):
        """Задающий параметр (положение, fse, множитель поля, зазор), меняющийся внутри серии → строки расписания ядра
        (те же числа, что дала бы команда с этим значением: положение и fse — неточность + доска; зазор — масштаб
        полюсов по закону типа)."""
        arr = np.ascontiguousarray(arr, float)
        if p.mode == "dfield":
            return [("BSCALE", int(j), arr) for j in p.target]
        if p.mode == "gap":
            k = self._gap_knob(p.target)
            u, inv = np.unique(arr, return_inverse=True)
            f = np.ascontiguousarray(np.array([float(k._fn(float(g))) for g in u])[inv], float)
            return [("BSCALE", int(j), f) for j in k.poles]
        base = float(self._base.get((p.cmd, int(p.target)), 0.0))
        return [(p.cmd, int(p.target), base + arr)]

    def _apply_steps(self, steps, rowcmds=()):
        cmds = list(rowcmds)
        for p, v in steps:
            if p.mode == "gap":
                self._gap_knob(p.target).set(float(v))
            elif p.mode == "dfield":                        # множитель поля изгибов устройства — как зазор ИД (BSCALE)
                cmds += [("BSCALE", int(j), float(v)) for j in p.target]
            else:
                cmds.append((p.cmd, int(p.target), float(self._base.get((p.cmd, int(p.target)), 0.0)) + float(v)))
            self._applied[p.addr] = float(v)
        if cmds:
            self.ring.push_perturb(cmds)

    # ---- результаты на доску
    def _results(self, need, out, rows, mon, tbt_addr, tbt6_addr, tbt6_out, prev, new,
                 turn0, turns, every) -> dict:
        cat = self._cat
        ring = self.ring
        n_s = int(np.sum(((turn0 + np.arange(turns)) % int(every)) == 0))
        res = {"turn0": int(turn0), "turns": int(turns), "sampled_turns": n_s}
        s_rows = np.append(np.asarray(ring.s_out, float), float(ring.circumference))
        with np.errstate(invalid="ignore", divide="ignore"):
            N = np.asarray(out["n"], float)
            mean = np.asarray(out["mean"], float)
            if "bpm" in need:
                idx = np.asarray(mon, int) if rows == "all" else np.arange(len(mon))
                res["bpm"] = {"address": [cat.addr_of[j] for j in mon], "x": mean[idx, 0].copy(),
                              "y": mean[idx, 1].copy(), "sum": N[idx] / max(n_s, 1)}
            if "averages" in need:
                std = np.asarray(out["std"], float)
                res["averages"] = {"address": list(cat.addr_of), "s": s_rows, "x": mean[:, 0].copy(),
                                   "y": mean[:, 1].copy(), "sx": std[:, 0].copy(), "sy": std[:, 1].copy(),
                                   "cxy": np.asarray(out["cov_xy"], float).copy()}
            if "losses" in need:
                lost_now = prev.alive & ~np.asarray(out["alive"], bool)
                el = np.asarray(out["loss"]["elem"], int)[lost_now]
                el = np.where((el < 0) | (el > cat.n_mag), cat.n_mag, el)
                res["losses"] = {"address": list(cat.addr_of), "s": s_rows, "alive": N / max(n_s, 1),
                                 "lost": np.bincount(el, minlength=cat.n_mag + 1).astype(np.int64),
                                 "n_lost": int(lost_now.sum())}
        if "beam" in need:
            res["beam_start"] = prev.summary()
            res["beam_end"] = new.summary()
        if tbt_addr:
            T = out["tbt"]
            res["tbt"] = {"address": list(tbt_addr), "x": np.asarray(T["mean"][..., 0], float),
                          "y": np.asarray(T["mean"][..., 1], float), "n": np.asarray(T["n"], float)}
        if tbt6_addr:
            T6 = tbt6_out
            res["tbt6"] = {"address": list(tbt6_addr), "mean": np.asarray(T6["mean"], float),
                           "n": np.asarray(T6["n"], float)}
        return res


# ================================================================================================ актёры
class ProgramActor:
    """Программа уставок по времени (актёр: update(board)): steps — [(момент, адрес, значение)], момент — секунды
    модельного времени (by="t") или номер оборота (by="turn"). На каждом update по каждому адресу ставится уставка
    последней записи, чей момент наступил (board.request(адрес, value)); до первой записи адрес не трогается.
    Значение — число или сигнал (waveforms.Wave, f(t), отклик SupplyModel). Без своего состояния — годится для
    ветвления досок. Момент проверяется перед серией: точность — длина серии."""

    def __init__(self, steps: Iterable, by: str = "t"):
        if by not in ("t", "turn"):
            raise ValueError("ProgramActor: by — 't' (секунды) или 'turn' (оборот)")
        self.by = by
        self.steps = sorted(((float(m), str(a), v if callable(v) else float(v)) for m, a, v in steps),
                            key=lambda x: x[0])

    def update(self, board: Board) -> None:
        now = board.t if self.by == "t" else board.turn
        cur = {}
        for m, a, v in self.steps:
            if m <= now:
                cur[a] = v
        for a, v in cur.items():
            board.request(a, value=v)

    def __repr__(self):
        return f"ProgramActor({len(self.steps)} записей, by={self.by!r})"
