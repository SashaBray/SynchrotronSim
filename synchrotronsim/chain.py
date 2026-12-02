# -*- coding: utf-8 -*-
"""Несколько машин в одном опыте (инструмент 14 обзора): цепочка «источник → канал → кольцо → канал → кольцо …» с
передачей пучка макрочастиц между машинами.

    from synchrotronsim import chain as cx, ramp as rp
    lin = cx.Source.twiss("линак", n=512, E_mev=6000, twiss=cx.ring_twiss(ring), emit_x=1e-9, emit_y=1e-9,
                          sigma_delta=5e-4, sigma_z=0.3e-3)
    inj = cx.Transfer("септум", offset=(21e-3, 0, 0, 0, 0, 0))
    st = cx.RingStage("СИЛА", ring, turns=1000)
    res = cx.Complex([lin, inj, st]).run()
    res.stages[-1]["efficiency"]

Пучок (`Beam`) — координаты ядра (x, px, y, py, t, δ) у плоскости наблюдения текущей машины (у кольца — старт
оборота; канал отдаёт пучок в рамке плоскости приёмника), опорная энергия координат E_mev, заряд, абсолютное время
опыта. Потерянные частицы — NaN (камеры ядра, численная потеря), эффективность — доля живых от числа на источнике.

Звенья:
  Source     — источник: гауссов пучок по Твиссу (beam.twiss_gaussian), согласованный с кольцом (beam.matched_gaussian),
               или файл openPMD (exchange.read_openpmd);
  Transfer   — канал/септум между машинами: линейная карта R (или согласование Твисса twiss_in → twiss_out без набега
               фазы), смещение относительно орбиты приёмника (септум, бамп), дрожание выстрела (гаусс σ на 6
               координат, своё на каждый прогон), переход к опорной энергии приёмника energy_mev:
               1 + δ' = (1 + δ)·E/E', px' = px·E/E' (опора ядра — p0·c);
  RingStage  — кольцо (CppRing): хранение turns оборотов или подъём энергии (program, rf — synchrotronsim.ramp),
               рассогласование и вихревые токи, записи статистики раз в record_every оборотов. Пучок на входе
               переводится к опорной энергии кольца (program(0) или design_mev) — разница энергий становится δ.
               Часы импульсных кикеров кольца — с нуля на входе (turn0 = 0).
ЧАСТИЦА — одна на всю цепочку (Beam.particle): источник задаёт её (Source(..., particle=…); None — частица колец
цепочки или электрон), кольца обязаны иметь ту же (ring.particle; иначе ValueError — координаты другой частицы в
ядре были бы ошибкой нормировки сил k = qB/p). Перевод энергии между звеньями — по импульсу p0c (опора ядра):
1 + δ' = (1 + δ)·p/p', px' = px·p/p', t (путь c·Δt) не меняется; время звена кольца — по оборотам ядра
(у не-электрона T = C/(β0·c) на текущей энергии).
Итог `Complex.run` — `ComplexResult`: по звену — имя, вид, живых на входе/выходе, эффективность, энергия, время,
собственные эмиттансы, σ; записи колец; при run= (synchrotronsim.run.Run) — ряды stage.<имя>.* и итоговая таблица.
"""
import math
from dataclasses import dataclass, field

import numpy as np

from . import beam as bm
from . import ramp as rp

C_LIGHT = 299792458.0


# ============================================================================ пучок
@dataclass
class Beam:
    Z: np.ndarray
    E_mev: float
    charge_nc: float = 0.0
    t_s: float = 0.0
    n0: int = 0
    where: str = ""
    particle: object = None              # частица (synchrotronsim.particles); None — электрон

    def __post_init__(self):
        self.Z = np.array(self.Z, float).reshape(-1, 6)
        if not self.n0:
            self.n0 = len(self.Z)
        if self.particle is not None:
            from . import particles as _pt
            self.particle = _pt.get(self.particle)

    @property
    def alive(self):
        return np.all(np.isfinite(self.Z), axis=1)

    @property
    def n_alive(self):
        return int(self.alive.sum())

    @property
    def efficiency(self):
        return self.n_alive / self.n0 if self.n0 else float("nan")

    def stats(self, J=rp.KERNEL_J):
        return rp.beam_stats(self.Z, J)

    def rereference(self, E_new):
        """Те же частицы в координатах опорной энергии E_new (МэВ, p0c): 1 + δ' = (1 + δ)·E/E', px' = px·E/E'."""
        r = float(self.E_mev) / float(E_new)
        Z = self.Z.copy()
        Z[:, 1] *= r; Z[:, 3] *= r
        Z[:, 5] = (1.0 + Z[:, 5]) * r - 1.0
        return Beam(Z, float(E_new), self.charge_nc, self.t_s, self.n0, self.where, self.particle)


def ring_twiss(ring):
    """Твисс кольца у плоскости наблюдения (для согласованного источника): dict(betax, alphax, betay, alphay, etax,
    etapx, etay, etapy)."""
    import ring_analysis as ra
    tw = ra.twiss(ring)
    out = {k: float(tw[k][-1]) for k in ("betax", "alphax", "betay", "alphay", "etax", "etay")}
    out.update(etapx=float(tw["etaxp"][-1]), etapy=float(tw["etayp"][-1]))
    return out


# ============================================================================ звенья
class Source:
    """Источник пучка (первое звено цепочки)."""
    kind = "source"

    def __init__(self, name, make, E_mev, charge_nc=0.0, particle=None):
        self.name, self._make, self.E_mev, self.charge_nc = name, make, float(E_mev), float(charge_nc)
        self.particle = particle                 # None — частица колец цепочки (Complex.run) или электрон

    def build(self, seed=0, particle=None):
        Z = self._make(seed)
        return Beam(Z, self.E_mev, self.charge_nc, 0.0, len(Z), self.name,
                    self.particle if self.particle is not None else particle)

    @classmethod
    def twiss(cls, name, n, E_mev, twiss, emit_x, emit_y, sigma_delta=0.0, sigma_z=0.0, center=None, charge_nc=0.0,
              particle=None):
        """Гауссов пучок по Твиссу плоскости выхода источника (beam.twiss_gaussian; эмиттансы — rms, м·рад; sigma_z —
        м пути c·t; E_mev — p0c)."""
        return cls(name, lambda seed: bm.twiss_gaussian(n, twiss, emit_x, emit_y, sigma_delta, sigma_z, center, seed),
                   E_mev, charge_nc, particle)

    @classmethod
    def matched(cls, name, M, n, emittances, E_mev, orbit=None, charge_nc=0.0, particle=None):
        """Пучок, согласованный с кольцом по собственным модам матрицы оборота M (beam.matched_gaussian, rms-эмиттансы
        мод)."""
        return cls(name, lambda seed: bm.matched_gaussian(M, n, emittances, orbit, seed), E_mev, charge_nc, particle)

    @classmethod
    def openpmd(cls, name, path, energy_mev=None, particle=None):
        """Пучок из файла openPMD (exchange.write_openpmd или внешний код): опорная энергия — из файла
        (reference_pc_eV) или energy_mev; потерянные (статус ≠ 1) — NaN, заряд — сумма весов."""
        from . import exchange as ex
        Z, meta = ex.read_openpmd(path, energy_mev=energy_mev)
        Z = np.asarray(Z, float)
        Z[np.asarray(meta["status"]) != 1] = np.nan
        if energy_mev is None:
            E = float(meta["reference_pc_eV"]) / 1e6            # опорная энергия — p0c (как ядро)
        else:
            E = float(energy_mev)
        q = float(np.sum(meta["weight"])) * 1.602176634e-19 * 1e9
        if particle is not None:                                 # заряд пучка — веса × |q| частицы
            from . import particles as _pt
            q *= abs(_pt.get(particle).charge)
        return cls(name, lambda seed: Z.copy(), E, q, particle)


def _twiss_map(tin, tout):
    """Линейная карта 6×6, переводящая Твисс tin в tout в каждой плоскости без набега фазы (идеальный согласованный
    канал): R = B_out·B_in⁻¹, B = [[√β, 0], [−α/√β, 1/√β]]; δ и t не меняются, дисперсия — отдельно (вход η → 0,
    выход 0 → η)."""
    R = np.eye(6)
    for i, p in ((0, "x"), (2, "y")):
        def B(t):
            b, a = float(t[f"beta{p}"]), float(t.get(f"alpha{p}", 0.0))
            return np.array([[math.sqrt(b), 0.0], [-a / math.sqrt(b), 1.0 / math.sqrt(b)]])
        R[i:i + 2, i:i + 2] = B(tout) @ np.linalg.inv(B(tin))
    D_in = np.zeros(6); D_out = np.zeros(6)
    for i, k in ((0, "etax"), (1, "etapx"), (2, "etay"), (3, "etapy")):
        D_in[i] = float(tin.get(k, 0.0)); D_out[i] = float(tout.get(k, 0.0))
    # z_β = z − D_in·δ → R → + D_out·δ
    C = np.eye(6); C[:, 5] -= D_in; C[5, 5] = 1.0
    A = np.eye(6); A[:, 5] += D_out; A[5, 5] = 1.0
    return A @ R @ C


class Transfer:
    """Канал/септум между машинами (см. шапку). R — карта 6×6 (None — единичная или согласование Твисса при
    twiss_in/twiss_out); offset — смещение центра в рамке приёмника (6 чисел, относительно его орбиты — ввод со
    смещением); jitter — σ дрожания центра от выстрела к выстрелу (6 чисел); energy_mev — опорная энергия на выходе
    (None — как на входе)."""
    kind = "transfer"

    def __init__(self, name, R=None, offset=None, jitter=None, energy_mev=None, twiss_in=None, twiss_out=None):
        self.name = name
        if R is None and (twiss_in is not None or twiss_out is not None):
            if twiss_in is None or twiss_out is None:
                raise ValueError("Transfer: согласование — оба twiss_in и twiss_out")
            R = _twiss_map(twiss_in, twiss_out)
        self.R = None if R is None else np.asarray(R, float)
        self.offset = np.zeros(6) if offset is None else np.asarray(offset, float)
        self.jitter = None if jitter is None else np.asarray(jitter, float)
        self.energy_mev = energy_mev

    def apply(self, b, seed=0, index=0):
        """index — номер канала среди каналов цепочки (свой поток дрожания у каждого; первый — как раньше)."""
        Z = b.Z.copy()
        if self.R is not None:
            Z = Z @ self.R.T
        shift = self.offset.copy()
        if self.jitter is not None and np.any(self.jitter):
            key = [int(seed), 0x6A74] + ([int(index)] if index else [])
            shift = shift + np.random.default_rng(key).normal(0.0, 1.0, 6) * self.jitter
        Z = Z + shift
        out = Beam(Z, b.E_mev, b.charge_nc, b.t_s, b.n0, self.name, b.particle)
        if self.energy_mev is not None and float(self.energy_mev) != b.E_mev:
            out = out.rereference(float(self.energy_mev))
        out.where = self.name
        return out, dict(shift=shift)


class RingStage:
    """Кольцо в цепочке (см. шапку). turns — оборотов хранения (без program) или подъёма (None — вся программа);
    program/rf/mistrack/eddy/update_every — synchrotronsim.ramp.track_ramp; record_every — каденс записей."""
    kind = "ring"

    def __init__(self, name, ring, turns=None, program=None, rf=None, mistrack=(), eddy=None, update_every=100,
                 record_every=10, scal=None):
        if program is None and turns is None:
            raise ValueError("RingStage: хранение — задайте turns")
        self.name, self.ring, self.turns = name, ring, turns
        self.program, self.rf, self.mistrack, self.eddy = program, rf, tuple(mistrack), eddy
        self.update_every, self.record_every, self.scal = int(update_every), int(record_every), scal

    def T0(self):
        """Время оборота при текущей энергии кольца: C_RF/c (у не-электрона без ВЧ — C/(β0·c))."""
        r = self.ring
        if r.rf:
            return r.rf_circumference() / C_LIGHT
        return (r.rev_length() if hasattr(r, "rev_length") else r.circumference) / C_LIGHT

    def run(self, b, progress=None):
        r = self.ring
        from . import particles as _pt
        pr = _pt.of_ring(r)
        pb = _pt.get(b.particle)
        if pb != pr:
            raise ValueError(f"RingStage {self.name}: пучок — {pb.name}, кольцо — {pr.name}: частица одна на цепочку")
        E_in = float(self.program(0.0)) if self.program is not None else float(r.design_mev)
        if float(r.design_mev) != E_in:
            r.set_energy(E_in)
        b = b.rereference(E_in) if b.E_mev != E_in else b
        T = self.T0()
        if self.program is not None:
            Z, rec = rp.track_ramp(r, self.program, b.Z, rf=self.rf, n_turns=self.turns, record_every=self.record_every,
                                   mistrack=self.mistrack, eddy=self.eddy, update_every=self.update_every,
                                   scal=self.scal, progress=progress)
            n = int(rec["turn"][-1])
            E_out = float(rec["E"][-1])
            dt = float(rec["t"][-1])                            # время программы по оборотам (у e± = n·T)
        else:
            n, E_out = int(self.turns), E_in
            dt = n * T
            Z = b.Z.copy()
            rec = {k: [] for k in ("turn", "t", "E", "V", "phi", "alive", "mean", "sigma", "eps")}
            V = float(r.rf["volt_mv"]) if r.rf else 0.0
            ph = float(r.rf["phase_deg"]) if r.rf else 0.0
            k = 0
            while True:
                s = rp.beam_stats(Z)
                for key, v in (("turn", k), ("t", k * T), ("E", E_in), ("V", V), ("phi", ph), ("alive", s["alive"]),
                               ("mean", s["mean"]), ("sigma", s["sigma"]), ("eps", s["eps"])):
                    rec[key].append(v)
                if k >= n:
                    break
                m = min(self.record_every, n - k)
                Z = r.track(Z, m, turn0=k)
                k += m
                if progress is not None:
                    progress(k, n)
            rec = {key: np.array(v) for key, v in rec.items()}
        out = Beam(Z, E_out, b.charge_nc, b.t_s + dt, b.n0, self.name, b.particle)
        return out, rec


@dataclass
class ComplexResult:
    stages: list = field(default_factory=list)
    records: dict = field(default_factory=dict)
    beam: Beam = None

    def table(self):
        """Строки итога для печати/CSV: имя, вид, живых, эффективность, E, t, εx, εy, σδ, σz."""
        rows = []
        for s in self.stages:
            rows.append((s["name"], s["kind"], s["n_alive"], s["efficiency"], s["E_mev"], s["t_s"], *s["eps"][:2],
                         s["sigma"][5], s["sigma"][4]))
        return rows


class Complex:
    """Цепочка звеньев: первое — Source, дальше Transfer и RingStage в любом порядке."""

    def __init__(self, stages, name=""):
        stages = list(stages)
        if not stages or not isinstance(stages[0], Source):
            raise ValueError("Complex: первое звено — Source")
        self.stages, self.name = stages, name

    def particle(self):
        """Частица цепочки: у источника — его; иначе общая частица колец (разные — ValueError); колец нет — электрон."""
        from . import particles as _pt
        rings = {_pt.of_ring(st.ring) for st in self.stages if isinstance(st, RingStage)}
        src = self.stages[0].particle
        if src is not None:
            return _pt.get(src)
        if len(rings) > 1:
            raise ValueError(f"Complex: у колец разные частицы {sorted(p.name for p in rings)} — частица одна на цепочку")
        return next(iter(rings)) if rings else _pt.ELECTRON

    def run(self, seed=0, run=None, verbose=False):
        res = ComplexResult()
        part = self.particle()
        b = None
        n_tr = 0                                             # номер канала — зерно его дрожания
        for i, st in enumerate(self.stages):
            if isinstance(st, Source):
                if i:
                    raise ValueError("Complex: Source — только первым звеном")
                b = st.build(seed, part)
                extra = {}
            elif isinstance(st, Transfer):
                b, extra = st.apply(b, seed, n_tr)
                n_tr += 1
            elif isinstance(st, RingStage):
                prog = (lambda k, n, nm=st.name: print(f"  {nm}: {k}/{n}", flush=True)) if verbose else None
                b, rec = st.run(b, progress=prog)
                res.records[st.name] = rec
                extra = {}
                if run is not None:
                    for key in ("alive", "E"):
                        for turn, v in zip(rec["turn"], rec[key]):
                            run.record(f"stage.{st.name}.{key}", int(turn), float(v))
                    for j, nm in enumerate(("eps_x", "eps_y", "eps_z")):
                        for turn, v in zip(rec["turn"], rec["eps"][:, j]):
                            run.record(f"stage.{st.name}.{nm}", int(turn), float(v))
            else:
                raise ValueError(f"Complex: неизвестное звено {st!r}")
            s = b.stats()
            row = dict(name=st.name, kind=st.kind, n_alive=b.n_alive, efficiency=b.efficiency, E_mev=b.E_mev,
                       t_s=b.t_s, eps=s["eps"], sigma=s["sigma"], mean=s["mean"], **extra)
            res.stages.append(row)
            if verbose:
                print(f"[{st.kind}] {st.name}: живых {b.n_alive}/{b.n0} ({b.efficiency:.4f}), E {b.E_mev:.2f} МэВ, "
                      f"εx {s['eps'][0]:.3e}, εy {s['eps'][1]:.3e}, σδ {s['sigma'][5]:.3e}", flush=True)
        res.beam = b
        if run is not None:
            run.artifact("complex", dict(stages=np.array([r["name"] for r in res.stages]),
                                         efficiency=np.array([r["efficiency"] for r in res.stages]),
                                         E_mev=np.array([r["E_mev"] for r in res.stages]),
                                         eps=np.array([r["eps"] for r in res.stages])),
                         meta=self.name)
        return res
