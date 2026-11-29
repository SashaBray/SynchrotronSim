# -*- coding: utf-8 -*-
"""Шлюз в пультовую (инструмент 11 обзора): soft-IOC EPICS CA над SynchrotronSim, режимы model/shadow/twin,
ступень токов с насыщением в Arbiter, среда оптимизации в духе Badger.

    py -3.14 gateway_check.py            # → workspace/results/gateway/check.json (отчёт: gateway_report.py)

A. model: реш. 26 (линейная модель орбиты RingPlant, все BPM и корректоры) как IOC — запись уставки по CA →
   орбита ровно на столбец отклика; темп такта и поток обновлений PV.
B. shadow против twin: «настоящая» машина — та же модель со скрытыми сдвигами квадруполей (σ 30 мкм), шумом
   BPM 1 мкм и своими контурами орбиты; модели-последователи читают её по CA. Расхождение модель − измерение
   по тактам и найденные двойником эквивалентные удары против истинных.
C. ступень токов: контур тюна реш. 26 (точные тюны C++-ядра) с семействами QF8B/QF8D на токах по кривой
   возбуждения QP_L_1A_L498 (граф с утечкой) — калибровка пультовой model и linear.
D. среда CAEnvironment: Нелдер–Мид по двум уставкам корректоров через CA против МНК-оптимума.
"""
import json
import math
import os
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
import numpy as np

from synchrotronsim import gateway as gw

PORT = 5984
OUT = os.path.join("workspace", "results", "gateway")
E = 6000.0


def save(d):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "check.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    print(f"  → {p}")


# ---------------------------------------------------------------- установки
def ring_session(rm, offsets=None, noise=0.0, loops=False, n_ticks=400):
    """RingPlant реш. 26 на общем RingModel; offsets=(dx, dy) — скрытые постоянные сдвиги квадруполей."""
    from control.ring_plant import RingPlant
    from control.state import ExperimentState
    from control.scheduler import Scheduler
    from control.controllers.integral_svd import IntegralSVD
    seq = None
    if offsets is not None:
        seq = (np.tile(offsets[0], (n_ticks + 1, 1)), np.tile(offsets[1], (n_ticks + 1, 1)))
    p = RingPlant(model=rm, meas_noise=noise, sig_drift=0.0, dist_seq=seq, seed=3)
    st = ExperimentState(p.schema(), history=p.history())
    s = Scheduler(p, st, dt=1e-2)
    s.add(IntegralSVD(name="orbit_x", sensor="ebpm.x", actuator_key="hkick", gain=0.3, rcond=1e-3), rate_hz=100,
          enabled=loops)
    s.add(IntegralSVD(name="orbit_y", sensor="ebpm.y", actuator_key="vkick", gain=0.3, rcond=1e-3), rate_hz=100,
          enabled=loops)
    return s


class TunePlant:
    """Тюны реш. 26 по матрице оборота C++-ядра; актуаторы quad.<семейство>.dk → DK на всех магнитах семейства."""

    def __init__(self, lattice=26, nsl=5):
        import ring_cpp as rc
        from control.ring_model import RingModel
        from control.state import Schema, History
        rm = RingModel(lattice=lattice, nsl=nsl)
        self.fams = dict(rm.quad_fams)
        self.k0 = {f: float(rm.ring.mags[idx[0]].k1) for f, idx in self.fams.items()}
        rm.close()
        self.ids = [f"quad.{f}.dk" for f in self.fams]
        self.r = rc.CppRing(lattice=lattice, design_mev=E, nsl=nsl, radiation="off", apertures=None)
        self._Schema, self._History = Schema, History

    def schema(self):
        return self._Schema(self.ids)

    def history(self):
        return self._History(["ring"], moments=("x",))

    def tunes(self, dks):
        import ring_analysis as ra
        self.r.apply_perturb(dks=[(j, float(v)) for f, v in dks.items() if v for j in self.fams[f]])
        _, M = ra.one_turn_matrix(self.r)
        return np.array(ra.tunes_from_matrix(M), float)

    def _measure(self, state):
        dk = {f: state.actual[f"quad.{f}.dk"] for f in self.fams}
        state.observables["tune"] = self.tunes(dk)

    def reset(self, state):
        self._measure(state)

    def step(self, state, dt):
        self._measure(state)

    def build_response(self, actuators, observables):
        from control.controller import ResponseMatrix
        base = self.tunes({})
        h = 1e-4
        cols = [(self.tunes({a.split(".")[1]: h}) - base) / h for a in actuators]
        return ResponseMatrix(np.column_stack(cols), ["tune.0", "tune.1"], list(actuators))

    def fingerprint(self):
        return ("tune26",)

    def close(self):
        self.r.close()


# ---------------------------------------------------------------- A
def part_model(rm):
    from caproto.threading.client import Context
    s = ring_session(rm)
    g = gw.Gateway(s, prefix="REAL:").start(run=False)
    out = {}
    try:
        p = s.plant
        out["n_mon"], out["n_corr"], out["n_pv"] = int(p.n_mon), int(p.n_corr), len(g.ch)
        ctx = Context()
        j = 17
        aid = p.hk_ids[j]
        sp, ox, rb = ctx.get_pvs(g.pv(f"act.{aid}") + ":SP", g.pv("obs.ebpm.x"), g.pv(f"act.{aid}") + ":RB", timeout=5)
        x0 = np.array(ox.read(timeout=5).data)
        sp.write([5e-6], wait=True, timeout=5)
        g.step(wait=True)
        x1 = np.array(ox.read(timeout=5).data)
        out["sp_roundtrip"] = dict(aid=aid, rb=float(rb.read(timeout=5).data[0]),
                                   dmax=float(np.max(np.abs((x1 - x0) - p.Hc[:, j] * 5e-6))),
                                   dx_max=float(np.max(np.abs(x1 - x0))))
        # темп: свободный такт с полной публикацией + подписчик на СКО орбиты
        n = {"c": 0}
        sub = ox.subscribe()
        count = lambda *a: n.__setitem__("c", n["c"] + 1)                 # noqa: E731 — caproto держит ссылку слабо
        sub.add_callback(count)
        en = ctx.get_pvs(g.pv("loop.orbit_x.enabled"), timeout=5)[0]
        en.write([1], wait=True, timeout=5)                               # контур включён — меняются все уставки
        g._thread = None
        g._stop.clear()
        import threading
        th = threading.Thread(target=g._run, args=(None,), daemon=True)
        t0 = time.perf_counter(); k0 = g.tick
        th.start(); time.sleep(4.0); g._stop.set(); th.join(5)
        dt = time.perf_counter() - t0
        out["rate"] = dict(ticks_per_s=(g.tick - k0) / dt, monitor_updates_per_s=n["c"] / dt,
                           pv_updates_per_tick=len(g.values()))
        sub.clear()
        ctx.disconnect()
    finally:
        g.stop()
    print(f"[A] PV {out['n_pv']}; запись SP → Δорбиты против столбца отклика {out['sp_roundtrip']['dmax']:.1e} м "
          f"(Δx до {out['sp_roundtrip']['dx_max'] * 1e6:.1f} мкм); такт {out['rate']['ticks_per_s']:.0f}/с, "
          f"обновлений waveform у подписчика {out['rate']['monitor_updates_per_s']:.0f}/с")
    return out


# ---------------------------------------------------------------- B
def wait_consistent(follower, src, timeout=5.0):
    """Ждать, пока подписки последователя совпадут с текущим состоянием источника (все реализованные значения
    актуаторов и наблюдаемые). Возврат — задержка распространения по CA, с (NaN — не дождались)."""
    t0 = time.perf_counter()
    act = {a: float(src.state.actual[a]) for a in follower.act_ids}
    obs = {k: np.asarray(src.state.observables[k], float) for k in follower.obs_ids}
    while time.perf_counter() - t0 < timeout:
        with follower._lock:
            ra, rm_ = dict(follower._remote_act), dict(follower._measured)
        if all(ra.get(a) == v for a, v in act.items()) and all(k in rm_ and np.array_equal(rm_[k], v)
                                                                for k, v in obs.items()):
            return time.perf_counter() - t0
        time.sleep(0.002)
    return float("nan")


def part_twin(rm, n=40, sigma=30e-6, noise=1e-6):
    rng = np.random.default_rng(7)
    nq = rm.response(rm.qx_ids, ["ebpm.x"])["ebpm.x"].shape[1]
    off = (rng.normal(0, sigma, nq), rng.normal(0, sigma, nq))
    srv = gw.CAServer()
    real = gw.Gateway(ring_session(rm, off, noise, loops=True, n_ticks=4 * n), prefix="REAL:", server=srv)
    shadow = gw.Gateway(ring_session(rm), prefix="SHD:", mode="shadow", source="REAL:", server=srv)
    twin = gw.Gateway(ring_session(rm), prefix="TWN:", mode="twin", source="REAL:", server=srv, twin_gain=0.5,
                      twin_rcond=1e-3)
    srv.start()
    rows = []
    try:
        from caproto.threading.client import Context
        real.start(run=False)
        shadow.start(run=False); twin.start(run=False)
        p = real.sch.plant
        bump_j, bump = [10, 11, 12], [20e-6, -35e-6, 20e-6]               # уставка оператора посреди прогона
        ctx = Context()
        sps = ctx.get_pvs(*[real.pv(f"act.{p.hk_ids[j]}") + ":SP" for j in bump_j], timeout=5)
        for k in range(n):
            if k == n // 2:
                for pv, v in zip(sps, bump):
                    pv.write([v], wait=True, timeout=5)
            real.step(wait=True)
            lat = max(wait_consistent(shadow, real), wait_consistent(twin, real))   # мониторы CA дошли
            shadow.step(wait=True); twin.step(wait=True)
            ox = real.state.observables["ebpm.x"]; oy = real.state.observables["ebpm.y"]
            ds, dt_ = shadow.diff_rms(), twin.diff_rms()
            rows.append(dict(tick=k + 1, real_x=float(np.sqrt(np.mean(ox ** 2))), real_y=float(np.sqrt(np.mean(oy ** 2))),
                             shadow_x=ds.get("ebpm.x"), shadow_y=ds.get("ebpm.y"),
                             twin_x=dt_.get("ebpm.x"), twin_y=dt_.get("ebpm.y"),
                             mirror_shadow=shadow.mirror_error(), mirror_twin=twin.mirror_error(), latency_s=lat,
                             corr_rms=float(np.sqrt(np.mean(real.state.actual.select(p.hk_ids) ** 2)))))
        ctx.disconnect()
        # эквивалентные удары: истинные (скрытые сдвиги через матрицу отклика) против найденных двойником
        true_x = np.linalg.pinv(p.Hc, rcond=1e-3) @ (p.Gx @ off[0])
        true_y = np.linalg.pinv(p.Hcy, rcond=1e-3) @ (p.Gy @ off[1])
        tw = twin.state.slot("twin")
        est_x = tw.select(twin.sch.plant.hk_ids); est_y = tw.select(twin.sch.plant.vk_ids)
        kicks = dict(x=dict(rel=float(np.linalg.norm(est_x - true_x) / np.linalg.norm(true_x)),
                            corr=float(np.corrcoef(est_x, true_x)[0, 1]), true=true_x, est=est_x),
                     y=dict(rel=float(np.linalg.norm(est_y - true_y) / np.linalg.norm(true_y)),
                            corr=float(np.corrcoef(est_y, true_y)[0, 1]), true=true_y, est=est_y))
        # нижний предел расхождения двойника: шум BPM + часть орбиты от сдвигов вне пространства корректоров
        res_x = p.Gx @ off[0] - p.Hc @ true_x
        floor = dict(x=float(math.sqrt(np.mean(res_x ** 2) + noise ** 2)))
    finally:
        twin.stop(); shadow.stop(); real.stop(); srv.stop()
    r = rows[-1]
    print(f"[B] настоящая машина: орбита СКО x {r['real_x'] * 1e6:.2f} мкм (контуры); shadow: расхождение x "
          f"{r['shadow_x'] * 1e6:.1f} мкм, twin: {r['twin_x'] * 1e6:.2f} мкм (предел {floor['x'] * 1e6:.2f}); удары "
          f"двойника против истинных x {kicks['x']['rel']:.2e} (корр. {kicks['x']['corr']:.6f})")
    lat = np.array([q["latency_s"] for q in rows])
    print(f"    верность зеркала уставок: max {max(q['mirror_twin'] for q in rows):.1e} рад; задержка CA медиана "
          f"{np.nanmedian(lat) * 1e3:.0f} мс, max {np.nanmax(lat) * 1e3:.0f} мс; бамп на такте {n // 2 + 1}")
    return dict(rows=rows, kicks=kicks, floor=floor, sigma=sigma, noise=noise, bump=dict(j=bump_j, v=bump, tick=n // 2 + 1))


# ---------------------------------------------------------------- C
def part_current(n=14, dnu=(0.004, -0.004)):
    from control.state import ExperimentState
    from control.scheduler import Scheduler
    from control.controllers.optics_tune import TuneLoop
    from control.current_stage import ExcitationCurve, Channel, CurrentStage
    import saturation_solve as ss
    t0 = time.time()
    curve = ExcitationCurve.from_model("QP_L", "QP_L_1A_L498", i_max=150.0, n=241)
    t_curve = time.time() - t0
    chk = [(float(i), float(curve(i)), ss.forward("QP_L", {"I": float(i)}, device="QP_L_1A_L498")["G"][0])
           for i in (12.3, 47.7, 75.2, 91.1, 133.3)]
    plant = TunePlant()
    b = 20.0138456393
    out = dict(curve=dict(I=curve.I, G=curve.g, check=chk, seconds=t_curve), runs={})
    try:
        nominal = plant.tunes({})
        R = None
        for cal in ("нет (физика)", "model", "linear"):
            st = ExperimentState(plant.schema(), history=plant.history())
            sch = Scheduler(plant, st, dt=1.0)
            stage = None
            if cal != "нет (физика)":
                stage = CurrentStage({f"quad.{f}.dk": Channel(curve, plant.k0[f], b, calibration=cal)
                                      for f in ("und_QF8B", "und_QF8D")})
                sch.arbiter.stages.append(stage)
            if R is not None:
                sch.resources._cache.update(R)                             # матрица отклика — одна на все прогоны
            st.refs["tune.target"] = nominal + np.array(dnu)
            sch.add(TuneLoop(gain=0.7), rate_hz=1.0)
            R = dict(sch.resources._cache)
            g = gw.Gateway(sch, prefix=f"C{len(out['runs'])}:") if stage is not None else None
            if g:
                g.start(run=False)
            err, cur = [], []
            try:
                for k in range(n):
                    (g.step(wait=True) if g else sch.step())
                    err.append(float(np.max(np.abs(st.observables["tune"] - st.refs["tune.target"]))))
                    if stage:
                        cur.append({a: (stage.currents[a], stage.requested[a], stage.realized[a]) for a in stage.channels})
                pv = None
                if g:
                    from caproto.threading.client import Context
                    ctx = Context()
                    q = ctx.get_pvs(g.pv("act.quad.und_QF8B.dk") + ":I", timeout=5)[0]
                    pv = float(q.read(timeout=5).data[0])
                    ctx.disconnect()
            finally:
                if g:
                    g.stop()
            gains = {a: ch.gain() for a, ch in stage.channels.items()} if stage else None
            idesign = {a: ch.i_design for a, ch in stage.channels.items()} if stage else None
            out["runs"][cal] = dict(err=err, currents=cur, gain=gains, i_design=idesign, pv_current=pv)
            print(f"[C] калибровка {cal}: |Δν − цель| по тактам {', '.join(f'{e:.1e}' for e in err[:8])} …"
                  + (f"; коэффициент передачи у проектной точки {list(gains.values())[0]:.3f}, I_проект "
                     f"{list(idesign.values())[0]:.2f} А, PV тока {pv:.3f} А" if stage else ""))
    finally:
        plant.close()
    return out


# ---------------------------------------------------------------- D
def part_env(rm):
    from scipy.optimize import minimize
    rng = np.random.default_rng(11)
    nq = rm.response(rm.qx_ids, ["ebpm.x"])["ebpm.x"].shape[1]
    off = (rng.normal(0, 3e-6, nq), np.zeros(nq))
    s = ring_session(rm, off, 0.0, loops=False, n_ticks=100000)
    g = gw.Gateway(s, prefix="ENV:").start(rate_hz=100)
    try:
        p = s.plant
        js = [5, 60]
        names = [g.pv(f"act.{p.hk_ids[j]}") + ":SP" for j in js]
        env = gw.CAEnvironment({n_: [-2e-4, 2e-4] for n_ in names}, {"orbit_rms": g.pv("obs.ebpm.x") + ":RMS"},
                               tick_pv=g.pv("meta.tick"), settle_ticks=2)
        x0 = env.get_observables(["orbit_rms"])["orbit_rms"]
        n_ev = {"n": 0}

        def f(v):
            n_ev["n"] += 1
            env.set_variables(dict(zip(names, v * 1e-6)))
            return env.get_observables(["orbit_rms"])["orbit_rms"] * 1e6
        t0 = time.time()
        res = minimize(f, np.zeros(2), method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-6, maxfev=120,
                                                                          initial_simplex=[[0, 0], [20, 0], [0, 20]]))
        t_opt = time.time() - t0
        o0 = p.Gx @ off[0]
        A = p.Hc[:, js]
        th = -np.linalg.lstsq(A, o0, rcond=None)[0]
        best = float(np.sqrt(np.mean((o0 + A @ th) ** 2)))
        env.close()
    finally:
        g.stop()
    out = dict(x0=x0, found=float(res.fun) * 1e-6, lsq=best, theta=res.x * 1e-6, theta_lsq=th, n_eval=n_ev["n"],
               seconds=t_opt)
    print(f"[D] Нелдер–Мид через CA: СКО орбиты {x0 * 1e6:.3f} → {out['found'] * 1e6:.4f} мкм за {n_ev['n']} оценок "
          f"({t_opt:.1f} с); МНК-оптимум {best * 1e6:.4f} мкм")
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    import logging
    logging.getLogger("caproto").setLevel(logging.ERROR)                  # «High load. Batched …» клиента — шум
    gw.local_env(PORT)
    from control.ring_model import RingModel
    rm = RingModel(lattice=26, nsl=8)
    res = {}
    try:
        res["model"] = part_model(rm)
        res["twin"] = part_twin(rm)
        res["env"] = part_env(rm)
    finally:
        rm.close()
    res["current"] = part_current()
    save(res)


if __name__ == "__main__":
    main()
