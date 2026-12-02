# -*- coding: utf-8 -*-
"""Шлюз в пультовую: soft-IOC EPICS Channel Access (caproto) над планировщиком SynchrotronSim (инструмент 11).

Имена PV — адреса единого пространства (synchrotronsim.addresses) с точками → двоеточиями под префиксом:

    <P>obs:ebpm:x            наблюдаемая (вектор — waveform), <P>obs:ebpm:x:RMS — её СКО
    <P>act:corr:000:hkick:SP уставка актуатора извне (запись) — слот «gateway» доски: требуемое = config + Σ контуров + SP
    <P>act:corr:000:hkick:RB реализованное значение (state.actual после привода Limits)
    <P>loop:<имя>:enabled    вкл/выкл контура (запись 0/1, безударно), <P>loop:<имя>:gain — коэффициент (запись)
    <P>act:<aid>:I           ток актуатора (А), если в Arbiter есть ступень токов (control.current_stage)
    <P>meta:model_time, <P>meta:tick, <P>meta:mode, <P>meta:tick_rate
    <P>diff:ebpm:x[:RMS]     shadow/twin: модель − измерение
    <P>twin:ebpm:x           twin: эквивалентные удары калибровки (по актуаторам пары), <P>twin:enabled (запись)

РЕЖИМЫ:
  model  — SynchrotronSim сам машина: приложения (pyAML, Badger, pySC, Phoebus) пишут SP и читают показания;
  shadow — модель следует за ДРУГОЙ IOC (настоящая машина или её модель): подписка на реализованные значения
           актуаторов источника (`<S>act:…:RB`) → зеркало в слот «gateway»; измерения источника (`<S>obs:…`) →
           публикация расхождения diff = модель − измерение. В источник ничего не пишется;
  (в shadow/twin собственные контуры планировщика выключаются — модель следует за источником)
  twin   — shadow + онлайн-калибровка: слот «twin» копит эквивалентные удары c += g·R⁺(измерение − модель) по
           парам «наблюдаемая → актуаторы» (матрица отклика plant'а, SVD с отсечкой rcond), так что абсолютная
           модель сходится к измерению в пределах управляемого подпространства. В показаниях RB калибровка не
           видна (RB = actual − twin), она публикуется отдельно.

Имена источника по умолчанию — те же адреса под его префиксом; для чужой системы имён — `source_map`
{адрес → имя PV}. Запуск: `Gateway(sch, prefix="SS:").start(rate_hz=10)`; синхронно — `step()`.
Сеть: CA по умолчанию на 127.0.0.1 (`local_env(port)`); наружу — interfaces=("0.0.0.0",).
"""
from __future__ import annotations

import asyncio
import os
import threading
import time
from typing import Dict, Iterable, Optional

import numpy as np

MODES = ("model", "shadow", "twin")


def local_env(port: int = 5064, repeater_port: Optional[int] = None) -> Dict[str, str]:
    """Переменные среды EPICS для CA на 127.0.0.1 (сервер и клиент), порт port. Ставить ДО создания контекстов."""
    env = dict(EPICS_CA_ADDR_LIST="127.0.0.1", EPICS_CA_AUTO_ADDR_LIST="NO", EPICS_CAS_INTF_ADDR_LIST="127.0.0.1",
               EPICS_CA_SERVER_PORT=str(int(port)), EPICS_CAS_SERVER_PORT=str(int(port)),
               EPICS_CA_REPEATER_PORT=str(int(repeater_port or port + 1)))
    os.environ.update(env)
    return env


def pv_name(prefix: str, addr: str) -> str:
    return prefix + addr.replace(".", ":")


class CAServer:
    """Один caproto-сервер CA в своём потоке (asyncio) — на один или несколько шлюзов (у каждого свой префикс)."""

    def __init__(self, interfaces: Iterable[str] = ("127.0.0.1",)):
        self.interfaces = list(interfaces)
        self.pvdb: Dict[str, object] = {}
        self.loop = None
        self._thread = None
        self._task = None
        self._ready = threading.Event()
        self._err = None

    def add(self, pvdb: Dict[str, object]) -> None:
        dup = set(pvdb) & set(self.pvdb)
        if dup:
            raise ValueError(f"CAServer: PV уже есть: {sorted(dup)[:3]}")
        self.pvdb.update(pvdb)

    def start(self) -> "CAServer":
        if self._thread is not None:
            return self
        from caproto.asyncio.server import Context
        self.loop = asyncio.new_event_loop()
        self._stopping = False

        def on_err(loop, ctx):                                              # отмена accept при остановке (WinError 995)
            e = ctx.get("exception")
            if self._stopping and isinstance(e, OSError):
                return
            loop.default_exception_handler(ctx)
        self.loop.set_exception_handler(on_err)

        def run():
            asyncio.set_event_loop(self.loop)

            async def main():
                try:
                    ctx = Context(self.pvdb, interfaces=self.interfaces)   # контекст — внутри своего цикла
                    self._task = asyncio.ensure_future(ctx.run())
                except Exception as e:                                     # noqa: BLE001
                    self._err = e
                    self._ready.set()
                    return
                self._ready.set()
                try:
                    await self._task
                except asyncio.CancelledError:
                    pass
            self.loop.run_until_complete(main())

        self._thread = threading.Thread(target=run, name="ca-server", daemon=True)
        self._thread.start()
        self._ready.wait(10)
        if self._err:
            raise self._err
        time.sleep(0.2)                                                     # сокеты поиска подняты
        return self

    def push(self, updates: Dict[str, object], wait: bool = False):
        """Обновить значения PV из потока модели (без проверки verify_value — это не запись клиента)."""
        if not updates or self.loop is None:
            return None

        async def go():
            for ch, v in updates.items():
                await ch.write(v, verify_value=False)
        fut = asyncio.run_coroutine_threadsafe(go(), self.loop)
        if wait:
            fut.result(10)
        return fut

    def stop(self) -> None:
        self._stopping = True
        if self.loop is not None and self._task is not None:
            self.loop.call_soon_threadsafe(self._task.cancel)
        if self._thread is not None:
            self._thread.join(5)
        self._thread = None


def _channels():
    from caproto import ChannelDouble, ChannelInteger, ChannelString

    class Writable(ChannelDouble):
        """Запись клиента → обратный вызов (поток сервера), значение принимается как есть."""

        def __init__(self, *a, on_put=None, **kw):
            super().__init__(*a, **kw)
            self._on_put = on_put

        async def verify_value(self, value):
            if self._on_put is not None:
                self._on_put(value)
            return value

    class WritableInt(ChannelInteger):
        def __init__(self, *a, on_put=None, **kw):
            super().__init__(*a, **kw)
            self._on_put = on_put

        async def verify_value(self, value):
            if self._on_put is not None:
                self._on_put(value)
            return value
    return ChannelDouble, ChannelInteger, ChannelString, Writable, WritableInt


def _scalar(v) -> float:
    return float(np.ravel(np.asarray(v, float))[0])


class Gateway:
    """Soft-IOC над планировщиком (control.Scheduler) в одном из режимов MODES. См. модуль-docstring."""

    def __init__(self, sch, prefix: str = "SS:", mode: str = "model", source: Optional[str] = None,
                 source_map: Optional[Dict[str, str]] = None, server: Optional[CAServer] = None,
                 interfaces: Iterable[str] = ("127.0.0.1",), observables: Optional[Iterable[str]] = None,
                 actuators: Optional[Iterable[str]] = None, twin: Optional[Dict[str, list]] = None,
                 twin_gain: float = 0.5, twin_rcond: float = 1e-3, publish_every: int = 1):
        if mode not in MODES:
            raise ValueError(f"Gateway: режим {mode!r} — один из {MODES}")
        if mode != "model" and not (source or source_map):
            raise ValueError(f"Gateway: режиму {mode} нужен источник (source= префикс или source_map=)")
        self.sch, self.state = sch, sch.state
        self.prefix, self.mode, self.source = prefix, mode, source
        self.source_map = dict(source_map or {})
        self.publish_every = max(1, int(publish_every))
        self.obs_ids = list(observables) if observables is not None else sorted(self.state.observables)
        self.obs_ids = [k for k in self.obs_ids                           # пустой вектор в PV не выразить — без PV
                        if np.size(self.state.observables.get(k, [0.0])) > 0]
        self._tw_used = None                                              # калибровка twin, с которой шёл такт
        self.act_ids = list(actuators) if actuators is not None else list(self.state.schema.ids)
        self._lock = threading.Lock()
        self._pending: Dict[str, float] = {}
        self._pending_loops: Dict[tuple, float] = {}
        self._measured: Dict[str, np.ndarray] = {}
        self._remote_act: Dict[str, float] = {}
        self._client = None
        self._subs = []
        self._cbs = []                                                    # caproto держит обратные вызовы СЛАБО
        self._thread = None
        self._stop = threading.Event()
        self._last: Dict[object, object] = {}
        self._fut = None
        self.tick = 0
        self.tick_rate = 0.0
        self.twin_on = mode == "twin"
        self.twin_gain, self.twin_rcond = float(twin_gain), float(twin_rcond)
        self.twin_pairs = {}                                              # наблюдаемая → (актуаторы, R⁺)
        if mode == "twin":
            self._setup_twin(twin)
        if mode != "model":                                               # модель следует за источником: свои контуры
            for name in list(sch.loops):                                  # выключены (иначе двойная коррекция)
                sch.set_enabled(name, False, mode="release")
        self.stages_i = [s for s in getattr(sch.arbiter, "stages", []) if hasattr(s, "currents")]
        self.server = server or CAServer(interfaces)
        self._own_server = server is None
        self.ch: Dict[str, object] = {}
        self._build()
        self.server.add(self.ch)

    # ---------------------------------------------------------------- PV
    def pv(self, addr: str) -> str:
        return pv_name(self.prefix, addr)

    def _build(self):
        Dbl, Int, Str, W, WInt = _channels()
        st = self.state
        for k in self.obs_ids:
            v = np.atleast_1d(np.asarray(st.observables.get(k, [0.0]), float))
            self.ch[self.pv(f"obs.{k}")] = Dbl(value=v.tolist() if v.size > 1 else float(v[0]), max_length=int(v.size),
                                               precision=9)
            if v.size > 1:
                self.ch[self.pv(f"obs.{k}") + ":RMS"] = Dbl(value=float(np.sqrt(np.mean(v * v))), precision=9)
        for aid in self.act_ids:
            sp = float(st.slot("gateway")[aid]) + float(st.config[aid])
            self.ch[self.pv(f"act.{aid}") + ":SP"] = W(value=sp, precision=9,
                                                      on_put=(lambda v, a=aid: self._put_sp(a, v)))
            self.ch[self.pv(f"act.{aid}") + ":RB"] = Dbl(value=float(st.actual[aid]), precision=9)
        for name, spec in self.sch.loops.items():
            self.ch[self.pv(f"loop.{name}.enabled")] = WInt(value=int(spec.enabled),
                                                            on_put=(lambda v, n=name: self._put_loop(n, "enabled", v)))
            if hasattr(spec.controller, "gain"):
                self.ch[self.pv(f"loop.{name}.gain")] = W(value=float(spec.controller.gain), precision=6,
                                                          on_put=(lambda v, n=name: self._put_loop(n, "gain", v)))
        for stg in self.stages_i:                                         # токи ступени Arbiter (модель магнитов)
            for aid in stg.channels:
                self.ch[self.pv(f"act.{aid}") + ":I"] = Dbl(value=float(stg.currents.get(aid, 0.0)), precision=6,
                                                           units="A")
        self.ch[self.pv("meta.model_time")] = Dbl(value=float(st.t), precision=9)
        self.ch[self.pv("meta.tick")] = Int(value=0)
        self.ch[self.pv("meta.tick_rate")] = Dbl(value=0.0, precision=3)
        self.ch[self.pv("meta.mode")] = Str(value=self.mode)
        if self.mode != "model":
            for k in self.obs_ids:
                n = np.atleast_1d(np.asarray(st.observables.get(k, [0.0]))).size
                self.ch[self.pv(f"diff.{k}")] = Dbl(value=[0.0] * n if n > 1 else 0.0, max_length=n, precision=9)
                self.ch[self.pv(f"diff.{k}") + ":RMS"] = Dbl(value=0.0, precision=9)
        if self.mode == "twin":
            for k, (ids, _) in self.twin_pairs.items():
                self.ch[self.pv(f"twin.{k}")] = Dbl(value=[0.0] * len(ids), max_length=len(ids), precision=9)
            self.ch[self.pv("twin.enabled")] = WInt(value=1, on_put=self._put_twin)

    def _put_sp(self, aid, v):
        with self._lock:
            self._pending[aid] = _scalar(v)

    def _put_loop(self, name, field, v):
        with self._lock:
            self._pending_loops[(name, field)] = _scalar(v)

    def _put_twin(self, v):
        self.twin_on = bool(_scalar(v))

    # ---------------------------------------------------------------- источник (shadow / twin)
    def _src(self, addr: str) -> str:
        return self.source_map.get(addr) or pv_name(self.source or "", addr)

    def connect_source(self, timeout: float = 5.0) -> "Gateway":
        """Подписаться на источник: реализованные значения актуаторов и наблюдаемые."""
        if self.mode == "model" or self._client is not None:
            return self
        from caproto.threading.client import Context
        self._client = Context()
        has = lambda addr: bool(self.source) or addr in self.source_map    # без префикса источника — только адреса карты
        want = {self._src(f"act.{a}") + ("" if f"act.{a}" in self.source_map else ":RB"): ("act", a)
                for a in self.act_ids if has(f"act.{a}")}
        want.update({self._src(f"obs.{k}"): ("obs", k) for k in self.obs_ids if has(f"obs.{k}")})
        names = list(want)
        pvs = self._client.get_pvs(*names, timeout=timeout)
        for pv in pvs:
            pv.wait_for_connection(timeout=timeout)
        for name, pv in zip(names, pvs):
            kind, key = want[name]

            def cb(sub, resp, kind=kind, key=key):
                with self._lock:
                    if kind == "act":
                        self._remote_act[key] = float(np.ravel(resp.data)[0])
                    else:
                        self._measured[key] = np.array(resp.data, float)
            sub = pv.subscribe()
            self._cbs.append(cb)                                          # иначе замыкание соберёт GC — подписка умрёт
            sub.add_callback(cb)
            self._subs.append(sub)
            r = pv.read(timeout=timeout)                                   # первое значение — сразу
            cb(None, r)
        return self

    def _mirror(self):
        """shadow/twin: уставка слота «gateway» = реализованное значение источника − config."""
        with self._lock:
            acts = dict(self._remote_act)
        if acts:
            g = self.state.slot("gateway")
            for aid, v in acts.items():
                g[aid] = v - self.state.config[aid]

    def _setup_twin(self, pairs):
        plant = self.sch.plant
        if pairs is None:
            pairs = {}
            ids = set(self.state.schema.ids)
            if "ebpm.x" in self.obs_ids and getattr(plant, "hk_ids", None):
                pairs["ebpm.x"] = [a for a in plant.hk_ids if a in ids]
            if "ebpm.y" in self.obs_ids and getattr(plant, "vk_ids", None):
                pairs["ebpm.y"] = [a for a in plant.vk_ids if a in ids]
        if not pairs:
            raise ValueError("Gateway twin: не заданы пары «наблюдаемая → актуаторы» (twin=)")
        for k, ids in pairs.items():
            R = self.sch.resources.response(list(ids), [k]).R
            self.twin_pairs[k] = (list(ids), np.linalg.pinv(R, rcond=self.twin_rcond))

    def _twin_update(self):
        if not self.twin_on:
            return
        with self._lock:
            meas = dict(self._measured)
        slot = self.state.slot("twin")
        for k, (ids, P) in self.twin_pairs.items():
            if k not in meas:
                continue
            r = meas[k] - np.asarray(self.state.observables[k], float)
            idx = self.state.schema.indices(ids)
            slot.v[idx] += self.twin_gain * (P @ r)

    # ---------------------------------------------------------------- такт
    def _apply_pending(self):
        with self._lock:
            pend, self._pending = self._pending, {}
            pl, self._pending_loops = self._pending_loops, {}
        if pend:
            g = self.state.slot("gateway")
            for aid, v in pend.items():
                g[aid] = v - self.state.config[aid]
        for (name, field), v in pl.items():
            if field == "enabled":
                self.sch.set_enabled(name, bool(v))
            elif field == "gain":
                self.sch.loops[name].controller.gain = float(v)

    def step(self, publish: bool = True, wait: bool = False):
        """Один такт: записи клиентов → зеркало источника → шаг планировщика → калибровка twin → публикация."""
        self._apply_pending()
        if self.mode != "model":
            self._mirror()
        tw = self.state.target_slots.get("twin")
        self._tw_used = None if tw is None else tw.v.copy()                # калибровка, с которой идёт такт
        self.sch.step()
        if self.mode == "twin":
            self._twin_update()
        self.tick += 1
        if publish and self.tick % self.publish_every == 0:
            self.publish(wait=wait)

    def values(self) -> Dict[str, object]:
        """Текущие значения всех PV шлюза (имя → значение) — то, что уйдёт в публикацию."""
        st = self.state
        out = {}
        for k in self.obs_ids:
            v = np.atleast_1d(np.asarray(st.observables.get(k, [0.0]), float))
            out[self.pv(f"obs.{k}")] = v.tolist() if v.size > 1 else float(v[0])
            if v.size > 1:
                out[self.pv(f"obs.{k}") + ":RMS"] = float(np.sqrt(np.mean(v * v)))
        tw = st.target_slots.get("twin")
        g = st.slot("gateway")
        # RB = actual − калибровка, С КОТОРОЙ посчитан actual (до _twin_update этого такта; как mirror_error) —
        # иначе на каждом такте калибровки RB отличался бы от источника на её приращение
        used = self._tw_used if self.tick else (None if tw is None else tw.v)
        sch = st.schema
        for aid in self.act_ids:
            rb = float(st.actual[aid]) - (float(used[sch.index(aid)]) if used is not None else 0.0)
            out[self.pv(f"act.{aid}") + ":RB"] = rb
            out[self.pv(f"act.{aid}") + ":SP"] = float(st.config[aid]) + float(g[aid])
        for stg in self.stages_i:
            for aid in stg.channels:
                out[self.pv(f"act.{aid}") + ":I"] = float(stg.currents.get(aid, 0.0))
        for name, spec in self.sch.loops.items():
            out[self.pv(f"loop.{name}.enabled")] = int(spec.enabled)
        out[self.pv("meta.model_time")] = float(st.t)
        out[self.pv("meta.tick")] = int(self.tick)
        out[self.pv("meta.tick_rate")] = float(self.tick_rate)
        if self.mode != "model":
            with self._lock:
                meas = dict(self._measured)
            for k in self.obs_ids:
                if k in meas:
                    d = np.atleast_1d(np.asarray(st.observables[k], float) - meas[k])
                    out[self.pv(f"diff.{k}")] = d.tolist() if d.size > 1 else float(d[0])
                    out[self.pv(f"diff.{k}") + ":RMS"] = float(np.sqrt(np.mean(d * d)))
        if self.mode == "twin" and tw is not None:
            for k, (ids, _) in self.twin_pairs.items():
                out[self.pv(f"twin.{k}")] = tw.select(ids).tolist()
        return out

    def mirror_error(self) -> float:
        """shadow/twin: max|actual − twin − источник| по зеркалируемым актуаторам (верность зеркала уставок)."""
        with self._lock:
            acts = dict(self._remote_act)
        tw = getattr(self, "_tw_used", None)
        sch = self.state.schema
        return max((abs(float(self.state.actual[a]) - (float(tw[sch.index(a)]) if tw is not None else 0.0) - v)
                    for a, v in acts.items()), default=0.0)

    def diff_rms(self) -> Dict[str, float]:
        """shadow/twin: СКО расхождения модель − измерение по наблюдаемым (в потоке модели)."""
        with self._lock:
            meas = dict(self._measured)
        return {k: float(np.sqrt(np.mean((np.asarray(self.state.observables[k], float) - meas[k]) ** 2)))
                for k in self.obs_ids if k in meas}

    def publish(self, wait: bool = False):
        if self._fut is not None and not self._fut.done() and not wait:
            return                                                         # прошлая публикация ещё идёт — кадр пропущен
        vals = self.values()
        upd = {}
        for name, v in vals.items():
            if self._last.get(name) != v:
                upd[self.ch[name]] = v
                self._last[name] = v
        self._fut = self.server.push(upd, wait=wait)

    # ---------------------------------------------------------------- жизненный цикл
    def start(self, rate_hz: Optional[float] = None, run: bool = True) -> "Gateway":
        """Поднять сервер (если свой), подписаться на источник, запустить такт в потоке (rate_hz — темп в
        тактах/с по стенным часам; None — как можно быстрее). run=False — только сервер (такт — вручную step())."""
        if self._own_server:
            self.server.start()
        self.connect_source()
        self.publish(wait=True)
        if run:
            self._stop.clear()
            self._thread = threading.Thread(target=self._run, args=(rate_hz,), name=f"gw-{self.prefix}", daemon=True)
            self._thread.start()
        return self

    def _run(self, rate_hz):
        period = 1.0 / rate_hz if rate_hz else 0.0
        t0 = time.perf_counter(); n0 = self.tick
        nxt = time.perf_counter()
        while not self._stop.is_set():
            self.step()
            now = time.perf_counter()
            if now - t0 >= 1.0:
                self.tick_rate = (self.tick - n0) / (now - t0)
                t0, n0 = now, self.tick
            if period:
                nxt += period
                d = nxt - time.perf_counter()
                if d > 0:
                    self._stop.wait(d)
                else:
                    nxt = time.perf_counter()

    def stop(self) -> None:
        self._stop.set()
        if self._thread is not None:
            self._thread.join(10)
            self._thread = None
        for s in self._subs:
            try:
                s.clear()
            except Exception:                                              # noqa: BLE001
                pass
        self._subs = []
        self._cbs = []
        if self._client is not None:
            try:
                self._client.disconnect()
            except Exception:                                              # noqa: BLE001
                pass
            self._client = None
        if self._own_server:
            self.server.stop()


class CAEnvironment:
    """Среда оптимизации в духе Badger (Environment: variables/observables, get/set) поверх PV шлюза или любой IOC.
    variables — {имя PV уставки: [мин, макс]}; observables — {имя: имя PV}; settle — ожидание после записи
    (тактов шлюза по PV meta:tick, либо секунд, если tick_pv нет). С установленным badger — обёртка в его класс
    не нужна: Badger принимает такие методы по утиной типизации плагина."""

    def __init__(self, variables: Dict[str, list], observables: Dict[str, str], tick_pv: Optional[str] = None,
                 settle_ticks: int = 3, settle_s: float = 0.5, timeout: float = 5.0):
        from caproto.threading.client import Context
        self.variables = {k: list(v) for k, v in variables.items()}
        self.observables = list(observables)
        self._obs_pv = dict(observables)
        self.tick_pv, self.settle_ticks, self.settle_s, self.timeout = tick_pv, int(settle_ticks), settle_s, timeout
        self._ctx = Context()
        names = list(self.variables) + list(self._obs_pv.values()) + ([tick_pv] if tick_pv else [])
        self._pv = dict(zip(names, self._ctx.get_pvs(*names, timeout=timeout)))
        for p in self._pv.values():
            p.wait_for_connection(timeout=timeout)

    def get_variables(self, names):
        return {n: float(np.ravel(self._pv[n].read(timeout=self.timeout).data)[0]) for n in names}

    def set_variables(self, inputs: Dict[str, float]):
        for n, v in inputs.items():
            lo, hi = self.variables[n]
            if not lo <= float(v) <= hi:
                raise ValueError(f"{n} = {v} вне диапазона [{lo}, {hi}]")
            self._pv[n].write([float(v)], wait=True, timeout=self.timeout)
        self._settle()

    def _settle(self):
        if self.tick_pv:
            t0 = int(np.ravel(self._pv[self.tick_pv].read(timeout=self.timeout).data)[0])
            dl = time.time() + self.timeout
            while time.time() < dl:
                if int(np.ravel(self._pv[self.tick_pv].read(timeout=self.timeout).data)[0]) >= t0 + self.settle_ticks:
                    return
                time.sleep(0.01)
            raise TimeoutError("CAEnvironment: шлюз не тикает")
        time.sleep(self.settle_s)

    def get_observables(self, names):
        out = {}
        for n in names:
            d = np.asarray(self._pv[self._obs_pv[n]].read(timeout=self.timeout).data, float)
            out[n] = float(d[0]) if d.size == 1 else d.tolist()
        return out

    def close(self):
        try:
            self._ctx.disconnect()
        except Exception:                                                  # noqa: BLE001
            pass
