# -*- coding: utf-8 -*-
"""Самописец: один объект, который следит за величинами опыта и пишет их в запись (папка, один файл HDF5, память,
хранилище) — в пакетном прогоне `Simulation`, в живом сеансе и в обычном цикле скрипта.

    from synchrotronsim.recorder import Recorder
    rec = Recorder("results/jaws")                        # папка; "x.h5" — один файл; None — память
    rec.watch("obs.ebpm.x:rms", every="window")           # скаляр по адресу (окно усреднения прогона)
    rec.watch("orbit.x", kind="vector", every=10)         # вектор (адрес модуля отклика: орбита на BPM)
    rec.watch("screen.SCR_U1", every="window", video=True)   # тепловая карта экрана + спектр, видео в конце
    rec.watch(lambda c: c.states, name="beam", kind="particles", at="end")   # своя функция от контекста
    rec.watch("undulator.und_01.gap", on_change=True)     # только при изменении
    run = Simulation(exp, recorder=rec).run()             # пакетный прогон — запись в тот же прогон
    # или в своём цикле:
    for k in range(1000):
        Z = ring.track(Z, 1)
        rec.sample(ring=ring, states=Z, turn=k)
    rec.close()                                           # → запись на чтение: .series/.channel/.events/.video

Канал = источник (адрес единого пространства или функция ctx → значение) + тип (scalar | vector | profile | map |
spectrum | particles | histogram | matrix; auto — по значению) + когда писать:
    every     N — каждый N-й вызов sample; "window" — на границе окна усреднения прогона (Simulation)
    period    секунды модельного времени между отсчётами
    at        "each" (по умолчанию) | "start" | "end" | набор из них
    when      условие ctx → bool;   on_change — только если значение изменилось
    window    среднее по N отсчётам (пишется среднее, шаг и время — последнего)
    keep      кольцевой буфер: держать последние N отсчётов (бесконечный режим)
Контекст `Context`: ring (кольцо ядра), states (частицы), state/plant/sch/machine (прогон), step, t, turn, extra.
Адрес вычисляется: в прогоне — по доске (synchrotronsim.addresses), screen.<id> — кадром экрана
(control.screens); без прогона — по кольцу: наблюдаемые модуля отклика (optics.*, orbit.*, rad.*, coupling.*,
rdt.*, obs.ebpm.*) и живые ручки (element.*, rf.*, undulator.*). Суффикс «:rms|mean|max|min|<индекс>» сворачивает.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, Iterable, List, Optional, Union

import numpy as np

from . import recording as RC


@dataclass
class Context:
    """Контекст отсчёта: что видит источник канала."""
    ring: Any = None
    states: Any = None
    state: Any = None
    plant: Any = None
    sch: Any = None
    machine: Any = None
    step: int = 0
    t: float = float("nan")
    turn: int = -1
    window: Optional[int] = None          # номер окна усреднения (Simulation), None — не граница окна
    final: bool = False
    extra: Dict[str, Any] = field(default_factory=dict)


@dataclass
class Channel:
    name: str
    source: Union[str, Callable]
    kind: str = "auto"
    every: Union[int, str] = 1
    period: Optional[float] = None
    at: Any = "each"
    when: Optional[Callable] = None
    on_change: bool = False
    window: int = 1
    keep: Optional[int] = None
    unit: str = ""
    labels: Optional[list] = None
    axes: Optional[dict] = None
    video: bool = False
    params: Any = None                    # параметры источника (экран: {"res": 61, "quantity": "flux"})
    spectrum: bool = True                 # экран: писать и спектр в точке (канал <имя>.spectrum)
    # состояние
    n_calls: int = 0
    last_t: float = float("nan")
    last_value: Any = None
    acc: List[Any] = field(default_factory=list)
    _knob: Any = None
    _kind: str = ""

    def __post_init__(self):
        at = {self.at} if isinstance(self.at, str) else set(self.at)
        bad = at - {"each", "start", "end"}
        if bad:
            raise ValueError(f"канал {self.name}: at — each | start | end, не {sorted(bad)}")
        self.at = at
        if self.kind != "auto" and self.kind not in RC.KINDS:
            raise ValueError(f"канал {self.name}: тип {self.kind!r}; допустимы {RC.KINDS}")
        if not (self.every == "window" or (isinstance(self.every, int) and self.every >= 1)):
            raise ValueError(f"канал {self.name}: every — целое ≥ 1 или 'window'")
        if int(self.window) < 1:
            raise ValueError(f"канал {self.name}: window ≥ 1")


# ---------------------------------------------------------------------------------------------- адреса
_RING_OBS = ("optics", "orbit", "rad", "coupling", "rdt", "beam", "obs")
_RING_KNOBS = ("element", "rf", "undulator", "design")


def _screen_frame(ch: Channel, ctx: Context):
    from control.screens import compute_screen
    sid = ch.source.split(".", 1)[1]
    cfg = dict(ch.params or {})
    m = ctx.machine
    lat = int(getattr(m, "lattice_id", 0) or getattr(ctx.plant, "lattice", 26) or 26)
    fr = compute_screen(sid, cfg, ctx.state, m, lat)
    if not isinstance(fr, dict) or fr.get("error") or fr.get("heatmap") is None:
        raise RuntimeError(f"экран {sid}: {fr.get('error') if isinstance(fr, dict) else 'нет кадра'}")
    return fr


def resolve(ch: Channel, ctx: Context):
    """Значение источника канала в контексте (см. шапку)."""
    if callable(ch.source):
        return ch.source(ctx)
    from . import addresses as AD
    addr = ch.source
    area = addr.split(".", 1)[0]
    if area == "screen":
        return _screen_frame(ch, ctx)
    if ctx.state is not None:
        from control.state import StateView
        meta = {"model_time": float(ctx.t) if ctx.t == ctx.t else 0.0, "turn": float(max(ctx.turn, 0)),
                "cycle": float(ctx.step)}
        v = AD.resolve(StateView(ctx.state), addr, loops=getattr(ctx.sch, "loops", None), meta=meta)
        if v is not None:
            return v
    ring = ctx.ring if ctx.ring is not None else getattr(ctx.plant, "ring", None)
    if ring is None:
        raise ValueError(f"{addr}: нет ни доски прогона, ни кольца в контексте")
    body, red = AD.split_reducer(addr)
    if body in ("act.rf.freq", "act.rf.phase"):           # rf.freq / rf.phase — псевдонимы act.rf.* (addresses.
        area, body = "rf", body[4:]                       # canonical); без доски — живая ручка кольца, как rf.volt
    if area in _RING_KNOBS:
        if ch._knob is None:
            ch._knob = ring.knob(body)
        v = np.asarray(ch._knob.get(), float)
        v = v[0] if v.size == 1 else v
    elif area in _RING_OBS:
        from .match import values
        v = values(ring, [body])[body]
        v = float(v[0]) if np.size(v) == 1 else np.asarray(v, float)
    else:
        raise ValueError(f"{addr}: область {area} — только в прогоне (доска)")
    return AD._reduce(v, red) if red else v


def _canon(addr: str) -> str:
    """Адрес единого пространства (каноническая форма) или наблюдаемая/ручка модуля отклика (как есть)."""
    from . import addresses as AD
    if AD.is_address(addr):
        return AD.canonical(addr)
    area = str(addr).split(".", 1)[0]
    if area in _RING_OBS + _RING_KNOBS:
        return str(addr)
    raise ValueError(f"{addr!r} — не адрес (области: {sorted(set(AD.AREAS) | set(_RING_OBS + _RING_KNOBS))})")


# ---------------------------------------------------------------------------------------------- самописец
class Recorder:
    """См. шапку модуля. target — путь (папка или .h5) или None (память); run — готовая запись (Run/H5Run/
    MemoryRun); без того и другого запись создаётся при первом отсчёте в памяти, а Simulation подставляет свой
    прогон (bind)."""

    def __init__(self, target: Optional[str] = None, *, run=None, kind: str = "recording", config: Any = None,
                 machine=None, seed=None, note: str = "", source: str = "", video_fps: float = 4.0,
                 errors: str = "event"):
        if errors not in ("event", "raise"):
            raise ValueError("errors — event (ошибка источника — событие) | raise")
        self.channels: Dict[str, Channel] = {}
        self.sink = run
        self.owns = False
        self._spec = dict(target=target, kind=kind, config=config, machine=machine, seed=seed, note=note,
                          source=source)
        self.video_fps = float(video_fps)
        self.errors = errors
        self._started = False
        self.n_samples = 0
        if run is None and target is not None:
            self._open()

    # ---- запись ----
    def _open(self):
        sp = dict(self._spec)
        self.sink = RC.create(sp.pop("target"), **sp)
        self.owns = True

    def bind(self, run) -> "Recorder":
        """Писать в готовую запись (Simulation: прогон опыта), если своей ещё нет."""
        if self.sink is None:
            self.sink, self.owns = run, False
        return self

    @property
    def run(self):
        if self.sink is None:
            self._open()
        return self.sink

    # ---- каналы ----
    def watch(self, source, name: Optional[str] = None, kind: str = "auto", **opts) -> "Recorder":
        """Добавить канал (см. шапку). Имя по умолчанию — адрес (каноническая форма) или имя функции."""
        if name is None:
            if callable(source):
                name = getattr(source, "__name__", "") or "value"
                if name == "<lambda>":
                    raise ValueError("для функции-источника задайте name=")
            else:
                name = _canon(source)
        if not callable(source):
            source = _canon(source)
            if source.startswith("screen.") and kind == "auto":
                kind = "map"
        if name in self.channels:
            raise ValueError(f"канал {name} уже есть")
        self.channels[name] = Channel(name=name, source=source, kind=kind, **opts)
        return self

    def _due(self, ch: Channel, ctx: Context) -> bool:
        if ctx.final:
            return "end" in ch.at
        first = not self._started
        if "start" in ch.at and first:
            return True
        if "each" not in ch.at:
            return False
        if ch.every == "window":
            if ctx.window is None:
                return False
        ch.n_calls += 1
        n = ch.n_calls
        if isinstance(ch.every, int) and ch.every > 1 and (n - 1) % ch.every != 0:
            return False
        if ch.period is not None and ch.last_t == ch.last_t and ctx.t == ctx.t and ctx.t - ch.last_t < ch.period:
            return False
        if ch.when is not None and not ch.when(ctx):
            return False
        return True

    def sample(self, ctx: Optional[Context] = None, **kw) -> int:
        """Отсчёт всех каналов, которым пора (см. шапку). ctx или его поля ключами (ring=…, states=…, turn=…).
        Возврат — сколько значений записано."""
        if ctx is None:
            extra = {k: kw.pop(k) for k in list(kw) if k not in Context.__dataclass_fields__}
            ctx = Context(**kw)
            ctx.extra.update(extra)
        n = 0
        for ch in self.channels.values():
            if not self._due(ch, ctx):
                continue
            try:
                v = resolve(ch, ctx)
            except Exception as e:                                # noqa: BLE001 — источник опционален
                if self.errors == "raise":
                    raise
                self.run.event("channel_error", step=ctx.step, t=_t(ctx), channel=ch.name,
                               error=f"{type(e).__name__}: {e}")
                continue
            if v is None:
                continue
            n += self._write(ch, v, ctx)
        self._started = True
        self.n_samples += 1
        return n

    def _write(self, ch: Channel, v, ctx: Context) -> int:
        frame = v if isinstance(v, dict) and ch.kind == "map" and "heatmap" in v else None
        if ch.window > 1:
            ch.acc.append(np.asarray(v if frame is None else frame["heatmap"], float))
            if len(ch.acc) < ch.window:
                return 0
            v = np.mean(ch.acc, axis=0)
            ch.acc = []
            if frame is not None:
                frame = dict(frame, heatmap=v)
                v = frame
        if ch.on_change and ch.last_value is not None:
            cur = np.asarray(v if frame is None else frame["heatmap"], float)
            if cur.shape == np.shape(ch.last_value) and np.array_equal(cur, ch.last_value, equal_nan=True):
                return 0
        step = ctx.window if (ch.every == "window" and ctx.window is not None) else ctx.step
        run = self.run
        if not ch._kind:
            ch._kind = (run.channels().get(ch.name) or {}).get("kind") or \
                (ch.kind if ch.kind != "auto" else RC.infer_kind(v))
        kind = ch._kind
        extra = {}
        if frame is not None:
            extra["extent"] = frame.get("extent")
        run.put(ch.name, v if frame is None else frame["heatmap"], step=int(step), t=_t(ctx),
                turn=None if ctx.turn is None or ctx.turn < 0 else int(ctx.turn), kind=kind, unit=ch.unit,
                labels=ch.labels, axes=ch.axes, keep=ch.keep, **{k: x for k, x in extra.items() if x is not None})
        wrote = 1
        if frame is not None and ch.spectrum and isinstance(frame.get("spectrum"), dict):
            sp = frame["spectrum"]
            run.put(ch.name + ".spectrum", (sp["E_keV"], sp["flux"]), step=int(step), t=_t(ctx),
                    turn=None if ctx.turn is None or ctx.turn < 0 else int(ctx.turn), kind="spectrum",
                    unit="ф/с/0.1%BW", axes={"x": "E, кэВ"}, keep=ch.keep)
            wrote += 1
        ch.last_value = np.array(v if frame is None else frame["heatmap"], float, copy=True)
        ch.last_t = float(ctx.t) if ctx.t == ctx.t else ch.last_t
        return wrote

    # ---- прямые записи ----
    def put(self, name: str, value, step: int = 0, t: Optional[float] = None, turn: Optional[int] = None,
            kind: str = "auto", **kw) -> None:
        self.run.put(name, value, step=step, t=t, turn=turn, kind=kind, **kw)

    def event(self, name: str, step: Optional[int] = None, t: Optional[float] = None, **fields) -> None:
        self.run.event(name, step=step, t=t, **fields)

    def attach(self, filename: str, data: bytes, meta: str = "") -> str:
        return self.run.attach(filename, data, meta)

    def flush(self) -> None:
        if self.sink is not None:
            self.sink.flush()

    def close(self, status: str = "done", final: Optional[Context] = None, **final_kw):
        """Финальный отсчёт (каналы at="end"; контекст — final или ключами), видео каналов video=True, завершение
        своей записи (чужую — только сброс на носитель). Возврат записи. Запись уже завершена (её закрыл
        Simulation или прежний close) — ничего не делает."""
        if self.sink is not None and not getattr(self.sink, "writable", True):
            return self.sink
        if final is not None or final_kw:
            ctx = final or Context(**final_kw)
            ctx.final = True
            self.sample(ctx)
        run = self.run
        for ch in self.channels.values():
            if ch.video and (run.channels().get(ch.name) or {}).get("kind") == "map":
                try:
                    self._video(run, ch.name)
                except Exception as e:                           # noqa: BLE001 — видео опционально
                    run.event("video_error", channel=ch.name, error=f"{type(e).__name__}: {e}")
        if self.owns:
            if run.writable:
                run.finish(status)
        else:
            run.flush()
        return run

    def _video(self, run, name):
        import os
        import tempfile
        from .viz import mp4_available
        ext = ".mp4" if mp4_available() else ".gif"
        fd, tmp = tempfile.mkstemp(suffix=ext)
        os.close(fd)
        try:
            run.video(name, tmp, fps=self.video_fps)
            with open(tmp, "rb") as f:
                run.attach(RC.safe_name(name) + ext, f.read(), meta=f"видео канала {name}")
        finally:
            try:
                os.remove(tmp)
            except OSError:
                pass

    def __enter__(self):
        return self

    def __exit__(self, et, ev, tb):
        self.close("failed" if et is not None else "done")
        return False


def _t(ctx: Context):
    return None if ctx.t is None or (isinstance(ctx.t, float) and math.isnan(ctx.t)) else float(ctx.t)


def from_watches(watches: Iterable, recorder: Optional[Recorder] = None) -> Recorder:
    """Подписка опыта (synchrotronsim.run.Watch) → каналы самописца: per_window → every="window" (+ прореживание
    every окон), per_step → every шагов, final → at="end"."""
    rec = recorder or Recorder()
    for w in watches:
        opts = {}
        if w.cadence == "per_window":
            opts["every"] = "window"
            if w.every > 1:
                opts["when"] = _every_n_windows(w.every)
        elif w.cadence == "per_step":
            opts["every"] = int(w.every)
        else:
            opts["at"] = "end"
        defaults = {"kind": "", "period": None, "on_change": False, "keep": None, "video": False, "window": 1}
        for k, d in defaults.items():
            v = getattr(w, k, d)
            if v is not None and v != d:
                opts[k] = v
        params = getattr(w, "params", "")
        if params and str(w.addr).startswith("screen."):
            opts["params"] = _parse_params(params)
        rec.watch(w.addr, **opts)
    return rec


def _every_n_windows(n):
    def when(ctx, n=int(n)):
        return ctx.window is not None and ctx.window % n == 0
    return when


def _parse_params(s):
    out = {}
    for tok in str(s).replace(",", ";").split(";"):
        k, _, v = tok.partition("=")
        if k.strip():
            v = v.strip()
            try:
                out[k.strip()] = int(v)
            except ValueError:
                try:
                    out[k.strip()] = float(v)
                except ValueError:
                    out[k.strip()] = v
    return out
