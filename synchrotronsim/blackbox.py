# -*- coding: utf-8 -*-
"""Чёрный ящик (lt.Recorder) — история опыта по списку watch, потоком на диск (docs/SIMULATOR_ARCHITECTURE.md, п. 8).

    rec = lt.Recorder(["bpm", "averages", "field:SP05.QF1A.k1", "beam", "time"], path="workspace/runs/run_001")
    rec.attach(board)                           # нужды ящика → доска (что считать в сериях)
    for i in range(100):
        beam, board = sim.run(board, beam, turns=1000)
        rec.write(board)                        # забрать с доски выбранное (после каждой серии)
    rec.close()                                 # или with lt.Recorder(...) as rec: …
    run = lt.Recorder.read("workspace/runs/run_001")        # чтение: run.series("bpm.x"), run.channel("time.t")

ЧТО ПИШЕТСЯ (watch → каналы прогона; отсчёт — номер серии board.chunk, время t, оборот turn):
  "bpm"            bpm.x, bpm.y (м, в рамке датчика), bpm.sum (частиц за оборот) — векторы, подписи — адреса датчиков
  "averages"       averages.x, .y, .sx, .sy (м), .cxy (м²) — профили по строкам ядра (выход элемента j, плоскость);
                   адреса и s строк — в массиве прогона rows (run.load_artifact("rows"))
  "losses"         losses.alive (частиц на строке за оборот), losses.lost (потери серии по элементам) — профили,
                   losses.n_lost — число
  "beam"           beam.n_alive — число, beam.mean, beam.std — векторы (x, px, y, py, t, δ) пучка в конце серии
  "time"           time.turn, time.t (с)
  "field:<адрес>"  фактическое значение параметра на последнем обороте серии (board.value)
  "param:<адрес>"  уставка сейчас (board.setpoint — в момент после серии)
  "disturb:<адрес>" возмущения параметра на последнем обороте серии: disturb:<адрес>:<имя> (числа)
  "screen:<имя>"   тепловая карта экрана по пучку серии (board.screen_map; настройки — screen=dict(quantity, mesh,
                   point, beam)); ящик сам заказывает доске средние по строкам (averages)
  "spectrum:<имя>[@u,v]"  спектр в точке экрана (мм; по умолчанию центр карты) — канал kind=spectrum: x — энергия
                   (кэВ), значение — поток (ф/с/мрад²/0.1%BW). Карта для него не нужна (board.screen_spectrum — миллисекунды),
                   поэтому спектр пишется на каждую серию дёшево; разные точки — разные каналы (spectrum:SC1@5,-2).
                   У диполя спектр сплошной по траектории (статический), у ондулятора-класса — гармоники по зазору на
                   доске, у вставки DeviceType — по траектории её полюсов при field на доске. Для ондулятора/вставки
                   спектр идёт ПО ПУЧКУ СЕРИИ (ящик заказывает averages и beam: центр/угол/ковариация + σδ) — тот же
                   пучок, что и у карты; средних нет — модельный пучок undulator_sr.P
  "tbt:<адреса>"   tbt:<адреса>.x, .y — центры по оборотам серии (матрица оборот × строка)
КОГДА: every — каждый every-й вызов write (прореживание); on_change — канал пишется, только если значение
изменилось; trigger(board) → bool — на диск пишется, только пока триггер истинен, а в момент срабатывания — и
предыстория из памяти (keep последних отсчётов: «чёрный ящик» перед событием); keep — кольцевой буфер последних N
отсчётов каждого канала в памяти (rec.buffer(имя)); без path ящик живёт только в памяти (keep=None — растёт).
ДИСК — папка прогона synchrotronsim.run.Run в потоковом режиме (stream): каждый канал — части
channels/<имя>/part_NNNNNN.npz по chunk отсчётов (и не реже раза в flush_s секунд), паспорт manifest.json
переписывается атомарно после каждой части. Прерывание: исключение / Ctrl+C / выход без close — остаток буфера
сбрасывается (atexit; статус stopped при необработанном исключении, иначе done); жёсткое убийство процесса теряет
не больше последней несброшенной части, записанное читается. Паспорт (manifest config): установка (имя, отпечаток,
неточности, старт), модель, пучок, бэкенд, зёрна, период оборота; версия кода — provenance прогона (git,
сборка ядра). Несколько ящиков — независимо (каждый — своя папка)."""
from __future__ import annotations

import atexit
import math
import os
import sys
import time
import weakref
from collections import deque
from typing import Callable, Dict, Iterable, List, Optional

import numpy as np

FORMAT = "synchrotronsim.blackbox/1"
WATCH = ("bpm", "averages", "losses", "beam", "time")
PREFIX = ("field:", "param:", "disturb:", "screen:", "spectrum:", "tbt:")
_NEED = {"bpm": "bpm", "averages": "averages", "losses": "losses", "beam": "beam"}
_COORD_LABELS = ["x", "px", "y", "py", "t", "δ"]
_LIVE: "weakref.WeakSet" = weakref.WeakSet()


def _plain(value):
    """Значение канала → float-массив: карта — heatmap, спектр — поток (y), гистограмма — counts."""
    if isinstance(value, dict):
        value = value.get("heatmap", value.get("y", value.get("counts")))
    return np.asarray(value, float)


def _spectrum_arg(arg: str):
    """Аргумент канала спектра «экран[@u,v]» → (экран, (u, v) мм); точка по умолчанию — центр карты (0, 0)."""
    name, _, pt = str(arg).partition("@")
    name = name.strip()
    if not name:
        raise ValueError("Recorder: канал spectrum: — нужно имя экрана: spectrum:<экран>[@u,v]")
    if not pt.strip():
        return name, (0.0, 0.0)
    u, _, v = pt.partition(",")
    try:
        return name, (float(u), float(v))
    except ValueError:
        raise ValueError(f"Recorder: spectrum:{arg} — точка задаётся «u,v» в мм, "
                         f"например spectrum:{name}@0,0") from None


def _check_watch(watch) -> List[str]:
    if isinstance(watch, str):
        watch = [watch]
    out = []
    for w in watch:
        w = str(w).strip()
        if not (w in WATCH or any(w.startswith(p) and len(w) > len(p) for p in PREFIX)):
            raise ValueError(f"Recorder: watch {w!r} — допустимы {', '.join(WATCH)}, "
                             f"{', '.join(p + '<…>' for p in PREFIX)}")
        if w.startswith("spectrum:"):
            _spectrum_arg(w[len("spectrum:"):])                 # точка — сразу: кривой аргумент виден до серии
        if w not in out:
            out.append(w)
    return out


class Recorder:
    """Чёрный ящик — см. шапку модуля. Recorder(watch, path=None, every=1, keep=None, on_change=False, trigger=None,
    chunk=64, flush_s=10.0, screen=None, overwrite=False, note="")."""

    def __init__(self, watch: Iterable[str], path: Optional[str] = None, every: int = 1, keep: Optional[int] = None,
                 on_change: bool = False, trigger: Optional[Callable] = None, *, chunk: int = 64,
                 flush_s: float = 10.0, screen: Optional[dict] = None, overwrite: bool = False, note: str = ""):
        self.watch = _check_watch(watch)
        if isinstance(every, bool) or int(every) != every or int(every) < 1:
            raise ValueError(f"Recorder: every — целое ≥ 1, а не {every!r}")
        if keep is not None and (isinstance(keep, bool) or int(keep) != keep or int(keep) < 1):
            raise ValueError(f"Recorder: keep — целое ≥ 1 или None, а не {keep!r}")
        if trigger is not None and not callable(trigger):
            raise TypeError("Recorder: trigger — функция trigger(board) → bool")
        if int(chunk) < 1 or not float(flush_s) > 0:
            raise ValueError("Recorder: chunk ≥ 1, flush_s > 0")
        self.path = None if path is None else os.path.abspath(os.fspath(path))
        self.every, self.keep = int(every), (None if keep is None else int(keep))
        self.on_change, self.trigger = bool(on_change), trigger
        self.chunk, self.flush_s = int(chunk), float(flush_s)
        self.screen = dict(screen or {})
        self.note = str(note)
        self._token = f"recorder:{id(self)}"
        self._calls = 0
        self._run = None
        self._mem: Dict[str, deque] = {}                   # канал → deque([шаг, t, оборот, значение, записан?])
        self._meta: Dict[str, dict] = {}                   # канал → тип, единицы, подписи
        self._prev: Dict[str, np.ndarray] = {}             # канал → прошлое значение (on_change)
        self._ctx_seen = None
        self._last_flush = time.monotonic()
        self._closed = False
        if self.path is not None and os.path.isdir(self.path) and os.listdir(self.path):
            if not overwrite:
                raise FileExistsError(f"Recorder: папка {self.path} не пуста (прежний прогон?) — другая папка или "
                                      f"overwrite=True")
            if not os.path.exists(os.path.join(self.path, "manifest.json")):
                raise FileExistsError(f"Recorder: {self.path} — не папка прогона (нет manifest.json): не удаляю")
            import shutil
            shutil.rmtree(self.path)
        _LIVE.add(self)

    def __repr__(self):
        where = self.path or "память"
        return f"Recorder({', '.join(self.watch)}; {where}; записей {self._calls})"

    # ---- доска
    def needs(self) -> set:
        """Что доска должна считать в сериях для этого ящика."""
        out = {_NEED[w] for w in self.watch if w in _NEED}
        out |= {w for w in self.watch if w.startswith("tbt:")}
        if any(w.startswith(("screen:", "spectrum:")) for w in self.watch):
            out.add("averages")                          # карта и спектр — по пучку серии (центр, угол, ковариация)
        if any(w.startswith("spectrum:") for w in self.watch):
            out.add("beam")                              # спектру нужен σδ пучка серии (beam_end.std)
        return out

    def attach(self, board) -> "Recorder":
        """Сообщить доске свои нужды (до серии)."""
        board._attach(self._token, self.needs())
        scr = board.facility.screens
        names = [s.name for s in scr] if scr is not None else []
        for w in self.watch:                              # адреса параметров и экраны — проверить сразу
            head, _, arg = w.partition(":")
            if head in ("field", "param", "disturb"):
                board.param(arg)
            elif head == "screen" and arg not in names:
                raise ValueError(f"Recorder: экрана {arg!r} у установки нет")
            elif head == "spectrum" and _spectrum_arg(arg)[0] not in names:
                raise ValueError(f"Recorder: экрана {_spectrum_arg(arg)[0]!r} у установки нет")
        return self

    # ---- запись
    def write(self, board) -> int:
        """Забрать с доски выбранное (после серии). Возврат — сколько отсчётов каналов принято."""
        if self._closed:
            raise RuntimeError("Recorder закрыт")
        self._calls += 1
        if (self._calls - 1) % self.every:
            return 0
        fire = True if self.trigger is None else bool(self.trigger(board))
        step, t, turn = int(board.chunk), float(board.t), int(board.turn)
        items = []
        for name, value, meta in self._sample(board):
            if self.on_change:
                cur = _plain(value)
                old = self._prev.get(name)
                if old is not None and old.shape == cur.shape and np.array_equal(old, cur, equal_nan=True):
                    continue
                self._prev[name] = np.array(cur, copy=True)
            self._meta.setdefault(name, meta)
            item = [step, t, turn, value, False]
            if self.keep is not None or self.path is None:
                dq = self._mem.get(name)
                if dq is None:
                    dq = self._mem[name] = deque(maxlen=self.keep)
                dq.append(item)
            items.append((name, item))
        if self.path is not None and fire:
            if self.trigger is not None and self.keep is not None:
                self._dump_history(board)                   # предыстория (keep последних, с текущим) — все каналы
            for name, item in items:
                if not item[4]:
                    self._put(board, name, item)
        n = len(items)
        if self.path is not None and self._run is not None and time.monotonic() - self._last_flush > self.flush_s:
            self.flush()
        return n

    def _dump_history(self, board):
        for name, dq in self._mem.items():
            for it in dq:
                if not it[4]:
                    self._put(board, name, it)

    def _put(self, board, name, item):
        run = self._open(board)
        meta = self._meta[name]
        step, t, turn, value, _ = item                     # карта — dict(heatmap, extent): границы — у отсчёта
        run.put(name, value, step=step, t=t, turn=turn, kind=meta["kind"], unit=meta.get("unit", ""),
                labels=meta.get("labels"), axes=meta.get("axes"))
        item[4] = True

    def _sample(self, board):
        """[(канал, значение, {kind, unit, labels, axes})] — выбранное с доски."""
        out = []
        done = board.chunk > 0
        for w in self.watch:
            head, _, arg = w.partition(":")
            if w == "time":
                out += [("time.turn", float(board.turn), {"kind": "scalar", "unit": ""}),
                        ("time.t", float(board.t), {"kind": "scalar", "unit": "с"})]
            elif w in ("bpm", "averages", "losses", "beam"):
                r = board.last.get("beam_end" if w == "beam" else w)
                if r is None:
                    if done:
                        raise ValueError(f"Recorder: на доске нет результата {w!r} — recorder.attach(board) до серии "
                                         f"(или board.compute({w!r}))")
                    continue
                if w == "bpm":
                    lab = list(r["address"])
                    out += [("bpm.x", r["x"], {"kind": "vector", "unit": "м", "labels": lab}),
                            ("bpm.y", r["y"], {"kind": "vector", "unit": "м", "labels": lab}),
                            ("bpm.sum", r["sum"], {"kind": "vector", "unit": "частиц", "labels": lab})]
                elif w == "averages":
                    self._rows(board, r)
                    for k, u in (("x", "м"), ("y", "м"), ("sx", "м"), ("sy", "м"), ("cxy", "м²")):
                        out.append((f"averages.{k}", r[k], {"kind": "profile", "unit": u}))
                elif w == "losses":
                    self._rows(board, r)
                    out += [("losses.alive", r["alive"], {"kind": "profile", "unit": "частиц"}),
                            ("losses.lost", r["lost"].astype(float), {"kind": "profile", "unit": "частиц"}),
                            ("losses.n_lost", float(r["n_lost"]), {"kind": "scalar", "unit": "частиц"})]
                else:
                    out += [("beam.n_alive", float(r["n_alive"]), {"kind": "scalar", "unit": "частиц"}),
                            ("beam.mean", r["mean"], {"kind": "vector", "unit": "", "labels": _COORD_LABELS}),
                            ("beam.std", r["std"], {"kind": "vector", "unit": "", "labels": _COORD_LABELS})]
            elif head == "field":
                out.append((w, float(board.value(arg)), {"kind": "scalar", "unit": board.param(arg).unit}))
            elif head == "param":
                v = board.setpoint(arg)
                out.append((w, float("nan") if v is None else float(v), {"kind": "scalar",
                                                                          "unit": board.param(arg).unit}))
            elif head == "disturb":
                u = board.param(arg).unit
                a = board.param(arg).addr
                for nm, v in ((board.last.get("disturb") or {}).get(a) or {}).items():
                    out.append((f"{w}:{nm}", float(v), {"kind": "scalar", "unit": u}))
            elif head == "screen":
                fr = board.screen_map(arg, **self.screen)
                val = {"heatmap": np.asarray(fr["heatmap"], float), "extent": list(fr.get("extent") or [])[:4]}
                unit = "Вт/мм²" if str(self.screen.get("quantity", "power")) == "power" else "ф/с/мм²"
                out.append((w, val, {"kind": "map", "unit": unit, "axes": {"x": "u, мм", "y": "v, мм"}}))
            elif head == "spectrum":
                scr_name, at = _spectrum_arg(arg)
                sp = board.screen_spectrum(scr_name, at, beam=True)
                out.append((w, {"x": sp["E_keV"], "y": sp["flux"]},
                            {"kind": "spectrum", "unit": "ф/с/мрад²/0.1%BW",
                             "axes": {"x": "E, кэВ", "y": "ф/с/мрад²/0.1%BW", "point_mm": [at[0], at[1]]}}))
            elif head == "tbt":
                r = board.last.get("tbt")
                if r is None:
                    if done:
                        raise ValueError("Recorder: на доске нет TbT — recorder.attach(board) до серии")
                    continue
                want = [a.strip() for a in arg.split(",")]
                idx = [r["address"].index(a) for a in want]
                out += [(f"{w}.x", r["x"][:, idx], {"kind": "matrix", "unit": "м", "labels": want}),
                        (f"{w}.y", r["y"][:, idx], {"kind": "matrix", "unit": "м", "labels": want})]
        return out

    def _rows(self, board, r):
        """Адреса и s строк — один раз массивом прогона rows."""
        if self.path is None or getattr(self, "_rows_done", False):
            return
        run = self._open(board)
        run.artifact("rows", {"address": np.array(r["address"], dtype=str), "s": np.asarray(r["s"], float)},
                     meta="строки накопления ядра: выход элемента j (адрес) и плоскость старта (plane); s, м")
        self._rows_done = True

    def _open(self, board):
        """Прогон на диске — при первой записи (паспорт — по доске: установка, модель, пучок последней серии)."""
        if self._run is None:
            from .run import Run
            cfg = self._passport(board)
            seed = (board.context.get("model") or {}).get("seed")
            self._run = Run.create("blackbox", config=cfg, seed=seed, path=self.path, stream=True,
                                   source=str(board.facility.name), note=self.note)
            self._run.CHUNK = self.chunk
            self._ctx_seen = board.context.get("model"), board.context.get("beam")
        else:
            ctx = (board.context.get("model"), board.context.get("beam"))
            if board.context and ctx != self._ctx_seen and ctx[0] is not None:
                self._run.event("context", step=int(board.chunk), t=float(board.t), model=ctx[0], beam=ctx[1])
                self._ctx_seen = ctx
        return self._run

    def _passport(self, board) -> dict:
        from .simulator import facility_fingerprint
        fac = board.facility
        lat = fac.build()
        ctx = board.context or {}
        mdl = ctx.get("model") or {}
        beam = ctx.get("beam") or {}
        trig = None if self.trigger is None else getattr(self.trigger, "__name__", repr(self.trigger))
        return {"format": FORMAT, "watch": list(self.watch), "every": self.every, "keep": self.keep,
                "on_change": self.on_change, "trigger": trig, "screen": self.screen,
                "facility": {"name": fac.name, "fingerprint": facility_fingerprint(fac),
                             "elements": len(lat.elements), "circumference_m": float(lat.length),
                             "energy_mev": float(lat.energy_mev),
                             "start": fac.start.to_dict() if fac.start is not None else None,
                             "errors": fac.errors.to_dict() if fac.errors is not None else None},
                "model": ctx.get("model"), "beam": ctx.get("beam"), "backend": ctx.get("backend"),
                "seeds": {"errors": fac.errors.seed if fac.errors is not None else None, "model": mdl.get("seed"),
                          "beam": beam.get("seed") if isinstance(beam, dict) else None},
                "T0_s": float(board.T0), "start_turn": int(board.turn)}

    # ---- чтение
    @staticmethod
    def read(path: str):
        """Записанный прогон на чтение (synchrotronsim.run.Run): .channels(), .channel(имя) → {step, t, turn,
        value}, .series(имя) → (step, t, value), .load_artifact("rows"), .manifest (паспорт)."""
        from .run import Run
        return Run.open(os.path.abspath(os.fspath(path)))

    def channels(self) -> List[str]:
        """Имена каналов, которые уже писались."""
        names = set(self._meta)
        if self._run is not None:
            names |= set(self._run.channels())
        return sorted(names)

    def series(self, name: str) -> dict:
        """Ряд канала {step, t, turn, value}: с диска (path; несброшенное — тоже) или из памяти (без path)."""
        if self.path is not None:
            if self._run is None:
                raise KeyError(f"нет канала {name} (ящик ещё ничего не записал на диск)")
            return self._run.channel(name)
        return self.buffer(name)

    def buffer(self, name: str) -> dict:
        """Отсчёты канала в памяти (кольцевой буфер keep; без path — все): {step, t, turn, value}."""
        dq = self._mem.get(name)
        if dq is None:
            raise KeyError(f"нет канала {name} в памяти (keep=None и path задан — память не держится)")
        items = list(dq)
        val = [it[3] for it in items]
        try:
            v = np.asarray([_plain(x) for x in val])
        except ValueError:
            v = np.array([_plain(x) for x in val], dtype=object)
        return {"step": np.array([it[0] for it in items], np.int64), "t": np.array([it[1] for it in items]),
                "turn": np.array([it[2] for it in items], np.int64), "value": v}

    # ---- служебное
    def flush(self) -> None:
        """Сбросить буферы на диск сейчас (прогон остаётся in_progress)."""
        if self._run is not None and self._run.writable:
            self._run.flush()
        self._last_flush = time.monotonic()

    def close(self, status: str = "done"):
        """Завершить запись (остаток буфера — на диск, статус прогона). Возврат прогона (на чтение) или None."""
        if self._closed:
            return self._run
        self._closed = True
        _LIVE.discard(self)
        if self._run is not None and self._run.writable:
            self._run.finish(status)
        return self._run

    def __enter__(self):
        return self

    def __exit__(self, et, ev, tb):
        self.close("stopped" if et is not None else "done")
        return False


@atexit.register
def _close_all():
    """Выход интерпретатора без close (в т. ч. по необработанному исключению / Ctrl+C) — остаток на диск."""
    failed = getattr(sys, "last_exc", None) is not None or getattr(sys, "last_type", None) is not None
    for r in list(_LIVE):
        try:
            r.close("stopped" if failed else "done")
        except Exception:
            pass
