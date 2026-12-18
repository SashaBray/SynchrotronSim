# -*- coding: utf-8 -*-
"""Прогон (`Run`) — результат с паспортом происхождения, и подписка на запись (`Watch`).
Слой 4 модели данных (docs/LIBRARY_ARCHITECTURE.md, разделы 3.6–3.7; шаг 4).

Папка прогона — `workspace/runs/<run_id>/` (по умолчанию) или ЛЮБАЯ папка (`Run.create(…, path=…)`):
    manifest.json   паспорт: вид прогона, ПОЛНАЯ копия конфигурации, отпечаток машины, seed, git sha (+ признак
                    незакоммиченных правок), сборка движка (версия компилятора, хэши модуля и сервера), версии
                    Python/numpy, время начала/конца, статус (in_progress | done | stopped | failed), состав рядов
                    (signals) и каналов (channels: тип, единицы, подписи, оси, число отсчётов)
    signals.npz     лёгкие каналы (scalar, vector): для ряда i — s<i>_step, s<i>_t, s<i>_turn, s<i>_value; `names`
    channels/<имя>/part_NNNNNN.npz   тяжёлые каналы (profile, map, spectrum, particles, histogram, matrix) частями —
                    дозапись по ходу опыта, падение процесса не теряет записанного (synchrotronsim.recording)
    events.jsonl    события (журнал: потери, команды программы, переключения контуров) — строка JSON на событие
    tables/signals.csv  скалярные ряды для человека (десятичная ЗАПЯТАЯ, «;» — открывается в Excel)
    artifacts/      массивы (.npz) и файлы (картинки, HTML, видео)
    log.txt         журнал прогона
Индекс прогонов — `workspace/tables/runs.csv` (машинная таблица: десятичная точка) — только у прогонов в рабочей
папке проекта; запись в произвольную папку индекс не трогает. Та же запись одним файлом — H5Run (.h5), в памяти —
MemoryRun, перенос — synchrotronsim.recording.export.

    run = Run.create("fb_mode4", config=cfg_dict, machine=m, seed=1, source="fb_exp_id=1")
    run.record("obs.ebpm.x:rms", step, value, t=model_time)
    run.artifact("screen", {"I": arr}, meta="…")
    run.finish("done")
    Run.open(run.run_id).series("obs.ebpm.x:rms")  →  (step, t, value)

`Watch` — что записывать: адрес (единое адресное пространство, `synchrotronsim.addresses`), каденс и хранение.
Один и тот же объект создают блокнот (`exp.record.watch(...)`) и галочка «записывать» в клиенте (шаг 5).
"""
from __future__ import annotations

import csv
import datetime as _dt
import hashlib
import json
import os
import platform
import secrets
import subprocess
import sys
from dataclasses import asdict, dataclass, is_dataclass
from typing import Any, Dict, List, Optional

import numpy as np

from . import addresses as AD

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INDEX_COLS = ["run_id", "kind", "source", "status", "started", "finished", "path", "note"]
STATUSES = ("in_progress", "done", "stopped", "failed")
CADENCES = ("per_step", "per_window", "final")


# ---------------------------------------------------------------------------------------------- Watch
@dataclass(frozen=True)
class Watch:
    """Подписка на запись одной величины.

    addr    — адрес (каноническая форма; псевдонимы приводятся) или имя рекордера (`recorder` ≠ "");
    cadence — per_step (каждый такт) | per_window (каждое окно усреднения) | final (один раз в конце);
    every   — прореживание: записывать каждый every-й раз;
    store   — series (временной ряд в signals.npz) | artifact (массив в artifacts/).
    recorder/params — рекордер-обработчик (control/recorders.py) для производных и дорогих величин;
    kind, period, on_change, keep, video, window — параметры канала самописца (synchrotronsim.recorder)."""
    addr: str
    cadence: str = "per_window"
    every: int = 1
    store: str = "series"
    recorder: str = ""
    params: str = ""
    # самописец (synchrotronsim.recorder): тип канала, период модельного времени, только при изменении,
    # кольцевой буфер, видео карты, среднее по окну; по умолчанию — как прежде
    kind: str = ""
    period: Optional[float] = None
    on_change: bool = False
    keep: Optional[int] = None
    video: bool = False
    window: int = 1

    def __post_init__(self):
        if self.cadence not in CADENCES and not self.recorder:   # рекордер сам ведёт свой каденс
            raise ValueError(f"Watch: каденс {self.cadence!r}, допустимы {CADENCES}")
        if int(self.every) < 1:
            raise ValueError("Watch: every ≥ 1")
        if self.store != "series":                               # иное хранение не реализовано — не молчать
            raise ValueError(f"Watch: store {self.store!r} не поддержан — только 'series' (массивы пишет канал "
                             f"самописца kind=vector|map|… или run.artifact)")
        if not self.recorder:
            if not AD.is_address(self.addr):
                raise ValueError(f"Watch: {self.addr!r} — не адрес (области: {sorted(AD.AREAS)})")
            object.__setattr__(self, "addr", AD.canonical(self.addr))

    @property
    def meta(self) -> AD.AddrMeta:
        return AD.meta(self.addr)


# ---------------------------------------------------------------------------------------------- паспорт
def _sha16(path: str) -> Optional[str]:
    try:
        h = hashlib.sha256()
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()[:16]
    except OSError:
        return None


def _git(root: str) -> Dict[str, Any]:
    def run(*args):
        try:
            return subprocess.run(["git", *args], cwd=root, capture_output=True, text=True, timeout=10,
                                  encoding="utf-8", errors="replace").stdout.strip()
        except Exception:
            return ""
    sha = run("rev-parse", "HEAD")
    if not sha:
        return {"sha": None}
    dirty = run("status", "--porcelain", "--untracked-files=no")
    return {"sha": sha, "branch": run("rev-parse", "--abbrev-ref", "HEAD"), "dirty": bool(dirty)}


def provenance(root: str = PROJECT_ROOT) -> Dict[str, Any]:
    """Паспорт кода и сборки: git, движок (модуль и сервер — хэши файлов), версии Python и numpy, платформа.
    Имя пользователя и машины не пишется."""
    eng = {"extension": None, "server": None}
    try:
        import synchrotronsim as ss
        if ss.ENGINE_AVAILABLE:
            eng["extension"] = {"build_info": ss._engine.build_info, "sha16": _sha16(ss._engine.__file__),
                                "file": os.path.basename(ss._engine.__file__)}
    except Exception:
        pass
    exe = os.path.join(root, "build", "MatrixTracker.exe" if os.name == "nt" else "MatrixTracker")
    if os.path.exists(exe):
        eng["server"] = {"file": os.path.basename(exe), "sha16": _sha16(exe)}
    return {"git": _git(root), "engine": eng, "python": sys.version.split()[0], "numpy": np.__version__,
            "platform": platform.platform(terse=True)}


def new_manifest(kind: str, config: Any = None, machine=None, seed=None, source: str = "", note: str = "",
                 run_id: Optional[str] = None, code: Optional[dict] = None, machine_ref: Optional[str] = None,
                 machine_edits: Optional[list] = None, root: str = PROJECT_ROOT) -> Dict[str, Any]:
    """Паспорт прогона (общий для папки, HDF5 и памяти)."""
    stamp = _dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    run_id = run_id or f"{stamp}-{kind}-{secrets.token_hex(2)}"
    mach = None
    if machine is not None:
        mach = {"lattice_id": machine.lattice_id, "fingerprint": machine.fingerprint,
                "label": machine.meta.label if machine.meta else None, "source": machine.source,
                "ref": machine_ref}                      # machine:<id>@<ревизия> — снимок документа в хранилище
        if machine_edits:                                # правки проекта в модели на момент прогона (этап 4)
            mach["edits"] = list(machine_edits)
    man = {"format": "synchrotronsim.run/1", "run_id": run_id, "kind": kind, "source": source, "note": note,
           "status": "in_progress", "started": _now(), "finished": None, "seed": _jsonable(seed),
           "machine": mach, "config": _jsonable(config), "provenance": provenance(root),
           "signals": {}, "artifacts": {}, "channels": {}}
    if code:                                             # код контуров: code:<sha> или модуль.Класс@sha исходника
        man["code"] = dict(code)
    return man


def _jsonable(o):
    if is_dataclass(o) and not isinstance(o, type):
        return _jsonable(asdict(o))
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, (str, int, float, bool)) or o is None:
        return o
    return str(o)


def _now() -> str:
    return _dt.datetime.now().isoformat(timespec="seconds")


def _human(v) -> str:
    """Число для человеко-читаемого CSV: десятичная запятая (Excel), 10 значащих."""
    return f"{float(v):.10g}".replace(".", ",")


# ---------------------------------------------------------------------------------------------- Run
def _read_mixin():
    from .recording import ReadMixin
    return ReadMixin


class Run(_read_mixin()):
    """Прогон: папка с паспортом, каналами и артефактами (+ строка в индексе runs.csv у прогонов рабочей папки)."""

    CHUNK = 64                                           # отсчётов тяжёлого канала в одной части на диске

    def __init__(self, path: str, manifest: Dict[str, Any], writable: bool, root: Optional[str], index: bool = True):
        self.path, self.manifest, self.writable, self.root = path, manifest, writable, root
        self.index = bool(index)
        self._series: Dict[str, Dict[str, list]] = {}
        self._loaded = None
        self._buf: Dict[str, Any] = {}                    # тяжёлые каналы: отсчёты до записи частью
        self._keep: Dict[str, int] = {}                   # кольцевой буфер канала: держать последние N

    # ---- создание ---------------------------------------------------------------------------------
    @classmethod
    def create(cls, kind: str, config: Any = None, machine=None, seed=None, source: str = "", note: str = "",
               root: Optional[str] = None, run_id: Optional[str] = None, machine_ref: Optional[str] = None,
               machine_edits: Optional[list] = None, code: Optional[dict] = None, path: Optional[str] = None,
               index: Optional[bool] = None, stream: bool = False) -> "Run":
        """Новый прогон: папка, manifest (статус in_progress — прерванный прогон так и останется) и строка индекса.
        machine — synchrotronsim.model.Machine (берутся номер решётки, подпись, отпечаток) или None.
        path — своя папка (пустая или новая; индекс runs.csv не трогается, если index не True); иначе
        <рабочая папка root>/runs/<run_id> с индексом. stream=True — ПОТОКОВЫЙ прогон (чёрный ящик lt.Recorder):
        лёгкие каналы (scalar, vector) тоже пишутся частями channels/<имя>/part_NNNNNN.npz, а не держатся в памяти
        до finish — память не растёт, прерывание не теряет записанных частей (признак "stream" в manifest)."""
        root = os.path.abspath(root or PROJECT_ROOT)
        man = new_manifest(kind, config, machine, seed, source, note, run_id, code, machine_ref, machine_edits, root)
        if stream:
            man["stream"] = True
        run_id = man["run_id"]
        if path is not None:
            path = os.path.abspath(path)
            if os.path.isdir(path) and os.listdir(path):
                raise FileExistsError(f"папка {path} не пуста — запись прогона только в новую/пустую папку")
            ws = None
            index = bool(index)
        else:
            ws = root if os.path.isdir(os.path.join(root, "tables")) else os.path.join(root, "workspace")
            path = os.path.join(ws, "runs", run_id)
            if os.path.exists(path):
                raise FileExistsError(f"прогон {run_id} уже есть: {path}")
            index = True if index is None else bool(index)
        os.makedirs(os.path.join(path, "artifacts"), exist_ok=True)
        os.makedirs(os.path.join(path, "tables"), exist_ok=True)
        if index and ws is None:
            ws = root if os.path.isdir(os.path.join(root, "tables")) else os.path.join(root, "workspace")
        run = cls(path, man, True, ws, index=index)
        run._write_manifest()
        run._index_upsert()
        run.log(f"создан прогон {run_id} ({kind}{', ' + source if source else ''})")
        return run

    @classmethod
    def open(cls, run_id_or_path: str, root: Optional[str] = None) -> "Run":
        """Прогон на чтение: по run_id (в workspace/runs) или по пути к папке."""
        p = run_id_or_path
        if not os.path.isdir(p):
            r = os.path.abspath(root or PROJECT_ROOT)
            ws = r if os.path.isdir(os.path.join(r, "tables")) else os.path.join(r, "workspace")
            p = os.path.join(ws, "runs", run_id_or_path)
        with open(os.path.join(p, "manifest.json"), encoding="utf-8") as f:
            man = json.load(f)
        man.setdefault("channels", {})
        return cls(p, man, False, os.path.dirname(os.path.dirname(p)))

    @property
    def run_id(self) -> str:
        return self.manifest["run_id"]

    @property
    def status(self) -> str:
        return self.manifest["status"]

    # ---- запись -----------------------------------------------------------------------------------
    def _check(self):
        if not self.writable:
            raise RuntimeError(f"прогон {self.run_id} открыт на чтение")

    def record(self, name: str, step: int, value, t: Optional[float] = None, turn: Optional[int] = None) -> None:
        """Точка ряда: имя — адрес (`obs.ebpm.x:rms`, `rec.orbit_rms.x`, …; псевдонимы приводятся) или своё имя."""
        self._check()
        key = AD.canonical(name) if AD.is_address(name) else str(name)
        s = self._series.setdefault(key, {"step": [], "t": [], "turn": [], "value": []})
        s["step"].append(int(step)); s["t"].append(np.nan if t is None else float(t))
        s["turn"].append(-1 if turn is None else int(turn))
        s["value"].append(np.asarray(value, float) if not np.isscalar(value) else float(value))
        keep = self._keep.get(key)
        if keep and len(s["step"]) > keep:
            for k in s:
                del s[k][0]

    # ---- типизированные каналы (synchrotronsim.recording) ----------------------------------------------
    def declare(self, name: str, kind: str, unit: str = "", labels=None, axes=None, note: str = "",
                keep: Optional[int] = None) -> None:
        """Объявить канал: тип (scalar, vector, profile, map, spectrum, particles, histogram, matrix), единицы,
        подписи компонент, оси (map: extent=[x0, x1, y0, y1], подписи осей), keep — кольцевой буфер."""
        from .recording import KINDS
        self._check()
        if kind not in KINDS:
            raise ValueError(f"тип канала {kind!r}; допустимы {KINDS}")
        name = AD.canonical(name) if AD.is_address(name) else str(name)   # как record: ряд и канал — под одним именем
        ch = self.manifest.setdefault("channels", {})
        if name not in ch:
            ch[name] = {"kind": kind, "unit": unit, "labels": list(labels) if labels is not None else None,
                        "axes": _jsonable(axes), "note": note, "n": 0, "parts": []}
        elif ch[name]["kind"] != kind:
            raise ValueError(f"канал {name}: уже {ch[name]['kind']}, не {kind}")
        if keep:
            self._keep[name] = int(keep)

    def put(self, name: str, value, step: int = 0, t: Optional[float] = None, turn: Optional[int] = None,
            kind: str = "auto", unit: str = "", labels=None, axes=None, keep: Optional[int] = None, **extra) -> None:
        """Отсчёт канала любого типа (первый отсчёт объявляет канал; тип — по значению или kind). Лёгкие (scalar,
        vector) — как record; тяжёлые копятся и пишутся на диск частями по CHUNK отсчётов."""
        from .recording import ChannelBuffer, LIGHT, infer_kind, normalize
        self._check()
        name = AD.canonical(name) if AD.is_address(name) else str(name)   # псевдоним адреса (rf.phase, quad.…) —
        ch = (self.manifest.get("channels") or {}).get(name)              # под каноническим именем, как record
        k = ch["kind"] if ch else (infer_kind(value) if kind == "auto" else kind)
        if ch is None:
            self.declare(name, k, unit, labels, axes, keep=keep)
        if k in LIGHT and not self.manifest.get("stream"):           # потоковый прогон — все типы частями
            v = normalize(k, value)["value"]
            self.record(name, step, float(v) if k == "scalar" else v, t, turn)
            return
        b = self._buf.get(name)
        if b is None:
            b = self._buf[name] = ChannelBuffer(self.manifest["channels"][name])
        b.add(normalize(k, value, **extra), step, t, turn)
        if len(b) >= self.CHUNK:
            self._write_part(name)

    def _write_part(self, name: str) -> None:
        from .recording import safe_name
        b = self._buf.get(name)
        if not b or not len(b):
            return
        info = self.manifest["channels"][name]
        d = os.path.join(self.path, "channels", safe_name(name))
        os.makedirs(d, exist_ok=True)
        k = (info["parts"][-1][0] + 1) if info["parts"] else 1
        data = b.take()
        rel = f"channels/{safe_name(name)}/part_{k:06d}.npz"
        tmp = os.path.join(self.path, rel + ".tmp.npz")
        np.savez(tmp, **data)
        os.replace(tmp, os.path.join(self.path, rel))
        info["parts"].append([k, int(len(data["step"])), rel])
        keep = self._keep.get(name)
        while keep and len(info["parts"]) > 1 and sum(p[1] for p in info["parts"][1:]) >= keep:
            _, n0, r0 = info["parts"].pop(0)                 # кольцевой буфер: старые части — прочь
            try:
                os.remove(os.path.join(self.path, r0))
            except OSError:
                pass
        info["n"] = int(sum(p[1] for p in info["parts"]))
        self._write_manifest()                               # часть на диске видна чтению и после падения процесса

    def event(self, name: str, step: Optional[int] = None, t: Optional[float] = None, **fields) -> None:
        """Событие (журнал): строка JSON в events.jsonl — пишется сразу."""
        self._check()
        with open(os.path.join(self.path, "events.jsonl"), "a", encoding="utf-8") as f:
            f.write(json.dumps(_jsonable(dict(name=name, step=step, t=t, **fields)), ensure_ascii=False) + "\n")

    def record_rows(self, rows, prefix: str = "rec.", t_of_step: Optional[Dict[int, float]] = None) -> int:
        """Строки рекордеров (signal, step, value) → ряды `rec.<signal>`; t — по номеру окна, если дан."""
        n = 0
        for sig, step, val in rows:
            self.record(prefix + str(sig), step, val, (t_of_step or {}).get(int(step)))
            n += 1
        return n

    def artifact(self, name: str, arrays: Dict[str, Any], meta: str = "") -> str:
        """Тяжёлые массивы → artifacts/<name>.npz; запись в manifest. Возврат пути относительно папки прогона."""
        self._check()
        safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in name)
        rel = f"artifacts/{safe}.npz"
        clean = {}
        for k, v in arrays.items():
            if isinstance(v, dict):                          # вложенный словарь (напр. спектр) — плоско
                for k2, v2 in v.items():
                    clean[f"{k}.{k2}"] = np.asarray(v2)
            elif v is not None:
                clean[k] = np.asarray(v)
        np.savez(os.path.join(self.path, rel), **clean)
        self.manifest["artifacts"][name] = {"path": rel, "meta": str(meta),
                                            "arrays": {k: list(np.shape(v)) for k, v in clean.items()}}
        return rel

    def attach(self, filename: str, data: bytes, meta: str = "") -> str:
        """Готовый файл (картинка, анимация, HTML) → artifacts/<filename>; запись в manifest под тем же именем.
        Возврат пути относительно папки прогона."""
        self._check()
        safe = "".join(c if c.isalnum() or c in "-_." else "_" for c in filename)
        rel = f"artifacts/{safe}"
        with open(os.path.join(self.path, rel), "wb") as f:
            f.write(bytes(data))
        self.manifest["artifacts"][filename] = {"path": rel, "meta": str(meta), "file": True, "bytes": len(data)}
        return rel

    def log(self, msg: str) -> None:
        if not self.writable:
            return
        with open(os.path.join(self.path, "log.txt"), "a", encoding="utf-8") as f:
            f.write(f"{_now()}  {msg}\n")

    def flush(self) -> None:
        """Сохранить ряды и паспорт сейчас (контрольная точка; прогон остаётся in_progress)."""
        self._check()
        for nm in list(self._buf):                           # тяжёлые каналы — остаток частью
            self._write_part(nm)
        names = sorted(self._series)
        out = {"names": np.array(names, dtype=str)}
        info = {}
        for i, nm in enumerate(names):
            s = self._series[nm]
            try:
                val = np.asarray(s["value"], float)
            except ValueError:                               # векторы разной длины — по одному
                val = np.array([np.asarray(v, float).ravel() for v in s["value"]], dtype=object)
            if val.dtype == object:
                self.artifact(f"series_{i}", {f"v{j}": v for j, v in enumerate(val)},
                              meta=f"ряд {nm}: значения разной формы")
                val = np.full(len(s["step"]), np.nan)
            out[f"s{i}_step"] = np.asarray(s["step"], np.int64)
            out[f"s{i}_t"] = np.asarray(s["t"], float)
            out[f"s{i}_turn"] = np.asarray(s["turn"], np.int64)
            out[f"s{i}_value"] = val
            m = AD.meta(nm) if AD.is_address(nm) else AD.AddrMeta(nm, nm, "", "scalar", "")
            info[nm] = {"index": i, "n": len(s["step"]), "shape": list(val.shape[1:]), "units": m.units,
                        "name": m.name}
            ch = self.manifest.setdefault("channels", {}).setdefault(
                nm, {"kind": "vector" if val.ndim > 1 else "scalar", "unit": m.units, "labels": None, "axes": None,
                     "note": "", "n": 0, "parts": []})
            ch["n"] = len(s["step"])
        np.savez(os.path.join(self.path, "signals.npz"), **out)
        self._write_human(names)
        self.manifest["signals"] = info
        self._write_manifest()

    def finish(self, status: str = "done", note: Optional[str] = None) -> "Run":
        """Завершить: ряды → signals.npz и tables/signals.csv, статус и время конца → manifest и runs.csv."""
        if status not in STATUSES:
            raise ValueError(f"статус {status!r}, допустимы {STATUSES}")
        self._check()
        self.manifest["status"] = status
        self.manifest["finished"] = _now()
        if note is not None:
            self.manifest["note"] = note
        self.flush()
        self._index_upsert()
        self.log(f"завершён: {status}")
        self.writable = False
        return self

    # ---- чтение -----------------------------------------------------------------------------------
    def names(self) -> List[str]:
        """Лёгкие ряды (как прежде); все каналы — channels()."""
        if self.writable:
            return sorted(self._series)
        return sorted(self.manifest.get("signals", {}))

    def channels(self) -> Dict[str, Dict[str, Any]]:
        """Каналы прогона: {имя: {kind, unit, labels, axes, n, …}} (лёгкие ряды прежних прогонов — тоже)."""
        out = {nm: {"kind": "vector" if inf.get("shape") else "scalar", "unit": inf.get("units", ""), "labels": None,
                    "axes": None, "n": inf.get("n", 0)} for nm, inf in (self.manifest.get("signals") or {}).items()}
        out.update(self.manifest.get("channels") or {})
        if self.writable:
            for nm, s in self._series.items():
                out.setdefault(nm, {"kind": "scalar" if np.isscalar(s["value"][0]) else "vector", "unit": "",
                                    "labels": None, "axes": None})["n"] = len(s["step"])
        return out

    def channel(self, name: str) -> Dict[str, np.ndarray]:
        """Отсчёты канала: step, t, turn, value (+ x у спектра/гистограммы, extent у карты, len_<поле> при разной
        длине) — тяжёлые склеиваются из частей с NaN-дополнением."""
        from .recording import LIGHT, _pad_cat
        info = self.channels().get(name)
        if info is None:
            key = AD.canonical(name) if AD.is_address(name) else name
            info, name = self.channels().get(key), key
        if info is None:
            raise KeyError(f"нет канала {name}")
        if info["kind"] in LIGHT and not self.manifest.get("stream"):  # потоковый — части, как тяжёлые
            if self.writable:
                s = self._series[name]
                return {"step": np.asarray(s["step"]), "t": np.asarray(s["t"]), "turn": np.asarray(s["turn"]),
                        "value": np.asarray(s["value"], float)}
            if self._loaded is None:
                self._loaded = dict(np.load(os.path.join(self.path, "signals.npz"), allow_pickle=False))
            i = self.manifest["signals"][name]["index"]
            z = self._loaded
            n = len(z[f"s{i}_step"])
            return {"step": z[f"s{i}_step"], "t": z[f"s{i}_t"],
                    "turn": z.get(f"s{i}_turn", np.full(n, -1, np.int64)), "value": z[f"s{i}_value"]}
        if self.writable:
            self._write_part(name)
        parts = [dict(np.load(os.path.join(self.path, p[2]), allow_pickle=False)) for p in info.get("parts", [])]
        keys = []
        for p in parts:
            keys += [k for k in p if k not in keys]
        out = {}
        for k in keys:
            if k.startswith("len_"):
                continue
            ref = next(p[k] for p in parts if k in p)        # поля нет в части (extent задан не всегда) — NaN,
            cols = [p[k] if k in p else np.full((len(p["step"]),) + ref.shape[1:], np.nan) for p in parts]   # не сдвиг
            out[k] = _pad_cat(cols)
            ragged = len({c.shape[1] for c in cols if c.ndim > 1}) > 1   # длина менялась МЕЖДУ частями
            if ragged or any(("len_" + k) in p for p in parts):
                out["len_" + k] = np.concatenate([p["len_" + k] if ("len_" + k) in p
                                                  else np.full(len(p["step"]), (p[k].shape[1] if p[k].ndim > 1 else 1)
                                                               if k in p else 0, np.int64) for p in parts])
        return out

    def events(self) -> List[Dict[str, Any]]:
        p = os.path.join(self.path, "events.jsonl")
        if not os.path.exists(p):
            return []
        with open(p, encoding="utf-8") as f:
            return [json.loads(line) for line in f if line.strip()]

    def logs(self) -> List[str]:
        p = os.path.join(self.path, "log.txt")
        if not os.path.exists(p):
            return []
        with open(p, encoding="utf-8") as f:
            return [line.rstrip("\n") for line in f]

    def files(self) -> Dict[str, bytes]:
        out = {}
        for nm, a in (self.manifest.get("artifacts") or {}).items():
            if a.get("file"):
                with open(os.path.join(self.path, a["path"]), "rb") as f:
                    out[nm] = f.read()
        return out

    def to_h5(self, path: str, overwrite: bool = False):
        """Тот же прогон одним файлом HDF5 (synchrotronsim.recording.H5Run)."""
        from .recording import export
        return export(self, path, overwrite=overwrite)

    def screen_video(self, screen: Optional[str] = None, path: Optional[str] = None, name: Optional[str] = None,
                     fps: float = 2.0, png: bool = False, gif: bool = True, mp4: bool = True,
                     gap_channel: Optional[str] = None) -> Dict[str, Any]:
        """Анимация истории экрана из прогона: кадры канала `screen:<экран>` (общая шкала цвета; в подписи — серия,
        оборот, время, зазор, пик и полная мощность) → GIF и/или MP4, по желанию кадры PNG.

        screen=None — единственный канал `screen:` в прогоне. Куда: path=None — в ПАПКУ ПРОГОНА, имя
        `screen_<экран>`; path — папка (имя то же либо `name`) или полный путь к файлу `.gif`/`.mp4` (тогда имя
        берётся из него); name — имя без расширения. Возврат {"gif", "mp4", "png", "name", "screen", "frames",
        "dir"}. MP4 без кодировщика (imageio-ffmpeg) не пишется: mp4=None, GIF при этом есть. Рисование кадра —
        ~0,2–0,4 с, поэтому для сотен серий это минуты: заказывать осознанно."""
        from control.screens import ScreenFrames                  # ленивый импорт: control тянет synchrotronsim
        frames = ScreenFrames.from_run(self, screen=screen, gap_channel=gap_channel)
        stem = str(name or f"screen_{frames.sid}")
        p = None if path is None else os.fspath(path)
        if p is None:
            if not self.path:
                raise ValueError("Run.screen_video: прогон в памяти — укажите path (куда писать анимацию)")
            out_dir = os.path.abspath(self.path)
        elif p.lower().endswith((".gif", ".mp4")):
            out_dir = os.path.dirname(os.path.abspath(p)) or os.getcwd()
            stem = os.path.splitext(os.path.basename(p))[0]
        else:
            out_dir = os.path.abspath(p)
        written = frames.save(out_dir, fps=float(fps), png=bool(png), gif=bool(gif), mp4=bool(mp4), name=stem)
        written.update(frames=len(frames.frames), screen=frames.sid, dir=out_dir)
        return written

    def spectrum_video(self, channel: Optional[str] = None, path: Optional[str] = None, name: Optional[str] = None,
                       fps: float = 2.0, png: bool = False, gif: bool = True, mp4: bool = True) -> Dict[str, Any]:
        """Анимация истории СПЕКТРА из прогона: кадры канала `spectrum:<экран>[@u,v]` (x — энергия, кэВ; value —
        поток, ф/с/мрад²/0.1%BW) — поток(E) от серии к серии, шкалы энергии и потока общие на всю историю; в подписи —
        серия, оборот, время, точка и пик.

        channel — имя канала (можно без префикса `spectrum:`, напр. `SCR_A_U06@5,-2`); None — единственный канал
        spectrum: в прогоне. Куда: path=None — в ПАПКУ ПРОГОНА, имя `spectrum_<экран>[_u_v]`; path — папка (имя то же
        либо `name`) или полный путь к файлу `.gif`/`.mp4` (тогда имя берётся из него); name — имя без расширения.
        Возврат {"gif", "mp4", "png", "name", "channel", "frames", "dir"}. MP4 без кодировщика (imageio-ffmpeg) не
        пишется: mp4=None, GIF при этом есть. Рисование кадра ~0,15–0,3 с — для сотен серий заказывать осознанно."""
        from control.screens import SpectrumFrames               # ленивый импорт: control тянет synchrotronsim
        frames = SpectrumFrames.from_run(self, channel=channel)
        stem = frames.stem(name)
        p = None if path is None else os.fspath(path)
        if p is None:
            if not self.path:
                raise ValueError("Run.spectrum_video: прогон в памяти — укажите path (куда писать анимацию)")
            out_dir = os.path.abspath(self.path)
        elif p.lower().endswith((".gif", ".mp4")):
            out_dir = os.path.dirname(os.path.abspath(p)) or os.getcwd()
            stem = os.path.splitext(os.path.basename(p))[0]
        else:
            out_dir = os.path.abspath(p)
        written = frames.save(out_dir, fps=float(fps), png=bool(png), gif=bool(gif), mp4=bool(mp4), name=stem)
        written.update(frames=len(frames.frames), channel=frames.channel, dir=out_dir)
        return written

    def series(self, name: str):
        """(step, t, value) ряда по адресу (псевдонимы приводятся) или своему имени; тяжёлый канал — стеком."""
        key = AD.canonical(name) if AD.is_address(name) else name
        if key not in self._series and key not in (self.manifest.get("signals") or {}) \
                and key in (self.manifest.get("channels") or {}):
            c = self.channel(key)
            return c["step"], c["t"], c["value"]
        if self.writable:
            s = self._series[key]
            return np.asarray(s["step"]), np.asarray(s["t"]), np.asarray(s["value"], float)
        if self._loaded is None:
            self._loaded = dict(np.load(os.path.join(self.path, "signals.npz"), allow_pickle=False))
        i = self.manifest["signals"][key]["index"]
        z = self._loaded
        return z[f"s{i}_step"], z[f"s{i}_t"], z[f"s{i}_value"]

    def load_artifact(self, name: str) -> Dict[str, np.ndarray]:
        a = self.manifest["artifacts"][name]
        return dict(np.load(os.path.join(self.path, a["path"]), allow_pickle=False))

    # ---- служебное --------------------------------------------------------------------------------
    def _write_manifest(self):
        tmp = os.path.join(self.path, "manifest.json.tmp")
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(self.manifest, f, ensure_ascii=False, indent=1)
        os.replace(tmp, os.path.join(self.path, "manifest.json"))

    def _write_human(self, names):
        """Скалярные ряды — в tables/signals.csv для человека (десятичная запятая)."""
        with open(os.path.join(self.path, "tables", "signals.csv"), "w", encoding="utf-8-sig", newline="") as f:
            w = csv.writer(f, delimiter=";")
            w.writerow(["адрес", "величина", "единицы", "шаг", "время_с", "значение"])
            if self.manifest.get("stream") and self.manifest.get("status") != "in_progress":
                # потоковый — при завершении: скалярные каналы из частей на диске (промежуточный flush не перечитывает)
                for nm, info in sorted((self.manifest.get("channels") or {}).items()):
                    if info.get("kind") != "scalar" or not info.get("parts"):
                        continue
                    c = self.channel(nm)
                    for st, t, v in zip(c["step"], c["t"], c["value"]):
                        w.writerow([nm, nm, info.get("unit", ""), int(st), "" if t != t else _human(t), _human(v)])
            for nm in names:
                s = self._series[nm]
                if s["value"] and not np.isscalar(s["value"][0]):
                    continue                                 # векторные ряды — только в signals.npz
                m = AD.meta(nm) if AD.is_address(nm) else None
                name, units = (m.name, m.units) if m else (nm, (self.manifest.get("channels") or {}).get(nm, {}).get("unit", ""))
                for st, t, v in zip(s["step"], s["t"], s["value"]):
                    w.writerow([nm, name, units, st, "" if t != t else _human(t), _human(v)])

    def _index_upsert(self):
        if not self.index or self.root is None:          # прогон в своей папке — без индекса рабочей папки
            return
        tb = os.path.join(self.root, "tables")
        os.makedirs(tb, exist_ok=True)
        path = os.path.join(tb, "runs.csv")
        rows = []
        if os.path.exists(path):
            with open(path, encoding="utf-8-sig", newline="") as f:
                rows = [r for r in csv.DictReader(f, delimiter=";") if r.get("run_id") != self.run_id]
        m = self.manifest
        rows.append({"run_id": m["run_id"], "kind": m["kind"], "source": m.get("source", ""), "status": m["status"],
                     "started": m["started"], "finished": m.get("finished") or "",
                     "path": os.path.relpath(self.path, os.path.dirname(self.root)).replace(os.sep, "/"),
                     "note": str(m.get("note", "")).replace(";", ",").replace("\n", " ")})
        with open(path, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=INDEX_COLS, delimiter=";")
            w.writeheader(); w.writerows(rows)

    def __repr__(self):
        return f"Run({self.run_id}, {self.status}, рядов {len(self.names())})"


def list_runs(root: Optional[str] = None) -> List[Dict[str, str]]:
    """Строки индекса runs.csv (новые в конце)."""
    r = os.path.abspath(root or PROJECT_ROOT)
    ws = r if os.path.isdir(os.path.join(r, "tables")) else os.path.join(r, "workspace")
    path = os.path.join(ws, "tables", "runs.csv")
    if not os.path.exists(path):
        return []
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=";"))
