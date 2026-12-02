# -*- coding: utf-8 -*-
"""Запись результата — типизированные каналы в трёх равноправных формах: папка (`Run`), один HDF5-файл (`H5Run`),
память (`MemoryRun`); перенос между ними без потерь (`export`) и в хранилище (`to_store`).

Канал — именованный ряд отсчётов одного ТИПА:
    scalar     число                                  (СКО орбиты, зазор, ток)
    vector     вектор с подписями компонент          (орбита на BPM, частоты)
    profile    величина вдоль s                       (β(s), орбита по элементам)
    map        2D-карта с осями и единицами           (тепловая карта экрана; поле extent — оси)
    spectrum   x → y (ось x своя на каждом отсчёте)   (спектр потока; dict(x=…, y=…) или (x, y))
    particles  снимок пучка N×6 (N может меняться)    (до/после, по оборотам)
    histogram  counts + edges                         (распределение)
    matrix     2D-массив без осей                     (матрица отклика, ковариация)
У отсчёта — шаг step, модельное время t (с, NaN — нет), оборот turn (−1 — нет). Кроме каналов: события (журнал:
потери, команды программы, переключения контуров — dict на строку), вложения (картинки, HTML, видео), массивы
(artifact) и журнал (log).

    rec = H5Run.create("results/jaws.h5", kind="script", config={...})
    rec.put("orbit_rms", 3.1e-6, step=k, t=t)                     # тип по значению (или kind=…)
    rec.put("SCR_U1", I, step=k, kind="map", extent=[-20, 20, -20, 20])
    rec.event("loss", step=k, n=12, where="QF3")
    rec.finish("done")
    R = open_recording("results/jaws.h5"); R.channel("SCR_U1")["value"].shape; R.video("SCR_U1", "jaws.mp4")
    export(R, "results/jaws_folder")                              # та же запись папкой (и обратно)

HDF5 (MATLAB — h5read/h5info, Julia, Python): /channels/<имя>/{step,t,turn,value[,x,extent,len_value]} (+ атрибуты
kind, unit, labels, axes), /events (JSON-строки), /artifacts/<имя>/<массив>, /files/<имя> (байты), /log; корень —
атрибут manifest (JSON). Имена каналов — как есть («/» заменяется на «∕»). Массивы — в C-порядке: MATLAB видит
размерности в обратном порядке (h5read даёт value как 6×N×T для частиц).
"""
from __future__ import annotations

import io
import json
import os
from typing import Any, Dict, List, Optional

import numpy as np

KINDS = ("scalar", "vector", "profile", "map", "spectrum", "particles", "histogram", "matrix")
LIGHT = ("scalar", "vector")                       # в памяти и в signals.npz (как прежние ряды прогона)
HEAVY = ("profile", "map", "spectrum", "particles", "histogram", "matrix")
FORMAT = "synchrotronsim.run/1"
H5_FORMAT = "synchrotronsim.run.h5/1"


# ---------------------------------------------------------------------------------------------- значения
def infer_kind(value) -> str:
    """Тип канала по значению: число — scalar; 1D — vector; 2D с 6 столбцами — particles; 2D — map; dict с x/y
    (или E/F) — spectrum; dict с counts/edges — histogram; dict с heatmap — map (кадр экрана)."""
    if isinstance(value, dict):
        if "heatmap" in value or "I" in value:
            return "map"
        if "counts" in value:
            return "histogram"
        if ("x" in value and "y" in value) or ("E" in value and "F" in value):
            return "spectrum"
        raise ValueError(f"не понимаю значение-словарь с ключами {sorted(value)} — задайте kind")
    a = np.asarray(value)
    if a.ndim == 0:
        return "scalar"
    if a.ndim == 1:
        return "vector"
    if a.ndim == 2:
        return "particles" if a.shape[1] == 6 else "map"
    raise ValueError(f"массив размерности {a.ndim} — задайте kind")


def normalize(kind: str, value, **extra) -> Dict[str, np.ndarray]:
    """Значение → поля отсчёта {"value": …, ["x": …], ["extent": …]} (float-массивы)."""
    f = lambda v: np.asarray(v, float)
    if kind == "scalar":
        return {"value": f(value).reshape(())}
    if kind in ("vector", "profile"):
        return {"value": f(value).ravel()}
    if kind == "map":
        if isinstance(value, dict):
            img = value.get("heatmap", value.get("I"))
            out = {"value": f(img)}
            ext = value.get("extent", extra.get("extent"))
        else:
            out = {"value": f(value)}
            ext = extra.get("extent")
        if out["value"].ndim != 2:
            raise ValueError("map: нужен 2D-массив")
        if ext is not None:
            out["extent"] = f(ext).ravel()
        return out
    if kind == "spectrum":
        if isinstance(value, dict):
            x, y = (value["x"], value["y"]) if "x" in value else (value["E"], value["F"])
        else:
            x, y = value
        return {"x": f(x).ravel(), "value": f(y).ravel()}
    if kind == "particles":
        a = f(value)
        if a.ndim != 2 or a.shape[1] != 6:
            raise ValueError("particles: массив N×6")
        return {"value": a}
    if kind == "histogram":
        if isinstance(value, dict):
            c, e = value["counts"], value["edges"]
        else:
            c, e = value
        return {"value": f(c).ravel(), "x": f(e).ravel()}
    if kind == "matrix":
        a = f(value)
        if a.ndim != 2:
            raise ValueError("matrix: нужен 2D-массив")
        return {"value": a}
    raise ValueError(f"тип канала {kind!r}; допустимы {KINDS}")


def _stack(arrs: List[np.ndarray]):
    """Список массивов одной размерности → (стек, длины по первой оси или None, если все одинаковы) с NaN-дополнением."""
    if not arrs:
        return np.zeros((0,)), None
    nd = arrs[0].ndim
    if nd == 0:
        return np.array([float(a) for a in arrs]), None
    shp = tuple(max(a.shape[i] for a in arrs) for i in range(nd))
    same = all(a.shape == shp for a in arrs)
    out = np.full((len(arrs),) + shp, np.nan)
    for k, a in enumerate(arrs):
        out[(k,) + tuple(slice(0, n) for n in a.shape)] = a
    lens = None if same else np.array([a.shape[0] for a in arrs], np.int64)
    return out, lens


def _pad_cat(parts: List[np.ndarray]) -> np.ndarray:
    """Склейка стеков по оси 0 с NaN-дополнением хвостовых размеров до общего максимума."""
    parts = [p for p in parts if p is not None and len(p)]
    if not parts:
        return np.zeros((0,))
    if parts[0].ndim == 1:
        return np.concatenate(parts)
    shp = tuple(max(p.shape[i] for p in parts) for i in range(1, parts[0].ndim))
    out = []
    for p in parts:
        if p.shape[1:] == shp:
            out.append(p)
        else:
            q = np.full((len(p),) + shp, np.nan)
            q[(slice(None),) + tuple(slice(0, n) for n in p.shape[1:])] = p
            out.append(q)
    return np.concatenate(out)


def _width(shape) -> int:
    return int(shape[1]) if len(shape) > 1 else 1


def _complete(data: Dict[str, np.ndarray], old_shapes: Dict[str, tuple]) -> Dict[str, np.ndarray]:
    """Довести кусок data до набора полей прежних отсчётов канала (old_shapes: {поле: форма стека}): длина поля
    сменилась между кусками — len_<поле> (как при разной длине внутри куска); поле было, а в куске его нет —
    заполнитель (NaN; у len_<поле> — длина по стеку куска). Ряды полей остаются той же длины, что step."""
    n1 = len(data["step"])
    for k in [k for k in data if k in old_shapes and not k.startswith("len_")]:
        if len(old_shapes[k]) > 1 and int(old_shapes[k][1]) != data[k].shape[1] \
                and "len_" + k not in data and "len_" + k not in old_shapes:
            data["len_" + k] = np.full(n1, data[k].shape[1], np.int64)
    for k, shp in old_shapes.items():
        if k not in data:
            data[k] = (np.full(n1, _width(data[k[4:]].shape) if k[4:] in data else 0, np.int64)
                       if k.startswith("len_") else np.full((n1,) + tuple(shp[1:]), np.nan))
    return data


def _front(k: str, v: np.ndarray, n0: int, old_shapes: Dict[str, tuple]) -> np.ndarray:
    """Заполнитель поля k на n0 прежних отсчётов, где его не было (поле появилось не в первом куске)."""
    if k.startswith("len_"):
        return np.full(n0, _width(old_shapes[k[4:]]) if k[4:] in old_shapes else 0, np.int64)
    return np.full((n0,) + v.shape[1:], np.nan)


def safe_name(name: str) -> str:
    return "".join(c if c.isalnum() or c in "-_.:" else "_" for c in name).replace(":", "~")


# ---------------------------------------------------------------------------------------------- буфер канала
class ChannelBuffer:
    """Отсчёты канала, ещё не записанные на носитель (поля стекаются при записи куском)."""

    def __init__(self, info: Dict[str, Any]):
        self.info = info
        self.step: List[int] = []
        self.t: List[float] = []
        self.turn: List[int] = []
        self.fields: Dict[str, List[np.ndarray]] = {}

    def __len__(self):
        return len(self.step)

    def add(self, fields: Dict[str, np.ndarray], step: int, t, turn):
        self.step.append(int(step)); self.t.append(np.nan if t is None else float(t))
        self.turn.append(-1 if turn is None else int(turn))
        for k, v in fields.items():
            self.fields.setdefault(k, [np.full_like(v, np.nan)] * (len(self.step) - 1)).append(v)
        for k in self.fields:
            if len(self.fields[k]) < len(self.step):
                self.fields[k].append(np.full_like(self.fields[k][-1], np.nan))

    def take(self) -> Dict[str, np.ndarray]:
        """Стек отсчётов (step, t, turn, поля, len_<поле>) и очистка буфера."""
        out = {"step": np.asarray(self.step, np.int64), "t": np.asarray(self.t, float),
               "turn": np.asarray(self.turn, np.int64)}
        for k, vs in self.fields.items():
            a, lens = _stack(vs)
            out[k] = a
            if lens is not None:
                out["len_" + k] = lens
        self.step, self.t, self.turn, self.fields = [], [], [], {}
        return out

    def trim(self, keep: int):
        if keep and len(self.step) > keep:
            d = len(self.step) - keep
            self.step, self.t, self.turn = self.step[d:], self.t[d:], self.turn[d:]
            self.fields = {k: v[d:] for k, v in self.fields.items()}


# ---------------------------------------------------------------------------------------------- общее чтение
class ReadMixin:
    """Общие методы чтения поверх channel(name)/channels()."""

    def frames(self, name: str) -> np.ndarray:
        """Кадры карты (n, ny, nx)."""
        return self.channel(name)["value"]

    def video(self, name: str, path: str, fps: float = 4.0, zlabel: str = "") -> str:
        """Канал-карта → видео .mp4 (H.264) или .gif (общая шкала цвета; ось — extent канала/кадра)."""
        from .viz import heatmap_frames, save_frames
        c = self.channel(name)
        if self.channels()[name]["kind"] != "map":
            raise ValueError(f"{name}: видео — для канала-карты (kind=map)")
        ext = None
        if "extent" in c and len(c["extent"]):
            ext = list(np.nanmean(c["extent"], 0))
        elif (self.channels()[name].get("axes") or {}).get("extent"):
            ext = list(self.channels()[name]["axes"]["extent"])
        unit = zlabel or self.channels()[name].get("unit", "")
        return save_frames(heatmap_frames(c["value"], ext, unit), path, fps=fps)

    def to_store(self, store) -> str:
        """Запись в хранилище ревизий (zip папки прогона; H5 и память — через временную папку)."""
        import tempfile, shutil
        from .store_sqlite import pack_run
        if isinstance(self, MemoryRun) or getattr(self, "is_h5", False):
            tmp = tempfile.mkdtemp(prefix="ss_rec_")
            try:
                dst = export(self, os.path.join(tmp, "run"))
                return store.put_run(dst.run_id, pack_run(dst), dst.manifest)
            finally:
                shutil.rmtree(tmp, ignore_errors=True)
        return store.put_run(self.run_id, pack_run(self), self.manifest)


# ---------------------------------------------------------------------------------------------- HDF5
def _h5():
    try:
        import h5py
        return h5py
    except ImportError as e:
        raise RuntimeError("HDF5-запись: нужен h5py (pip install h5py)") from e


def _h5name(name: str) -> str:
    return name.replace("/", "∕")


class H5Run(ReadMixin):
    """Прогон ОДНИМ файлом HDF5 — тот же интерфейс записи и чтения, что `Run` (папка)."""
    is_h5 = True

    def __init__(self, path: str, manifest: Dict[str, Any], writable: bool, f=None, chunk: int = 64):
        self.path, self.manifest, self.writable = path, manifest, writable
        self._f = f
        self.chunk = int(chunk)
        self._buf: Dict[str, ChannelBuffer] = {}
        self._keep: Dict[str, int] = {}
        self._events: List[str] = []
        self._logs: List[str] = []

    # ---- создание/открытие ----
    @classmethod
    def create(cls, path: str, kind: str = "script", config: Any = None, machine=None, seed=None, source: str = "",
               note: str = "", run_id: Optional[str] = None, code: Optional[dict] = None, chunk: int = 64,
               overwrite: bool = False, **_):
        from .run import new_manifest
        h5py = _h5()
        path = os.path.abspath(path)
        if os.path.exists(path) and not overwrite:
            raise FileExistsError(f"{path} уже есть (overwrite=True — перезаписать)")
        os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
        man = new_manifest(kind, config, machine, seed, source, note, run_id, code=code)
        man["format"] = H5_FORMAT
        f = h5py.File(path, "w")
        f.attrs["format"] = H5_FORMAT
        for g in ("channels", "artifacts", "files"):
            f.create_group(g)
        f.create_dataset("events", shape=(0,), maxshape=(None,), dtype=h5py.string_dtype())
        f.create_dataset("log", shape=(0,), maxshape=(None,), dtype=h5py.string_dtype())
        run = cls(path, man, True, f, chunk)
        run._write_manifest()
        return run

    @classmethod
    def open(cls, path: str) -> "H5Run":
        h5py = _h5()
        f = h5py.File(path, "r")
        man = json.loads(f.attrs["manifest"])
        return cls(path, man, False, f)

    @property
    def run_id(self):
        return self.manifest["run_id"]

    @property
    def status(self):
        return self.manifest["status"]

    def _check(self):
        if not self.writable:
            raise RuntimeError(f"прогон {self.run_id} открыт на чтение")

    def _write_manifest(self):
        self._f.attrs["manifest"] = json.dumps(self.manifest, ensure_ascii=False)

    # ---- запись ----
    def declare(self, name: str, kind: str, unit: str = "", labels=None, axes=None, note: str = "",
                keep: Optional[int] = None) -> None:
        self._check()
        if kind not in KINDS:
            raise ValueError(f"тип канала {kind!r}; допустимы {KINDS}")
        info = self.manifest.setdefault("channels", {}).get(name)
        if info is None:
            info = {"kind": kind, "unit": unit, "labels": list(labels) if labels is not None else None,
                    "axes": axes, "note": note, "n": 0}
            self.manifest["channels"][name] = info
            g = self._f["channels"].create_group(_h5name(name))
            g.attrs["name"] = name
            for k in ("kind", "unit", "note"):
                g.attrs[k] = str(info[k] or "")
            g.attrs["labels"] = json.dumps(info["labels"], ensure_ascii=False)
            g.attrs["axes"] = json.dumps(axes, ensure_ascii=False)
        elif info["kind"] != kind:
            raise ValueError(f"канал {name}: уже {info['kind']}, не {kind}")
        if keep:
            self._keep[name] = int(keep)

    def put(self, name: str, value, step: int = 0, t: Optional[float] = None, turn: Optional[int] = None,
            kind: str = "auto", unit: str = "", labels=None, axes=None, keep: Optional[int] = None, **extra) -> None:
        """Отсчёт канала (тип — по значению или kind; первый отсчёт объявляет канал)."""
        self._check()
        ch = (self.manifest.get("channels") or {}).get(name)
        k = ch["kind"] if ch else (infer_kind(value) if kind == "auto" else kind)
        if ch is None:
            self.declare(name, k, unit, labels, axes, keep=keep)
        b = self._buf.get(name)
        if b is None:
            b = self._buf[name] = ChannelBuffer(self.manifest["channels"][name])
        b.add(normalize(k, value, **extra), step, t, turn)
        if name in self._keep:
            b.trim(self._keep[name])
        elif len(b) >= self.chunk:
            self._write_chunk(name)

    def record(self, name: str, step: int, value, t: Optional[float] = None, turn: Optional[int] = None) -> None:
        """Совместимость с Run.record: скаляр или вектор по адресу."""
        from . import addresses as AD
        key = AD.canonical(name) if AD.is_address(name) else name
        self.put(key, value, step=step, t=t, turn=turn)

    def _write_chunk(self, name: str):
        b = self._buf.get(name)
        if not b or not len(b):
            return
        keep = self._keep.get(name)
        g = self._f["channels"][_h5name(name)]
        data = b.take()
        if keep:                                                     # кольцевой буфер: держим последние keep
            old = {k: g[k][()] for k in g.keys()} if "step" in g else {}
            for k in list(g.keys()):
                del g[k]
            if old and len(old["step"]):
                shapes, n0 = {k: v.shape for k, v in old.items()}, len(old["step"])
                data = _complete(data, shapes)
                data = {k: _pad_cat([old[k] if k in old else _front(k, v, n0, shapes), v]) for k, v in data.items()}
            data = {k: v[-keep:] for k, v in data.items()}
            for k, v in data.items():
                g.create_dataset(k, data=v, maxshape=(None,) + v.shape[1:], chunks=True)
            self.manifest["channels"][name]["n"] = int(len(data["step"]))
            return
        shapes = {k: tuple(g[k].shape) for k in g.keys()}
        n0 = int(shapes["step"][0]) if "step" in shapes else 0
        if n0:
            data = _complete(data, shapes)
        for k, v in data.items():
            if k not in g:
                if n0:                                               # поле появилось не в первом куске
                    v = np.concatenate([_front(k, v, n0, shapes), v])
                fill = np.nan if v.dtype.kind == "f" else 0
                kw = dict(compression="gzip", compression_opts=4) if v.ndim > 1 else {}
                g.create_dataset(k, data=v, maxshape=(None,) + (None,) * (v.ndim - 1), chunks=True, fillvalue=fill,
                                 **kw)
                continue
            d = g[k]
            n0 = d.shape[0]
            shp = tuple(max(a, b_) for a, b_ in zip(d.shape[1:], v.shape[1:]))
            d.resize((n0 + len(v),) + shp)
            d[(slice(n0, n0 + len(v)),) + tuple(slice(0, s) for s in v.shape[1:])] = v
        self.manifest["channels"][name]["n"] = int(g["step"].shape[0])

    def event(self, name: str, step: Optional[int] = None, t: Optional[float] = None, **fields) -> None:
        self._check()
        from .run import _jsonable
        self._events.append(json.dumps(_jsonable(dict(name=name, step=step, t=t, **fields)), ensure_ascii=False))
        if len(self._events) >= self.chunk:
            self._flush_lines("events", self._events)

    def _flush_lines(self, ds: str, lines: List[str]):
        if not lines:
            return
        d = self._f[ds]
        n0 = d.shape[0]
        d.resize((n0 + len(lines),))
        d[n0:] = lines
        lines.clear()

    def artifact(self, name: str, arrays: Dict[str, Any], meta: str = "") -> str:
        self._check()
        g = self._f["artifacts"].require_group(_h5name(name))
        for k, v in arrays.items():
            if isinstance(v, dict):
                for k2, v2 in v.items():
                    g[f"{k}.{k2}"] = np.asarray(v2)
            elif v is not None:
                if k in g:
                    del g[k]
                g[k] = np.asarray(v)
        g.attrs["meta"] = str(meta)
        self.manifest.setdefault("artifacts", {})[name] = {"path": f"/artifacts/{_h5name(name)}", "meta": str(meta)}
        return f"/artifacts/{_h5name(name)}"

    def attach(self, filename: str, data: bytes, meta: str = "") -> str:
        self._check()
        g = self._f["files"]
        nm = _h5name(filename)
        if nm in g:
            del g[nm]
        g[nm] = np.frombuffer(bytes(data), dtype=np.uint8)
        g[nm].attrs["meta"] = str(meta)
        self.manifest.setdefault("artifacts", {})[filename] = {"path": f"/files/{nm}", "meta": str(meta), "file": True,
                                                               "bytes": len(data)}
        return f"/files/{nm}"

    def log(self, msg: str) -> None:
        if self.writable:
            from .run import _now
            self._logs.append(f"{_now()}  {msg}")

    def flush(self) -> None:
        self._check()
        for name in list(self._buf):
            self._write_chunk(name)
        self._flush_lines("events", self._events)
        self._flush_lines("log", self._logs)
        self._write_manifest()
        self._f.flush()

    def finish(self, status: str = "done", note: Optional[str] = None) -> "H5Run":
        from .run import STATUSES, _now
        if status not in STATUSES:
            raise ValueError(f"статус {status!r}, допустимы {STATUSES}")
        self._check()
        self.manifest["status"] = status
        self.manifest["finished"] = _now()
        if note is not None:
            self.manifest["note"] = note
        self.log(f"завершён: {status}")
        self.flush()
        self._f.close()
        self.writable = False
        self._f = _h5().File(self.path, "r")
        return self

    def close(self):
        if self._f is not None:
            try:
                self._f.close()
            finally:
                self._f = None

    # ---- чтение ----
    def channels(self) -> Dict[str, Dict[str, Any]]:
        return dict(self.manifest.get("channels") or {})

    def names(self) -> List[str]:
        return sorted(self.channels())

    def channel(self, name: str) -> Dict[str, np.ndarray]:
        if self.writable:
            self._write_chunk(name)
        g = self._f["channels"][_h5name(name)]
        return {k: g[k][()] for k in g.keys()}

    def series(self, name: str):
        from . import addresses as AD
        key = AD.canonical(name) if AD.is_address(name) and name not in self.channels() else name
        c = self.channel(key)
        return c["step"], c["t"], c["value"]

    def events(self) -> List[Dict[str, Any]]:
        if self.writable:
            self._flush_lines("events", self._events)
        return [json.loads(s.decode() if isinstance(s, bytes) else s) for s in self._f["events"][()]]

    def logs(self) -> List[str]:
        return [s.decode() if isinstance(s, bytes) else s for s in self._f["log"][()]]

    def load_artifact(self, name: str) -> Dict[str, np.ndarray]:
        g = self._f["artifacts"][_h5name(name)]
        return {k: g[k][()] for k in g.keys()}

    def files(self) -> Dict[str, bytes]:
        return {k: bytes(self._f["files"][k][()]) for k in self._f["files"].keys()}

    def __repr__(self):
        return f"H5Run({self.run_id}, {self.status}, каналов {len(self.channels())}, {self.path})"


# ---------------------------------------------------------------------------------------------- память
class MemoryRun(ReadMixin):
    """Прогон в памяти (без файлов) — для быстрых опытов в скрипте; save(путь) — в папку или .h5."""

    def __init__(self, manifest: Dict[str, Any]):
        self.manifest, self.writable, self.path = manifest, True, None
        self._data: Dict[str, Dict[str, List[np.ndarray]]] = {}
        self._buf: Dict[str, ChannelBuffer] = {}
        self._keep: Dict[str, int] = {}
        self._events: List[Dict[str, Any]] = []
        self._art: Dict[str, Dict[str, np.ndarray]] = {}
        self._files: Dict[str, bytes] = {}
        self._logs: List[str] = []

    @classmethod
    def create(cls, kind: str = "script", config: Any = None, machine=None, seed=None, source: str = "",
               note: str = "", run_id: Optional[str] = None, code: Optional[dict] = None, **_):
        from .run import new_manifest
        return cls(new_manifest(kind, config, machine, seed, source, note, run_id, code=code))

    run_id = property(lambda self: self.manifest["run_id"])
    status = property(lambda self: self.manifest["status"])

    def declare(self, name, kind, unit="", labels=None, axes=None, note="", keep=None):
        if kind not in KINDS:
            raise ValueError(f"тип канала {kind!r}; допустимы {KINDS}")
        ch = self.manifest.setdefault("channels", {})
        if name not in ch:
            ch[name] = {"kind": kind, "unit": unit, "labels": list(labels) if labels is not None else None,
                        "axes": axes, "note": note, "n": 0}
        elif ch[name]["kind"] != kind:
            raise ValueError(f"канал {name}: уже {ch[name]['kind']}, не {kind}")
        if keep:
            self._keep[name] = int(keep)

    def put(self, name, value, step=0, t=None, turn=None, kind="auto", unit="", labels=None, axes=None, keep=None,
            **extra):
        ch = (self.manifest.get("channels") or {}).get(name)
        k = ch["kind"] if ch else (infer_kind(value) if kind == "auto" else kind)
        if ch is None:
            self.declare(name, k, unit, labels, axes, keep=keep)
        b = self._buf.setdefault(name, ChannelBuffer(self.manifest["channels"][name]))
        b.add(normalize(k, value, **extra), step, t, turn)
        if name in self._keep:
            b.trim(self._keep[name])
        self.manifest["channels"][name]["n"] = len(b)

    def record(self, name, step, value, t=None, turn=None):
        from . import addresses as AD
        self.put(AD.canonical(name) if AD.is_address(name) else name, value, step=step, t=t, turn=turn)

    def event(self, name, step=None, t=None, **fields):
        self._events.append(dict(name=name, step=step, t=t, **fields))

    def artifact(self, name, arrays, meta=""):
        out = {}
        for k, v in arrays.items():
            if isinstance(v, dict):                              # вложенный словарь (напр. спектр) — плоско, как Run
                for k2, v2 in v.items():
                    out[f"{k}.{k2}"] = np.asarray(v2)
            elif v is not None:
                out[k] = np.asarray(v)
        self._art[name] = out
        self.manifest.setdefault("artifacts", {})[name] = {"path": None, "meta": str(meta)}
        return name

    def attach(self, filename, data, meta=""):
        self._files[filename] = bytes(data)
        self.manifest.setdefault("artifacts", {})[filename] = {"path": None, "meta": str(meta), "file": True,
                                                               "bytes": len(data)}
        return filename

    def log(self, msg):
        from .run import _now
        self._logs.append(f"{_now()}  {msg}")

    def flush(self):
        pass

    def finish(self, status="done", note=None):
        from .run import _now
        self.manifest["status"] = status
        self.manifest["finished"] = _now()
        if note is not None:
            self.manifest["note"] = note
        self.writable = False
        return self

    def channels(self):
        return dict(self.manifest.get("channels") or {})

    def names(self):
        return sorted(self.channels())

    def channel(self, name):
        b = self._buf[name]
        snap = ChannelBuffer(b.info)
        snap.step, snap.t, snap.turn = list(b.step), list(b.t), list(b.turn)
        snap.fields = {k: list(v) for k, v in b.fields.items()}
        return snap.take()

    def series(self, name):
        from . import addresses as AD
        key = name if name in self.channels() else (AD.canonical(name) if AD.is_address(name) else name)
        c = self.channel(key)
        return c["step"], c["t"], c["value"]

    def events(self):
        return list(self._events)

    def logs(self):
        return list(self._logs)

    def load_artifact(self, name):
        return dict(self._art[name])

    def files(self):
        return dict(self._files)

    def save(self, path: str):
        """В папку (Run) или один файл .h5 (H5Run) — без потерь."""
        return export(self, path)

    def __repr__(self):
        return f"MemoryRun({self.run_id}, {self.status}, каналов {len(self.channels())})"


# ---------------------------------------------------------------------------------------------- открытие и перенос
def is_h5_path(path: str) -> bool:
    return str(path).lower().endswith((".h5", ".hdf5"))


def create(target=None, **kw):
    """Новая запись: None — память; путь .h5/.hdf5 — один файл; иной путь — папка (Run в этой папке)."""
    if target is None:
        return MemoryRun.create(**kw)
    if is_h5_path(target):
        return H5Run.create(target, **kw)
    from .run import Run
    return Run.create(kw.pop("kind", "script"), path=target, **kw)


def open_recording(path_or_id: str, root: Optional[str] = None):
    """Запись на чтение: .h5 — H5Run; папка или run_id — Run."""
    if is_h5_path(path_or_id):
        return H5Run.open(path_or_id)
    from .run import Run
    return Run.open(path_or_id, root=root)


def export(src, dest: str, overwrite: bool = False):
    """Перенос записи без потерь: папка ↔ .h5 ↔ память → dest (путь .h5 — файл, иначе папка). Возврат новой записи
    (на чтение)."""
    from .run import Run
    man = dict(src.manifest)
    if is_h5_path(dest):
        dst = H5Run.create(dest, kind=man.get("kind", "script"), overwrite=overwrite, run_id=man["run_id"])
    else:
        dst = Run.create(man.get("kind", "script"), path=dest, run_id=man["run_id"])
    keep = {k: man[k] for k in ("source", "note", "started", "seed", "machine", "config", "provenance", "code")
            if k in man}
    dst.manifest.update(keep)
    for name, info in src.channels().items():
        c = src.channel(name)
        dst.declare(name, info["kind"], info.get("unit", ""), info.get("labels"), info.get("axes"),
                    info.get("note", ""))
        n = len(c["step"])
        for i in range(n):
            fields = {}
            for k, v in c.items():
                if k in ("step", "t", "turn") or k.startswith("len_"):
                    continue
                a = v[i]
                ln = c.get("len_" + k)
                if ln is not None:
                    a = a[:int(ln[i])]
                fields[k] = a
            val = fields.pop("value")
            if info["kind"] == "spectrum":
                val = (fields.pop("x"), val)
            elif info["kind"] == "histogram":
                val = (val, fields.pop("x"))
            dst.put(name, val, step=int(c["step"][i]), t=float(c["t"][i]), turn=int(c["turn"][i]),
                    kind=info["kind"], **fields)
    for e in src.events():
        e = dict(e)
        dst.event(e.pop("name", ""), step=e.pop("step", None), t=e.pop("t", None), **e)
    arts = src.manifest.get("artifacts") or {}
    files = src.files() if hasattr(src, "files") else {}
    for name, a in arts.items():
        if a.get("file"):
            data = files.get(name) or files.get(_h5name(name))
            if data is None and getattr(src, "path", None) and a.get("path") and not getattr(src, "is_h5", False):
                with open(os.path.join(src.path, a["path"]), "rb") as fh:
                    data = fh.read()
            if data is not None:
                dst.attach(name, data, a.get("meta", ""))
        else:
            dst.artifact(name, src.load_artifact(name), a.get("meta", ""))
    for line in (src.logs() if hasattr(src, "logs") else []):
        dst.log(line)
    dst.finish(man.get("status") if man.get("status") in ("done", "stopped", "failed") else "done",
               note=man.get("note"))
    return open_recording(dest) if is_h5_path(dest) else Run.open(dest)
