# -*- coding: utf-8 -*-
"""JSON-форма сетевых сообщений SynchrotronSim — для клиентов из любой среды (MATLAB, Julia, C#, браузер, curl).

Двоичный `synchrotronsim.wire` (JSON-заголовок + двоичные вложения) остаётся основным форматом между частями
SynchrotronSim: массивы идут как есть. Здесь — то же самое ЦЕЛИКОМ в JSON (UTF-8), с теми же метками:

    массив numpy   {"$nd": ["<f8", [N, 6], "<base64 байтов C-порядка>"]}   (arrays="b64", по умолчанию)
                   или вложенные списки [[…], …] с null на месте NaN          (arrays="list" — проще читать,
                                                                             но в ~10–20 раз дороже на больших)
    байты          {"$b": "<base64>"}
    кортеж         {"$t": [...]}
    NaN, ±inf      {"$f": "nan" | "inf" | "-inf"}   (в arrays="list" внутри массивов — null)
    словарь с нестроковыми ключами  {"$m": [[k, v], …]}

На входе принимаются и метки, и обычные вложенные списки чисел (их приводит к массиву сама операция). Замер
(48 МБ координат): двоичный — 25/33 мс на упаковку/разбор, JSON+base64 — 0,7/0,5 с, JSON-списки — 17/12 с; сам
трекинг таких объёмов — секунды и больше, поэтому для внешних клиентов JSON+base64 по умолчанию не тормозит счёт.
"""
from __future__ import annotations

import base64
import json
import math
from typing import Any

import numpy as np

CONTENT_TYPE = "application/json"


def _num(x: float):
    if math.isnan(x):
        return {"$f": "nan"}
    if math.isinf(x):
        return {"$f": "inf" if x > 0 else "-inf"}
    return x


def _list(a: np.ndarray):
    if a.dtype.kind in "fc":
        if a.dtype.kind == "c":
            raise TypeError("jsonwire: комплексный массив в режиме list — используйте arrays='b64'")
        b = a.astype(object)
        b[~np.isfinite(a)] = None
        return b.tolist()
    return a.tolist()


def to_jsonable(obj: Any, arrays: str = "b64") -> Any:
    """Объект → структура для json.dumps (метки см. шапку). arrays: "b64" | "list"."""
    if arrays not in ("b64", "list"):
        raise ValueError("arrays: b64 | list")

    def enc(o):
        if o is None or isinstance(o, (bool, str)):
            return o
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, (int, np.integer)):
            return int(o)
        if isinstance(o, (float, np.floating)):
            return _num(float(o))
        if isinstance(o, np.ndarray):
            if o.dtype.kind in "OUS":
                return [enc(x) for x in o.tolist()] if o.ndim else enc(o.item())
            if arrays == "list":
                return _list(o)
            a = np.ascontiguousarray(o)
            return {"$nd": [a.dtype.str, list(a.shape), base64.b64encode(a.tobytes()).decode("ascii")]}
        if isinstance(o, (bytes, bytearray, memoryview)):
            return {"$b": base64.b64encode(bytes(o)).decode("ascii")}
        if isinstance(o, tuple):
            return {"$t": [enc(x) for x in o]}
        if isinstance(o, (list, set, frozenset)):
            return [enc(x) for x in o]
        if isinstance(o, dict):
            if all(isinstance(k, str) for k in o):
                return {k: enc(v) for k, v in o.items()}
            return {"$m": [[enc(k), enc(v)] for k, v in o.items()]}
        if hasattr(o, "__dataclass_fields__"):
            from dataclasses import fields
            return {f.name: enc(getattr(o, f.name)) for f in fields(o)}
        raise TypeError(f"jsonwire: неподдержанный тип {type(o).__name__}")

    return enc(obj)


def from_jsonable(obj: Any) -> Any:
    """Структура после json.loads → объекты (массивы numpy по меткам $nd; списки остаются списками)."""
    if isinstance(obj, list):
        return [from_jsonable(x) for x in obj]
    if isinstance(obj, dict):
        if len(obj) == 1:
            (k, v), = obj.items()
            if k == "$nd":
                dt, shape, data = v
                if isinstance(data, str):
                    return np.frombuffer(base64.b64decode(data), dtype=np.dtype(dt)).reshape(shape).copy()
                return np.asarray(data, dtype=np.dtype(dt)).reshape(shape)
            if k == "$b":
                return base64.b64decode(v)
            if k == "$t":
                return tuple(from_jsonable(x) for x in v)
            if k == "$f":
                return float(v)
            if k == "$m":
                return {_hashable(from_jsonable(a)): from_jsonable(b) for a, b in v}
        return {k: from_jsonable(v) for k, v in obj.items()}
    return obj


def _hashable(x):
    return tuple(_hashable(v) for v in x) if isinstance(x, list) else x


def dumps(obj: Any, arrays: str = "b64") -> bytes:
    return json.dumps(to_jsonable(obj, arrays), ensure_ascii=False, allow_nan=False,
                      separators=(",", ":")).encode("utf-8")


def loads(data: bytes) -> Any:
    return from_jsonable(json.loads(data.decode("utf-8") if isinstance(data, (bytes, bytearray)) else data))


def array(v, dtype=float, ndim=None, name="массив") -> np.ndarray:
    """Вход операции → numpy: массив по метке или вложенные списки (null → NaN)."""
    a = v.astype(dtype, copy=False) if isinstance(v, np.ndarray) else np.array(_nulls(v), dtype=dtype)
    if ndim is not None and a.ndim != ndim:
        if ndim == 2 and a.ndim == 1:
            a = a.reshape(1, -1)
        else:
            raise ValueError(f"{name}: ожидалась размерность {ndim}, получено {a.ndim}")
    return a


def _nulls(v):
    if isinstance(v, list):
        return [_nulls(x) for x in v]
    return np.nan if v is None else v
