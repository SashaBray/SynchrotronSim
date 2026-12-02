# -*- coding: utf-8 -*-
"""Текстовая форма документов (TOML): опыт файлом, который удобно писать и читать руками — наш ответ на `.ele`.

Чтение — стандартный `tomllib`; запись — здесь (зависимостей нет). Пишется ровно то, что `to_dict` документа, и
читается обратно без потерь: числа — repr (float точен до бита, inf/nan — как TOML), строки — экранированием JSON
(совместимо с базовыми строками TOML), словари верхнего уровня — разделы `[имя]`, списки словарей — `[[имя]]`,
вложенные словари — встроенные таблицы `{…}`. В TOML нет null: ключ со значением None не пишется (при чтении
вернётся умолчание поля), а там, где None значим (свободные словари: аргументы plant'а, законы шума), его ключи
перечисляются в служебном `_none = [...]` и восстанавливаются.
"""
from __future__ import annotations

import json
import math
import re
from typing import Any, Dict, Iterable, List

_BARE = re.compile(r"^[A-Za-z0-9_-]+$")
NONE_KEY = "_none"


def _key(k) -> str:
    k = str(k)
    return k if _BARE.match(k) else json.dumps(k, ensure_ascii=False)


def _scalar(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if math.isnan(v):
            return "nan"
        if math.isinf(v):
            return "inf" if v > 0 else "-inf"
        return repr(v)
    if isinstance(v, str):
        return json.dumps(v, ensure_ascii=False)
    raise TypeError(f"TOML: значение типа {type(v).__name__} не записывается ({v!r})")


def _value(v, keep_none: bool) -> str:
    if isinstance(v, dict):
        return _inline(v, keep_none)
    if isinstance(v, (list, tuple)):
        if any(x is None for x in v):
            raise TypeError("TOML: None внутри списка не записывается")
        return "[" + ", ".join(_value(x, keep_none) for x in v) + "]"
    return _scalar(v)


def _inline(d: Dict[str, Any], keep_none: bool) -> str:
    items = [f"{_key(k)} = {_value(v, keep_none)}" for k, v in d.items() if v is not None]
    nones = [k for k, v in d.items() if v is None]
    if nones and keep_none:
        items.append(f"{NONE_KEY} = " + _value([str(k) for k in nones], False))
    return "{" + ", ".join(items) + "}"


def _table_body(d: Dict[str, Any], keep_none: bool, sub=None) -> List[str]:
    """sub(ключ) → bool — сохранять ли None внутри значения этого ключа (путь «строки.ключ» в keep_none)."""
    out = []
    for k, v in d.items():
        if v is None:
            continue
        out.append(f"{_key(k)} = {_value(v, keep_none or (sub is not None and sub(k)))}")
    nones = [k for k, v in d.items() if v is None]
    if nones and keep_none:
        out.append(f"{NONE_KEY} = " + _value([str(k) for k in nones], False))
    return out


def dumps(d: Dict[str, Any], header: str = "", keep_none: Iterable[str] = ()) -> str:
    """Словарь документа → текст TOML. keep_none — пути разделов («plant.kwargs», «noise»), где None сохраняется
    служебным `_none` (у остальных None опускается — при чтении вернётся умолчание поля)."""
    keep = set(keep_none)
    keeps = lambda path: any(path == p or path.startswith(p + ".") for p in keep)
    lines = [f"# {l}" if l else "#" for l in header.splitlines()] if header else []
    is_rows = lambda v: isinstance(v, list) and v and all(isinstance(x, dict) for x in v)
    if lines:
        lines.append("")
    lines += _table_body({k: v for k, v in d.items() if not isinstance(v, dict) and not is_rows(v)}, False)

    def section(path: str, v: Dict[str, Any]):
        lines.append("")
        lines.append(f"[{path}]")
        lines.extend(_table_body({k: x for k, x in v.items() if not isinstance(x, dict)}, keeps(path)))
        for k, x in v.items():
            if isinstance(x, dict):
                section(f"{path}.{_key(k)}", x)

    for k, v in d.items():
        if isinstance(v, dict):
            section(_key(k), v)
        elif is_rows(v):
            for x in v:
                lines.append("")
                lines.append(f"[[{_key(k)}]]")
                lines.extend(_table_body(x, keeps(str(k)), sub=lambda kk, k=k: keeps(f"{k}.{kk}")))
    return "\n".join(lines) + "\n"


def restore_none(d):
    """Обратить служебный `_none` (рекурсивно): ключи из списка — со значением None."""
    if isinstance(d, dict):
        out = {k: restore_none(v) for k, v in d.items() if k != NONE_KEY}
        for k in d.get(NONE_KEY, ()):
            out[k] = None
        return out
    if isinstance(d, list):
        return [restore_none(x) for x in d]
    return d


def loads(text: str) -> Dict[str, Any]:
    import tomllib
    return restore_none(tomllib.loads(text))
