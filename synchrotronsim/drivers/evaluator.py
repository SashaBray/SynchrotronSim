# -*- coding: utf-8 -*-
"""Единый оценщик для драйверов: функция «словарь входов → словарь выходов» (интерфейс Xopt) плюс то, что нужно
длинным опытам на кольце: пул процессов с однопоточным BLAS, журнал каждой оценки (JSONL) с возобновлением,
ошибки как данные (точка без значения, а не обрыв прогона), время оценки.

    ev = Evaluator(f)                                   # f(inputs) -> outputs, в этом процессе
    ev = Evaluator(f, setup=build, setup_args=(spec,), workers=12, journal="run.jsonl")
    #   build(spec) один раз в каждом рабочем процессе → ctx; f(inputs, ctx) -> outputs
    rows = ev.evaluate_many([{"x": 0.1}, {"x": 0.2}])   # порядок входов сохраняется

Запись оценки = входы + выходы + служебные поля: `_id` (номер в журнале), `_runtime` [с], `_error` (bool),
`_error_str`, `_key` (канонический ключ входов — по нему возобновление берёт готовое из журнала).
Повторный запуск с тем же журналом не пересчитывает уже оценённые входы: драйверы со своим зерном ГСЧ
выдают ту же последовательность точек, поэтому прерванный прогон продолжается с места обрыва.

Функция и setup должны быть уровня модуля (их передают в рабочие процессы через pickle, Windows — spawn).
"""
from __future__ import annotations

import csv
import json
import math
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence

import numpy as np

_THREAD_VARS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
_W: Dict[str, Any] = {}                                   # рабочий процесс: функция, контекст


def jsonable(v):
    """numpy/кортежи → JSON (NaN/inf остаются числами Python: модуль json пишет их как NaN/Infinity)."""
    if isinstance(v, dict):
        return {str(k): jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [jsonable(x) for x in v]
    if isinstance(v, np.ndarray):
        return jsonable(v.tolist())
    if isinstance(v, (np.bool_,)):
        return bool(v)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.floating):
        return float(v)
    return v


def input_key(inputs: Mapping[str, Any]) -> str:
    """Канонический ключ входов: JSON с сортировкой ключей; числа — repr (точно, без округления)."""
    return json.dumps(jsonable(dict(inputs)), sort_keys=True, ensure_ascii=False)


def _call(fn, has_ctx, ctx, inputs):
    t0 = time.perf_counter()
    try:
        out = fn(dict(inputs), ctx) if has_ctx else fn(dict(inputs))
        out = jsonable(dict(out or {}))
        err, err_s = False, ""
    except Exception as e:                                 # ошибка оценки — данные, не обрыв прогона
        out = {}
        err, err_s = True, f"{type(e).__name__}: {e}"
        tb = traceback.format_exc(limit=6)
        out["_traceback"] = tb[-2000:]
    rec = dict(jsonable(dict(inputs)))
    rec.update(out)
    rec.update(_runtime=time.perf_counter() - t0, _error=err, _error_str=err_s, _worker=os.getpid())
    return rec


def _w_init(fn, setup, setup_args):
    _W["fn"] = fn
    _W["has_ctx"] = setup is not None
    _W["ctx"] = setup(*setup_args) if setup is not None else None


def _w_run(inputs):
    return _call(_W["fn"], _W["has_ctx"], _W["ctx"], inputs)


class Evaluator:
    def __init__(self, function: Callable, vocs=None, *, setup: Optional[Callable] = None,
                 setup_args: Sequence[Any] = (), workers: int = 1, journal: Optional[str] = None,
                 resume: bool = True, on_result: Optional[Callable] = None, label: str = ""):
        self.function = function
        self.vocs = vocs
        self.setup, self.setup_args = setup, tuple(setup_args)
        self.workers = max(1, int(workers))
        self.journal = journal
        self.on_result = on_result
        self.label = label
        self.history: List[Dict[str, Any]] = []
        self._cache: Dict[str, Dict[str, Any]] = {}
        self._ctx = None
        self._ctx_ready = False
        self._pool: Optional[ProcessPoolExecutor] = None
        self._env_saved: Dict[str, Optional[str]] = {}
        self.n_cached = 0
        if journal and resume and os.path.exists(journal):
            for rec in read_journal(journal):
                k = rec.get("_key")
                if k is not None and not rec.get("_error"):
                    self._cache[k] = rec
                self.history.append(rec)

    # ---- жизненный цикл ----------------------------------------------------------------------------------
    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    def close(self):
        if self._pool is not None:
            self._pool.shutdown(wait=True, cancel_futures=True)
            self._pool = None
        for k, v in self._env_saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        self._env_saved = {}

    def _local_ctx(self):
        if not self._ctx_ready:
            self._ctx = self.setup(*self.setup_args) if self.setup is not None else None
            self._ctx_ready = True
        return self._ctx

    def _get_pool(self):
        if self._pool is None:
            for k in _THREAD_VARS:                         # дочерние процессы — однопоточный BLAS (память, зависания)
                if k not in self._env_saved:
                    self._env_saved[k] = os.environ.get(k)
                os.environ[k] = "1"
            self._pool = ProcessPoolExecutor(self.workers, initializer=_w_init,
                                             initargs=(self.function, self.setup, self.setup_args))
        return self._pool

    # ---- оценка ------------------------------------------------------------------------------------------
    def evaluate(self, inputs: Mapping[str, Any]) -> Dict[str, Any]:
        return self.evaluate_many([inputs])[0]

    def evaluate_matrix(self, X) -> List[Dict[str, Any]]:
        """Матрица переменных vocs (n, n_var) → записи (нужен vocs)."""
        if self.vocs is None:
            raise ValueError("Evaluator.evaluate_matrix: нет vocs")
        return self.evaluate_many(self.vocs.inputs(X))

    def evaluate_many(self, inputs: Iterable[Mapping[str, Any]]) -> List[Dict[str, Any]]:
        inputs = [dict(i) for i in inputs]
        keys = [input_key(i) for i in inputs]
        out: List[Optional[Dict[str, Any]]] = [None] * len(inputs)
        todo: Dict[str, List[int]] = {}
        for i, k in enumerate(keys):
            if k in self._cache:
                out[i] = self._cache[k]
                self.n_cached += 1
            else:
                todo.setdefault(k, []).append(i)         # одинаковые входы в одной пачке — одна оценка
        uniq = [(k, inputs[ix[0]]) for k, ix in todo.items()]
        total, done = len(uniq), 0
        if self.workers <= 1:
            ctx = self._local_ctx()
            for k, inp in uniq:
                rec = _call(self.function, self.setup is not None, ctx, inp)
                done += 1
                self._accept(k, rec, todo[k], out, done, total)
        else:
            pending = list(uniq)
            while pending:
                pool = self._get_pool()
                futs = {pool.submit(_w_run, inp): (k, inp) for k, inp in pending}
                pending = []
                broken = False
                for f in as_completed(futs):
                    k, inp = futs[f]
                    try:
                        rec = f.result()
                    except BrokenProcessPool:
                        broken = True
                        rec = dict(jsonable(inp))
                        rec.update(_runtime=float("nan"), _error=True,
                                   _error_str="BrokenProcessPool: рабочий процесс завершился аварийно",
                                   _worker=-1)
                    except Exception as e:
                        rec = dict(jsonable(inp))
                        rec.update(_runtime=float("nan"), _error=True, _error_str=f"{type(e).__name__}: {e}",
                                   _worker=-1)
                    done += 1
                    self._accept(k, rec, todo[k], out, done, total)
                if broken:                                 # пул сломан — следующий вызов строит новый
                    try:
                        self._pool.shutdown(wait=False, cancel_futures=True)
                    finally:
                        self._pool = None
        return out  # type: ignore[return-value]

    def _accept(self, key, rec, idx, out, done, total):
        rec["_key"] = key
        rec["_id"] = len(self.history)
        if self.label:
            rec["_label"] = self.label
        self.history.append(rec)
        if not rec.get("_error"):
            self._cache[key] = rec
        if self.journal:
            os.makedirs(os.path.dirname(os.path.abspath(self.journal)), exist_ok=True)
            with open(self.journal, "a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
        for i in idx:
            out[i] = rec
        if self.on_result is not None:
            self.on_result(rec, done, total)

    # ---- интерфейс Xopt ----------------------------------------------------------------------------------
    def as_function(self) -> Callable[[Dict[str, Any]], Dict[str, Any]]:
        """Функция одной оценки для внешних драйверов (Xopt Evaluator): ошибка оценки → исключение (Xopt запишет
        xopt_error); выходы — без служебных полей."""
        def f(inputs: Dict[str, Any]) -> Dict[str, Any]:
            rec = self.evaluate(inputs)
            if rec.get("_error"):
                raise RuntimeError(rec.get("_error_str") or "ошибка оценки")
            return {k: v for k, v in rec.items() if not k.startswith("_") and k not in inputs}
        return f


def read_journal(path: str) -> List[Dict[str, Any]]:
    """Записи журнала JSONL (битая последняя строка — прерванная запись — пропускается)."""
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                out.append(json.loads(line))
            except json.JSONDecodeError:
                continue
    return out


def write_csv(rows: Sequence[Mapping[str, Any]], path: str, excel: bool = True,
              columns: Optional[Sequence[str]] = None) -> str:
    """Таблица записей. excel=True — для просмотра (русский Excel: «;», десятичная запятая, utf-8-sig);
    excel=False — машинная (запятая-разделитель, точка). Служебные _key/_traceback не пишутся."""
    if columns is None:
        columns = []
        for r in rows:
            for k in r:
                if k not in columns and k not in ("_key", "_traceback"):
                    columns.append(k)

    def fmt(v):
        if isinstance(v, float):
            if not math.isfinite(v):
                return "" if math.isnan(v) else str(v)
            s = repr(v)
            return s.replace(".", ",") if excel else s
        if isinstance(v, (list, dict)):
            return json.dumps(v, ensure_ascii=False)
        return "" if v is None else str(v)

    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig" if excel else "utf-8") as fh:
        w = csv.writer(fh, delimiter=";" if excel else ",")
        w.writerow(columns)
        for r in rows:
            w.writerow([fmt(r.get(c)) for c in columns])
    return path
