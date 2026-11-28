# -*- coding: utf-8 -*-
"""Мосты к внешним драйверам. Библиотеки не обязательны: импорт — при вызове, без установки — понятная ошибка.

    xopt_vocs(vocs), xopt_evaluator(ev)  → xopt.VOCS / xopt.Evaluator (Xopt и среда Badger строятся на них)
    pymoo_problem(ev)                    → pymoo Problem (NSGA-II/III, MOEA/D из pymoo; оценка пачкой — пул ev)
    salib_problem(vocs)                  → словарь problem SALib (библиотека для этого не нужна)

Встроенные драйверы (nsga2, sensitivity, bo, surrogate) дают то же без внешних пакетов; мосты — чтобы
сравнивать с эталонными реализациями и подключать SynchrotronSim к чужим конвейерам без переписывания.
"""
from __future__ import annotations

from typing import Any, Dict

import numpy as np


def _need(mod: str, pip: str):
    import importlib
    try:
        return importlib.import_module(mod)
    except ImportError as e:
        raise ImportError(f"нужен пакет {pip} (pip install {pip}); встроенная замена — synchrotronsim.drivers") from e


def salib_problem(vocs) -> Dict[str, Any]:
    return vocs.salib_problem()


def xopt_vocs(vocs):
    xopt = _need("xopt", "xopt")
    return xopt.VOCS(**vocs.to_dict())


def xopt_evaluator(evaluator, **kw):
    """xopt.Evaluator поверх нашего оценщика (одна оценка за вызов; журнал и кэш — наши)."""
    xopt = _need("xopt", "xopt")
    return xopt.Evaluator(function=evaluator.as_function(), **kw)


def pymoo_problem(evaluator, vocs=None):
    """Задача pymoo: F — цели (к минимизации), G — ограничения g ≤ 0; пачка оценивается пулом оценщика."""
    _need("pymoo", "pymoo")
    from pymoo.core.problem import Problem
    v = vocs or evaluator.vocs
    if v is None:
        raise ValueError("pymoo_problem: нужен vocs")
    b = v.bounds

    class _P(Problem):
        def __init__(self):
            super().__init__(n_var=v.n_var, n_obj=len(v.objectives), n_ieq_constr=len(v.constraints),
                             xl=b[:, 0], xu=b[:, 1])

        def _evaluate(self, X, out, *args, **kwargs):
            recs = evaluator.evaluate_many(v.inputs(np.asarray(X, float)))
            F = v.objective_matrix(recs)
            out["F"] = np.where(np.isfinite(F), F, 1e30)
            if v.constraints:
                G = v.constraint_matrix(recs)
                out["G"] = np.where(np.isfinite(G), G, 1e30)
    return _P()
