# -*- coding: utf-8 -*-
"""Драйверы опытов SynchrotronSim: единая постановка (VOCS, формат Xopt), единый оценщик и встроенные
алгоритмы — многокритериальный генетический (NSGA-II), глобальная чувствительность (Соболь, Моррис),
байесовская оптимизация (в т. ч. безопасная), суррогаты (гауссов процесс, полиномиальный хаос).
Мосты к Xopt/Badger, pymoo и SALib — в `adapters`.

    from synchrotronsim.drivers import VOCS, Evaluator, NSGA2
    vocs = VOCS(variables={"a": [0, 1], "b": [0, 1]}, objectives={"f1": "MINIMIZE", "f2": "MINIMIZE"})
    with Evaluator(f, vocs, workers=8, journal="run.jsonl") as ev:
        res = NSGA2(vocs, ev, pop=32, seed=1).run(generations=20)
    res.front()

Готовые задачи на кольце (ручки секступолей/октуполей, ДА, импульсный аксептанс, время жизни Тушека) —
`synchrotronsim.drivers.ring`; командная строка — `drivers.py` в корне проекта, отчёт — `drivers_report.py`.
"""
from .vocs import VOCS, parse_constraints, parse_objectives, parse_variables  # noqa: F401
from .evaluator import Evaluator, read_journal, write_csv  # noqa: F401
from .sampling import sample, unit_sample  # noqa: F401
from .nsga2 import NSGA2, NSGA2Result, nondominated_fronts, crowding_distance, hypervolume_2d  # noqa: F401
from .sensitivity import (saltelli_design, sobol_indices, sobol_analysis, morris_design,  # noqa: F401
                          morris_indices)
from .surrogate import GPModel, PCE, fit_pce_auto, SurrogateFunction  # noqa: F401
from .bo import BayesOpt, BOResult  # noqa: F401

__all__ = ["VOCS", "Evaluator", "read_journal", "write_csv", "sample", "unit_sample", "NSGA2", "NSGA2Result",
           "nondominated_fronts", "crowding_distance", "hypervolume_2d", "saltelli_design", "sobol_indices",
           "sobol_analysis", "morris_design", "morris_indices", "GPModel", "PCE", "fit_pce_auto",
           "SurrogateFunction", "BayesOpt", "BOResult", "parse_constraints", "parse_objectives", "parse_variables"]
