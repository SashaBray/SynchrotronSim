# -*- coding: utf-8 -*-
"""Постановка задачи для драйверов — VOCS (variables, objectives, constraints, constants, observables).

Формат словаря совпадает с Xopt (`xopt.VOCS(**vocs.to_dict())`), поэтому одна постановка годится и встроенным
драйверам SynchrotronSim (`synchrotronsim.drivers`), и внешним (Xopt, Badger, pymoo, SALib — через `adapters`):

    vocs = VOCS(variables={"SD1A": [-0.2, 0.2], "OD1B": [-1.0, 0.5]},
                objectives={"da_xp": "MAXIMIZE", "ma": "MAXIMIZE"},
                constraints={"stable": ["GREATER_THAN", 0.5]})

Соглашения внутри драйверов: все цели приводятся к минимизации (MAXIMIZE → знак минус), ограничения — к виду
g ≤ 0 (LESS_THAN v: g = y − v; GREATER_THAN v: g = v − y). Отсутствующий или нечисловой выход — точка без
значения: цель +∞ и нарушение ограничения +∞ (как неудачная оценка у Xopt), а не тихий ноль.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np

OBJ_KINDS = ("MINIMIZE", "MAXIMIZE")
CON_KINDS = ("LESS_THAN", "GREATER_THAN")


def _num(v) -> float:
    """Число выхода или NaN (None, строка, булево — как число 0/1, нечисловое — NaN)."""
    if isinstance(v, bool):
        return float(v)
    try:
        x = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return x


@dataclass
class VOCS:
    variables: Dict[str, Sequence[float]]
    objectives: Dict[str, str] = field(default_factory=dict)
    constraints: Dict[str, Sequence[Any]] = field(default_factory=dict)
    constants: Dict[str, Any] = field(default_factory=dict)
    observables: List[str] = field(default_factory=list)

    def __post_init__(self):
        if not self.variables:
            raise ValueError("VOCS: нет переменных")
        v = {}
        for n, b in self.variables.items():
            lo, hi = (float(b[0]), float(b[1]))
            if not (math.isfinite(lo) and math.isfinite(hi)) or hi <= lo:
                raise ValueError(f"VOCS: переменная {n}: границы [{lo}, {hi}] — нужно lo < hi, конечные")
            v[str(n)] = [lo, hi]
        self.variables = v
        o = {}
        for n, k in self.objectives.items():
            k = str(k).upper()
            if k not in OBJ_KINDS:
                raise ValueError(f"VOCS: цель {n}: вид {k!r}, допустимы {OBJ_KINDS}")
            o[str(n)] = k
        self.objectives = o
        c = {}
        for n, spec in self.constraints.items():
            k, val = str(spec[0]).upper(), float(spec[1])
            if k not in CON_KINDS:
                raise ValueError(f"VOCS: ограничение {n}: вид {k!r}, допустимы {CON_KINDS}")
            c[str(n)] = [k, val]
        self.constraints = c
        self.observables = [str(x) for x in self.observables]

    # ---- обмен -------------------------------------------------------------------------------------------
    def to_dict(self) -> Dict[str, Any]:
        """Словарь в формате Xopt."""
        return dict(variables={n: list(b) for n, b in self.variables.items()},
                    objectives=dict(self.objectives),
                    constraints={n: list(c) for n, c in self.constraints.items()},
                    constants=dict(self.constants), observables=list(self.observables))

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> "VOCS":
        return cls(variables=dict(d["variables"]), objectives=dict(d.get("objectives") or {}),
                   constraints=dict(d.get("constraints") or {}), constants=dict(d.get("constants") or {}),
                   observables=list(d.get("observables") or []))

    # ---- переменные --------------------------------------------------------------------------------------
    @property
    def names(self) -> List[str]:
        return list(self.variables)

    @property
    def n_var(self) -> int:
        return len(self.variables)

    @property
    def bounds(self) -> np.ndarray:
        """(n_var, 2): нижние и верхние границы."""
        return np.array([self.variables[n] for n in self.names], float)

    def to_unit(self, X) -> np.ndarray:
        """Значения переменных → единичный куб [0, 1]^n."""
        b = self.bounds
        return (np.atleast_2d(np.asarray(X, float)) - b[:, 0]) / (b[:, 1] - b[:, 0])

    def from_unit(self, U) -> np.ndarray:
        b = self.bounds
        return b[:, 0] + np.atleast_2d(np.asarray(U, float)) * (b[:, 1] - b[:, 0])

    def inputs(self, X) -> List[Dict[str, Any]]:
        """Матрица переменных (n, n_var) → входы оценщика (с постоянными)."""
        X = np.atleast_2d(np.asarray(X, float))
        if X.shape[1] != self.n_var:
            raise ValueError(f"VOCS.inputs: {X.shape[1]} столбцов, переменных {self.n_var}")
        return [{**{n: float(x) for n, x in zip(self.names, row)}, **self.constants} for row in X]

    def variable_matrix(self, rows: Iterable[Mapping[str, Any]]) -> np.ndarray:
        return np.array([[_num(r.get(n)) for n in self.names] for r in rows], float).reshape(-1, self.n_var)

    def clip(self, X) -> np.ndarray:
        b = self.bounds
        return np.clip(np.atleast_2d(np.asarray(X, float)), b[:, 0], b[:, 1])

    # ---- цели и ограничения ------------------------------------------------------------------------------
    @property
    def objective_names(self) -> List[str]:
        return list(self.objectives)

    @property
    def constraint_names(self) -> List[str]:
        return list(self.constraints)

    def objective_matrix(self, rows: Iterable[Mapping[str, Any]]) -> np.ndarray:
        """(n, n_obj), все цели к минимизации; нет значения (NaN/±inf/ошибка) → +inf."""
        rows = list(rows)
        F = np.full((len(rows), len(self.objectives)), np.inf)
        for i, r in enumerate(rows):
            if r.get("_error"):
                continue
            for j, (n, k) in enumerate(self.objectives.items()):
                v = _num(r.get(n))
                if math.isfinite(v):
                    F[i, j] = -v if k == "MAXIMIZE" else v
        return F

    def constraint_matrix(self, rows: Iterable[Mapping[str, Any]]) -> np.ndarray:
        """(n, n_con): g ≤ 0 — выполнено; нет значения → +inf."""
        rows = list(rows)
        G = np.full((len(rows), len(self.constraints)), np.inf)
        for i, r in enumerate(rows):
            if r.get("_error"):
                continue
            for j, (n, (k, val)) in enumerate(self.constraints.items()):
                v = _num(r.get(n))
                if math.isfinite(v):
                    G[i, j] = v - val if k == "LESS_THAN" else val - v
        return G

    def violation(self, rows: Iterable[Mapping[str, Any]]) -> np.ndarray:
        """Суммарное нарушение ограничений Σ max(g, 0) (0 — допустима; ошибка оценки — +inf)."""
        rows = list(rows)
        cv = np.zeros(len(rows))
        if self.constraints:
            cv = np.sum(np.maximum(self.constraint_matrix(rows), 0.0), axis=1)
        err = np.array([bool(r.get("_error")) for r in rows], bool)
        cv[err] = np.inf
        return cv

    def feasible(self, rows: Iterable[Mapping[str, Any]]) -> np.ndarray:
        return self.violation(rows) <= 0.0

    # ---- SALib -------------------------------------------------------------------------------------------
    def salib_problem(self) -> Dict[str, Any]:
        """Постановка для SALib (словарь problem)."""
        return dict(num_vars=self.n_var, names=self.names, bounds=self.bounds.tolist())


def parse_objectives(text: str) -> Dict[str, str]:
    """'da_xp:max,ma:max,life' → {'da_xp': 'MAXIMIZE', 'ma': 'MAXIMIZE', 'life': 'MINIMIZE'} (без вида — min)."""
    out = {}
    for part in (text or "").split(","):
        part = part.strip()
        if not part:
            continue
        n, _, k = part.partition(":")
        k = (k or "min").strip().lower()
        out[n.strip()] = {"min": "MINIMIZE", "max": "MAXIMIZE", "minimize": "MINIMIZE",
                          "maximize": "MAXIMIZE"}[k]
    return out


def parse_constraints(text: str) -> Dict[str, List[Any]]:
    """'stable>0.5,xi_err<0.1' → {'stable': ['GREATER_THAN', 0.5], 'xi_err': ['LESS_THAN', 0.1]}."""
    out = {}
    for part in (text or "").split(","):
        part = part.strip()
        if not part:
            continue
        for op, kind in ((">", "GREATER_THAN"), ("<", "LESS_THAN")):
            if op in part:
                n, v = part.split(op, 1)
                out[n.strip()] = [kind, float(v.strip().lstrip("="))]
                break
        else:
            raise ValueError(f"ограничение {part!r}: нужно имя>число или имя<число")
    return out


def parse_variables(text: str) -> Dict[str, List[float]]:
    """'SD1A=-0.2:0.2,OD1B=-1:0.5' → {'SD1A': [-0.2, 0.2], 'OD1B': [-1.0, 0.5]}."""
    out = {}
    for part in (text or "").split(","):
        part = part.strip()
        if not part:
            continue
        n, _, rng = part.partition("=")
        lo, hi = rng.split(":")
        out[n.strip()] = [float(lo), float(hi)]
    return out
