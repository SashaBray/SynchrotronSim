# -*- coding: utf-8 -*-
"""Планы опытов в пространстве переменных VOCS: случайный, латинский гиперкуб, последовательность Соболя
(scipy.stats.qmc, со скремблированием), сетка. Возврат — матрица значений (n, n_var) в границах VOCS."""
from __future__ import annotations

import itertools

import numpy as np


def unit_sample(n: int, dim: int, method: str = "sobol", seed: int = 0) -> np.ndarray:
    """n точек в [0, 1]^dim."""
    method = method.lower()
    if n <= 0:
        return np.zeros((0, dim))
    if method == "random":
        return np.random.default_rng(seed).random((n, dim))
    from scipy.stats import qmc
    if method == "lhs":
        return qmc.LatinHypercube(d=dim, seed=seed).random(n)
    if method == "sobol":
        s = qmc.Sobol(d=dim, scramble=True, seed=seed)
        m = int(np.ceil(np.log2(max(n, 1))))
        return s.random_base2(m)[:n]                       # степень двойки — баланс; лишние отбрасываются
    if method == "grid":
        k = max(2, int(round(n ** (1.0 / dim))))
        ax = np.linspace(0.0, 1.0, k)
        return np.array(list(itertools.product(*[ax] * dim)), float)
    raise ValueError(f"план {method!r}: допустимы random, lhs, sobol, grid")


def sample(vocs, n: int, method: str = "sobol", seed: int = 0, include_center: bool = False) -> np.ndarray:
    """План в границах VOCS (n, n_var); include_center — первой строкой центр области (часто — проектная точка)."""
    U = unit_sample(n, vocs.n_var, method, seed)
    if include_center:
        U = np.vstack([np.full((1, vocs.n_var), 0.5), U])
    return vocs.from_unit(U)
