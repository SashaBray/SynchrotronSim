# -*- coding: utf-8 -*-
"""Суррогатные модели выхода по переменным VOCS (в единичном кубе): гауссов процесс и полиномиальный хаос.

GPModel — гауссов процесс (sklearn): Матерн-5/2 с длиной по каждой переменной + белый шум; среднее и σ —
основа байесовской оптимизации (bo.py).

PCE — разложение по полиномиальному хаосу для равномерных переменных: ортонормированные полиномы Лежандра
ψ_n(ξ) = √(2n+1)·P_n(ξ), ξ = 2u − 1, мультииндексы полной степени ≤ p (или гиперболическое усечение q < 1);
коэффициенты — наименьшими квадратами (опционально гребень λ). Ошибка — leave-one-out через матрицу
проекции (точная для МНК): e_i = r_i / (1 − h_ii), относительная ε_LOO = mean(e²) / Var y. Индексы Соболя —
аналитически из коэффициентов (Sudret, RESS 93 (2008) 964): V = Σ_{α≠0} c_α², S1_i — по α только с α_i > 0,
ST_i — по всем α с α_i > 0.

SurrogateFunction — набор моделей как функция «входы → выходы» для Evaluator: на нём драйверы (NSGA-II)
ищут кандидатов дёшево, а лучшие проверяются настоящим трекингом.
"""
from __future__ import annotations

import itertools
from typing import Any, Dict, List, Mapping, Optional, Sequence

import numpy as np


# ---- гауссов процесс -----------------------------------------------------------------------------------
class GPModel:
    def __init__(self, dim: int, nu: float = 2.5, noise: bool = True, restarts: int = 2, seed: int = 0,
                 kernel=None):
        from sklearn.gaussian_process import GaussianProcessRegressor
        from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
        if kernel is None:
            kernel = ConstantKernel(1.0, (1e-3, 1e3)) * Matern(length_scale=np.full(dim, 0.3),
                                                                length_scale_bounds=(1e-2, 1e2), nu=nu)
            if noise:
                kernel = kernel + WhiteKernel(1e-4, (1e-10, 1e-1))
            self.gp = GaussianProcessRegressor(kernel=kernel, normalize_y=True, n_restarts_optimizer=restarts,
                                               random_state=seed)
        else:                                               # готовое ядро без подгонки (батч «верящего кригинга»)
            self.gp = GaussianProcessRegressor(kernel=kernel, normalize_y=True, optimizer=None)
        self.dim = dim

    def fit(self, U, y) -> "GPModel":
        import warnings
        from sklearn.exceptions import ConvergenceWarning
        U = np.atleast_2d(np.asarray(U, float))
        y = np.asarray(y, float)
        ok = np.isfinite(y)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", ConvergenceWarning)
            self.gp.fit(U[ok], y[ok])
        return self

    def predict(self, U):
        mu, sd = self.gp.predict(np.atleast_2d(np.asarray(U, float)), return_std=True)
        return mu, np.maximum(sd, 1e-12)

    def fixed(self) -> "GPModel":
        """Копия с подогнанным ядром без повторной подгонки гиперпараметров."""
        return GPModel(self.dim, kernel=self.gp.kernel_)


# ---- полиномиальный хаос -------------------------------------------------------------------------------
def multi_indices(dim: int, degree: int, q: float = 1.0) -> np.ndarray:
    """Мультииндексы α (|α|_q ≤ degree), первый — нулевой."""
    out = []
    for a in itertools.product(range(degree + 1), repeat=dim):
        if q >= 1.0:
            if sum(a) <= degree:
                out.append(a)
        elif (np.sum(np.asarray(a, float) ** q)) ** (1.0 / q) <= degree + 1e-9:
            out.append(a)
    out.sort(key=lambda a: (sum(a), a[::-1]))
    return np.array(out, int)


def legendre_table(xi: np.ndarray, degree: int) -> np.ndarray:
    """(…, degree+1): ортонормированные ψ_0…ψ_p в точках xi ∈ [−1, 1] (рекуррентность Бонне)."""
    xi = np.asarray(xi, float)
    P = np.zeros(xi.shape + (degree + 1,))
    P[..., 0] = 1.0
    if degree >= 1:
        P[..., 1] = xi
    for n in range(1, degree):
        P[..., n + 1] = ((2 * n + 1) * xi * P[..., n] - n * P[..., n - 1]) / (n + 1)
    return P * np.sqrt(2 * np.arange(degree + 1) + 1.0)


class PCE:
    def __init__(self, dim: int, degree: int = 3, q: float = 1.0, ridge: float = 0.0):
        self.dim, self.degree, self.q, self.ridge = dim, int(degree), float(q), float(ridge)
        self.alpha = multi_indices(dim, self.degree, self.q)
        self.coef: Optional[np.ndarray] = None
        self.loo: float = float("nan")
        self.n_fit = 0

    @property
    def n_terms(self) -> int:
        return len(self.alpha)

    def basis(self, U) -> np.ndarray:
        U = np.atleast_2d(np.asarray(U, float))
        T = legendre_table(2.0 * U - 1.0, self.degree)           # (n, dim, p+1)
        Psi = np.ones((len(U), self.n_terms))
        for d in range(self.dim):
            Psi *= T[:, d, :][:, self.alpha[:, d]]
        return Psi

    def fit(self, U, y) -> "PCE":
        U = np.atleast_2d(np.asarray(U, float))
        y = np.asarray(y, float)
        ok = np.isfinite(y) & np.all(np.isfinite(U), axis=1)
        U, y = U[ok], y[ok]
        if len(y) <= self.n_terms:
            raise ValueError(f"PCE: {len(y)} точек ≤ {self.n_terms} членов (степень {self.degree}, "
                             f"переменных {self.dim}) — уменьшите степень или добавьте точки")
        Psi = self.basis(U)
        A = Psi.T @ Psi + self.ridge * np.eye(self.n_terms)
        Ainv = np.linalg.pinv(A)
        self.coef = Ainv @ (Psi.T @ y)
        h = np.einsum("ij,jk,ik->i", Psi, Ainv, Psi)
        r = y - Psi @ self.coef
        e = r / np.maximum(1.0 - h, 1e-12)
        vy = float(np.var(y))
        self.loo = float(np.mean(e ** 2) / vy) if vy > 0 else float("nan")
        self.n_fit = len(y)
        return self

    def predict(self, U) -> np.ndarray:
        return self.basis(U) @ self.coef

    @property
    def mean(self) -> float:
        return float(self.coef[0])

    @property
    def variance(self) -> float:
        return float(np.sum(self.coef[1:] ** 2))

    def sobol(self) -> Dict[str, List[float]]:
        c2 = self.coef ** 2
        V = float(np.sum(c2[1:]))
        a = self.alpha
        nz = a > 0
        S1, ST = [], []
        for i in range(self.dim):
            only = nz[:, i] & (nz.sum(axis=1) == 1)
            S1.append(float(np.sum(c2[only]) / V) if V > 0 else float("nan"))
            ST.append(float(np.sum(c2[nz[:, i]]) / V) if V > 0 else float("nan"))
        return dict(S1=S1, ST=ST, var=V)


def fit_pce_auto(U, y, max_degree: int = 6, q: float = 1.0, ridge: float = 0.0) -> PCE:
    """Степень по минимуму ε_LOO среди допустимых (членов меньше, чем точек)."""
    U = np.atleast_2d(np.asarray(U, float))
    y = np.asarray(y, float)
    n = int(np.sum(np.isfinite(y)))
    best = None
    for p in range(1, max_degree + 1):
        m = PCE(U.shape[1], p, q, ridge)
        if m.n_terms >= n:
            break
        m.fit(U, y)
        if best is None or (np.isfinite(m.loo) and m.loo < best.loo):
            best = m
    if best is None:
        raise ValueError(f"PCE: мало точек ({n}) даже для степени 1")
    return best


# ---- функция из моделей --------------------------------------------------------------------------------
class SurrogateFunction:
    """Модели {выход: модель с predict(U)} как функция входов VOCS → выходов (для Evaluator)."""

    def __init__(self, vocs, models: Mapping[str, Any]):
        self.vocs = vocs
        self.models = dict(models)

    def __call__(self, inputs: Dict[str, Any]) -> Dict[str, Any]:
        X = np.array([[float(inputs[n]) for n in self.vocs.names]])
        U = self.vocs.to_unit(X)
        out = {}
        for name, m in self.models.items():
            p = m.predict(U)
            out[name] = float((p[0] if isinstance(p, tuple) else p)[0])
        return out
