# -*- coding: utf-8 -*-
"""Опорная энергия в смысле ядра SynchrotronSim: design_mev (и всякая «энергия» опыта, программы подъёма, паспорта)
— это ИМПУЛЬС p0·c, МэВ (ядро: pc = design·(1+δ), β(δ) = pc/√(pc² + m²), удар ВЧ и краба нормирован на p0c, δ —
отклонение импульса). Отсюда — полная энергия, γ, β, Bρ; формулам, выведенным для β ≈ 1 с «E» при δ, — β²E = p0c·β
(точная величина для δ = Δp/p). У MAD-X energy — полная энергия (MAD-X: pc=…), у pyAT Energy — тоже полная; elegant
p_central_mev — импульс, как у ядра. Разница E и p0c — m²/2E² (4·10⁻⁹ при 6 ГэВ, 5·10⁻⁵ при 50 МэВ).
Все функции принимают числа или массивы numpy."""
from __future__ import annotations

import numpy as np

MC2_MEV = 0.51099895069           # энергия покоя электрона, МэВ (как ядро)
C_LIGHT = 299792458.0


def total_energy(pc_mev):
    """Полная энергия E = √(p0c² + m²), МэВ."""
    p = np.asarray(pc_mev, float)
    r = np.sqrt(p * p + MC2_MEV * MC2_MEV)
    return float(r) if r.ndim == 0 else r


def gamma(pc_mev):
    """γ = E/mc² = √(p0c² + m²)/m (та же арифметика, что ядро и matrix_tracker._design_gamma)."""
    p = np.asarray(pc_mev, float)
    r = np.sqrt(p * p + MC2_MEV * MC2_MEV) / MC2_MEV
    return float(r) if r.ndim == 0 else r


def beta(pc_mev):
    """β = pc/E."""
    p = np.asarray(pc_mev, float)
    r = p / np.sqrt(p * p + MC2_MEV * MC2_MEV)
    return float(r) if r.ndim == 0 else r


def beta2E(pc_mev):
    """β²E = p0c·β, МэВ — вместо «E» в формулах с δ = Δp/p (νs, сепаратриса, η-движение), выведенных при β ≈ 1."""
    p = np.asarray(pc_mev, float)
    r = p * p / np.sqrt(p * p + MC2_MEV * MC2_MEV)
    return float(r) if r.ndim == 0 else r


def brho(pc_mev):
    """Магнитная жёсткость Bρ = p0c/(ec), Т·м."""
    p = np.asarray(pc_mev, float)
    r = p * 1e6 / C_LIGHT
    return float(r) if r.ndim == 0 else r


def pc_of_total(E_mev):
    """p0c по полной энергии E (MAD-X energy, pyAT Energy), МэВ."""
    E = np.asarray(E_mev, float)
    r = np.sqrt(E * E - MC2_MEV * MC2_MEV)
    return float(r) if r.ndim == 0 else r
