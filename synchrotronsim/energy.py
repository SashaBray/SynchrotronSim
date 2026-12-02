# -*- coding: utf-8 -*-
"""Опорная энергия в смысле ядра SynchrotronSim: design_mev (и всякая «энергия» опыта, программы подъёма, паспорта)
— это ИМПУЛЬС p0·c, МэВ (ядро: pc = design·(1+δ), β(δ) = pc/√(pc² + m²), удар ВЧ и краба нормирован на p0c, δ —
отклонение импульса). Отсюда — полная энергия, γ, β, Bρ; формулам, выведенным для β ≈ 1 с «E» при δ, — β²E = p0c·β
(точная величина для δ = Δp/p). У MAD-X energy — полная энергия (MAD-X: pc=…), у pyAT Energy — тоже полная; elegant
p_central_mev — импульс, как у ядра. Разница E и p0c — m²/2E² (4·10⁻⁹ при 6 ГэВ, 5·10⁻⁵ при 50 МэВ).
Все функции принимают числа или массивы numpy; particle — частица (synchrotronsim.particles: имя, Particle; None —
электрон), её масса вместо m_e; brho — ещё и |q|."""
from __future__ import annotations

import numpy as np

MC2_MEV = 0.51099895069           # энергия покоя электрона, МэВ (как ядро)
C_LIGHT = 299792458.0


def _m(particle):
    if particle is None:
        return MC2_MEV
    from . import particles as _pt
    return _pt.get(particle).mass_mev


def total_energy(pc_mev, particle=None):
    """Полная энергия E = √(p0c² + m²), МэВ."""
    m = _m(particle)
    p = np.asarray(pc_mev, float)
    r = np.sqrt(p * p + m * m)
    return float(r) if r.ndim == 0 else r


def gamma(pc_mev, particle=None):
    """γ = E/mc² = √(p0c² + m²)/m (та же арифметика, что ядро и matrix_tracker._design_gamma)."""
    m = _m(particle)
    p = np.asarray(pc_mev, float)
    r = np.sqrt(p * p + m * m) / m
    return float(r) if r.ndim == 0 else r


def beta(pc_mev, particle=None):
    """β = pc/E."""
    m = _m(particle)
    p = np.asarray(pc_mev, float)
    r = p / np.sqrt(p * p + m * m)
    return float(r) if r.ndim == 0 else r


def beta2E(pc_mev, particle=None):
    """β²E = p0c·β, МэВ — вместо «E» в формулах с δ = Δp/p (νs, сепаратриса, η-движение), выведенных при β ≈ 1."""
    m = _m(particle)
    p = np.asarray(pc_mev, float)
    r = p * p / np.sqrt(p * p + m * m)
    return float(r) if r.ndim == 0 else r


def brho(pc_mev, particle=None):
    """Магнитная жёсткость Bρ = p0c/(|q|·ec), Т·м."""
    p = np.asarray(pc_mev, float)
    q = 1.0
    if particle is not None:
        from . import particles as _pt
        q = abs(_pt.get(particle).charge)
    r = p * 1e6 / C_LIGHT if q == 1.0 else p * 1e6 / (C_LIGHT * q)
    return float(r) if r.ndim == 0 else r


def pc_of_total(E_mev, particle=None):
    """p0c по полной энергии E (MAD-X energy, pyAT Energy), МэВ."""
    m = _m(particle)
    E = np.asarray(E_mev, float)
    r = np.sqrt(E * E - m * m)
    return float(r) if r.ndim == 0 else r


def gamma_t(alphac):
    """Критическая энергия (переход): γₜ = 1/√αc (αc > 0; при αc ≤ 0 перехода нет — inf)."""
    a = np.asarray(alphac, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(a > 0, 1.0 / np.sqrt(np.where(a > 0, a, 1.0)), np.inf)
    return float(r) if r.ndim == 0 else r


def slip_factor(alphac, pc_mev, particle=None, alpha1=0.0, delta=0.0):
    """Коэффициент скольжения η(δ) = (ΔT/T)/δ — относительное изменение периода обращения на единицу δ = Δp/p.
    Расширение орбиты ΔC/C = αc·δ + α1·δ² ⇒ ΔT/T = η0·δ + η1·δ² + …, η0 = αc − 1/γ²,
    η1 = α1 − η0/γ² + 3β²/(2γ²) (вывод из T ∝ C/β; S. Y. Lee, «Accelerator Physics», §3.II). Возврат η0 + η1·δ.
    Ниже перехода (γ < γₜ) η0 < 0: устойчивая фаза ВЧ на подъёме синуса."""
    g = gamma(pc_mev, particle)
    b2 = 1.0 - 1.0 / (g * g)
    eta0 = np.asarray(alphac, float) - 1.0 / (g * g)
    eta1 = np.asarray(alpha1, float) - eta0 / (g * g) + 1.5 * b2 / (g * g)
    r = eta0 + eta1 * np.asarray(delta, float)
    return float(r) if np.ndim(r) == 0 else r


def transition_pc(alphac, particle=None):
    """Опорный импульс p0c (МэВ) на переходе: γ = γₜ ⇒ p0c = m·√(γₜ² − 1). αc ≤ 0 — nan (перехода нет)."""
    gt = gamma_t(alphac)
    m = _m(particle)
    r = np.where(np.isfinite(gt), m * np.sqrt(np.maximum(np.asarray(gt) ** 2 - 1.0, 0.0)), np.nan)
    return float(r) if np.ndim(r) == 0 else r
