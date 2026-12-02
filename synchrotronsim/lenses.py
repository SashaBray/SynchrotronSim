"""Линзы-пучки: сила K из физических параметров, параметр встречи ξ, замороженный пространственный заряд.

Ядро (вид элемента lens; src/lens_field.h) знает одну линзу: Δp = −K·g(τ)·(X·I_x, Y·I_y) (эллиптический гаусс; или
однородный диск / полое кольцо), K в метрах, K > 0 фокусирует (притяжение). Здесь — откуда берётся K
(частица кольца — заряд q_b в единицах e, по умолчанию электрон −1; r_e — классический радиус электрона):

  встречный пучок (N частиц заряда q_o, скорость β_o навстречу; слабый–сильный, 4D, тонкий):
      K = −2·r_e·q_b·q_o·N·(1 + β·β_o) / (γ·β·(β + β_o))            (β = β_o = 1: 2N·r_e/γ)
  электронная линза (ток I, длина L, энергия электронов → β_e; d = −1 навстречу, +1 попутно):
      K = −2·r_e·q_b·q_e·(I·L/(e·c·β_e))·(1 − d·β·β_e) / (γ·β²),  q_e = −1
  замороженный пространственный заряд (сгусток N, σz; на участке длиной ds; модуляция g(τ) = exp(−τ²/2σz²)):
      K = −2·r_e·q_b²·N·ds / (√(2π)·σz·β²·γ³)                        (всегда расталкивает)

Сверено: удар ≡ MAD-X beambeam (до 1,3·10⁻⁸ — его константы и β-множитель) и elegant BEAMBEAM (до 2,4·10⁻⁸;
elegant берёт 2N·r_e/γ и прибавляет к энергии |Δp⊥|²/2), форма — Бассетти–Эрскин (функция Фаддеевой) до 1e-15.
Силы нормированы на опорную энергию, как поля магнитов ядра: при подъёме энергии (ENERGY) не пересчитываются."""
from __future__ import annotations

import math
from typing import Optional

import numpy as np

R_E = 2.8179403262e-15          # классический радиус электрона, м
MC2_MEV = 0.51099895069         # энергия покоя электрона, МэВ
E_CH = 1.602176634e-19          # Кл
C_LIGHT = 299792458.0


def _gb(energy_mev):
    """(γ, β) по опорной энергии в смысле ядра — p0c, МэВ (design_mev: pc = design·(1+δ))."""
    bg = float(energy_mev) / MC2_MEV
    if not bg > 0.0:
        raise ValueError(f"опорный импульс {energy_mev} МэВ/c должен быть > 0")
    g = math.sqrt(1.0 + bg * bg)
    return g, bg / g


def beam_beam_K(n_particles, energy_mev, opposing_charge=+1.0, opposing_energy_mev=None, particle_charge=-1.0):
    """K встречного пучка (м): N частиц заряда opposing_charge (e), энергия встречного — opposing_energy_mev (None —
    как у кольца; масса — электронная)."""
    g, b = _gb(energy_mev)
    bo = _gb(opposing_energy_mev)[1] if opposing_energy_mev else b
    return -2.0 * R_E * particle_charge * opposing_charge * float(n_particles) * (1 + b * bo) / (g * b * (b + bo))


def electron_lens_K(current_a, length_m, e_energy_kev, energy_mev, counter=True, particle_charge=-1.0):
    """K электронной линзы (м): ток current_a (А, модуль), длина length_m, кинетическая энергия электронов e_energy_kev
    (кэВ → β_e); counter — электроны навстречу пучку (иначе попутно)."""
    g, b = _gb(energy_mev)
    ge = 1.0 + float(e_energy_kev) * 1e-3 / MC2_MEV
    be = math.sqrt(1.0 - 1.0 / (ge * ge))
    d = -1.0 if counter else 1.0
    return (-2.0 * R_E * particle_charge * (-1.0) * (abs(float(current_a)) * float(length_m) / (E_CH * C_LIGHT * be))
            * (1.0 - d * b * be) / (g * b * b))


def space_charge_K(n_particles, sigma_z, ds, energy_mev, particle_charge=-1.0):
    """Пиковое K замороженного пространственного заряда на участке ds (м) сгустка N частиц длины σz (м)."""
    g, b = _gb(energy_mev)
    return -2.0 * R_E * particle_charge ** 2 * float(n_particles) * float(ds) / (
        math.sqrt(2 * math.pi) * float(sigma_z) * b * b * g ** 3)


def tune_shift(K, beta_x, beta_y, sigma_x, sigma_y):
    """Линейный сдвиг частот от гауссовой линзы силы K (параметр встречи ξ при K встречного пучка):
    ξ_x = β_x·K / (4π·σx(σx+σy)), ξ_y = β_y·K / (4π·σy(σx+σy))."""
    return (beta_x * K / (4 * math.pi * sigma_x * (sigma_x + sigma_y)),
            beta_y * K / (4 * math.pi * sigma_y * (sigma_x + sigma_y)))


# ---------------------------------------------------------------------------------- пространственный заряд
SC_DEVICE = "SC_LENS"


def with_space_charge_slots(lat, max_ds: Optional[float] = None):
    """Решётка с местами для линз пространственного заряда: нулевая линза (вид lens, устройство SC_LENS) после каждого
    элемента с длиной; дрейфы длиннее max_ds (м) делятся на равные части с линзой между ними. Силы — нули
    (set_space_charge задаёт их по оптике); возвращает новую Lattice."""
    from . import lattice as lt
    els = []
    k = 0

    def slot():
        nonlocal k
        k += 1
        return lt.Element(f"SC{k:05d}", "lens", 0.0, device=SC_DEVICE)
    new_of = {}                                        # индекс элемента в lat → индекс в новой решётке (опоры)
    for k_old, e in enumerate(lat.elements):
        new_of[k_old] = len(els)
        if e.kind == "drift" and max_ds and e.L > max_ds:
            n = int(math.ceil(e.L / max_ds))
            for i in range(n):
                els.append(lt.Drift(e.L / n, e.name))
                els.append(slot())
            continue
        els.append(e)
        nxt = lat.elements[k_old + 1] if k_old + 1 < len(lat.elements) else None
        if e.L > 0 and not (nxt is not None and nxt.kind == "lens" and nxt.L == 0):   # тонкая линза сразу за —
            els.append(slot())                         # в той же точке: склеились бы в один магнит (ошибка сборки)
    # внутри группы (между полюсами ондулятора) линз нет: линза — магнит без группы и рвала бы ондулятор на части
    # (вес линзы — половина расстояний до соседних, поэтому интеграл заряда по кольцу сохраняется)
    import bisect
    mags = [i for i, e in enumerate(els) if e.kind not in lt.NOT_MAGNETS and e.device != SC_DEVICE]
    keep = []
    for i, e in enumerate(els):
        if e.device == SC_DEVICE:
            q = bisect.bisect_left(mags, i)
            if 0 < q < len(mags) and els[mags[q - 1]].group and els[mags[q - 1]].group == els[mags[q]].group:
                continue
        keep.append(i)
    pos = {i: n for n, i in enumerate(keep)}
    els = [els[i] for i in keep]
    new_of = {k: pos[i] for k, i in new_of.items()}
    out = lt.Lattice(lat.name + " +SC", els, energy_mev=lat.energy_mev, rf=lat.rf, superperiods=lat.superperiods,
                     line=lat.line, report=dict(lat.report))
    out.screens = list(lat.screens)
    out.aperture_rules = dict(lat.aperture_rules)
    out.girders = [(name, [new_of[k] for k in ks]) for name, ks in lat.girders]   # опоры — с новыми индексами
    return out


def space_charge_params(ring, n_particles, sigma_z, emit_x, emit_y, sigma_delta=0.0, energy_mev=None,
                        twiss=None):
    """{строка j: {lens_K, lens_sx, lens_sy, lens_sz}} для линз SC_LENS кольца по его оптике (ra.twiss — машина как
    трекается, с текущими линзами): σ² = ε·β + (σδ·η)², вес ds — половина расстояний до соседних линз (кольцо —
    по кругу), K — пиковая сила (модуляция по τ с σz)."""
    import ring_analysis as ra
    E = float(energy_mev or ring.design_mev)
    devs = [str(d) for d in ring.machine.elements.device_type]
    js = [j for j, d in enumerate(devs) if d == SC_DEVICE]
    if not js:
        raise ValueError("в кольце нет линз пространственного заряда (устройство SC_LENS): with_space_charge_slots")
    tw = twiss if twiss is not None else ra.twiss(ring)
    s = np.asarray(ring.s_out, float)[js]
    C = float(ring.circumference)
    if len(js) == 1:
        ds = np.array([C])
    else:
        prev = np.roll(s, 1); nxt = np.roll(s, -1)
        prev[0] -= C; nxt[-1] += C
        ds = 0.5 * (nxt - prev)
    out = {}
    for j, w in zip(js, ds):
        sx = math.sqrt(emit_x * tw["betax"][j] + (sigma_delta * tw["etax"][j]) ** 2)
        ey = tw["etay"][j] if "etay" in tw else 0.0
        sy = math.sqrt(emit_y * tw["betay"][j] + (sigma_delta * ey) ** 2)
        out[j] = dict(lens_sx=sx, lens_sy=sy, lens_sz=float(sigma_z),               # размеры — до силы
                      lens_K=space_charge_K(n_particles, sigma_z, w, E))
    return out


def set_space_charge(ring, n_particles, sigma_z, emit_x, emit_y, sigma_delta=0.0, energy_mev=None, iterations=1):
    """Задать линзам SC_LENS силы и размеры по оптике кольца (ring.set_param — постоянно, переживает RESET).
    iterations > 1 — самосогласование: оптика пересчитывается уже с линзами. Возврат — последние параметры."""
    p = {}
    for _ in range(max(1, int(iterations))):
        p = space_charge_params(ring, n_particles, sigma_z, emit_x, emit_y, sigma_delta, energy_mev)
        for j, kv in p.items():
            for k, v in kv.items():
                ring.set_param(j, k, v)
    return p
