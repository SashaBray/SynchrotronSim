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

Частица кольца — particle (synchrotronsim.particles; None — электрон с зарядом particle_charge): в формулах r_e → r_e·m_e/m
(классический радиус единичного заряда массы m; заряды — множителями q), γ, β — по её массе. Встречный пучок —
своя частица opposing_particle (заряд и масса → β_o; None — заряд opposing_charge, масса электрона). Электронная
линза — электроны (q_e = −1) против частицы кольца. Пространственный заряд протонов: на круглом гауссовом пучке
(σx = σy, βx = βy) сумма сдвигов по линзам (tune_shift) — формула Ласлетта ΔQ = −r_p·N·C/(4π·√(2π)·σz·β²γ³·ε) =
−r_p·N/(4π·ε_n·βγ²·B_f), B_f = √(2π)σz/C, ε_n = βγε (laslett_tune_shift; сверка трекингом — tests_A2).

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


def _gb(energy_mev, mass_mev=MC2_MEV):
    """(γ, β) по опорной энергии в смысле ядра — p0c, МэВ (design_mev: pc = design·(1+δ)), масса mass_mev."""
    bg = float(energy_mev) / mass_mev
    if not bg > 0.0:
        raise ValueError(f"опорный импульс {energy_mev} МэВ/c должен быть > 0")
    g = math.sqrt(1.0 + bg * bg)
    return g, bg / g


def _pq(particle, charge):
    """(масса, заряд, r = r_e·m_e/m) частицы; particle None — электронная масса и заряд charge."""
    if particle is None:
        return MC2_MEV, float(charge), R_E
    from . import particles as _pt
    p = _pt.get(particle)
    return p.mass_mev, p.charge, (R_E if p.mass_mev == MC2_MEV else R_E * (MC2_MEV / p.mass_mev))


def beam_beam_K(n_particles, energy_mev, opposing_charge=+1.0, opposing_energy_mev=None, particle_charge=-1.0,
                particle=None, opposing_particle=None):
    """K встречного пучка (м): N частиц заряда opposing_charge (e), энергия встречного (p0c) — opposing_energy_mev
    (None — как у кольца). particle — частица кольца (заряд и масса вместо particle_charge и электронной массы),
    opposing_particle — частица встречного пучка (заряд и масса → β_o)."""
    m, qb, r = _pq(particle, particle_charge)
    mo, qo, _ = _pq(opposing_particle, opposing_charge)
    g, b = _gb(energy_mev, m)
    bo = _gb(opposing_energy_mev, mo)[1] if opposing_energy_mev else (b if mo == m else _gb(energy_mev, mo)[1])
    return -2.0 * r * qb * qo * float(n_particles) * (1 + b * bo) / (g * b * (b + bo))


def electron_lens_K(current_a, length_m, e_energy_kev, energy_mev, counter=True, particle_charge=-1.0, particle=None):
    """K электронной линзы (м): ток current_a (А, модуль), длина length_m, кинетическая энергия электронов e_energy_kev
    (кэВ → β_e); counter — электроны навстречу пучку (иначе попутно). particle — частица кольца (у протонов линза
    электронов фокусирует: q_b·q_e < 0)."""
    m, particle_charge, r = _pq(particle, particle_charge)
    g, b = _gb(energy_mev, m)
    ge = 1.0 + float(e_energy_kev) * 1e-3 / MC2_MEV
    be = math.sqrt(1.0 - 1.0 / (ge * ge))
    d = -1.0 if counter else 1.0
    return (-2.0 * r * particle_charge * (-1.0) * (abs(float(current_a)) * float(length_m) / (E_CH * C_LIGHT * be))
            * (1.0 - d * b * be) / (g * b * b))


def space_charge_K(n_particles, sigma_z, ds, energy_mev, particle_charge=-1.0, particle=None):
    """Пиковое K замороженного пространственного заряда на участке ds (м) сгустка N частиц длины σz (м); particle —
    частица кольца (r = q²·r_e·m_e/m, γ, β — по её массе)."""
    m, particle_charge, r = _pq(particle, particle_charge)
    g, b = _gb(energy_mev, m)
    return -2.0 * r * particle_charge ** 2 * float(n_particles) * float(ds) / (
        math.sqrt(2 * math.pi) * float(sigma_z) * b * b * g ** 3)


def laslett_tune_shift(n_particles, circumference, sigma_z, emit, energy_mev, particle=None, particle_charge=-1.0):
    """Сдвиг частоты Ласлетта (некогерентный, центр гауссова сгустка) круглого пучка: ΔQ = −r·N·C/(4π·√(2π)·σz·
    β²γ³·ε), r = q²·r_e·m_e/m; ε — геометрический rms-эмиттанс (м·рад), σz — м. Для σx = σy и βx = βy (одинаковых
    по кольцу) совпадает с суммой tune_shift по линзам space_charge_K."""
    m, q, r = _pq(particle, particle_charge)
    g, b = _gb(energy_mev, m)
    return -r * q * q * float(n_particles) * float(circumference) / (
        4 * math.pi * math.sqrt(2 * math.pi) * float(sigma_z) * b * b * g ** 3 * float(emit))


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
    out.undulator_types = dict(getattr(lat, "undulator_types", {}))      # типы ондуляторов — по группам, как были
    out._und_type_of = dict(getattr(lat, "_und_type_of", {}))
    out.girders = [(name, [new_of[k] for k in ks]) for name, ks in lat.girders]   # опоры — с новыми индексами
    return out


def space_charge_params(ring, n_particles, sigma_z, emit_x, emit_y, sigma_delta=0.0, energy_mev=None,
                        twiss=None):
    """{строка j: {lens_K, lens_sx, lens_sy, lens_sz}} для линз SC_LENS кольца по его оптике (ra.twiss — машина как
    трекается, с текущими линзами): σ² = ε·β + (σδ·η)², вес ds — половина расстояний до соседних линз (кольцо —
    по кругу), K — пиковая сила (модуляция по τ с σz). Частица — кольца (ring.particle)."""
    import ring_analysis as ra
    from . import particles as _pt
    part = _pt.of_ring(ring)
    part = None if (part.mass_mev == MC2_MEV and part.charge == -1.0) else part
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
                      lens_K=space_charge_K(n_particles, sigma_z, w, E, particle=part))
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
