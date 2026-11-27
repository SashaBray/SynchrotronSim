# -*- coding: utf-8 -*-
"""ПУНКТ 1: рябь ПОЛЯ магнитов (имитация тока) → движение источника. Проверяет канал field:* модели
disturbance.py и показывает, как рябь РАЗНЫХ типов/компонент по-разному доходит до источника.
Для каждой (тип × компонента × корреляция) задаём относительную рябь 1e-4 (50 Гц, пик) и меряем
смещение источника квазистатически (замкнутая орбита): СКО по источникам (центры ондуляторов) смещения в
каждом из них — знаковое среднее по источникам от независимой ряби сокращается. Запуск: py -3.14 field_noise_demo.py
"""
import os, sys
os.environ.setdefault("SS_SECTOR", "1")
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
import facility_report as fr, orbit_infer as oi, ring_analysis as ra
import disturbance as dist

inf = dict(fr.info_of(26)); inf["_id"] = 26
r = fr._ring(inf, nsl=8)
SIDX, DVEC = oi.id_sources(r)   # источники — центры ондуляторов (DVEC — дрейф до pivot, ≤ ~1 см): положение орбиты в центре ИД


def source(o):
    return oi.source_xy(o, SIDX, DVEC)[0]                       # x в каждом источнике [n_src]


r.apply_perturb()
base = source(r.track_elements([ra.closed_orbit(r, dims=4)])[0])
REL = 1e-4; F = 50.0; TPK = 1.0 / (4 * F)                     # пик тона (sin=1)
print(f"рябь поля 1e-4 (50 Гц, пик); базовая орбита в {len(SIDX)} источниках: СКО "
      f"{np.sqrt(np.mean(base ** 2))*1e6:.3f} мкм (вычитается)\n", flush=True)
print(f"{'тип×компонента':>18} | {'корреляция':>11} | {'СКО Δисточник, мкм':>18}")
cases = [("dipole", "b1", "common"), ("dipole", "b1", "independent"),
         ("quad", "k1", "common"), ("quad", "k1", "independent"),
         ("sext", "k2", "independent"), ("oct", "k3", "independent")]
for target, comp, corr in cases:
    vals = []
    for seed in range(8 if corr == "independent" else 1):
        row = dict(name="t", target=target, plane="", form="tone", correlation=corr,
                   quantity=f"field:{comp}", amplitude=REL, freq_hz=F, phase_deg=0.0)
        D = dist.Disturbance([row], r, seed=seed)
        fd = D.field(TPK, 0.0)                                # {арг apply_perturb: ΔK по магнитам}
        kw = {key: [(i, float(v)) for i, v in enumerate(arr) if v != 0.0] for key, arr in fd.items()}
        r.apply_perturb(**kw)
        o = r.track_elements([ra.closed_orbit(r, dims=4)])[0]
        vals.append(float(np.sqrt(np.mean((source(o) - base) ** 2))))   # СКО по источникам
    val = float(np.sqrt(np.mean(np.square(vals))))
    print(f"{target+'·'+comp:>18} | {corr:>11} | {val*1e6:18.4f}", flush=True)
r.apply_perturb(); r.close()
print("\n[готово] ожидаем: диполь b1 (independent) — главный орбитный эффект; common диполь — через дисперсию "
      "в источнике (≈ ηx·1e-4; у реш.26 в центрах ИД ηx ≈ 5 мм); квадруполь k1 — через feed-down; "
      "sext/oct — почти ноль на орбите", flush=True)
