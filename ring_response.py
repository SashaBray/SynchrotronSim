# -*- coding: utf-8 -*-
"""Матрицы отклика установки: орбита на корректоры, частоты и бета-биения на ошибки градиента.

Строится поверх аналитического механизма `ring_matrix` (матрицы элементов и аффинные стыки). Отклик
считается ОДНИМ перемножением матриц, поэтому вся матрица 400×120 получается за секунды, а не трекингом.

  orbit_response(ring)     отклик орбиты в точках наблюдения на единичный кик каждого корректора, м/рад
  svd_solve(M, orbit)      токи/кики корректоров по орбите, обращение SVD с отсечкой малых чисел
  tune_response(ring)      dν/d(K1·L) на каждом элементе (из β)
  beta_beat(ring, j, dKL)  бета-биение вдоль кольца от ошибки градиента одного элемента
  tolerances(ring)         сводка по типам устройств: сдвиг частот и бета-биение на относительную ошибку

Кик корректора связан с физкоэффициентом и током библиотеки: θ = (q/p)·B·L_eff, а токи обмоток даёт
линейная матрица корректора (`saturation_solve.inverse`), так что отклик замыкается на реальные токи.

Пример:
  py -3.14 ring_response.py orbit        # матрица отклика орбиты и её спектр SVD
  py -3.14 ring_response.py tolerances   # допуска на градиенты по типам устройств
"""
import math, argparse
import numpy as np

import ring_analysis as ra
import ring_matrix as rm
import matrix_tracker as mt


# ============================================================================ точки наблюдения и корректоры
def bpm_stations(config=None, source=None, beamline=None, kind="MONI"):
    """Продольные координаты датчиков положения (MONI) по описанию линии .lte.
    config/source/beamline — описание установки (elegant_diag.machine_lattice)."""
    import elegant_diag as ed
    par = ed.element_params(config, source)
    names = ed.line_names(config, source, beamline)
    s = 0.0; out = []
    for n in names:
        q = par[n.upper()]
        if q["type"].upper() == kind:
            out.append((n, s))
        s += q.get("L", 0.0)
    return out


def station_affine(ring, lm, stations):
    """Аффинные отображения от точки наблюдения до каждой станции: (C, R). Станция лежит в дрейфе после
    последнего магнита перед ней, поэтому к накопленной паре дописывается дрейф на остаток длины."""
    s_out = ring.s_out
    Cs = []; Rs = []
    for name, s in stations:
        j = int(np.searchsorted(s_out, s, side="right")) - 1        # последний магнит перед станцией
        C0 = lm["C"][j] if j >= 0 else np.zeros(6)
        R0 = lm["R"][j] if j >= 0 else np.eye(6)
        d = s - (s_out[j] if j >= 0 else 0.0)
        Cd = np.array([0.0, 0.0, 0.0, 0.0, d, 0.0])
        C, R = rm.compose((C0, R0), (Cd, rm.drift(d)))
        Cs.append(C); Rs.append(R)
    return np.array(Cs), np.array(Rs)


def station_matrices(ring, lm, stations):
    """Накопленные матрицы от точки наблюдения до каждой станции (магнит + остаток дрейфа)."""
    return station_affine(ring, lm, stations)[1]


def station_orbit(ring, lm, stations, plane="x"):
    """Замкнутая орбита в точках наблюдения по аффинной матрице оборота (рассогласования сидят в C)."""
    C, R = station_affine(ring, lm, stations)
    z0 = rm.closed_orbit(lm["one_turn_C"], lm["one_turn_R"])
    row = 0 if plane == "x" else 2
    return (R[:, row, :4] @ z0[:4]) + C[:, row]


def correctors(ring, lm, kinds=("kicker",)):
    """Корректоры кольца: (индекс магнита, s центра, матрица от точки наблюдения до центра).
    kinds — типы устройств, работающих корректорами (у решёток без штатных корректоров это, например,
    секступоли нулевой силы)."""
    idx = [j for j, k in enumerate(ring.kinds) if k in kinds]
    out = []
    for j in idx:
        m = ring.mags[j]
        # до входа (строка j−1 — в опорной рамке, проектный крен снимается обратно) и дрейф до середины:
        # кик — в середине элемента, в его рамке
        Rc = rm.drift(m.Leff / 2.0) @ _entry_matrix(ring, lm, j)
        out.append((j, ring.s_out[j] - m.Leff / 2.0, Rc))
    return out


# ============================================================================ отклик орбиты
def orbit_response(ring, lm=None, stations=None, plane="x", kinds=("kicker",)):
    """Матрица отклика орбиты (станции × корректоры), м на радиан кика.

    Замкнутая орбита от кика θ в точке k: z₀ = (I − M)⁻¹·M·R_k⁻¹·e·θ у точки наблюдения, далее переносится
    до станции; станциям ПОСЛЕ корректора добавляется прямой вклад R_b·R_k⁻¹·e·θ."""
    lm = lm or rm.line_matrices(ring)
    stations = stations or bpm_stations()
    Rb = station_matrices(ring, lm, stations)
    M = lm["one_turn_R"]
    inv = np.linalg.inv(np.eye(4) - M[:4, :4])
    e = np.zeros(6); e[1 if plane == "x" else 3] = 1.0
    row = 0 if plane == "x" else 2
    s_b = np.array([s for _, s in stations])
    cs = correctors(ring, lm, kinds)
    out = np.zeros((len(stations), len(cs)))
    for c, (j, s_k, Rc) in enumerate(cs):
        Rk_inv = np.linalg.inv(Rc)
        v = (M @ Rk_inv @ e)[:4]                                     # кик, донесённый до конца оборота
        z0 = inv @ v                                                 # замкнутая орбита в точке наблюдения
        direct = (Rb @ (Rk_inv @ e))[:, row]                         # прямой вклад для станций после кика
        out[:, c] = (Rb[:, row, :4] @ z0) + np.where(s_b > s_k, direct, 0.0)
    return out


def svd_solve(R, orbit, n_sv=None, rcond=1e-6):
    """Кики корректоров, компенсирующие орбиту: минимальная норма по SVD с отсечкой малых чисел.
    n_sv — сколько сингулярных чисел оставить (None — все выше rcond). Возврат (кики, сингулярные числа)."""
    U, S, Vt = np.linalg.svd(R, full_matrices=False)
    keep = len(S) if n_sv is None else int(n_sv)
    inv_s = np.where(np.arange(len(S)) < keep, np.where(S > rcond * S[0], 1.0 / np.maximum(S, 1e-300), 0.0), 0.0)
    return -(Vt.T * inv_s) @ (U.T @ np.asarray(orbit, float)), S


def rigidity(design_mev=6000.0):
    """Магнитная жёсткость Bρ = p/q проектного пучка, Тл·м (p в МэВ/c)."""
    return design_mev * 1e6 / 299792458.0


def kick_to_currents(ring, j, theta, design_mev=6000.0):
    """Кик корректора (рад) → поле B (Тл) и токи обмоток через линейную матрицу корректора.

    ВАЖНО: пересчёт идёт по ПРОЕКТНОЙ жёсткости (6 ГэВ), а не по суррогатной энергии трекинга
    ([[energy-convention-surrogate-gamma]]): B = θ·Bρ/L_eff. Иначе поле выйдет в ~1700 раз меньше."""
    m = ring.mags[j]
    B = theta * rigidity(design_mev) / m.Leff
    try:
        import saturation_solve as ss
        cur = ss.inverse("corrector", {"B": B})
    except Exception as exc:                                        # таблица матрицы может быть не собрана
        cur = {"ошибка": str(exc)}
    return B, cur


# ============================================================================ отклик частот и бета-биения
def _entry_matrix(ring, lm, j):
    """Матрица от точки наблюдения до ВХОДА элемента j в его рамке: строка j−1 (выход предыдущего, в опорной
    рамке — проектный крен снимается обратно) и стык (дрейф) до входной грани j."""
    m = ring.mags[j]
    if j == 0:
        acc, prev = np.eye(6), ring.plane
    else:
        prev = ring.mags[j - 1]
        psi = float(getattr(prev, "row_tilt", 0.0) or 0.0)
        acc = rm.tilt_matrix(-psi) @ lm["R"][j - 1] if psi else lm["R"][j - 1]
    return rm.junction_matrix(prev, m)[1] @ acc


def element_optics(ring, lm, tw, nodes=8):
    """Средние по ТЕЛУ элемента βx, βy и фазы ψx, ψy в его середине (массивы по элементам).

    Строки tw — выходы элементов; между выходом j−1 и входом j лежит дрейф, поэтому β на входе берётся по
    матрице до входной грани, а вдоль тела переносится блоком 2×2 тела (фокусировка k1/k1v, у изгиба h² + k1)
    и усредняется узлами Гаусса–Лежандра. Начальные β, α — периодические у точки наблюдения (последняя строка)."""
    u_n, w_n = np.polynomial.legendre.leggauss(nodes)
    n = len(ring.mags)
    out = {k: np.zeros(n) for k in ("betax", "betay", "psix", "psiy")}
    for j, m in enumerate(ring.mags):
        Rin = _entry_matrix(ring, lm, j)
        L = float(getattr(m, "Leff", 0.0) or 0.0)
        sector = bool(getattr(m, "sector", False)) and L > 0
        h = -m.theta0 / L if sector else 0.0
        for pl, i, k2 in (("x", 0, h * h + m.k1 if sector else m.k1),
                          ("y", 2, -m.k1 if sector else -getattr(m, "k1v", m.k1))):
            if not (getattr(m, "sector", False) or getattr(m, "kick_sector", False)):
                k2 = 0.0                                                  # без градиента в теле — дрейф
            b0, a0 = tw["beta" + pl][-1], tw["alpha" + pl][-1]
            g0 = (1 + a0 * a0) / b0
            r = Rin[i:i + 2, i:i + 2]
            bi = r[0, 0] ** 2 * b0 - 2 * r[0, 0] * r[0, 1] * a0 + r[0, 1] ** 2 * g0          # β, α на входе
            ai = -(r[0, 0] * r[1, 0] * b0 - (r[0, 0] * r[1, 1] + r[0, 1] * r[1, 0]) * a0 + r[0, 1] * r[1, 1] * g0)
            gi = (1 + ai * ai) / bi
            bsum = 0.0
            for uu, ww in zip(u_n, w_n):
                c, s, _, _ = rm._foc_block(k2, 0.5 * (uu + 1.0) * L)
                bsum += 0.5 * ww * (c * c * bi - 2 * c * s * ai + s * s * gi)
            out["beta" + pl][j] = bsum if L > 0 else bi
            # фаза в середине: набег от строки j−1 (или старта) до середины тела, развёрнутый к ней
            c, s, cp, sp = rm._foc_block(k2, 0.5 * L)
            rm_ = np.array([[c, s], [cp, sp]]) @ r
            ang = math.atan2(rm_[0, 1], rm_[0, 0] * b0 - rm_[0, 1] * a0)
            ref = tw["psi" + pl][j - 1] if j else 0.0
            out["psi" + pl][j] = ref + (ang - ref + math.pi) % (2 * math.pi) - math.pi
    return out


def tune_response(ring, lm=None):
    """dνx/d(K1·L) и dνy/d(K1·L) на каждом элементе: ±⟨β⟩/(4π), β усреднена по телу элемента (element_optics).
    tw дополняется средними elem_betax/elem_betay и фазами середины elem_psix/elem_psiy (для beta_beat)."""
    lm = lm or rm.line_matrices(ring)
    tw = rm.twiss(ring, lm)
    eo = element_optics(ring, lm, tw)
    for k, v in eo.items():
        tw["elem_" + k] = v
    return eo["betax"] / (4 * np.pi), -eo["betay"] / (4 * np.pi), tw


def beta_beat(ring, j, dKL, lm=None, plane="x", tw=None):
    """Бета-биение вдоль кольца от ошибки интеграла градиента ΔK·L на элементе j.

    Δβ/β(s) = −(ΔK·L)·β_k/(2·sin 2πν)·cos(2|ψ(s) − ψ_k| − 2πν) — стандартный отклик на тонкую линзу.
    tw — готовые функции Твисса (чтобы не пересчитывать их на каждый элемент)."""
    if tw is None:
        lm = lm or rm.line_matrices(ring)
        tw = rm.twiss(ring, lm)
    if "elem_beta" + plane not in tw:                  # β элемента — средняя по телу, фаза — в его середине
        lm = lm or rm.line_matrices(ring)
        for k, v in element_optics(ring, lm, tw).items():
            tw["elem_" + k] = v
    ps = tw["psi" + plane]; nu = tw["nu" + plane]
    bk = tw["elem_beta" + plane][j]; pk = tw["elem_psi" + plane][j]
    sign = 1.0 if plane == "x" else -1.0
    return -sign * dKL * bk / (2 * math.sin(2 * math.pi * nu)) * np.cos(2 * np.abs(ps - pk) - 2 * math.pi * nu), tw


def tolerances(ring, rel_error=1e-3, lm=None):
    """Чувствительность к относительной ошибке градиента по типам устройств.

    Для каждого типа: суммарный интеграл |K1·L|, сдвиг частот при СОГЛАСОВАННОЙ ошибке (все элементы типа
    ошиблись одинаково) и СКО бета-биения при случайной независимой ошибке того же размера."""
    lm = lm or rm.line_matrices(ring)
    dnx, dny, tw = tune_response(ring, lm)
    out = {}
    for j, m in enumerate(ring.mags):
        KL = m.k1 * m.Leff
        if not KL:
            continue
        d = out.setdefault(m.dev, dict(n=0, KL=0.0, dnux=0.0, dnuy=0.0, beat2x=0.0, beat2y=0.0))
        d["n"] += 1; d["KL"] += abs(KL)
        d["dnux"] += dnx[j] * KL * rel_error
        d["dnuy"] += dny[j] * KL * rel_error
        for pl, key in (("x", "beat2x"), ("y", "beat2y")):
            bb, _ = beta_beat(ring, j, KL * rel_error, lm, pl, tw)
            d[key] += float(np.mean(bb ** 2))                        # независимые ошибки складываются по мощности
    for d in out.values():
        d["beat_rms_x"] = math.sqrt(d.pop("beat2x")); d["beat_rms_y"] = math.sqrt(d.pop("beat2y"))
    return out, tw


# ============================================================================ CLI
def main():
    ap = argparse.ArgumentParser(description="матрицы отклика установки (аналитические)")
    ap.add_argument("what", choices=["orbit", "tolerances"])
    ap.add_argument("--lattice", type=int, default=1)
    ap.add_argument("--rel-error", type=float, default=1e-3)
    a = ap.parse_args()
    ring = ra.Ring(a.lattice); lm = rm.line_matrices(ring)
    if a.what == "orbit":
        R = orbit_response(ring, lm)
        S = np.linalg.svd(R, compute_uv=False)
        print(f"матрица отклика: {R.shape[0]} станций × {R.shape[1]} корректоров, "
              f"макс {np.max(np.abs(R)):.4f} м/рад")
        print(f"сингулярные числа: max {S[0]:.4f}, min {S[-1]:.4g}, число обусловленности {S[0] / S[-1]:.3g}")
    else:
        tol, _ = tolerances(ring, a.rel_error)
        print(f"относительная ошибка градиента {a.rel_error:g}:")
        for dev, d in sorted(tol.items(), key=lambda kv: -abs(kv[1]["dnux"])):
            print(f"  {dev:22s} n={d['n']:4d} Σ|K1L|={d['KL']:8.3f}  Δνx={d['dnux']:+.5f} Δνy={d['dnuy']:+.5f}  "
                  f"СКО Δβ/β: x {d['beat_rms_x'] * 100:.3f}% y {d['beat_rms_y'] * 100:.3f}%")


if __name__ == "__main__":
    main()
