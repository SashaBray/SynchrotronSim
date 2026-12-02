# -*- coding: utf-8 -*-
"""Бамп инжекции СИЛА-25 (реш. 1) из четырёх импульсных кикеров — хвост инструмента 14.

    py -3.14 inj_bump.py
Итог — workspace/results/ramp/bump.json (раздел в ramp_report.py).

(А) БАМП СКВОЗЬ РЕГУЛЯРНЫЕ ЯЧЕЙКИ. Позиций кикеров СИЛА в БД нет, а решётка 1 — 40 одинаковых ячеек (в статье
    ЯдФизИнж два инжекционных суперпериода ИЗМЕНЕНЫ: βx 25,5 м у септума, кикеры при β 7,9 / 6,7 м, ~100° до септума).
    Здесь: септум — середина прямого промежутка (βx 6,9 м), бамп Δx = 14 мм, x' = 0 (как в статье); кикеры K1, K2 —
    в промежутках длиной ≥ 0,4 м на ячейку выше по пучку, K3, K4 — зеркально ниже (решётка зеркальна около середины
    промежутка). Перебор пар; угол — из линейного замыкания (4 условия: x, x' у септума и x, x' за K4); выбор —
    наименьшая амплитуда бампа в секступолях при |θ| ≤ 5 мрад. Затем ядро: накопленный пучок (εx 72 пм, 64 частицы)
    проходит включённый бамп (прямоугольный импульс 3 мкс, как в статье) один раз; остаток бетатронных колебаний и
    потери за 1000 оборотов — с секступолями/октуполями и без них ВНУТРИ бампа (линейная область).
(Б) ПРОЗРАЧНОСТЬ ПРИ ОПТИКЕ СТАТЬИ (табл. 2): ошибка амплитуды кикера i на δ_i оставляет колебание с действием
    J = (θ_i·δ_i)²·β_i/2 — в единицах σ: A/σ = θ_i·δ_i·√(β_i/ε) (не зависит от точки наблюдения). Для 4 кикеров с
    независимыми ошибками σ_δ: A_rms/σ = σ_δ·√(Σθ_i²β_i/ε). Ориентиры: тиратроны EBS ±0,2 %, IGBT ±0,05 %; критерий
    прозрачности < 0,1σ (research_notes/Ориентиры для пункта 15/injection_bump.md).
"""
import json
import math
import os
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import ring_analysis as ra
import ring_cpp as rc

OUT = os.path.join("workspace", "results", "ramp")
DX = 14e-3
EPS = 72e-12                                   # реш. 1 (статья)
PAPER = dict(beta_k=(7.91, 6.69), beta_i=25.48, theta=(2.55e-3, 2.71e-3), Lk=0.44, B=0.08)


def drift_map(d):
    return np.array([[1.0, d], [0.0, 1.0]])


def point_map(R, j, d):
    """2×2 (x, x') от старта до точки в промежутке после элемента j на расстоянии d."""
    return drift_map(d) @ R[j][:2, :2]


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    t0 = time.time()
    r = rc.CppRing(lattice=1, design_mev=6000.0, nsl=5, radiation="off", apertures=None)
    _, R, _ = ra.transfer_matrices(r)
    tw = ra.twiss(r)
    s_in, s_out = np.asarray(r.s_in), np.asarray(r.s_out)
    n = r.n_mag
    names = list(getattr(r, "names", []) or [""] * n)
    kinds = list(r.kinds)
    straights = [j for j in range(n - 1) if s_in[j + 1] - s_out[j] > 4.0]
    jS = straights[1]                                          # септум — середина второго прямого промежутка
    gS = s_in[jS + 1] - s_out[jS]
    s_sep = s_out[jS] + gS / 2
    Psep = point_map(R, jS, gS / 2)
    cell = 2 * (s_sep - (s_out[straights[0]] + (s_in[straights[0] + 1] - s_out[straights[0]]) / 2))
    # кандидаты: середины промежутков ≥ 0,4 м на ячейку выше септума; зеркальные — по s' = 2·s_sep − s
    gaps = [j for j in range(n - 1) if s_in[j + 1] - s_out[j] >= 0.4]
    up = [(j, (s_in[j + 1] - s_out[j]) / 2) for j in gaps if s_sep - cell - 1e-6 <= s_out[j] < s_out[jS]]
    up += [(jS, gS / 2 - 1.2)]                                 # и сам промежуток септума (перед ним)

    def locate(s):
        for j in gaps:
            if s_out[j] - 1e-9 <= s <= s_in[j + 1] + 1e-9:
                return j, s - s_out[j]
        return None

    sext = [j for j in range(n) if kinds[j] in ("sext", "sextupole") or "SP_" in names[j]]
    octu = [j for j in range(n) if kinds[j] in ("oct", "octupole") or "OP_" in names[j]]
    best = None
    rows = []
    for a in range(len(up)):
        for b in range(a + 1, len(up)):
            j1, d1 = up[a]; j2, d2 = up[b]
            s1, s2 = s_out[j1] + d1, s_out[j2] + d2
            m3, m4 = locate(2 * s_sep - s2), locate(2 * s_sep - s1)
            if m3 is None or m4 is None:
                continue
            K = [(j1, d1), (j2, d2), m3, m4]
            P = [point_map(R, j, d) for j, d in K]
            # x, x' у септума от θ1, θ2; x, x' за K4 от θ1..θ4
            A = np.zeros((4, 4)); rhs = np.array([DX, 0.0, 0.0, 0.0])
            for i in range(2):
                M = Psep @ np.linalg.inv(P[i])
                A[0, i], A[1, i] = M[0, 1], M[1, 1]
            for i in range(4):
                M = P[3] @ np.linalg.inv(P[i])
                A[2, i], A[3, i] = M[0, 1], M[1, 1]
            try:
                th = np.linalg.solve(A, rhs)
            except np.linalg.LinAlgError:
                continue
            if np.max(np.abs(th)) > 5e-3:
                continue
            # линейная амплитуда бампа в секступолях внутри бампа
            xs = []
            for j in sext:
                s = s_out[j]
                if not (s_out[K[0][0]] + K[0][1] < s < s_out[K[3][0]] + K[3][1]):
                    continue
                Pj = R[j][:2, :2]
                z = np.zeros(2)
                for i in range(4):
                    if s_out[K[i][0]] + K[i][1] < s:
                        z += (Pj @ np.linalg.inv(P[i])) @ np.array([0.0, th[i]])
                xs.append(abs(z[0]))
            xm = max(xs) if xs else 0.0
            row = dict(K=[(int(j), float(d), float(s_out[j] + d)) for j, d in K], theta=th.tolist(), x_sext_max=xm,
                       n_sext=len(xs))
            rows.append(row)
            if best is None or xm < best["x_sext_max"]:
                best = row
    print(f"пар кикеров: {len(rows)}; лучшая: θ = {np.round(np.array(best['theta']) * 1e3, 3)} мрад, max |x| в "
          f"секступолях {best['x_sext_max'] * 1e3:.2f} мм ({best['n_sext']} шт.)  [{time.time() - t0:.0f} с]", flush=True)
    # бамп в ядре: прямоугольный импульс 3 мкс от t = 0 (пучок проходит кикеры в первом обороте)
    from excite import gap_plane
    kick = []
    for i, ((j, d, _s), th) in enumerate(zip(best["K"], best["theta"])):
        pt, nrm = gap_plane(r, j, d)
        kick.append(dict(kicker_id=f"K{i + 1}", center=pt, normal=nrm, shape="trapezoid", duration=3e-6, rise=0.0,
                         theta_x=float(th), theta_y=0.0, delay=0.0, period=None))
    co = np.asarray(ra.closed_orbit(r, dims=4), float)
    # Твисс у СТАРТА (там рождается пучок и меряется остаток): последняя строка — после полного оборота;
    # строка 0 — выход элемента 0
    bx0, ax0 = float(tw["betax"][-1]), float(tw["alphax"][-1])
    rng = np.random.default_rng(3)
    Z = np.zeros((64, 6))
    Z[:, 0] = co[0] + math.sqrt(EPS * bx0) * rng.standard_normal(64)
    Z[:, 1] = co[1] + math.sqrt(EPS / bx0) * rng.standard_normal(64) - ax0 / bx0 * (Z[:, 0] - co[0])
    # βx у септума — перенос Твисса старта матрицей Psep: β = M11²·β0 − 2·M11·M12·α0 + M12²·γ0
    g0 = (1.0 + ax0 * ax0) / bx0
    beta_sep = float(Psep[0, 0] ** 2 * bx0 - 2 * Psep[0, 0] * Psep[0, 1] * ax0 + Psep[0, 1] ** 2 * g0)
    out = dict(best=best, n_pairs=len(rows), s_sep=s_sep, beta_sep=beta_sep, cases={})
    lims = (best["K"][0][2], best["K"][3][2])
    in_bump = lambda j: lims[0] < s_out[j] < lims[1]
    print("кикеры:", [(names[j], round(s, 3)) for j, d, s in best["K"]], "септум s =", round(s_sep, 3), flush=True)
    for case in ("секступоли включены", "секступоли и октуполи внутри бампа выключены"):
        r.apply_perturb()
        if case.startswith("секступоли и"):
            dk2 = [(j, -float(r.mags[j].k2)) for j in sext if in_bump(j) and getattr(r.mags[j], "k2", 0)]
            dk3 = [(j, -float(r.mags[j].k3)) for j in octu if in_bump(j) and getattr(r.mags[j], "k3", 0)]
            r.apply_perturb(dk2s=dk2, dk3s=dk3)
            co_c = np.asarray(ra.closed_orbit(r, dims=4), float)
        else:
            co_c = co
        rows_c = []
        for dx in (14e-6, 5e-3, 10e-3, 14e-3):                  # 14 мкм — проверка линейного замыкания
            sc = dx / DX
            r.set_kickers([dict(k, theta_x=k["theta_x"] * sc) for k in kick])
            Zc = np.vstack([np.r_[co_c[:4], 0.0, 0.0], np.column_stack([Z[:, :4] - co[:4] + co_c[:4], Z[:, 4:]])])
            T = r.track_tbt(Zc, 1000 if dx == DX else 200)
            r.set_kickers([])
            alive = np.all(np.isfinite(T[1:]), axis=2)
            # остаток: частица с замкнутой орбиты (строка 0) — без шума выборки; пучок — для потерь
            x = T[0, :, 0] - co_c[0]; xp = T[0, :, 1] - co_c[1]
            J = (x ** 2 + (ax0 * x + bx0 * xp) ** 2) / (2 * bx0)
            Jr = float(np.mean(J[1:4]))
            rows_c.append(dict(dx_mm=dx * 1e3, alive_frac=float(alive[:, -1].mean()),
                               amp_sigma=math.sqrt(2 * Jr / EPS), amp_um=math.sqrt(2 * Jr * bx0) * 1e6))
            print(f"{case}, бамп {dx * 1e3:g} мм: живых {alive[:, -1].mean() * 100:.0f} %, остаток центроида "
                  f"{math.sqrt(2 * Jr / EPS):.3g}σ ({math.sqrt(2 * Jr * bx0) * 1e6:.3g} мкм)  [{time.time() - t0:.0f} с]",
                  flush=True)
        out["cases"][case] = rows_c
    r.close()
    # (Б) прозрачность с оптикой статьи
    th, bk = PAPER["theta"], PAPER["beta_k"]
    S = 2 * (th[0] ** 2 * bk[0] + th[1] ** 2 * bk[1])                  # K1 = K4, K2 = K3 (зеркально)
    per = math.sqrt(S / EPS)
    tol = dict(per_unit=per, rms_at={f"{v:g}": v * per for v in (2e-3, 1e-3, 5e-4, 1e-4)},
               delta_for_0p1sigma=0.1 / per,
               single_kicker=[th[i] * math.sqrt(bk[i] / EPS) for i in range(2)])
    out["transparency"] = tol
    print(f"прозрачность (оптика статьи): A_rms/σ = {per:.0f}·σ_δ; для 0,1σ нужно σ_δ ≤ {0.1 / per:.1e}; тиратроны "
          f"0,2 % → {2e-3 * per:.2f}σ, IGBT 0,05 % → {5e-4 * per:.2f}σ", flush=True)
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(os.path.join(OUT, "bump.json"), "w", encoding="utf-8"), ensure_ascii=False, default=float)
    print(f"→ {OUT}/bump.json  [{time.time() - t0:.0f} с]")


if __name__ == "__main__":
    main()
