# -*- coding: utf-8 -*-
"""Опыты с временными возбудителями (инструмент 5 обзора) на решётке 26: сдвиг частот с амплитудой и RDT по
пооборотным данным, AC-диполь, отклик энергии на модуляцию фазы ВЧ (CBM0), джиттер от шума фазы ВЧ, петля фазы
ВЧ, резонансное возбуждение свипом частоты (RF-KO). Итоги — workspace/results/excite/<опыт>.json, отчёт —
excite_report.py.

    py -3.14 excite.py --exp adts            # ADTS: удары разной амплитуды → NAFF → dν/dJ vs нормальная форма, elegant
    py -3.14 excite.py --exp rdt             # RDT f3000/f1200/f1020/f1002 по линиям vs первый порядок модели, elegant
    py -3.14 excite.py --exp acdipole        # AC-диполь: вынужденные колебания в 400 BPM vs формула, адиабатичность
    py -3.14 excite.py --exp cbm0            # модуляция фазы ВЧ: резонанс энергии у f_s, утечка в BPM ∝ η
    py -3.14 excite.py --exp jitter          # белый шум фазы ВЧ → джиттер момента прихода и энергии сгустка
    py -3.14 excite.py --exp phaseloop       # фаза ВЧ как актуатор: петля по энергии гасит синхротронные колебания
    py -3.14 excite.py --exp rfko            # свип частоты горизонтального кикера через νx: потери пучка по силе удара
    py -3.14 excite.py --exp all [--quick]   # всё (quick — короче записи и меньше точек)

Кольцо — C++-ядро (CppRing, ext); 4D-опыты — без излучения и камер (чистая динамика), 6D — классическое СИ + ВЧ
(фаза 165°, U₀ ≈ 2,1 МэВ, V = 8 МВ). Энергия трекинга — 6 ГэВ, излучение — по проектной γ.
"""
import argparse
import json
import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

os.environ.setdefault("SS_SECTOR", "1")
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import ring_analysis as ra
import ring_cpp as rc
from synchrotronsim import spectral as sp
from synchrotronsim import waveforms as wf

LAT = 26
OUT = os.path.join("workspace", "results", "excite")
C_LIGHT = 299792458.0
RF_PHASE = 165.0


def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (np.floating, float)):
        return None if not math.isfinite(float(o)) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, complex):
        return [o.real, o.imag]
    return o


def save(name, res):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, f"{name}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(_jsonable(res), f, ensure_ascii=False, indent=1)
    print(f"  → {p}")


def machine_rf():
    from synchrotronsim.machines import info_of
    from synchrotronsim.store import open_store
    inf = info_of(open_store().machine(LAT))
    return float(inf["rf"][0]), float(inf["rf"][1]), float(inf.get("energy_mev", 6000.0))


def ring(radiation="off", rf=False, apertures=None, **kw):
    V, h, E = machine_rf()
    rfd = dict(volt_mv=V, harmonic=h, phase_deg=RF_PHASE) if rf else None
    return rc.CppRing(lattice=LAT, rf=rfd, radiation=radiation, design_mev=E, apertures=apertures, **kw)


def gap_plane(r, j, d):
    """Плоскость в промежутке после элемента j на расстоянии d от его выхода: (точка, нормаль)."""
    p, ax = (np.asarray(v, float) for v in r.mags[j].fr_out[:2])          # рамка выхода: (p, axis, u, v)
    return p + ax * d, ax


def drift_gaps(r, min_len=0.3):
    s_in, s_out = np.asarray(r.s_in), np.asarray(r.s_out)
    return [j for j in range(r.n_mag - 1) if s_in[j + 1] - s_out[j] > min_len]


def twiss_at_gap(tw, r, j, d):
    """β, α, ψ в точке промежутка после элемента j на расстоянии d (дрейф от выхода j)."""
    out = {}
    for pl in ("x", "y"):
        b, a, p = sp._drift_twiss(tw["beta" + pl][j], tw["alpha" + pl][j], d)
        out["beta" + pl], out["alpha" + pl], out["psi" + pl] = b, a, tw["psi" + pl][j] + p
    return out


def obs(tw):
    """Твисс в плоскости наблюдения (конец оборота ≡ старт)."""
    return (float(tw["betax"][-1]), float(tw["betay"][-1])), (float(tw["alphax"][-1]), float(tw["alphay"][-1]))


def monitors(r):
    return [j for j, k in enumerate(r.kinds) if k == "monitor"]


# ============================================================================ ADTS
def exp_adts(quick=False):
    """Сдвиг частот с амплитудой по пооборотным данным: удар (смещение) по x и по y — NAFF — ν(J) — наклон;
    против нормальной формы отображения оборота (ring_map) и аналитики elegant (twiss_output driving terms)."""
    t0 = time.time()
    r = ring("off")
    tw = ra.twiss(r); beta, alpha = obs(tw)
    co = np.asarray(ra.closed_orbit(r), float)    # смещения — от замкнутой орбиты (≈ −8 мкм: ошибка 5 срезов DQ)
    N = 1024 if quick else 2048
    ax = [0.25, 0.5, 0.75, 1.0, 1.25] if quick else [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4]
    ay = [0.1, 0.2, 0.3, 0.4] if quick else [0.08, 0.16, 0.24, 0.32, 0.40, 0.48]
    st = [[a * 1e-3, 0, 2e-6, 0, 0, 0] for a in ax] + [[2e-6, 0, a * 1e-3, 0, 0, 0] for a in ay]
    T = r.track_tbt(co + np.array(st), N)
    rows = []
    for i, tr in enumerate(T):
        ok = np.all(np.isfinite(tr))
        s = sp.spectrum(tr[:N], beta, alpha, orbit=co) if ok else None
        rows.append(dict(plane="x" if i < len(ax) else "y", amp_mm=(ax + ay)[i], alive=bool(ok),
                         Jx=s["Jx"] if s else None, Jy=s["Jy"] if s else None,
                         nux=s["nux"] if s else None, nuy=s["nuy"] if s else None))
    fit = {}
    for pl, key in (("x", "Jx"), ("y", "Jy")):
        R = [q for q in rows if q["plane"] == pl and q["alive"]]
        J = np.array([q[key] for q in R])
        for nu in ("nux", "nuy"):
            v = np.array([q[nu] for q in R])
            c2 = np.polyfit(J, v, 2) if len(J) >= 4 else [0.0, *np.polyfit(J, v, 1)]
            fit[f"d{nu}/dJ{pl}"] = float(c2[1])                 # наклон у нуля (с квадратичным членом)
            fit[f"d{nu}/dJ{pl}_lin"] = sp.adts_fit(J, v)[1]
    print(f"[ADTS] трекинг {len(st)}×{N} об., {time.time() - t0:.0f} с")
    import ring_map as rmap
    t1 = time.time()
    # Сверка — с той же машиной: трекинг идёт с срезами ядра (nsl = r.nsl), поэтому нормальная форма тоже со
    # срезами трекера (slices="ring"). Точные тела (предел nsl → ∞, как паспорт при OPTICS_NSL) — отдельной
    # строкой: у реш. 26 при 5 срезах ошибка срезов даёт +9 % в перекрёстных членах (сильные DQ, ∝ 1/nsl⁴).
    nf = rmap.normal_form(r, 4, slices="ring")
    nfx = rmap.normal_form(r, 4)
    print(f"[ADTS] нормальная форма 4-го порядка (срезы ядра и точные тела): {time.time() - t1:.0f} с")
    el = elegant_driving()
    res = dict(turns=N, nsl=int(r.nsl), beta=beta, alpha=alpha, nux0=float(tw["nux"]), nuy0=float(tw["nuy"]),
               rows=rows, tbt=fit, normal_form={k: float(v) for k, v in nf.items()},
               normal_form_exact={k: float(v) for k, v in nfx.items()}, elegant=el, seconds=time.time() - t0)
    for k in ("dnux/dJx", "dnuy/dJx", "dnux/dJy", "dnuy/dJy"):
        ref, rx, e = nf.get(k), nfx.get(k), (el or {}).get(k)
        print(f"  {k:10s} TbT {fit.get(k, float('nan')):+.4g}   НФ (срезы ядра) {ref:+.4g}   НФ (точные тела) {rx:+.4g}"
              + (f"   elegant {e:+.4g}" if e is not None else ""))
    r.close()
    save("adts", res)
    return res


def elegant_driving():
    """Аналитика elegant реш. 26 (sila2026): dν/dJ и |h| первого порядка (twiss_output, compute_driving_terms).
    Нет elegant — None."""
    try:
        import verify_elegant as ve
        ve.use_machine("sila2026")
        d = ve._driving_terms()
        return {k: float(v) for k, v in d.items()}
    except Exception as e:                                       # noqa: BLE001
        print(f"  [elegant] недоступен: {e}")
        return None


# ============================================================================ RDT
ELEGANT_H = {"f3000": "h30000", "f1200": "h21000", "f1020": "h10200", "f1002": "h10020"}


def exp_rdt(quick=False):
    """RDT по линиям пооборотного спектра у плоскости наблюдения против первого порядка модели (lattice_rdts) и
    |h| elegant. Две амплитуды — проверка, что линии в первом порядке (|f| от амплитуды не зависит)."""
    t0 = time.time()
    r = ring("off")
    tw = ra.twiss(r); beta, alpha = obs(tw)
    co = np.asarray(ra.closed_orbit(r), float)
    N = 1024 if quick else 2048
    amps = [(0.15, 0.06), (0.3, 0.12), (0.6, 0.24)]
    T = r.track_tbt(co + np.array([[a * 1e-3, 0, b * 1e-3, 0, 0, 0] for a, b in amps]), N)
    names = ["f3000", "f1200", "f1020", "f1002"]
    meas = []
    for (a, b), tr in zip(amps, T):
        s = sp.spectrum(tr[:N], beta, alpha, orbit=co, n_lines=24)
        f = sp.rdt_from_lines(s, names)
        meas.append(dict(ax_mm=a, ay_mm=b, Jx=s["Jx"], Jy=s["Jy"], f={k: [v.real, v.imag] for k, v in f.items()},
                         lines_x=[[float(q), float(abs(A))] for q, A in zip(*s["x"])],
                         lines_y=[[float(q), float(abs(A))] for q, A in zip(*s["y"])],
                         ids_x=sp.identify(s["x"][0], s["nux"], s["nuy"]),
                         ids_y=sp.identify(s["y"][0], s["nux"], s["nuy"])))
    fm, hm = sp.lattice_rdts(r, names, tw)
    el = elegant_driving()
    nux, nuy = float(tw["nux"]), float(tw["nuy"])
    tab = []
    for k in names:
        (j, kk, l, m), _p, _ln = sp.RDT_LINES[k]
        den = abs(1 - np.exp(2j * math.pi * ((j - kk) * nux + (l - m) * nuy)))
        row = dict(name=k, model_f=abs(fm[k]), model_h=abs(hm[k]), model_phase=float(np.angle(fm[k])),
                   elegant_h=(el or {}).get(ELEGANT_H[k]))
        for q, M in zip(amps, meas):
            v = M["f"].get(k)
            row[f"tbt_f_{q[0]}"] = math.hypot(*v) if v else None
            row[f"tbt_phase_{q[0]}"] = math.atan2(v[1], v[0]) if v else None
        mid = row.get(f"tbt_f_{amps[1][0]}")
        row["tbt_h"] = mid * den if mid else None
        tab.append(row)
        e = row["elegant_h"]
        print(f"  {k}: |f| TbT {', '.join(f'{row[f'tbt_f_{q[0]}']:.4g}' if row[f'tbt_f_{q[0]}'] else '—' for q in amps)}"
              f" | модель {row['model_f']:.4g} | |h| TbT {row['tbt_h'] or float('nan'):.4g}, модель {row['model_h']:.4g}"
              + (f", elegant {e:.4g}" if e is not None else ""))
    res = dict(turns=N, beta=beta, alpha=alpha, nux=nux, nuy=nuy, amps=amps, table=tab, meas=meas, elegant=el,
               seconds=time.time() - t0)
    r.close()
    save("rdt", res)
    return res


# ============================================================================ AC-диполь
def exp_acdipole(quick=False):
    """AC-диполь (горизонтальный, ν_d = νx + 0,01): вынужденные колебания на плато в 400 BPM против формулы
    (две бегущие волны, ±ν_d) и свободные колебания после выключения — от длины подъёма/спада (адиабатичность)."""
    t0 = time.time()
    r = ring("off")
    tw = ra.twiss(r)
    co = np.asarray(ra.closed_orbit(r), float)    # старт — с замкнутой орбиты: из нуля — свободные 8,7 мкм сразу
    trev = r.circumference / C_LIGHT
    nux = float(tw["nux"]) % 1.0
    gaps = drift_gaps(r, 0.5)
    j = max(gaps, key=lambda g: tw["betax"][g])
    d = 0.5 * (r.s_in[j + 1] - r.s_out[j])
    pt, nrm = gap_plane(r, j, d)
    tk = twiss_at_gap(tw, r, j, d)
    dq = 0.01
    nud = nux + dq
    theta = 0.5e-6
    mon = monitors(r)
    F = 1024 if quick else 2048
    FREE = 1024
    variants = [0, 200, 1000] if not quick else [0, 400]
    out = []
    for R in variants:
        dur = (2 * R + F) * trev
        w = wf.tone(1.0, nud / trev).windowed(0.0, R * trev, F * trev, R * trev, "cosine") if R else \
            wf.tone(1.0, nud / trev).windowed(0.0, 0.0, F * trev, 0.0, "linear")
        K = [dict(kicker_id="acd", center=pt, normal=nrm, shape="wave", duration=dur, rise=0.0, theta_x=theta,
                  theta_y=0.0, delay=0.0, period=None, wave=w)]
        r.set_kickers(K)
        n_tot = 2 * R + F + FREE
        B = r.track_bpm(np.array([co]), n_tot, mon)[0]                     # (turns, k, 6)
        a0 = R + 256                                                          # плато, после подъёма и установления
        X = B[a0:a0 + F - 512, :, 0]
        amp, ph = sp.driven_optics(X, nud)
        model = np.empty(len(mon))
        for i, jj in enumerate(mon):
            dpsi = tk["psix"] - tw["psix"][jj]
            if dpsi < 0:
                dpsi += 2 * math.pi * float(tw["nux"])
            model[i] = sp.driven_amplitude(theta, tk["betax"], dpsi, tw["betax"][jj], float(tw["nux"]), nud)[0]
        free = B[2 * R + F + 64:, :, 0]                                       # после выключения
        famp = []
        for i in range(0, len(mon), 10):
            f, a = sp.lines(free[:, i].astype(complex), 3)
            A = sp.find_line(f, a, nux, 5e-3)
            famp.append(2 * abs(A) if A is not None else 0.0)
        rel = amp / model - 1
        out.append(dict(ramp_turns=R, max_rel_err=float(np.nanmax(np.abs(rel))), rms_rel_err=float(np.sqrt(np.nanmean(rel ** 2))),
                        driven_mean_um=float(np.nanmean(amp) * 1e6), free_mean_um=float(np.mean(famp) * 1e6),
                        free_over_driven=float(np.mean(famp) / np.nanmean(amp)),
                        amp_um=(amp * 1e6).tolist(), model_um=(model * 1e6).tolist(),
                        s_bpm=[float(r.s_out[q]) for q in mon], betax_bpm=[float(tw["betax"][q]) for q in mon],
                        x_tbt_bpm0_um=((B[:, 0, 0] - B[0, 0, 0]) * 1e6).tolist()))
        print(f"  подъём {R} об.: вынужденная {out[-1]['driven_mean_um']:.2f} мкм (|изм/формула − 1| ≤ "
              f"{out[-1]['max_rel_err']:.1e}), свободная после выключения {out[-1]['free_mean_um']:.3f} мкм "
              f"({out[-1]['free_over_driven']:.1e} от вынужденной)")
    r.set_kickers([])
    res = dict(nux=float(tw["nux"]), nu_d=nud, theta=theta, kicker=dict(j=j, s=float(r.s_out[j] + d), **tk),
               flat_turns=F, free_turns=FREE, variants=out, seconds=time.time() - t0)
    r.close()
    save("acdipole", res)
    return res


# ============================================================================ 6D: CBM0, джиттер, петля
def ring6(**kw):
    r = ring("mean", rf=True, **kw)
    co = ra.closed_orbit(r, dims=6)
    _, M = ra.one_turn_matrix(r, orbit=co)
    dm = ra.damping_from_matrix(M, r.circumference)
    return r, co, M, dm


def _lockin(sig, f_turn):
    """Комплексная амплитуда синусоиды с частотой f_turn (доля частоты обращения) в сигнале: окно Ханна."""
    n = np.arange(len(sig)); w = np.hanning(len(sig))
    s = np.asarray(sig, float) - np.mean(sig)
    return 2.0 * np.sum(w * s * np.exp(-2j * math.pi * f_turn * n)) / np.sum(w)


def _parallel(fn, items, workers=None):
    workers = workers or min(len(items), max(1, (os.cpu_count() or 4) - 1))
    with ThreadPoolExecutor(workers) as ex:
        return list(ex.map(fn, items))


def exp_cbm0(quick=False):
    """Модуляция фазы ВЧ тоном A·sin(2πf t) около частоты синхротронных колебаний: установившаяся амплитуда δ и
    сигнал горизонтального BPM с наибольшей дисперсией → резонанс; подгонка f_s, τ_s по осциллятору с затуханием
    против матрицы оборота. На f ≈ f_s — сигнал всех BPM против |η|·δ (утечка энергии в горизонтальную орбиту)."""
    t0 = time.time()
    r, co, M, dm = ring6()
    trev = r.circumference / C_LIGHT
    nus, taus = float(dm["s"]["tune"]), float(dm["s"]["tau_turns"])
    fs = nus / trev
    tw4 = ra.twiss(ring("off"))
    mon = monitors(r)
    eta = np.array([tw4["etax"][q] for q in mon])
    jb = mon[int(np.argmax(np.abs(eta)))]
    A = 0.01                                                             # амплитуда модуляции фазы, градусы
    ratios = [0.6, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.4] if quick else \
        [0.4, 0.6, 0.75, 0.85, 0.9, 0.95, 0.98, 1.0, 1.02, 1.05, 1.1, 1.15, 1.25, 1.5, 2.0]
    W = 2048
    settle = int(min(30000, max(4000, 5 * taus)))
    print(f"[CBM0] νs {nus:.5f} (f_s {fs:.1f} Гц), τs {taus:.0f} об.; установление {settle} об., окно {W}")

    def one(q):
        rr, coq = r.clone(), co                                          # копия кольца (~30 мс), свой поток
        rr.set_threads(1)
        f = q * fs
        rr.set_rf_mod(phase=wf.tone(A, f))
        a = rr.track(np.array([coq]), settle)[0]
        B = rr.track_bpm(np.array([a]), W, [jb], turn0=settle)[0]       # продолжение: turn0 — те же часы
        T = rr.track_tbt(np.array([a]), W, turn0=settle)[0][1:]
        rr.close()
        ft = f * trev
        zd = _lockin(T[:, 5], ft); zx = _lockin(B[:, 0, 0], ft)
        zt = _lockin(T[:, 4], ft)
        return dict(ratio=q, f_hz=f, delta_amp=abs(zd), delta_phase=float(np.angle(zd)), x_amp_um=abs(zx) * 1e6,
                    t_amp_ps=abs(zt) / C_LIGHT * 1e12)
    pts = _parallel(one, ratios)
    f = np.array([p["f_hz"] for p in pts]); y = np.array([p["delta_amp"] for p in pts])

    def model(p, ff):
        C, f0, tau = p
        return C * ff * f0 ** 2 / np.sqrt((f0 ** 2 - ff ** 2) ** 2 + (ff / (math.pi * tau)) ** 2)
    from scipy.optimize import least_squares
    p0 = [y.max() * (fs / (math.pi * taus * trev)) / fs, fs, taus * trev]
    fitr = least_squares(lambda p: (model(p, f) - y) / y.max(), p0, x_scale=[p0[0], fs * 0.01, p0[2]])
    C, f0, tau = fitr.x
    # BPM-картина на резонансе: все мониторы против |η|·δ
    rr, coq = r.clone(), co
    rr.set_rf_mod(phase=wf.tone(A, f0))
    a = rr.track(np.array([coq]), settle)[0]
    B = rr.track_bpm(np.array([a]), W, mon, turn0=settle)[0]
    T = rr.track_tbt(np.array([a]), W, turn0=settle)[0][1:]
    rr.close()
    zd = _lockin(T[:, 5], f0 * trev)
    xb = np.array([abs(_lockin(B[:, i, 0], f0 * trev)) for i in range(len(mon))])
    corr = float(np.corrcoef(xb, np.abs(eta) * abs(zd))[0, 1])
    res = dict(nus=nus, fs_hz=fs, taus_turns=taus, trev=trev, A_deg=A, settle=settle, window=W, bpm=jb,
               eta_bpm=float(tw4["etax"][jb]), points=pts, fit=dict(C=C, fs_hz=f0, tau_s=tau, tau_turns=tau / trev),
               bpm_pattern=dict(x_amp_um=(xb * 1e6).tolist(), eta=eta.tolist(), delta_amp=abs(zd),
                                s=[float(r.s_out[q]) for q in mon], corr=corr),
               seconds=time.time() - t0)
    print(f"[CBM0] подгонка: f_s {f0:.1f} Гц (матрица {fs:.1f}), τ_s {tau / trev:.0f} об. (матрица {taus:.0f}); "
          f"BPM ∝ |η|·δ: корреляция {corr:.4f}; {time.time() - t0:.0f} с")
    r.close()
    save("cbm0", res)
    return res


def exp_jitter(quick=False):
    """Белый (в полосе) шум фазы ВЧ σ_φ → СКО момента прихода сгустка σ_τ и энергии σ_δ по трекингу (несколько
    реализаций) против интеграла спектра шума с откликом осциллятора (f_s, τ_s по матрице оборота)."""
    t0 = time.time()
    r, co, M, dm = ring6()
    trev = r.circumference / C_LIGHT
    V, h, _E = machine_rf()
    nus, taus = float(dm["s"]["tune"]), float(dm["s"]["tau_turns"])
    fs = nus / trev
    sig = 0.01                                                           # СКО фазы, градусы
    f_lo, f_hi = 10.0, 20e3
    N = 12000 if quick else 30000
    settle = int(min(N // 3, 4 * taus))
    seeds = list(range(4 if quick else 8))

    def one(seed):
        rr, coq = r.clone(), co
        rr.set_threads(1)
        noise = wf.band_noise(sig, f_lo, f_hi, trev / 4, (N + 10) * trev, seed=seed)
        rr.set_rf_mod(phase=noise)
        T = rr.track_tbt(np.array([coq]), N)[0][1:]
        rr.close()
        tt = T[settle:, 4] / C_LIGHT; dd = T[settle:, 5]
        return dict(seed=seed, sigma_t_fs=float(np.std(tt)) * 1e15, sigma_delta=float(np.std(dd)),
                    t_trace_fs=((T[::20, 4] - coq[4]) / C_LIGHT * 1e15).tolist())
    runs = _parallel(one, seeds)
    r.close()
    # предсказание: фаза сгустка следует за фазой ВЧ с откликом H(f) = f_s²/(f_s² − f² + i·f/(π τ))
    f = np.linspace(f_lo, f_hi, 200001)
    S = (math.radians(sig) ** 2) / (f_hi - f_lo)
    H = fs ** 2 / np.sqrt((fs ** 2 - f ** 2) ** 2 + (f / (math.pi * taus * trev)) ** 2)
    frf = h / trev
    sig_t = math.sqrt(np.trapezoid(S * H ** 2, f)) / (2 * math.pi * frf)
    res = dict(sigma_phase_deg=sig, band_hz=[f_lo, f_hi], turns=N, settle=settle, fs_hz=fs, taus_turns=taus,
               f_rf=frf, runs=runs, sim_sigma_t_fs=float(np.sqrt(np.mean([q["sigma_t_fs"] ** 2 for q in runs]))),
               sim_sigma_t_fs_spread=float(np.std([q["sigma_t_fs"] for q in runs])),
               sim_sigma_delta=float(np.sqrt(np.mean([q["sigma_delta"] ** 2 for q in runs]))),
               pred_sigma_t_fs=sig_t * 1e15, pred_no_resonance_fs=math.radians(sig) / (2 * math.pi * frf) * 1e15,
               seconds=time.time() - t0)
    print(f"[джиттер] σφ {sig}° в {f_lo:g}–{f_hi:g} Гц: σ_τ трекинг {res['sim_sigma_t_fs']:.1f} ± "
          f"{res['sim_sigma_t_fs_spread']:.1f} фс, модель {res['pred_sigma_t_fs']:.1f} фс (без резонанса "
          f"{res['pred_no_resonance_fs']:.1f}); σ_δ {res['sim_sigma_delta']:.2e}; {time.time() - t0:.0f} с")
    save("jitter", res)
    return res


def exp_phaseloop(quick=False):
    """Фаза ВЧ как актуатор: сгусток с начальным δ₀ = 5·10⁻⁴; петля каждые M оборотов ставит φ = φ₀ + u,
    u = g·δ/|cos φ₀|·180/π·(E/eV). Фаза держится до следующего обновления, поэтому удар энергии −g·δ приходит
    КАЖДЫЙ оборот: ожидаемое затухание амплитуды 1/τ = g/2 + 1/τ_s (задержка до M оборотов — поправка).
    Затухание огибающей δ с петлёй и без."""
    t0 = time.time()
    V, h, E = machine_rf()
    M = 4
    N = 4000 if quick else 6000
    gains = [0.0, 0.002, 0.005, 0.01]
    d0 = 5e-4
    r, co, _M0, dm = ring6()

    def one(g):
        rr, coq = r.clone(), co
        rr.set_threads(1)
        st = np.array([coq + np.array([0, 0, 0, 0, 0, d0])])
        tr = [st[0].copy()]
        cphi = abs(math.cos(math.radians(RF_PHASE)))
        for k in range(0, N, M):
            dd = float(st[0, 5] - coq[5])
            u = g * dd * (E / V) / cphi * 180.0 / math.pi if g else 0.0
            if g:
                rr.set_rf(phase_deg=RF_PHASE + u)
            T = rr.track_tbt(st, M, turn0=k)[0]
            tr.extend(T[1:]); st = T[-1:].copy()
        rr.close()
        tr = np.array(tr)
        dd = tr[:, 5] - coq[5]
        env = np.array([np.max(np.abs(dd[i:i + 300])) for i in range(0, len(dd) - 300, 150)])
        cen = np.arange(len(env)) * 150 + 150
        ok = env > env[0] * 1e-3
        tau = -1.0 / np.polyfit(cen[ok][:max(3, int(ok.sum() * 0.6))], np.log(env[ok][:max(3, int(ok.sum() * 0.6))]), 1)[0]
        ts = float(dm["s"]["tau_turns"])
        return dict(gain=g, tau_turns=float(tau), delta_trace=dd[::5].tolist(), taus_matrix=ts,
                    tau_pred=1.0 / (0.5 * g + 1.0 / ts))
    runs = _parallel(one, gains)
    r.close()
    for q in runs:
        print(f"  петля g = {q['gain']:g}: τ огибающей δ {q['tau_turns']:.0f} об. (ожидание 1/(g/2 + 1/τ_s) "
              f"{q['tau_pred']:.0f}; без петли по матрице {q['taus_matrix']:.0f})")
    res = dict(period_turns=M, turns=N, delta0=d0, runs=runs, seconds=time.time() - t0)
    save("phaseloop", res)
    return res


# ============================================================================ RF-KO
def exp_rfko(quick=False):
    """Резонансное возбуждение пучка свипом частоты горизонтального кикера через νx (RF-KO, «чистка» сгустков):
    согласованный пучок (равновесные эмиттансы по ISR), камеры установки; доля потерь и рост действия по силе удара."""
    t0 = time.time()
    r, co, M, dm = ring6(apertures="db")
    trev = r.circumference / C_LIGHT
    rq = ring("mean", rf=True)
    from synchrotronsim import beam as bm
    try:
        Mi, B = ra.isr_diffusion_matrix(rq, co)
        _S, em = ra.equilibrium_moments(Mi, B)
        em = [float(em[0]), max(float(em[0]) * 0.1, float(em[1])), float(em[2])]
    except Exception as e:                                               # noqa: BLE001
        print(f"  [RF-KO] равновесие ISR не посчитано ({e}); эмиттансы — допущение")
        em = [42e-12, 4.2e-12, 1e-6]
    rq.close()
    tw = ra.twiss(ring("off"))
    nux = float(tw["nux"]) % 1.0
    n = 32 if quick else 64
    bunch = bm.matched_gaussian(M, n, em, co, seed=3)
    gaps = drift_gaps(r, 0.5)
    j = max(gaps, key=lambda g: tw["betax"][g])
    d = 0.5 * (r.s_in[j + 1] - r.s_out[j])
    pt, nrm = gap_plane(r, j, d)
    Nsw = 2000 if quick else 3000
    N = Nsw + 500
    f0, f1 = (nux - 0.02) / trev, (nux + 0.02) / trev
    thetas = [0.0, 1e-6, 3e-6, 10e-6, 20e-6, 40e-6] if not quick else [0.0, 3e-6, 20e-6]

    def one(th):                                   # по очереди: частицы пучка считает OpenMP (все потоки)
        w = wf.chirp(1.0, f0, f1, Nsw * trev, ramp=50 * trev)
        r.set_kickers([dict(kicker_id="ko", center=pt, normal=nrm, shape="wave", duration=Nsw * trev, rise=0.0,
                            theta_x=th, theta_y=0.0, delay=0.0, period=None, wave=w)] if th else [])
        T = r.track_tbt(bunch, N)
        alive = np.all(np.isfinite(T), axis=2).mean(axis=0)
        x = T[:, :, 0] - co[0]
        with np.errstate(all="ignore"):
            rmsx = np.sqrt(np.nanmean(x ** 2, axis=0))
        print(f"    θ = {th * 1e6:g} мкрад: {time.time() - t0:.0f} с", flush=True)
        return dict(theta=th, alive=alive[::10].tolist(), rms_x_um=(rmsx[::10] * 1e6).tolist(),
                    lost_frac=float(1 - alive[-1]), final_rms_x_um=float(rmsx[-1] * 1e6))
    runs = [one(th) for th in thetas]
    for q in runs:
        print(f"  θ = {q['theta'] * 1e6:.1f} мкрад: потеряно {q['lost_frac'] * 100:.0f} %, СКО x в конце "
              f"{q['final_rms_x_um']:.1f} мкм")
    # Широкий свип νx − 0,02 → νx + 0,16 (через резонанс 4νx у 0,25): учёт мест и оборотов потерь (track_loss)
    Nw = 3000 if quick else 6000
    nu0, nu1 = nux - 0.02, nux + 0.16
    wide = []
    for th in ((40e-6,) if quick else (10e-6, 40e-6)):
        w = wf.chirp(1.0, nu0 / trev, nu1 / trev, Nw * trev, ramp=50 * trev)
        r.set_kickers([dict(kicker_id="ko", center=pt, normal=nrm, shape="wave", duration=Nw * trev, rise=0.0,
                            theta_x=th, theta_y=0.0, delay=0.0, period=None, wave=w)])
        L = r.track_loss(bunch, Nw + 500)
        lost = ~np.asarray(L["alive"], bool)
        tl = np.asarray(L["turn"])
        alive = [1.0 - float(np.mean(lost & (tl <= k))) for k in range(0, Nw + 500, 10)]
        nu_at = (nu0 + (nu1 - nu0) * np.clip(tl[lost] / Nw, 0, 1)).tolist() if lost.any() else []
        wide.append(dict(theta=th, alive=alive, lost_frac=float(lost.mean()), lost_turns=tl[lost].tolist(),
                         lost_s=np.asarray(L["s"])[lost].tolist(), nu_drive_at_loss=nu_at))
        print(f"  широкий свип, θ = {th * 1e6:g} мкрад: потеряно {lost.mean() * 100:.0f} %; частота удара при потере "
              f"{(np.median(nu_at) if nu_at else float('nan')):.4f}; {time.time() - t0:.0f} с", flush=True)
    r.set_kickers([])
    r.close()
    res = dict(nux=nux, f_sweep_hz=[f0, f1], sweep_turns=Nsw, turns=N, n_particles=n, emittances=em,
               kicker=dict(j=j, betax=float(tw["betax"][j])), runs=runs,
               wide=dict(f_sweep_hz=[nu0 / trev, nu1 / trev], nu_span=[nu0, nu1], sweep_turns=Nw, turns=Nw + 500,
                         runs=wide),
               beam_note="matched_gaussian с rms-эмиттансом (исправлен 2026-11-30; прежний прогон — ε/2)",
               seconds=time.time() - t0)
    save("rfko", res)
    return res


EXPS = dict(adts=exp_adts, rdt=exp_rdt, acdipole=exp_acdipole, cbm0=exp_cbm0, jitter=exp_jitter,
            phaseloop=exp_phaseloop, rfko=exp_rfko)


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)     # строки сразу — ход длинных опытов виден в логе
    ap = argparse.ArgumentParser(description="опыты с временными возбудителями (реш. 26)")
    ap.add_argument("--exp", default="all", help="adts|rdt|acdipole|cbm0|jitter|phaseloop|rfko|all (через запятую)")
    ap.add_argument("--quick", action="store_true", help="короткие записи и меньше точек")
    a = ap.parse_args()
    names = list(EXPS) if a.exp == "all" else [s.strip() for s in a.exp.split(",") if s.strip()]
    for nm in names:
        if nm not in EXPS:
            ap.error(f"нет опыта {nm!r}")
        print(f"=== {nm}")
        EXPS[nm](a.quick)


if __name__ == "__main__":
    main()
