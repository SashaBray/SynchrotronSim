# -*- coding: utf-8 -*-
"""Коррекция связи и вертикальной дисперсии скью-ручками по RDT f1001/f1010 и ηy в BPM (инструмент 6 обзора).

Машина с ошибками установки (errors.perturbed_workspace, допуски element_errors.csv × --frac) → коррекция орбиты
(orbit_correct.refine, SVD по всем строкам) → НАБЛЮДАЕМЫЕ в BPM → скью-ручки → собственный εy (метод Чао).

НАБЛЮДАЕМЫЕ (synchrotronsim.coupling — точные, по нормальным модам машины): f1001, f1010 в каждом BPM в той
форме, в какой их даёт анализ пооборотных данных, и вертикальная дисперсия ηy. Измерение — с ошибками приборов:
  крен BPM θ (σ --bpm-roll, на машину): x' = x − θy, y' = y + θx у векторов мод и у дисперсии (ηy' = ηy + θ·ηx);
  шум RDT σ_f (--f-noise, комплексный, на BPM) и шум ηy σ_η (--eta-noise, м; разрешение BPM / δ при
  измерении сдвигом частоты ВЧ). Сигналы нормируются ОПТИКОЙ МОДЕЛИ (идеальной машины), как у анализа на
  реальной установке.

РУЧКИ: скью-градиент ks (DSK ядра) — у корректоров (--knobs corr: скью-составляющая обмоток c1…c4, 120 мест)
или у каждого --step-го квадруполя (--knobs quad). Отклик J = ∂(наблюдаемые)/∂ks — разностями на идеальной
машине (линеен по ks), кэш. Шаг: Δks = −J⁺·b (обрезка сингулярных чисел --rcond), --iters итераций по
наблюдаемым настоящей машины.

МЕТОДЫ (--methods): rdt — только f1001/f1010; eta — только ηy; rdt+eta — вместе, вес ηy:
  b = [Re/Im f1001, Re/Im f1010, w·ηy/√βy] (ηy/√βy — вклад в инвариант H_y ∝ εy; --w-eta, м^(−1/2)).

ЦЕЛЬ — собственный εy (Чао: isr_diffusion_matrix + equilibrium_moments на кольце mean + ВЧ). Сравнение
методов, вклад ошибок измерения (пол εy) — опыт CesrTA (PRST-AB 17): вертикальная дисперсия упирается в
систематику BPM.

    py -3.14 coupling_correct.py --seeds 0-19 --frac 0.5 --workers 8            # ансамбль, все методы
    py -3.14 coupling_correct.py --seeds 0-9 --methods "rdt,rdt+eta@10,rdt+eta@30"   # вес ηy в имени метода
    py -3.14 coupling_correct.py --seeds 0-9 --bpm-roll 100e-6 --eta-noise 10e-6 --tag meas   # ошибки измерения
    py -3.14 coupling_correct.py --seeds 3 --example --tag example             # профили в BPM до/после
    py -3.14 coupling_correct.py --validate                                     # сверки движков → validate.json
    py -3.14 coupling_correct.py --report                                       # HTML по всем итогам
"""
import argparse
import hashlib
import json
import math
import os
import pickle
import shutil
import sys
import tempfile
import time

os.environ.setdefault("SS_SECTOR", "1")
import numpy as np

import errors as errmod
import orbit_correct as oc
import ring_analysis as ra
import ring_cpp as rc
from synchrotronsim import coupling as cp

LAT = 26
NSL = 8                                   # срезы наладки (кэш отклика орбиты orbit_resp_exp26_nsl8.pkl)
RF_PHASE = 165.0
ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "workspace", "results", "coupling")
RES = os.path.join(ROOT, "workspace", "results")
METHODS = ("rdt", "eta", "rdt+eta")


def machine_rf():
    from synchrotronsim.machines import info_of
    from synchrotronsim.store import open_store
    inf = info_of(open_store().machine(LAT))
    return float(inf["rf"][0]), float(inf["rf"][1]), float(inf.get("energy_mev", 6000.0))


def ring(ws=None, radiation="off", rf=False, nsl=NSL):
    V, h, E = machine_rf()
    rfd = dict(volt_mv=V, harmonic=h, phase_deg=RF_PHASE) if rf else None
    kw = dict(lattice=LAT, rf=rfd, radiation=radiation, design_mev=E, apertures=None, nsl=nsl)
    if ws:
        kw["ws"] = ws
    return rc.CppRing(**kw)


def knob_indices(ideal, which="corr", step=1):
    if which == "corr":
        return list(oc.corrector_indices(ideal))[::step]
    if which == "quad":
        return [j for j, k in enumerate(ideal.kinds) if k == "quad"][::step]
    raise ValueError(f"--knobs: corr | quad, не {which!r}")


def monitors(ring_):
    return [j for j, k in enumerate(ring_.kinds) if k == "monitor"]


# ---------------------------------------------------------------- наблюдаемые
def _rot(V, th):
    """Векторы мод в рамке BPM, повёрнутой на θ (x' = x − θ·y, y' = y + θ·x; импульсы так же)."""
    out = V.copy()
    out[:, 0] = V[:, 0] - th * V[:, 2]; out[:, 1] = V[:, 1] - th * V[:, 3]
    out[:, 2] = V[:, 2] + th * V[:, 0]; out[:, 3] = V[:, 3] + th * V[:, 1]
    return out


def observe(ring_, co, mon, norm, meas=None, rng=None):
    """Наблюдаемые в BPM: dict(f1001, f1010, etay (измеренные), true_f1001, true_f1010, true_etay, etax, nuI,
    nuII). norm — оптика модели в BPM: dict(betax, alphax, betay, alphay) (массивы по mon). meas — dict(roll
    (θ по BPM), f_noise, eta_noise) или None (идеальное измерение)."""
    c = cp.coupled_optics(ring_, orbit=co, et=False)
    VI, VII = c["VI"][mon], c["VII"][mon]
    etax, etay = c["etax"][mon], c["etay"][mon]
    tru = cp.coupling_rdts(VI, VII, norm["betax"], norm["alphax"], norm["betay"], norm["alphay"])
    out = dict(true_f1001=tru["f1001"], true_f1010=tru["f1010"], true_etay=etay, etax=etax,
               nuI=c["nuI"], nuII=c["nuII"], betaIy=c["betaIy"][mon], betaIIx=c["betaIIx"][mon])
    if meas is None:
        out.update(f1001=tru["f1001"], f1010=tru["f1010"], etay=etay)
        return out
    th = np.asarray(meas.get("roll", np.zeros(len(mon))), float)
    m = cp.coupling_rdts(_rot(VI, th), _rot(VII, th), norm["betax"], norm["alphax"], norm["betay"], norm["alphay"])
    f1, f2 = m["f1001"], m["f1010"]
    ey = etay + th * etax
    sf, se = float(meas.get("f_noise", 0.0)), float(meas.get("eta_noise", 0.0))
    if rng is not None and sf > 0:
        n = len(mon)
        f1 = f1 + sf * (rng.normal(size=n) + 1j * rng.normal(size=n)) / math.sqrt(2)
        f2 = f2 + sf * (rng.normal(size=n) + 1j * rng.normal(size=n)) / math.sqrt(2)
    if rng is not None and se > 0:
        ey = ey + se * rng.normal(size=len(mon))
    out.update(f1001=f1, f1010=f2, etay=ey)
    return out


def parse_method(spec, w_default):
    """'rdt+eta@30' → ('rdt+eta', 30.0); без @ — вес по умолчанию."""
    base, _, w = spec.partition("@")
    if base not in METHODS:
        raise ValueError(f"метод {base!r}: допустимы {METHODS}")
    return base, (float(w) if w else float(w_default))


def obs_vector(o, method, w_eta, sqrt_by):
    parts = []
    if method in ("rdt", "rdt+eta"):
        parts += [o["f1001"].real, o["f1001"].imag, o["f1010"].real, o["f1010"].imag]
    if method in ("eta", "rdt+eta"):
        parts.append(w_eta * o["etay"] / sqrt_by)
    return np.concatenate(parts)


# ---------------------------------------------------------------- отклик
def jacobian(ideal, kn, mon, norm, dks=1e-3, rebuild=False):
    """∂(f1001, f1010, ηy в BPM)/∂ks по ручкам kn — разностями на идеальной машине. Кэш по раскладке и оптике."""
    key = hashlib.sha1(repr((LAT, ideal.n_mag, round(ideal.circumference, 9), ideal.nsl, list(kn), list(mon), dks,
                             oc.optics_signature(ideal)))       # силы и срезы nsl_dev: другая оптика — пересчёт
                       .encode()).hexdigest()[:12]
    path = os.path.join(RES, f"coupling_jac_{key}.pkl")
    if not rebuild and os.path.exists(path):
        with open(path, "rb") as f:
            return pickle.load(f)
    t0 = time.time()
    co0 = np.asarray(ra.closed_orbit(ideal), float)
    o0 = observe(ideal, co0, mon, norm)
    nb, nk = len(mon), len(kn)
    J = dict(f1001=np.zeros((nb, nk), complex), f1010=np.zeros((nb, nk), complex), etay=np.zeros((nb, nk)))
    for i, k in enumerate(kn):
        ideal.apply_perturb(dsks=[(int(k), dks)])
        co = np.asarray(ra.closed_orbit(ideal), float)
        o = observe(ideal, co, mon, norm)
        for q in J:
            J[q][:, i] = (o[q] - o0[q]) / dks
    ideal.apply_perturb()
    J.update(kn=list(kn), mon=list(mon), dks=dks, seconds=time.time() - t0)
    with open(path, "wb") as f:
        pickle.dump(J, f)
    print(f"  отклик {nk} ручек × {nb} BPM: {time.time() - t0:.0f} с → {path}")
    return J


def jac_matrix(J, method, w_eta, sqrt_by):
    rows = []
    if method in ("rdt", "rdt+eta"):
        rows += [J["f1001"].real, J["f1001"].imag, J["f1010"].real, J["f1010"].imag]
    if method in ("eta", "rdt+eta"):
        rows.append(w_eta * J["etay"] / sqrt_by[:, None])
    return np.vstack(rows)


# ---------------------------------------------------------------- машина
def _apply(r, corr, thx, thy, kn, ks):
    r.apply_perturb(kicks=list(zip(corr, np.asarray(thx, float).tolist())),
                    vkicks=list(zip(corr, np.asarray(thy, float).tolist())),
                    dsks=[(int(k), float(v)) for k, v in zip(kn, ks) if v])


def _emit(rq, corr, thx, thy, kn, ks):
    _apply(rq, corr, thx, thy, kn, ks)
    co6 = np.asarray(ra.closed_orbit(rq, dims=6), float)
    if not np.all(np.isfinite(co6)):
        return np.full(3, np.nan)
    return cp.eigen_emittances(rq, co6)


def _arrays(o):
    """Профили в BPM для отчёта (пример одной машины)."""
    return dict(f1001_abs=np.abs(o["true_f1001"]).tolist(), f1010_abs=np.abs(o["true_f1010"]).tolist(),
                etay=np.asarray(o["true_etay"]).tolist(), betaIy=np.asarray(o["betaIy"]).tolist(),
                betaIIx=np.asarray(o["betaIIx"]).tolist())


def _stats(o, mon_by):
    rms = lambda a: float(np.sqrt(np.mean(np.abs(a) ** 2)))
    return dict(f1001_rms=rms(o["true_f1001"]), f1010_rms=rms(o["true_f1010"]), etay_rms=rms(o["true_etay"]),
                nuI=float(o["nuI"]), nuII=float(o["nuII"]))


def run_machine(seed, G):
    """Одна машина: ошибки → орбита → базовые наблюдаемые и εy → коррекция каждым методом. Возврат строки."""
    t0 = time.time()
    row = dict(seed=int(seed), frac=G["frac"])
    tmp = tempfile.mkdtemp(prefix="cpl_")
    r = rq = None
    try:
        tol = {k: {c: v * G["frac"] for c, v in d.items()} for k, d in G["tol"].items()}
        ws = errmod.perturbed_workspace(LAT, int(seed), tol, os.path.join(tmp, "ws"), G["cutoff"])
        r = ring(ws); rq = ring(ws, "mean", rf=True)
        if G.get("single_thread"):
            r.set_threads(1); rq.set_threads(1)
        resp, corr, mon, kn = G["resp"], G["resp"]["corr"], G["mon"], G["kn"]
        nc = len(corr)
        co, thx, thy = oc.refine(r, resp, np.zeros(nc), np.zeros(nc), None, iters=G["orbit_iters"])
        row["orbit_path"] = "refine"
        if co is None:                       # бутстрап гомотопией по амплитуде ошибок (численный приём, тот же RNG)
            def build(ff):
                t2 = {k: {c: v * ff for c, v in d.items()} for k, d in tol.items()}
                w2 = errmod.perturbed_workspace(LAT, int(seed), t2, os.path.join(tmp, f"h{ff:.3f}"), G["cutoff"])
                q = ring(w2)
                if G.get("single_thread"):
                    q.set_threads(1)
                return q
            h = oc.homotopy(build, resp, 0.012, fracs=(0.25, 0.5, 0.75, 1.0))
            if h is None:
                row["error"] = "орбита не найдена (и гомотопией)"
                return row
            co, thx, thy = oc.refine(r, resp, h["thx"], h["thy"], h["co"][:4], iters=G["orbit_iters"])
            row["orbit_path"] = "homotopy:" + "/".join(h["path"])
            if co is None:
                row["error"] = "орбита потерялась после гомотопии"
                return row
        orb = r.track_elements([co])[0]
        row.update(orbit_x=oc.rms(orb[mon, 0]), orbit_y=oc.rms(orb[mon, 2]),
                   orbit_y_sext=oc.rms(orb[G["sext"], 2]))
        rng = np.random.default_rng([int(seed), 0x636F]) if G["meas"] else None
        meas = None
        if G["meas"]:
            meas = dict(roll=rng.normal(0.0, G["meas"]["roll"], len(mon)) if G["meas"]["roll"] else np.zeros(len(mon)),
                        f_noise=G["meas"]["f_noise"], eta_noise=G["meas"]["eta_noise"])
        o = observe(r, co, mon, G["norm"])
        em = _emit(rq, corr, thx, thy, kn, np.zeros(len(kn)))
        row["base"] = dict(_stats(o, None), ex=float(em[0]), ey=float(em[1]))
        if G.get("example"):
            row["base"]["arrays"] = _arrays(o)
        for spec in G["methods"]:
            meth, w_eta = parse_method(spec, G["w_eta"])
            A = jac_matrix(G["J"], meth, w_eta, G["sqrt_by"])
            P = np.linalg.pinv(A, rcond=G["rcond"])
            ks = np.zeros(len(kn))
            hist = []
            for it in range(G["iters"]):
                _apply(r, corr, thx, thy, kn, ks)
                c_it = np.asarray(ra.closed_orbit(r), float)
                if not np.all(np.isfinite(c_it)):
                    hist.append(dict(error="орбита потерялась")); break
                om = observe(r, c_it, mon, G["norm"], meas, rng)
                b = obs_vector(om, meth, w_eta, G["sqrt_by"])
                ks = ks - P @ b
                hist.append(dict(_stats(om, None), resid=float(np.linalg.norm(b))))
            _apply(r, corr, thx, thy, kn, ks)
            c_f = np.asarray(ra.closed_orbit(r), float)
            of = observe(r, c_f, mon, G["norm"])
            emf = _emit(rq, corr, thx, thy, kn, ks)
            Lk = np.array([float(G["kn_L"][i]) for i in range(len(kn))])
            row[spec] = dict(_stats(of, None), ex=float(emf[0]), ey=float(emf[1]), hist=hist, w_eta=w_eta,
                             ksL_rms=float(np.sqrt(np.mean((ks * Lk) ** 2))), ksL_max=float(np.max(np.abs(ks * Lk))))
            if G.get("example"):
                row[spec]["arrays"] = _arrays(of)
                row[spec]["ksL"] = (ks * Lk).tolist()
    except Exception as e:                                         # noqa: BLE001
        row["error"] = f"{type(e).__name__}: {e}"[:300]
    finally:
        for x in (r, rq):
            if x is not None:
                x.close()
        shutil.rmtree(tmp, ignore_errors=True)
    row["sec"] = round(time.time() - t0, 1)
    return row


def environment(args):
    ideal = ring()
    mon = monitors(ideal)
    kn = knob_indices(ideal, args.knobs, args.step)
    co0 = np.asarray(ra.closed_orbit(ideal), float)
    c0 = cp.coupled_optics(ideal, orbit=co0, et=False)
    norm = dict(betax=c0["betaIx"][mon], alphax=c0["alphaIx"][mon], betay=c0["betaIIy"][mon], alphay=c0["alphaIIy"][mon])
    J = jacobian(ideal, kn, mon, norm)
    resp = oc.cached_response_matrix(ideal, LAT)
    tol = errmod.load_tolerances(args.tol)
    meas = None
    if args.bpm_roll or args.f_noise or args.eta_noise:
        meas = dict(roll=args.bpm_roll, f_noise=args.f_noise, eta_noise=args.eta_noise)
    G = dict(frac=args.frac, tol=tol, cutoff=2.5, resp=resp, mon=mon, kn=kn, kn_L=[ideal.mags[k].L for k in kn],
             sext=[j for j, k in enumerate(ideal.kinds) if k == "sext"], norm=norm, J=J,
             sqrt_by=np.sqrt(norm["betay"]), methods=args.methods.split(","), w_eta=args.w_eta, rcond=args.rcond,
             iters=args.iters, orbit_iters=4, meas=meas, example=bool(getattr(args, "example", False)),
             s_mon=np.asarray(ideal.s_out, float)[mon].tolist(), s_kn=np.asarray(ideal.s_out, float)[kn].tolist())
    ideal.close()
    return G


# ---------------------------------------------------------------- сверки (для отчёта)
def validate():
    """Сверки движков: (1) Сибирь + скью — f1001/f1010 точно (моды) ≡ анализ пооборотных данных ≡ первый порядок
    (по силе связи), Эдвардс–Тенг ≡ Рипкен; (2) реш. 26 + случайные скью — f в 400 BPM: первый порядок против
    точного, время; (3) хроматичность первого порядка против трекинга (Сибирь, реш. 26); (4) геометрические RDT
    реш. 26 — узлы против линий спектра (excite rdt.json). → validate.json"""
    from synchrotronsim import rdt, spectral as sp
    out = dict(siberia=[], lat26={}, xi={}, geom={})
    r = rc.CppRing(lattice=2, start_before_first_m=1.4335, design_mev=3000.0, nsl=8, radiation="off", apertures=None)
    q = [j for j, m in enumerate(r.mags) if m.kind == "quad"]
    for scale in (0.3, 1.0, 3.0, 10.0):
        ks = [(q[3], 0.004 * scale), (q[11], -0.003 * scale), (q[20], 0.005 * scale)]
        r.apply_perturb(dsks=ks)
        co = np.asarray(ra.closed_orbit(r), float)
        c = cp.coupled_optics(r, orbit=co)
        d = rdt.driving_terms(r, ["h10010", "h10100"], nodes=4)
        st = co.copy(); st[0] += 1e-4; st[2] += 5e-5
        tb = r.track_tbt([st], 2048)[0]
        i = -1
        spc = sp.spectrum(tb[:2048], (c["betaIx"][i], c["betaIIy"][i]), (c["alphaIx"][i], c["alphaIIy"][i]),
                          orbit=co, n_lines=8)
        fm = sp.rdt_from_lines(spc, ["f1001", "f1010"])
        rec = dict(scale=scale, nuI=c["nuI"], nuII=c["nuII"], gamma=float(c["gamma"][i]),
                   et_ripken=float(np.max(np.abs(c["gamma"] ** 2 * c["betaa"] / c["betaIx"] - 1))),
                   cminus=cp.closest_tune_approach(opt=d["opt"])["cminus"])
        for k, h in (("f1001", "h10010"), ("f1010", "h10100")):
            rec[k] = dict(exact=[c[k][i].real, c[k][i].imag], first=[d["f"][h].real, d["f"][h].imag],
                          tbt=[fm[k].real, fm[k].imag] if k in fm else None)
        out["siberia"].append(rec)
    r.apply_perturb()
    tw = ra.twiss(r); ch = ra.chromaticity(r, order=2)
    d = rdt.driving_terms(r, ["h11001", "h00111"], nodes=4)
    out["xi"]["siberia"] = dict(first=list(d["xi1"]), tracking=[float(ch["xi_x"][1]), float(ch["xi_y"][1])])
    r.close()
    r = ring(nsl=5)
    mon = monitors(r)
    quads = [j for j, k in enumerate(r.kinds) if k == "quad"]
    rng = np.random.default_rng(1)
    sel = rng.choice(quads, 20, replace=False)
    r.apply_perturb(dsks=[(int(a), float(b)) for a, b in zip(sel, rng.normal(0, 2e-3, 20))])
    t0 = time.time(); co = np.asarray(ra.closed_orbit(r), float); c = cp.coupled_optics(r, orbit=co); t1 = time.time()
    d = rdt.driving_terms(r, ["h10010", "h10100"], nodes=4, at=mon); t2 = time.time()
    rel = lambda a, b: float(np.max(np.abs(a - b)) / np.max(np.abs(a)))
    out["lat26"] = dict(n_mag=r.n_mag, n_bpm=len(mon), t_modes=t1 - t0, t_first=t2 - t1,
                        f1001_rms=float(np.sqrt(np.mean(np.abs(c["f1001"][mon]) ** 2))),
                        rel1001=rel(c["f1001"][mon], d["f_at"]["h10010"]), rel1010=rel(c["f1010"][mon], d["f_at"]["h10100"]),
                        s=np.asarray(r.s_out, float)[mon].tolist(),
                        exact1001=np.abs(c["f1001"][mon]).tolist(), first1001=np.abs(d["f_at"]["h10010"]).tolist())
    r.apply_perturb()
    ch = ra.chromaticity(r, order=2)
    d = rdt.driving_terms(r, ["h11001", "h00111", "h30000", "h21000", "h10200", "h10020"], nodes=4)
    out["xi"]["lat26"] = dict(first=list(d["xi1"]), tracking=[float(ch["xi_x"][1]), float(ch["xi_y"][1])])
    p = os.path.join(ROOT, "workspace", "results", "excite", "rdt.json")
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            m = json.load(f)
        meas = {}
        for q_ in m["meas"]:
            for k, v in q_["f"].items():
                meas.setdefault(k, []).append(abs(complex(*v)))
        model = {"f3000": abs(d["f"]["h30000"]), "f1200": abs(d["f"]["h21000"]), "f1020": abs(d["f"]["h10200"]),
                 "f1002": abs(d["f"]["h10020"])}
        out["geom"] = dict(model=model, tbt=meas, amps=[[q_["ax_mm"], q_["ay_mm"]] for q_ in m["meas"]])
    r.close()
    os.makedirs(OUT, exist_ok=True)
    pth = os.path.join(OUT, "validate.json")
    with open(pth, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1, default=float)
    print(f"→ {pth}")
    return out


_G = {}


def _init_worker(G):
    for v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[v] = "1"
    _G.update(G)


def _run_seed(seed):
    return run_machine(seed, _G)


def _seeds(txt):
    out = []
    for part in txt.split(","):
        if "-" in part:
            a, b = part.split("-"); out += list(range(int(a), int(b) + 1))
        elif part:
            out.append(int(part))
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    ap = argparse.ArgumentParser(description="Коррекция связи и вертикальной дисперсии по RDT/ηy (инструмент 6)")
    ap.add_argument("--seeds", default="0-4")
    ap.add_argument("--frac", type=float, default=1.0, help="масштаб допусков element_errors.csv")
    ap.add_argument("--tol", default=None, help="таблица допусков (по умолчанию element_errors.csv)")
    ap.add_argument("--knobs", default="corr", help="corr — скью у корректоров; quad — у квадруполей")
    ap.add_argument("--step", type=int, default=1, help="каждая step-я ручка")
    ap.add_argument("--methods", default=",".join(METHODS))
    ap.add_argument("--w-eta", type=float, default=30.0, help="вес ηy/√βy в rdt+eta, м^(−1/2) (скан: 30 — минимум εy)")
    ap.add_argument("--rcond", type=float, default=1e-3)
    ap.add_argument("--iters", type=int, default=3)
    ap.add_argument("--bpm-roll", type=float, default=0.0, help="СКО крена BPM, рад")
    ap.add_argument("--f-noise", type=float, default=0.0, help="СКО шума RDT на BPM")
    ap.add_argument("--eta-noise", type=float, default=0.0, help="СКО шума ηy на BPM, м")
    ap.add_argument("--workers", type=int, default=1, help="машин параллельно (процессы, по потоку на кольцо)")
    ap.add_argument("--tag", default="")
    ap.add_argument("--report", action="store_true", help="HTML по всем итогам workspace/results/coupling")
    ap.add_argument("--validate", action="store_true", help="сверки движков → validate.json")
    ap.add_argument("--example", action="store_true", help="сохранить профили в BPM (пример машины для отчёта)")
    a = ap.parse_args()
    if a.report:
        import coupling_report
        coupling_report.main([])
        return
    if a.validate:
        validate()
        return
    t0 = time.time()
    G = environment(a)
    print(f"ручек {len(G['kn'])} ({a.knobs}), BPM {len(G['mon'])}, методы {G['methods']}, допуски × {a.frac}"
          + (f", измерение {G['meas']}" if G["meas"] else ""))
    rows = []
    seeds = _seeds(a.seeds)
    if a.workers > 1:
        from concurrent.futures import ProcessPoolExecutor
        G["single_thread"] = True
        ex = ProcessPoolExecutor(max_workers=a.workers, initializer=_init_worker, initargs=(G,))
        it = ex.map(_run_seed, seeds)
    else:
        ex = None
        it = (run_machine(s, G) for s in seeds)
    for s, row in zip(seeds, it):
        rows.append(row)
        if "error" in row:
            print(f"  seed {s}: {row['error']} ({row.get('sec')} с)")
            continue
        b = row["base"]
        msg = f"  seed {s}: орбита y {row['orbit_y'] * 1e6:.1f} мкм; εy {b['ey'] * 1e12:.3f} пм, |f1001| {b['f1001_rms']:.4f}," \
              f" ηy {b['etay_rms'] * 1e3:.3f} мм"
        for m in G["methods"]:
            q = row.get(m, {})
            msg += f" | {m}: εy {q.get('ey', float('nan')) * 1e12:.4f} пм"
        print(msg + f"  ({row['sec']} с)")
    if ex is not None:
        ex.shutdown()
    os.makedirs(OUT, exist_ok=True)
    tag = a.tag or f"f{a.frac:g}_{a.knobs}{a.step}"
    p = os.path.join(OUT, f"ensemble_{tag}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(dict(args=vars(a), n_knobs=len(G["kn"]), n_bpm=len(G["mon"]), rows=rows, s_mon=G["s_mon"],
                       seconds=time.time() - t0), f, ensure_ascii=False, indent=1, default=float)
    print(f"→ {p}  ({time.time() - t0:.0f} с)")


if __name__ == "__main__":
    main()
