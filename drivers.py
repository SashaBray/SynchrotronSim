# -*- coding: utf-8 -*-
"""Драйверы опытов на кольце: MOGA (NSGA-II), чувствительность (Соболь, Моррис), план опыта, байесовская
оптимизация (в т. ч. безопасная), суррогат (полиномиальный хаос) — поверх единого оценщика
synchrotronsim.drivers (формат задач Xopt; мосты к Xopt/pymoo/SALib — synchrotronsim.drivers.adapters).

Ручки — относительные изменения сил семейств секступолей/октуполей (v = Δk/k₀, 0 — проект); хроматизм держат
две группы-замка. Метрики — synchrotronsim.drivers.ring (ДА по осям, аксептанс в точке старта, время жизни Тушека).

    py -3.14 drivers.py --driver nsga2 --pop 32 --gens 15 --workers 12 --tag moga26
    py -3.14 drivers.py --driver sobol --n 64 --outputs da_xp,da_yp,ma --workers 12 --tag sobol26
    py -3.14 drivers.py --driver morris --r 10 --tag morris26
    py -3.14 drivers.py --driver bo --safe --objectives da_xp:max --constraints "stable>0.5,ma>2.5" --iters 32 --batch 4
    py -3.14 drivers.py --driver sample --n 96 --method lhs --tag lhs26      # план для суррогата
    py -3.14 drivers.py --driver pce --from lhs26 --outputs da_xp,ma        # суррогат по готовому журналу
    py -3.14 drivers.py --driver surrogate-moga --from lhs26 --verify 8     # MOGA на суррогате + проверка трекингом

Пресет --preset sila26 (по умолчанию для решётки 26): ручки SD1A, SD1E (с SJ1A, SJ1E инжекционной ячейки),
OD1B, OD1D (с OJ1B, OJ1D); замки SF2A+SF2E(+SJ2A+SJ2E) и SD1B+SD1D(+SJ1B+SJ1D); границы секступолей ±0,3,
октуполей −1…+0,5. Свои ручки: --knobs "A=SD1A+SJ1A,B=OD1B" --lock "SF2A+SF2E;SD1B+SD1D" --bounds "A=-0.2:0.2".

Итог: workspace/results/drivers/<tag>.jsonl (журнал оценок; повторный запуск с тем же тегом продолжает с места
обрыва), <tag>_meta.json (постановка, параметры, сводка результата), <tag>.csv (для Excel: «;», запятая).
HTML — drivers_report.py --tag <tag>.
"""
import argparse
import json
import os
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np

from synchrotronsim.drivers import (VOCS, Evaluator, NSGA2, NSGA2Result, BayesOpt, GPModel, sample, saltelli_design,
                                    sobol_analysis, morris_design, morris_indices, fit_pce_auto, SurrogateFunction,
                                    read_journal, write_csv, parse_constraints, parse_objectives, parse_variables)
from synchrotronsim.drivers import ring as dring
from synchrotronsim.drivers.evaluator import jsonable

OUT = os.path.join("workspace", "results", "drivers")

PRESETS = {
    "sila26": dict(
        knobs={"SD1A": ["SD1A", "SJ1A"], "SD1E": ["SD1E", "SJ1E"], "OD1B": ["OD1B", "OJ1B"], "OD1D": ["OD1D", "OJ1D"]},
        lock=[["SF2A", "SF2E", "SJ2A", "SJ2E"], ["SD1B", "SD1D", "SJ1B", "SJ1D"]],
        bounds={"SD1A": [-0.3, 0.3], "SD1E": [-0.3, 0.3], "OD1B": [-1.0, 0.5], "OD1D": [-1.0, 0.5]}),
}


def parse_knobs(text):
    out = {}
    for part in (text or "").split(","):
        part = part.strip()
        if part:
            n, _, fams = part.partition("=")
            out[n.strip()] = [f.strip() for f in (fams or n).split("+") if f.strip()]
    return out


def parse_lock(text):
    if not text or text.strip().lower() in ("none", "0", "-"):
        return []
    return [[f.strip() for f in g.split("+") if f.strip()] for g in text.split(";") if g.strip()]


def build_problem(a):
    pre = PRESETS.get(a.preset or ("sila26" if a.lattice == 26 else ""), {})
    knobs = parse_knobs(a.knobs) if a.knobs else dict(pre.get("knobs", {}))
    if not knobs:
        raise SystemExit("нет ручек: задайте --knobs или --preset")
    lock = parse_lock(a.lock) if a.lock is not None else list(pre.get("lock", []))
    bounds = {k: list(v) for k, v in pre.get("bounds", {}).items() if k in knobs}
    bounds.update(parse_variables(a.bounds))
    for k in knobs:
        bounds.setdefault(k, [-0.3, 0.3])
    metrics = [m.strip() for m in a.metrics.split(",") if m.strip()]
    spec = dring.RingSpec(lattice=a.lattice, nsl=a.nsl, slices=a.slices, turns=a.turns, knobs=knobs, lock=lock,
                          metrics=metrics, ws=a.ws, ma_dmax=a.ma_dmax)
    if "life" in metrics:
        spec.life.update(lma_turns=a.lma_turns, lma_stride=a.lma_stride, lma_coarse=a.lma_coarse,
                         lma_fine=a.lma_fine)
    cons = parse_constraints(a.constraints)
    if lock and "xi_err" not in cons and a.xi_tol > 0:
        cons["xi_err"] = ["LESS_THAN", a.xi_tol]
    vocs = VOCS(variables={k: bounds[k] for k in knobs}, objectives=parse_objectives(a.objectives),
                constraints=cons)
    return spec, vocs


def design_point(vocs):
    """Проект (все ручки 0), если ноль внутри границ."""
    b = vocs.bounds
    x = np.zeros(vocs.n_var)
    return x[None] if np.all((b[:, 0] <= 0) & (b[:, 1] >= 0)) else None


def progress(t0):
    def f(rec, done, total):
        el = time.time() - t0
        bad = " ОШИБКА " + str(rec.get("_error_str")) if rec.get("_error") else ""
        if done == total or done % max(1, total // 8) == 0 or bad:
            print(f"    {done}/{total} ({el / 60:.1f} мин){bad}", flush=True)
    return f


def make_evaluator(a, spec, vocs, tag):
    t0 = time.time()
    return Evaluator(dring.evaluate, vocs, setup=dring.setup, setup_args=(spec,), workers=a.workers,
                     journal=os.path.join(OUT, f"{tag}.jsonl"), on_result=progress(t0), label=tag)


def save_meta(tag, meta):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"{tag}_meta.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(jsonable(meta), fh, ensure_ascii=False, indent=1)
    return path


def fmt_rec(r, vocs, extra=()):
    keys = vocs.names + vocs.objective_names + [c for c in vocs.constraint_names if c not in vocs.objective_names]
    keys += [k for k in extra if k not in keys]
    return "  ".join(f"{k} {r.get(k):+.3f}" if isinstance(r.get(k), float) else f"{k} {r.get(k)}" for k in keys)


def fit_models(vocs, rows, names, kind, max_degree, seed):
    """Суррогаты выходов names по записям rows: pce — полиномиальный хаос (степень по LOO), gp — гауссов процесс."""
    U = vocs.to_unit(vocs.variable_matrix(rows))
    models, info = {}, {}
    for o in names:
        y = np.array([float(r.get(o, np.nan)) if not r.get("_error") else np.nan for r in rows], float)
        if kind == "pce":
            m = fit_pce_auto(U, y, max_degree=max_degree)
            info[o] = dict(model="pce", degree=m.degree, loo=m.loo)
        else:
            m = GPModel(vocs.n_var, seed=seed).fit(U, y)
            info[o] = dict(model="gp", kernel=str(m.gp.kernel_))
        models[o] = m
    return models, info


def surrogate_moga(a, spec, vocs, tag, base, meta, t0):
    """MOGA на суррогате с дозаправкой. Раунд: модели по ВСЕМ проверенным трекингом точкам (план --from + проверки
    прошлых раундов) → NSGA-II на моделях → --verify точек фронта суррогата трекингом. Итог — фронт по настоящим
    оценкам (суррогат только предлагает кандидатов)."""
    names = list(dict.fromkeys(vocs.objective_names + vocs.constraint_names))
    rounds, verify = [], []
    with make_evaluator(a, spec, vocs, tag) as ev:
        for k in range(max(1, a.rounds)):
            data = base + [r for r in ev.history if not r.get("_error")]
            models, info = fit_models(vocs, data, names, a.model, a.max_degree, a.seed + k)
            sev = Evaluator(SurrogateFunction(vocs, models), vocs)
            sfront = NSGA2(vocs, sev, pop=a.pop, seed=a.seed + k).run(a.gens).front()
            if not sfront:
                print(f"  раунд {k + 1}: на суррогате нет допустимых точек", flush=True)
                break
            n = min(a.verify or 6, len(sfront))
            pick = [sfront[int(i)] for i in np.unique(np.linspace(0, len(sfront) - 1, n).round())]
            real = ev.evaluate_many([{q: p[q] for q in vocs.names} for p in pick])
            mae = {o: float(np.nanmean([abs(float(p.get(o, np.nan)) - float(r.get(o, np.nan)))
                                        for p, r in zip(pick, real)])) for o in vocs.objective_names}
            rounds.append(dict(round=k + 1, n_data=len(data), surrogate_front=len(sfront), mae=mae, models=info))
            for p, r in zip(pick, real):
                verify.append(dict(round=k + 1, surrogate={o: p.get(o) for o in vocs.objective_names},
                                   real={o: r.get(o) for o in names}, x={q: p[q] for q in vocs.names}))
            print(f"  раунд {k + 1} ({a.model}, точек {len(data)}): фронт суррогата {len(sfront)}; ошибка суррогата "
                  "на проверенных: " + ", ".join(f"{o} {v:.3f}" for o, v in mae.items())
                  + f" ({(time.time() - t0) / 60:.1f} мин)", flush=True)
            for v_ in verify[-len(pick):]:
                print("    суррогат " + " ".join(f"{q} {v:.3f}" for q, v in v_["surrogate"].items())
                      + " | трекинг " + " ".join(f"{q} {v:.3f}" for q, v in v_["real"].items()
                                                 if isinstance(v, float)), flush=True)
        tracked = [r for r in ev.history if not r.get("_error")]
    front = NSGA2Result(vocs=vocs, records=base + tracked, population=[]).front()
    base_front = NSGA2Result(vocs=vocs, records=base, population=[]).front()
    meta.update(rounds=rounds, verify=verify, front=front, base_front=base_front, model=a.model,
                n_tracked=len(tracked))
    print(f"[{tag}] фронт по трекингу: план {a.src} — {len(base_front)} точек, после раундов — {len(front)}:",
          flush=True)
    for r in front:
        print("    " + fmt_rec(r, vocs), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--driver", required=True,
                    choices=("nsga2", "sobol", "morris", "sample", "bo", "pce", "surrogate-moga"))
    ap.add_argument("--tag", default=None, help="имя прогона (журнал и итоги); по умолчанию <driver><lattice>")
    ap.add_argument("--lattice", type=int, default=26)
    ap.add_argument("--preset", default=None, help="набор ручек/замков/границ (sila26)")
    ap.add_argument("--knobs", default=None, help='"имя=СЕМ+СЕМ,…" — ручки (относит. изменение сил)')
    ap.add_argument("--lock", default=None, help='"СЕМ+СЕМ;СЕМ+СЕМ" — замки ξ1 x/y; none — без замков')
    ap.add_argument("--bounds", default="", help='"имя=lo:hi,…" поверх пресета')
    ap.add_argument("--metrics", default="da,ma", help="da, ma, life (Тушек трекингом — дорого)")
    ap.add_argument("--objectives", default="da_xp:max,ma:max")
    ap.add_argument("--constraints", default="stable>0.5", help='"имя>число,имя<число"')
    ap.add_argument("--xi-tol", type=float, default=0.1, help="ограничение xi_err при замках (0 — не ставить)")
    ap.add_argument("--nsl", type=int, default=8)
    ap.add_argument("--slices", choices=("tight", "none"), default="tight")
    ap.add_argument("--turns", type=int, default=256, help="обороты ДА и аксептанса")
    ap.add_argument("--lma-turns", type=int, default=256)
    ap.add_argument("--lma-stride", type=int, default=4, help="каждая N-я точка ячейки для аксептанса Тушека")
    ap.add_argument("--lma-coarse", type=int, default=12)
    ap.add_argument("--lma-fine", type=int, default=6)
    ap.add_argument("--ma-dmax", type=float, default=0.08, help="предел скана аксептанса в точке старта (доля)")
    ap.add_argument("--ws", default=None, help="рабочая папка возмущённой машины (как есть)")
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--fresh", action="store_true", help="начать заново (журнал тега → .bak)")
    ap.add_argument("--seed", type=int, default=1)
    # драйверы
    ap.add_argument("--pop", type=int, default=32)
    ap.add_argument("--gens", type=int, default=15)
    ap.add_argument("--no-design", action="store_true", help="NSGA-II/BO: не включать проект в стартовый набор")
    ap.add_argument("--verify", type=int, default=0, help="проверить N точек фронта при --verify-turns")
    ap.add_argument("--verify-turns", type=int, default=512)
    ap.add_argument("--verify-metrics", default=None, help="метрики проверки (напр. da,ma,life); по умолчанию — как в прогоне")
    ap.add_argument("--verify-life", choices=("full", "same"), default="full",
                    help="аксептанс Тушека при проверке: full — полная настройка (19 точек, 12/6), same — как в прогоне")
    ap.add_argument("--n", type=int, default=64, help="sobol: база Салтелли; sample: число точек")
    ap.add_argument("--method", default="lhs", choices=("lhs", "sobol", "random", "grid"))
    ap.add_argument("--r", type=int, default=10, help="morris: траекторий")
    ap.add_argument("--levels", type=int, default=4)
    ap.add_argument("--outputs", default=None, help="выходы для sobol/morris/pce (по умолчанию — цели)")
    ap.add_argument("--iters", type=int, default=32)
    ap.add_argument("--n-init", type=int, default=8)
    ap.add_argument("--batch", type=int, default=4)
    ap.add_argument("--acq", default="ei", choices=("ei", "ucb"))
    ap.add_argument("--beta", type=float, default=2.0)
    ap.add_argument("--safe", action="store_true", help="безопасная BO: старт с проекта, шаги внутри безопасного")
    ap.add_argument("--safe-beta", type=float, default=2.0)
    ap.add_argument("--safe-cloud", type=int, default=4, help="точек стартового облака у проекта")
    ap.add_argument("--max-step", type=float, default=0.15, help="безопасная BO: шаг в ед. кубе от безопасных")
    ap.add_argument("--from", dest="src", default=None, help="pce/surrogate-moga: тег журнала-плана")
    ap.add_argument("--max-degree", type=int, default=5)
    ap.add_argument("--rounds", type=int, default=1, help="surrogate-moga: раундов дозаправки (подгонка → MOGA → проверка)")
    ap.add_argument("--model", choices=("gp", "pce"), default="gp",
                    help="surrogate-moga: суррогат (gp — вдали от данных к среднему; pce — полином, вне данных уходит)")
    sys.stdout.reconfigure(encoding="utf-8")                  # до разбора: справка — кириллица и греческий
    a = ap.parse_args()
    tag = a.tag or f"{a.driver.replace('-', '_')}{a.lattice}"
    spec, vocs = build_problem(a)
    outputs = [o.strip() for o in (a.outputs or ",".join(vocs.objective_names)).split(",") if o.strip()]
    meta = dict(tag=tag, driver=a.driver, spec=spec.to_dict(), vocs=vocs.to_dict(), args=vars(a),
                started=time.strftime("%Y-%m-%d %H:%M:%S"))
    old_meta = os.path.join(OUT, f"{tag}_meta.json")
    journal = os.path.join(OUT, f"{tag}.jsonl")
    if os.path.exists(old_meta) and os.path.exists(journal):  # продолжение — только той же постановки
        with open(old_meta, encoding="utf-8") as fh:
            om = json.load(fh)
        same = om.get("spec") == jsonable(spec.to_dict()) and om.get("vocs") == jsonable(vocs.to_dict())
        if not same and not a.fresh:
            raise SystemExit(f"[{tag}] журнал от другой постановки (ручки/границы/метрики/обороты) — "
                             f"другой --tag или --fresh (старый журнал переименуется в .bak)")
        if a.fresh or not same:
            for p in (journal, old_meta):
                os.replace(p, p + ".bak")
    elif a.fresh and os.path.exists(journal):
        os.replace(journal, journal + ".bak")
    print(f"[{tag}] драйвер {a.driver}; ручки {list(spec.knobs)}; замки {spec.lock or 'нет'}; метрики "
          f"{spec.metrics}; обороты {spec.turns}; процессов {a.workers}", flush=True)
    print(f"[{tag}] VOCS {json.dumps(vocs.to_dict(), ensure_ascii=False)}", flush=True)
    t0 = time.time()

    if a.driver in ("pce", "surrogate-moga"):
        if not a.src:
            raise SystemExit("--from <тег плана> обязателен")
        recs = [r for r in read_journal(os.path.join(OUT, f"{a.src}.jsonl")) if not r.get("_error")]
        U = vocs.to_unit(vocs.variable_matrix(recs))
        models, summ = {}, {}
        for o in outputs:
            y = np.array([float(r.get(o, np.nan)) for r in recs], float)
            m = fit_pce_auto(U, y, max_degree=a.max_degree)
            models[o] = m
            s = m.sobol()
            summ[o] = dict(degree=m.degree, n_terms=m.n_terms, n_fit=m.n_fit, loo=m.loo, mean=m.mean,
                           std=float(np.sqrt(m.variance)), S1=s["S1"], ST=s["ST"],
                           pred=m.predict(U).tolist(), actual=y.tolist())
            print(f"  PCE {o}: степень {m.degree}, членов {m.n_terms}, точек {m.n_fit}, ε_LOO {m.loo:.3f}; "
                  f"S1 " + " ".join(f"{n} {v:.2f}" for n, v in zip(vocs.names, s["S1"])) + "; ST "
                  + " ".join(f"{n} {v:.2f}" for n, v in zip(vocs.names, s["ST"])), flush=True)
        meta["pce"] = summ
        meta["from"] = a.src
        if a.driver == "surrogate-moga":
            surrogate_moga(a, spec, vocs, tag, recs, meta, t0)
        meta["minutes"] = (time.time() - t0) / 60
        print(f"[{tag}] итог: {save_meta(tag, meta)}", flush=True)
        return

    with make_evaluator(a, spec, vocs, tag) as ev:
        if a.driver == "nsga2":
            def on_gen(g, res):
                row = res.generations[-1]
                print(f"  поколение {g}: оценок {row['n_eval']}, допустимых {row['n_feasible']}, фронт "
                      f"{row.get('front_size', 0)}, " + ", ".join(f"{k[5:]} {v:.3f}" for k, v in row.items()
                                                                  if k.startswith("best_"))
                      + (f", HV {row['hv']:.4g}" if "hv" in row else "") + f" ({(time.time() - t0) / 60:.1f} мин)",
                      flush=True)
                meta["generations"] = res.generations
                save_meta(tag, meta)
            init = None if a.no_design else design_point(vocs)
            res = NSGA2(vocs, ev, pop=a.pop, seed=a.seed, initial=init, on_generation=on_gen).run(a.gens)
            front = res.front()
            # запись проекта — из кэша по его входам (история оценщика — в порядке ЗАВЕРШЕНИЯ, не отправки)
            design = ev.evaluate_many(vocs.inputs(init))[0] if init is not None else None
            meta.update(generations=res.generations, front=front, hv_ref=res.hv_ref, design=design,
                        first_gen=res.first_gen, pop=a.pop + a.pop % 2)
            print(f"[{tag}] фронт Парето ({len(front)} точек; равные векторы целей — одной точкой):", flush=True)
            for r in front:
                print("    " + fmt_rec(r, vocs, ("xi_x", "xi_y", "nux", "nuy")), flush=True)
            if design is not None:
                print("    проект: " + fmt_rec(design, vocs), flush=True)
            if a.verify > 0 and front:
                pick = [front[int(i)] for i in np.unique(np.linspace(0, len(front) - 1, a.verify).round())]
                if init is not None:
                    pick = [{k: 0.0 for k in vocs.names}] + pick
                vm = [m.strip() for m in (a.verify_metrics or ",".join(spec.metrics)).split(",") if m.strip()]
                vd = {**spec.to_dict(), "turns": a.verify_turns, "metrics": vm}
                if a.verify_life == "full":                    # проверка — полной настройкой аксептанса
                    vd["life"] = dring.RingSpec().life
                vspec = dring.RingSpec(**vd)
                with Evaluator(dring.evaluate, vocs, setup=dring.setup, setup_args=(vspec,), workers=a.workers,
                               journal=os.path.join(OUT, f"{tag}_verify.jsonl"), on_result=progress(t0)) as vev:
                    ver = vev.evaluate_many([{k: p[k] for k in vocs.names} for p in pick])
                meta["verify"] = dict(turns=a.verify_turns, metrics=vm, rows=ver)
                print(f"[{tag}] проверка {a.verify_turns} оборотов ({', '.join(vm)}):", flush=True)
                for r in ver:
                    print("    " + fmt_rec(r, vocs, ("life_h",) if "life" in vm else ()), flush=True)
        elif a.driver == "sobol":
            D = saltelli_design(vocs, a.n, seed=a.seed)
            print(f"  план Салтелли: n = {D['n']}, оценок {len(D['X'])}", flush=True)
            recs = ev.evaluate_many(vocs.inputs(D["X"]))
            si = sobol_analysis(vocs, recs, outputs, D["n"])
            meta["sobol"] = si
            for o, s in si.items():
                print(f"  {o} (строк {s['n_used']}/{s['n']}, среднее {s['mean']:.3f}, σ {np.sqrt(s['var']):.3f}):",
                      flush=True)
                for n, s1, c1, st, ct in zip(vocs.names, s["S1"], s["S1_conf"], s["ST"], s["ST_conf"]):
                    print(f"    {n:8s} S1 {s1:+.3f} ± {c1:.3f}   ST {st:+.3f} ± {ct:.3f}", flush=True)
        elif a.driver == "morris":
            D = morris_design(vocs, r=a.r, levels=a.levels, seed=a.seed)
            recs = ev.evaluate_many(vocs.inputs(D["X"]))
            mo = {}
            for o in outputs:
                Y = [float(r.get(o, np.nan)) if not r.get("_error") else np.nan for r in recs]
                mo[o] = morris_indices(Y, D)
                print(f"  {o}: " + "; ".join(f"{n} μ* {m:.3f} σ {s:.3f}" for n, m, s in
                                             zip(vocs.names, mo[o]["mu_star"], mo[o]["sigma"])), flush=True)
            meta["morris"] = mo
        elif a.driver == "sample":
            X = sample(vocs, a.n, a.method, a.seed)
            if not a.no_design and design_point(vocs) is not None:
                X = np.vstack([design_point(vocs), X])
            recs = ev.evaluate_many(vocs.inputs(X))
            meta["n_points"] = len(recs)
        elif a.driver == "bo":
            init = design_point(vocs)
            if a.safe and init is None:
                raise SystemExit("безопасная BO: проект (ноль) должен лежать в границах")
            bo = BayesOpt(vocs, ev, n_init=a.n_init, acq=a.acq, beta=a.beta, batch=a.batch, seed=a.seed,
                          safe=a.safe, safe_beta=a.safe_beta, initial=None if a.no_design else init,
                          max_step=a.max_step if a.safe else None,
                          on_step=lambda it, r: print(f"  итерация {it}: лучшее {r.trace[-1]['best']}, "
                                                      f"нарушений {r.n_unsafe}, шаг {r.trace[-1]['step']} "
                                                      f"({(time.time() - t0) / 60:.1f} мин)", flush=True))
            if a.safe and a.safe_cloud > 0:
                bo.initial = np.vstack([init, bo.safe_cloud(a.safe_cloud)])
            res = bo.run(a.iters)
            b = res.best()
            meta.update(trace=res.trace, best=b, n_unsafe=res.n_unsafe, safe=a.safe)
            print(f"[{tag}] лучшее: " + (fmt_rec(b, vocs) if b else "нет допустимых"), flush=True)
        recs = ev.history
    write_csv(recs, os.path.join(OUT, f"{tag}.csv"))
    meta["minutes"] = (time.time() - t0) / 60
    meta["n_eval"] = len(recs)
    meta["n_error"] = sum(bool(r.get("_error")) for r in recs)
    meta["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{tag}] {len(recs)} оценок ({meta['n_error']} ошибок) за {meta['minutes']:.1f} мин; "
          f"итог: {save_meta(tag, meta)}", flush=True)


if __name__ == "__main__":
    main()
