# -*- coding: utf-8 -*-
"""Опыт APS-U на наших решётках: есть ли замкнутая орбита при ошибках установки и как её вернуть.

Источник: V. Sajaev, «Commissioning simulations for the Argonne Advanced Photon Source upgrade lattice»,
Phys. Rev. Accel. Beams 22, 040102 (2019).
  Разд. II: ошибки табл. II (опоры 100 мкм, элементы на опоре 30 мкм, поле диполей и квадруполей 1e-3, крены
  диполей/квадруполей/секступолей 0,4 мрад; гаусс с обрезкой 2σ) масштабируют долей f, на каждую долю — сотня
  машин. Рис. 2 — доля машин с замкнутой орбитой (f = 1 → 0 %, f = 0,5 → 10 %); рис. 3 — бета-биения и
  медианная ДА от СКО орбиты (ДА < 1 мм, когда орбита > 1 мм); рис. 4 — медианная ДА от f.
  Разд. III: наладка с протяжкой первого оборота и ВЫКЛЮЧЕННЫМИ секступолями с последующим подъёмом —
  успех 95 % из 200 машин.

Что делает скрипт (на каждую машину = доля f + seed):
  • сырое существование — Ньютон с нуля (как поиск орбиты в elegant), успех = невязка оборота < 1e-9 м;
    устойчивость — |cos μ| < 1 в обеих плоскостях;
  • у машин с орбитой — СКО и максимум орбиты в BPM, бета-биения (СКО Δβ/β по кольцу), тюны, ДА по осям
    (+x, −x, +y, −y) за --turns оборотов;
  • бутстрап (--boot thread,homotopy,sext на долях --boot-fracs): протяжка + SVD (orbit_correct.correct),
    гомотопия по амплитуде ошибки (численный приём, orbit_correct.homotopy), подъём секступолей и октуполей
    от нуля с коррекцией тюнов двумя семействами квадруполей после каждого шага (рецепт APS-U,
    orbit_correct.sext_ramp, --tune-fam) и объединение; ДА скорректированной машины — у подъёма секступолей.
    На первом шаге подъёма (секступоли и октуполи выключены, коррекции ещё нет) записывается орбита линейной
    машины в BPM и в серединах ондуляторов — прямая сверка с оценкой APS-U (7 мм / 4 мм при f = 1).

Идеализации относительно APS-U (печатаются в отчёте): без --diag BPM — выходы всех магнитов, без смещений
и шума, кики равны уставкам, пределов корректоров нет (их нагрузка записывается). С --diag — реальные приборы
(diagnostics.Diag): только 400 BPM со смещениями (до BBA 500 мкм, после 30 мкм от ближайшего элемента с
градиентом — BBA предполагается, как у APS-U), калибровкой 5 %, шумом; корректоры с калибровкой 5 % и пределом
2,5 А; LOCO по измеренной ORM с подгонкой калибровок; орбита по секступолям — через BBA по секступолю у
ближайших к ним BPM. Цепочка: подъём секступолей → BBA → LOCO → орбита по секступолям + LOCO → Тушек.
Камеры — apertures.csv (с 2026-11-27, допущения); опоры — по
промежуткам > --girder-gap (предположение до КД); полюса ондуляторов без собственных ошибок.
--boot beam (только с --diag и sext): перед подъёмом — НАЛАДКА ЖИВЫМ ПУЧКОМ (first_turn.commission, шаги SC/pySC) на
ВЧ-кольце той же машины с теми же приборами, секступоли и октуполи выключены (порядок APS-U): протяжка первого
оборота → сшивка → баланс → траекторный BBA (измеренный, не предполагаемый) → захват ВЧ (фаза, частота) →
запасённый пучок. Дальше — подъём секступолей по замкнутой орбите с коррекцией тюна (sext_ramp) от уставок первого
оборота, предполагаемый орбитный BBA (как fake_bba у pySC), LOCO и т. д. Без beam — протяжка одной частицей из нуля.

Запуск:  py -3.14 co_existence.py --lattice 26 --seeds 100 --workers 12
         py -3.14 co_existence.py --boot thread,homotopy,sext --fracs 0.3,0.5,0.7,1 --seeds 40 --tag boot
Итог: workspace/results/co_existence_exp{N}[_tag].csv (машина на строку, машинный файл: «;», точка) и
сводка в консоли; HTML — co_existence_report.py.
"""
import argparse
import csv
import multiprocessing as mp
import os
import shutil
import sys
import tempfile
import time

os.environ.setdefault("SS_SECTOR", "1")
# ОДИН поток BLAS/OpenMP на процесс — ДО импорта numpy (рабочие пула наследуют окружение): с 16 потоками
# OpenBLAS импорт numpy резервирует ~0,5 ГБ, facility_report — ещё ~0,5 ГБ; 17 процессов × 1 ГБ + рост кэшей
# БД довели машину до нехватки памяти (2026-11-26). Параллелизм опыта — процессами, не потоками.
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np

import errors as errmod
import facility_report as fr
import orbit_correct as oc
import ring_analysis as ra
import ring_cpp
import diagnostics
import loco
import touschek

RES = os.path.join("workspace", "results")
G = {}                                                        # глобальные рабочего процесса (initializer)


def scale(tol, m):
    """Допуски ×m (все строки, включая опоры): та же машина seed с ошибками ×m (поток RNG общий)."""
    return {k: {c: v * m for c, v in d.items()} for k, d in tol.items()}


def co_raw(ring, max_iter=30, tol=1e-9):
    """Замкнутая 4D-орбита Ньютоном С НУЛЯ. Возврат (co, найдена?) — найдена = невязка оборота < tol, конечна."""
    try:
        co = ra.closed_orbit(ring, dims=4, max_iter=max_iter)
    except np.linalg.LinAlgError:
        return None, False
    if not np.all(np.isfinite(co)):
        return None, False
    fin = ring.track([co])[0][:4]
    ok = bool(np.all(np.isfinite(fin)) and np.max(np.abs(fin - co[:4])) < tol)
    return (co if ok else None), ok


def _survive(ring, co, plane_amp, turns, limit):
    """Выживание за turns оборотов стартов co + сдвиг по осям: plane_amp = [(плоскость, амплитуда со знаком)]."""
    st = np.tile(co, (len(plane_amp), 1)).astype(float)
    for k, (p, a) in enumerate(plane_amp):
        st[k, p] += a
    return ra.survived_turns(ring.track_tbt(st, turns, limit=limit), limit=limit) >= turns


def da_lines(ring, co, turns, limit, xmax=12e-3, ymax=8e-3, coarse=10, fine=5):
    """ДА по осям от замкнутой орбиты: +x, −x, +y, −y [м] — последняя выжившая амплитуда до первой потери.
    Два пакетных прохода на все 4 направления: грубая сетка (coarse точек до xmax/ymax), затем мелкая (fine)
    между последней выжившей и первой потерянной — шаг xmax/(coarse·fine)."""
    dirs = [(0, +1, xmax), (0, -1, xmax), (2, +1, ymax), (2, -1, ymax)]
    grids = [np.linspace(m / coarse, m, coarse) for _, _, m in dirs]
    ok = _survive(ring, co, [(p, sg * a) for (p, sg, _), g in zip(dirs, grids) for a in g], turns, limit)
    lo, hi, k = [], [], 0
    for g in grids:
        o = ok[k:k + len(g)]; k += len(g)
        lost = np.where(~o)[0]
        if not lost.size:
            lo.append(g[-1]); hi.append(None)
        else:
            lo.append(g[lost[0] - 1] if lost[0] > 0 else 0.0); hi.append(g[lost[0]])
    fg = [np.linspace(a, b, fine + 1)[1:-1] if b is not None else np.array([]) for a, b in zip(lo, hi)]
    pa = [(p, sg * a) for (p, sg, _), g in zip(dirs, fg) for a in g]
    okf = _survive(ring, co, pa, turns, limit) if pa else np.array([], bool)
    out, k = [], 0
    for a0, g in zip(lo, fg):
        o = okf[k:k + len(g)]; k += len(g)
        lost = np.where(~o)[0]
        out.append(float(g[-1] if not lost.size and g.size else (g[lost[0] - 1] if lost.size and lost[0] > 0 else a0)))
    return out


def assess(ring, co, tag, da=True):
    """Сводка машины с орбитой co (кольцо в текущем состоянии): орбита в BPM, устойчивость, тюны, биения, ДА."""
    out = {f"{tag}_found": int(co is not None)}
    if co is None:
        return out
    orb = ring.track_elements([co])[0]
    ox, oy = orb[G["mon"], 0], orb[G["mon"], 2]
    out.update({f"{tag}_orb_x": oc.rms(ox), f"{tag}_orb_y": oc.rms(oy),
                f"{tag}_orbmax_x": float(np.nanmax(np.abs(orb[:, 0]))),
                f"{tag}_orbmax_y": float(np.nanmax(np.abs(orb[:, 2])))})
    if G.get("sext_idx") is not None and G["sext_idx"].size:  # истинная орбита в секступолях (выходы)
        out.update({f"{tag}_sext_x": oc.rms(orb[G["sext_idx"], 0]), f"{tag}_sext_y": oc.rms(orb[G["sext_idx"], 2])})
    # устойчивость и тюны — по собственным модам матрицы оборота (ra.eigen_tunes): до LOCO плоскости сильно
    # связаны, и следы блоков 2×2 (ra.twiss) пропускают моду в полуцелом резонансе (до 2026-11-27 так и было)
    try:
        _, M = ra.one_turn_matrix(ring, orbit=co)
        nux, nuy, wx, wy = ra.eigen_tunes(M)
    except (RuntimeError, np.linalg.LinAlgError, ValueError):
        nux = nuy = wx = wy = float("nan")
    stable = bool(np.isfinite(nux) and np.isfinite(nuy))
    out[f"{tag}_stable"] = int(stable)
    if not stable:
        return out
    out.update({f"{tag}_nux": float(nux), f"{tag}_nuy": float(nuy), f"{tag}_mode_x": float(wx),
                f"{tag}_mode_y": float(wy)})                  # доля плоскости в своей моде: 1 — без связи
    try:                                                      # биения — по формулам без связи (до LOCO — оценка)
        tw = ra.twiss(ring, orbit=co)
        bx = (tw["betax"] - G["bx0"]) / G["bx0"]; by = (tw["betay"] - G["by0"]) / G["by0"]
        out.update({f"{tag}_bb_x": oc.rms(bx), f"{tag}_bb_y": oc.rms(by)})
    except (RuntimeError, np.linalg.LinAlgError, ValueError):
        pass
    if da:
        d = da_lines(ring, co, G["turns"], G["limit"])
        out.update({f"{tag}_da_xp": d[0], f"{tag}_da_xm": d[1], f"{tag}_da_yp": d[2], f"{tag}_da_ym": d[3]})
    return out


def private_mb():
    """Частная память процесса, МБ (Windows; иначе NaN) — пишется в строку машины для контроля утечек."""
    try:
        import ctypes
        from ctypes import wintypes
        names = ("PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage", "QuotaPagedPoolUsage",
                 "QuotaPeakNonPagedPoolUsage", "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage",
                 "PrivateUsage")

        class PMC(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + \
                       [(n, ctypes.c_size_t) for n in names]
        k = ctypes.WinDLL("kernel32")
        k.GetCurrentProcess.restype = wintypes.HANDLE
        k.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
        c = PMC(); c.cb = ctypes.sizeof(PMC)
        ok = k.K32GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(c), c.cb)
        return c.PrivateUsage / 2**20 if ok else float("nan")
    except Exception:
        return float("nan")


def _init(env):
    G.update(env)
    try:                                                      # пониженный приоритет: рабочий стол остаётся отзывчивым
        import ctypes
        k = ctypes.WinDLL("kernel32")
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)    # BELOW_NORMAL_PRIORITY_CLASS
    except Exception:
        pass


def ring_of(inf, nsl, nsl_dev, ws=None):
    """Кольцо C++-ядра: базовые срезы nsl + срезы по типам nsl_dev (набор кокпита, сверен с nsl = 40)."""
    kw = dict(lattice=inf["_id"], design_mev=inf["energy_mev"], nsl=nsl, order=4)
    if nsl_dev:
        kw["nsl_dev"] = dict(nsl_dev)
    if ws:
        kw["ws"] = ws
    return ring_cpp.CppRing(**kw)


def _build(seed, f, root):
    ws = os.path.join(root, f"f{f:.4f}")
    errmod.perturbed_workspace(G["lat"], seed, scale(G["tol"], f), ws, G["cutoff"],
                               girders=G["girders"], bodies=G["bodies"], skip=G["skip"])
    r = ring_of(G["inf"], G["nsl"], G["nsl_dev"], ws)
    r.set_threads(1)
    return r


def machine(task):
    """Одна машина: сырое существование + (опционально) бутстрап. Возврат строки результата."""
    f, seed, boot, do_da = task
    t0 = time.time()
    root = tempfile.mkdtemp(prefix="coex_")
    row = dict(frac=f, seed=seed)
    try:
        r = _build(seed, f, root)
        try:
            co, _ = co_raw(r)
            row.update(assess(r, co, "raw", da=do_da))
            resp, ap = G.get("resp"), G["limit"]
            if "thread" in boot:
                try:
                    res = oc.correct(r, resp, aperture=G["thread_ap"])
                except Exception:
                    res = None
                ok = res is not None
                row["thread_ok"] = int(ok)
                if ok:
                    row.update(_kick_stats("thread", res["thx"], res["thy"]))
                    row.update(assess(r, res["co"], "thread", da=False))
            dg = None
            if G.get("diag") is not None and "sext" in boot:  # реальные приборы машины (свои потоки RNG)
                dg = diagnostics.from_machine(r, r.ws, G["lat"], G["mon"], resp["corr"], seed, **G["diag"])
            rs = G["resp_d"] if dg is not None else resp          # отклик: в мониторах (diag) или во всех строках
            if "sext" in boot:
                r.apply_perturb()
                def lin(s_, ring, co_, how):                  # s = 0: линейная машина без коррекции
                    if s_ == 0.0 and how != "thread":
                        o = ring.track_elements([co_])[0]
                        row.update(lin_orb_x=oc.rms(o[G["mon"], 0]), lin_orb_y=oc.rms(o[G["mon"], 2]),
                                   lin_id_x=oc.rms(o[G["idc"], 0]) if G["idc"].size else float("nan"),
                                   lin_id_y=oc.rms(o[G["idc"], 2]) if G["idc"].size else float("nan"))
                ft0 = None
                if "beam" in boot and dg is not None:     # наладка живым пучком (pySC) до замкнутой орбиты
                    ft0 = _first_turn(seed, r.ws, dg, row)
                bba_at = G.get("bba_at", 1.0) if dg is not None else 1.0
                bba_done = []

                def bba_step(s_, ring, co_):                  # BBA на шаге подъёма s = --bba-at (< 1)
                    if bba_done or s_ < bba_at - 1e-12:
                        return False
                    dg.bba("quad"); bba_done.append(s_)
                    return True
                try:
                    if "beam" in boot and ft0 is None:          # первый оборот не взят — машина не налажена
                        res = dict(co=None, step=-3.0, path=[])
                    elif ft0 is not None:                       # подъём по замкнутой орбите от уставок первого оборота
                        res = oc.sext_ramp(r, rs, G["thread_ap"], G["nonlin"], tune=G.get("tune"),   # lin_* — без
                                           diag=dg, thx0=ft0[0], thy0=ft0[1], co0=ft0[2])           # коррекции: нет
                    else:
                        res = oc.sext_ramp(r, rs, G["thread_ap"], G["nonlin"], on_step=lin, tune=G.get("tune"), diag=dg,
                                           on_done=bba_step if bba_at < 1.0 else None)
                except Exception:
                    res = dict(co=None, step=-2.0, path=[])
                if bba_done:
                    row["bba_at"] = bba_done[0]
                ok = res["co"] is not None
                row["sext_ok"] = int(ok); row["sext_step"] = res["step"]; row["sext_path"] = "/".join(res["path"])
                if G.get("tune") is not None and "dkF" in res:
                    row["sext_dkF_rel"] = res["dkF"] / G["tune"]["k1F"]; row["sext_dkD_rel"] = res["dkD"] / G["tune"]["k1D"]
                if ok:
                    row.update(_kick_stats("sext", res["thx"], res["thy"]))
                    row.update(assess(r, res["co"], "sext", da=do_da))   # ДА — у полного рецепта
                    if dg is not None:
                        row.update(_diag_stats("sext", r, res["co"], dg, res["thx"], res["thy"]))
                if ok and dg is not None and not bba_done:   # BBA: центры BPM → центры ближайших градиентных магнитов
                    dg.bba("quad")
                    try:
                        cb, tx, ty = oc.refine(r, rs, res["thx"], res["thy"], res["co"][:4], iters=4, diag=dg)
                        if cb is not None and G.get("tune") is not None:   # орбита сместилась на ~σ_off → тюн
                            cb, tx, ty = oc.retune(r, rs, tx, ty, cb, G["tune"], diag=dg)
                    except Exception as e:
                        cb = None; row["bba_error"] = f"{type(e).__name__}: {e}"[:200]
                    row["bba_ok"] = int(cb is not None)
                    ok = cb is not None
                    if ok:
                        res = dict(res, co=cb, thx=tx, thy=ty)
                        row.update(_kick_stats("bba", tx, ty))
                        row.update(assess(r, cb, "bba", da=False))
                        row.update(_diag_stats("bba", r, cb, dg, tx, ty))
                        ok = bool(row.get("bba_stable"))      # неустойчиво — пучок не живёт, ORM не снять
                if ok and "loco" in boot:                     # LOCO: оптика и связь по матрице отклика
                    try:
                        lr = loco.correct(r, rs, _loco_jd(), res["thx"], res["thy"], res["co"],
                                          iters=G["loco_iters"], rcond_q=G["loco_rcond"], tune=G.get("tune"), diag=dg)
                    except Exception as e:
                        lr = dict(co=None, rel_m=[], rel_c=[], dk=np.zeros(0), ks=np.zeros(0))
                        row["loco_error"] = f"{type(e).__name__}: {e}"[:200]
                    row["loco_ok"] = int(lr["co"] is not None)
                    if lr["rel_m"]:
                        row.update(loco_rel_m0=lr["rel_m"][0], loco_rel_m=lr["rel_m"][-1],
                                   loco_rel_c0=lr["rel_c"][0], loco_rel_c=lr["rel_c"][-1])
                    if np.size(lr["dk"]):
                        rel = np.asarray(lr["dk"]) / G["loco_k1"]
                        row.update(loco_dk_rms=oc.rms(rel), loco_dk_max=float(np.max(np.abs(rel))),
                                   loco_ks_rms=oc.rms(lr["ks"]))
                    if lr["co"] is not None:
                        row.update(_kick_stats("loco", lr["thx"], lr["thy"]))
                        row.update(assess(r, lr["co"], "loco", da=do_da))
                        if dg is not None:
                            row.update(_diag_stats("loco", r, lr["co"], dg, lr["thx"], lr["thy"], calib=True))
                        if "sextorb" not in boot and row.get("loco_stable"):   # время жизни — на последнем этапе
                            row.update(_life(r, lr["co"], row, "loco", *_actual(dg, lr["thx"], lr["thy"])))
                    if lr["co"] is not None and row.get("loco_stable") and "sextorb" in boot:   # орбита по секст. + LOCO
                        if dg is not None:                    # реально: BBA по секступолю у ближайших к ним BPM
                            rows_s = G["sext_bpm_pos"]
                            dg.bba("sext", rows_s, G["sext_bpm_ref"])
                        else:
                            rows_s = G["sext_rows"]
                        rc = G["sextorb_rcond"]
                        try:
                            c2, tx, ty = oc.refine(r, rs, lr["thx"], lr["thy"], lr["co"][:4], iters=4, rcond=rc,
                                                   sel=rows_s, diag=dg)
                            l2 = (loco.correct(r, rs, _loco_jd(), tx, ty, c2, iters=G["loco_iters"],
                                               rcond_q=G["loco_rcond"], tune=G.get("tune"), orbit_sel=rows_s,
                                               orbit_rcond=rc, diag=dg) if c2 is not None else dict(co=None))
                        except Exception as e:
                            l2 = dict(co=None); row["sorb_error"] = f"{type(e).__name__}: {e}"[:200]
                        row["sorb_ok"] = int(l2["co"] is not None)
                        if l2["co"] is not None:
                            o = r.track_elements([l2["co"]])[0]
                            row.update(sorb_sx=oc.rms(o[G["sext_idx"], 0]), sorb_sy=oc.rms(o[G["sext_idx"], 2]))
                            row.update(_kick_stats("sorb", l2["thx"], l2["thy"]))
                            row.update(assess(r, l2["co"], "sorb", da=do_da))
                            if dg is not None:
                                row.update(_diag_stats("sorb", r, l2["co"], dg, l2["thx"], l2["thy"], calib=True))
                            if row.get("sorb_stable"):
                                row.update(_life(r, l2["co"], row, "sorb", *_actual(dg, l2["thx"], l2["thy"])))
        finally:
            r.close()
        if "homotopy" in boot:
            try:
                res = oc.homotopy(lambda ff: _build(seed, f * ff, root), resp, G["thread_ap"])
            except Exception:
                res = None
            row["homo_ok"] = int(res is not None)
            if res is not None:
                row.update(_kick_stats("homo", res["thx"], res["thy"])); row["homo_path"] = "/".join(res["path"])
        if boot:
            row["union_ok"] = int(any(row.get(k, 0) for k in ("thread_ok", "sext_ok", "homo_ok")))
            row["real_ok"] = int(any(row.get(k, 0) for k in ("thread_ok", "sext_ok")))
    except Exception as e:                                    # машина-патология: фиксируем и идём дальше
        row["error"] = f"{type(e).__name__}: {e}"[:200]
    finally:
        shutil.rmtree(root, ignore_errors=True)
    row["sec"] = round(time.time() - t0, 2)
    row["mem_mb"] = round(private_mb())
    return row


FT_STEPS = ("first", "stitch", "balance", "bba", "rf", "store")   # порядок APS-U: секступоли — потом, по орбите


def _first_turn(seed, ws, dg, row):
    """Наладка живым пучком (first_turn.commission) на ВЧ-кольце машины ws с приборами dg (их потоки RNG общие с
    дальнейшей цепочкой; измеренный траекторный BBA остаётся в dg). Пишет ft_* в row. Возврат (thx, thy, посев
    Ньютона — состояние ввода) или None."""
    import first_turn as ft
    t0 = time.time()
    rr = ft.ring_rf(G["inf"], G["nsl"], G["nsl_dev"], ws)
    try:
        rr.set_threads(1)
        ft.nonlinear_off(rr, G["nonlin"])
        inj = ft.Injector(seed=seed)
        rng = np.random.default_rng([int(seed), 0x7266])
        knobs = ft.RfKnobs(rr, float(G["inf"]["rf"][0]), offset_deg=float(rng.uniform(-180.0, 180.0)))
        res = ft.commission(rr, G["ft_R"], G["ft_eta"], G["ft_alphac"], inj, knobs, dg, steps=FT_STEPS,
                            nonlin=G["nonlin"])
        for st in res["steps"]:
            row[f"ft_{st}_ok"] = int(bool(res[st]["ok"]))
        row["ft_shots"] = int(inj.shots)
        if "bba_result" in res:
            b = res["bba_result"]
            ex, ey = dg.center_error(b["ref"], b["pos"])
            okb = np.isfinite(b["u0x"]) & np.isfinite(b["u0y"])
            row.update(ft_bba_x=oc.rms(ex[okb]), ft_bba_y=oc.rms(ey[okb]), ft_bba_n=int(okb.sum()))
        if "rf" in res:
            U0, phis, phis_knob = ft.true_rf(rr, knobs, float(G["inf"]["rf"][0]), inj.static)
            row.update(ft_phase_err=ft._wrap(knobs.phase - phis_knob), ft_df=res["rf"]["df"])
        # дальше идут машины с найденными фазой и частотой ВЧ: орбиту меряют за десятки оборотов, а 300 оборотов
        # при выключенных секступолях держит не всякая (хроматизм × синхротронные колебания) — это ft_store_ok
        ok = all(res.get(st, {}).get("ok") for st in FT_STEPS if st != "store")
        row["ft_ok"] = int(bool(ok))
        return (res["thx"], res["thy"], inj.static[:4].copy()) if ok else None
    except Exception as e:
        row["ft_error"] = f"{type(e).__name__}: {e}"[:200]
        return None
    finally:
        rr.close()
        row["ft_sec"] = round(time.time() - t0, 1)


def _actual(dg, thx, thy):
    """Фактические кики корректоров (diag: через калибровку и предел источника; иначе — уставки)."""
    return (thx, thy) if dg is None else dg.actual(thx, thy)


def _diag_stats(tag, ring, co, dg, thx, thy, calib=False):
    """Что видит оператор (СКО показаний BPM), доля корректоров на пределе, остаток калибровки после LOCO."""
    orb = ring.track_elements([co])[0]
    mx, my = dg.read(orb)
    out = {f"{tag}_read_x": oc.rms(mx), f"{tag}_read_y": oc.rms(my), f"{tag}_sat": dg.saturated(thx, thy)}
    if calib:
        ce = dg.calib_error([dg.corr.index(c) for c in _loco_jd()["sel"]["corr"]])
        out.update({f"{tag}_cal_gx": ce["gx"], f"{tag}_cal_gy": ce["gy"], f"{tag}_cal_ex": ce["ex"],
                    f"{tag}_cal_ey": ce["ey"]})
    return out


def _tile(s, sc, y, period):
    """Значения y в точках sc одной ячейки → на все строки кольца s по периодичности (линейная интерполяция)."""
    s0 = sc[0]
    ph = (np.asarray(sc) - s0) % period
    o = np.argsort(ph); ph, y = ph[o], np.asarray(y)[o]
    x = (np.asarray(s) - s0) % period
    return np.interp(x, np.r_[ph - period, ph, ph + period], np.r_[y, y, y])


def _life(ring, co, row, tag, thx=None, thy=None):
    """Время жизни Тушека [ч] у машины с ДА (env «touschek»): оптика около орбиты + локальный импульсный
    аксептанс. Режим track — трекингом (touschek.lma_track) в точках одной ячейки на копии машины с ВЧ и
    излучением (те же базовые возмущения и ФАКТИЧЕСКИЕ кики thx/thy), по ячейкам — периодически; linear — грубая линейная
    оценка (на идеале завышает время жизни ×20 — только для сравнения). Пучок — с идеала."""
    tb = G.get("touschek")
    if tb is None or f"{tag}_da_xp" not in row:
        return {}
    try:
        tw = ra.twiss(ring, orbit=co)
    except Exception:
        return {f"{tag}_life_err": "оптика неустойчива"}
    opt = {k: np.asarray(tw[k]) for k in ("betax", "alphax", "etax", "etaxp", "betay", "alphay", "etay", "etayp")}
    s = np.asarray(tw["s"]); C = ring.circumference
    if tb["mode"] == "track":
        inf = G["inf"]
        rr = ring_cpp.CppRing(lattice=inf["_id"], design_mev=inf["energy_mev"], nsl=G["nsl"], order=4,
                              nsl_dev=dict(G["nsl_dev"] or {}), ws=ring.ws, sr=True,
                              rf=dict(volt_mv=inf["rf"][0], harmonic=inf["rf"][1], phase_deg=tb["phase"]))
        try:
            rr.set_threads(1)
            rr.set_base(list(ring._perturb))
            corr = G["resp"]["corr"]
            rr.apply_perturb(kicks=list(zip(corr, np.asarray(thx).tolist())),
                             vkicks=list(zip(corr, np.asarray(thy).tolist())))
            co6 = ra.closed_orbit(rr, dims=6)
            if not np.all(np.isfinite(co6)):
                return {f"{tag}_life_err": "нет 6D-орбиты"}
            dpc, dnc = touschek.lma_track(rr, tb["rows"], co6, turns=tb["turns"], coarse=tb["coarse"], fine=tb["fine"])
        finally:
            rr.close()
        per = C / tb["cells"]
        dp, dn = _tile(s, s[tb["rows"]], dpc, per), _tile(s, s[tb["rows"]], dnc, per)
        extra = {f"{tag}_lma_p_med": float(np.median(dpc)), f"{tag}_lma_n_med": float(np.median(dnc)),
                 f"{tag}_lma_p_min": float(np.min(dpc)), f"{tag}_lma_n_max": float(np.max(dnc))}
    else:
        da = (row[f"{tag}_da_xp"], row[f"{tag}_da_xm"])
        dp, dn = touschek.lma_linear(opt, da, 0, tb["delta_rf"])
        extra = {f"{tag}_lma_p_min": float(np.min(dp))}
    Rp, Rm = touschek.local_rates(opt, tb["beam"], dp, dn)
    return {f"{tag}_life_h": touschek.lifetime(s, Rp, Rm, C) / 3600.0, **extra}


def _loco_jd():
    """Якобианы LOCO — лениво из кэша в каждом рабочем процессе (не копией через initargs: ~60 МБ)."""
    if "loco_jd" not in G:
        import pickle
        with open(G["loco_path"], "rb") as fh:
            G["loco_jd"] = pickle.load(fh)
    return G["loco_jd"]


def _kick_stats(tag, thx, thy):
    thx, thy = np.asarray(thx), np.asarray(thy)
    return {f"{tag}_kx_rms": oc.rms(thx), f"{tag}_ky_rms": oc.rms(thy),
            f"{tag}_kx_max": float(np.max(np.abs(thx))), f"{tag}_ky_max": float(np.max(np.abs(thy)))}


def ideal_da(ideal, inf, lattice, turns):
    """ДА идеальной машины по осям (+x, −x, +y, −y) той же конфигурации — опорная линия отчёта; кэш JSON (ключ —
    обороты, число элементов и отпечаток камер: до 2026-11-28 камер в ключе не было, кэш до камер ядра был устаревшим)."""
    import json
    path = os.path.join(RES, f"co_existence_exp{lattice}_ideal.json")
    ap = ideal.apertures_key()
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            d = json.load(fh)
        if d.get("turns") == turns and d.get("n_mag") == ideal.n_mag and d.get("apertures") == ap:
            return d["da"]
    ideal.set_threads(0)
    co = ra.closed_orbit(ideal, dims=4)
    da = da_lines(ideal, co, turns, inf["loss_m"])
    ideal.set_threads(1)
    os.makedirs(RES, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(dict(da=da, turns=turns, n_mag=ideal.n_mag, apertures=ap), fh)
    return da


def environment(args):
    """Всё общее для рабочих процессов: решётка, допуски, опоры, тела, идеальная оптика, (отклик)."""
    lat = args.lattice
    inf = dict(fr.info_of(lat)); inf["_id"] = lat
    tol = errmod.load_tolerances(args.table)
    groups = errmod.load_groups(lat)
    skip = set().union(*[g["insts"] for g in groups]) if groups else set()
    girders = errmod.girders_by_gap(lat, args.girder_gap, skip) if args.girder_gap > 0 else None
    bodies = errmod.magnet_bodies(lat, 1e-3, skip) if args.bodies else None
    nsl_dev, note = (None, "срезы: только nsl")
    if args.slices == "tight":
        from synchrotronsim.convergence import cockpit_slices
        nsl_dev, note = cockpit_slices(lat)
    ideal = ring_of(inf, args.nsl, nsl_dev)
    rows_ = errmod._read_rows(); ci_ = {c: i for i, c in enumerate(rows_[0])}
    tw = ra.twiss(ideal)
    mon = np.array([i for i, k in enumerate(ideal.kinds) if k == "monitor"], int)
    if not mon.size:                                          # решётка без BPM — орбита по выходам всех магнитов
        mon = np.arange(ideal.n_mag)
    order = [r_[ci_["instance_id"]] for r_ in rows_[1:] if r_ and r_[ci_["lattice_id"]] == str(lat)]
    pos = {iid: k for k, iid in enumerate(order)}
    idc = np.array([], int)                                   # середины ондуляторов (индексы кольца)
    if groups and len(order) == ideal.n_mag:
        idc = np.array(sorted(int(np.median([pos[i] for i in g["insts"] if i in pos])) for g in groups), int)
    bx_id = (float(np.mean(np.asarray(tw["betax"])[idc])), float(np.mean(np.asarray(tw["betay"])[idc]))) \
        if idc.size else None
    nonlin = [("DK2", i, float(ideal.mags[i].k2)) for i, k in enumerate(ideal.kinds) if k == "sext"] + \
             [("DK3", i, float(ideal.mags[i].k3)) for i, k in enumerate(ideal.kinds) if k == "oct"]
    env = dict(lat=lat, inf=inf, tol=tol, cutoff=args.cutoff, girders=girders, bodies=bodies, skip=skip,
               nsl=args.nsl, nsl_dev=nsl_dev, idc=idc, b_id=bx_id, slices_note=note,
               bx0=np.asarray(tw["betax"]), by0=np.asarray(tw["betay"]), mon=mon,
               turns=args.turns, limit=inf["loss_m"], thread_ap=args.thread_ap * 1e-3,
               nonlin=nonlin, ideal_nu=(float(tw["nux"]), float(tw["nuy"])))
    if args.boot:
        env["resp"] = oc.cached_response_matrix(ideal, lat)
    if "beam" in args.boot:                                   # отклик траектории ВЧ-кольца (секступоли выключены)
        import first_turn as ft
        rr = ft.ring_rf(inf, args.nsl, nsl_dev)
        twr = ra.twiss(rr)
        env["ft_eta"] = np.asarray(twr["etax"], float)[mon]; env["ft_alphac"] = float(twr["alphac"])
        ft.nonlinear_off(rr, nonlin)
        env["ft_R"] = ft.cached_ft_response(rr, lat, mon, tag="_rf")
        rr.close()
    env["sext_idx"] = np.array([j for j, k in enumerate(ideal.kinds) if k == "sext"], int)
    if "sextorb" in args.boot:
        env["sext_rows"] = oc.target_rows(env.get("resp") or oc.cached_response_matrix(ideal, lat), ("sext",),
                                          list(ideal.kinds))
        env["sextorb_rcond"] = args.sextorb_rcond
    if args.diag:                                             # реальные приборы: отклик в мониторах, параметры Diag
        km = [float(v) * 1e-6 for v in args.kick_max.split(",")] if args.kick_max.strip() not in ("", "0") else None
        env["diag"] = dict(offset=args.bpm_offset * 1e-6, bba=args.bba * 1e-6, gain=args.bpm_gain / 100.0,
                           noise=args.bpm_noise * 1e-6, kick_gain=args.kick_gain / 100.0, kick_max=km,
                           tune_noise=args.tune_noise, orm_kick=args.orm_kick * 1e-6, cutoff=args.cutoff)
        env["bba_at"] = args.bba_at
        env["resp_d"] = oc.sub_resp(env["resp"], mon)
        env["sext_bpm_pos"], env["sext_bpm_ref"] = diagnostics.sext_bpms(ideal, mon)
        env["diag_note"] = (f"приборы: {mon.size} BPM, смещение {args.bpm_offset:g} → BBA {args.bba:g} мкм, калибровка "
                            f"{args.bpm_gain:g} %, шум {args.bpm_noise:g} мкм; корректоры: калибровка {args.kick_gain:g} %, "
                            f"предел {('/'.join(f'{v * 1e6:.0f}' for v in km) + ' мкрад') if km else 'нет'}; "
                            f"шум тюна {args.tune_noise:g}; ORM ±{args.orm_kick:g} мкрад; орбита по секступолям — "
                            f"{len(env['sext_bpm_pos'])} BPM; BBA "
                            + ("после подъёма секступолей" if args.bba_at >= 1.0 else
                               f"на шаге подъёма {args.bba_at:g}"))
    if args.touschek and args.da_seeds > 0:                   # пучок для быстрой оценки Тушека — с идеала
        ideal.rf = dict(volt_mv=inf["rf"][0], harmonic=inf["rf"][1])
        try:
            rad = fr.radiation(ideal, inf)
        finally:
            ideal.rf = None
        E, V, h = inf["energy_mev"], inf["rf"][0], inf["rf"][1]
        sz = ideal.circumference * rad["Sdelta0"] * np.sqrt(abs(rad["alphac"]) * E
                                                             / (2 * np.pi * h * np.sqrt(V ** 2 - rad["U0"] ** 2)))
        N = args.bunch_ma * 1e-3 * ideal.circumference / touschek.C_LIGHT / touschek.E_CHARGE
        ex = rad["ex0"]
        kinds = list(ideal.kinds); devs = [str(m.dev) for m in ideal.mags]
        per_cell = ideal.n_mag // inf["superperiods"] + 1
        cell = [i for i in range(min(per_cell, ideal.n_mag)) if not (devs[i].endswith(("UPM", "UPP")) and i % 6)]
        env["touschek"] = dict(beam=touschek.beam(E, ex, args.coupling * ex, rad["Sdelta0"], sz, N),
                               delta_rf=touschek.rf_acceptance(V, rad["U0"], rad["alphac"], h, E),
                               mode=args.touschek, phase=args.rf_phase, turns=args.lma_turns,
                               rows=np.array(cell[::args.lma_stride], int), cells=inf["superperiods"],
                               coarse=args.lma_coarse, fine=args.lma_fine)
        env["touschek_note"] = (f"Тушек ({args.touschek}, точек аксептанса {len(env['touschek']['rows'])}): {args.bunch_ma} мА/сгусток (N = {N:.3g}), εx {ex * 1e12:.1f} пм, "
                                f"κ {args.coupling}, σδ {rad['Sdelta0']:.2e}, σs {sz * 1e3:.2f} мм, "
                                f"δ_RF {env['touschek']['delta_rf'] * 100:.2f} %")
    if "loco" in args.boot:
        sel = loco.setup(ideal, corr_step=args.loco_corr_step, skew_step=args.loco_skew_step)
        ideal.set_threads(0)
        jd = loco.jacobians(ideal, sel, lat)
        ideal.set_threads(1)
        env.update(loco_path=jd["path"], loco_k1=sel["k1"], loco_iters=args.loco_iters, loco_rcond=args.loco_rcond,
                   loco_note=f"LOCO: {len(sel['corr'])} корр. × {len(sel['rows'])} BPM, {len(sel['quads'])} "
                             f"квадруполей, {len(sel['skews'])} скью-обмоток, rcond {args.loco_rcond}")
    if "sext" in args.boot and args.tune_fam:
        fams = []
        for part in args.tune_fam.split(":"):
            names = tuple(n.strip() for n in part.split(",") if n.strip())
            fams.append([j for j, m in enumerate(ideal.mags) if m.kind == "quad" and str(m.dev).endswith(names)])
        if len(fams) != 2 or not all(fams):
            raise SystemExit(f"--tune-fam {args.tune_fam}: нужны два непустых семейства квадруполей")
        env["tune"] = oc.tune_knobs(ideal, fams[0], fams[1])
        env["tune"]["k1F"] = float(np.mean([ideal.mags[j].k1 for j in fams[0]]))
        env["tune"]["k1D"] = float(np.mean([ideal.mags[j].k1 for j in fams[1]]))
        env["tune_note"] = f"коррекция тюнов: {len(fams[0])}+{len(fams[1])} квадруполей ({args.tune_fam})"
    if args.da_seeds > 0:
        env["ideal_da"] = ideal_da(ideal, inf, lat, args.turns)
    ideal.close()
    return env


def summary(rows, boot):
    print(f"\n{'f':>5} {'машин':>5} {'орбита':>7} {'устойч':>7} {'СКО x/y, мкм':>15} {'ДА+x мед, мм':>12}"
          + ("".join(f" {m:>8}" for m in ("протяжка", "подъём", "гомотоп", "реализ", "объедин")) if boot else ""))
    for f in sorted({r["frac"] for r in rows}):
        rr = [r for r in rows if r["frac"] == f]; n = len(rr)
        fo = sum(r.get("raw_found", 0) for r in rr); st = sum(r.get("raw_stable", 0) for r in rr)
        ox = [r["raw_orb_x"] for r in rr if "raw_orb_x" in r]; oy = [r["raw_orb_y"] for r in rr if "raw_orb_y" in r]
        da = [r["raw_da_xp"] for r in rr if "raw_da_xp" in r]
        s = (f"{f:5.2f} {n:5d} {100 * fo / n:6.0f}% {100 * st / n:6.0f}% "
             f"{(np.median(ox) * 1e6 if ox else float('nan')):7.0f}/{(np.median(oy) * 1e6 if oy else float('nan')):<7.0f}"
             f"{(np.median(da) * 1e3 if da else float('nan')):12.2f}")
        if boot and any("union_ok" in r for r in rr):
            for k in ("thread_ok", "sext_ok", "homo_ok", "real_ok", "union_ok"):
                v = [r[k] for r in rr if k in r]
                s += f" {(100 * sum(v) / len(v) if v else float('nan')):7.0f}%"
        if any("loco_ok" in r for r in rr):
            med = lambda k, sc: (np.median([r[k] for r in rr if k in r]) * sc) if any(k in r for r in rr) else float("nan")
            s += (f" | LOCO {100 * sum(r.get('loco_ok', 0) for r in rr) / n:.0f}%: биения "
                  f"{med('sext_bb_x', 100):.0f}/{med('sext_bb_y', 100):.0f} → {med('loco_bb_x', 100):.1f}/"
                  f"{med('loco_bb_y', 100):.1f} %, ДА+x {med('sext_da_xp', 1e3):.2f} → {med('loco_da_xp', 1e3):.2f} мм")
        print(s)
    errs = [r for r in rows if "error" in r]
    if errs:
        print(f"\nошибок счёта: {len(errs)} (первая: {errs[0]['error']})")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lattice", type=int, default=26)
    ap.add_argument("--table", default=os.path.join("workspace", "tables", "element_errors_apsu.csv"),
                    help="допуски (СКО) по виду + строка girder (σ концов опоры)")
    ap.add_argument("--fracs", default="0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0", help="доли допусков f")
    ap.add_argument("--seeds", type=int, default=100, help="машин на долю")
    ap.add_argument("--seed0", type=int, default=20000)
    ap.add_argument("--cutoff", type=float, default=2.0, help="обрезка гаусса, σ (APS-U: 2)")
    ap.add_argument("--girder-gap", type=float, default=0.3, help="промежуток, рвущий опору, м (0 — без опор)")
    ap.add_argument("--no-bodies", dest="bodies", action="store_false",
                    help="модули многомодульного магнита — независимо (как прежние ансамбли)")
    ap.add_argument("--nsl", type=int, default=8, help="базовые срезы (типы вне набора --slices)")
    ap.add_argument("--slices", choices=("tight", "none"), default="tight",
                    help="tight — набор срезов по типам кокпита (workspace/configs/slices_<N>.json)")
    ap.add_argument("--turns", type=int, default=512, help="оборотов для ДА")
    ap.add_argument("--da-seeds", type=int, default=30, help="ДА считать у первых N машин каждой доли (0 — нигде)")
    ap.add_argument("--boot", default="", help="бутстрап: thread,homotopy,sext[,loco — после sext][,sextorb — после loco]")
    ap.add_argument("--loco-iters", type=int, default=3)
    ap.add_argument("--loco-rcond", type=float, default=1e-2)
    ap.add_argument("--loco-corr-step", type=int, default=5, help="LOCO: каждый N-й корректор")
    ap.add_argument("--loco-skew-step", type=int, default=4, help="LOCO: скью-обмотка на каждом N-м квадруполе")
    ap.add_argument("--sextorb-rcond", type=float, default=3e-3, help="орбита по секступолям: обрезка SVD")
    ap.add_argument("--touschek", choices=("track", "linear"), default=None,
                    help="время жизни Тушека у машин с ДА: track — импульсный аксептанс трекингом в ячейке (как "
                         "elegant momentum_aperture), linear — грубая линейная оценка (завышает в разы)")
    ap.add_argument("--lma-turns", type=int, default=512, help="оборотов для импульсного аксептанса")
    ap.add_argument("--lma-stride", type=int, default=2, help="каждая N-я точка ячейки")
    ap.add_argument("--lma-coarse", type=int, default=12); ap.add_argument("--lma-fine", type=int, default=6)
    ap.add_argument("--rf-phase", type=float, default=165.0, help="фаза ВЧ для трекинга аксептанса, °")
    ap.add_argument("--bunch-ma", type=float, default=1.0, help="ток сгустка для Тушека, мА")
    ap.add_argument("--coupling", type=float, default=0.1, help="εy/εx для Тушека")
    ap.add_argument("--boot-fracs", default="", help="доли для бутстрапа (пусто — все)")
    ap.add_argument("--diag", action="store_true",
                    help="реальные приборы (diagnostics.Diag): BPM со смещением/калибровкой/шумом, BBA, корректоры с "
                         "калибровкой и пределом, LOCO с подгонкой калибровок; только цепочка sext[,loco[,sextorb]]")
    ap.add_argument("--bpm-offset", type=float, default=500.0, help="смещение BPM до BBA, мкм (APS-U 500)")
    ap.add_argument("--bba", type=float, default=30.0, help="остаток BBA, мкм (APS-U 30; BBA предполагается)")
    ap.add_argument("--bpm-gain", type=float, default=5.0, help="ошибка калибровки BPM, %%")
    ap.add_argument("--bpm-noise", type=float, default=1.0, help="шум BPM на чтение орбиты, мкм")
    ap.add_argument("--kick-gain", type=float, default=5.0, help="ошибка калибровки корректоров, %%")
    ap.add_argument("--kick-max", default="1385,801",
                    help="предел корректоров x,y, мкрад (2,5 А обмоток; 0 — без предела)")
    ap.add_argument("--tune-noise", type=float, default=0.0, help="шум измерения тюна")
    ap.add_argument("--orm-kick", type=float, default=20.0, help="пробный кик ORM ±, мкрад (шум ORM = σ_BPM/(√2·θ))")
    ap.add_argument("--bba-at", type=float, default=1.0,
                    help="шаг подъёма секступолей (доля силы 0, 0.25, …), после которого делается BBA; 1 — после "
                         "полного подъёма (по умолч.), 0 — при выключенных секступолях")
    ap.add_argument("--tune-fam", default="QF1A,QF1E:QD2A,QD2E",
                    help="семейства квадруполей для коррекции тюнов при подъёме секступолей «F:D» (по окончанию "
                         "типа устройства); пусто — без коррекции тюнов")
    ap.add_argument("--thread-ap", type=float, default=12.0, help="апертура протяжки, мм")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 4))
    ap.add_argument("--tag", default="")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    fracs = [float(v) for v in args.fracs.split(",") if v.strip()]
    boot = tuple(m.strip() for m in args.boot.split(",") if m.strip())
    bad = [m for m in boot if m not in ("thread", "homotopy", "sext", "loco", "sextorb", "beam")]
    if "beam" in boot and not (args.diag and "sext" in boot):
        raise SystemExit("--boot beam (наладка живым пучком) — только с --diag и sext")
    if "sextorb" in boot and "loco" not in boot:
        raise SystemExit("--boot sextorb идёт после LOCO: добавьте sext,loco")
    if "loco" in boot and "sext" not in boot:
        raise SystemExit("--boot loco идёт после подъёма секступолей: добавьте sext")
    if bad:
        raise SystemExit(f"--boot: неизвестный метод {bad[0]} (thread, homotopy, sext, loco, sextorb, beam)")
    if args.diag and ("sext" not in boot or {"thread", "homotopy"} & set(boot)):
        raise SystemExit("--diag: только цепочка sext[,loco[,sextorb]] (протяжка и гомотопия — оракулом)")
    if args.bba_at < 1.0 and (not args.diag or args.bba_at not in (0.0, 0.25, 0.5, 0.75)):
        raise SystemExit("--bba-at: только с --diag и на шаге подъёма 0, 0.25, 0.5 или 0.75 (1 — после подъёма)")
    bfr = {float(v) for v in args.boot_fracs.split(",") if v.strip()} or set(fracs)
    t0 = time.time()
    env = environment(args)
    g = env["girders"]
    print(f"решётка {args.lattice}: допуски {args.table}; опор {len(g) if g else 0}, многомодульных тел "
          f"{len(env['bodies'] or [])}, без ошибок (ИД) {len(env['skip'])}; nsl {args.nsl}, {env['slices_note']}; идеал ν "
          f"{env['ideal_nu'][0]:.3f}/{env['ideal_nu'][1]:.3f}"
          + (f"; β в серединах ИД {env['b_id'][0]:.2f}/{env['b_id'][1]:.2f} м ({env['idc'].size} шт.)" if env["b_id"] else "")
          + (f"; {env['tune_note']}" if env.get("tune_note") else "")
          + (f"; {env['loco_note']}" if env.get("loco_note") else "")
          + (f"; {env['touschek_note']}" if env.get("touschek_note") else "")
          + (f"; {env['diag_note']}" if env.get("diag_note") else "")
          + f"; подготовка {time.time() - t0:.0f} с", flush=True)
    tasks = [(f, args.seed0 + s, boot if f in bfr else (), s < args.da_seeds) for f in fracs for s in range(args.seeds)]
    out = args.out or os.path.join(RES, f"co_existence_exp{args.lattice}{('_' + args.tag) if args.tag else ''}.csv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    # журнал готовых машин (строка JSON на машину) — прогон переживает обрыв: повторный запуск с теми же
    # аргументами берёт готовые из журнала и считает только остальные
    import json
    part = os.path.splitext(out)[0] + ".partial.jsonl"
    rows = []
    if os.path.exists(part):
        with open(part, encoding="utf-8") as fh:
            rows = [json.loads(l) for l in fh if l.strip()]
        have = {(r["frac"], r["seed"]) for r in rows}
        tasks = [t for t in tasks if (t[0], t[1]) not in have]
        print(f"  из журнала {os.path.basename(part)}: {len(rows)} машин готово, осталось {len(tasks)}", flush=True)
    done, n_all = 0, len(tasks)
    with mp.get_context("spawn").Pool(args.workers, initializer=_init, initargs=(env,),
                                      maxtasksperchild=40) as pool, \
            open(part, "a", encoding="utf-8") as jl:
        for row in pool.imap_unordered(machine, tasks):
            rows.append(row); done += 1
            jl.write(json.dumps(row, ensure_ascii=False) + "\n"); jl.flush()
            if done % max(1, n_all // 20) == 0 or done == n_all:
                el = time.time() - t0
                print(f"  {done}/{n_all} машин, {el / 60:.1f} мин (≈{el / done * (n_all - done) / 60:.0f} мин осталось)",
                      flush=True)
    rows.sort(key=lambda r: (r["frac"], r["seed"]))
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter=";")
        w.writeheader(); w.writerows(rows)
    os.remove(part)                                           # CSV записан — журнал больше не нужен
    meta = dict(lattice=args.lattice, table=args.table, fracs=fracs, seeds=args.seeds, seed0=args.seed0,
                cutoff=args.cutoff, girder_gap=args.girder_gap, n_girders=len(g) if g else 0,
                n_bodies=len(env["bodies"] or []), n_skip=len(env["skip"]), nsl=args.nsl,
                slices=env["slices_note"], ideal_nu=env["ideal_nu"], b_id=env["b_id"], n_id=int(env["idc"].size),
                turns=args.turns, da_seeds=args.da_seeds, boot=list(boot), tune=env.get("tune_note"), loco=env.get("loco_note"), touschek=env.get("touschek_note"), diag=env.get("diag_note"),
                thread_ap_mm=args.thread_ap, minutes=round((time.time() - t0) / 60, 1))
    with open(os.path.splitext(out)[0] + "_meta.json", "w", encoding="utf-8") as fh:
        json.dump(meta, fh, ensure_ascii=False, indent=1)
    summary(rows, bool(boot))
    print(f"\n→ {out}  ({(time.time() - t0) / 60:.1f} мин)")


if __name__ == "__main__":
    main()
