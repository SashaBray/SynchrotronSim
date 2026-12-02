# -*- coding: utf-8 -*-
"""Коррекция замкнутой орбиты корректорами (глобальная, по матрице отклика + SVD).

Погрешности установки (рассогласование магнитов, ошибки поля — см. errors.py) искажают замкнутую орбиту
всего кольца. Корректоры — это магниты-кикеры (в решётках СИЛА роль играют слоты SH1A/SH2B/SH3E, заведённые
как kind=kicker), которые задают локальные углы (гор. и верт.), чтобы выправить орбиту глобально.

Схема (стандартная для накопителей):
  1. Матрица отклика R (BPM × корректоры) — на ИДЕАЛЬНОЙ решётке, ОДИН раз: единичный кик каждого
     корректора → смещение орбиты во всех точках наблюдения. Отдельно для x (KICK) и y (VKICK).
  2. На каждую машину с ошибками: измерить искажённую орбиту o в точках наблюдения, решить θ = −R⁺·o
     (псевдообратная через SVD с обрезкой малых сингулярных чисел — гасит неэффективные комбинации
     корректоров, иначе они дают гигантские углы), применить кики, повторить 2–4 раза (отклик линейный
     лишь приближённо на искажённой орбите). Настройка СТАЦИОНАРНА для данной машины.

Точки наблюдения (BPM) — все строки track_elements (строка j — выход магнита j, строка n_mag — плоскость
после оборота): least-squares минимизирует орбиту по всему кольцу, а не в отдельных мониторах. Строка
матрицы отклика = строка track_elements (с 2026-11-26; прежде строки 1..n_mag со сдвигом на одну — у
потребителей было `Rx[mon − 1]`); выборка по строкам — `resp_rows`. Один сервер ядра переиспользуется через CppRing.apply_perturb
(RESET сохраняет ошибки в ws, сбрасывает лишь кики), так что ни матрица отклика, ни итерации не плодят
процессы.

БУТСТРАП ПРОТЯЖКОЙ (threading): при больших ошибках замкнутой орбиты нет вовсе (Ньютон с нуля расходится,
пучок теряется на первом же обороте). Тогда сначала выправляем ОДНООБОРОТНУЮ траекторию причинной
матрицей отклика T (кик влияет лишь ниже по ходу) — сектор за сектором, пока пучок не пройдёт оборот и не
появится замкнутая орбита, — и лишь затем переходим к штатному SVD по замкнутой орбите (см. _thread).

РЕАЛЬНЫЕ ПРИБОРЫ (diag=diagnostics.Diag в _thread/refine/_start_orbit/homotopy/sext_ramp): орбита — только
показания BPM (смещение, калибровка, шум), кики — через уставки источников (калибровка, предел), тюн — с шумом.
resp тогда — отклик в строках мониторов (sub_resp(resp, diag.rows)). Без diag — прежний «оракул» бит-в-бит.
"""
import os
import pickle

import numpy as np

import ring_analysis as ra

RESP_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "workspace", "results")

_OPTICS_ATTRS = ("Leff", "k1", "k1v", "k2", "k3", "ks")


def optics_signature(ring):
    """Подпись оптики кольца для ключей кэшей откликов: хэш сил всех элементов (Leff, k1, k1v, k2, k3, ks; изгиб и
    грани — проектные _bend0, без уставок корректоров) и срезов по элементам nsl_dev. Новые проектные K той же
    раскладки (n_mag/периметр те же) меняют подпись — кэш пересчитывается, а не подменяется тихо откликом прежней
    оптики."""
    import hashlib
    vals = [[float(getattr(m, a, 0.0) or 0.0) for a in _OPTICS_ATTRS]
            + [float(v or 0.0) for v in getattr(m, "_bend0", None) or
               (getattr(m, "theta0", 0.0), getattr(m, "edge1", 0.0), getattr(m, "edge2", 0.0))]
            for m in ring.mags]
    h = hashlib.sha1(np.asarray(vals, float).tobytes())
    h.update(repr(sorted((str(k), str(v)) for k, v in dict(getattr(ring, "nsl_dev", None) or {}).items())).encode())
    return h.hexdigest()[:16]


def corrector_indices(ring):
    """Индексы корректоров (kind=kicker) среди магнитов кольца."""
    return [i for i, k in enumerate(ring.kinds) if k == "kicker"]


def _orbit(ring, bpm):
    """Замкнутая орбита в точках наблюдения: (ox, oy) или None, если машина неустойчива."""
    co = ra.closed_orbit(ring, dims=4)
    if not np.all(np.isfinite(co)):
        return None, None
    orb = ring.track_elements([co])[0]
    return co, orb


def _analytic(ideal, corr, rows, kind):
    """Отклик орбиты (kind="orbit") или траектории первого прохода из нуля (kind="trajectory") на кики корректоров —
    synchrotronsim.response, метод analytic (по матрицам переноса; точно, без разностного шага): (Rx, Ry)."""
    from synchrotronsim import response as rs
    rows = np.asarray(rows, int)
    knobs = [f"element.#{int(c)}.hkick" for c in corr] + [f"element.#{int(c)}.vkick" for c in corr]
    key = "traj" if kind == "trajectory" else "orbit"
    val = (lambda ctx, comp: ctx.trajectory[rows, comp]) if kind == "trajectory" else         (lambda ctx, comp: ctx.orbit[rows, comp])
    obs = [rs.Observable(f"{kind}.{a}", (lambda ctx, comp=comp: val(ctx, comp)), "м", **{key: (rows, comp)})
           for a, comp in (("x", 0), ("y", 2))]
    # кики элементов без поля — аналитика; у элемента с полем (квадруполь как корректор) — центральная разность
    R = rs.response(ideal, knobs, obs, method="analytic", around="clean", dims=4)
    n = len(corr)
    return R.block(f"{kind}.x")[:, :n], R.block(f"{kind}.y")[:, n:]


def response_matrix(ideal, corr=None, bpm=None, theta=1e-5, method="analytic"):
    """Матрицы отклика на ИДЕАЛЬНОЙ решётке: Rx, Ry [м/рад] размера (BPM × корректоры).
    method="analytic" (по умолчанию, с 2026-12-01) — точная производная по матрицам переноса
    (synchrotronsim.response); "fd" — прежняя односторонняя разность с шагом theta (несёт квадратичную часть
    отклика: ≈0,4 % при 10⁻⁵ рад на реш. 26). ideal возвращается в чистое состояние. bpm — индексы строк в выводе
    track_elements (по умолчанию ВСЕ строки 0..n_mag: выходы всех магнитов + плоскость)."""
    corr = corrector_indices(ideal) if corr is None else corr
    bpm = np.arange(ideal.n_mag + 1) if bpm is None else np.asarray(bpm)
    if method == "analytic":
        Rx, Ry = _analytic(ideal, list(corr), bpm, "orbit")
        ideal.apply_perturb()
        return dict(corr=list(corr), bpm=bpm, Rx=Rx, Ry=Ry, method="analytic")
    if method != "fd":
        raise ValueError("method: analytic | fd")
    ideal.apply_perturb()                                       # чистая решётка, без киков
    co0, base = _orbit(ideal, bpm)
    if co0 is None:
        raise RuntimeError("идеальная решётка неустойчива — матрица отклика не считается")
    bx0, by0 = base[bpm, 0], base[bpm, 2]
    Rx = np.zeros((len(bpm), len(corr)))
    Ry = np.zeros((len(bpm), len(corr)))
    corr = list(corr)

    def column(r, j):                                           # столбец: RESET внутри apply_perturb
        c, rx, ry = corr[j], None, None
        r.apply_perturb(kicks=[(c, theta)])
        co, orb = _orbit(r, bpm)
        if co is not None:
            rx = (orb[bpm, 0] - bx0) / theta
        r.apply_perturb(vkicks=[(c, theta)])
        co, orb = _orbit(r, bpm)
        if co is not None:
            ry = (orb[bpm, 2] - by0) / theta
        return rx, ry

    from control.response import parallel_columns              # ext — параллельно на копиях, бит-в-бит
    for j, (rx, ry) in enumerate(parallel_columns(ideal, len(corr), column)):
        if rx is not None:
            Rx[:, j] = rx
        if ry is not None:
            Ry[:, j] = ry
    ideal.apply_perturb()                                       # вернуть в исходное состояние
    return dict(corr=list(corr), bpm=bpm, Rx=Rx, Ry=Ry, method="fd")


def threading_response(ideal, corr, bpm, theta=1e-5, method="analytic"):
    """Траекторные (причинные) матрицы отклика Tx, Ty [м/рад]: смещение ОДНООБОРОТНОЙ траектории
    частицы из 0 в точках наблюдения от единичного кика корректора. В отличие от замкнутой орбиты, кик
    влияет лишь на BPM НИЖЕ по ходу (без обхода кольца) — этим и пользуется протяжка (threading), когда
    замкнутой орбиты ещё нет. method="analytic" — по матрицам вдоль траектории (synchrotronsim.response),
    "fd" — прежняя разность с шагом theta. ideal в конце сбрасывается."""
    if method == "analytic":
        Tx, Ty = _analytic(ideal, list(corr), bpm, "trajectory")
        ideal.apply_perturb()
        return Tx, Ty
    if method != "fd":
        raise ValueError("method: analytic | fd")
    ideal.apply_perturb()
    base = ideal.track_elements([np.zeros(6)])[0]
    bx0, by0 = base[bpm, 0], base[bpm, 2]
    Tx = np.zeros((len(bpm), len(corr)))
    Ty = np.zeros((len(bpm), len(corr)))
    corr = list(corr)

    def column(r, j):
        r.apply_perturb(kicks=[(corr[j], theta)])
        tx = (r.track_elements([np.zeros(6)])[0][bpm, 0] - bx0) / theta
        r.apply_perturb(vkicks=[(corr[j], theta)])
        ty = (r.track_elements([np.zeros(6)])[0][bpm, 2] - by0) / theta
        return tx, ty

    from control.response import parallel_columns
    for j, (tx, ty) in enumerate(parallel_columns(ideal, len(corr), column)):
        Tx[:, j] = tx; Ty[:, j] = ty
    ideal.apply_perturb()
    return Tx, Ty


def cached_response_matrix(ideal, lattice, theta=1e-5, rebuild=False):
    """Матрица отклика с кэшем на диске (workspace/results/orbit_resp_exp{lattice}_nsl{nsl}.pkl).
    Кэш свой на каждое число срезов nsl (отклик слегка зависит от точности интегратора). Инвалидируется,
    если сменились геометрия (n_mag/периметр), число корректоров или раскладка строк (bpm = все строки
    track_elements 0..n_mag, метка rows) или способ (с 2026-12-01 — аналитика synchrotronsim.response вместо
    односторонней разности; θ не используется) — считается заново (секунды)."""
    from orbit_infer import ROWS_TAG
    nsl = int(getattr(ideal, "nsl", 40))
    path = os.path.join(RESP_DIR, f"orbit_resp_exp{int(lattice)}_nsl{nsl}.pkl")
    corr = corrector_indices(ideal)
    sig = optics_signature(ideal)
    if not rebuild and os.path.exists(path):
        try:
            with open(path, "rb") as f:
                r = pickle.load(f)
            if (r.get("n_mag") == ideal.n_mag and abs(r.get("circ", -1) - ideal.circumference) < 1e-6
                    and r.get("corr") == list(corr) and r.get("nsl") == nsl and "Tx" in r
                    and r.get("rows") == ROWS_TAG and np.array_equal(r.get("bpm"), np.arange(ideal.n_mag + 1))
                    and r.get("method") == "analytic"          # прежний кэш (односторонняя разность) — пересчитать
                    and r.get("optics") == sig):                # другая оптика/срезы той же раскладки — пересчитать
                return r
        except Exception:
            pass
    r = response_matrix(ideal, corr=corr, theta=theta)
    r["Tx"], r["Ty"] = threading_response(ideal, corr, r["bpm"], theta=theta)   # для протяжки
    r["n_mag"] = ideal.n_mag; r["circ"] = ideal.circumference; r["nsl"] = nsl; r["rows"] = ROWS_TAG; r["optics"] = sig
    os.makedirs(RESP_DIR, exist_ok=True)
    with open(path, "wb") as f:
        pickle.dump(r, f)
    return r


def resp_rows(resp, rows):
    """Индексы строк матрицы отклика resp (Rx/Ry/Tx/Ty) для строк track_elements rows: resp["Rx"][resp_rows(resp,
    mon)] — отклик в мониторах. Строки, которых в resp нет, — ошибка (а не тихий сдвиг)."""
    at = {int(b): k for k, b in enumerate(np.asarray(resp["bpm"]))}
    try:
        return np.array([at[int(j)] for j in np.ravel(rows)], int)
    except KeyError as e:
        raise KeyError(f"resp_rows: в матрице отклика нет строки track_elements {e} (кэш на другой раскладке?)")


def _closed_orbit_seeded(ring, seed=None, eps=1e-8, tol=1e-12, max_iter=20):
    """Замкнутая орбита с ПОСЕВОМ (Ньютон из seed, а не из 0) — нужна после протяжки, когда орбита есть,
    но далека от нуля и Ньютон с нуля расходится. seed — 4-вектор (x,px,y,py). Возврат 6-вектор или None."""
    z = np.zeros(4) if seed is None else np.asarray(seed, float)[:4].copy()
    for _ in range(max_iter):
        pts = [np.r_[z, 0.0, 0.0]]
        for k in range(4):
            q = z.copy(); q[k] += eps; pts.append(np.r_[q, 0.0, 0.0])
        fin = ring.track(pts)[:, :4]
        if not np.all(np.isfinite(fin)):
            return None
        F = fin[0] - z
        if np.max(np.abs(F)) < tol:
            break
        J = ((fin[1:] - fin[0]) / eps).T
        try:
            z = z - np.linalg.solve(J - np.eye(4), F)
        except np.linalg.LinAlgError:
            return None
    else:                                               # итерации кончились без сходимости — проверить невязку оборота
        fin = ring.track([np.r_[z, 0.0, 0.0]])[:, :4]
        if not np.all(np.isfinite(fin)) or np.max(np.abs(fin[0] - z)) > 1e-9:
            return None                                 # неподвижной точки нет (или не найдена) — не выдавать «орбиту»
    co = np.r_[z, 0.0, 0.0]
    return co if np.all(np.isfinite(co)) else None


def sub_resp(resp, rows):
    """Матрица отклика только в строках track_elements rows (например, мониторы): Rx/Ry/Tx/Ty — выборка строк,
    bpm = rows. Для коррекции по реальным BPM (diag)."""
    k = resp_rows(resp, rows)
    out = {key: v for key, v in resp.items() if key not in ("Rx", "Ry", "Tx", "Ty", "bpm")}
    for key in ("Rx", "Ry", "Tx", "Ty"):
        if key in resp:
            out[key] = np.asarray(resp[key])[k]
    out["bpm"] = np.asarray(rows, int)
    return out


def _thread(ring, resp, aperture, passes=15, rcond=5e-2, relax=0.85, diag=None):
    """Протяжка (threading): гасить корректорами ОДНООБОРОТНУЮ траекторию частицы из 0, пока не появится
    замкнутая орбита. Причинная матрица отклика T: решаем θ = −relax·T⁺·(траектория) по ДОСТИГНУТОЙ части
    (BPM в пределах апертуры) — там работают лишь корректоры выше по ходу (ниже нулевые столбцы, SVD их не
    трогает). Важно: гасим до МАЛОЙ траектории, а не «до апертуры» — большая орбита через секступоли даёт
    feed-down, тюн уезжает на резонанс и устойчивой орбиты нет. После каждого прохода пробуем замкнуть.
    Возврат (thx, thy, co) при успехе или (None, None, None). relax — недорелаксация для устойчивости
    итераций при больших ошибках; aperture — апертура потери [м]. diag — реальные приборы: потеря — по истинной
    траектории, а гасятся ПОКАЗАНИЯ BPM до места потери; кики — через источники (предел, калибровка)."""
    corr, bpm = resp["corr"], resp["bpm"]
    Tx, Ty = resp["Tx"], resp["Ty"]
    thx = np.zeros(len(corr)); thy = np.zeros(len(corr))
    for _ in range(passes):
        _set_kicks(ring, corr, thx, thy, diag)
        tr = ring.track_elements([np.zeros(6)])[0]
        x, y = tr[bpm, 0], tr[bpm, 2]
        within = np.isfinite(x) & np.isfinite(y) & (np.abs(x) <= aperture) & (np.abs(y) <= aperture)
        reach = int(np.argmin(within)) if not within.all() else len(bpm)
        if reach == 0:                                          # теряется сразу — корректоры не помогут
            return None, None, None
        rr = np.arange(reach)
        if diag is not None:                                    # оператор видит показания, а не траекторию
            x, y = diag.read(tr)
        co = _closed_orbit_seeded(ring, np.array([np.mean(x[rr]), 0.0, np.mean(y[rr]), 0.0]))
        if co is not None:                                      # орбита замкнулась — протяжка окончена
            return thx, thy, co
        thx = thx - relax * (np.linalg.pinv(Tx[rr], rcond=rcond) @ x[rr])
        thy = thy - relax * (np.linalg.pinv(Ty[rr], rcond=rcond) @ y[rr])
        if diag is not None:
            thx, thy = diag.clip(thx, thy)
    return None, None, None


def correct(ring, resp, iters=4, rcond=1e-2, aperture=0.012):
    """Скорректировать орбиту кольца ring (с ошибками в ws) корректорами по матрице отклика resp.
    ring мутируется: в конце на нём применены итоговые кики (готов для трекинга ДА/диффузии). Возврат
    dict(co, thx, thy, orb_before, orb_after, threaded) или None, если орбиту вернуть не удалось.

    БУТСТРАП: если замкнутой орбиты из 0 нет (сильные ошибки), сначала ПРОТЯЖКА (_thread) выправляет
    однооборотную траекторию, пока не появится замкнутая орбита, затем — штатный SVD по замкнутой орбите.
      thx, thy — углы корректоров [рад]; orb_before/after — (ox, oy) в точках наблюдения [м];
      threaded — понадобилась ли протяжка."""
    corr, bpm = resp["corr"], resp["bpm"]
    Px = np.linalg.pinv(resp["Rx"], rcond=rcond)
    Py = np.linalg.pinv(resp["Ry"], rcond=rcond)
    thx = np.zeros(len(corr))
    thy = np.zeros(len(corr))
    threaded = False
    ring.apply_perturb()                                        # чистое кольцо (только ошибки ws)
    co = ra.closed_orbit(ring, dims=4)
    if not np.all(np.isfinite(co)):                             # замкнутой орбиты нет → протяжка
        if "Tx" not in resp:
            return None
        thx, thy, co = _thread(ring, resp, aperture)
        if co is None:
            return None                                         # орбиту вернуть не удалось
        threaded = True
    seed = co[:4]                                               # посев Ньютона в цикле — из найденной орбиты
    orb_before = None
    for _ in range(iters):                                      # штатный SVD по замкнутой орбите
        ring.apply_perturb(kicks=list(zip(corr, thx.tolist())), vkicks=list(zip(corr, thy.tolist())))
        co = _closed_orbit_seeded(ring, seed)
        if co is None:
            return None
        seed = co[:4]                                           # следующий Ньютон — из текущей орбиты
        orb = ring.track_elements([co])[0]
        ox, oy = orb[bpm, 0], orb[bpm, 2]
        if orb_before is None:
            orb_before = (ox.copy(), oy.copy())                 # орбита до SVD (после протяжки, если была)
        thx = thx - Px @ ox
        thy = thy - Py @ oy
    ring.apply_perturb(kicks=list(zip(corr, thx.tolist())), vkicks=list(zip(corr, thy.tolist())))
    co = _closed_orbit_seeded(ring, seed)
    if co is None:
        return None
    orb = ring.track_elements([co])[0]
    return dict(co=co, thx=thx, thy=thy, orb_before=orb_before,
                orb_after=(orb[bpm, 0], orb[bpm, 2]), threaded=threaded)


def rms(a):
    a = np.asarray(a, float)
    return float(np.sqrt(np.mean(a * a))) if a.size else float("nan")


def _set_kicks(ring, corr, thx, thy, diag=None):
    if diag is not None:                                        # уставки через источники: предел, калибровка
        diag.set_kicks(ring, thx, thy)
        return
    ring.apply_perturb(kicks=list(zip(corr, np.asarray(thx).tolist())),
                       vkicks=list(zip(corr, np.asarray(thy).tolist())))


def target_rows(resp, kinds, ring_kinds):
    """Позиции в resp["bpm"] строк-выходов элементов вида kinds (строка j = выход элемента j) — цель для
    refine(sel=…): например, орбита в секступолях вместо всех точек наблюдения."""
    want = {j for j, k in enumerate(ring_kinds) if k in kinds}
    return np.array([p for p, row in enumerate(resp["bpm"]) if int(row) in want], int)


def refine(ring, resp, thx, thy, seed_co, iters=4, rcond=1e-2, sel=None, diag=None):
    """SVD-доводка орбиты от АБСОЛЮТНЫХ уставок (thx, thy) с посевом Ньютона seed_co (4-вектор). Ring остаётся
    с итоговыми киками. Возврат (co, thx, thy); co = None, если орбита потерялась.
    sel — позиции строк resp["bpm"], по которым гасится орбита (None — все; target_rows — например, только
    секступоли: штатная коррекция по всем точкам оставляет в секступолях орбиту, которая и режет ДА).
    diag — реальные приборы: гасятся показания BPM (resp — sub_resp в мониторах), уставки — с пределом."""
    corr, bpm = resp["corr"], np.asarray(resp["bpm"])
    pos = np.arange(len(bpm)) if sel is None else np.asarray(sel, int)
    Rx, Ry = resp["Rx"], resp["Ry"]
    if sel is not None:
        Rx, Ry, bpm = Rx[sel], Ry[sel], bpm[sel]
    Px = np.linalg.pinv(Rx, rcond=rcond); Py = np.linalg.pinv(Ry, rcond=rcond)
    thx, thy = np.array(thx, float), np.array(thy, float)
    for _ in range(iters):
        _set_kicks(ring, corr, thx, thy, diag)
        co = _closed_orbit_seeded(ring, seed_co)
        if co is None:
            return None, thx, thy
        seed_co = co[:4]
        orb = ring.track_elements([co])[0]
        if diag is None:
            thx = thx - Px @ orb[bpm, 0]; thy = thy - Py @ orb[bpm, 2]
        else:
            mx, my = diag.read(orb)
            thx, thy = diag.clip(thx - Px @ mx[pos], thy - Py @ my[pos])
    _set_kicks(ring, corr, thx, thy, diag)
    return _closed_orbit_seeded(ring, seed_co), thx, thy


def retune(ring, resp, thx, thy, co, tune, iters=2, rcond=1e-2, diag=None, sel=None):
    """Вернуть тюны к проектным семействами tune (tune_knobs): Δk₁ семейств — ДОБАВКОЙ к базовым возмущениям
    ring (DK суммируются), после каждого шага — SVD-доводка орбиты. diag — тюн измеряется с шумом. Возврат
    (co, thx, thy); co = None — орбита потерялась."""
    for _ in range(iters):
        nu = frac_tunes(ring, co)
        if not np.all(np.isfinite(nu)):
            break
        if diag is not None:
            nu = diag.tune(nu)
        d = np.linalg.solve(tune["J"], tune["target"] - nu)
        ring.set_base(list(ring._perturb) + [("DK", j, float(d[0])) for j in tune["F"]]
                      + [("DK", j, float(d[1])) for j in tune["D"]])
        co, thx, thy = refine(ring, resp, thx, thy, co[:4], 2, rcond, sel=sel, diag=diag)
        if co is None:
            break
    return co, thx, thy


def _start_orbit(ring, resp, aperture, thx, thy, seed_co, diag=None):
    """Орбита на текущем кольце от уставок (thx, thy): тёплый Ньютон → холодный с нуля → протяжка с нуля.
    Возврат (co, thx, thy, how) или (None, …, None)."""
    corr = resp["corr"]
    _set_kicks(ring, corr, thx, thy, diag)
    co = _closed_orbit_seeded(ring, seed_co)
    if co is not None:
        return co, thx, thy, "warm"
    co = _closed_orbit_seeded(ring, None)
    if co is not None:
        return co, thx, thy, "cold"
    tx, ty, co = _thread(ring, resp, aperture, diag=diag)
    if co is not None:
        return co, tx, ty, "thread"
    return None, thx, thy, None


def homotopy(build, resp, aperture, fracs=(0.5, 0.75, 1.0), iters=4, rcond=1e-2, diag=None):
    """Бутстрап ГОМОТОПИЕЙ по амплитуде ошибки (ЧИСЛЕННЫЙ приём — на реальной машине ошибки не масштабируют):
    build(f) → кольцо той же машины с ошибками ×f (errors.perturbed_workspace(seed, tol×f) — один поток RNG).
    На каждой доле: орбита от уставок прошлой доли (тёплый старт; иначе холодный/протяжка) → SVD-доводка.
    Возврат dict(co, thx, thy, path) на полной доле (кольцо закрыто) или None."""
    corr = resp["corr"]
    thx = np.zeros(len(corr)); thy = np.zeros(len(corr)); seed_co = np.zeros(4); path = []
    for f in fracs:
        ring = build(f)
        try:
            co, thx, thy, how = _start_orbit(ring, resp, aperture, thx, thy, seed_co, diag)
            if co is None:
                return None
            co, thx, thy = refine(ring, resp, thx, thy, co[:4], iters, rcond, diag=diag)
            if co is None:
                return None
            seed_co = co[:4]; path.append(how)
        finally:
            ring.close()
    return dict(co=co, thx=thx, thy=thy, path=path)


def frac_tunes(ring, co=None):
    """Дробные тюны (νx, νy) по матрице оборота около орбиты co (None — найти с нуля); NaN — неустойчиво.
    Частоты СОБСТВЕННЫХ мод (ra.eigen_tunes) — как у измерителя тюна: до LOCO связь сильна (вертикальная
    орбита в секступолях, крены), и следы блоков 2×2 уводят подстройку тюна от настоящих частот (до 2026-11-27
    здесь были блоки: при --diag у машины с |M_xy| ≈ 1,6 «тюн» 0,25/0,22 при частотах мод 0,37/0,09)."""
    _, M = ra.one_turn_matrix(ring, orbit=co)
    return np.array(ra.eigen_tunes(M)[:2], float)


def tune_knobs(ideal, fam_f, fam_d, dk=1e-4):
    """Ручки тюна для наладки: два семейства квадруполей (индексы; у APS-U — дублеты у прямых промежутков).
    J = ∂(νx, νy)/∂(Δk₁_F, Δk₁_D) разностями на идеальном кольце; цель — проектные дробные тюны."""
    nu0 = frac_tunes(ideal)
    J = np.zeros((2, 2))
    for c, fam in enumerate((fam_f, fam_d)):
        ideal.apply_perturb(dks=[(j, dk) for j in fam])
        J[:, c] = (frac_tunes(ideal) - nu0) / dk
    ideal.apply_perturb()
    return dict(F=[int(j) for j in fam_f], D=[int(j) for j in fam_d], J=J, target=nu0)


def sext_ramp(ring, resp, aperture, nonlin, steps=(0.0, 0.25, 0.5, 0.75, 1.0), iters=4, rcond=1e-2,
              on_step=None, tune=None, tune_iters=2, diag=None, on_done=None, need_stable=True, thx0=None, thy0=None,
              co0=None):
    """Бутстрап ПОДЪЁМОМ НЕЛИНЕЙНЫХ МАГНИТОВ (рецепт APS-U, Sajaev 2019, разд. III A: наладку начинают с
    выключенными секступолями — ДА велика, орбита есть, — затем секступоли поднимают ступенями). Реализуем на
    реальной машине, в отличие от гомотопии. nonlin = [(cmd, j, v_проект)], cmd ∈ {DK2, DK3}: на шаге s сила
    = s·проект (базовое возмущение −(1−s)·v). На каждом шаге: орбита от уставок прошлого шага → SVD-доводка.
    ring мутируется (в конце — полные силы и итоговые кики). Возврат dict(co, thx, thy, path, step) — при
    неудаче co=None, step — последний пройденный шаг (−1 — не взяли даже без нелинейности).
    on_step(s, ring, co, how) — наблюдатель: орбита шага ДО SVD-доводки (на s = 0 при how ≠ thread это
    некорректированная орбита линейной машины — оценка APS-U «орбита при выключенных секступолях»).
    tune — ручки tune_knobs: после SVD-доводки каждого шага тюны возвращаются к проектным двумя семействами
    (как у APS-U после каждой итерации орбиты; без этого остаточная орбита в секступолях через feed-down
    уводит тюн к резонансу), затем орбита доводится ещё раз. Δk₁ семейств — в ответе (dkF, dkD).
    diag — реальные приборы (показания BPM, источники корректоров, тюн с шумом); nu в ответе — истинный.
    on_done(s, ring, co) — действие после шага s (например, BBA при частично поднятых секступолях): True —
    шаг доводится ещё раз (орбита к новой опоре показаний, тюн).
    need_stable — шаг засчитан, только если машина линейно устойчива по собственным модам (frac_tunes): на
    неустойчивой пучок не живёт, орбиту следующего шага не измерить (до 2026-11-27 проверки не было, а тюн
    считался по блокам 2×2 — часть машин --diag кончала подъём с модой в полуцелом резонансе).
    thx0, thy0 — стартовые уставки корректоров (режим первого оборота, first_turn.commission); None — нули.
    co0 — посев Ньютона первого шага (4 числа; численный приём, не физика): после первого оборота замкнутая орбита
    идёт через точку ввода, частица из нуля — в ~1 мм от неё и может задеть камеру ИД; None — из нуля."""
    corr = resp["corr"]
    thx = np.zeros(len(corr)) if thx0 is None else np.array(thx0, float)
    thy = np.zeros(len(corr)) if thy0 is None else np.array(thy0, float)
    seed_co = np.zeros(4) if co0 is None else np.asarray(co0, float)[:4].copy(); path = []
    base0 = [p for p in ring._perturb if p[0] not in ("DK2", "DK3")]
    last = -1.0
    kf = kd = 0.0
    nu = np.full(2, np.nan)

    def base(s):
        b = [(c, j, -(1.0 - s) * v) for c, j, v in nonlin if s < 1.0]
        if tune is not None and (kf or kd):
            b += [("DK", j, kf) for j in tune["F"]] + [("DK", j, kd) for j in tune["D"]]
        return base0 + b

    def out(co):
        return dict(co=co, thx=thx, thy=thy, path=path, step=last, dkF=kf, dkD=kd, nu=nu)
    def settle(s, co):
        """SVD-доводка + тюн на шаге s; None — орбита потерялась."""
        nonlocal thx, thy, kf, kd, nu
        co, thx, thy = refine(ring, resp, thx, thy, co[:4], iters, rcond, diag=diag)
        if co is None:
            return None
        for _ in range(tune_iters if tune is not None else 0):
            nu = frac_tunes(ring, co)
            if not np.all(np.isfinite(nu)):
                break                                           # неустойчиво — тюн не измерить, правим орбиту дальше
            if diag is not None:
                nu = diag.tune(nu)                              # измеренный тюн
            d = np.linalg.solve(tune["J"], tune["target"] - nu)
            kf += float(d[0]); kd += float(d[1])
            ring.set_base(base(s))
            co, thx, thy = refine(ring, resp, thx, thy, co[:4], max(2, iters // 2), rcond, diag=diag)
            if co is None:
                return None
        nu = frac_tunes(ring, co)
        if need_stable and not np.all(np.isfinite(nu)):         # неустойчиво — пучок не живёт: орбиту и тюн
            return None                                         # следующего шага не измерить
        return co
    try:
        for s in steps:
            ring.set_base(base(s))
            co, thx, thy, how = _start_orbit(ring, resp, aperture, thx, thy, seed_co, diag)
            if co is None:
                return out(None)
            if on_step is not None:
                on_step(s, ring, co, how)
            co = settle(s, co)
            if co is None:
                return out(None)
            if on_done is not None and on_done(s, ring, co):   # действие на шаге (BBA): доводка ещё раз
                co = settle(s, co)
                if co is None:
                    return out(None)
            seed_co = co[:4]; path.append(how); last = s
        return out(co)
    except Exception:
        ring.set_base(base0)
        raise
