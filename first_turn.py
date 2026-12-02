# -*- coding: utf-8 -*-
"""Режим первого оборота (инструмент 7 обзора): наладка ЖИВЫМ ПУЧКОМ — от инжекции до захвата ВЧ, по шагам SC/pySC.

Источники: T. Hellert, C. Steier, M. Venturini, «Toolkit for simulated commissioning of circular accelerators»,
Phys. Rev. Accel. Beams 25, 110701 (2022) — пакет SC (MATLAB) и его порт pySC; шаги и числа по умолчанию — пример
pySC (pySC/example.py) и коды SC (SCfeedbackFirstTurn, SCsynchPhaseCorrection, SCsynchEnergyCorrection).
V. Sajaev, PRAB 22, 040102 (2019), разд. III — APS-U: протяжка при выключенных секступолях.

Чем отличается от протяжки orbit_correct._thread («оракул»): там одна частица из нуля, траектория известна на выходе
каждого элемента, а конец протяжки — Ньютон нашёл замкнутую орбиту. Здесь всё по показаниям приборов:
  • пучок инжектора (Injector): статическая ошибка ввода (на машину) + дрожание от выстрела к выстрелу, форма —
    гаусс; n = 1 — частица в центроиде (как nParticles = 1 у SC). Числа по умолчанию — пример pySC;
  • BPM по оборотам (observe): центроид живых частиц (ядро — track_bpm), шум σ_tbt, смещения и калибровка
    датчиков (diagnostics.Diag); сигнала нет (NaN), если потеряно больше доли lost_at пучка. Потери — камеры
    ядра (apertures.csv) и численные;
  • шаги:
      first_turn      протяжка первого оборота по достигнутым BPM (причинная матрица T1); при застое (20 выстрелов
                      без нового BPM) — «покачивание» последних корректоров перед местом потери по золотой спирали
                      (64 точки, 50–200 мкрад), нашли новый BPM — подтвердить тремя выстрелами; не помогло — три
                      шага коррекции и на корректор больше. Успех — 5 выстрелов подряд пучок проходит все BPM;
      stitch          сшивка второго оборота: [m₁; m₂[:k] − m₁[:k]] → 0 (k = 3 BPM второго оборота); пока второй
                      оборот не достигает k BPM — протяжка второго оборота с покачиванием;
      balance         баланс двух оборотов: [m₁; m₂ − m₁] → 0 по всем BPM — траектория замыкается через точку ввода;
      trajectory_bba  траекторный BBA: у BPM — ближайший магнит вида ref_kinds (квадруполь или DQ — допущение),
                      Δk₁ = ±dk_rel·|k₁|; траекторию у BPM качает корректор выше по ходу; нуль разности траекторий
                      ниже по ходу (по знакам Δk₁) → показание «пучок в центре магнита» (Diag.bba_measured);
      ramp            подъём секступолей и октуполей по траектории двух оборотов (доли 0,1…1, на каждой — balance),
                      как в примере pySC до включения ВЧ: без секступолей хроматизм не даёт пучку пережить
                      синхротронные колебания (на идеальной СИЛА-26 — 80 % частиц за 300 оборотов);
      rf_phase        фаза ВЧ: скан ручки фазы на 360°, наклон энергии по оборотам (из показаний BPM через модельную
                      дисперсию), подгонка a + b·sin φ + c·cos φ, нуль на устойчивом склоне (αc > 0 — падающем);
      rf_frequency    частота ВЧ: скан ±delta_span·|αc|·f, нуль наклона энергии линейной подгонкой;
      stored          запасён ли пучок: центроид выстрела жив через store_turns оборотов (успех шага), и доля
                      живых частиц пучка инжектора (форма pySC) — эффективность инжекции на этом этапе.
Секступоли и октуполи на время наладки выключены (базовое возмущение DK2/DK3 = −проект), ВЧ до шага rf — с
напряжением 0, излучение — mean. Нуль ручки фазы ВЧ неизвестен (задержка кабеля — случайная, rf_offset_deg).

Запуск опыта (ансамбль машин с ошибками APS-U, как co_existence.py):
    py -3.14 first_turn.py --lattice 26 --fracs 0.5,1 --seeds 20 --workers 12
    py -3.14 first_turn.py --seeds 1 --fracs 0 --steps first,stitch,balance,rf,store     # идеальная машина
Итог: workspace/results/first_turn_exp{N}[_tag].csv (машина на строку; «;», точка) и сводка в консоли.
"""
import argparse
import csv
import multiprocessing as mp
import os
import pickle
import shutil
import tempfile
import time

os.environ.setdefault("SS_SECTOR", "1")
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):   # один поток BLAS на процесс пула
    os.environ.setdefault(_v, "1")
import numpy as np

import diagnostics
import orbit_correct as oc
import ring_analysis as ra

RES = os.path.join("workspace", "results")
# Пример pySC (pySC/example.py), порядок координат ядра (x, px, y, py, t, δ); t — путь c·t, м.
PYSC_SIZE = (200e-6, 100e-6, 100e-6, 50e-6, 1e-4, 1e-3)        # σ пучка инжектора (beamSize)
PYSC_STATIC = (1e-3, 1e-4, 1e-3, 1e-4, 1e-3, 1e-3)             # σ статической ошибки ввода (staticInjectionZ)
PYSC_JITTER = (1e-4, 1e-5, 1e-4, 1e-5, 1e-4, 1e-4)             # σ дрожания от выстрела к выстрелу (randomInjectionZ)
LOST_AT = 0.6                                                   # нет сигнала BPM, если потеряно больше доли (beamLostAt)
STEPS = ("first", "stitch", "balance", "bba", "ramp", "rf", "store")
RAMP = (0.1, 0.325, 0.55, 0.775, 1.0)                           # доли силы нелинейных (pySC linspace(0.1, 1, 5))
C_LIGHT = 299792458.0


def _trunc(rng, sigma, cutoff):
    sigma = np.asarray(sigma, float)
    a = rng.normal(0.0, 1.0, sigma.shape)
    m = np.abs(a) > cutoff
    while np.any(m):
        a[m] = rng.normal(0.0, 1.0, int(m.sum()))
        m = np.abs(a) > cutoff
    return a * sigma


class Injector:
    """Пучок инжектора одной машины. static — σ статической ошибки ввода (одна на машину, гаусс с обрезкой cutoff·σ),
    jitter — σ дрожания (новое на каждый выстрел), size — σ формы пучка (выборка формы фиксирована на машину: разности
    выстрелов — только от дрожания и уставок). n = 1 — одна частица в центроиде. Потоки RNG [seed, 0x696e/0x696f];
    статическая ошибка тянется первой, поэтому одинакова при любом n."""

    def __init__(self, n=1, size=PYSC_SIZE, static=PYSC_STATIC, jitter=PYSC_JITTER, seed=0, cutoff=2.0, center=None):
        rng = np.random.default_rng([int(seed), 0x696E])
        self.static = _trunc(rng, static, cutoff) if static is not None else np.zeros(6)
        self.n = int(n)
        self.shape = np.zeros((self.n, 6)) if self.n == 1 else rng.normal(0.0, 1.0, (self.n, 6)) * np.asarray(size, float)
        self.center = np.zeros(6) if center is None else np.asarray(center, float)
        self.jitter = np.asarray(jitter if jitter is not None else np.zeros(6), float)
        self.rj = np.random.default_rng([int(seed), 0x696F])
        self.shots = 0

    def shot(self):
        """Состояния одного выстрела (n, 6)."""
        self.shots += 1
        j = self.rj.normal(0.0, 1.0, 6) * self.jitter if np.any(self.jitter) else 0.0
        return self.shape + self.center + self.static + j


def observe(ring, states, turns, rows, diag=None, lost_at=LOST_AT, turn0=0):
    """Пооборотные показания BPM в строках rows за turns оборотов: dict x, y — (turns, nb) показания оператора
    (Diag.read_tbt; без diag — истинные центроиды), NaN — нет сигнала (потеряно больше доли lost_at); tr — доля живых
    частиц (turns, nb); xt, yt — истинные центроиды."""
    B = ring.track_bpm(states, turns, rows, turn0)                    # (n, turns, nb, 6)
    n = B.shape[0]
    alive = np.isfinite(B[..., 0]) & np.isfinite(B[..., 2])
    cnt = alive.sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        xt = np.where(alive, B[..., 0], 0.0).sum(0) / cnt
        yt = np.where(alive, B[..., 2], 0.0).sum(0) / cnt
    sig = (n - cnt) <= lost_at * n
    xt[~sig] = np.nan; yt[~sig] = np.nan
    if diag is not None:
        mx, my = diag.read_tbt(xt, yt)
    else:
        mx, my = xt.copy(), yt.copy()
    return dict(x=mx, y=my, tr=cnt / n, xt=xt, yt=yt)


def _reach(mx, my):
    """Сколько BPM подряд от начала с сигналом в обеих плоскостях."""
    ok = np.isfinite(mx) & np.isfinite(my)
    return int(np.argmin(ok)) if not ok.all() else len(ok)


def golden_donut(r0, r1, n):
    """n точек золотой спирали в кольце радиусов r0..r1 (как goldenDonut у SC): (dx, dy)."""
    i = np.arange(int(n))
    r = np.sqrt(r0 ** 2 + (r1 ** 2 - r0 ** 2) * i / max(int(n) - 1, 1))
    phi = i * np.pi * (3.0 - np.sqrt(5.0))
    return r * np.cos(phi), r * np.sin(phi)


def _apply(ring, corr, thx, thy, diag=None, dks=()):
    """Уставки корректоров (через источники diag: калибровка, предел) + транзитные Δk₁ dks. None — нули."""
    thx = np.zeros(len(corr)) if thx is None else thx
    thy = np.zeros(len(corr)) if thy is None else thy
    ax, ay = (thx, thy) if diag is None else diag.actual(thx, thy)
    ring.apply_perturb(kicks=list(zip(corr, np.asarray(ax, float).tolist())),
                       vkicks=list(zip(corr, np.asarray(ay, float).tolist())), dks=list(dks))


def _clip(thx, thy, diag):
    return (thx, thy) if diag is None else diag.clip(thx, thy)


# ---------------------------------------------------------------------------------------------------------------
# Матрицы отклика траектории
# ---------------------------------------------------------------------------------------------------------------
JT = 3                                                          # оборотов у отклика на ввод J (BBA: окно до 3-го)
J_AMP = (1e-6, 1e-7, 1e-6, 1e-7, 1e-5)                         # пробные x, px, y, py, δ для J


def ft_response(ideal, corr, rows, theta=1e-5):
    """Траекторный отклик в строках rows на идеальной машине: T1x/T1y — первый оборот (причинный), T2x/T2y — второй
    (nb × nc, м/рад) — от кика θ корректора, частица из нуля; Jx/Jy — (JT·nb × 5): показания по оборотам подряд от
    начального (x, px, y, py, δ) на вводе (для вычитания дрожания инжекции). ideal мутируется и сбрасывается."""
    rows = np.asarray(rows, int); corr = list(corr)
    ideal.apply_perturb()
    bj = ideal.track_bpm(np.zeros((1, 6)), JT, rows)[0]
    st = np.zeros((5, 6))
    for k, (col, a) in enumerate(zip((0, 1, 2, 3, 5), J_AMP)):
        st[k, col] = a
    B = ideal.track_bpm(st, JT, rows)
    Jx = np.stack([(B[k, :, :, 0] - bj[:, :, 0]).ravel() / J_AMP[k] for k in range(5)], 1)
    Jy = np.stack([(B[k, :, :, 2] - bj[:, :, 2]).ravel() / J_AMP[k] for k in range(5)], 1)
    base = ideal.track_bpm(np.zeros((1, 6)), 2, rows)[0]
    out = {k: np.zeros((len(rows), len(corr))) for k in ("T1x", "T1y", "T2x", "T2y")}
    for j, c in enumerate(corr):
        for pl, (kw, col) in enumerate((("kicks", 0), ("vkicks", 2))):
            ideal.apply_perturb(**{kw: [(c, theta)]})
            b = ideal.track_bpm(np.zeros((1, 6)), 2, rows)[0]
            d = (b[:, :, col] - base[:, :, col]) / theta
            key = "x" if pl == 0 else "y"
            out["T1" + key][:, j] = np.nan_to_num(d[0]); out["T2" + key][:, j] = np.nan_to_num(d[1])
    ideal.apply_perturb()
    out.update(corr=corr, rows=rows, Jx=np.nan_to_num(Jx), Jy=np.nan_to_num(Jy))
    return out


def cached_ft_response(ideal, lattice, rows, tag="", rebuild=False):
    """ft_response с кэшем workspace/results/ft_resp_exp{N}_nsl{nsl}{tag}.pkl (инвалидация: n_mag, периметр,
    корректоры, строки, излучение, срезы, подпись оптики). Только идеальная машина: кольцо с рабочей папкой ошибок (ws) — ошибка, иначе
    кэш тихо подменился бы откликом машины с ошибками."""
    if getattr(ideal, "ws", None):
        raise ValueError("cached_ft_response: отклик — только на идеальной машине (у кольца задан ws)")
    nsl = int(getattr(ideal, "nsl", 40))
    path = os.path.join(RES, f"ft_resp_exp{int(lattice)}_nsl{nsl}{tag}.pkl")
    corr = oc.corrector_indices(ideal)
    rows = np.asarray(rows, int)
    key = dict(n_mag=ideal.n_mag, circ=round(float(ideal.circumference), 9), corr=list(corr), rows=rows.tolist(),
               rad=str(getattr(ideal, "radiation", "")), nsl_dev=sorted(getattr(ideal, "nsl_dev", {}).items()), v=2,
               optics=oc.optics_signature(ideal))              # силы элементов: другие K той же раскладки — пересчёт
    if not rebuild and os.path.exists(path):
        try:
            with open(path, "rb") as f:
                r = pickle.load(f)
            if r.get("key") == key:
                return r
        except Exception:
            pass
    r = ft_response(ideal, corr, rows)
    r["key"] = key
    os.makedirs(RES, exist_ok=True)
    with open(path, "wb") as f:
        pickle.dump(r, f)
    return r


# ---------------------------------------------------------------------------------------------------------------
# Протяжка, сшивка, баланс
# ---------------------------------------------------------------------------------------------------------------
class _Shooter:
    """Выстрел: уставки → инжекция → показания за turns оборотов; счётчик выстрелов."""

    def __init__(self, ring, inj, R, diag, lost_at):
        self.ring, self.inj, self.R, self.diag, self.lost_at = ring, inj, R, diag, lost_at
        self.shots = 0

    def __call__(self, thx, thy, turns=1, dks=()):
        _apply(self.ring, self.R["corr"], thx, thy, self.diag, dks)
        self.shots += 1
        return observe(self.ring, self.inj.shot(), turns, self.R["rows"], self.diag, self.lost_at)


def _upstream(R, row_limit, n_cm):
    """Позиции (в R["corr"]) последних n_cm корректоров с индексом элемента < row_limit."""
    c = np.asarray(R["corr"], int)
    pos = np.nonzero(c < row_limit)[0]
    return pos[-int(n_cm):] if len(pos) else pos


def _wiggle(shoot, R, thx, thy, best, reach_of, turns, n_cm, steps, rng_r, confirm=3, row_limit=None):
    """Покачивание последних n_cm корректоров перед местом потери по золотой спирали (SC wiggle). Возврат
    (thx, thy, best, нашли?)."""
    lim = row_limit if row_limit is not None else int(R["rows"][max(best - 1, 0)])
    sel = _upstream(R, lim, n_cm)
    if not len(sel):
        return thx, thy, best, False
    dx, dy = golden_donut(rng_r[0], rng_r[1], steps)
    for i in range(len(dx)):
        tx, ty = thx.copy(), thy.copy()
        tx[sel] += dx[i]; ty[sel] += dy[i]
        tx, ty = _clip(tx, ty, shoot.diag)
        if reach_of(shoot(tx, ty, turns)) > best:
            got = [reach_of(shoot(tx, ty, turns)) for _ in range(confirm)]
            if min(got) > best:
                return tx, ty, min(got), True
    return thx, thy, best, False


def first_turn(ring, inj, R, diag=None, max_steps=100, max_shots=3000, rcond=5e-2, relax=0.85, repro=5,
               wiggle_after=20, wiggle_steps=64, wiggle_range=(50e-6, 200e-6), wiggle_max_cm=5, lost_at=LOST_AT,
               thx=None, thy=None):
    """Протяжка первого оборота по показаниям BPM (SCfeedbackFirstTurn). R — cached_ft_response (строки — BPM).
    Возврат dict(ok, thx, thy, shots, steps, wiggles, reach — история достигнутых BPM, error: 0 — успех, 1 — предел
    шагов/выстрелов, 2 — нет сигнала уже в первом BPM, 3 — покачивание исчерпано)."""
    nb = len(R["rows"])
    thx = np.zeros(len(R["corr"])) if thx is None else np.array(thx, float)
    thy = np.zeros(len(R["corr"])) if thy is None else np.array(thy, float)
    shoot = _Shooter(ring, inj, R, diag, lost_at)
    reach_of = lambda o: _reach(o["x"][0], o["y"][0])
    hist, steps, wig, n_cm, best, stall, run = [], 0, 0, 1, -1, 0, 0

    def out(err):
        return dict(ok=err == 0, error=err, thx=thx, thy=thy, shots=shoot.shots, steps=steps, wiggles=wig,
                    reach=hist, best=max(hist) if hist else 0)
    while steps < max_steps and shoot.shots < max_shots:
        o = shoot(thx, thy)
        mx, my = o["x"][0], o["y"][0]
        r = _reach(mx, my); hist.append(r)
        if r == 0:
            return out(2)
        run = run + 1 if r == nb else 0
        if run >= repro:
            return out(0)
        if r > best:
            best, stall = r, 0
        else:
            stall += 1
        if stall >= wiggle_after and r < nb:
            # покачивание — у ТЕКУЩЕГО места потери (охват r при нынешних уставках), успех — охват больше r (как
            # stitch); исторический best мог быть достигнут другими уставками, и у его BPM пучка сейчас нет
            thx, thy, nbst, found = _wiggle(shoot, R, thx, thy, r, reach_of, 1, n_cm, wiggle_steps, wiggle_range)
            wig += 1; stall = 0
            best = nbst                                              # опора застоя — от нынешнего охвата
            if found:
                n_cm = 1
                continue
            for _ in range(3):                                       # не помогло: три шага коррекции и шире
                o = shoot(thx, thy); r = _reach(o["x"][0], o["y"][0]); hist.append(r)
                if r == 0:
                    return out(2)
                thx, thy = _svd_step(thx, thy, R["T1x"][:r], R["T1y"][:r], o["x"][0][:r], o["y"][0][:r], rcond, relax, diag)
                steps += 1
            n_cm += 1
            if n_cm > wiggle_max_cm:
                return out(3)
            continue
        thx, thy = _svd_step(thx, thy, R["T1x"][:r], R["T1y"][:r], mx[:r], my[:r], rcond, relax, diag)
        steps += 1
    return out(1)


def _svd_step(thx, thy, Ax, Ay, bx, by, rcond, relax, diag):
    """θ ← θ − relax·A⁺·b по обеим плоскостям (A, b — только строки с сигналом), с пределом источников."""
    vx, vy = np.isfinite(bx), np.isfinite(by)
    if vx.any():
        thx = thx - relax * (np.linalg.pinv(Ax[vx], rcond=rcond) @ bx[vx])
    if vy.any():
        thy = thy - relax * (np.linalg.pinv(Ay[vy], rcond=rcond) @ by[vy])
    return _clip(thx, thy, diag)


def stitch(ring, inj, R, thx, thy, diag=None, n_bpms=3, max_steps=20, max_shots=3000, rcond=5e-2, relax=0.85,
           repro=5, wiggle_after=20, wiggle_steps=64, wiggle_range=(50e-6, 200e-6), wiggle_max_cm=5, lost_at=LOST_AT):
    """Сшивка второго оборота (SCfeedbackStitch). Пока второй оборот не достигает k = n_bpms BPM — протяжка второго
    оборота: цель [m₁; m₂ достигнутые] → 0, при застое — покачивание корректоров перед местом потери (у начала
    оборота — корректоров конца кольца). Затем до max_steps шагов сшивки [m₁; m₂[:k] − m₁[:k]] → 0. Успех — repro
    выстрелов подряд второй оборот проходит все BPM (раньше — досрочно) или, после всех шагов, достигает k BPM.
    Возврат как first_turn; reach — история (nb + BPM второго оборота)."""
    nb = len(R["rows"])
    thx, thy = np.array(thx, float), np.array(thy, float)
    shoot = _Shooter(ring, inj, R, diag, lost_at)
    T1x, T1y, T2x, T2y = R["T1x"], R["T1y"], R["T2x"], R["T2y"]
    k = min(int(n_bpms), nb)
    steps, sst, wig, n_cm, best, stall, run_k, run_f, hist = 0, 0, 0, 1, -1, 0, 0, 0, []

    def reach2(o):
        r1 = _reach(o["x"][0], o["y"][0])
        return r1 if r1 < nb else nb + _reach(o["x"][1], o["y"][1])

    def out(err):
        return dict(ok=err == 0, error=err, thx=thx, thy=thy, shots=shoot.shots, steps=steps, wiggles=wig,
                    reach=hist, best=max(hist) if hist else 0)
    while shoot.shots < max_shots and steps < 4 * max_steps + 100:
        o = shoot(thx, thy, 2)
        r = reach2(o); hist.append(r)
        if r < nb:                                                   # первый оборот потерян: вернуть протяжкой
            run_k = run_f = 0
            if r == 0:
                return out(2)
            thx, thy = _svd_step(thx, thy, T1x[:r], T1y[:r], o["x"][0][:r], o["y"][0][:r], rcond, relax, diag)
            steps += 1
            continue
        r2 = r - nb
        run_k = run_k + 1 if r2 >= k else 0
        run_f = run_f + 1 if r2 == nb else 0
        if run_f >= repro or (sst >= max_steps and run_k >= repro):
            return out(0)
        m1x, m1y, m2x, m2y = o["x"][0], o["y"][0], o["x"][1], o["y"][1]
        if r2 < k:                                                   # второй оборот: протяжка
            if r > best:
                best, stall = r, 0
            else:
                stall += 1
            if stall >= wiggle_after:
                lim = int(R["rows"][r2 - 1]) if r2 > 0 else int(ring.n_mag)
                thx, thy, nbst, found = _wiggle(shoot, R, thx, thy, r, reach2, 2, n_cm, wiggle_steps, wiggle_range,
                                                row_limit=lim)
                wig += 1; stall = 0
                if found:
                    best, n_cm = nbst, 1
                else:
                    n_cm += 1
                    if n_cm > wiggle_max_cm:
                        return out(3)
                continue
            Ax = np.vstack([T1x, T2x[:r2]]); Ay = np.vstack([T1y, T2y[:r2]])
            bx = np.concatenate([m1x, m2x[:r2]]); by = np.concatenate([m1y, m2y[:r2]])
        elif sst >= max_steps:                                       # шаги сшивки кончились — набираем повторы
            continue
        else:                                                        # сшивка
            Ax = np.vstack([T1x, T2x[:k] - T1x[:k]]); Ay = np.vstack([T1y, T2y[:k] - T1y[:k]])
            bx = np.concatenate([m1x, m2x[:k] - m1x[:k]]); by = np.concatenate([m1y, m2y[:k] - m1y[:k]])
            sst += 1
        thx, thy = _svd_step(thx, thy, Ax, Ay, bx, by, rcond, relax, diag)
        steps += 1
    return out(1)


def balance(ring, inj, R, thx, thy, diag=None, max_steps=32, rcond=5e-2, relax=0.85, tol=1e-2, lost_at=LOST_AT):
    """Баланс двух оборотов (SCfeedbackBalance): [m₁; (m₂ − m₁) по достигнутым BPM второго оборота] → 0. Лучшие
    уставки — с полным вторым оборотом и меньшей СКО цели (без полного — с большим охватом второго оборота); стоп —
    первый оборот потерян, СКО уменьшилась меньше чем на долю tol, или max_steps. Возврат dict(ok — второй оборот
    полный у лучших уставок, thx, thy, shots, steps, rms — история СКО цели, м)."""
    nb = len(R["rows"])
    thx, thy = np.array(thx, float), np.array(thy, float)
    shoot = _Shooter(ring, inj, R, diag, lost_at)
    T1x, T1y, T2x, T2y = R["T1x"], R["T1y"], R["T2x"], R["T2y"]
    hist, best, prev = [], None, None
    steps = 0
    for steps in range(max_steps + 1):
        o = shoot(thx, thy, 2)
        r1 = _reach(o["x"][0], o["y"][0]); r2 = _reach(o["x"][1], o["y"][1])
        if r1 < nb:
            break
        bx = np.concatenate([o["x"][0], (o["x"][1] - o["x"][0])[:r2]])
        by = np.concatenate([o["y"][0], (o["y"][1] - o["y"][0])[:r2]])
        v = float(np.sqrt(np.mean(np.r_[bx, by] ** 2)))
        hist.append(v)
        full = r2 == nb
        score = (0 if full else 1, 0 if full else -r2, v)
        if best is None or score < best[0]:
            best = (score, thx.copy(), thy.copy(), full)
        if full and prev is not None and prev[1] and v > prev[0] * (1.0 - tol):
            break
        prev = (v, full)
        if steps == max_steps:
            break
        Ax = np.vstack([T1x, (T2x - T1x)[:r2]]); Ay = np.vstack([T1y, (T2y - T1y)[:r2]])
        thx, thy = _svd_step(thx, thy, Ax, Ay, bx, by, rcond, relax, diag)
    if best is None:
        return dict(ok=False, thx=thx, thy=thy, shots=shoot.shots, steps=steps, rms=hist)
    return dict(ok=bool(best[3]), thx=best[1], thy=best[2], shots=shoot.shots, steps=steps, rms=hist)


def ramp(ring, inj, R, thx, thy, nonlin, diag=None, fracs=RAMP, lost_at=LOST_AT):
    """Подъём нелинейных магнитов по траектории двух оборотов (пример pySC): на доле s сила = s·проект (базовое
    возмущение −(1−s)·v), затем balance. Возврат dict(ok, thx, thy, step — последняя взятая доля, shots)."""
    base0 = [p for p in ring._perturb if p[0] not in ("DK2", "DK3")]
    thx, thy = np.array(thx, float), np.array(thy, float)
    shots, last = 0, 0.0
    for f in fracs:
        ring.set_base(base0 + [(c, j, -(1.0 - f) * v) for c, j, v in nonlin if f < 1.0])
        b = balance(ring, inj, R, thx, thy, diag, lost_at=lost_at)
        shots += b["shots"]
        if not b["ok"]:
            return dict(ok=False, thx=thx, thy=thy, step=last, shots=shots)
        thx, thy, last = b["thx"], b["thy"], float(f)
    return dict(ok=True, thx=thx, thy=thy, step=last, shots=shots)


def survival(ring, inj, R, thx, thy, turns, diag=None, lost_at=LOST_AT):
    """Сколько оборотов подряд пучок виден на всех BPM (показания по оборотам, один выстрел)."""
    _apply(ring, R["corr"], thx, thy, diag)
    o = observe(ring, inj.shot(), turns, R["rows"], diag, lost_at)
    nb = len(R["rows"])
    for t in range(turns):
        if _reach(o["x"][t], o["y"][t]) < nb:
            return t
    return turns


# ---------------------------------------------------------------------------------------------------------------
# Траекторный BBA
# ---------------------------------------------------------------------------------------------------------------
def trajectory_bba(ring, inj, R, thx, thy, diag, pos=None, ref_kinds=("quad", "dq"), dk_rel=0.1, n_set=5, sweep=500e-6,
                   window=20, min_resp=1.0, n_up=5, jitter_fit=True, lost_at=LOST_AT, k1=None):
    """Траекторный BBA у BPM pos (позиции в R["rows"]; None — все). Опора — ближайший по s магнит вида ref_kinds;
    его k₁ модулируется ±dk_rel·|k₁| (DK — возбуждение квадруполя). По умолчанию опора — квадруполь или DQ
    (у СИЛА-26 медиана 0,2 м; ДОПУЩЕНИЕ: градиент DQ меняется отдельно от поля диполя — несколько обмоток, КД нет).
    Только чистые квадруполи (ref_kinds=("quad",)) у реш. 26 — медиана 0,9 м, у половины BPM опора за диполями в
    1,9 м: качание у датчика почти не двигает пучок в опоре, подгонка вырождается (ошибки до мм) — проверено. Траекторию у BPM качает один корректор на плоскость
    (наибольший отклик) на n_set уставок в пределах ±sweep у BPM. Измерение — в первом обороте, если выше опоры не
    меньше n_up BPM и отклик корректора ≥ min_resp м/рад, иначе во втором.
    Разность показаний D = m(+Δk) − m(−Δk) в window BPM ниже опоры ∝ (u − u₀), u — показание BPM, u₀ — «пучок в
    центре опоры»: по каждому BPM окна прямая D(u), u₀ = −Σ a·s / Σ s². ДРОЖАНИЕ ИНЖЕКЦИИ (своё у каждого выстрела)
    вычитается (jitter_fit): разность двух выстрелов ВЫШЕ опоры — только дрожание, его (x, px, y, py, δ) на вводе
    подгоняется по этим BPM (модельная матрица R["Jx"/"Jy"]) и вычитается из D в окне. Результат — в diag
    (bba_measured). k1 — уставки k₁ опор (None — из ring.mags: проект знает оператор). Возврат dict(pos, ref, u0x,
    u0y, shots, turn — оборот измерения)."""
    rows = np.asarray(R["rows"], int); nb = len(rows)
    pos = np.arange(nb) if pos is None else np.asarray(pos, int)
    ref, _ = diagnostics.nearest(ring, rows, tuple(ref_kinds))
    TT = {"x": np.vstack([R["T1x"], R["T2x"]]), "y": np.vstack([R["T1y"], R["T2y"]])}
    Jx, Jy = R.get("Jx"), R.get("Jy")
    shoot = _Shooter(ring, inj, R, diag, lost_at)
    u0 = {"x": np.full(len(pos), np.nan), "y": np.full(len(pos), np.nan)}
    turn_of = np.zeros(len(pos), int)
    sets = np.linspace(-1.0, 1.0, int(n_set))
    for n, b in enumerate(pos):
        q = int(ref[b])
        kq = float(ring.mags[q].k1) if k1 is None else float(k1[q])
        dk = dk_rel * abs(kq)
        if dk == 0.0:
            continue
        jq = int(np.searchsorted(rows, q, side="right"))            # первый BPM ниже опоры в обороте
        ok1 = (jq >= n_up and np.max(np.abs(R["T1x"][b])) >= min_resp and np.max(np.abs(R["T1y"][b])) >= min_resp)
        tb = 0 if ok1 else 1
        turn_of[n] = tb
        pb, pq = tb * nb + b, tb * nb + jq
        cx = int(np.argmax(np.abs(TT["x"][pb]))); cy = int(np.argmax(np.abs(TT["y"][pb])))
        ax, ay = sweep / TT["x"][pb, cx], sweep / TT["y"][pb, cy]
        win = np.array([p for p in range(pq, pq + int(window) + 1) if p != pb][:int(window)], int)
        up = np.arange(pq)
        turns = int(win.max() // nb) + 1
        use_j = jitter_fit and Jx is not None and len(up) >= n_up and turns <= Jx.shape[0] // nb
        U = {"x": [], "y": []}; D = {"x": [], "y": []}
        for sv in sets:
            tx, ty = thx.copy(), thy.copy()
            tx[cx] += sv * ax; ty[cy] += sv * ay
            tx, ty = _clip(tx, ty, diag)
            mp_ = shoot(tx, ty, turns, dks=[(q, dk)]); mm = shoot(tx, ty, turns, dks=[(q, -dk)])
            dd = {pl: mp_[pl].ravel() - mm[pl].ravel() for pl in ("x", "y")}
            if use_j:                                               # дрожание по BPM выше опоры → вычесть в окне
                vx, vy = np.isfinite(dd["x"][up]), np.isfinite(dd["y"][up])
                A = np.vstack([Jx[up][vx], Jy[up][vy]])
                y_ = np.concatenate([dd["x"][up][vx], dd["y"][up][vy]])
                if len(y_) >= 6:
                    j = np.linalg.lstsq(A, y_, rcond=None)[0]
                    dd["x"] = dd["x"] - np.concatenate([Jx @ j, np.zeros(max(0, dd["x"].size - Jx.shape[0]))])[:dd["x"].size]
                    dd["y"] = dd["y"] - np.concatenate([Jy @ j, np.zeros(max(0, dd["y"].size - Jy.shape[0]))])[:dd["y"].size]
            for pl in ("x", "y"):
                a_ = mp_[pl].ravel(); c_ = mm[pl].ravel()
                U[pl].append(0.5 * (a_[pb] + c_[pb])); D[pl].append(dd[pl][win])
        for pl in ("x", "y"):
            u = np.asarray(U[pl]); d = np.asarray(D[pl])                 # (n_set,), (n_set, window)
            num = den = 0.0
            for w in range(d.shape[1]):
                v = np.isfinite(u) & np.isfinite(d[:, w])
                if v.sum() < 3:
                    continue
                sl, ic = np.polyfit(u[v], d[v, w], 1)
                num += ic * sl; den += sl * sl
            if den > 0:
                u0[pl][n] = -num / den
    diag.bba_measured(pos, u0["x"], u0["y"])
    return dict(pos=pos, ref=ref[pos], u0x=u0["x"], u0y=u0["y"], shots=shoot.shots, turn=turn_of)


# ---------------------------------------------------------------------------------------------------------------
# Захват ВЧ
# ---------------------------------------------------------------------------------------------------------------
def energy_slope(mx, eta):
    """Наклон энергии за оборот по пооборотным показаниям x (turns, nb): δ̂ₙ = Σ η·(xₙ − x₀) / Σ η² по BPM с сигналом,
    прямая через 0 по оборотам до первого без сигнала. Возврат (наклон, оборотов с сигналом); NaN — < 2 оборотов."""
    eta = np.asarray(eta, float)
    d = []
    for t in range(1, mx.shape[0]):
        v = np.isfinite(mx[t]) & np.isfinite(mx[0])
        if v.sum() < 3:
            break
        e = eta[v]
        d.append(float(np.dot(e, mx[t, v] - mx[0, v]) / np.dot(e, e)))
    if not d:
        return np.nan, 1 if np.isfinite(mx[0]).any() else 0
    n = np.arange(1, len(d) + 1, dtype=float)
    return float(np.dot(n, d) / np.dot(n, n)), len(d) + 1


def _wrap(a):
    return (a + 180.0) % 360.0 - 180.0


class RfKnobs:
    """Ручки ВЧ оператора: фаза (нуль ручки сдвинут от фазы ядра на неизвестную задержку offset_deg), частота, напряжение."""

    def __init__(self, ring, volt_mv, offset_deg=0.0, phase_knob=0.0, freq_hz=None):
        self.ring, self.volt, self.offset = ring, float(volt_mv), float(offset_deg)
        self.phase = float(phase_knob)
        self.freq = float(freq_hz) if freq_hz else float(ring.rf_frequency())
        self.on = False

    def apply(self):
        self.ring.set_rf(volt_mv=self.volt if self.on else 0.0, phase_deg=float(self.phase + self.offset),
                         freq_hz=self.freq)


def rf_phase(ring, inj, R, knobs, eta, diag=None, n_steps=15, n_turns=20, alphac=1.0, thx=None, thy=None,
             lost_at=LOST_AT):
    """Фаза ВЧ (SCsynchPhaseCorrection): ручка фазы φ — скан на 360° вокруг текущей (n_steps точек), на каждой —
    наклон энергии energy_slope за n_turns оборотов; подгонка a + b·sin φ + c·cos φ; нуль, где энергия не меняется, на
    устойчивом склоне (αc > 0: dE/dφ < 0). knobs.phase ← найденная. Возврат dict(ok, phase, phases, slopes, fit)."""
    _apply(ring, R["corr"], thx, thy, diag)
    knobs.on = True
    ph0 = knobs.phase
    phases = ph0 + np.linspace(-180.0, 180.0, int(n_steps), endpoint=False)
    sl = np.full(len(phases), np.nan)
    for i, p in enumerate(phases):
        knobs.phase = float(p); knobs.apply()
        o = observe(ring, inj.shot(), n_turns, R["rows"], diag, lost_at)
        sl[i] = energy_slope(o["x"], eta)[0]
    v = np.isfinite(sl)
    res = dict(ok=False, phase=ph0, phases=phases, slopes=sl, fit=None)
    if v.sum() < 3:
        knobs.phase = ph0; knobs.apply()
        return res
    r = np.deg2rad(phases[v])
    A = np.c_[np.ones(v.sum()), np.sin(r), np.cos(r)]
    a, b, c = np.linalg.lstsq(A, sl[v], rcond=None)[0]
    R_ = float(np.hypot(b, c)); res["fit"] = (float(a), float(b), float(c))
    if not (R_ > abs(a)):
        knobs.phase = ph0; knobs.apply()
        return res
    psi = np.arctan2(c, b)                                           # b sin φ + c cos φ = R sin(φ + ψ)
    z = np.arcsin(-a / R_)
    cand = [z - psi, np.pi - z - psi]
    sign = 1.0 if alphac >= 0 else -1.0
    stab = [p for p in cand if sign * (b * np.cos(p) - c * np.sin(p)) < 0]
    best = stab[0] if stab else cand[0]
    knobs.phase = float(ph0 + _wrap(np.rad2deg(best) - ph0)); knobs.apply()
    res.update(ok=True, phase=knobs.phase)
    return res


def rf_frequency(ring, inj, R, knobs, eta, alphac, diag=None, delta_span=0.01, n_steps=15, n_turns=150,
                 thx=None, thy=None, lost_at=LOST_AT):
    """Частота ВЧ (SCsynchEnergyCorrection): скан Δf в ±delta_span·|αc|·f (δ синхронной частицы в ±delta_span),
    на каждой точке — наклон энергии energy_slope за n_turns оборотов, линейная подгонка, Δf* — нуль.
    knobs.freq ← f + Δf*. Точность на идеальной СИЛА-26: энергия запасённого на 3–5·10⁻⁴ выше ввода (средняя
    энергия за целый синхротронный период вместо наклона — не лучше, проверено); при выключенных секступолях частота
    ещё и подстраивается под удлинение пути бетатронной амплитудой ввода (∝ хроматизм: ошибка ввода 1 мм —
    Δf ≈ −100 Гц, δ на ~10⁻³ выше). Возврат dict(ok, freq, df, dfs, slopes, inside — нуль внутри скана)."""
    _apply(ring, R["corr"], thx, thy, diag)
    knobs.on = True
    f0 = knobs.freq
    span = float(delta_span) * abs(float(alphac)) * f0
    dfs = np.linspace(-span, span, int(n_steps))
    sl = np.full(len(dfs), np.nan)
    for i, d in enumerate(dfs):
        knobs.freq = f0 + float(d); knobs.apply()
        o = observe(ring, inj.shot(), n_turns, R["rows"], diag, lost_at)
        sl[i] = energy_slope(o["x"], eta)[0]
    v = np.isfinite(sl)
    res = dict(ok=False, freq=f0, df=0.0, dfs=dfs, slopes=sl, inside=False)
    if v.sum() < 2:
        knobs.freq = f0; knobs.apply()
        return res
    p = np.polyfit(dfs[v], sl[v], 1)
    if p[0] == 0.0:
        knobs.freq = f0; knobs.apply()
        return res
    d = float(-p[1] / p[0])
    knobs.freq = f0 + d; knobs.apply()
    res.update(ok=True, freq=knobs.freq, df=d, inside=bool(abs(d) <= span))
    return res


def stored(ring, beam, turns):
    """Доля частиц пучка beam (n, 6), живых через turns оборотов (track_loss: камеры и численные потери)."""
    return float(np.mean(ring.track_loss(beam, int(turns))["alive"]))


# ---------------------------------------------------------------------------------------------------------------
# Вся цепочка на одной машине
# ---------------------------------------------------------------------------------------------------------------
def nonlinear_off(ring, nonlin):
    """Выключить секступоли/октуполи базовым возмущением (nonlin = [(DK2|DK3, j, v_проект)])."""
    base = [p for p in ring._perturb if p[0] not in ("DK2", "DK3")]
    ring.set_base(base + [(c, j, -v) for c, j, v in nonlin])


def commission(ring, R, eta, alphac, inj, knobs, diag=None, steps=STEPS, store_beam=None, store_turns=300,
               mt_turns=50, bba_kw=None, rf_kw=None, ft_kw=None, rf_iters=2, log=None, nonlin=()):
    """Цепочка наладки живым пучком на кольце ring (машина с ошибками; ВЧ-кольцо, излучение mean, нелинейные выключены
    вызывающим — nonlinear_off). R — cached_ft_response в мониторах; eta, alphac — модельная дисперсия в BPM и αc;
    knobs — RfKnobs (ВЧ выключен до шага rf). Возврат dict: по шагу — ok, выстрелы, время; итоговые thx, thy."""
    say = log or (lambda *_: None)
    out = dict(steps=[])
    thx = np.zeros(len(R["corr"])); thy = np.zeros(len(R["corr"]))
    knobs.on = False; knobs.apply()
    ft_kw = dict(ft_kw or {})

    def done(name, t0, **kw):
        out[name] = dict(kw, sec=round(time.time() - t0, 2)); out["steps"].append(name)
        say(name, {k: v for k, v in kw.items() if not isinstance(v, (list, np.ndarray))})
    ok = True
    if "first" in steps:
        t0 = time.time()
        r = first_turn(ring, inj, R, diag, **ft_kw)
        thx, thy = r["thx"], r["thy"]
        done("first", t0, ok=r["ok"], error=r["error"], shots=r["shots"], steps=r["steps"], wiggles=r["wiggles"],
             best=r["best"])
        ok = r["ok"]
    if ok and "stitch" in steps:
        t0 = time.time()
        r = stitch(ring, inj, R, thx, thy, diag, **ft_kw)
        thx, thy = r["thx"], r["thy"]
        done("stitch", t0, ok=r["ok"], error=r["error"], shots=r["shots"], steps=r["steps"], wiggles=r["wiggles"])
        ok = r["ok"]
    if ok and "balance" in steps:
        t0 = time.time()
        r = balance(ring, inj, R, thx, thy, diag)
        thx, thy = r["thx"], r["thy"]
        mt = survival(ring, inj, R, thx, thy, mt_turns, diag)
        done("balance", t0, ok=r["ok"], shots=r["shots"], steps=r["steps"],
             rms0=r["rms"][0] if r["rms"] else np.nan, rms=min(r["rms"]) if r["rms"] else np.nan, turns=mt)
        ok = r["ok"]
    if ok and "bba" in steps and diag is not None:
        t0 = time.time()
        r = trajectory_bba(ring, inj, R, thx, thy, diag, **(bba_kw or {}))
        out["bba_result"] = r
        done("bba", t0, ok=True, shots=r["shots"], n=int(np.isfinite(r["u0x"]).sum()))
        b = balance(ring, inj, R, thx, thy, diag)                     # траектория к новой опоре показаний
        if b["ok"]:
            thx, thy = b["thx"], b["thy"]
    if ok and "ramp" in steps and nonlin:
        t0 = time.time()
        r = ramp(ring, inj, R, thx, thy, nonlin, diag)
        thx, thy = r["thx"], r["thy"]
        mt = survival(ring, inj, R, thx, thy, mt_turns, diag) if r["ok"] else 0
        done("ramp", t0, ok=r["ok"], step=r["step"], shots=r["shots"], turns=mt)
        ok = r["ok"]
    if ok and "rf" in steps:
        t0 = time.time()
        rk = dict(rf_kw or {})
        ph = fq = None
        for _ in range(int(rf_iters)):
            ph = rf_phase(ring, inj, R, knobs, eta, diag, alphac=alphac, thx=thx, thy=thy,
                          **{k: v for k, v in rk.items() if k in ("n_steps", "n_turns")})
            fq = rf_frequency(ring, inj, R, knobs, eta, alphac, diag, thx=thx, thy=thy,
                              **{k[2:]: v for k, v in rk.items() if k.startswith("f_")})
        done("rf", t0, ok=bool(ph and ph["ok"] and fq and fq["ok"]), phase=knobs.phase, freq=knobs.freq,
             df=fq["df"] if fq else np.nan, inside=fq["inside"] if fq else False,
             phase_ok=bool(ph and ph["ok"]), freq_ok=bool(fq and fq["ok"]))
        out["rf_scan"] = dict(phase=ph, freq=fq)
        ok = out["rf"]["ok"]
    if ok and "store" in steps:
        t0 = time.time()
        _apply(ring, R["corr"], thx, thy, diag)
        knobs.on = "rf" in steps
        knobs.apply()
        cap = stored(ring, inj.shot(), store_turns)                   # захват: центроид выстрела живёт store_turns
        fr = stored(ring, store_beam, store_turns) if store_beam is not None else np.nan
        done("store", t0, ok=cap >= 1.0, alive=fr, turns=store_turns)
    out.update(thx=thx, thy=thy)
    return out


# ---------------------------------------------------------------------------------------------------------------
# Опыт: ансамбль машин
# ---------------------------------------------------------------------------------------------------------------
G = {}


def _init(env):
    G.update(env)
    try:
        import ctypes
        k = ctypes.WinDLL("kernel32")
        k.GetCurrentProcess.restype = ctypes.c_void_p
        k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)
    except Exception:
        pass


def ring_rf(inf, nsl, nsl_dev, ws=None):
    """ВЧ-кольцо машины (излучение mean, ВЧ с нулевым напряжением; камеры из БД)."""
    import ring_cpp
    kw = dict(lattice=inf["_id"], design_mev=inf["energy_mev"], nsl=nsl, order=4, radiation="mean",
              rf=dict(volt_mv=0.0, harmonic=float(inf["rf"][1]), phase_deg=0.0))
    if nsl_dev:
        kw["nsl_dev"] = dict(nsl_dev)
    if ws:
        kw["ws"] = ws
    return ring_cpp.CppRing(**kw)


def true_rf(ring, knobs, V, z0=None):
    """ИСТИНА для отчёта: U₀ машины (потеря за оборот центроида ввода z0 при V = 0; None — частица из нуля),
    синхронная фаза ядра φs = 180° − asin(U₀/V) и её положение на ручке (φs − задержка)."""
    on = knobs.on
    knobs.on = False; knobs.apply()
    z = np.zeros((1, 6)) if z0 is None else np.asarray(z0, float).reshape(1, 6)
    d1 = float(ring.track(z, 1)[0, 5]) - float(z[0, 5])
    knobs.on = on; knobs.apply()
    from synchrotronsim.energy import total_energy          # design_mev — p0c: потеря — разность полных энергий
    E = float(ring.design_mev)
    U0 = total_energy(E) - total_energy(E * (1.0 + d1))
    phis = 180.0 - np.rad2deg(np.arcsin(U0 / V)) if abs(U0) < V else np.nan
    return U0, phis, _wrap(phis - knobs.offset)


def machine(task):
    """Одна машина (доля f, seed): ошибки → ВЧ-кольцо → нелинейные выкл. → цепочка commission. Строка результата."""
    import errors as errmod
    import co_existence as cx
    f, seed = task
    t0 = time.time()
    row = dict(frac=f, seed=seed)
    root = tempfile.mkdtemp(prefix="ft_")
    try:
        ws = None
        if f > 0:
            ws = os.path.join(root, "ws")
            errmod.perturbed_workspace(G["lat"], seed, cx.scale(G["tol"], f), ws, G["cutoff"],
                                       girders=G["girders"], bodies=G["bodies"], skip=G["skip"])
        r = ring_rf(G["inf"], G["nsl"], G["nsl_dev"], ws)
        try:
            r.set_threads(1)
            nonlinear_off(r, G["nonlin"])
            dg = None
            if G["diag"] is not None:
                dg = (diagnostics.from_machine(r, ws, G["lat"], G["mon"], G["R"]["corr"], seed, **G["diag"]) if ws
                      else diagnostics.Diag(r, G["mon"], G["R"]["corr"], seed, **G["diag"]))
            ij = dict(G["inj"]); n_store = ij.pop("n_store")
            inj = Injector(seed=seed, **ij)
            beam = Injector(seed=seed, **dict(ij, n=n_store)).shot() if n_store else None
            rng = np.random.default_rng([int(seed), 0x7266])
            knobs = RfKnobs(r, G["V"], offset_deg=float(rng.uniform(-180.0, 180.0)) if G["rf_unknown"] else 0.0,
                            phase_knob=0.0 if G["rf_unknown"] else G["phase0"])
            res = commission(r, G["R"], G["eta"], G["alphac"], inj, knobs, dg, steps=G["steps"], store_beam=beam,
                             store_turns=G["store_turns"], mt_turns=G["mt_turns"], bba_kw=G["bba_kw"],
                             rf_kw=G["rf_kw"], ft_kw=G["ft_kw"], nonlin=G["nonlin"])
            for st in res["steps"]:
                for k, v in res[st].items():
                    if isinstance(v, (bool, np.bool_)):
                        v = int(v)
                    if isinstance(v, (int, float, np.integer, np.floating)):
                        row[f"{st}_{k}"] = float(v) if isinstance(v, (float, np.floating)) else int(v)
            row["shots"] = int(inj.shots)
            if "rf" in res:
                U0, phis, phis_knob = true_rf(r, knobs, G["V"], inj.static)
                row.update(U0_kev=U0 * 1e3, phase_err_deg=_wrap(knobs.phase - phis_knob))
                _apply(r, G["R"]["corr"], res["thx"], res["thy"], dg)
                knobs.on = True; knobs.apply()
                tb = r.track_tbt(inj.static[None, :], G["store_turns"])[0]
                fin = np.isfinite(tb[:, 5])
                row["delta_s"] = float(np.mean(tb[fin, 5])) if fin.any() else float("nan")
                row["delta_inj"] = float(inj.static[5])
            if "bba_result" in res and dg is not None and ws:
                b = res["bba_result"]
                ex, ey = dg.center_error(b["ref"], b["pos"])
                okb = np.isfinite(b["u0x"]) & np.isfinite(b["u0y"])
                row.update(bba_rms_x=oc.rms(ex[okb]), bba_rms_y=oc.rms(ey[okb]), bba_n=int(okb.sum()),
                           bba_med_x=float(np.median(np.abs(ex[okb]))), bba_med_y=float(np.median(np.abs(ey[okb]))),
                           bba_before_x=oc.rms(dg.cx[b["pos"]]), bba_before_y=oc.rms(dg.cy[b["pos"]]))
            row["clip"] = int(dg.n_clip) if dg is not None else 0
            if len(res["thx"]):
                row.update(kick_x_max=float(np.max(np.abs(res["thx"]))), kick_y_max=float(np.max(np.abs(res["thy"]))))
        finally:
            r.close()
    except Exception as e:
        row["error"] = f"{type(e).__name__}: {e}"[:200]
    finally:
        shutil.rmtree(root, ignore_errors=True)
    row["sec"] = round(time.time() - t0, 2)
    return row


def environment(args):
    import errors as errmod
    import facility_report as fr
    inf = dict(fr.info_of(args.lattice)); inf["_id"] = args.lattice
    nsl_dev = None
    if args.slices == "tight":
        from synchrotronsim.convergence import cockpit_slices
        nsl_dev, _ = cockpit_slices(args.lattice)
    ideal = ring_rf(inf, args.nsl, nsl_dev)
    mon = np.array([i for i, k in enumerate(ideal.kinds) if k == "monitor"], int)
    tw = ra.twiss(ideal)
    eta = np.asarray(tw["etax"], float)[mon]
    nonlin = [("DK2", i, float(ideal.mags[i].k2)) for i, k in enumerate(ideal.kinds) if k == "sext"] + \
             [("DK3", i, float(ideal.mags[i].k3)) for i, k in enumerate(ideal.kinds) if k == "oct"]
    nonlinear_off(ideal, nonlin)
    R = cached_ft_response(ideal, args.lattice, mon, tag="_rf")
    ideal.close()
    groups = errmod.load_groups(args.lattice)
    skip = set().union(*[g["insts"] for g in groups]) if groups else set()
    km = [float(v) * 1e-6 for v in args.kick_max.split(",")] if args.kick_max.strip() not in ("", "0") else None
    diag = None if args.oracle else dict(offset=args.bpm_offset * 1e-6, gain=args.bpm_gain / 100.0,
                                         noise=args.bpm_noise * 1e-6, tbt_noise=args.tbt_noise * 1e-6,
                                         kick_gain=args.kick_gain / 100.0, kick_max=km, cutoff=args.cutoff,
                                         lost_at=args.lost_at)
    size = PYSC_SIZE if args.beam == "pysc" else tuple(float(v) for v in args.beam.split(","))
    return dict(lat=args.lattice, inf=inf, nsl=args.nsl, nsl_dev=nsl_dev, mon=mon, eta=eta,
                alphac=float(tw["alphac"]), nonlin=nonlin, R=R, tol=errmod.load_tolerances(args.table),
                cutoff=args.cutoff, skip=skip,
                girders=errmod.girders_by_gap(args.lattice, args.girder_gap, skip) if args.girder_gap > 0 else None,
                bodies=errmod.magnet_bodies(args.lattice, 1e-3, skip) if args.bodies else None,
                diag=diag, V=float(inf["rf"][0]), rf_unknown=not args.rf_known, phase0=args.rf_phase,
                steps=tuple(s for s in args.steps.split(",") if s), store_turns=args.store_turns,
                mt_turns=args.mt_turns,
                inj=dict(n=args.particles, size=size, static=None if args.no_static else PYSC_STATIC,
                         jitter=None if args.no_jitter else PYSC_JITTER, cutoff=args.cutoff, n_store=args.store_particles),
                bba_kw=dict(ref_kinds=tuple(args.bba_ref.split(",")), dk_rel=args.bba_dk, n_set=args.bba_steps,
                            sweep=args.bba_sweep * 1e-6, window=args.bba_window),
                rf_kw=dict(n_steps=args.phase_steps, n_turns=args.phase_turns, f_n_steps=args.freq_steps,
                           f_n_turns=args.freq_turns, f_delta_span=args.freq_span / 100.0),
                ft_kw=dict(max_steps=args.max_steps))


def summary(rows, steps):
    fr_ = sorted({r["frac"] for r in rows})
    print("\nдоля f | машин | " + " | ".join(steps) + " | ошибка фазы, ° | δs − δinj | BBA x/y, мкм | выстрелов | с")
    for f in fr_:
        rs = [r for r in rows if r["frac"] == f]
        cells = []
        for s in steps:
            k = f"{s}_ok"
            n = sum(1 for r in rs if r.get(k) == 1)
            cells.append(f"{n}/{len(rs)}")
        pe = [abs(r["phase_err_deg"]) for r in rs if np.isfinite(r.get("phase_err_deg", np.nan))]
        dd = [r["delta_s"] - r["delta_inj"] for r in rs if np.isfinite(r.get("delta_s", np.nan))]
        bx = [r["bba_rms_x"] for r in rs if "bba_rms_x" in r]; by = [r["bba_rms_y"] for r in rs if "bba_rms_y" in r]
        sh = [r.get("shots", 0) for r in rs]
        print(f"{f:g} | {len(rs)} | " + " | ".join(cells)
              + f" | {np.median(pe):.2f}" * bool(pe) + " | —" * (not pe)
              + (f" | {np.median(np.abs(dd)):.1e}" if dd else " | —")
              + (f" | {np.median(bx) * 1e6:.0f}/{np.median(by) * 1e6:.0f}" if bx else " | —")
              + f" | {int(np.median(sh)) if sh else 0} | {np.median([r['sec'] for r in rs]):.0f}")
    err = [r for r in rows if "error" in r]
    if err:
        print(f"ошибок: {len(err)}; первая: {err[0]['error']}")


def main():
    ap = argparse.ArgumentParser(description="Режим первого оборота: наладка живым пучком (SC/pySC) на ансамбле машин")
    ap.add_argument("--lattice", type=int, default=26)
    ap.add_argument("--table", default=os.path.join("workspace", "tables", "element_errors_apsu.csv"))
    ap.add_argument("--fracs", default="0.5,1.0", help="доли допусков f (0 — идеальная машина)")
    ap.add_argument("--seeds", type=int, default=10)
    ap.add_argument("--seed0", type=int, default=20000)
    ap.add_argument("--cutoff", type=float, default=2.0)
    ap.add_argument("--girder-gap", type=float, default=0.3)
    ap.add_argument("--no-bodies", dest="bodies", action="store_false")
    ap.add_argument("--nsl", type=int, default=8)
    ap.add_argument("--slices", choices=("tight", "none"), default="tight")
    ap.add_argument("--steps", default=",".join(STEPS), help="шаги: " + ",".join(STEPS))
    ap.add_argument("--oracle", action="store_true", help="без приборов: показания = истинные центроиды")
    ap.add_argument("--bpm-offset", type=float, default=500.0, help="смещение BPM, мкм (pySC/APS-U 500)")
    ap.add_argument("--bpm-gain", type=float, default=5.0, help="калибровка BPM, %%")
    ap.add_argument("--bpm-noise", type=float, default=1.0, help="шум орбиты, мкм (pySC NoiseCO 1)")
    ap.add_argument("--tbt-noise", type=float, default=10.0, help="шум по оборотам, мкм (pySC Noise 10)")
    ap.add_argument("--lost-at", type=float, default=LOST_AT, help="нет сигнала BPM при потере большей доли (pySC 0,6)")
    ap.add_argument("--kick-gain", type=float, default=5.0)
    ap.add_argument("--kick-max", default="1385,801", help="предел корректоров x,y, мкрад")
    ap.add_argument("--particles", type=int, default=1, help="частиц в выстреле наладки (1 — центроид, как у SC)")
    ap.add_argument("--beam", default="pysc", help="σ пучка x,px,y,py,t,δ или pysc")
    ap.add_argument("--no-static", action="store_true", help="без статической ошибки ввода")
    ap.add_argument("--no-jitter", action="store_true", help="без дрожания ввода")
    ap.add_argument("--max-steps", type=int, default=100)
    ap.add_argument("--mt-turns", type=int, default=50, help="оборотов проверки после баланса (ВЧ выключен)")
    ap.add_argument("--bba-ref", default="quad,dq", help="виды опор BBA (quad,dq — допущение: градиент DQ отдельно; quad)")
    ap.add_argument("--bba-dk", type=float, default=0.1, help="модуляция k₁ опоры ±доля")
    ap.add_argument("--bba-steps", type=int, default=5)
    ap.add_argument("--bba-sweep", type=float, default=500.0, help="размах траектории у BPM, мкм")
    ap.add_argument("--bba-window", type=int, default=20, help="BPM ниже опоры")
    ap.add_argument("--rf-known", action="store_true", help="нуль ручки фазы известен (без задержки кабеля)")
    ap.add_argument("--rf-phase", type=float, default=0.0, help="начальная ручка фазы при --rf-known, °")
    ap.add_argument("--phase-steps", type=int, default=15); ap.add_argument("--phase-turns", type=int, default=20)
    ap.add_argument("--freq-steps", type=int, default=15); ap.add_argument("--freq-turns", type=int, default=150)
    ap.add_argument("--freq-span", type=float, default=1.0, help="скан частоты: δ синхронной ±, %%")
    ap.add_argument("--store-turns", type=int, default=300, help="оборотов проверки запасённого пучка (≈ период синхротронных)")
    ap.add_argument("--store-particles", type=int, default=10)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 4))
    ap.add_argument("--tag", default="")
    args = ap.parse_args()
    t0 = time.time()
    env = environment(args)
    print(f"решётка {args.lattice}: {len(env['mon'])} BPM, {len(env['R']['corr'])} корректоров, αc {env['alphac']:.3e}, "
          f"V {env['V']:g} МВ; шаги {','.join(env['steps'])}; приборы {'оракул' if args.oracle else 'реальные'}; "
          f"среда {time.time() - t0:.0f} с")
    fracs = [float(v) for v in args.fracs.split(",")]
    tasks = [(f, args.seed0 + s) for f in fracs for s in range(args.seeds if f > 0 else 1)]
    rows = []
    if args.workers > 1 and len(tasks) > 1:
        with mp.get_context("spawn").Pool(min(args.workers, len(tasks)), initializer=_init, initargs=(env,)) as pool:
            for row in pool.imap_unordered(machine, tasks):
                rows.append(row)
                print(f"  f {row['frac']:g} seed {row['seed']}: " + ", ".join(
                    f"{s}={row.get(s + '_ok', '—')}" for s in env["steps"]) + f" ({row['sec']:.0f} с)"
                      + (f" ОШИБКА {row['error']}" if "error" in row else ""), flush=True)
    else:
        _init(env)
        for t in tasks:
            row = machine(t); rows.append(row)
            print(f"  f {row['frac']:g} seed {row['seed']}: " + ", ".join(
                f"{s}={row.get(s + '_ok', '—')}" for s in env["steps"]) + f" ({row['sec']:.0f} с)"
                  + (f" ОШИБКА {row['error']}" if "error" in row else ""), flush=True)
    rows.sort(key=lambda r: (r["frac"], r["seed"]))
    os.makedirs(RES, exist_ok=True)
    path = os.path.join(RES, f"first_turn_exp{args.lattice}{('_' + args.tag) if args.tag else ''}.csv")
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, keys, delimiter=";")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in keys})
    summary(rows, env["steps"])
    print(f"итог: {path} ({time.time() - t0:.0f} с)")


if __name__ == "__main__":
    main()
