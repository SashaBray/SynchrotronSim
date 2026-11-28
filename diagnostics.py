# -*- coding: utf-8 -*-
"""Реальные приборы наладки: BPM (смещение, калибровка, шум), корректоры (калибровка, предел), BBA, тюн.

Цепочка наладки без этого модуля — «оракул»: орбита известна точно на выходе каждого элемента, кик равен уставке.
С ним (Diag) коррекция видит только показания kind=monitor, а кики идут через источники питания:

  Показание BPM i (так же по y):   m_i = (1 + g_i)·(x_i − c_i) + n,   n ~ N(0, σ_n) — новое на каждое чтение;
    x_i — орбита в строке монитора — в рамке САМОГО датчика (монитор сдвинут вместе с опорой: строка
    track_elements сдвинутого элемента — в его рамке; проверено сдвигом одного BPM на 1 мм — показание −1 мм);
    c_i — электрический центр датчика в той же рамке: до BBA c_i ~ N(0, σ_off) (APS-U: 500 мкм); после BBA
    c_i = (q_i − b_i) + N(0, σ_bba) — истинный центр опорного магнита в рамке датчика (q_i — сдвиг магнита,
    b_i — сдвиг самого монитора, оба «опора + собственный») с остатком σ_bba (APS-U: 500 → 30 мкм, BBA
    ПРЕДПОЛАГАЕТСЯ, не моделируется). ДО 2026-11-27 было c_i = q_i (сдвиг монитора не вычитался): после «BBA»
    у датчика оставалась ошибка b_i + N(0, σ_bba) — у СИЛА-26 при f = 1 ≈ 85 мкм вместо 30 (b_i ≈ 80 мкм,
    q_i и b_i на одной опоре, корреляция 0,9) — результаты опыта APS-U с --diag до этой даты посчитаны так. Опорный магнит — ближайший по s элемент с градиентом (quad, dq): у реш. 26 медиана 0,2 м;
    для этапа «орбита по секступолям» — ближайший секступоль (BPM, ближайший к какому-либо секступолю).
    g_i — ошибка калибровки (СКО 5 %). Оператор делит показание на (1 + ĝ_i), ĝ — оценка LOCO (до неё 0).
  Корректор j:  фактический кик θ = (1 + e_j)·u,  u — уставка, |u| ≤ u_max. Оператор ставит u = θ_нужн/(1 + ê_j).
    u_max по умолчанию — 2,5 А всех обмоток 5-обмоточного корректора (матрица F2, corrector_authority.py):
    x — главная 1,385 мрад, y — четыре трима 0,801 мрад (тримы на y не дают поля по x).
  Тюн: измеренный = истинный + N(0, σ_ν).
  ORM (LOCO): измеренная = G·O·E + шум σ_n/(√2·θ_p) на элемент (центральная разность ±θ_p, по чтению на знак).

Случайные числа — отдельные потоки на машину seed: строй приборов [seed, 0x6270], шум [seed, 0x6271],
BBA [seed, 0x6272]; ошибки решётки (errors.py) не меняются. Обрезка гаусса — cutoff·σ, как у ошибок.
Вне модели: крен BPM (ложная связь), нелинейность и зависимость показания от тока.

Пооборотные показания (режим первого оборота, first_turn.py) — read_tbt: центроид живого пучка в монитор
по оборотам, свой шум σ_tbt (по примеру pySC 10 мкм против 1 мкм у орбиты); сигнала нет (NaN), если потеряно
больше доли lost_at пучка (pySC beamLostAt = 0,6) — это порог суммарного сигнала датчика, а не физики.
Измеренный BBA (траекторный, first_turn.trajectory_bba) не трогает центр датчика c_i: оператор вычитает
найденное показание o_i «пучок в центре опорного магнита» — read = (raw − o)/(1 + ĝ); o = 0 до BBA, поэтому
без измеренного BBA показания прежние бит-в-бит.
"""
import numpy as np

import errors as errmod

KICK_MAX = (1.385e-3, 0.801e-3)        # рад: x — главная обмотка 2,5 А, y — 4 трима по 2,5 А (F2, corrector_authority)


def _trunc(rng, sigma, n, cutoff):
    a = np.zeros(n)
    if not sigma or n == 0:
        return a
    a = rng.normal(0.0, sigma, n)
    m = np.abs(a) > cutoff * sigma
    while np.any(m):
        a[m] = rng.normal(0.0, sigma, int(m.sum()))
        m = np.abs(a) > cutoff * sigma
    return a


def nearest(ring, rows, kinds, max_dist=None):
    """Для каждой строки-монитора rows — индекс ближайшего по s магнита вида kinds (центр элемента; кольцо по
    кругу) и расстояние [м]. max_dist: дальше — индекс −1."""
    si, so = np.asarray(ring.s_in, float), np.asarray(ring.s_out, float)
    C = float(ring.circumference)
    q = np.array([i for i, k in enumerate(ring.kinds) if k in kinds], int)
    sm = so[np.asarray(rows, int)]
    d = np.abs(sm[:, None] - 0.5 * (si[q] + so[q])[None, :])
    d = np.minimum(d, C - d)
    j = d.argmin(1)
    idx, dist = q[j], d[np.arange(len(sm)), j]
    if max_dist is not None:
        idx = np.where(dist <= max_dist, idx, -1)
    return idx, dist


def sext_bpms(ring, rows):
    """Позиции (в rows) BPM, ближайших хотя бы к одному секступолю, и индекс этого секступоля (ближайшего из
    своих). Это точки этапа «орбита по секступолям»: BBA по секступолю, цель — показание 0."""
    si, so = np.asarray(ring.s_in, float), np.asarray(ring.s_out, float)
    C = float(ring.circumference)
    sx = np.array([i for i, k in enumerate(ring.kinds) if k == "sext"], int)
    sm = so[np.asarray(rows, int)]
    d = np.abs(sm[:, None] - 0.5 * (si[sx] + so[sx])[None, :])
    d = np.minimum(d, C - d)
    near_b = d.argmin(0)                                       # ближайший BPM каждого секступоля
    pos = np.unique(near_b)
    ref = np.array([sx[np.argmin(np.where(near_b == p, d[p], np.inf))] for p in pos], int)
    return pos, ref


class Diag:
    """Приборы одной машины. rows — строки track_elements мониторов; corr — индексы корректоров (как resp["corr"]);
    shifts — (dx, dy) полного сдвига каждого магнита (errors.element_shifts) — ИСТИНА, нужна только для BBA."""

    def __init__(self, ring, rows, corr, seed, shifts=None, offset=500e-6, bba=30e-6, gain=0.05, noise=1e-6,
                 kick_gain=0.05, kick_max=KICK_MAX, tune_noise=0.0, cutoff=2.5, orm_kick=20e-6,
                 tbt_noise=10e-6, lost_at=0.6):
        self.rows = np.asarray(rows, int); self.corr = list(corr)
        nb, nc = len(self.rows), len(self.corr)
        rng = np.random.default_rng([int(seed), 0x6270])
        self.cx, self.cy = _trunc(rng, offset, nb, cutoff), _trunc(rng, offset, nb, cutoff)
        self.gx, self.gy = _trunc(rng, gain, nb, cutoff), _trunc(rng, gain, nb, cutoff)
        self.ex, self.ey = _trunc(rng, kick_gain, nc, cutoff), _trunc(rng, kick_gain, nc, cutoff)
        self.rn = np.random.default_rng([int(seed), 0x6271])
        self.rb = np.random.default_rng([int(seed), 0x6272])
        self.ghx = np.zeros(nb); self.ghy = np.zeros(nb)       # оценки калибровки (LOCO)
        self.ox = np.zeros(nb); self.oy = np.zeros(nb)         # программные смещения измеренного BBA (сырые единицы)
        self.tbt_noise, self.lost_at = float(tbt_noise), float(lost_at)
        self.ehx = np.zeros(nc); self.ehy = np.zeros(nc)
        self.noise, self.tune_noise, self.cutoff, self.bba_sigma = float(noise), float(tune_noise), cutoff, bba
        self.kmax = (float(kick_max[0]), float(kick_max[1])) if kick_max else (np.inf, np.inf)
        self.orm_kick = float(orm_kick)
        self.ring_ref = ring
        self.shifts = shifts
        self.ref = "none"                                      # до BBA
        self.n_clip = 0                                        # сколько раз уставка упёрлась в предел (за всё время)

    # ---------- BPM ----------
    def raw(self, orb):
        """Показания без калибровки оператора: (1+g)(x − c) + шум."""
        x, y = orb[self.rows, 0], orb[self.rows, 2]
        nb = len(self.rows)
        nx = self.rn.normal(0.0, self.noise, nb) if self.noise else 0.0
        ny = self.rn.normal(0.0, self.noise, nb) if self.noise else 0.0
        return (1.0 + self.gx) * (x - self.cx) + nx, (1.0 + self.gy) * (y - self.cy) + ny

    def read(self, orb):
        """Показания, которые видит оператор: (сырые − o) / (1 + ĝ); o — смещения измеренного BBA (0 до него)."""
        mx, my = self.raw(orb)
        return (mx - self.ox) / (1.0 + self.ghx), (my - self.oy) / (1.0 + self.ghy)

    def read_tbt(self, x, y):
        """Пооборотные показания по центроидам x, y [..., nb] (NaN — нет сигнала): (1+g)(x − c) + N(0, σ_tbt) − o,
        делённое на (1 + ĝ). Новый шум на каждое чтение (поток шума машины)."""
        x = np.asarray(x, float); y = np.asarray(y, float)
        nx = self.rn.normal(0.0, self.tbt_noise, x.shape) if self.tbt_noise else 0.0
        ny = self.rn.normal(0.0, self.tbt_noise, y.shape) if self.tbt_noise else 0.0
        mx = (1.0 + self.gx) * (x - self.cx) + nx - self.ox
        my = (1.0 + self.gy) * (y - self.cy) + ny - self.oy
        return mx / (1.0 + self.ghx), my / (1.0 + self.ghy)

    def bba_measured(self, pos, ux, uy):
        """Принять измеренный BBA: у датчиков pos (позиции в rows) показание «пучок в центре опорного магнита» —
        ux, uy (в единицах оператора, как их вернул read/read_tbt) — дальше вычитается. NaN — датчик не измерен."""
        pos = np.asarray(pos, int)
        ux = np.asarray(ux, float); uy = np.asarray(uy, float)
        okx, oky = np.isfinite(ux), np.isfinite(uy)
        self.ox[pos[okx]] += ux[okx] * (1.0 + self.ghx[pos[okx]])
        self.oy[pos[oky]] += uy[oky] * (1.0 + self.ghy[pos[oky]])
        self.ref = "measured"

    def center_error(self, ref_idx, pos=None):
        """ИСТИНА для отчёта: ошибка нуля показаний относительно центра опорного магнита ref_idx (индексы кольца)
        у датчиков pos — (q − b − c) − o/(1 + g), м, по x и y: показание пучка, идущего через центр магнита (q — сдвиг
        магнита, b — сдвиг монитора: показание в рамке датчика)."""
        if self.shifts is None:
            raise ValueError("Diag.center_error: нужны истинные сдвиги магнитов")
        dx, dy = self.shifts
        pos = np.arange(len(self.rows)) if pos is None else np.asarray(pos, int)
        q = np.asarray(ref_idx, int)
        bx, by = self._mon_shift(pos)
        ex = (dx[q] - bx - self.cx[pos]) - self.ox[pos] / (1.0 + self.gx[pos])
        ey = (dy[q] - by - self.cy[pos]) - self.oy[pos] / (1.0 + self.gy[pos])
        return ex, ey

    def bba(self, ref="quad", pos=None, ref_idx=None):
        """BBA (ПРЕДПОЛАГАЕМЫЙ, как у APS-U): центр датчика ← истинный центр опорного магнита + N(0, σ_bba).
        ref='quad' — ближайший элемент с градиентом (quad, dq) для всех BPM; ref='sext' — для BPM pos (позиции
        в rows) опорные секступоли ref_idx, остальные датчики не трогаются."""
        if self.shifts is None:
            raise ValueError("Diag.bba: нужны истинные сдвиги магнитов (errors.element_shifts)")
        dx, dy = self.shifts
        if ref == "quad":
            idx, _ = nearest(self.ring_ref, self.rows, ("quad", "dq"))
            pos = np.arange(len(self.rows))
        else:
            idx = np.asarray(ref_idx, int); pos = np.asarray(pos, int)
        n = len(pos)
        bx, by = self._mon_shift(pos)
        self.cx[pos] = dx[idx] - bx + _trunc(self.rb, self.bba_sigma, n, self.cutoff)
        self.cy[pos] = dy[idx] - by + _trunc(self.rb, self.bba_sigma, n, self.cutoff)
        self.ox[pos] = 0.0; self.oy[pos] = 0.0                     # предполагаемый BBA задаёт нуль целиком
        self.ref = ref

    def _mon_shift(self, pos):
        """Сдвиг самих мониторов pos (строки rows — индексы элементов-мониторов; строка плоскости — 0)."""
        dx, dy = self.shifts
        rows = self.rows[np.asarray(pos, int)]
        ok = rows < len(dx)
        bx = np.where(ok, dx[np.minimum(rows, len(dx) - 1)], 0.0)
        by = np.where(ok, dy[np.minimum(rows, len(dy) - 1)], 0.0)
        return bx, by

    # ---------- корректоры ----------
    def clip(self, thx, thy):
        """Желаемые кики после предела источника: |u| = |θ/(1+ê)| ≤ u_max. Считает упоры."""
        lx = self.kmax[0] * (1.0 + self.ehx); ly = self.kmax[1] * (1.0 + self.ehy)
        cx, cy = np.clip(thx, -lx, lx), np.clip(thy, -ly, ly)
        self.n_clip += int(np.sum(cx != thx) + np.sum(cy != thy))
        return cx, cy

    def actual(self, thx, thy):
        """Фактические кики для желаемых θ: u = θ/(1+ê) (с пределом), θ_факт = (1+e)·u."""
        ux = np.clip(np.asarray(thx, float) / (1.0 + self.ehx), -self.kmax[0], self.kmax[0])
        uy = np.clip(np.asarray(thy, float) / (1.0 + self.ehy), -self.kmax[1], self.kmax[1])
        return (1.0 + self.ex) * ux, (1.0 + self.ey) * uy

    def set_kicks(self, ring, thx, thy):
        ax, ay = self.actual(thx, thy)
        ring.apply_perturb(kicks=list(zip(self.corr, ax.tolist())), vkicks=list(zip(self.corr, ay.tolist())))

    def saturated(self, thx, thy):
        """Доля корректоров (обе плоскости) на пределе источника при желаемых thx, thy."""
        ux = np.abs(np.asarray(thx) / (1.0 + self.ehx)); uy = np.abs(np.asarray(thy) / (1.0 + self.ehy))
        return float(np.mean(np.r_[ux >= self.kmax[0] * (1 - 1e-12), uy >= self.kmax[1] * (1 - 1e-12)]))

    # ---------- тюн ----------
    def tune(self, nu):
        nu = np.asarray(nu, float)
        return nu + self.rn.normal(0.0, self.tune_noise, nu.shape) if self.tune_noise else nu

    # ---------- ORM для LOCO ----------
    def orm_meas(self, o, cpos):
        """Измеренная ORM из истинной o (loco.orm на строках self.rows): сырые единицы BPM и уставок —
        G·O·E + шум σ_n/(√2·θ_p). cpos — позиции корректоров LOCO в self.corr."""
        cpos = np.asarray(cpos, int)
        ex, ey = self.ex[cpos], self.ey[cpos]
        s = self.noise / (np.sqrt(2.0) * self.orm_kick) if self.noise else 0.0
        out = {}
        for k, gb, ec in (("xx", self.gx, ex), ("xy", self.gy, ex), ("yx", self.gx, ey), ("yy", self.gy, ey)):
            a = (1.0 + gb)[:, None] * o[k] * (1.0 + ec)[None, :]
            if s:
                a = a + self.rn.normal(0.0, s, a.shape)
            out[k] = a
        return out

    def calibrate(self, gx, gy, ex, ey, cpos):
        """Принять оценки калибровки LOCO: ĝ BPM (все), ê корректоров cpos (остальные — без изменений)."""
        self.ghx, self.ghy = np.asarray(gx, float).copy(), np.asarray(gy, float).copy()
        cpos = np.asarray(cpos, int)
        self.ehx[cpos] = ex; self.ehy[cpos] = ey

    def calib_error(self, cpos=None):
        """СКО остаточной ошибки калибровки (ĝ − g, ê − e) — для отчёта."""
        cpos = np.arange(len(self.corr)) if cpos is None else np.asarray(cpos, int)
        rms = lambda a: float(np.sqrt(np.mean(np.square(a))))
        return dict(gx=rms(self.ghx - self.gx), gy=rms(self.ghy - self.gy),
                    ex=rms(self.ehx[cpos] - self.ex[cpos]), ey=rms(self.ehy[cpos] - self.ey[cpos]))


def from_machine(ring, ws, lattice, rows, corr, seed, **kw):
    """Diag машины с рабочей папкой ws (истинные сдвиги магнитов — для BBA)."""
    return Diag(ring, rows, corr, seed, shifts=errmod.element_shifts(lattice, ws), **kw)
