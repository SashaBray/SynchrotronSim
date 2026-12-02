# -*- coding: utf-8 -*-
"""Экспорт траекторий МАТРИЧНОЙ модели в формат стандартного визуализатора.

Пишет results/trajectories_exp{ID}.bin (на частицу: uint32 N + N×3×float64 глоб. X,Y,Z) — ровно то,
что читает visualize.load_trajectories. Глобальные координаты берутся из тех же рамок магнитов
(lattice_configs x,y,z,yaw), что рисует визуализатор ⇒ траектория ложится в кольцо. Заодно заводит
строку эксперимента (exp_id→lattice_id=107) в experiments.csv, если её нет.

Запуск:  py -3.14 matrix_traj_export.py [exp_id=40] [lattice=107]
Просмотр: py -3.14 visualize.py 40
"""
import os, sys, csv, struct, shutil, math
import numpy as np
import matrix_tracker as mt
import matrix_optimizer as mo
from _common import exe_name, no_window

RESULTS = os.path.join("workspace", "results")
EXE_MT = os.path.join("build", exe_name("MatrixTracker"))      # C++ киковое ядро (--full) для демо-траекторий
TB = mt.TB


def _g(m, s_long, x, y):
    """Локальная (продольная s_long вдоль оси + поперечные x,y) → глобальная точка (в рамке магнита)."""
    P = m.entry + s_long * m.axis + x * m.uhat + y * m.vhat
    return (float(P[0]), float(P[1]), float(P[2]))


def body_global(m, st):
    """Тело магнита: (st_после, [глоб. точки вдоль тела]). Может бросить ParticleLost.
    БОКСОВАЯ модель (прямая ось + изгиб как кик) — для ГЛОБАЛЬНОГО пути .bin. Локальные координаты из неё
    НЕ берём: у диполей её x = отклонение от прямой оси (растёт с изгибом), а не бетатрон от опорной орбиты —
    для локальных используется секторная m.body() (см. local_trajectories)."""
    x, px, y, py, t, d = st
    if not m.nonzero:
        pts = [_g(m, 0.0, x, y)]
        st = mt._drift(st, m.L)
        pts.append(_g(m, m.L, st[0], st[2]))
        return st, pts
    N = m.nsl
    dsg = m.L / N; dsf = m.Leff / N
    th, k1, k1v, k2, k3, kE = m.theta0, m.k1, m.k1v, m.k2, m.k3, m.kEdge
    xr = m.xref                                                 # прогиб опорной дуги (см. Magnet._ref_bow)
    s = 0.0; pts = [_g(m, s, x, y)]; st = (x, px, y, py, t, d)
    if m.kEdge1 or m.psi1:                                      # краевая линза на ВХОДЕ (гор.дефокус/верт.фокус)
        x, px, y, py, t, d = st
        u = x - m.xref_in if xr is not None else x
        st = (x, px + m.kEdge1 * u, y, py - mt._edge_kv(m.edge1, m.psi1, m.rinv, m.kEdge1, d) * y, t, d)
    for i in range(N):
        st = mt._drift(st, dsg / 2.0); s += dsg / 2.0
        x, px, y, py, t, d = st
        u = x - xr[i] if xr is not None else x                  # отклонение от опорной дуги (сектор), не от оси
        px += th / N - k1 * u * dsf - 0.5 * k2 * (u * u - y * y) * dsf - (k3 / 6.0) * (u ** 3 - 3 * u * y * y) * dsf
        py += k1v * y * dsf + k2 * u * y * dsf + (k3 / 6.0) * (3 * u * u * y - y ** 3) * dsf - (kE / N) * y
        st = mt._drift((x, px, y, py, t, d), dsg / 2.0); s += dsg / 2.0
        pts.append(_g(m, s, st[0], st[2]))
    if m.kEdge2 or m.psi2:                                      # краевая линза на ВЫХОДЕ
        x, px, y, py, t, d = st
        u = x - m.xref_out if xr is not None else x
        st = (x, px + m.kEdge2 * u, y, py - mt._edge_kv(m.edge2, m.psi2, m.rinv, m.kEdge2, d) * y, t, d)
    return st, pts


def drift_global(st, A, B):
    """Модиф. дрейф A→B: (st_в_рамке_B, [глоб. точка входа B]). Прямой отрезок от выхода A. Может бросить."""
    st2 = mt.modified_drift(st, A, B)
    Q = B.entry + st2[0] * B.uhat + st2[2] * B.vhat
    return st2, [(float(Q[0]), float(Q[1]), float(Q[2]))]


def track_global(mags, particle):
    """Одна частица через кольцо → ndarray (M,3) глоб. точек; обрывается при потере."""
    pts = []; st = tuple(particle)
    try:
        st, pp = body_global(mags[0], st); pts += pp
        for j in range(1, len(mags)):
            st, pp = drift_global(st, mags[j - 1], mags[j]); pts += pp
            st, pp = body_global(mags[j], st); pts += pp
    except mt.ParticleLost:
        pass
    return np.asarray(pts, dtype=np.float64)


def _perp_dist(p, a, b):
    """Перпендикулярное расстояние точки p от прямой a→b (3D, на чистых float — быстро)."""
    (px, py, pz), (ax, ay, az), (bx, by, bz) = p, a, b
    abx, aby, abz = bx - ax, by - ay, bz - az
    L2 = abx * abx + aby * aby + abz * abz
    apx, apy, apz = px - ax, py - ay, pz - az
    if L2 < 1e-24:
        return (apx * apx + apy * apy + apz * apz) ** 0.5
    cx = aby * apz - abz * apy; cy = abz * apx - abx * apz; cz = abx * apy - aby * apx
    return ((cx * cx + cy * cy + cz * cz) / L2) ** 0.5


class Thinner:
    """Потоковое прореживание полилинии по кривизне (Reumann–Witkam): точка сохраняется, только если
    её удаление сдвинуло бы линию > eps. Прямые участки (дрейфы) → 2 точки; изгибы/бетатрон — сохранены.
    eps в метрах; eps<=0 ⇒ прореживания нет (все точки). Держит в памяти только сохранённые точки.

    add(p, pay) — необязательный payload на точку (напр. локальная запись); result_local() вернёт payload'ы
    ВЫРОВНЕННО с result() (те же сохранённые точки). Решение о прореживании — по ГЛОБ. геометрии p."""
    def __init__(self, eps):
        self.eps = eps; self.out = []; self.pay = []; self.anchor = None; self.prev = None
        self.prev_pay = None; self._fin = False
    def add(self, p, pay=None):
        p = (float(p[0]), float(p[1]), float(p[2]))
        if self.eps <= 0:
            self.out.append(p); self.pay.append(pay); return
        if self.anchor is None:
            self.out.append(p); self.pay.append(pay); self.anchor = p; self.prev = p; self.prev_pay = pay; return
        if _perp_dist(self.prev, self.anchor, p) > self.eps:
            self.out.append(self.prev); self.pay.append(self.prev_pay); self.anchor = self.prev
        self.prev = p; self.prev_pay = pay
    def _finalize(self):
        if self._fin:
            return
        self._fin = True
        if self.eps > 0 and self.prev is not None and (not self.out or self.out[-1] != self.prev):
            self.out.append(self.prev); self.pay.append(self.prev_pay)
    def result(self):
        self._finalize()
        return np.asarray(self.out, dtype=np.float64)
    def result_local(self):
        """Payload'ы сохранённых точек (M, K) — или None, если payload не передавали."""
        self._finalize()
        return np.asarray(self.pay, dtype=np.float64) if (self.pay and self.pay[0] is not None) else None


def _cpp_full(exp):
    """C++ `MatrixTracker --full <exp> 1` → read_local_npz dict (parts с S,x,y,X,Y,Z,survived; кик-модель на
    C++, демо-сегмент: ведущий дрейф → элемент → завершающий дрейф). Единый источник для deviation_paths и
    experiment_closure — программа расчёта траекторий = киковое C++ ядро (по просьбе)."""
    import subprocess
    r = subprocess.run([EXE_MT, "--full", str(int(exp)), "1"], capture_output=True, text=True, **no_window())
    if r.returncode != 0:
        raise RuntimeError(f"MatrixTracker --full упал: {r.stderr[-400:]}")
    return read_local_npz(os.path.join(RESULTS, f"trajectories_local_exp{int(exp)}.npz"))


def _cpp_full_dev(exp):
    """Траектории (s,x,y,X,Y,Z) на частицу пучка конфига из C++ --full. Порядок частиц = particle_groups."""
    return [np.column_stack([p["S"], p["x"], p["y"], p["X"], p["Y"], p["Z"]]) for p in _cpp_full(exp)["parts"]]


def deviation_paths(lattice, group, radius=1e-3, source="physical", settings=None, use_config_beam=False,
                    exp_id=None):
    """Отклонение ПРОБНОГО пучка от ОПОРНОЙ орбиты — 3D-траектория (глоб.) + 2D-графики x(s), y(s).

    Пучок [опорная(0), +x, −x, +y, −y] инжектируется В ПЛОСКОСТИ ИНЖЕКЦИИ опыта (как реальный пучок,
    bi.inject), затем ДРЕЙФ до первого элемента («пустой пробег»), кольцо, у замкнутого — возврат к
    плоскости (замыкание). Опорная (0) = центроид группы ≈ проектная орбита ⇒ лежит на 0. На точку
    ndarray (M,6): (s, x, y, X, Y, Z) — локальные x,y (отклонение, 2D) + глобальные X,Y,Z (3D + связка).
    Трекинг m.body()+modified_drift (секторный при SS_SECTOR=1). Возврат (пути, метки, meta, mags_meta):
    meta=dict(name/idx/sp) точек, mags_meta=dict(center/name/idx/sp) магнитов. СП по длинным прямым (>2м).

    Опорная = центроид пучка на плоскости (для наших опытов ≈ проектная орбита ⇒ график опорной плоский);
    смещённые ±x/±y осциллируют бетатронно от плоскости инжекции."""
    import beam_injection as bi
    plane, ordered, _st, info = bi.inject(lattice, group, source=source, settings=settings, exp_id=exp_id)
    finish = info["finish"]; closed = bool(info["closed"])
    r = float(radius)
    if use_config_beam:                                              # РЕАЛЬНЫЙ пучок опыта (напр. 13 частиц демо)
        beam = [tuple(float(v) for v in s) for s in _st]
        labels = ["центр"] + [str(k) for k in range(1, len(beam))]
    else:                                                            # ПРОБНЫЙ пучок отклонения (эталон + ±x/±y)
        beam = [(0, 0, 0, 0, 0, 0), (r, 0, 0, 0, 0, 0), (-r, 0, 0, 0, 0, 0),
                (0, 0, r, 0, 0, 0), (0, 0, -r, 0, 0, 0)]
        labels = ["опорная", "+x", "−x", "+y", "−y"]

    def gp(fr, x, y):                                                 # локальные (x,y) в рамке fr → глоб. XYZ
        p = fr[0] + x * fr[2] + y * fr[3]
        return float(p[0]), float(p[1]), float(p[2])

    gap_in = float((ordered[0].fr_in[0] - plane.fr_out[0]) @ plane.fr_out[1])          # плоскость → 1-й элемент
    ord_gaps = [float((ordered[j].fr_in[0] - ordered[j - 1].fr_out[0]) @ ordered[j - 1].fr_out[1])
                for j in range(1, len(ordered))]
    gap_out = float((finish.fr_in[0] - ordered[-1].fr_out[0]) @ ordered[-1].fr_out[1])  # до финиш-плоскости опыта

    # МЕТАДАННЫЕ по точкам (общие): плоскость инжекции, затем на магнит (вход fr_in, выход fr_out), у
    # замкнутого — финиш=плоскость. СП по длинным прямым между ordered-элементами.
    frames = [plane.fr_out, ordered[0].fr_in, ordered[0].fr_out]
    name = ["плоскость инжекции", ordered[0].dev, ordered[0].dev]; idx = [0, 1, 1]; sp = [1, 1, 1]; cur = 1
    for j in range(1, len(ordered)):
        if ord_gaps[j - 1] > 2.0:
            cur += 1
        frames += [ordered[j].fr_in, ordered[j].fr_out]
        name += [ordered[j].dev, ordered[j].dev]; idx += [j + 1, j + 1]; sp += [cur, cur]
    frames.append(finish.fr_in)                                      # финиш-плоскость: у замкнутого — замыкание, у открытого — конец сегмента
    name.append("плоскость инжекции (замыкание)" if closed else "финиш-плоскость")
    idx.append(0 if closed else len(ordered) + 1); sp.append(cur)
    meta = dict(name=name, idx=idx, sp=sp)
    # МЕТАДАННЫЕ МАГНИТОВ (по ordered-порядку) — для ховера/маркеров магнитов в 3D.
    mc = [tuple(float(v) for v in ordered[0].center)]; mn = [ordered[0].dev]; mi = [1]; ms = [1]; c2 = 1
    for j in range(1, len(ordered)):
        if ord_gaps[j - 1] > 2.0:
            c2 += 1
        mc.append(tuple(float(v) for v in ordered[j].center)); mn.append(ordered[j].dev); mi.append(j + 1); ms.append(c2)
    mags_meta = dict(center=mc, name=mn, idx=mi, sp=ms)

    if use_config_beam:                                              # ДЕМО: трекинг кик-модели на C++ (--full), а не Python
        return _cpp_full_dev(lattice), labels, meta, mags_meta      # геометрия/мета — Python; траектории — C++ киковое ядро

    out = []
    for st0 in beam:                                                  # на точку: (s, x, y, X, Y, Z) — локал.+глоб.
        st = tuple(map(float, st0)); s = 0.0
        g = gp(frames[0], st[0], st[2]); dev = [(0.0, st[0], st[2], *g)]
        try:
            st = mt.modified_drift(st, plane, ordered[0]); s += gap_in       # ВЕДУЩИЙ дрейф (пустой пробег)
            g = gp(frames[1], st[0], st[2]); dev.append((s, st[0], st[2], *g))
            st = ordered[0].body(st); s += ordered[0].L
            g = gp(frames[2], st[0], st[2]); dev.append((s, st[0], st[2], *g))
            for j in range(1, len(ordered)):
                st = mt.modified_drift(st, ordered[j - 1], ordered[j]); s += ord_gaps[j - 1]
                g = gp(frames[1 + 2 * j], st[0], st[2]); dev.append((s, st[0], st[2], *g))
                st = ordered[j].body(st); s += ordered[j].L
                g = gp(frames[2 + 2 * j], st[0], st[2]); dev.append((s, st[0], st[2], *g))
            st = mt.modified_drift(st, ordered[-1], finish); s += gap_out    # ЗАВЕРШАЮЩИЙ дрейф (открытый: до финиш-плоскости; кольцо: замыкание)
            g = gp(frames[-1], st[0], st[2]); dev.append((s, st[0], st[2], *g))
        except mt.ParticleLost:
            pass
        out.append(np.asarray(dev, float))
    return out, labels, meta, mags_meta


def experiment_closure(lattice, group, source="physical", settings=None, use_config_beam=False, exp_id=None):
    """Сводка замыкания опыта для подписи визуализации: инжектированный пучок, 1 оборот, СЕКТОРНЫМ телом.
    Возврат dict(closed, turns, n, survived, residual_mm). Для ДЕМО (use_config_beam) выживание берётся из
    C++ --full (кик-модель C++, открытый сегмент — residual нет); иначе Python (m.body()+modified_drift).
    residual_mm — |финиш − старт| в локальных координатах: у кольца — невязка замыкания, у разомкнутой линии —
    скачок на портале (финиш → старт)."""
    if use_config_beam:                                                # ДЕМО: счётчик выживания из C++ --full
        parts = _cpp_full(lattice)["parts"]
        return dict(closed=False, turns=1, n=len(parts),
                    survived=sum(1 for p in parts if p.get("survived")), residual_mm=None)
    import beam_injection as bi
    plane, ordered, states, info = bi.inject(lattice, group, source=source, settings=settings, exp_id=exp_id)
    finish = info["finish"]; closed = info["closed"]
    res = []; surv = 0
    for st0 in states:
        st = tuple(st0); x0, y0 = st[0], st[2]
        try:
            st = mt.modified_drift(st, plane, ordered[0]); st = ordered[0].body(st)
            for j in range(1, len(ordered)):
                st = mt.modified_drift(st, ordered[j - 1], ordered[j]); st = ordered[j].body(st)
            st = mt.modified_drift(st, ordered[-1], finish)
            surv += 1
            res.append(((st[0] - x0) ** 2 + (st[2] - y0) ** 2) ** 0.5)
        except mt.ParticleLost:
            pass
    return dict(closed=closed, turns=1, n=len(states), survived=surv,
                residual_mm=(max(res) * 1e3 if res else None))


def _radiation_meta(rf=None):
    """Сводка учёта синхротронного излучения для .npz/анализатора: включён ли SR/ISR (env),
    режим ВЧ (параметр rf), проектная энергия для SR (МэВ). Пишется в результат трекинга."""
    return dict(sr=int(os.environ.get("SS_SR", "") == "1"),
                isr=int(os.environ.get("SS_ISR", "") == "1"),
                rf=_rf_name(rf),
                design_mev=float(os.environ.get("SS_DESIGN_MEV", "") or 6000.0))


def _rf_name(rf):
    """Имя типа резонатора для .npz: none / ideal / sine (rf — None, строка или dict из mt.rf_spec)."""
    if isinstance(rf, dict):
        return str(rf.get("type", "sine"))
    return str(rf or "none")


C_LIGHT = 299792458.0
MC2_MEV = 0.51099895069


class SineRF:
    """Синусоидальный ВЧ (RFCA) — как ring_analysis.Ring.rf_kick и C++ mc::RfSpec. Резонаторы — плоскости на пути
    (beam_injection.CavityNode, s_c от старта, доля напряжения share) и/или в конце пролёта (end_share).
    t частицы внутри пролёта — «сырой» путь; часы ВЧ: на резонаторе запаздывание τ = t0 + Σ Δt_raw/β(δ) −
    (s_c/L)·C_RF, ΔE = V·share·sin(φ + 2πh·τ/C_RF); в конце пролёта t ← t0 + Σ Δt_raw/β(δ) − C_RF (отрезки между
    резонаторами, β по δ в конце отрезка). Без резонаторов внутри — дословно прежнее t ← t0 + путь/β(δ) − C_RF.
    C_RF = h·c/f_RF (freq_hz) или длина линии L. phase_deg=None ⇒ синхронная фаза φs = π − asin(U0/V);
    U0 — потеря энергии опорной частицы (нули) за пролёт без ВЧ. φ — фаза, которую видит опорная частица.
    Модуляция (mod=(фаза, амплитуда) — synchrotronsim.waveforms.Wave | None; rf_modulation.csv): на каждом проходе
    по абсолютному времени опыта T (часы KickClock) φ ← φ + w_φ(T/c)·π/180, V ← V·(1 + w_a(T/c)) — как C++ RfSpec."""

    def __init__(self, spec, line_len, one_turn_delta=None, end_share=1.0, mod=None, one_turn_time=None):
        self.V = float(spec["volt_mv"]); self.h = float(spec["harmonic"])
        from synchrotronsim import particles as _pt
        _p = _pt.get(spec.get("particle"))
        self.mass, self.qabs = _p.mass_mev, abs(_p.charge)      # частица опыта (электрон по умолчанию)
        self.L = float(line_len); self.end_share = end_share
        self._fired = False
        self.design = float(spec.get("design_mev") or 6000.0)
        f = float(spec.get("freq_hz") or 0.0)
        el = self.mass == MC2_MEV and self.qabs == 1.0          # f_RF по умолчанию = h·β0c/L (у электрона h·c/L)
        self.c_rf = self.h * C_LIGHT / f if f > 0 else (float(line_len) if el else float(line_len) / self.beta(0.0))
        # активный гармонический резонатор (двойная ВЧ, как C++ RfSpec.hn/hvolt/hphase): n = 0 — нет
        self.hn = float(spec.get("harm_n") or 0.0)
        self.hvolt = float(spec.get("harm_volt_mv") or 0.0)
        self.hphase = float(spec.get("harm_phase_deg") or 0.0) * math.pi / 180.0
        if spec.get("phase_deg") is None:                    # синхронная фаза по потере опорной частицы
            d1 = float(one_turn_delta())
            pc0 = self.design; pc1 = self.design * (1.0 + d1)
            m = self.mass
            self.U0 = math.sqrt(pc0 * pc0 + m * m) - math.sqrt(pc1 * pc1 + m * m)
            if self.qabs != 1.0:
                self.U0 /= self.qabs
            need = self.U0 - (self.hvolt * math.sin(self.hphase) if self.hn > 0 else 0.0)
            if not (abs(need) < self.V):
                raise SystemExit(f"ВЧ sine: напряжения {self.V} МВ не хватает на потерю {self.U0:.4g} МэВ/оборот")
            below = False                                     # знак η по времени пролёта ±δ (= C++ RfSpec::prepare)
            if one_turn_time is not None:
                dd = 1e-7
                below = one_turn_time(dd) / self.beta(dd) < one_turn_time(-dd) / self.beta(-dd)
            self.below_transition = below
            self.phase = math.asin(need / self.V) if below else math.pi - math.asin(need / self.V)
        else:
            self.U0 = None
            self.phase = float(spec["phase_deg"]) * math.pi / 180.0
        mp, ma = mod or (None, None)
        self.mod_phase = mp if (mp is not None and not mp.empty()) else None
        self.mod_amp = ma if (ma is not None and not ma.empty()) else None
        self.mod_on = self.mod_phase is not None or self.mod_amp is not None

    def beta(self, d):
        pc = self.design * (1.0 + d)
        return pc / math.sqrt(pc * pc + self.mass * self.mass)

    def _kick(self, d, tau, share, T=0.0):
        if self.mod_on:                                      # модуляция по абсолютному времени (= C++ RfSpec::kick)
            ts = T / C_LIGHT
            ph = self.phase + (0.0 if self.mod_phase is None else self.mod_phase(ts) * math.pi / 180.0)
            V = self.V if self.mod_amp is None else self.V * (1.0 + self.mod_amp(ts))
            dE = (V * share) * math.sin(ph + 2.0 * math.pi * self.h * tau / self.c_rf)
        else:
            dE = (self.V * share) * math.sin(self.phase + 2.0 * math.pi * self.h * tau / self.c_rf)
        if self.hn > 0 and self.hvolt != 0.0:
            dE += (self.hvolt * share) * math.sin(self.hphase + 2.0 * math.pi * self.hn * self.h * tau / self.c_rf)
        pc = self.design * (1.0 + d)
        if self.qabs != 1.0:
            dE *= self.qabs
        E = math.sqrt(pc * pc + self.mass * self.mass) + dE
        return math.sqrt(E * E - self.mass * self.mass) / self.design - 1.0

    def start(self, t0):
        """Начало пролёта: часы отрезков (нужно, если на пути есть резонаторы)."""
        self._t0 = t0; self._raw = t0; self._acc = 0.0; self._fired = False

    def at_cavity(self, node, st, T=0.0):
        """Резонатор на пути: отрезок до него → запаздывание τ, кик δ. t остаётся «сырым» путём. T — абсолютное
        время прохода (нужно лишь при модуляции)."""
        x, px, y, py, t, d = st
        self._acc = self._acc + (t - self._raw) / self.beta(d); self._raw = t; self._fired = True
        tau = self._t0 + self._acc - (node.s_c / self.L) * self.c_rf
        return (x, px, y, py, t, self._kick(d, tau, node.share, T))

    def apply(self, st, t0, T=0.0):
        """Конец пролёта: время → запаздывание от часов ВЧ, затем кик резонатора в плоскости финиша (если есть)."""
        x, px, y, py, t, d = st
        if self._fired:
            t = t0 + (self._acc + (t - self._raw) / self.beta(d)) - self.c_rf
        else:
            t = t0 + (t - t0) / self.beta(d) - self.c_rf
        if self.end_share:
            d = self._kick(d, t, self.end_share, T)
        return (x, px, y, py, t, d)


class KickClock:
    """Часы импульсных кикеров (beam_injection.KickerNode) — АБСОЛЮТНОЕ время опыта T (c·t, м) с момента, когда
    опорная частица пересекла старт на пролёте 0; начально T = ct частицы. Внутри пролёта T = T0 + Σ Δt_raw/β(δ)
    по отрезкам между узлами-событиями (кикеры и резонаторы; β по δ в конце отрезка, до кика резонатора), в конце
    пролёта — плюс остаток; портал мгновенный. β — по проектной энергии опыта (та же конвенция, что SineRF), поэтому
    с sine T = n·C_RF + t: кикер синхронен ВЧ. Отдельны от часов ВЧ — ВЧ не трогают. C++ — mc::KickClock."""

    def __init__(self, design_mev, particle=None):
        self.design = float(design_mev or 6000.0)
        self.T0 = 0.0; self.raw = 0.0; self.acc = 0.0
        from synchrotronsim import particles as _pt
        self.mass = _pt.get(particle).mass_mev

    def beta(self, d):
        pc = self.design * (1.0 + d)
        return pc / math.sqrt(pc * pc + self.mass * self.mass)

    def start(self, st, T0):
        self.T0 = T0; self.raw = st[4]; self.acc = 0.0

    def advance(self, st):
        """Узел-событие: отрезок до него → T в узле."""
        self.acc = self.acc + (st[4] - self.raw) / self.beta(st[5]); self.raw = st[4]
        return self.T0 + self.acc

    def end(self, st):
        """Конец пролёта (до ВЧ) → T в плоскости финиша = T старта следующего пролёта."""
        return self.T0 + (self.acc + (st[4] - self.raw) / self.beta(st[5]))


def _kick_setup(info):
    """(clock|None, kick_begin, kick_end, сводка) импульсных кикеров опыта из info beam_injection.inject(kick=True)."""
    on = list(info.get("kickers") or []); kb = list(info.get("kick_begin") or []); ke = list(info.get("kick_end") or [])
    if not (on or kb or ke):
        return None, [], [], []
    rad = mt.load_radiation(info.get("exp_id"))
    clock = KickClock(rad["design_mev"] if rad else 6000.0, (rad or {}).get("particle"))
    summary = [(k.kicker_id, k.s_k, k.theta_x, k.theta_y, k.delay) for k in kb + on + ke]
    return clock, kb, ke, summary


def _event(m, st, clock):
    """Узел пути после body: у импульсного кикера — удар по абсолютному времени (часы двигаются на всех узлах)."""
    if clock is not None and (getattr(m, "is_kicker", False) or getattr(m, "is_cavity", False)):
        T = clock.advance(st)
        if m.is_kicker:
            st = m.kick(st, T)
    return st


def local_trajectories(lattice, group, source="physical", settings=None, n_turns=1, target=30000,
                       states_override=None, exp_id=None):
    """ЛОКАЛЬНЫЕ координаты СЕКТОРНОЙ модели (m.body при SS_SECTOR=1; x = отклонение от ОПОРНОЙ ОРБИТЫ,
    бит-в-бит elegant) вдоль трека инжектированного пучка. На точку (границы элементов, вход/выход):
    S (опорная арк-длина, м), x, x'≡px, y, y'≡py, ct, δ + индекс элемента; плюс глоб. XYZ (сверка/3D).
    states_override — если задан список 6-состояний (x,x',y,y',ct,δ) у плоскости инжекции, трекаются ОНИ
    вместо пучка группы (для произвольной частицы / сканов апертуры).

    n_turns>1: ПОЛНАЯ траектория за все n_turns оборотов (S копится: оборот k на S=k·кольцо..(k+1)·кольцо);
    у разомкнутой линии оборот = пролёт старт → финиш, дальше ПОРТАЛ (состояние финиша — на старт);
    равномерное прореживание шагом до ≤target точек/частицу (сохраняет бетатрон и FFT, ограничивает вес).
    surv_turns — сколько оборотов частица прошла до потери (=n_turns у выжившей).

    NB: боксовый body_global тут НЕ годится — у диполей его x = отклонение от ПРЯМОЙ оси (растёт с изгибом,
    ~сотни мм), а не бетатрон от опорной орбиты. Поэтому трекаем через m.body()+modified_drift (сектор).
    Требует SS_SECTOR=1 (иначе m.body() = боксовая модель — предупреждение в вызывающем коде)."""
    import beam_injection as bi
    plane, ordered, states, info = bi.inject(lattice, group, source=source, settings=settings, exp_id=exp_id,
                                             kick=True)
    if states_override is not None:
        states = [tuple(map(float, s)) for s in states_override]   # произвольные частицы вместо пучка группы
    finish = info["finish"]; closed = bool(info["closed"])
    clock, kick_begin, kick_end, kick_summary = _kick_setup(info)   # импульсные кикеры опыта (нет — None)
    gap_in = float((ordered[0].fr_in[0] - plane.fr_out[0]) @ plane.fr_out[1])
    ord_gaps = [float((ordered[j].fr_in[0] - ordered[j - 1].fr_out[0]) @ ordered[j - 1].fr_out[1])
                for j in range(1, len(ordered))]
    gap_out = float((finish.fr_in[0] - ordered[-1].fr_out[0]) @ ordered[-1].fr_out[1])   # до финиш-плоскости
    entry_arc = [gap_in]                                          # опорная арк-длина входа каждого элемента
    for j in range(1, len(ordered)):
        entry_arc.append(entry_arc[-1] + ordered[j - 1].L + ord_gaps[j - 1])
    ring_len = entry_arc[-1] + ordered[-1].L + gap_out

    def gp(fr, x, y):                                            # локальные (x,y) в рамке fr → глоб. XYZ
        p = fr[0] + x * fr[2] + y * fr[3]
        return float(p[0]), float(p[1]), float(p[2])

    elem_names = ["плоскость инжекции"] + [m.dev for m in ordered] + ([] if closed else ["финиш-плоскость"])
    fin_idx = 0 if closed else len(ordered) + 1                  # кольцо: финиш = плоскость старта (элемент 0)
    n_turns = max(1, int(n_turns))
    locals_all = []; globals_all = []; surv_turns = []
    for st0 in states:
        st = tuple(map(float, st0)); done = 0; T = st[4]          # T — абсолютное время опыта (часы кикеров)
        loc = [(0.0, st[0], st[1], st[2], st[3], st[4], st[5], 0)]; glo = [gp(plane.fr_out, st[0], st[2])]
        try:
            for turn in range(n_turns):
                base = turn * ring_len
                if clock is not None:                            # начало пролёта: кикеры в старте разомкнутой линии
                    clock.start(st, T)
                    for k in kick_begin:
                        st = k.kick(st, T)
                st = mt.modified_drift(st, plane, ordered[0])
                loc.append((base + entry_arc[0], st[0], st[1], st[2], st[3], st[4], st[5], 1)); glo.append(gp(ordered[0].fr_in, st[0], st[2]))
                st = _event(ordered[0], ordered[0].body(st), clock)
                loc.append((base + entry_arc[0] + ordered[0].L, st[0], st[1], st[2], st[3], st[4], st[5], 1)); glo.append(gp(ordered[0].fr_out, st[0], st[2]))
                for j in range(1, len(ordered)):
                    st = mt.modified_drift(st, ordered[j - 1], ordered[j])
                    loc.append((base + entry_arc[j], st[0], st[1], st[2], st[3], st[4], st[5], j + 1)); glo.append(gp(ordered[j].fr_in, st[0], st[2]))
                    st = _event(ordered[j], ordered[j].body(st), clock)
                    loc.append((base + entry_arc[j] + ordered[j].L, st[0], st[1], st[2], st[3], st[4], st[5], j + 1)); glo.append(gp(ordered[j].fr_out, st[0], st[2]))
                st = mt.modified_drift(st, ordered[-1], finish)   # → финиш (кольцо: = старт; иначе портал на старт)
                if clock is not None:                            # конец пролёта: кикеры в плоскости финиша
                    T = clock.end(st)
                    for k in kick_end:
                        st = k.kick(st, T)
                loc.append((base + ring_len, st[0], st[1], st[2], st[3], st[4], st[5], fin_idx)); glo.append(gp(finish.fr_in, st[0], st[2]))
                done = turn + 1
        except mt.ParticleLost:
            pass
        L = np.asarray(loc, float); G = np.asarray(glo, float)
        if target and len(L) > target:                          # равномерное прореживание (сохраняет форму и FFT)
            step = int(np.ceil(len(L) / target)); L = L[::step]; G = G[::step]
        locals_all.append(L); globals_all.append(G); surv_turns.append(done)
    return dict(mode="full", locals=locals_all, globals=globals_all, surv_turns=surv_turns, n_turns=n_turns,
                elem_names=elem_names, closed=closed, ring_len=ring_len, lattice=lattice, group=group,
                kickers=kick_summary, **_radiation_meta())


def long_trajectories(lattice, group, source="physical", settings=None, n_turns=1000, states_override=None, rf=None,
                      exp_id=None):
    """ДЛИННЫЙ трек (много оборотов, 10к+): вместо полной траектории пишет состояние (x,x',y,y') у ПЛОСКОСТИ
    ИНЖЕКЦИИ РАЗ ЗА ОБОРОТ (turn-by-turn, ≤n_turns+1 точек/частицу) — для анализа огибающей/фазового портрета/
    затухания. surv_turns — сколько оборотов частица прошла (=n_turns у выжившей). Сектор m.body (SS_SECTOR=1).

    rf: ВЧ-резонатор (компенсация потерь SS_SR). None — выключен (δ дрейфует вниз от излучения). 'ideal' или
    dict(type='ideal', delta) из mt.rf_spec — ИДЕАЛЬНЫЙ ВЧ: после резонатора у частицы ЗАДАННАЯ энергия
    (δ = delta; 'ideal' — проектная, δ = 0), какой бы она ни прилетела — без синхротронных колебаний. Именно ВЧ переводит падение канонического импульса в диполях
    (радиация) в затухание поперечного УГЛА — см. matrix_tracker._body_sector_symplectic.
    dict(type='sine', …) из mt.rf_spec — РЕАЛЬНЫЙ синусоидальный резонатор (SineRF): синхротронные колебания,
    равновесная энергия от частоты ВЧ; t частицы — запаздывание от часов ВЧ (м), как в ring_analysis.Ring.

    Резонаторы — плоскости установки на пути (rf_cavities.csv, beam_injection.CavityNode); у решётки без них —
    один резонатор в конце пролёта (как всегда). ideal на резонаторе: δ ← заданное δ (mt.ideal_delta).
    Разомкнутая линия: оборот = пролёт старт → финиш, дальше ПОРТАЛ (состояние финиша — на старт).
    Импульсные кикеры опыта (kicker_timing.csv, beam_injection.KickerNode) бьют по абсолютному времени KickClock;
    в результате — kickers [(id, s_k, θx, θy, delay)]."""
    import beam_injection as bi
    d_ideal = mt.ideal_delta(rf)                               # δ после идеального резонатора (None — не ideal)
    is_sine = isinstance(rf, dict) and rf.get("type", "sine") == "sine"
    use_rf = d_ideal is not None or is_sine
    plane, ordered, states, info = bi.inject(lattice, group, source=source, settings=settings, exp_id=exp_id,
                                             rf=use_rf, kick=True)
    if states_override is not None:
        states = [tuple(map(float, s)) for s in states_override]
    finish = info["finish"]; closed = bool(info["closed"])
    ring_len = info["line_len"]                                # опорная длина пролёта (= C++ inj.ring_len)
    end_share = info.get("end_share")
    has_cav = bool(info.get("cavities"))
    n_turns = max(1, int(n_turns))
    clock, kick_begin, kick_end, kick_summary = _kick_setup(info)   # импульсные кикеры опыта (нет — None)
    from synchrotronsim.waveforms import load_rf_mod
    mod = load_rf_mod(info.get("exp_id"), mt.TB) if info.get("exp_id") is not None else (None, None)
    mod_on = any(w is not None and not w.empty() for w in mod)
    if mod_on and not is_sine:
        raise SystemExit("rf_modulation: модуляция задана, но ВЧ опыта не sine")
    if mod_on and clock is None:                               # часы опыта нужны и модуляции ВЧ (= C++)
        rad = mt.load_radiation(info.get("exp_id"))
        clock = KickClock(rad["design_mev"] if rad else 6000.0, (rad or {}).get("particle"))

    rad_p = mt.load_radiation(info.get("exp_id")) if info.get("exp_id") is not None else None

    def one_turn(st, hook=None, clock=None):                   # старт → путь → финиш (hook — кик резонатора,
        prev = plane                                           # clock — часы импульсных кикеров)
        for m in ordered:
            st = mt.modified_drift(st, prev, m); st = m.body(st)
            T = 0.0
            if clock is not None and (getattr(m, "is_kicker", False) or getattr(m, "is_cavity", False)):
                T = clock.advance(st)                          # = _event: часы — до кика резонатора
                if m.is_kicker:
                    st = m.kick(st, T)
            if hook is not None and getattr(m, "is_cavity", False):
                st = hook(m, st, T)
            prev = m
        return mt.modified_drift(st, prev, finish)

    sine = None
    if is_sine:
        rf = dict(rf, particle=(rad_p or {}).get("particle"))
        sine = SineRF(rf, ring_len, one_turn_delta=lambda: one_turn((0.0, 0.0, 0.0, 0.0, 0.0, 0.0))[5],
                      end_share=end_share, mod=mod,
                      one_turn_time=lambda d: one_turn((0.0, 0.0, 0.0, 0.0, 0.0, d))[4])
    tt_all = []; surv_turns = []; finals = []
    for st0 in states:
        st = tuple(map(float, st0)); done = 0; T = st[4]          # T — абсолютное время опыта (часы кикеров)
        tt = [(st[0], st[1], st[2], st[3])]                     # состояние у плоскости на старте
        if d_ideal is not None:
            hook = (lambda m, s, T: (s[0], s[1], s[2], s[3], s[4], d_ideal)) if has_cav else None
        else:
            hook = sine.at_cavity if (sine is not None and has_cav) else None
        try:
            for _turn in range(n_turns):                       # оборот: старт → путь → финиш (кольцо: = старт)
                t0 = st[4]                                     # t в начале оборота (часы ВЧ)
                if sine is not None:
                    sine.start(t0)
                if clock is not None:                          # начало пролёта: кикеры в старте разомкнутой линии
                    clock.start(st, T)
                    for k in kick_begin:
                        st = k.kick(st, T)
                st = one_turn(st, hook, clock)
                if clock is not None:                          # конец пролёта (до ВЧ): кикеры в плоскости финиша
                    T = clock.end(st)
                    for k in kick_end:
                        st = k.kick(st, T)
                if d_ideal is not None:                        # ВЧ в конце пролёта: заданная энергия
                    if end_share:
                        st = (st[0], st[1], st[2], st[3], st[4], d_ideal)
                elif sine is not None:                         # реальный резонатор: часы ВЧ + синус-кик
                    st = sine.apply(st, t0, T)
                tt.append((st[0], st[1], st[2], st[3])); done += 1
        except mt.ParticleLost:
            pass
        tt_all.append(np.asarray(tt, float)); surv_turns.append(done); finals.append(tuple(st))
    return dict(mode="long", turnbyturn=tt_all, surv_turns=surv_turns, n_turns=n_turns, finals=finals,
                rf_u0_mev=(sine.U0 if sine is not None else None),
                rf_phase_rad=(sine.phase if sine is not None else None),
                elem_names=["плоскость инжекции"] + [m.dev for m in ordered], closed=closed,
                cavities=[(c.cavity_id, c.s_c, c.share) for c in info.get("cavities", [])], end_share=end_share,
                kickers=kick_summary, ring_len=ring_len, lattice=lattice, group=group, **_radiation_meta(rf))


def write_bin(particles_pts, path):
    with open(path, "wb") as f:
        for pts in particles_pts:
            f.write(struct.pack("I", len(pts)))
            np.asarray(pts, np.float64).tofile(f)


# --- ЛОКАЛЬНЫЕ координаты матричного ядра (.npz) — для анализатора траекторий ---------------------
# На точку: S (опорная арк-длина, м) · x · x'≡px · y · y'≡py · ct · δ · elem (индекс элемента).
# x',y' — КАНОНИЧЕСКИЕ импульсы матмодели (≈ угол наклона; отличие ~x'^3/2). elem: 0=плоскость инжекции,
# j+1=ordered[j]. Хранится concat по частицам + counts (длины) ⇒ без ragged-массивов и без pickle.
LOCAL_COLS = ("S", "x", "xp", "y", "yp", "ct", "delta", "elem")


def write_local_npz(path, r):
    """r — dict из local_trajectories (mode='full': полная траектория locals/globals) или long_trajectories
    (mode='long': turn-by-turn (x,x',y,y') у плоскости на оборот). Concat по частицам + counts, без ragged/pickle."""
    mode = r.get("mode", "full")
    meta = dict(mode=str(mode), elem_names=np.asarray(r["elem_names"]),
                surv_turns=np.asarray(r["surv_turns"], np.int64), n_turns=int(r["n_turns"]),
                closed=bool(r["closed"]), ring_len=float(r["ring_len"]),
                lattice=int(r["lattice"]), group=int(r["group"]),
                sr=int(r.get("sr", 0)), isr=int(r.get("isr", 0)),           # учёт синхротронного излучения
                rf=str(r.get("rf", "none")), design_mev=float(r.get("design_mev", 6000.0)))
    if mode == "long":
        tt = r["turnbyturn"]; tt_counts = np.array([len(a) for a in tt], np.int64)
        T = np.concatenate(tt, axis=0) if tt else np.zeros((0, 4))
        np.savez(path, tt_counts=tt_counts, tt_x=T[:, 0], tt_xp=T[:, 1], tt_y=T[:, 2], tt_yp=T[:, 3], **meta)
    else:
        loc, glo = r["locals"], r["globals"]
        counts = np.array([len(a) for a in loc], np.int64)
        L = np.concatenate(loc, axis=0) if loc else np.zeros((0, 8))
        G = np.concatenate(glo, axis=0) if glo else np.zeros((0, 3))
        np.savez(path, counts=counts,
                 S=L[:, 0], x=L[:, 1], xp=L[:, 2], y=L[:, 3], yp=L[:, 4], ct=L[:, 5], delta=L[:, 6],
                 elem=L[:, 7].astype(np.int64), X=G[:, 0], Y=G[:, 1], Z=G[:, 2], **meta)


def read_local_npz(path):
    """Загрузка .npz → dict(mode, parts=[...], elem_names, n_turns, ring_len, closed, lattice, group).
    mode='full': parts с S,x,xp,y,yp,ct,delta,elem,X,Y,Z; mode='long': parts с tt_x,tt_xp,tt_y,tt_yp."""
    d = np.load(path, allow_pickle=False)
    mode = str(d["mode"]) if "mode" in d else "full"
    n_turns = int(d["n_turns"]); surv = d["surv_turns"]
    elem_names = [str(s) for s in d["elem_names"]] if "elem_names" in d else []   # C++ npz его не пишет (long не юзает)
    out = dict(mode=mode, elem_names=elem_names, closed=bool(d["closed"]),
               ring_len=float(d["ring_len"]), n_turns=n_turns, lattice=int(d["lattice"]), group=int(d["group"]),
               sr=int(d["sr"]) if "sr" in d else 0, isr=int(d["isr"]) if "isr" in d else 0,
               rf=str(d["rf"]) if "rf" in d else "none",
               design_mev=float(d["design_mev"]) if "design_mev" in d else None)
    if mode == "long":
        tt_counts = d["tt_counts"]; toff = np.concatenate([[0], np.cumsum(tt_counts)]).astype(int)
        parts = []
        for i in range(len(tt_counts)):
            a, b = toff[i], toff[i + 1]
            parts.append(dict(tt_x=d["tt_x"][a:b], tt_xp=d["tt_xp"][a:b], tt_y=d["tt_y"][a:b], tt_yp=d["tt_yp"][a:b],
                              surv_turns=int(surv[i]), survived=bool(surv[i] >= n_turns)))
    else:
        counts = d["counts"]; off = np.concatenate([[0], np.cumsum(counts)]).astype(int)
        cols = ("S", "x", "xp", "y", "yp", "ct", "delta", "elem", "X", "Y", "Z")
        parts = []
        for i in range(len(counts)):
            a, b = off[i], off[i + 1]; p = {c: d[c][a:b] for c in cols}
            p["surv_turns"] = int(surv[i]); p["survived"] = bool(surv[i] >= n_turns)
            parts.append(p)
    out["parts"] = parts
    return out


def ensure_experiment(exp_id, lattice):
    """Гарантировать строку exp_id→lattice в experiments.csv (шаблон — существующий exp на этой решётке)."""
    path = os.path.join(TB, "experiments.csv")
    rows = list(csv.DictReader(open(path, encoding="utf-8"), delimiter=";"))
    fields = list(rows[0].keys())
    if any(r["exp_id"] == str(exp_id) for r in rows):
        # обновим lattice на всякий
        for r in rows:
            if r["exp_id"] == str(exp_id):
                r["lattice_id"] = str(lattice)
    else:
        tmpl = next((r for r in rows if r["lattice_id"] == str(lattice)), rows[0]).copy()
        tmpl["exp_id"] = str(exp_id); tmpl["lattice_id"] = str(lattice)
        rows.append(tmpl)
        shutil.copy(path, os.path.join(TB, "backups", "experiments_pre_matrixtraj.csv")) \
            if os.path.isdir(os.path.join(TB, "backups")) else None
    rows.sort(key=lambda r: int(r["exp_id"]))
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter=";"); w.writeheader(); w.writerows(rows)


def main(exp_id=40, lattice=107, radius=2e-3):
    os.makedirs(RESULTS, exist_ok=True)
    mags = mo.build_ring(lattice)                       # из НАСТРОЕННЫХ mat_* (source=physical)
    # пучок под метки визуализатора: [опорная, +x, -x, +y(верт), -y] (в пределах динам. апертуры)
    beam = [(0, 0, 0, 0, 0, 0), (radius, 0, 0, 0, 0, 0), (-radius, 0, 0, 0, 0, 0),
            (0, 0, radius, 0, 0, 0), (0, 0, -radius, 0, 0, 0)]
    trajs = [track_global(mags, p) for p in beam]
    path = os.path.join(RESULTS, f"trajectories_exp{exp_id}.bin")
    write_bin(trajs, path)
    ensure_experiment(exp_id, lattice)
    print(f"Матричная модель, кольцо {lattice} ({len(mags)} магнитов), пучок {len(beam)} частиц "
          f"(смещения ±{radius*1e3:.0f}мм):")
    for i, tr in enumerate(trajs):
        tag = ["опорная", "+x", "-x", "+y(верт)", "-y"][i]
        print(f"  P{i+1} {tag:9}: {len(tr):5} точек" + ("" if len(tr) > 5000 else "  (оборвана — потеря)"))
    print(f"Записано: {os.path.relpath(path)}")
    print(f"Строка эксперимента exp_id={exp_id}→lattice {lattice} в experiments.csv.")
    print(f"Просмотр:  py -3.14 visualize.py {exp_id}")


def main_injected(exp_id, lattice, group_id):
    """Экспорт траектории ИНЖЕКТИРОВАННОГО пучка (particle_groups) из его плоскости — полный оборот."""
    import beam_injection as bi
    os.makedirs(RESULTS, exist_ok=True)
    plane, ordered, states, info = bi.inject(lattice, group_id, exp_id=exp_id)
    finish = info["finish"]
    trajs = []
    for st in states:
        s = tuple(st); pts = [_g(plane, 0.0, st[0], st[2])]      # старт: точка на плоскости
        try:
            s, pp = drift_global(s, plane, ordered[0]); pts += pp
            s, pp = body_global(ordered[0], s); pts += pp
            for j in range(1, len(ordered)):
                s, pp = drift_global(s, ordered[j - 1], ordered[j]); pts += pp
                s, pp = body_global(ordered[j], s); pts += pp
            s, pp = drift_global(s, ordered[-1], finish); pts += pp   # → ФИНИШ-плоскость (замкнут: = старт)
        except mt.ParticleLost:
            pass
        trajs.append(np.asarray(pts, float))
    path = os.path.join(RESULTS, f"trajectories_exp{exp_id}.bin")
    write_bin(trajs, path); ensure_experiment(exp_id, lattice)
    print(f"Инжекция группы {group_id} в решётку {lattice}: плоскость между "
          f"'{info['after_elem']}'→'{info['before_elem']}', центр {info['center'].round(3)}")
    for i, tr in enumerate(trajs):
        full = len(tr) > 5000
        print(f"  частица {i}: {len(tr):6} точек" + ("" if full else "  (оборвана — потеря)"))
    print(f"Записано: {os.path.relpath(path)}.  Просмотр: py -3.14 visualize.py {exp_id}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "inject":
        # py -3.14 matrix_traj_export.py inject <exp_id> <lattice> <group_id>
        main_injected(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    else:
        eid = int(sys.argv[1]) if len(sys.argv) > 1 else 40
        lat = int(sys.argv[2]) if len(sys.argv) > 2 else 107
        main(eid, lat)
