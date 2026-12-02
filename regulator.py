# -*- coding: utf-8 -*-
"""ДИНАМИКА: оптимальный регулятор для НЕПРЕДСКАЗУЕМЫХ помех (стохастика + шум BPM).

Непредсказуемую помеху (дрейф/широкополосную) feed-forward не возьмёшь — только обратная связь, и
«совершенствовать» = настроить регулятор под баланс «помеха vs шум BPM». Исследование ЛИНЕЙНОЕ (орбита
µm-уровня линейна по кикам), поэтому строим ОДИН РАЗ матрицы отклика кик→орбита-в-мониторах и кик→источник
(для корректоров и для квадруполей-feed-down), и вся петля — матрично-векторная (микросекунды/такт).
Кэш откликов: workspace/results/regulator_resp_exp26.npz.

Горизонтальная плоскость (математика регулятора по плоскостям одинакова). Помеха: независимый случайный
дрейф позиций квадруполей (random walk) + широкополосная (white). Регуляторы: наивный pinv(rcond) против
помодового Тихонова (мягкий спад слабых мод, шумо-зависимая регуляризация λ). Метрика — СКО источника:
СКО во времени в КАЖДОМ источнике (центры ондуляторов), затем СКО по источникам (src_rms). Отклик
«кик → источник» — матрица [n_src × n_актуаторов] (hc/hq/hcy/hqy). До 2026-11-27 источник был знаковым
СРЕДНИМ по источникам (вектор hc): от независимых помех оно сокращается почти в ноль и занижает эффект петли.
Запуск: py -3.14 regulator.py   |   пересобрать отклик: py -3.14 regulator.py rebuild
"""
import os, sys
os.environ.setdefault("SS_SECTOR", "1")
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np
import facility_report as fr, orbit_correct as oc, orbit_infer as oi, ring_analysis as ra

CACHE = os.path.join("workspace", "results", "regulator_resp_exp26.npz")
EPS = 1e-6                                              # пробный кик, рад


def src_rms(src):
    """СКО источника по ряду src [T × n_src] (или [T]): СКО во времени в каждом источнике, затем СКО по источникам."""
    s = np.asarray(src, float)
    s = s[:, None] if s.ndim == 1 else s
    return float(np.sqrt(np.mean(np.var(s, axis=0))))


def src_bands(src, tau=30.0):
    """(итог, медленная, быстрая) СКО источника, мкм, по хвосту ряда [len/4:]: медленная — EMA с постоянной tau
    тактов, быстрая — остаток; в каждом источнике, затем СКО по источникам (src_rms)."""
    s = np.asarray(src, float)
    e = s[0].copy(); b = np.exp(-1.0 / tau); ema = np.empty_like(s)
    for k, v in enumerate(s):
        e = b * e + (1 - b) * v; ema[k] = e
    sl = slice(len(s) // 4, None)
    return src_rms(s[sl]) * 1e6, src_rms(ema[sl]) * 1e6, src_rms((s - ema)[sl]) * 1e6


VIB_BW_HZ = 2.0                                         # полуширина линии вибрации, Гц (предположение)


def vib_ar2(f_hz, dt, bw_hz=VIB_BW_HZ):
    """Узкополосная вибрация f_hz — резонатор AR(2): x_k = c1·x_{k−1} + c2·x_{k−2} + g·σ·ξ_k, c1 = 2r·cos(2πf·dt),
    c2 = −r², r = exp(−π·bw·dt); g — стационарное СКО x равно σ. Возврат (c1, c2, g). (AR(1) с ρ = cos(2πf·dt),
    как было до 2026-12-02, — это НЧ-шум с углом ~f²·π·dt, а не линия на f.)"""
    r = float(np.exp(-np.pi * bw_hz * dt))
    c1, c2 = 2.0 * r * float(np.cos(2 * np.pi * f_hz * dt)), -r * r
    var = (1 - c2) / ((1 + c2) * ((1 - c2) ** 2 - c1 ** 2))          # стац. дисперсия AR(2) при единичном ξ
    return c1, c2, float(1.0 / np.sqrt(var))


def _ring26():
    inf = dict(fr.info_of(26)); inf["_id"] = 26
    return fr._ring(inf, nsl=8)


def current_optics():
    """Подпись оптики машины, на которой строится отклик (orbit_correct.optics_signature) — для проверки кэша."""
    r = _ring26()
    try:
        return oc.optics_signature(r)
    finally:
        r.close()


def build_response():
    r = _ring26()
    sig = oc.optics_signature(r)
    corr =oc.cached_response_matrix(r, 26)["corr"]; mon = oi.monitor_rows(r)
    quads = oi.quad_indices(r, kinds=("quad",))
    K1L = np.array([float(r.mags[q].k1) * float(r.mags[q].Leff) for q in quads])
    SIDX, DVEC = oi.id_sources(r)   # источники — центры ондуляторов (DVEC — дрейф до pivot, ≤ ~1 см): положение орбиты в центре ИД

    def sx_of(o):
        return oi.source_xy(o, SIDX, DVEC)[0]                       # x в каждом источнике [n_src]

    def sy_of(o):
        return oi.source_xy(o, SIDX, DVEC)[1]                       # y в каждом источнике [n_src]

    r.apply_perturb()                                               # базовая (невозмущённая) орбита
    o0 = r.track_elements([ra.closed_orbit(r, dims=4)])[0]
    bmx = o0[mon, 0].copy(); bmy = o0[mon, 2].copy(); bsx = sx_of(o0); bsy = sy_of(o0)
    nsrc = len(SIDX)
    print(f"базовая орбита: |x| {np.linalg.norm(bmx):.2e}, |y| {np.linalg.norm(bmy):.2e} м — вычитаем", flush=True)

    def resp_of(indices):                                           # kick→X, vkick→Y с того же элемента
        Hx = np.zeros((len(mon), len(indices))); hx = np.zeros((nsrc, len(indices)))
        Hy = np.zeros((len(mon), len(indices))); hy = np.zeros((nsrc, len(indices)))
        for j, idx in enumerate(indices):
            r.apply_perturb(kicks=[(int(idx), EPS)])
            o = r.track_elements([ra.closed_orbit(r, dims=4)])[0]
            Hx[:, j] = (o[mon, 0] - bmx) / EPS; hx[:, j] = (sx_of(o) - bsx) / EPS
            r.apply_perturb(vkicks=[(int(idx), EPS)])
            o = r.track_elements([ra.closed_orbit(r, dims=4)])[0]
            Hy[:, j] = (o[mon, 2] - bmy) / EPS; hy[:, j] = (sy_of(o) - bsy) / EPS
            if j % 50 == 0:
                print(f"   отклик {j}/{len(indices)}", flush=True)
        return Hx, hx, Hy, hy

    print("строю отклик корректоров (X+Y) ...", flush=True); Hc, hc, Hcy, hcy = resp_of(corr)
    print("строю отклик квадруполей feed-down (X+Y) ...", flush=True); Hq, hq, Hqy, hqy = resp_of(list(quads))
    r.apply_perturb(); r.close()
    out = dict(Hc=Hc, hc=hc, Hq=Hq, hq=hq, Hcy=Hcy, hcy=hcy, Hqy=Hqy, hqy=hqy, K1L=K1L,
               mon=np.asarray(mon, int), rows=np.array(oi.ROWS_TAG),   # строки мониторов + метка соглашения
               src=np.asarray(SIDX, int), src_tag=np.array(oi.SOURCE_TAG),   # строки ИД-источников + метка отбора
               optics=np.array(sig))                                         # подпись оптики (силы, срезы)
    np.savez(CACHE, **out)
    print(f"сохранено: {CACHE} (обе плоскости)", flush=True)
    return out


if __name__ == "__main__":
    if (len(sys.argv) > 1 and sys.argv[1] == "rebuild") or not os.path.exists(CACHE):
        R = build_response()
    else:
        R = dict(np.load(CACHE))
        if str(R.get("rows", "")) != oi.ROWS_TAG:          # кэш на прежних строках мониторов (i+1) — пересобрать
            print("кэш отклика снят на прежних строках мониторов — пересобираю ...", flush=True); R = build_response()
        elif str(R.get("src_tag", "")) != oi.SOURCE_TAG:   # источник — прежние «промежутки > 5 м» (на реш.26 пусто → NaN)
            print("кэш отклика снят на прежнем отборе ИД-источников — пересобираю ...", flush=True); R = build_response()
        elif np.ndim(R.get("hc")) != 2:                     # источник — скалярное среднее (до 2026-11-27)
            print("кэш отклика: источник — среднее по ИД, нужен отклик по каждому — пересобираю ...", flush=True)
            R = build_response()
        elif str(R.get("optics", "")) != current_optics():  # другая оптика (проектные K, срезы) той же раскладки
            print("кэш отклика снят на другой оптике — пересобираю ...", flush=True)
            R = build_response()
    Hc, hc, Hq, hq, K1L = R["Hc"], R["hc"], R["Hq"], R["hq"], R["K1L"]
    nmon, ncorr = Hc.shape; nquad = Hq.shape[1]; nsrc = hc.shape[0]
    print(f"отклик: {nmon} мониторов, {ncorr} корректоров, {nquad} квадруполей, {nsrc} источников; "
          f"усиление орбиты в BPM на кик квадруполя ~×{np.linalg.norm(Hq)/np.linalg.norm(Hc)*np.median(np.abs(K1L)):.0f}", flush=True)
    if "report" in sys.argv:
        # #3: ОС в ДВУХ плоскостях + отчёт с переходными процессами (петля ВЫКЛ→ВКЛ→ступень).
        if "Hcy" not in R:
            print("в кэше нет вертикали — пересобираю обе плоскости ...", flush=True); R = build_response()
        Hcy, Hqy, hcy, hqy = R["Hcy"], R["Hqy"], R["hcy"], R["hqy"]
        import plotly.graph_objects as go
        from plotly.subplots import make_subplots
        Px = np.linalg.pinv(Hc, rcond=1e-2); Py = np.linalg.pinv(Hcy, rcond=1e-2)
        FREV = 2.99792458e8 / 1110.0; DT = 135 / FREV              # такт ≈ 0.5 мс (2 кГц)
        RS, SS = 0.99999, 0.5e-6; FV = 50.0; SF = 30e-9; VC1, VC2, VG = vib_ar2(FV, DT)   # вибрация — линия 50 Гц
        NOISE, GF, ALPHA, LD = 0.1e-6, 0.5, 0.1, 1
        T1, T2, T = 1000, 3000, 5000                               # ВЫКЛ / ВКЛ / +ступень
        rng = np.random.default_rng(7)
        STX = rng.normal(0, 0.3e-6, nquad); STY = rng.normal(0, 0.3e-6, nquad)  # ступень позиций квадруполей

        def sim():
            rng = np.random.default_rng(1)
            dsx = np.zeros(nquad); dvx = np.zeros(nquad); dsy = np.zeros(nquad); dvy = np.zeros(nquad)
            dvx1 = np.zeros(nquad); dvy1 = np.zeros(nquad)            # вибрация на прошлом такте (AR(2))
            thx = np.zeros(ncorr); thy = np.zeros(ncorr); tax = np.zeros(ncorr); tay = np.zeros(ncorr)
            bx = [np.zeros(ncorr) for _ in range(LD)]; by = [np.zeros(ncorr) for _ in range(LD)]
            sx = np.empty((T, nsrc)); sy = np.empty((T, nsrc))
            for k in range(T):
                dsx = RS * dsx + np.sqrt(1 - RS ** 2) * SS * rng.standard_normal(nquad)
                dvx, dvx1 = VC1 * dvx + VC2 * dvx1 + VG * SF * rng.standard_normal(nquad), dvx
                dsy = RS * dsy + np.sqrt(1 - RS ** 2) * SS * rng.standard_normal(nquad)
                dvy, dvy1 = VC1 * dvy + VC2 * dvy1 + VG * SF * rng.standard_normal(nquad), dvy
                qx = K1L * (dsx + dvx); qy = -K1L * (dsy + dvy)
                if k >= T2:
                    qx = qx + K1L * STX; qy = qy - K1L * STY        # ступень
                sx[k] = hc @ tax + hq @ qx; sy[k] = hcy @ tay + hqy @ qy
                mx = Hc @ tax + Hq @ qx + NOISE * rng.standard_normal(nmon)
                my = Hcy @ tay + Hqy @ qy + NOISE * rng.standard_normal(nmon)
                if k >= T1:
                    thx = thx - GF * (Px @ mx); thy = thy - GF * (Py @ my)
                udx = thx; udy = thy
                if LD:
                    bx.append(thx.copy()); udx = bx.pop(0); by.append(thy.copy()); udy = by.pop(0)
                tax = ALPHA * tax + (1 - ALPHA) * udx; tay = ALPHA * tay + (1 - ALPHA) * udy
            return sx * 1e6, sy * 1e6

        sx, sy = sim(); tms = np.arange(T) * DT * 1e3
        rms = lambda a, i, j: src_rms(a[i:j])                     # СКО во времени, СКО по источникам
        offx, onx = rms(sx, 0, T1), rms(sx, T2 - 500, T2); offy, ony = rms(sy, 0, T1), rms(sy, T2 - 500, T2)
        print(f"X: ВЫКЛ {offx:.3f} → ВКЛ {onx:.3f} мкм (×{offx/max(onx,1e-9):.1f});  "
              f"Y: ВЫКЛ {offy:.3f} → ВКЛ {ony:.3f} мкм (×{offy/max(ony,1e-9):.1f})", flush=True)
        fig = make_subplots(rows=2, cols=1, shared_xaxes=True,
            subplot_titles=(f"Источник X:  ВЫКЛ {offx:.3f} → ВКЛ {onx:.3f} мкм",
                            f"Источник Y:  ВЫКЛ {offy:.3f} → ВКЛ {ony:.3f} мкм"))
        inst = lambda a: np.sqrt(np.mean(a ** 2, axis=1))          # мгновенное СКО по источникам (кривая графика)
        sxi, syi = inst(sx), inst(sy)
        for row, s, col in ((1, sxi, "#2a78d6"), (2, syi, "#eb6834")):
            fig.add_trace(go.Scatter(x=tms, y=s, line=dict(color=col, width=1), name=("X" if row == 1 else "Y")), row=row, col=1)
            for xt, lab in ((tms[T1], "петля ВКЛ"), (tms[T2], "ступень")):
                fig.add_vline(x=xt, line=dict(color="#888", dash="dash", width=1), row=row, col=1)
                fig.add_annotation(x=xt, y=0, text=lab, showarrow=False, yshift=8, row=row, col=1, font=dict(size=11, color="#888"))
        fig.update_layout(title="Переходные процессы ОС орбиты (2 плоскости): ВЫКЛ → ВКЛ → ступень возмущения",
            height=640, showlegend=False, template="plotly_white", margin=dict(t=90))
        fig.update_xaxes(title_text="модельное время, мс", row=2, col=1)
        fig.update_yaxes(title_text="СКО по источникам, мкм")
        out = os.path.join("workspace", "results", "fb_transient_report.html")
        fig.write_html(out, include_plotlyjs=True)
        import csv as _csv
        with open(os.path.join("workspace", "results", "fb_transient.csv"), "w", newline="", encoding="utf-8") as fh:
            w = _csv.writer(fh, delimiter=";"); w.writerow(["t_ms", "src_x_rms_um", "src_y_rms_um"])
            for i in range(T):
                w.writerow([f"{tms[i]:.4f}", f"{sxi[i]:.4f}", f"{syi[i]:.4f}"])
        print(f"отчёт: {out}\n[готово report]", flush=True); sys.exit(0)

    # SVD отклика корректор→монитор (пространственные моды)
    U, S, Vt = np.linalg.svd(Hc, full_matrices=False)
    print(f"сингулярные числа Hc: макс {S[0]:.2e}, мин {S[-1]:.2e}, число обусл {S[0]/S[-1]:.1e}", flush=True)

    # помодовый регулятор в пространстве мод SVD (каналы развязаны): eps=Uᵀm/S, θ=V·PID(eps)
    amask = S >= 1e-2 * S[0]
    Uc = U[:, amask]; Sc = S[amask]; Vc = Vt[amask, :]; na = int(amask.sum())

    def run_pid(Kp, Ki, Kd, T=3000, rho=0.99, sigd=2e-8, sign=0.1e-6, seed=1,
                slew=np.inf, tau=0.0, Ld=0):
        """Помодовый PID на eps=Uᵀm/S, θ=V·PID. ПРИВОД (поле не мгновенно): команда → задержка Ld тактов
        → slew-лимит (|Δθ|≤slew за такт) → лаг 1-го порядка (пост. времени tau тактов). Пучок видит
        ФАКТИЧЕСКОЕ поле th_act. slew=inf, tau=0, Ld=0 — идеальный мгновенный привод."""
        rng = np.random.default_rng(seed)
        drift = np.zeros(nquad); a = np.sqrt(1 - rho ** 2)
        integ = np.zeros(na); eprev = np.zeros(na); src = np.empty((T, nsrc))
        th_slew = np.zeros(ncorr); th_act = np.zeros(ncorr)
        buf = [np.zeros(ncorr) for _ in range(Ld)]
        alpha = np.exp(-1.0 / tau) if tau > 0 else 0.0
        for k in range(T):
            drift = rho * drift + a * sigd * rng.standard_normal(nquad)
            kq = K1L * drift
            src[k] = hc @ th_act + hq @ kq                    # пучок видит ФАКТИЧЕСКОЕ поле привода
            m = Hc @ th_act + Hq @ kq + sign * rng.standard_normal(nmon)
            eps = (Uc.T @ m) / Sc
            integ += eps
            u = Vc.T @ (-(Kp * eps + Ki * integ + Kd * (eps - eprev)))   # команда PID (корректорное простр.)
            eprev = eps
            if Ld:
                buf.append(u); u = buf.pop(0)                 # задержка обработки
            th_slew = th_slew + np.clip(u - th_slew, -slew, slew)        # slew-лимит
            th_act = alpha * th_act + (1 - alpha) * th_slew   # лаг 1-го порядка (полоса БП/вихр.токи)
            if not np.all(np.isfinite(th_act)) or np.max(np.abs(th_act)) > 1e-2:
                return float("inf")
        return src_rms(src[T // 4:])

    KI = [0.2, 0.4, 0.6, 0.8, 1.0, 1.2]; KP = [0.0, 0.2, 0.4, 0.6, 0.8]; KD = [0.0, 0.1, 0.2, 0.4]

    def best(gen, **kw):
        b = (float("inf"), None)
        for g in gen:
            v = run_pid(*g, **kw)
            if v < b[0]:
                b = (v, g)
        return b

    def rpinv(m):
        return Vc.T @ ((Uc.T @ m) / Sc)                       # помодовая псевдообратная R⁺·m

    def plane(pl):
        """Модель плоскости pl ∈ {x, y}: отклики BPM/источника на корректоры (H, h) и квадруполи (Hq_, hq_), знак
        feed-down (сдвиг dx → θx=+K1L·dx, dy → θy=−K1L·dy) и помодовая псевдообратная rp (моды S ≥ 1e-2·S_max
        своей матрицы). Плоскости в модели развязаны (скью нет)."""
        if pl == "x":
            return dict(H=Hc, h=hc, Hq_=Hq, hq_=hq, fd=K1L, rp=rpinv)
        Hy_, hy_ = R["Hcy"], R["hcy"]
        Uy, Sy, Vty = np.linalg.svd(Hy_, full_matrices=False)
        my = Sy >= 1e-2 * Sy[0]
        Uyc, Syc, Vyc = Uy[:, my], Sy[my], Vty[my, :]
        return dict(H=Hy_, h=hy_, Hq_=R["Hqy"], hq_=R["hqy"], fd=-K1L, rp=lambda m: Vyc.T @ ((Uyc.T @ m) / Syc))

    if "golden" in sys.argv:
        # ПУНКТ 1: фидбэк на ИСТОЧНИК — добавляем рентгеновский BPM источника в цель регулятора,
        # чтобы пробить пол утечки RF-BPM→источник. Сравнение «только RF-BPM» vs «источник-таргет»,
        # развёртка по шуму X-ray BPM. Помеха — типовая (дрейф+вибрация), быстрый контур. Обе плоскости.
        # X-ray BPM — по одному на КАЖДЫЙ источник (n_src строк веса WSRC), шум у каждого свой.
        FREV = 2.99792458e8 / 1110.0; TACT_F = 135 / FREV
        SIG_S, RHO_S = 0.5e-6, 0.99999
        FVIB = 50.0; SIG_F = 30e-9; VC1, VC2, VG = vib_ar2(FVIB, TACT_F)   # вибрация — линия 50 Гц (AR(2))
        NOISE, GF, T, WSRC = 0.1e-6, 0.5, 40000, 200.0

        def setup(pl):
            P = plane(pl)
            P["Pbpm"] = np.linalg.pinv(P["H"], rcond=1e-2)
            P["Paug"] = np.linalg.pinv(np.vstack([P["H"], WSRC * P["h"]]), rcond=1e-2)   # RF-BPM + источники
            return P

        def run_g(P, targeted, sig_x, seed=1):
            H, h, Hq_, hq_, fd = P["H"], P["h"], P["Hq_"], P["hq_"], P["fd"]
            rng = np.random.default_rng(seed); ds = np.zeros(nquad); dv = np.zeros(nquad); dv1 = np.zeros(nquad)
            th = np.zeros(ncorr); src = np.empty((T, nsrc))
            for k in range(T):
                ds = RHO_S * ds + np.sqrt(1 - RHO_S ** 2) * SIG_S * rng.standard_normal(nquad)
                dv, dv1 = VC1 * dv + VC2 * dv1 + VG * SIG_F * rng.standard_normal(nquad), dv
                kq = fd * (ds + dv); st = h @ th + hq_ @ kq; src[k] = st
                m_bpm = H @ th + Hq_ @ kq + NOISE * rng.standard_normal(nmon)
                if targeted:
                    m_aug = np.concatenate([m_bpm, WSRC * (st + sig_x * rng.standard_normal(nsrc))])
                    th = th - GF * (P["Paug"] @ m_aug)
                else:
                    th = th - GF * (P["Pbpm"] @ m_bpm)
            return src_bands(src)                                   # (итог, дрейф, вибр), мкм

        PL = {pl: setup(pl) for pl in ("x", "y")}
        print(f"активных мод {na}/{len(S)} (x); пол утечки (только RF-BPM) = опорный", flush=True)
        bstr = lambda b: f"{b[0]:.3f} (дрейф {b[1]:.3f}, вибр {b[2]:.3f})"
        floors = {pl: run_g(PL[pl], False, 0.0) for pl in PL}
        print(f"\n  только RF-BPM (пол утечки), мкм: x {bstr(floors['x'])}; y {bstr(floors['y'])}", flush=True)
        print(f"\n  источник-таргет, развёртка по шуму X-ray BPM (СКО по {nsrc} источникам):")
        print(f"  {'шум X-ray BPM, мкм':>18} | {'x σ, мкм':>9} | {'y σ, мкм':>9}")
        zero = None
        for sx in [0.0, 0.02e-6, 0.05e-6, 0.1e-6, 0.2e-6]:
            bx, by = run_g(PL["x"], True, sx), run_g(PL["y"], True, sx)
            print(f"  {sx*1e6:18.2f} | {bx[0]:9.3f} | {by[0]:9.3f}", flush=True)
            zero = zero or (bx, by)                                 # строка «X-ray BPM без шума»
        print(f"\n  X-ray BPM без шума, мкм: x {bstr(zero[0])}; y {bstr(zero[1])}", flush=True)
        print("\n[готово golden]", flush=True); sys.exit(0)

    if "realistic" in sys.argv:
        # РЕАЛИЗМ: типовые значения 4-го поколения (6 ГэВ, класс СИЛА-26) — ПРЕДПОЛОЖЕНИЯ.
        # Дрейф (тепло) + вибрация (грунт/гирдеры ~50 Гц) + шум BPM; FOFB с лагом привода и ходом, SOFB offload.
        # Обе плоскости, у каждой своя цель (до 2026-11-27 считалась только x, а сравнивалась с целью y).
        FREV = 2.99792458e8 / 1110.0; TACT_F = 135 / FREV           # FOFB такт ≈ 0.5 мс (2 кГц)
        SIG_S, RHO_S = 0.5e-6, 0.99999                              # дрейф квадруполей ~0.5 мкм, минуты
        FVIB = 50.0; SIG_F = 30e-9; VC1, VC2, VG = vib_ar2(FVIB, TACT_F)  # вибрация ~30 нм, линия 50 Гц (AR(2))
        NOISE = 0.1e-6; MSOFB = 200; GF = 0.5; ALPHA = 0.1; LD = 1  # BPM шум; SOFB 10 Гц; лаг БП+вихр.токи
        TGT = {"x": 1.5e-6, "y": 0.1e-6}; T = 40000                 # цели ~10% σ: σ_x≈15 мкм, σ_y≈1 мкм (предполож.)
        print(f"активных мод {na}/{len(S)} (x); вибрация {FVIB:g} Гц ± {VIB_BW_HZ:g} Гц (AR(2)); "
              f"цели: x {TGT['x']*1e6:.2f}, y {TGT['y']*1e6:.2f} мкм", flush=True)

        GS = 0.5                                                    # усиление SOFB (медленный интеграл)

        def run_full(P, sofb, fofb, stroke=np.inf, seed=1):
            H, h, Hq_, hq_, fd, rp = P["H"], P["h"], P["Hq_"], P["hq_"], P["fd"], P["rp"]
            rng = np.random.default_rng(seed)
            ds = np.zeros(nquad); dv = np.zeros(nquad); dv1 = np.zeros(nquad)
            th_s = np.zeros(ncorr); thf = np.zeros(ncorr); thf_act = np.zeros(ncorr)
            qbuf = [np.zeros(ncorr) for _ in range(LD)]; acc = np.zeros(nmon); nacc = 0; sat = 0.0
            src = np.empty((T, nsrc))
            for k in range(T):
                ds = RHO_S * ds + np.sqrt(1 - RHO_S ** 2) * SIG_S * rng.standard_normal(nquad)
                dv, dv1 = VC1 * dv + VC2 * dv1 + VG * SIG_F * rng.standard_normal(nquad), dv
                kq = fd * (ds + dv); th = thf_act + th_s
                src[k] = h @ th + hq_ @ kq
                m = H @ th + Hq_ @ kq + NOISE * rng.standard_normal(nmon)
                if fofb:                                            # быстрый интеграл + лаг привода + ход
                    thf = thf - GF * rp(m)
                    if np.isfinite(stroke):                         # ход — на самом интеграторе (анти-windup, как offload):
                        cl = np.clip(thf, -stroke, stroke); sat += float(np.mean(cl != thf)); thf = cl   # иначе уставка
                    ud = thf                                        # копится за ходом и петля «залипает» в насыщении
                    if LD:
                        qbuf.append(thf.copy()); ud = qbuf.pop(0)
                    thf_act = ALPHA * thf_act + (1 - ALPHA) * ud
                if sofb:                                            # медленный интеграл по усреднённой орбите
                    acc += m; nacc += 1
                    if (k + 1) % MSOFB == 0:
                        th_s = th_s - GS * rp(acc / nacc); acc[:] = 0; nacc = 0
            return src, sat / max(T, 1)

        def demand_of(P):
            """Спрос хода быстрого корректора: медиана max|θ| FOFB-only (ход ∞) по второй половине опыта."""
            H, Hq_, fd, rp = P["H"], P["Hq_"], P["fd"], P["rp"]
            rng = np.random.default_rng(1); thf = np.zeros(ncorr); ds = np.zeros(nquad); dv = np.zeros(nquad)
            dv1 = np.zeros(nquad); dem = []
            for k in range(T):
                ds = RHO_S * ds + np.sqrt(1 - RHO_S ** 2) * SIG_S * rng.standard_normal(nquad)
                dv, dv1 = VC1 * dv + VC2 * dv1 + VG * SIG_F * rng.standard_normal(nquad), dv
                thf = thf - GF * rp(H @ thf + Hq_ @ (fd * (ds + dv)) + NOISE * rng.standard_normal(nmon))
                if k > T // 2:
                    dem.append(np.max(np.abs(thf)))
            return float(np.median(dem))

        PL = {pl: plane(pl) for pl in ("x", "y")}
        dem = {pl: demand_of(PL[pl]) for pl in PL}
        # ход — свойство железа (одни корректоры на обе плоскости): 35% от спроса по x, как раньше
        stroke = 0.35 * dem["x"]
        print(f"ход быстрого корректора: лимит {stroke:.2e} рад (35% спроса x); спрос x {dem['x']:.2e}, "
              f"y {dem['y']:.2e} рад", flush=True)
        for pl in ("x", "y"):
            tg = TGT[pl] * 1e6
            print(f"\n  плоскость {pl} (СКО по {nsrc} источникам, мкм)")
            print(f"{'режим':>22} | {'источник σ':>10} | {'дрейф':>6} | {'вибр':>6} | насыщ | цель {tg:g}")
            for name, so, fo in [("выкл", False, False), ("только SOFB", True, False),
                                 ("только FOFB", False, True), ("SOFB+FOFB", True, True)]:
                s, sat = run_full(PL[pl], so, fo, stroke=stroke if fo else np.inf)
                tot, dr, vb = src_bands(s)
                ok = "✓" if tot < tg else "✗"
                print(f"{name:>22} | {tot:10.3f} | {dr:6.3f} | {vb:6.3f} | {sat*100:4.1f}% | {ok}", flush=True)
        print("\n[готово realistic]", flush=True); sys.exit(0)

    if "twoloop" in sys.argv:
        # МЕХАНИКА #1: двухтемповые контуры на спектре дрейф+вибрация. Контур на темпе M тактов,
        # интегральный по средней за такт орбите. M=1 — FOFB (быстрый), M=100 — SOFB (медленный).
        RHO_S, SIG_S = 0.9999, 2e-8      # дрейф: корр. время ~10⁴ тактов
        RHO_F, SIG_F = 0.90, 1e-8        # вибрация: декоррелирует ~10 тактов
        NOISE = 0.1e-6; T = 20000

        def run_loop(M, g, seed=1):
            rng = np.random.default_rng(seed)
            th = np.zeros(ncorr); ds = np.zeros(nquad); df = np.zeros(nquad)
            acc = np.zeros(nmon); cnt = 0; src = np.empty((T, nsrc))
            for k in range(T):
                ds = RHO_S * ds + np.sqrt(1 - RHO_S ** 2) * SIG_S * rng.standard_normal(nquad)
                df = RHO_F * df + np.sqrt(1 - RHO_F ** 2) * SIG_F * rng.standard_normal(nquad)
                kq = K1L * (ds + df)
                src[k] = hc @ th + hq @ kq
                m = Hc @ th + Hq @ kq + NOISE * rng.standard_normal(nmon)
                acc += m; cnt += 1
                if (k + 1) % M == 0:
                    th = th - g * rpinv(acc / cnt); acc[:] = 0; cnt = 0
            return src

        bands = src_bands                                           # СКО по источникам

        print(f"активных мод SVD: {na}/{len(S)};  помеха: дрейф(ρ={RHO_S}) + вибрация(ρ={RHO_F})", flush=True)
        print(f"\n{'режим':>18} | {'итог σ':>7} | {'дрейф-полоса':>12} | {'вибр-полоса':>11}  (мкм)")
        for name, M, g in [("разомкнуто", 1, 0.0), ("только SOFB (M=100)", 100, 1.0),
                           ("только FOFB (M=1)", 1, 0.5)]:
            tot, slow, fast = bands(run_loop(M, g))
            print(f"{name:>18} | {tot:7.3f} | {slow:12.3f} | {fast:11.3f}", flush=True)
        print("\n[готово twoloop]", flush=True); sys.exit(0)

    if "offload" in sys.argv:
        # МЕХАНИКА #2: быстрые корректоры ограничены ПО ХОДУ. FOFB копит DC на дрейф → насыщается →
        # дрейф прорывается. SOFB (медл.) разгружает DC FOFB в сильные корректоры, держа его в диапазоне.
        RHO_S, SIG_S = 0.9999, 2e-8; RHO_F, SIG_F = 0.90, 1e-8
        NOISE = 0.1e-6; T = 20000; MS = 100; GF = 0.5

        def run_two(stroke=np.inf, offload=False, seed=1):
            rng = np.random.default_rng(seed)
            th_f = np.zeros(ncorr); th_s = np.zeros(ncorr); ds = np.zeros(nquad); df = np.zeros(nquad)
            src = np.empty((T, nsrc)); thf_sum = np.zeros(ncorr); sat = 0.0
            for k in range(T):
                ds = RHO_S * ds + np.sqrt(1 - RHO_S ** 2) * SIG_S * rng.standard_normal(nquad)
                df = RHO_F * df + np.sqrt(1 - RHO_F ** 2) * SIG_F * rng.standard_normal(nquad)
                kq = K1L * (ds + df); th = th_f + th_s
                src[k] = hc @ th + hq @ kq
                m = Hc @ th + Hq @ kq + NOISE * rng.standard_normal(nmon)
                th_f = th_f - GF * rpinv(m)                        # FOFB быстрый интеграл
                if np.isfinite(stroke):
                    cl = np.clip(th_f, -stroke, stroke); sat += float(np.mean(cl != th_f)); th_f = cl
                thf_sum += th_f
                if offload and (k + 1) % MS == 0:
                    mean_f = thf_sum / MS                         # DC-часть FOFB → в сильные корректоры (орбита-нейтрально)
                    th_s = th_s + mean_f; th_f = th_f - mean_f
                    thf_sum[:] = 0.0
            return src, sat / T

        bands = src_bands                                           # СКО по источникам

        su, _ = run_two(stroke=np.inf)                            # ход неограничен — замер спроса
        rms_f = 0.0
        # оценим потребный ход по RMS уставок FOFB в неограниченном прогоне
        rng = np.random.default_rng(1); th_f = np.zeros(ncorr); ds = np.zeros(nquad); df = np.zeros(nquad); acc = []
        for k in range(T):
            ds = RHO_S * ds + np.sqrt(1 - RHO_S ** 2) * SIG_S * rng.standard_normal(nquad)
            df = RHO_F * df + np.sqrt(1 - RHO_F ** 2) * SIG_F * rng.standard_normal(nquad)
            m = Hc @ th_f + Hq @ (K1L * (ds + df)) + NOISE * rng.standard_normal(nmon)
            th_f = th_f - GF * rpinv(m)
            if k > T // 2:
                acc.append(np.max(np.abs(th_f)))
        demand = float(np.median(acc)); stroke = 0.35 * demand
        print(f"активных мод SVD: {na}/{len(S)}; спрос хода FOFB (медиана max|θ|) {demand:.2e} рад; "
              f"лимит хода = {stroke:.2e} рад (35%)", flush=True)
        print(f"\n{'режим':>26} | {'итог':>6} | {'дрейф':>6} | {'вибр':>6} | насыщ.FOFB")
        for name, stk, off in [("FOFB, ход ∞", np.inf, False), ("FOFB, ход огранич.", stroke, False),
                               ("SOFB+FOFB (offload)", stroke, True)]:
            src, sat = run_two(stroke=stk, offload=off)
            tot, slow, fast = bands(src)
            print(f"{name:>26} | {tot:6.3f} | {slow:6.3f} | {fast:6.3f} | {sat*100:5.1f}%", flush=True)
        print("\n[готово offload]", flush=True); sys.exit(0)

    if "lqg" in sys.argv:
        # МЕХАНИКА #3 (капстоун): помодовый LQG (steady-state Калман + LQR) против I/PI. Модель на моду
        # (орбитные ед.): помеха d — AR(1,ρ); привод a_{k+1}=α·a+(1−α)·u_{k−L}; y=d+a; z=d+a+ν.
        from scipy.linalg import solve_discrete_are as dare
        RHO, SIG, NOISE, T = 0.99, 2e-8, 0.1e-6, 10000
        hcm = hc @ Vc.T                                             # [n_src × na]
        HqU = Hq.T @ Uc
        s2d_unit = ((K1L[:, None] * HqU) ** 2).sum(axis=0)        # дисперсия δ_i на единичную SIG

        def lqg_gains(alpha, L, Rctrl):
            n = 2 + L
            A = np.zeros((n, n)); A[0, 0] = RHO; A[1, 1] = alpha
            B = np.zeros((n, 1)); G = np.zeros((n, 1)); G[0, 0] = 1.0
            if L >= 1:
                A[1, n - 1] = 1 - alpha
                for j in range(1, L):
                    A[2 + j, 2 + j - 1] = 1.0
                B[2, 0] = 1.0
            else:
                B[1, 0] = 1 - alpha
            C = np.zeros((1, n)); C[0, 0] = 1.0; C[0, 1] = 1.0
            Sx = dare(A, B, C.T @ C, np.array([[Rctrl]]))
            Klqr = np.linalg.solve(np.array([[Rctrl]]) + B.T @ Sx @ B, B.T @ Sx @ A).ravel()
            Lf = np.zeros((na, n))
            for i in range(na):
                W = (1 - RHO ** 2) * (s2d_unit[i] * SIG ** 2)
                M = dare(A.T, C.T, G @ np.array([[W]]) @ G.T, np.array([[NOISE ** 2]]))
                Lf[i] = (M @ C.T / (C @ M @ C.T + NOISE ** 2)).ravel()           # фильтрационная форма
            return A, B.ravel(), Klqr, Lf

        def sim(mode, alpha=0.0, L=0, gi=1.0, kp=0.0, Rctrl=1e-6, seed=1):
            rng = np.random.default_rng(seed)
            drift = np.zeros(nquad); a = np.zeros(na); qbuf = [np.zeros(na) for _ in range(L)]
            integ = np.zeros(na); src = np.empty((T, nsrc))
            if mode == "LQG":
                A, Bf, Kl, Lf = lqg_gains(alpha, L, Rctrl); xhat = np.zeros((na, 2 + L))
            for k in range(T):
                drift = RHO * drift + np.sqrt(1 - RHO ** 2) * SIG * rng.standard_normal(nquad)
                delta = Uc.T @ (Hq @ (K1L * drift))
                src[k] = hcm @ (a / Sc) + hq @ (K1L * drift)
                z = a + delta + NOISE * (Uc.T @ rng.standard_normal(nmon))
                if mode == "LQG":
                    innov = z - (xhat[:, 0] + xhat[:, 1]); xf = xhat + Lf * innov[:, None]
                    u = -(xf @ Kl); xhat = xf @ A.T + np.outer(u, Bf)
                else:
                    integ += z; u = -(gi * integ + kp * z)
                ud = u
                if L:
                    qbuf.append(u.copy()); ud = qbuf.pop(0)
                a = alpha * a + (1 - alpha) * ud
                if not np.all(np.isfinite(a)) or np.max(np.abs(a)) > 1.0:
                    return float("inf")
            return src_rms(src[T // 4:]) * 1e6

        def bestc(mode, **kw):
            if mode == "I":
                return min(sim("I", gi=g, **kw) for g in [0.2, 0.4, 0.6, 0.8, 1.0, 1.2])
            if mode == "PI":
                return min(sim("PI", gi=g, kp=p, **kw)
                           for g in [0.2, 0.4, 0.6, 0.8, 1.0, 1.2] for p in [0.0, 0.2, 0.4, 0.6, 0.8])
            return min(sim("LQG", Rctrl=rc, **kw) for rc in [1e-6, 1e-5, 1e-4, 1e-3, 1e-2])

        print(f"активных мод SVD: {na}/{len(S)}; помеха AR(1) ρ={RHO}", flush=True)
        print(f"\n{'профиль привода':>30} | {'разомкн':>7} | {'I':>6} | {'PI':>6} | {'LQG':>6}  (мкм)")
        for name, alpha, L in [("идеальный", 0.0, 0), ("лаг τ=2 (α=0.607)+задержка 2", float(np.exp(-0.5)), 2)]:
            ol = sim("I", gi=0.0, alpha=alpha, L=L)
            print(f"{name:>30} | {ol:7.3f} | {bestc('I',alpha=alpha,L=L):6.3f} | "
                  f"{bestc('PI',alpha=alpha,L=L):6.3f} | {bestc('LQG',alpha=alpha,L=L):6.3f}", flush=True)
        print("\n[готово lqg]", flush=True); sys.exit(0)

    if "pid" in sys.argv or "act" in sys.argv:
        print(f"активных мод SVD: {na}/{len(S)}", flush=True)
        if "act" in sys.argv:                                 # профили привода (дрейф ρ=0.99)
            cases = [("идеальный привод (мгновенный)", dict()),
                     ("лаг τ=1 такт + задержка 1", dict(tau=1.0, Ld=1)),
                     ("лаг τ=2 + задержка 2 (медленный БП/вихр.токи)", dict(tau=2.0, Ld=2)),
                     ("slew-лимит 2e-4/такт + лаг τ=1", dict(slew=2e-4, tau=1.0, Ld=1))]
        else:                                                 # идеальный привод, разные помехи/шум
            cases = [("дрейф ρ=0.99, шум BPM 0.1 мкм", dict()),
                     ("быстрее ρ=0.90", dict(rho=0.90)),
                     ("дрейф, ШУМ ×5 = 0.5 мкм", dict(sign=0.5e-6))]
        for name, kw in cases:
            ol = run_pid(0, 0, 0, **kw)
            bI = best(((0, ki, 0) for ki in KI), **kw)
            bPI = best(((kp, ki, 0) for kp in KP for ki in KI), **kw)
            bPID = best(((kp, ki, kd) for kp in KP for ki in KI for kd in KD), **kw)
            print(f"\n=== {name} ===  (разомкнуто {ol*1e6:.3f} мкм)", flush=True)
            print(f"  I   : {bI[0]*1e6:.3f} мкм   Ki={bI[1][1]}", flush=True)
            print(f"  PI  : {bPI[0]*1e6:.3f} мкм   Kp={bPI[1][0]}, Ki={bPI[1][1]}", flush=True)
            print(f"  PID : {bPID[0]*1e6:.3f} мкм   Kp={bPID[1][0]}, Ki={bPID[1][1]}, Kd={bPID[1][2]}", flush=True)
        print("\n[готово]", flush=True); sys.exit(0)

    Pinv2 = np.linalg.pinv(Hc, rcond=1e-2)               # наивный, консервативное отсечение мод
    Pinv3 = np.linalg.pinv(Hc, rcond=1e-3)               # наивный, жадное (слабые моды внутри → шум/расходимость)

    def run(reg, T=4000, rho=0.99, sigd=2e-8, sign=0.1e-6, seed=1):
        """Петля в модельном такте с ЗАДЕРЖКОЙ 1 такт (измеряем такт k по θ прошлого такта, коррекция
        вступает на k+1 — физично: белый шум задавить нельзя). Помеха — AR(1) на позициях квадруполей
        (ρ: 1=дрейф, 0=белый). sigd — стац. СКО позиции квадруполя (м); sign — шум BPM (м). inf при расходимости."""
        rng = np.random.default_rng(seed)
        theta = np.zeros(ncorr); drift = np.zeros(nquad); a = np.sqrt(1 - rho ** 2)
        src = np.empty((T, nsrc))
        for k in range(T):
            drift = rho * drift + a * sigd * rng.standard_normal(nquad)
            kq = K1L * drift                             # feed-down кики квадруполей (помеха этого такта)
            src[k] = hc @ theta + hq @ kq                # источник ПО θ прошлого такта (задержка)
            m = Hc @ theta + Hq @ kq + sign * rng.standard_normal(nmon)   # измерение (с шумом BPM)
            theta = theta + reg(m)                       # коррекция — со следующего такта
            if not np.all(np.isfinite(theta)) or np.max(np.abs(theta)) > 1e-2:
                return float("inf")                      # разошлось
        return src_rms(src[T // 4:])                     # СКО по источникам

    reg_p2 = lambda g: (lambda m: -g * (Pinv2 @ m))
    reg_p3 = lambda g: (lambda m: -g * (Pinv3 @ m))
    reg_tk = lambda g, lam: (lambda m: -g * (Vt.T @ ((S / (S ** 2 + lam)) * (U.T @ m))))
    lam_grid = (S[0] ** 2) * np.array([1e-4, 1e-3, 1e-2, 1e-1, 3e-1])

    def best_tikh(g, **kw):
        return min(run(reg_tk(g, lam), **kw) for lam in lam_grid)

    fmt = lambda v: "расх." if not np.isfinite(v) else f"{v*1e6:.3f}"
    import csv
    print("\n=== A. медленный дрейф ρ=0.99, шум BPM 0.1 мкм — развёртка усиления ===", flush=True)
    ol = run(lambda m: np.zeros(ncorr)); print(f"без петли: СКО источника {ol*1e6:.3f} мкм", flush=True)
    print(f"{'усил':>5} | pinv(1e-2) | pinv(1e-3) | Тихонов(λ*), мкм")
    gains = [0.1, 0.2, 0.4, 0.7, 1.0, 1.3, 1.6, 1.9]
    rowsA = []
    for g in gains:
        p2 = run(reg_p2(g)); p3 = run(reg_p3(g)); tk = best_tikh(g)
        rowsA.append((g, p2, p3, tk))
        print(f"{g:5.2f} | {fmt(p2):>10} | {fmt(p3):>10} | {fmt(tk)}", flush=True)
    with open(os.path.join("workspace", "results", "regulator_sweep_exp26.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter=";"); w.writerow(["gain", "pinv1e2_um", "pinv1e3_um", "tikhonov_um"])
        for g, p2, p3, tk in rowsA:
            w.writerow([f"{g:.2f}", fmt(p2), fmt(p3), fmt(tk)])

    print("\n=== B. развёртка ρ (дрейф→широкополосная), каждый регулятор в своём лучшем усилении ===", flush=True)
    print(f"{'ρ':>5} | {'без петли':>9} | pinv(1e-2) | Тихонов | трактовка")
    for rho in [0.99, 0.95, 0.9, 0.7, 0.4, 0.0]:
        ol = run(lambda m: np.zeros(ncorr), rho=rho)
        bp2 = min(run(reg_p2(g), rho=rho) for g in gains)
        btk = min(best_tikh(g, rho=rho) for g in gains)
        tag = "дрейф: берётся" if rho >= 0.95 else ("широкополосн.: петля слабеет" if rho >= 0.4 else "белый: петля не помогает")
        print(f"{rho:5.2f} | {ol*1e6:9.3f} | {fmt(bp2):>10} | {fmt(btk):>7} | {tag}", flush=True)
    print("\n[готово]", flush=True)
