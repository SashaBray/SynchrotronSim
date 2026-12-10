# -*- coding: utf-8 -*-
"""Регрессия АВТОНОМНОГО кольца C++ против Python-ЭТАЛОНА (полный трек из БД).

C++ (build/MatrixTracker.exe --track <exp> <turns>) читает БД, инжектирует пучок, трекает N оборотов с СИ+ВЧ
(по radiation_params.csv) и печатает финальные состояния. Python-эталон — matrix_traj_export.long_trajectories
(тот же цикл: modified_drift + body + ВЧ). Сравниваются (x,px,y,py) у плоскости старта и выживание.

Экзерсизит весь геометрический слой: build_line, рамки frame/_rot, секторные дуги, modified_drift, инжекцию.
Запуск: py -3.14 test_matrix_core_ring.py    Сборка: cmake --build build --target MatrixTracker
"""
import os, sys, subprocess, unittest, shutil, contextlib

os.environ["SS_SECTOR"] = "1"                    # секторный режим — ДО импорта matrix_tracker
os.environ["SS_SR"] = "1"                        # СИ (exp1/2 в radiation_params.csv включают его)
os.environ.setdefault("SS_DESIGN_MEV", "6000")   # СИЛА 6 ГэВ (как radiation_params.csv exp1)
ROOT = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, ROOT); os.chdir(ROOT)
import numpy as np
import matrix_traj_export as mte
from _common import exe_name

EXE = os.path.join(ROOT, "build", exe_name("MatrixTracker"))   # .exe только на Windows
NPZ1 = os.path.join(ROOT, "workspace", "results", "trajectories_local_exp1.npz")   # --track перезапишет — бэкапим


def cpp_track(exp, turns):
    """C++ --track → {idx: (x,px,y,py,t,delta,surv) | ('LOST',surv)}."""
    out = subprocess.run([EXE, "--track", str(exp), str(turns)], capture_output=True, text=True).stdout
    res = {}
    for ln in out.splitlines():
        if ln.startswith("#") or not ln.strip():
            continue
        p = ln.split()
        if p[1] == "LOST":
            res[int(p[0])] = ("LOST", int(p[2]))
        else:
            res[int(p[0])] = tuple(float(v) for v in p[1:7]) + (int(p[7]),)
    return res


class TestMatrixCoreRing(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not os.path.exists(EXE):
            raise unittest.SkipTest(f"C++ ядро не собрано: {EXE} (cmake --build build --target MatrixTracker)")
        cls._bak = NPZ1 + ".testbak" if os.path.exists(NPZ1) else None   # --track перезапишет exp1 — сохраним
        if cls._bak:
            shutil.copy2(NPZ1, cls._bak)

    @classmethod
    def tearDownClass(cls):
        if cls._bak and os.path.exists(cls._bak):                        # вернуть пользовательский exp1 npz
            shutil.move(cls._bak, NPZ1)

    def _compare(self, exp, lattice, group, turns, tol=1e-9):
        # Python-эталон: тот же цикл (инжекция + N оборотов + ВЧ ideal)
        d = mte.long_trajectories(lattice, group, n_turns=turns, rf="ideal")
        cpp = cpp_track(exp, turns)
        worst = 0.0
        for i, (tt, surv) in enumerate(zip(d["turnbyturn"], d["surv_turns"])):
            self.assertIn(i, cpp, f"C++ не выдал частицу {i}")
            c = cpp[i]
            lost_py = surv < turns
            lost_cpp = (c[0] == "LOST")
            self.assertEqual(lost_py, lost_cpp, f"exp{exp} ч{i}: расхождение выживания (py surv={surv}, cpp={c})")
            if lost_py:
                continue
            py = tt[-1]                          # (x, x'=px, y, y'=py) после последнего оборота
            for a, b, lab in zip(py, c[:4], ("x", "px", "y", "py")):
                dd = abs(float(a) - float(b)); worst = max(worst, dd)
                self.assertLess(dd, tol, f"exp{exp} ч{i} [{lab}]: py={a:.17g} cpp={b:.17g} Δ={dd:.2e}")
        return worst

    def test_sila_one_turn(self):
        w = self._compare(1, 1, 1, turns=1)
        print(f"\n  [СИЛА exp1, 1 оборот] макс. расхождение C++ vs Python: {w:.2e}")

    def test_sila_five_turns(self):
        w = self._compare(1, 1, 1, turns=5)
        print(f"  [СИЛА exp1, 5 оборотов] макс. расхождение C++ vs Python: {w:.2e}")

    def test_npz_output(self):
        # C++ пишет trajectories_local_exp1.npz — читаемый numpy/read_local_npz, tt совпадает с эталоном.
        turns = 5
        subprocess.run([EXE, "--track", "1", str(turns)], capture_output=True, text=True)
        self.assertTrue(os.path.exists(NPZ1), "C++ не создал .npz")
        np.load(NPZ1, allow_pickle=False).close()                       # формат npz валиден для numpy
        r = mte.read_local_npz(NPZ1)
        self.assertEqual(r["mode"], "long")
        self.assertEqual(r["n_turns"], turns)
        self.assertEqual(r["sr"], 1); self.assertEqual(r["rf"], "ideal")
        self.assertAlmostEqual(r["design_mev"], 6000.0)
        self.assertGreater(r["ring_len"], 1000.0)                       # СИЛА ~1110 м
        d = mte.long_trajectories(1, 1, n_turns=turns, rf="ideal")      # эталон
        worst = 0.0
        for cp, py in zip(r["parts"], d["turnbyturn"]):
            for comp in ("tt_x", "tt_xp", "tt_y", "tt_yp"):
                worst = max(worst, float(np.max(np.abs(np.asarray(cp[comp]) - py[:, ("tt_x", "tt_xp", "tt_y", "tt_yp").index(comp)]))))
        self.assertLess(worst, 1e-9, f".npz tt расходится с эталоном: {worst:.2e}")
        print(f"  [СИЛА exp1, .npz] numpy читает OK; tt vs эталон: {worst:.2e}; ring_len={r['ring_len']:.1f}м")

    def test_full_mode(self):
        # ПОЛНЫЙ режим (x(S)/спектр/тюны): C++ --full пишет mode=full npz — сверяем с local_trajectories.
        subprocess.run([EXE, "--full", "1", "1"], capture_output=True, text=True)
        r = mte.read_local_npz(NPZ1)
        self.assertEqual(r["mode"], "full")
        d = mte.local_trajectories(1, 1, n_turns=1)                    # Python эталон (SS_SR=1 в env)
        worst = 0.0
        for cp, loc, glo in zip(r["parts"], d["locals"], d["globals"]):
            self.assertEqual(len(cp["S"]), len(loc), "разное число точек (прореживание?)")
            for k, col in enumerate(("S", "x", "xp", "y", "yp", "ct", "delta")):
                worst = max(worst, float(np.max(np.abs(np.asarray(cp[col]) - loc[:, k]))))
            self.assertTrue(np.array_equal(np.asarray(cp["elem"]), loc[:, 7].astype(int)), "elem-индексы разошлись")
            for k, col in enumerate(("X", "Y", "Z")):
                worst = max(worst, float(np.max(np.abs(np.asarray(cp[col]) - glo[:, k]))))
        self.assertLess(worst, 1e-9, f"full-режим расходится с эталоном: {worst:.2e}")
        print(f"  [СИЛА exp1, full] точек/частицу {len(r['parts'][0]['S'])}; локальн.+глоб. vs эталон: {worst:.2e}")

    def test_sine_rf_sila26(self):
        # РЕАЛЬНЫЙ резонатор (radiation_params: exp 26, rf=sine, 8 МВ, h=1296, фаза auto): C++ --track против
        # Python-эталона по ВСЕМ шести координатам (t — запаздывание от часов ВЧ, δ — синхротронное движение).
        import matrix_tracker as mt
        npz26 = os.path.join(ROOT, "workspace", "results", "trajectories_local_exp26.npz")
        bak = npz26 + ".testbak" if os.path.exists(npz26) else None
        if bak:
            shutil.copy2(npz26, bak)
        try:
            spec = mt.rf_spec(mt.load_radiation(26))
            self.assertIsInstance(spec, dict); self.assertEqual(spec["type"], "sine")
            turns = 3
            d = mte.long_trajectories(26, 1, n_turns=turns, rf=spec)
            cpp = cpp_track(26, turns)
            self.assertAlmostEqual(d["rf_phase_rad"], 2.8102, delta=2e-3)     # φs ≈ 161,0° (U0 ≈ 2,60 МэВ: диполи + СИ ондуляторов)
            worst = 0.0
            for i, (fin, surv) in enumerate(zip(d["finals"], d["surv_turns"])):
                self.assertEqual(surv, turns); self.assertNotEqual(cpp[i][0], "LOST")
                worst = max(worst, max(abs(a - b) for a, b in zip(fin, cpp[i][:6])))
            self.assertLess(worst, 1e-9, f"sine-ВЧ: C++ vs Python {worst:.2e}")
            self.assertEqual(mte.read_local_npz(npz26)["rf"], "sine")
            print(f"  [СИЛА-26 exp26, ВЧ sine, {turns} об.] 6D C++ vs Python: {worst:.2e}; "
                  f"U0={d['rf_u0_mev']:.4f} МэВ")
        finally:
            if bak and os.path.exists(bak):
                shutil.move(bak, npz26)

    def _npz_guard(self, exp):
        npz = os.path.join(ROOT, "workspace", "results", f"trajectories_local_exp{exp}.npz")
        bak = npz + ".testbak2"
        if os.path.exists(npz):
            shutil.copy2(npz, bak)
        return npz, bak

    def _npz_restore(self, npz, bak):
        if os.path.exists(bak):
            shutil.move(bak, npz)

    def test_portal_open_line_sp1(self):
        # РАЗОМКНУТАЯ линия (exp 3, SP1): 4 пролёта старт → финиш через портал, C++ ≡ Python (СИ у опыта 3
        # выключена — строки radiation_params нет; Python-эталон собирается без СИ).
        npz, bak = self._npz_guard(3)
        try:
            os.environ["SS_SR"] = ""
            try:
                d = mte.long_trajectories(3, 1, n_turns=4)
            finally:
                os.environ["SS_SR"] = "1"
            cpp = cpp_track(3, 4)
            self.assertEqual(d["n_turns"], 4); self.assertFalse(d["closed"])
            worst = 0.0
            for i, (fin, surv) in enumerate(zip(d["finals"], d["surv_turns"])):
                self.assertEqual(surv, 4); self.assertNotEqual(cpp[i][0], "LOST"); self.assertEqual(cpp[i][6], 4)
                worst = max(worst, max(abs(a - b) for a, b in zip(fin, cpp[i][:6])))
            self.assertLess(worst, 1e-9, f"портал SP1: C++ vs Python {worst:.2e}")
            print(f"  [SP1 exp3, портал, 4 пролёта] 6D C++ vs Python: {worst:.2e}")
        finally:
            self._npz_restore(npz, bak)

    def test_ideal_target_energy(self):
        # Идеальный резонатор с заданной энергией (radiation_params.rf_ideal_energy_mev, временно у опыта 1):
        # C++ ≡ Python по 6D, δ после резонатора (в конце пролёта) = E/E_design − 1 у каждой частицы.
        import csv
        import matrix_tracker as mt
        path = os.path.join(mt.TB, "radiation_params.csv"); bak = path + ".testbak"
        npz, nbak = self._npz_guard(1)
        shutil.copy2(path, bak)
        try:
            with open(path, encoding="utf-8") as f:
                rows = list(csv.DictReader(f, delimiter=";"))
            hdr = list(rows[0].keys())
            for r in rows:
                if r["exp_id"] == "1":
                    r["rf_ideal_energy_mev"] = "6006"
            with open(path, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=hdr, delimiter=";"); w.writeheader(); w.writerows(rows)
            spec = mt.rf_spec(mt.load_radiation(1))
            self.assertAlmostEqual(mt.ideal_delta(spec), 1e-3, places=15)
            d = mte.long_trajectories(1, 1, n_turns=3, rf=spec)
            cpp = cpp_track(1, 3)
            worst = 0.0
            for i, fin in enumerate(d["finals"]):
                self.assertEqual(fin[5], 6006.0 / 6000.0 - 1.0); self.assertEqual(cpp[i][5], fin[5])
                worst = max(worst, max(abs(a - b) for a, b in zip(fin, cpp[i][:6])))
            self.assertLess(worst, 1e-9, f"ideal с заданной энергией: C++ vs Python {worst:.2e}")
            print(f"  [exp 1, ideal → 6006 МэВ] δ после резонатора {d['finals'][0][5]:.6e}; C++ vs Python {worst:.2e}")
        finally:
            shutil.move(bak, path)
            self._npz_restore(npz, nbak)

    def test_cavity_mid_ring(self):
        # РЕЗОНАТОР УСТАНОВКИ в середине кольца (rf_cavities.csv, временная строка): sine (exp 26) и ideal (exp 1)
        # — C++ ≡ Python по 6D; резонатор в плоскости старта ≡ решётка без резонаторов (бит-в-бит в обоих ядрах).
        import numpy as np
        import matrix_tracker as mt
        import exp_planes as ep
        path = os.path.join(mt.TB, "rf_cavities.csv"); bak = path + ".testbak"
        guards = [self._npz_guard(e) for e in (1, 26)]
        shutil.copy2(path, bak)

        def mid(lat, s0):
            mags = ep._mags(lat); _ring, _lead, s_in, s_out, _C = ep._arcs(mags)
            j = next(k for k in range(len(mags) - 1) if s_out[k] >= s0 and s_in[k + 1] - s_out[k] > 0.2)
            return ep.plane_at_s(lat, 0.5 * (s_out[j] + s_in[j + 1]), mags)
        try:
            ep.write_cavity(26, mid(26, 555.0), cavity_id=901, note="тест")
            ep.write_cavity(1, mid(1, 300.0), cavity_id=902, note="тест")
            spec = mt.rf_spec(mt.load_radiation(26))
            for exp, lat, rf, turns in ((26, 26, spec, 3), (1, 1, "ideal", 3)):
                d = mte.long_trajectories(lat, 1, n_turns=turns, rf=rf)
                self.assertEqual(len(d["cavities"]), 1)
                cpp = cpp_track(exp, turns)
                worst = max(max(abs(a - b) for a, b in zip(fin, cpp[i][:6])) for i, fin in enumerate(d["finals"]))
                self.assertLess(worst, 1e-9, f"резонатор в середине, exp {exp}: C++ vs Python {worst:.2e}")
                print(f"  [exp {exp}, резонатор s={d['cavities'][0][1]:.3f} м, {d['rf']}] 6D C++ vs Python: {worst:.2e}")
            shutil.copy2(bak, path)
            ref_py = mte.long_trajectories(26, 1, n_turns=2, rf=spec); ref_c = cpp_track(26, 2)
            ep.write_cavity(26, (np.zeros(3), np.array([1.0, 0.0, 0.0])), cavity_id=903, note="тест: шов")
            seam_py = mte.long_trajectories(26, 1, n_turns=2, rf=spec); seam_c = cpp_track(26, 2)
            self.assertTrue(np.array_equal(np.asarray(seam_py["finals"]), np.asarray(ref_py["finals"])))
            self.assertEqual(seam_c, ref_c)
        finally:
            shutil.move(bak, path)
            for g in guards:
                self._npz_restore(*g)

    def test_pulsed_kickers(self):
        # ИМПУЛЬСНЫЕ КИКЕРЫ (временные строки pulsed_kickers.csv + kicker_timing.csv): exp 26 (sine + СИ) —
        # полусинус 2 нс в середине кольца на пролёте 1; exp 3 (SP1, портал, без СИ) — периодическая трапеция
        # в середине линии и в плоскости финиша на каждом пролёте. C++ ≡ Python по 6D, удар заметен.
        import matrix_tracker as mt
        import exp_planes as ep
        import beam_injection as bi
        guards = [self._npz_guard(e) for e in (3, 26)]

        def mid(lat):
            mags = ep._mags(lat); _r, _l, s_in, s_out, _C = ep._arcs(mags)
            j = next(k for k in range(len(mags) // 2, len(mags) - 1) if s_in[k + 1] - s_out[k] > 0.3)
            return ep.plane_at_s(lat, 0.5 * (s_out[j] + s_in[j + 1]), mags)

        def worst_of(d, cpp, turns):
            w = 0.0
            for i, (fin, surv) in enumerate(zip(d["finals"], d["surv_turns"])):
                self.assertEqual(surv == turns, cpp[i][0] != "LOST", f"ч{i}: выживание C++/Python")
                if surv == turns:
                    w = max(w, max(abs(a - b) for a, b in zip(fin, cpp[i][:6])))
            return w
        try:
            with _temp_kick_tables():
                spec = mt.rf_spec(mt.load_radiation(26))
                ref = mte.long_trajectories(26, 1, n_turns=3, rf=spec)
                k1 = ep.write_kicker(26, mid(26), 2e-9, note="тест")
                ep.write_timing(26, k1, 1e-5, 3e-6, ep.reference_time(26, k1, 1) - 1e-9)
                d = mte.long_trajectories(26, 1, n_turns=3, rf=spec)
                w = worst_of(d, cpp_track(26, 3), 3)
                eff = max(abs(a[0] - b[0]) for a, b in zip(d["finals"], ref["finals"]))
                self.assertEqual(len(d["kickers"]), 1)
                self.assertLess(w, 1e-9, f"кикер, exp 26: C++ vs Python {w:.2e}")
                self.assertGreater(eff, 1e-6, "удар кикера не виден")
                print(f"  [exp 26, sine + СИ, кикер s={d['kickers'][0][1]:.3f} м] 6D C++ vs Python: {w:.2e}, "
                      f"эффект |Δx| {eff:.2e} м")
                def sp1():                                         # у опыта 3 СИ нет — Python без СИ
                    os.environ["SS_SR"] = ""
                    try:
                        return mte.long_trajectories(3, 1, n_turns=4)
                    finally:
                        os.environ["SS_SR"] = "1"
                ref3 = sp1()
                _st, fin = bi.planes_of(bi.experiment_row(3))
                k2 = ep.write_kicker(3, mid(3), 4e-9, "trapezoid", 1e-9, note="тест")
                k3 = ep.write_kicker(3, fin, 4e-9, "trapezoid", 1e-9, note="тест: финиш")
                T1 = ep.reference_time(3, k2, 1) - ep.reference_time(3, k2, 0)
                for k in (k2, k3):
                    ep.write_timing(3, k, 2e-6, -1e-6, ep.reference_time(3, k, 0) - 2e-9, T1)
                d3 = sp1()
                w3 = worst_of(d3, cpp_track(3, 4), 4)
                eff3 = max(abs(a[1] - b[1]) for a, b in zip(d3["finals"], ref3["finals"]))
                self.assertEqual(len(d3["kickers"]), 2)
                self.assertLess(w3, 1e-9, f"кикеры, SP1 портал: C++ vs Python {w3:.2e}")
                self.assertGreater(eff3, 1e-6, "удар кикеров SP1 не виден")
                print(f"  [SP1 exp 3, портал, 2 кикера (середина + финиш), каждый пролёт] 6D C++ vs Python: "
                      f"{w3:.2e}, эффект |Δpx| {eff3:.2e}")
        finally:
            for g in guards:
                self._npz_restore(*g)

    def test_kick_twiss_response(self):
        # Отклик на короткий импульс θ на пролёте 0 (СИЛА-26, временный опыт 990 без СИ/ВЧ): у старта
        # x_n = θ·√(β_k·β_0)·sin(2πν·n − ψ_k), n ≥ 1, по Твиссу C++-кольца; до удара x не меняется.
        import matrix_tracker as mt
        import exp_planes as ep
        import ring_cpp as rc
        import ring_analysis as ra
        LAT, EXP, TURNS, TH = 26, 990, 12, 1e-6
        expf = os.path.join(mt.TB, "experiments.csv"); bak = expf + ".testbak"
        npz = os.path.join(ROOT, "workspace", "results", f"trajectories_local_exp{EXP}.npz")
        mags = ep._mags(LAT); _r, lead, s_in, s_out, _C = ep._arcs(mags)
        j = next(k for k in range(len(mags) // 3, len(mags) - 1) if s_in[k + 1] - s_out[k] > 0.3)
        d = 0.5 * (s_in[j + 1] - s_out[j])

        def tbt():
            subprocess.run([EXE, "--track", str(EXP), str(TURNS)], capture_output=True, text=True, check=True)
            with np.load(npz) as z:
                n0 = int(z["tt_counts"][0])
                return np.array(z["tt_x"][:n0])
        shutil.copy2(expf, bak)
        try:
            ep.write_experiment(EXP, lattice=LAT, group=1)
            x0 = tbt()
            with _temp_kick_tables():
                kid = ep.write_kicker(LAT, ep.plane_at_s(LAT, s_out[j] + d, mags), 2e-9, note="тест")
                ep.write_timing(EXP, kid, TH, 0.0, ep.reference_time(EXP, kid, 0) - 1e-9)
                x1 = tbt()
        finally:
            shutil.move(bak, expf)
            if os.path.exists(npz):
                os.remove(npz)
        R = rc.CppRing(lattice=LAT, start_before_first_m=lead)
        try:
            tw = ra.twiss(R)
        finally:
            R.close()
        bj, aj, pj = tw["betax"][j], tw["alphax"][j], tw["psix"][j]
        bk = bj - 2 * aj * d + (1 + aj * aj) / bj * d * d
        pk = pj + np.arctan2(d, bj - aj * d)
        n = np.arange(len(x1)); amp = TH * np.sqrt(bk * tw["betax"][-1])
        pred = np.where(n >= 1, amp * np.sin(2 * np.pi * tw["nux"] * n - pk), 0.0)
        err = float(np.max(np.abs((x1 - x0) - pred)))
        self.assertEqual(float(x1[0] - x0[0]), 0.0)
        self.assertLess(err / amp, 2e-3, f"отклик на кикер vs Твисс: {err / amp:.2e}")
        print(f"  [СИЛА-26, θ = 1 мкрад, амплитуда {amp * 1e6:.3f} мкм, {TURNS} об.] |трек − Твисс|/A = {err / amp:.2e}")


    # ---- трекер опытов ≡ сервер кольца: квантовое излучение и импульсные кикеры (2026-11-27, инструмент 1 обзора) ----
    LAT26, EXP_T = 26, 991
    RF26 = dict(volt_mv=8.0, harmonic=1296.0, phase_deg=165.0)

    def _cli_one(self, exp, turns, x0_mm, y0_mm):
        out = subprocess.run([EXE, "--track", str(exp), str(turns), repr(x0_mm), repr(y0_mm)],
                             capture_output=True, text=True, check=True).stdout
        line = next(l for l in out.splitlines() if l and not l.startswith("#"))
        p = line.split()
        self.assertNotEqual(p[1], "LOST", out)
        return np.array([float(v) for v in p[1:7]]), out

    def _ring26(self, **kw):
        import exp_planes as ep
        import ring_cpp as rc
        lead = ep._arcs(ep._mags(self.LAT26))[1]
        r = rc.CppRing(lattice=self.LAT26, start_before_first_m=lead, design_mev=6000.0, rf=dict(self.RF26), **kw)
        self.addCleanup(r.close)
        return r

    def test_isr_track_matches_ring_server(self):
        # Квантовое возбуждение в трекере опытов (radiation_params.isr = 1): шум с тем же правилом зерна, что у
        # сервера кольца (isrSeed(seed, запрос 1, частица)) ⇒ --track ≡ CppRing(radiation="quantum"): за оборот
        # до 1e-12 (старт-плоскости опыта и кольца различаются в последних битах); дальше — до пола округления
        # стыков в глобальных координатах (~1e-11 м за несколько оборотов: так же растёт и сдвиг старта на
        # 2,5e-15 без шума), тогда как сам шум — 1e-4 по δ. .npz помечен isr = 1.
        X0, Y0 = 0.1, 0.05
        st = [X0 * 1e-3, 0.0, Y0 * 1e-3, 0.0, 0.0, 0.0]
        rad = dict(isr="1", rf="sine", rf_voltage_mv="8", rf_harmonic="1296", rf_phase_deg="165")
        res = {}
        for turns, tol in ((1, 1e-12), (3, 1e-9)):
            with _temp_exp(self.EXP_T, self.LAT26, rad):
                cli, out = self._cli_one(self.EXP_T, turns, X0, Y0)
                self.assertIn("isr=1", out)
                npz = mte.read_local_npz(os.path.join(ROOT, "workspace", "results",
                                                      f"trajectories_local_exp{self.EXP_T}.npz"))
                self.assertEqual(npz["isr"], 1)
            q = self._ring26(radiation="quantum").track([st], turns)[0]
            m = self._ring26(radiation="mean").track([st], turns)[0]
            w, eff = float(np.max(np.abs(cli - q))), float(abs(q[5] - m[5]))
            self.assertLess(w, tol, f"ISR, {turns} об.: --track vs сервер кольца {w:.2e}")
            self.assertGreater(eff, 1e-6, "квантовый шум не виден")
            res[turns] = (w, eff)
        print(f"\n  [СИЛА-26, ВЧ sine, ISR] --track vs CppRing(quantum): 1 об. {res[1][0]:.2e}, 3 об. {res[3][0]:.2e}; "
              f"шум |Δδ| против mean {res[3][1]:.2e}")

    def test_kickers_track_matches_ring_server(self):
        # Импульсные кикеры в сервере кольца: тот же опыт (полусинус 2 нс на обороте 1 в середине кольца, ВЧ sine,
        # СИ) — --track ≡ CppRing(kickers=load_kickers(...)); продолжение с turn0 ≡ трек одним запросом.
        import exp_planes as ep
        import beam_injection as bi
        X0, Y0, TURNS = 0.1, 0.05, 3
        st = np.array([[X0 * 1e-3, 0.0, Y0 * 1e-3, 0.0, 0.0, 0.0]])
        mags = ep._mags(self.LAT26); _r, _l, s_in, s_out, _C = ep._arcs(mags)
        j = next(k for k in range(len(mags) // 2, len(mags) - 1) if s_in[k + 1] - s_out[k] > 0.3)
        with _temp_exp(self.EXP_T, self.LAT26, dict(isr="0", rf="sine", rf_voltage_mv="8", rf_harmonic="1296",
                                                    rf_phase_deg="165")), _temp_kick_tables():
            k1 = ep.write_kicker(self.LAT26, ep.plane_at_s(self.LAT26, 0.5 * (s_out[j] + s_in[j + 1]), mags), 2e-9,
                                 note="тест")
            ep.write_timing(self.EXP_T, k1, 1e-5, 3e-6, ep.reference_time(self.EXP_T, k1, 1) - 1e-9)
            cli, _ = self._cli_one(self.EXP_T, TURNS, X0, Y0)
            K = bi.load_kickers(self.LAT26, self.EXP_T)
        r = self._ring26(radiation="mean", kickers=K)
        r0 = self._ring26(radiation="mean")
        one = r.track(st, TURNS)[0]
        # Пол округления: два пути сборки стыков в глобальных координатах расходятся на ulp, к 3-му обороту — до
        # ~1e-12 по x и до десятка ulp абсолютного пути (координата 4 — τ = путь − n·C; как в ISR-тесте) ⇒ τ — к длине пути.
        tr = [0, 1, 2, 3, 5]
        w = float(np.max(np.abs(cli[tr] - one[tr])))
        wt = float(abs(cli[4] - one[4]) / (TURNS * float(_C)))         # τ = путь − n·C: ulp от пути
        eff = float(np.max(np.abs(one[:4] - r0.track(st, TURNS)[0][:4])))
        self.assertLess(w, 1e-11, f"кикер: --track vs сервер кольца {w:.2e}")
        self.assertLess(wt, 1e-14, f"кикер: --track vs сервер кольца, путь (отн.) {wt:.2e}")
        self.assertGreater(eff, 1e-7, "удар кикера не виден")
        a = r.track(st, 1)                                       # оборот 0, затем обороты 1–2 с turn0 = 1
        b = r.track(a, TURNS - 1, turn0=1)[0]
        wc = float(np.max(np.abs(b - one)))
        self.assertLess(wc, 1e-12, f"продолжение с turn0: {wc:.2e}")
        print(f"  [СИЛА-26, кикер s={0.5 * (s_out[j] + s_in[j + 1]):.3f} м, оборот 1] --track vs CppRing: {w:.2e} "
              f"(путь отн. {wt:.2e}); удар {eff:.2e}; продолжение с turn0 {wc:.2e}")


    def test_waveform_exciters_track_python_server(self):
        # ВРЕМЕННЫЕ ВОЗБУДИТЕЛИ (инструмент 5 обзора) из БД: кикер формы wave (AC-диполь у νx, окно «косинус»),
        # полусинусный кикер с шумом амплитуды и момента от импульса к импульсу, модуляция фазы ВЧ (тон) и
        # амплитуды (таблица шума). --track ≡ Python long_trajectories (эталон) ≡ CppRing(kickers, rf_mod).
        import exp_planes as ep
        import beam_injection as bi
        import matrix_tracker as mt
        from synchrotronsim import waveforms as wf
        X0, Y0, TURNS = 0.1, 0.05, 4
        st = (X0 * 1e-3, 0.0, Y0 * 1e-3, 0.0, 0.0, 0.0)
        mags = ep._mags(self.LAT26); _r, _l, s_in, s_out, C = ep._arcs(mags)
        gaps = [k for k in range(len(mags) // 3, len(mags) - 1) if s_in[k + 1] - s_out[k] > 0.3]
        pa = ep.plane_at_s(self.LAT26, 0.5 * (s_out[gaps[0]] + s_in[gaps[0] + 1]), mags)
        pb = ep.plane_at_s(self.LAT26, 0.5 * (s_out[gaps[len(gaps) // 2]] + s_in[gaps[len(gaps) // 2] + 1]), mags)
        trev = C / 299792458.0
        rad = dict(isr="0", rf="sine", rf_voltage_mv="8", rf_harmonic="1296", rf_phase_deg="165")
        with _temp_exp(self.EXP_T, self.LAT26, rad), _temp_kick_tables():
            wf.db_put_wave("acd", [dict(kind="tone", amp="1", freq_hz=repr(0.2 / trev), env="cosine", t_on_s="0",
                                        rise_s=repr(1.5 * trev), flat_s=repr(1.0 * trev), fall_s=repr(1.5 * trev))])
            wf.db_put_wave("phm", [dict(kind="tone", amp="2", freq_hz="985"),
                                   dict(kind="chirp", amp="0.5", freq_hz="1e4", freq_end_hz="2e4", duration_s="1e-4")])
            wf.db_put_samples("amn", wf.white_noise(0.01, trev / 3, 10 * trev, seed=5))
            wf.db_put_rf_mod(self.EXP_T, "phase_deg", "phm"); wf.db_put_rf_mod(self.EXP_T, "amp_rel", "amn")
            k1 = ep.write_kicker(self.LAT26, pa, 4 * trev, shape="wave", note="тест: AC-диполь")
            ep.write_timing(self.EXP_T, k1, 2e-6, 0.0, 0.0, wave_id="acd")
            k2 = ep.write_kicker(self.LAT26, pb, 2e-9, note="тест: шум импульсов")
            t1 = ep.reference_time(self.EXP_T, k2, 0)
            ep.write_timing(self.EXP_T, k2, 0.0, 1e-6, t1 - 1e-9, period=ep.reference_time(self.EXP_T, k2, 1) - t1,
                            amp_jitter=0.1, time_jitter=2e-10, jitter_seed=9)
            cli, out = self._cli_one(self.EXP_T, TURNS, X0, Y0)
            self.assertIn("rf modulation: phase wave, amplitude wave", out)
            py = mte.long_trajectories(self.LAT26, 1, n_turns=TURNS, rf=mt.rf_spec(mt.load_radiation(self.EXP_T)),
                                       exp_id=self.EXP_T, states_override=[st])["finals"][0]
            K = bi.load_kickers(self.LAT26, self.EXP_T)
            M = wf.load_rf_mod(self.EXP_T)
        self.assertEqual([k["shape"] for k in K], ["wave", "half_sine"])
        ring = self._ring26(radiation="mean", kickers=K, rf_mod=M).track(np.array([st]), TURNS)[0]
        bare = self._ring26(radiation="mean").track(np.array([st]), TURNS)[0]
        wp = float(np.max(np.abs(cli - np.array(py))))
        wr = float(np.max(np.abs(cli - ring)))
        eff = float(np.max(np.abs(ring - bare)[[1, 3, 5]]))
        self.assertLess(wp, 1e-9, f"возбудители: --track vs Python {wp:.2e}")
        # пол: те же две плоскости с нулевыми ударами и без модуляции дают 3,95e-12 за 4 об. (округление стыков в
        # глобальных XYZ — готча «лишняя остановка на плоскости»); возбудители сверх пола не добавляют
        self.assertLess(wr, 1e-11, f"возбудители: --track vs CppRing {wr:.2e}")
        self.assertGreater(eff, 1e-7, "возбудители не видны")
        print(f"  [СИЛА-26: AC-диполь + шум импульсов + модуляция φ/V ВЧ] --track vs Python {wp:.2e}, "
              f"vs CppRing {wr:.2e}; эффект {eff:.2e}")

    def test_apertures_track_matches_ring_server(self):
        # Камеры (apertures.csv, временная): трекер опытов теряет частицу у того же элемента, на том же обороте и
        # в том же месте (вход), что CppRing.track_loss; строка вывода «i LOST обороты узел где имя».
        import matrix_tracker as mt
        X0, Y0 = 1.0, 0.2
        st = np.array([[X0 * 1e-3, 0.0, Y0 * 1e-3, 0.0, 0.0, 0.0]])
        path = os.path.join(mt.TB, "apertures.csv"); had = os.path.exists(path)
        if had:
            shutil.copy2(path, path + ".testbak"); os.remove(path)
        try:
            r0 = self._ring26(radiation="mean", apertures=None)
            rows = r0.track_elements(st)[0]
            quads = [j for j, k in enumerate(r0.kinds) if k == "quad"]
            j = max(quads[len(quads) // 2:], key=lambda q: abs(rows[q - 1][0]))
            inst = str(r0.machine.elements.instance_id[j])
            with open(path, "w", encoding="utf-8", newline="") as f:
                f.write("lattice_id;match;shape;ax_mm;ay_mm;dx_mm;dy_mm;note\n")
                f.write(f"{self.LAT26};*;ellipse;30;20;;;тест\n")
                f.write(f"{self.LAT26};inst:{inst};ellipse;{float(abs(rows[j - 1][0])) * 1e3 * 0.5!r};20;;;тест\n")
            L = self._ring26(radiation="mean").track_loss(st, 3)
            with _temp_exp(self.EXP_T, self.LAT26, dict(isr="0", rf="sine", rf_voltage_mv="8", rf_harmonic="1296",
                                                        rf_phase_deg="165")):
                out = subprocess.run([EXE, "--track", str(self.EXP_T), "3", repr(X0), repr(Y0)],
                                     capture_output=True, text=True, check=True).stdout
        finally:
            if had:
                shutil.move(path + ".testbak", path)
            elif os.path.exists(path):
                os.remove(path)
        line = next(l for l in out.splitlines() if l and not l.startswith("#")).split()
        self.assertEqual(line[1], "LOST", out[-500:])
        self.assertEqual((int(L["elem"][0]), int(L["where"][0]), int(L["turn"][0])), (j, 1, 0))
        self.assertEqual((int(line[2]), int(line[4]), line[5]), (0, 1, r0.names[j]))
        print(f"  [СИЛА-26, камера у {r0.names[j]} (j={j})] --track и CppRing.track_loss: оборот 0, вход, тот же элемент")


@contextlib.contextmanager
def _temp_exp(exp, lattice, rad):
    """Временный опыт exp (кольцо решётки, группа 1, плоскость по умолчанию) + строка radiation_params (rad —
    ячейки; design_energy_mev 6000). По выходе таблицы как были, .npz опыта удалён."""
    import csv
    import matrix_tracker as mt
    import exp_planes as ep
    files = [os.path.join(mt.TB, n) for n in ("experiments.csv", "radiation_params.csv")]
    for p in files:
        shutil.copy2(p, p + ".testbak")
    npz = os.path.join(ROOT, "workspace", "results", f"trajectories_local_exp{exp}.npz")
    try:
        ep.write_experiment(exp, lattice=lattice, group=1)
        p = files[1]
        with open(p, encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter=";"))
            hdr = list(rows[0].keys())
        row = dict.fromkeys(hdr, ""); row.update(exp_id=str(exp), design_energy_mev="6000")
        row.update({k: v for k, v in rad.items() if k in hdr})
        rows = [r for r in rows if r["exp_id"] != str(exp)] + [row]
        with open(p, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=hdr, delimiter=";"); w.writeheader(); w.writerows(rows)
        yield
    finally:
        for p in files:
            shutil.move(p + ".testbak", p)
        if os.path.exists(npz):
            os.remove(npz)


@contextlib.contextmanager
def _temp_kick_tables():
    """pulsed_kickers.csv / kicker_timing.csv / waveforms.csv / rf_modulation.csv — по выходе как были (не было
    файла — удаляется); новые файлы отсчётов tables/waveforms/ — удаляются."""
    import matrix_tracker as mt
    saved = []
    for n in ("pulsed_kickers.csv", "kicker_timing.csv", "waveforms.csv", "rf_modulation.csv"):
        p = os.path.join(mt.TB, n); had = os.path.exists(p)
        if had:
            shutil.copy2(p, p + ".testbak")
        saved.append((p, had))
    wdir = os.path.join(mt.TB, "waveforms")
    before = set(os.listdir(wdir)) if os.path.isdir(wdir) else None
    try:
        yield
    finally:
        for p, had in saved:
            if had:
                shutil.move(p + ".testbak", p)
            elif os.path.exists(p):
                os.remove(p)
        if os.path.isdir(wdir):
            for f in set(os.listdir(wdir)) - (before or set()):
                os.remove(os.path.join(wdir, f))
            if before is None and not os.listdir(wdir):
                os.rmdir(wdir)


# --- БД перенесена в архив: сверки читают workspace/tables → пропускаем, пока её нет ---
_TB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "workspace", "tables")
if not os.path.isdir(_TB):
    TestMatrixCoreRing.__unittest_skip__ = True
    TestMatrixCoreRing.__unittest_skip_why__ = "БД (workspace/tables) вынесена в SynchrotronSim_archive/legacy/db"


if __name__ == "__main__":
    unittest.main(verbosity=2)
