# -*- coding: utf-8 -*-
"""Регрессионные (юнит) тесты SynchrotronSim — защита от поломок при правках.

Запуск (из корня проекта):
    py -3.14 test_synchrotronsim.py            # все тесты, подробно
    py -3.14 -m unittest test_synchrotronsim   # то же через unittest
    py -3.14 test_synchrotronsim.py TestSymplecticity   # один класс

Идея: держим здесь тесты на КАЖДУЮ продакшн-программу. Прогнав файл, убеждаемся, что
изменение в одной части не сломало другую. Только ПРОДАКШН-код (не опытные скрипты, не legacy).

Покрытие:
  • matrix_tracker.py  — кик/матричное ядро (симплектичность, бит-в-бит с elegant, конвенции);
  • конвейер БД        — build_line, парсинг .lte (gated на загруженную БД);
  • traj_compare.py    — импорт;
  • C++ SynchrotronTracker.exe — наличие бинаря и smoke-прогон (gated).

Тесты ядра — на СЕКТОРНОМ режиме (бит-в-бит с elegant): SS_SECTOR=1 включается ДО импорта.
Без БД и без elegant (эталонные значения зашиты как golden из проверенных прогонов).
"""
import os, sys, math, json, unittest, importlib, warnings

warnings.filterwarnings("ignore", category=ResourceWarning)   # предсущ. утечки чтения в ядре — не цель тестов
os.environ["SS_SECTOR"] = "1"                    # секторный (симплектический) режим — ДО импорта matrix_tracker
try:
    sys.stdout.reconfigure(encoding="utf-8"); sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass
ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

import numpy as np
import matrix_tracker as mt
from _common import exe_name


# ------------------------------------------------------------------ фикстуры/утилиты
def make_magnet(kind, Leff, angle=0.0, k1=0.0, k2=0.0, k3=0.0, edge1=0.0, edge2=0.0, nsl=5,
                center=(0.0, 0.0, 0.0), yaw=0.0, pitch=0.0, roll=0.0, lf1=None, lf2=None):
    """Синтетический Magnet БЕЗ БД: физика прямо в mat_* (mat_B=−angle/(QP·L), mat_G=k1/QP, …).
    center/yaw/pitch/roll — положение и ориентация (для тестов рассогласования установки);
    на само тело они не влияют (тело в локальных θ0/k), но задают рамки fr_in/fr_out.
    lf1/lf2 — L_f торцов (фриндж HGAP/FINT); None ⇒ столбцов нет вовсе (как в старой БД)."""
    QP = mt.QP
    matB = -angle / (QP * Leff) if angle else 0.0
    cx, cy, cz = center
    insts = [dict(x=repr(float(cx)), y=repr(float(cy)), z=repr(float(cz)),
                  yaw=repr(float(yaw)), pitch=repr(float(pitch)), roll=repr(float(roll)),
                  device_type_id="TEST", instance_id="1",
                  eff_length=repr(float(Leff)), kind=kind, n_slices=str(nsl),
                  edge1=repr(float(edge1)), edge2=repr(float(edge2)),
                  mat_B=repr(matB), mat_G=repr(k1 / QP), mat_Gv=repr(k1 / QP),
                  mat_S=repr(k2 / QP), mat_O=repr(k3 / QP))]
    if lf1 is not None: insts[0]["lf1"] = repr(float(lf1))
    if lf2 is not None: insts[0]["lf2"] = repr(float(lf2))
    return mt.Magnet(insts, {}, {}, {}, {}, settings=mt.Settings())


# эталонные элементы кольца SILA (из .lte configuration_v1)
def dq1b():   return make_magnet("dq", 1.0, angle=0.0247680586728496, k1=-1.960219550894432,
                                 edge1=-0.0116800000099, edge2=-0.0116800000099)
def dl1a5():  return make_magnet("dipole", 0.4178302891796566, angle=0.0094691022946895,
                                 edge1=-0.01268495408, edge2=0.00307504592)
def qf1a():   return make_magnet("quad", 0.295, k1=2.462177415336321)
def qd2a():   return make_magnet("quad", 0.162, k1=-2.970346620956298)
def sd1a():   return make_magnet("sext", 0.166, k2=-136.1950802309929)


J4 = np.array([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]], float)


def jacobian4(fn, base, h=1e-7):
    """4×4 матрица ∂(x,px,y,py)_вых/∂(x,px,y,py)_вх конечными разностями вокруг base (6-вектор)."""
    M = np.zeros((4, 4))
    for j in range(4):
        sp = list(base); sp[j] += h
        sm = list(base); sm[j] -= h
        op = fn(tuple(sp)); om = fn(tuple(sm))
        for i in range(4):
            M[i, j] = (op[i] - om[i]) / (2 * h)
    return M


# ================================================================== 1. импорты
class TestImportsSmoke(unittest.TestCase):
    """Все продакшн-модули импортируются (ловит синтаксис и битые импорты)."""
    PROD = ["matrix_tracker", "track3", "traj_compare", "beam_injection", "bip_matrix",
            "ring_analysis", "ring_matrix", "ring_response", "elegant_diag",
            "lte_ring", "load_config", "lte_to_lattice", "assemble_lattice_configs",
            "build_matrix_db", "warmstart_ring", "lte_warmstart", "db_snapshot",
            "matrix_optimizer", "design_orbit"]

    def test_all_import(self):
        for mod in self.PROD:
            with self.subTest(module=mod):
                importlib.import_module(mod)


# ================================================================== 2. дрейф и координаты
class TestDrift(unittest.TestCase):
    """Точный дрейф matrix_tracker._drift."""

    def test_momentum_conserved(self):
        # p⊥² + p∥² = (1+δ)²: полный импульс сохраняется
        st = (1e-3, 0.5e-3, -0.4e-3, 0.3e-3, 0.0, 2e-3)
        x, px, y, py, t, d = mt._drift(st, 0.7)
        ps = math.sqrt((1 + d) ** 2 - px * px - py * py)
        self.assertAlmostEqual(px * px + py * py + ps * ps, (1 + d) ** 2, places=12)

    def test_roundtrip_identity(self):
        # дрейф(+L)·дрейф(−L) = тождество
        st = (2e-3, 0.6e-3, 1e-3, -0.2e-3, 0.0, 1e-3)
        back = mt._drift(mt._drift(st, 1.3), -1.3)
        for a, b in zip(st, back):
            self.assertAlmostEqual(a, b, places=12)


# ================================================================== 3. симплектичность
class TestSymplecticity(unittest.TestCase):
    """Мᵀ·J·M = J для тела каждого типа — необходимый признак корректного симплектического
    интегратора. Проверяет физику БЕЗ elegant. Линеаризуем вокруг НЕнулевой точки (иначе у
    секступоля/октуполя якобиан в 0 вырождается в дрейф)."""
    BASE = (0.8e-3, 0.2e-3, 0.5e-3, -0.15e-3, 0.0, 0.0)
    TOL = 1e-6

    def _check(self, m, base=None):
        M = jacobian4(m.body, base or self.BASE)
        err = float(np.max(np.abs(M.T @ J4 @ M - J4)))
        self.assertLess(err, self.TOL, f"нарушение симплектичности: max|MᵀJM−J|={err:.2e}")

    def test_dq_sector(self):    self._check(dq1b())
    def test_dipole_sector(self): self._check(dl1a5())
    def test_quad_focus(self):   self._check(qf1a())
    def test_quad_defocus(self): self._check(qd2a())
    def test_sextupole(self):    self._check(sd1a())
    def test_octupole(self):     self._check(make_magnet("oct", 0.09, k3=-13200.0))


# ================================================================== 4. бит-в-бит с elegant
class TestElegantGolden(unittest.TestCase):
    """Эталонные элементы воспроизводят выход elegant. Golden — из проверенных прогонов
    (см. сессию 2026-07-20, порт CSBEND/KQUAD). Ловит поломку физики интеграторов."""

    def test_dq1b_matches_elegant(self):
        # вход DQ1B (elegant): x=+0.015621мм, x'=+0.368903мрад → выход elegant: +0.543111мм, +0.853215мрад
        out = dq1b().body((0.015621e-3, 0.368903e-3, 0.0, 0.0, 0.0, 0.0))
        self.assertAlmostEqual(out[0] * 1e3, 0.543111, places=2,   # мм, допуск ~0.5мкм
                               msg="DQ1B: x не совпал с elegant")
        self.assertAlmostEqual(out[1] * 1e3, 0.853215, places=2,   # мрад, допуск ~0.5мкрад
                               msg="DQ1B: px не совпал с elegant")

    def test_reference_orbit_offset(self):
        # опорная (0 на входе) через DQ уводится НЕЛИНЕЙНОСТЬЮ на несколько мкм В ПЛЮС. Линейная карта
        # держала бы ~0, а старый (ошибочный) ρ0<0 давал МИНУС — guard ловит обе регрессии разом.
        off = dq1b().body((0.0, 0.0, 0.0, 0.0, 0.0, 0.0))[0] * 1e6   # мкм
        self.assertGreater(off, 5.0, f"опорная DQ не уводится (off={off:+.2f}мкм): линейн.карта или знак ρ0")


# ================================================================== 5. конвенции (guards на ГОТЧИ)
class TestConventions(unittest.TestCase):
    """Защита от возврата ошибок, которые мы уже ловили (см. память dq-symplectic-*)."""

    def test_dispersion_sign_positive(self):
        # ГОТЧА ρ0: дисперсия R16=∂x/∂δ у DQ должна быть ПОЛОЖИТЕЛЬНОЙ (+0.0145). При ρ0<0 была −.
        m = dq1b(); h = 1e-7
        op = m.body((0, 0, 0, 0, 0, h)); om = m.body((0, 0, 0, 0, 0, -h))
        R16 = (op[0] - om[0]) / (2 * h)
        self.assertGreater(R16, 0.01, f"дисперсия DQ отрицательна ({R16:+.4f}) — регресс знака ρ0")

    def test_default_nslices_is_5(self):
        # N срезов сектора = N_SLICES elegant (=5), не self.nsl из БД (=40)
        self.assertEqual(dq1b()._nsl_sector, 5)
        self.assertEqual(mt._SECTOR_NSLICES, 5)

    def test_dq_is_nonlinear(self):
        # симплектика ≠ линейная карта у DQ (>1мкм) — иначе кто-то откатил на линейную (регресс −8мкм)
        m = dq1b(); st = (0.5e-3, 0.0, 0.0, 0.0, 0.0, 0.0)
        lin = m._body_sector(st); sym = m._body_sector_symplectic(st)
        self.assertGreater(abs(sym[0] - lin[0]) * 1e6, 1.0,
                           "DQ симплектика ≈ линейная — потеряна нелинейность")


# ================================================================== 6. поле / Йошида
class TestRadiation(unittest.TestCase):
    """Распределённое синхротронное излучение (SS_SR): секторный диполь теряет энергию (δ↓);
    выключено (дефолт) — rad_coef=0, тело бит-в-бит без излучения (симплектика сохраняется)."""

    def _dipole(self, sr):
        old = os.environ.get("SS_SR")                       # SR читается в __init__ по env — строим при нужном флаге
        os.environ.setdefault("SS_DESIGN_MEV", "6000")      # проектная энергия СИЛА
        if sr:
            os.environ["SS_SR"] = "1"
        else:
            os.environ.pop("SS_SR", None)
        try:
            return make_magnet("dipole", 0.4178302891796566, angle=0.0094691022946895)
        finally:
            os.environ.pop("SS_SR", None) if old is None else os.environ.__setitem__("SS_SR", old)

    def test_sr_off_by_default(self):
        self.assertEqual(self._dipole(False).rad_coef, 0.0)   # без SS_SR радиации нет

    def test_sr_loses_energy(self):
        st = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)                 # осевая (проектная) частица
        d_off = self._dipole(False).body(st)[5]
        d_on = self._dipole(True).body(st)[5]
        self.assertEqual(d_off, 0.0)                        # без излучения энергия сохраняется
        self.assertLess(d_on, 0.0)                          # с излучением δ падает (потеря энергии)
        self.assertTrue(1e-9 < -d_on < 1e-5)                # порядок (2/3)r_e·γ³/ρ²·L ≈ 6.5e-7 на этот диполь

    def test_sr_preserves_angle(self):
        # радиация уносит импульс вдоль скорости: физ. угол QX/(1+δ) почти неизменен (энергия падает)
        st = (1e-3, 2e-4, 0.0, 0.0, 0.0, 0.0)
        so = self._dipole(False).body(st); sr = self._dipole(True).body(st)
        ang_off = so[1] / (1 + so[5]); ang_on = sr[1] / (1 + sr[5])
        self.assertAlmostEqual(ang_off, ang_on, delta=1e-8)   # угол сохранён с точностью до высших порядков
        self.assertLess(sr[5], 0.0)                            # энергия потеряна на излучение

    def test_radiation_table_rule(self):
        # ПРАВИЛО: строка опыта в radiation_params.csv → dict(энергия/ВЧ); нет строки → None (СИ выкл)
        r = mt.load_radiation(1)                               # реш.1 (СИЛА) — строка есть
        self.assertIsNotNone(r)
        self.assertIn("design_mev", r); self.assertGreater(r["design_mev"], 0)
        self.assertIsNone(mt.load_radiation(99999))           # несуществующий опыт → None
        self.assertIsNone(mt.load_radiation(None))            # без opt_id → None

    def test_rf_spec_types(self):
        # тип резонатора из radiation_params: none → None, ideal → "ideal", sine → dict параметров
        self.assertIsNone(mt.rf_spec(None))
        self.assertIsNone(mt.rf_spec({"rf": "none"}))
        self.assertEqual(mt.rf_spec({"rf": "ideal"}), "ideal")
        self.assertEqual(mt.ideal_delta("ideal"), 0.0)                         # пусто — проектная энергия
        si = mt.rf_spec({"rf": "ideal", "rf_ideal_energy_mev": 6006.0, "design_mev": 6000.0})
        self.assertEqual(si["type"], "ideal")
        self.assertAlmostEqual(mt.ideal_delta(si), 1e-3, places=15)            # δ = E/E_design − 1
        self.assertIsNone(mt.ideal_delta(None)); self.assertIsNone(mt.ideal_delta({"type": "sine"}))
        s = mt.rf_spec({"rf": "sine", "rf_voltage_mv": 8.0, "rf_harmonic": 1296, "rf_phase_deg": None,
                        "rf_freq_hz": None, "design_mev": 6000.0})
        self.assertEqual(s["type"], "sine"); self.assertEqual(s["harmonic"], 1296.0)
        self.assertIsNone(s["phase_deg"]); self.assertIsNone(s["freq_hz"])     # auto-фаза, f = h·c/L
        with self.assertRaises(SystemExit):
            mt.rf_spec({"rf": "sine"})                                         # sine без V/h — ошибка
        with self.assertRaises(SystemExit):
            mt.rf_spec({"rf": "klystron"})                                     # неизвестный тип
        r26 = mt.load_radiation(26)                                            # позиция БД: СИЛА-26, sine
        self.assertIsNotNone(r26); self.assertEqual(r26["rf"], "sine")
        self.assertEqual(mt.rf_spec(r26)["volt_mv"], 8.0)


class TestFieldYoshida(unittest.TestCase):
    """Строительные блоки симплектического интегратора."""

    def test_yoshida_fractions_sum(self):
        for order in (2, 4, 6):
            d, k = mt._yoshida(order)
            self.assertAlmostEqual(sum(d), 1.0, places=12, msg=f"Σdrift≠1 (order {order})")
            self.assertAlmostEqual(sum(k), 1.0, places=12, msg=f"Σkick≠1 (order {order})")

    def test_field_reference(self):
        # на опорной оси нормированное поле = чистый диполь: Fy=1, Fx=0
        Fx, Fy = mt._csbend_fields(0.0, 0.0, b1=0.0, b2=0.0, b3=0.0, b4=0.0, h=0.02)
        self.assertAlmostEqual(Fx, 0.0, places=12)
        self.assertAlmostEqual(Fy, 1.0, places=12)


# ================================================================== 7. рассогласование установки
class TestMisalignment(unittest.TestCase):
    """3D-ориентация frame(yaw,pitch,roll) + корректный стык луч-в-плоскости при рассогласовании.
    Инварианты дрейфа (прямая в глобале) держатся при ЛЮБОЙ ориентации — проверка БЕЗ elegant."""

    def _global(self, st, fr):
        """Глобальные (положение, единичное направление импульса) из локального состояния и рамки."""
        x, px, y, py, t, d = st; pt, ax, u, v = fr
        ps = math.sqrt((1 + d) ** 2 - px * px - py * py)
        return pt + x * u + y * v, (px * u + py * v + ps * ax) / (1 + d)

    # --- frame() ---
    def test_frame_yaw_backward_compat(self):
        # frame(yaw) без pitch/roll = прежняя формула (бит-в-бит)
        for yaw in (0.0, 0.1, -0.37):
            ax, u, v = mt.frame(yaw)
            np.testing.assert_allclose(ax, [math.cos(yaw), math.sin(yaw), 0.0], atol=1e-14)
            np.testing.assert_allclose(u, [-math.sin(yaw), math.cos(yaw), 0.0], atol=1e-14)
            np.testing.assert_allclose(v, [0.0, 0.0, 1.0], atol=1e-14)

    def test_frame_orthonormal_righthanded(self):
        # тройка ортонормирована и правая при любых yaw/pitch/roll
        for yaw, pitch, roll in [(0.1, 0.05, -0.03), (0.3, -0.2, 0.15), (-0.5, 0.4, 0.6)]:
            ax, u, v = mt.frame(yaw, pitch, roll)
            for a in (ax, u, v):
                self.assertAlmostEqual(np.linalg.norm(a), 1.0, places=12)
            self.assertAlmostEqual(float(ax @ u), 0.0, places=12)
            self.assertAlmostEqual(float(ax @ v), 0.0, places=12)
            self.assertAlmostEqual(float(u @ v), 0.0, places=12)
            np.testing.assert_allclose(np.cross(ax, u), v, atol=1e-12)   # правая: ось×uhat=vhat

    def test_pitch_roll_tilt_out_of_plane(self):
        ax, _, _ = mt.frame(0.0, 0.1, 0.0)
        self.assertAlmostEqual(abs(ax[2]), math.sin(0.1), places=12)     # pitch наклоняет ось по вертикали
        _, u, _ = mt.frame(0.0, 0.0, 0.1)
        self.assertAlmostEqual(abs(u[2]), math.sin(0.1), places=12)      # roll выводит uhat из горизонтали

    # --- луч-в-плоскость при рассогласовании ---
    def _check_junction(self, A, B, st):
        P_A, dA = self._global(st, A.fr_out)
        stB = mt.modified_drift(st, A, B)
        P_B, dB = self._global(stB, B.fr_in)
        self.assertLess(float(np.linalg.norm(dA - dB)), 1e-12, "дрейф изменил направление импульса")
        self.assertLess(float(np.linalg.norm(np.cross(P_B - P_A, dA))), 1e-9, "выход НЕ на луче из входа")
        self.assertLess(abs(float((P_B - B.fr_in[0]) @ B.fr_in[1])), 1e-9, "выход НЕ на плоскости входа B")
        return stB

    def test_raytoplane_connects_misaligned_dipole(self):
        # стык квадруполь → диполь при рассогласовании (yaw/pitch/roll + сдвиг): инварианты держатся
        A = make_magnet("quad", 0.2, k1=1.0, center=(-0.1, 0, 0))
        st = (0.4e-3, 0.7e-3, 0.2e-3, -0.1e-3, 0.0, 1e-3)
        cases = [(0, 0, 0, 0, 0, 0),                       # на месте
                 (0.005, 0, 0, 0.003, 0.002, 0),           # yaw + гор.сдвиг
                 (0, 0.004, 0, 0, 0, 0.001),               # pitch + верт.сдвиг
                 (0, 0, 0.02, 0.001, 0, 0),                # roll (крен)
                 (0.006, -0.003, 0.015, 0.002, -0.001, 0.0015)]  # всё сразу
        for yaw, pitch, roll, dx, dy, dz in cases:
            with self.subTest(yaw=yaw, pitch=pitch, roll=roll):
                B = make_magnet("dipole", 0.5, angle=0.02,
                                center=(2 + dx, dy, dz), yaw=yaw, pitch=pitch, roll=roll)
                self._check_junction(A, B, st)

    def test_transverse_shift_enters_off_center(self):
        # сдвиг диполя на Δ⊥ ⇒ опорный луч входит в B со смещением РОВНО −Δ (по гор. и по верт.)
        A = make_magnet("quad", 0.2, k1=1.0, center=(-0.1, 0, 0))
        st0 = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
        base = mt.modified_drift(st0, A, make_magnet("dipole", 0.5, angle=0.02, center=(2, 0, 0)))
        # горизонтальный сдвиг dy=+1мм (глоб Y ≡ uhat при yaw=0): Δx_local ≈ −Δ, с малым сцеплением
        # через наклонённую на θ0/2 входную грань (член ∼θ0²) — потому допуск ослаблен до ~мкм.
        sh = mt.modified_drift(st0, A, make_magnet("dipole", 0.5, angle=0.02, center=(2, 1e-3, 0)))
        self.assertAlmostEqual((sh[0] - base[0]) * 1e3, -1.0, places=3)   # ≈ −Δ
        # вертикальный сдвиг dz=+1мм (глоб Z ≡ vhat, грань по вертикали НЕ наклонена): Δy_local = −Δ точно
        sv = mt.modified_drift(st0, A, make_magnet("dipole", 0.5, angle=0.02, center=(2, 0, 1e-3)))
        self.assertAlmostEqual((sv[2] - base[2]) * 1e3, -1.0, places=6)   # ровно −Δ


# ================================================================== 8. конвейер БД (gated)
@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "БД (lattice_configs.csv) не загружена")
class TestDBPipeline(unittest.TestCase):
    """build_line на загруженной БД. Gated — БД гитигнорится, может быть не загружена."""

    def test_build_line_lattice1(self):
        eff, phys, coup, trans = mt.load_db()
        mags = mt.build_line(1, eff, phys, coup, trans)
        self.assertGreater(len(mags), 0, "решётка 1 пуста")
        kinds = {m.kind for m in mags}
        self.assertIn("dq", kinds); self.assertIn("dipole", kinds); self.assertIn("quad", kinds)


# ================================================================== 9. C++ диффурное ядро (gated)
class TestCppKernel(unittest.TestCase):
    """C++ SynchrotronTracker.exe (диффурное ядро). Наличие бинаря + smoke-прогон."""
    EXE = next((p for p in (os.path.join(ROOT, "build", exe_name("SynchrotronTracker")),
                            os.path.join(ROOT, "build", "Release", exe_name("SynchrotronTracker")))
                if os.path.exists(p)), None)   # .exe только на Windows; Release — раскладка MSVC

    def test_exe_built(self):
        self.assertIsNotNone(self.EXE, "SynchrotronTracker.exe не собран (cmake --build build)")

    @unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "experiments.csv")), "нет experiments.csv")
    def test_smoke_run(self):
        if self.EXE is None:
            self.skipTest("бинарь не собран")
        import subprocess
        r = subprocess.run([self.EXE, "1"], cwd=ROOT, capture_output=True,
                           text=True, encoding="utf-8", errors="replace", timeout=300)
        self.assertEqual(r.returncode, 0, f"exe упал: {(r.stderr or r.stdout)[-400:]}")


# ================================================================== 10. Локальный экспорт .npz (анализатор)
class TestLocalNpz(unittest.TestCase):
    """write_local_npz ↔ read_local_npz round-trip: формат локальных координат для traj_analyzer."""

    def test_npz_roundtrip(self):
        import matrix_traj_export as mte, tempfile
        loc = [np.arange(8 * 3, dtype=float).reshape(3, 8), np.arange(8 * 2, dtype=float).reshape(2, 8) + 100]
        glo = [np.arange(3 * 3, dtype=float).reshape(3, 3), np.arange(3 * 2, dtype=float).reshape(2, 3) + 50]
        r = dict(locals=loc, globals=glo, surv_turns=[4, 2], n_turns=4,
                 elem_names=["плоскость инжекции", "A", "B"], closed=True, ring_len=123.4, lattice=1, group=2)
        with tempfile.TemporaryDirectory() as td:
            p = os.path.join(td, "loc.npz")
            mte.write_local_npz(p, r)
            d = mte.read_local_npz(p)
        self.assertEqual(len(d["parts"]), 2)
        self.assertEqual(len(d["parts"][0]["S"]), 3)
        self.assertEqual(len(d["parts"][1]["S"]), 2)
        self.assertEqual(d["n_turns"], 4)
        self.assertTrue(d["parts"][0]["survived"])          # surv_turns 4 >= n_turns 4
        self.assertFalse(d["parts"][1]["survived"])         # surv_turns 2 < 4
        self.assertAlmostEqual(d["ring_len"], 123.4)
        self.assertEqual(d["elem_names"], r["elem_names"])
        np.testing.assert_allclose(d["parts"][1]["x"], loc[1][:, 1])    # колонка x = столбец 1 записи
        np.testing.assert_allclose(d["parts"][0]["Z"], glo[0][:, 2])    # глоб. Z сохранён


class TestCouplingTable(unittest.TestCase):
    """Таблица БД coupling_matrices: формат прямых/обратных строк, реконструкция M·M⁺≈I, PM (fixed), UPSERT."""

    def test_matrix_table_roundtrip(self):
        import element_compare as ec
        M = np.array([[1.0, 2.0], [0.5, 3.0]])
        m = dict(name="T", kind="quad", outputs=["G", "S"], labels=["I1", "I2"], L=0.3, M=M,
                 imax=10.0, i_op=2.0, r2=0.99)
        rows = ec._matrix_table_rows(m)
        fw = {(r[5], r[6]): float(r[7]) for r in rows if r[4] == "forward"}
        Mr = np.array([[fw[(o, i)] for i in ("I1", "I2")] for o in ("G", "S")])
        np.testing.assert_allclose(Mr, M)                                   # forward восстанавливает M
        inv = {(r[5], r[6]): float(r[7]) for r in rows if r[4] == "inverse"}
        Mir = np.array([[inv[(w, o)] for o in ("G", "S")] for w in ("I1", "I2")])
        np.testing.assert_allclose(M @ Mir, np.eye(2), atol=1e-9)           # M·M⁺ ≈ I

    def test_pm_fixed_rows(self):
        import element_compare as ec
        rows = ec._matrix_table_rows(dict(name="DP", kind="dipole", outputs=["B", "G"], labels=["I"],
                                          L=0.4, pm=True, fixed={"B": 1e-4, "G": 2e-5}))
        self.assertTrue(all(r[4] == "fixed" for r in rows))
        self.assertEqual({r[5] for r in rows}, {"B", "G"})

    def test_upsert_preserves_others(self):
        import element_compare as ec, tempfile, csv as _csv
        row = lambda el: [el, "quad", "1", "1", "forward", "G", "I", "1.0", "coef/A", "0.3", "2.0", "10.0", "0.99"]
        old = ec.TB
        with tempfile.TemporaryDirectory() as td:
            ec.TB = td
            try:
                ec.upsert_coupling_table({"A": [row("A")], "B": [row("B")]})
                ec.upsert_coupling_table({"A": [row("A")[:2] + ["upd"] + row("A")[3:]]})   # обновить ТОЛЬКО A
                with open(os.path.join(td, ec.COUPLING_TABLE), encoding="utf-8") as f:
                    rr = list(_csv.reader(f, delimiter=";"))[1:]
                els = [r[0] for r in rr if r]
                self.assertEqual(els.count("B"), 1)                         # чужой B не тронут
                self.assertEqual(els.count("A"), 1)                         # A заменён, не продублирован
                self.assertIn("upd", [c for r in rr for c in r])            # новое значение A записано
            finally:
                ec.TB = old


class TestDesignCurrents(unittest.TestCase):
    """design_currents.py: разбор таблицы матриц, сопоставление обмоток с устройствами решётки, решение."""

    def test_label_and_base_mapping(self):
        """Имя элемента таблицы связи и device_type_id решётки должны сходиться к ОДНОЙ базе."""
        import design_currents as dc
        self.assertEqual(dc._base_name("SP_I1_1A_L166"), "SP_1A_L166")
        self.assertEqual(dc._base_name("DQ_I2_1A_L400"), dc._base_name("DQ_I1_1A_L400"))   # имя главной обмотки
        self.assertEqual(dc._base_name("corrector_c1_100A_L100"), "corrector_100A_L100")
        self.assertEqual(dc._winding_label("SP_I2_1A_L166"), "I2")
        self.assertEqual(dc._winding_label("corrector_main_100A_L100"), "main")
        self.assertEqual(dc._winding_label("OP_1A_L90"), "I")
        self.assertEqual(dc._norm_label("I_c1"), "c1")          # в таблице токи названы I_c1/I_main
        self.assertEqual(dc._norm_label("I1"), "I1")

    def test_attach_devices(self):
        """Обмотки восстанавливаются по базе+метке, а не обратным разбором имени.

        Отдельно проверяется вариант модели (`_sext` — DQ с секступольным киком): физический магнит и
        его обмотки те же, поэтому пометка варианта не должна мешать найти устройства.
        """
        import design_currents as dc
        lcrow = {d: {} for d in ("DQ_I1_1A_L400", "DQ_I2_1A_L400", "DQ_I3_1A_L400",
                                 "corrector_c1_100A_L100", "corrector_main_100A_L100")}
        mats = [dict(name="DQ_I1_1A_L400", kind="dq", pm=False, labels=["I1", "I2", "I3"]),
                dict(name="DQ_I1_1A_L400_sext", kind="dq", pm=False, labels=["I1", "I2", "I3"]),
                dict(name="corrector_100A_L100", kind="kicker", pm=False, labels=["I_c1", "I_main"])]
        dc.attach_devices(mats, lcrow)
        dq = ["DQ_I1_1A_L400", "DQ_I2_1A_L400", "DQ_I3_1A_L400"]
        self.assertEqual(mats[0]["devs"], dq)
        self.assertEqual(mats[1]["devs"], dq, "вариант _sext — тот же магнит, те же обмотки")
        self.assertEqual(mats[2]["devs"], ["corrector_c1_100A_L100", "corrector_main_100A_L100"])

    def test_load_coupling_roundtrip(self):
        """Прямые строки таблицы собираются обратно в матрицу; PM даёт ветку fixed."""
        import design_currents as dc, tempfile, csv as _csv
        hdr = ["element", "kind", "n_windings", "n_moments", "direction", "out_label", "in_label",
               "value", "units", "eff_length", "i_op", "imax", "r2"]
        rows = [["T", "sext", "2", "1", "forward", "S", "I1", "3.0", "coef/A", "0.2", "1.0", "5.0", "0.99"],
                ["T", "sext", "2", "1", "forward", "S", "I2", "0.5", "coef/A", "0.2", "1.0", "5.0", "0.99"],
                ["P", "dipole", "0", "1", "fixed", "B", "-", "-1e-4", "coef", "0.4", "-", "-", "-"]]
        with tempfile.TemporaryDirectory() as td:
            with open(os.path.join(td, dc.COUPLING_TABLE), "w", encoding="utf-8", newline="") as f:
                w = _csv.writer(f, delimiter=";")
                w.writerow(hdr); w.writerows(rows)
            mats = {m["name"]: m for m in dc.load_coupling(td)}
        self.assertEqual(mats["T"]["labels"], ["I1", "I2"])
        np.testing.assert_allclose(mats["T"]["M"], [[3.0, 0.5]])
        self.assertTrue(mats["P"]["pm"])
        self.assertAlmostEqual(mats["P"]["fixed"]["B"], -1e-4)

    @staticmethod
    def _mini_db(td):
        """Мини-база: матрица одного квадруполя + его строки в hardware_library и lattice_configs."""
        import csv as _csv
        import design_currents as dc

        def put(name, header, rows):
            with open(os.path.join(td, name), "w", encoding="utf-8", newline="") as f:
                w = _csv.writer(f, delimiter=";")
                w.writerow(header); w.writerows(rows)

        put(dc.COUPLING_TABLE,
            ["element", "kind", "n_windings", "n_moments", "direction", "out_label", "in_label",
             "value", "units", "eff_length", "i_op", "imax", "r2"],
            [["QP_X", "quad", "1", "1", "forward", "G", "I", "2.0", "coef/A", "0.3", "1.0", "9.0", "0.99"]])
        put("hardware_library.csv",
            ["device_type_id", "map_bin_path", "nominal_arg", "use_symmetry", "field_direction",
             "correct_coeff", "rot_x_deg", "rot_y_deg", "rot_z_deg", "turns_per_coil"],
            [["QP_X", "QP_X.bin", "100", "1", "1", "1", "0", "0", "0", "85"]])
        put("lattice_configs.csv",
            ["lattice_id", "device_type_id", "eff_length", "kind"], [["1", "QP_X", "0.3", "quad"]])

    def _patch(self, td, name, col, value):
        """Заменить значение в единственной строке таблицы мини-базы."""
        import csv as _csv
        p = os.path.join(td, name)
        with open(p, encoding="utf-8") as f:
            rows = list(_csv.reader(f, delimiter=";"))
        rows[1][rows[0].index(col)] = value
        with open(p, "w", encoding="utf-8", newline="") as f:
            _csv.writer(f, delimiter=";").writerows(rows)

    def test_staleness_uses_input_fingerprint(self):
        """Устаревание определяется по САМИМ входным данным, а не по дате файла.

        Дата ненадёжна: element_compare переписывает lattice_configs по ходу работы (временные и
        демо-конфигурации), и таблица оказывалась «старее» своих входов сразу после честной пересборки.
        """
        import design_currents as dc, tempfile
        with tempfile.TemporaryDirectory() as td:
            self._mini_db(td)
            self.assertIn("нет отпечатка", dc.staleness(td))          # снято прежней версией — не проверить

            dc.write_stamps(dc.current_hashes(td), td)                # как после честного измерения
            self.assertEqual(dc.staleness(td), "", "свежие матрицы не должны помечаться устаревшими")

            self._patch(td, "hardware_library.csv", "rot_z_deg", "180")   # развернули магнит — знак G меняется
            msg = dc.staleness(td)
            self.assertIn("устарели 1 из 1", msg)
            self.assertIn("QP_X", msg)

            self._patch(td, "hardware_library.csv", "rot_z_deg", "0")
            self._patch(td, "hardware_library.csv", "turns_per_coil", "42")  # витки матрицу НЕ меняют
            self.assertEqual(dc.staleness(td), "", "смена витков не должна помечать матрицу устаревшей")

            self._patch(td, "lattice_configs.csv", "eff_length", "0.4")      # геометрия — меняет
            self.assertIn("устарели", dc.staleness(td))


class TestReportPortability(unittest.TestCase):
    """Отчёт .docx собирается без Microsoft Office; формулы деградируют, а не роняют сборку."""

    def test_formula_falls_back_to_text(self):
        """Нет XSL Office (обычное дело вне Windows) ⇒ формула идёт текстом, исключения нет."""
        import latex2omml as lo
        from docx import Document
        old_xsl, old_tr, old_warn = lo._XSL, lo._transform, lo._warned
        lo._XSL, lo._transform, lo._warned = os.path.join(ROOT, "нет-такого.xsl"), None, True
        try:
            self.assertFalse(lo.available())
            p = Document().add_paragraph("Формула: ")
            lo.add_formula(p, r"\theta_0 = QP \cdot B \cdot L")          # не должно бросить
            self.assertIn("theta_0", p.text, "формула должна остаться в тексте абзаца")
        finally:
            lo._XSL, lo._transform, lo._warned = old_xsl, old_tr, old_warn

    def test_native_formula_when_xsl_present(self):
        """Есть XSL ⇒ вставляется НАТИВНЫЙ OMML-узел, а не текст."""
        import latex2omml as lo
        if not lo.available():
            self.skipTest("XSL Office недоступен на этой машине")
        from docx import Document
        p = Document().add_paragraph("Формула: ")
        lo.add_formula(p, r"k_1 = QP \cdot G")
        self.assertEqual(len([e for e in p._p if "oMath" in e.tag]), 1)
        self.assertEqual(p.text, "Формула: ", "нативная формула не должна дублироваться текстом")

    def test_convert_reports_missing_libreoffice(self):
        """Без LibreOffice конвертация даёт ВНЯТНУЮ ошибку, а не падение по месту вызова."""
        import office_convert as oc
        self.assertIn("odt", oc.FORMATS)
        with self.assertRaises(ValueError):                              # неизвестный формат
            oc.convert(__file__, to="xyz")
        old = oc.soffice
        oc.soffice = lambda: None
        try:
            with self.assertRaises(FileNotFoundError) as e:
                oc.convert(__file__, to="odt")
            self.assertIn("LibreOffice", str(e.exception))
        finally:
            oc.soffice = old


class TestGuiShell(unittest.TestCase):
    """Оболочка: модули импортируются, команды собираются правильно (без запуска Qt-приложения)."""

    def test_command_builders(self):
        from gui.runner import exe_job, py_job
        j = py_job("трек", "track3.py", "--mode", "kick-phys", "--exp", 1)
        self.assertTrue(j.argv[1].endswith("track3.py"))
        self.assertEqual(j.argv[2:], ["--mode", "kick-phys", "--exp", "1"])   # числа приводятся к строкам
        self.assertEqual(py_job("t", "s.py", "--a", None, "--b").argv[2:], ["--a", "--b"])  # None опускается
        self.assertTrue(exe_job("кик", "MatrixTracker", "--track", 1, 10).argv[0].endswith(
            "MatrixTracker.exe" if sys.platform == "win32" else "MatrixTracker"))

    def test_interrupted_run_recovers_tables(self):
        """Убитый на полпути прогон не должен оставлять базу испорченной.

        element_compare временно правит 4 таблицы и возвращает их в конце; при убийстве процесса
        (кнопка «Остановить», закрытие окна) возврат не отрабатывает. Метка прогона, пережившая
        процесс, означает прерывание — следующий старт обязан вернуть таблицы из копии.
        """
        import element_compare as ec
        import shutil
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            old_tb, old_guard, old_mark = ec.TB, ec.GUARD_DIR, ec.GUARD_MARK
            ec.TB = td
            ec.GUARD_DIR = os.path.join(td, "_cmp_backup")
            ec.GUARD_MARK = os.path.join(ec.GUARD_DIR, "in_progress")
            try:
                for f in ec.CSV4:                                   # исходное состояние таблиц
                    with open(os.path.join(td, f), "w", encoding="utf-8") as fh:
                        fh.write("a;b;kind\n1;2;quad\n")
                ec.guard_tables()
                self.assertTrue(os.path.exists(ec.GUARD_MARK), "метка прогона должна быть выставлена")
                with open(os.path.join(td, ec.CSV4[0]), "w", encoding="utf-8") as fh:
                    fh.write("a;b\n1;2\n")                          # рабочее состояние: часть столбцов потеряна
                self.assertEqual(ec.recover_tables(), ec.CSV4)      # следующий старт возвращает всё
                self.assertEqual(open(os.path.join(td, ec.CSV4[0]), encoding="utf-8").read(),
                                 "a;b;kind\n1;2;quad\n")
                self.assertFalse(os.path.exists(ec.GUARD_MARK), "после восстановления метки быть не должно")
                ec.guard_tables()
                ec.release_tables()                                 # штатное завершение — метка снята
                self.assertEqual(ec.recover_tables(), [], "без метки восстанавливать нечего")
            finally:
                ec.TB, ec.GUARD_DIR, ec.GUARD_MARK = old_tb, old_guard, old_mark

    def test_discover_projects_from_db(self):
        """Решётки из базы должны предлагаться проектами — иначе при первом запуске список пуст."""
        from gui import projects as pr
        found = pr.discover_projects()
        lats = {p.lattice for p in found}
        in_db = {lid for lid, n in pr.lattices_in_db().items() if n >= pr.MIN_ELEMENTS}
        self.assertEqual(lats, in_db, "предложены не все содержательные решётки базы")
        self.assertTrue(all(p.exp and p.group for p in found), "у проекта должны быть опыт и пучок")
        known = [p for p in found if p.lattice == min(lats)]                   # уже заведённые — не дублируем
        self.assertNotIn(min(lats), {p.lattice for p in pr.discover_projects(known)})

    def test_sub_lattice_label(self):
        """Подпись суб-решётки берётся из её описания и режется по смыслу, а не по символу."""
        from gui.projects import _short
        self.assertEqual(_short("Конфигурация 3 = SP1: 1 стандартный SP + начало SP2 (gid 1..79)"),
                         "Конфигурация 3 = SP1")
        self.assertEqual(_short("Короткое"), "Короткое")
        self.assertTrue(_short("слово " * 40).endswith("…"))

    def test_numeric_sort_key(self):
        """Сортировка таблиц по клику: числа сравниваются как числа (иначе «16» встаёт перед «2»)."""
        from gui.csvtable import NumericSortProxy as P
        self.assertEqual(P._num("16"), 16.0)
        self.assertEqual(P._num("1.00E-11"), 1e-11)
        self.assertEqual(P._num("-3,5"), -3.5)                # запятая-десятичная тоже читается
        self.assertIsNone(P._num("QP_L_1A_L295"))
        self.assertIsNone(P._num(""))

    def test_csv_roundtrip_preserves_format(self):
        """Правка таблицы не меняет разделитель, кодировку, состав столбцов и переводы строк (CRLF)."""
        from pathlib import Path
        from gui.csvtable import read_csv, write_csv
        import gui.paths as gp
        import tempfile
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "t.csv"
            p.write_bytes("a;b\r\n1.5;2\r\n".encode("utf-8-sig"))
            hdr, rows, enc = read_csv(p)
            self.assertEqual((hdr, rows, enc), (["a", "b"], [["1.5", "2"]], "utf-8-sig"))
            rows[0][0] = "9.75"
            old_tables = gp.TABLES
            gp.TABLES = Path(td)                                      # бэкап пишется рядом, не в БД проекта
            try:
                bak = write_csv(p, hdr, rows, enc)
            finally:
                gp.TABLES = old_tables
            self.assertEqual(p.read_bytes(), "a;b\r\n9.75;2\r\n".encode("utf-8-sig"))   # формат сохранён
            self.assertTrue(bak.exists(), "прежняя версия таблицы должна уходить в резервную копию")

            lf = Path(td) / "lf.csv"                              # таблица с LF не должна стать CRLF
            lf.write_bytes(b"a;b\n1;2\n")
            hdr, rows, enc = read_csv(lf)
            gp.TABLES = Path(td)
            try:
                write_csv(lf, hdr, rows, enc)
            finally:
                gp.TABLES = old_tables
            self.assertEqual(lf.read_bytes(), b"a;b\n1;2\n", "переводы строк исходного файла сохраняются")


class TestMecSigma(unittest.TestCase):
    """МЭС-σ: записанные веса, round-trip таблицы и ЗАКРЕПЛЁННАЯ точность по кику.

    Точность фиксируется рубежами, а не точными числами: карты и реестр могут пополняться, но
    ухудшение модели должно ронять тест.

    Метрика — расхождение ПО КИКУ (сумма модулей разностей к сумме модулей измеренного). Раньше
    здесь стояла ошибка ТОКА |λ−1|: она строже по кику, потому что в насыщении отклик пологий. Но
    как только набор пополнился картами НА ПОЛКЕ (2026-09-07, корректор), метрика тока там
    выродилась: на плоском участке d(ток)/d(кик) → ∞, и промах по кику в 5.7% давал 246% по току
    при полном охвате. Это свойство метрики, а не модели. Ошибка по кику ограничена и осмысленна на
    всём диапазоне, поэтому рубежи закреплены по ней. Охват (сколько карт модель ДОСТАЁТ по току)
    оставлен отдельным рубежом MISS — он ловит занижение полки, которое метрика кика не видит."""

    # (одиночные, КОМБИНАЦИИ), % ошибки тока. Пороги ПРИВЯЗАНЫ К НАБОРУ КАРТ: когда набор растёт,
    # числа могут законно ухудшиться — прежние были получены на данных, которых едва хватало на
    # число свободных параметров, и модель их почти интерполировала. Так и вышло 2026-09-04, когда
    # библиотека выросла со 109 карт до 154: у DQ (23→39 карт) комбинации по диполю ушли с 22.2%
    # до 29.9%, по квадруполю с 5.7% до 6.9%. Это не регресс кода, а исчезновение самообмана,
    # поэтому пороги подняты. Ужесточать их обратно можно только вслед за РЕАЛЬНЫМ улучшением
    # модели, а не ради зелёного теста.
    #   2026-09-05: то же самое повторилось у корректора. Его набор вырос с 37 карт до 56, из них
    # комбинаций стало 33 вместо 14, и ошибка тока по комбинациям ушла с 2.7% до 5.8%. Порог 3.5%
    # держался на четырнадцати комбинациях — их было меньше, чем весов, и модель их подгоняла
    # почти точно. Новое число получено на вдвое большем наборе и потому честнее прежнего.
    #   2026-09-07: набор корректора вырос с 56 до 84 карт (сняты колено, полка и скошенный
    # квадруполь). Рубежи по кику переставлены под новый набор с запасом ~30%. Числа честнее
    # прежних: добавлены трудные точки в колене и за краем, где модель работает хуже всего.
    # (одиночные, КОМБИНАЦИИ), % расхождения ПО КИКУ.
    #   2026-09-14: корректор отсюда УБРАН. Это тонкий прибор, штатно работающий при малых токах
    # (номинал 2 А) и насыщения не достигающий, поэтому модель насыщения для него не нужна: его
    # связь «ток → кик» — линейная матрица по картам рабочей области, её точность закреплена в
    # TestLinearCorrector. Карты корректора за рабочей областью из набора выведены.
    LIMITS = {("DQ", 1): (2.5, 3.0), ("DQ", 2): (2.5, 2.0), ("DQ", 3): (2.5, 6.0)}

    # Предельное число НЕДОСТИЖИМЫХ карт (одиночные, комбинации): карты, на которых модель не
    # дотягивается до измеренного кика ни при каком токе. Зафиксировано по состоянию на 2026-09-07.
    #   У корректора недостижима ПОЛОВИНА одиночных карт (11 из 23) и две трети комбинаций: во
    # всех случаях модель не дотягивается до измеренного кика даже при токе ×50, то есть её полка
    # ниже измеренной. Это настоящий изъян модели на верхних токах, а не настройка решателя.
    # Числа ниже — фиксация текущего положения, чтобы оно не ухудшалось незаметно; уменьшать их
    # надо вслед за исправлением полки.
    #   2026-09-07: сечение собственной утечки корректора поднято 0.002 → 0.05 кв.м. Разбор
    # показал, что после упрощения графа модель упиралась в потолок железа: воздушные пути — это
    # то, чем кик продолжает расти ПОСЛЕ насыщения, и слишком малая утечка эту роль не играла.
    # Охват вырос с 12/23 до 18/23 у диполя и с 12/23 до 18-20/23 у квадруполя и секступоля.
    #   Утечки катушки ПОЛЮСА и катушки ЯРМА разведены в разные классы: длины у них разные (0.17 и
    # 0.141 м), а при одном классе проницаемость класса записывалась по последней ветви и одна и
    # та же применялась ко всем шести. Прежний охват 20/23 был этой склейкой и завышен.
    #   2026-09-07: на обновлённом наборе (84 карты) полка теперь ДОСТИГАЕТСЯ почти везде на
    # одиночных (miss 1-2 из 47), а на комбинациях недостижимость держится (15-20 из 37) — там
    # много точек на полке, ниже которых садится модель. Это тот же изъян полки, теперь на большем
    # наборе; пороги фиксируют его, не пряча.
    #   2026-09-14: корректор убран вместе с LIMITS (см. выше).
    MISS = {("DQ", 1): (4, 0), ("DQ", 2): (0, 0), ("DQ", 3): (4, 0)}

    def _models(self):
        import mec_sigma as ms
        if not os.path.exists(ms.WEIGHTS):
            self.skipTest("нет таблицы весов — запустите mec_sigma.py --fit")
        return ms, ms.load()

    def test_weights_table_roundtrip(self):
        ms, M = self._models()
        self.assertEqual(set(M), set(ms.MODELS))
        for (el, order), (cir, w) in M.items():
            # длина вектора весов = 2 x число кик-классов ПОСЛЕ разделения по столбцу
            self.assertEqual(len(w), 2 * len(ms.kick_names(cir)))
            self.assertTrue(np.all(np.isfinite(w)))

    def test_zero_current_gives_zero_kick(self):
        """Точное физическое условие: без тока нет кика. Модель обязана его выполнять тождественно."""
        ms, M = self._models()
        for el, order in M:
            cir = M[(el, order)][0]
            k = ms.kick(el, order, {w: 0.0 for w in cir.coil_branches}, M)
            self.assertLess(abs(k), 1e-30)

    def test_kick_accuracy_holds(self):
        ms, M = self._models()
        import branch_network as bn
        for key, (lim_s, lim_c) in self.LIMITS.items():
            el, order = key
            cir, w = M[key]
            maps = bn.read_maps(el, order)
            for lbl, lim in (("одиночные", lim_s), ("комбинации", lim_c)):
                grp = [t for t in maps if (len(t[0]) == 1) == (lbl == "одиночные")]
                # Расхождение по кику: сумма модулей разностей к сумме модулей измеренного.
                num = sum(abs(complex(ms.basis(cir, c) @ w) - m) for c, m, _, _ in grp)
                den = sum(abs(m) for c, m, _, _ in grp)
                val = 100 * num / den if den else float("inf")
                self.assertLess(val, lim, f"{el} n={order} {lbl}: по кику {val:.1f}% (порог {lim})")

    def test_kick_reach_coverage(self):
        """Охват: сколько карт модель ДОСТАЁТ по току. Ловит занижение полки, которого метрика
        кика не видит (там модель мажет на проценты, а по току недобирает в разы)."""
        ms, M = self._models()
        import branch_network as bn
        for key, miss_lim in self.MISS.items():
            el, order = key
            maps = bn.read_maps(el, order)
            for j, lbl in ((0, "одиночные"), (1, "комбинации")):
                grp = [t for t in maps if (len(t[0]) == 1) == (lbl == "одиночные")]
                _, miss = ms.current_errors(el, order, grp, M)
                self.assertLessEqual(miss, miss_lim[j],
                                     f"{el} n={order} {lbl}: недостижимых {miss} из {len(grp)}")



class TestSaturationSolve(unittest.TestCase):
    """Единый решатель насыщения: таблица параметров и цикл прямая↔обратная задача."""

    def _tool(self):
        if not os.path.exists(os.path.join("workspace", "tables", "saturation_models.csv")):
            self.skipTest("нет saturation_models.csv — запустите build_saturation_models.py")
        import saturation_solve as ss
        return ss

    def test_models_table_covers_electromagnets(self):
        ss = self._tool()
        M = ss._models()
        for el in ("QP_sh", "QP_L", "SP", "OP", "DQ", "corrector"):
            self.assertIn(el, M, f"нет модели насыщения для {el}")

    def test_single_roundtrip(self):
        """Однообмоточный: ток → g → ток восстанавливается."""
        ss = self._tool()
        for el in ("QP_sh", "QP_L", "OP"):
            sym = ss._models()[el]["coefficient"]
            g = ss.forward(el, {"I1": 55.0})[sym][0]
            back = ss.inverse(el, {sym: g})
            self.assertAlmostEqual(next(iter(back.values())), 55.0, delta=0.5,
                                   msg=f"{el}: обратная задача не вернула ток")

    def test_dq_length_variant_same_coefficient(self):
        """Физкоэффициент длинонезависим: у исполнений g одинаков, интеграл разный."""
        ss = self._tool()
        g_base = ss.forward("DQ", {"I1": 100.0, "I2": 0.0, "I3": 0.0})["G"][0]
        g_l400 = ss.forward("DQ", {"I1": 100.0, "I2": 0.0, "I3": 0.0},
                            device="DQ_I1_1A_L400")["G"][0]
        self.assertAlmostEqual(g_base, g_l400, delta=1e-9)

    def test_dq_inverse_forward_consistent(self):
        """Многообмоточный: обратная задача под цель, прямая её воспроизводит."""
        ss = self._tool()
        cur = ss.inverse("DQ", {"B": 0.26, "G": -31.0}, fixed={"I3": 0.0})
        res = ss.forward("DQ", cur)
        self.assertAlmostEqual(res["B"][0], 0.26, delta=0.01)
        self.assertAlmostEqual(res["G"][0], -31.0, delta=0.5)



class TestLinearCorrector(unittest.TestCase):
    """Корректор: линейная матрица «ток → кик» в рабочей области и её закреплённая точность.

    Матрица подогнана только по одиночным картам; комбинации в подгонку не входят и проверяют
    суперпозицию. Метрика — расхождение по кику Σ|Δ|/Σ|изм| по порядку, нормальная и скошенная
    часть вместе. Пороги 2026-09-14 с запасом ~30% над достигнутым (одиночные / комбинации):
    B 1.00/1.07%, G 1.21/2.69%, S 1.55/5.40% на 30 одиночных и 15 комбинациях при токах до 2.5 А.
    Комбинации секступоля хуже прочих: секступоль у корректора мал и в комбинациях частично гасится."""

    LIMITS = {(1, "одиночные"): 1.3, (1, "комбинации"): 1.5,
              (2, "одиночные"): 1.6, (2, "комбинации"): 3.5,
              (3, "одиночные"): 2.0, (3, "комбинации"): 7.0}

    def _lc(self):
        if not os.path.exists(os.path.join("workspace", "tables", "linear_coupling.csv")):
            self.skipTest("нет linear_coupling.csv — запустите linear_coupling.py corrector")
        import linear_coupling as lc
        return lc

    def test_matrix_complete(self):
        """Шесть выходов (восемь — с октуполем после подгонки по 4-й гармонике) на пять обмоток, числа конечны,
        скошенные у main запрещены симметрией."""
        lc = self._lc()
        K = lc.load("corrector")
        self.assertTrue({"B", "Bv", "G", "Gv", "S", "Sv"} <= set(K) <= {"B", "Bv", "G", "Gv", "S", "Sv", "O", "Ov"})
        for sym, row in K.items():
            self.assertEqual(set(row), {"c1", "c2", "c3", "c4", "main"}, sym)
            self.assertTrue(all(np.isfinite(v) for v in row.values()), sym)
        for sym in ("Bv", "Gv", "Sv", "Ov"):
            if sym in K:
                self.assertEqual(K[sym]["main"], 0.0, f"{sym}: main не создаёт скошенных компонент")

    def test_accuracy_holds(self):
        lc = self._lc()
        acc = lc.accuracy("corrector")
        for key, lim in self.LIMITS.items():
            self.assertIn(key, acc, f"нет карт группы {key}")
            val, n = acc[key]
            self.assertLess(val, lim, f"порядок {key[0]} {key[1]}: {val:.2f}% (порог {lim}, {n} карт)")

    def test_solver_roundtrip(self):
        """Через единый решатель: токи → физкоэффициенты → токи (пять целей на пять обмоток)."""
        self._lc()
        import saturation_solve as ss
        cur = {"c1": 1.2, "c2": -0.7, "c3": 0.4, "c4": 1.5, "main": 0.9}
        fwd = ss.forward("corrector", cur)
        back = ss.inverse("corrector", {k: fwd[k][0] for k in ("B", "Bv", "G", "Gv", "S")})
        for w, v in cur.items():
            self.assertAlmostEqual(back[w], v, delta=1e-6, msg=w)


class TestRingAnalysis(unittest.TestCase):
    """Алгоритмы ring_analysis (сверка с elegant) на синтетических отображениях с известным ответом — без БД."""

    @classmethod
    def setUpClass(cls):
        import ring_analysis as ra
        cls.ra = ra

    @staticmethod
    def _rot(beta, alpha, nu):
        mu = 2 * math.pi * nu; c, s = math.cos(mu), math.sin(mu)
        return np.array([[c + alpha * s, beta * s], [-(1 + alpha * alpha) / beta * s, c - alpha * s]])

    class _MapRing:
        """Трекер-заглушка: одно и то же нелинейное отображение за оборот (интерфейс Ring.track)."""
        def __init__(self, f):
            self.f = f

        def track(self, states, n_turns=1):
            out = []
            for st in states:
                z = np.asarray(st, float)
                for _ in range(n_turns):
                    z = self.f(z)
                out.append(z)
            return np.array(out)

    def _coupled(self, nx, ny, th):
        """Блочная матрица оборота (βx 9, αx 0.7; βy 3, αy −0.4), повёрнутая симплектическим поворотом x–y на θ:
        собственные частоты = nx, ny при любом θ, а следы блоков 2×2 — нет."""
        M = np.zeros((4, 4))
        M[:2, :2] = self._rot(9.0, 0.7, nx); M[2:, 2:] = self._rot(3.0, -0.4, ny)
        c, s = math.cos(th), math.sin(th)
        R = np.array([[c, 0, s, 0], [0, c, 0, s], [-s, 0, c, 0], [0, -s, 0, c]])
        return R @ M @ R.T

    def test_eigen_tunes_uncoupled_match_blocks(self):
        """Без связи собственные частоты = частоты блоков, с выбором ν / 1 − ν (знак Крейна ≡ знак R12)."""
        for nx, ny in ((0.23, 0.3975), (0.77, 0.61), (0.12, 0.88)):
            M = self._coupled(nx, ny, 0.0)
            ex, ey, wx, wy = self.ra.eigen_tunes(M)
            bx, by = self.ra.tunes_from_matrix(M)
            self.assertAlmostEqual(ex, bx, delta=1e-12); self.assertAlmostEqual(ey, by, delta=1e-12)
            self.assertAlmostEqual(ex, nx, delta=1e-12); self.assertAlmostEqual(ey, ny, delta=1e-12)
            self.assertAlmostEqual(wx, 1.0, delta=1e-12); self.assertAlmostEqual(wy, 1.0, delta=1e-12)

    def test_eigen_tunes_coupled(self):
        """Сильная связь (поворот 0.35 рад): собственные частоты остаются 0.23/0.3975, следы блоков уходят
        (именно так подстройка тюна по блокам уводила машины --diag от проекта)."""
        M = self._coupled(0.23, 0.3975, 0.35)
        ex, ey, wx, wy = self.ra.eigen_tunes(M)
        bx, by = self.ra.tunes_from_matrix(M, strict=False)
        self.assertAlmostEqual(ex, 0.23, delta=1e-12); self.assertAlmostEqual(ey, 0.3975, delta=1e-12)
        self.assertGreater(max(abs(bx - 0.23), abs(by - 0.3975)), 1e-2)
        self.assertLess(wx, 1.0); self.assertGreater(wx, 0.5)

    def test_eigen_tunes_half_integer_unstable(self):
        """Мода в полуцелом резонансе (вещественные λ = −1.66, −1/1.66) — NaN, даже если следы блоков «устойчивы»."""
        M = self._coupled(0.23, 0.3975, 0.0)
        r = 1.66
        M[2:, 2:] = np.array([[-r, 0.0], [0.0, -1.0 / r]])
        ex, ey, _, _ = self.ra.eigen_tunes(M)
        self.assertTrue(math.isnan(ex) and math.isnan(ey))

    def test_naff_precision(self):
        k = np.arange(512)
        z = np.exp(2j * np.pi * 0.2201813 * k) + 0.05 * np.exp(2j * np.pi * 0.4403 * k)
        f, a = self.ra.naff(z, 2)
        self.assertAlmostEqual(f[0], 0.2201813, delta=1e-9)
        self.assertAlmostEqual(f[1], 0.4403, delta=1e-7)
        self.assertAlmostEqual(abs(a[1]), 0.05, delta=1e-5)

    def test_tbt_tunes_skips_forced_line(self):
        """Слабая плоскость: собственная частота, а не вынужденная линия 1−2νy от сильной."""
        k = np.arange(1024); nx, ny = 0.16, 0.2922
        tbt = np.zeros((1024, 6))
        tbt[:, 0] = 1e-5 * np.cos(2 * np.pi * nx * k) + 5e-5 * np.cos(2 * np.pi * 2 * ny * k)
        tbt[:, 1] = -1e-5 * np.sin(2 * np.pi * nx * k) - 5e-5 * np.sin(2 * np.pi * 2 * ny * k)
        tbt[:, 2] = 1e-3 * np.cos(2 * np.pi * ny * k); tbt[:, 3] = -1e-3 * np.sin(2 * np.pi * ny * k)
        qx, qy = self.ra.tbt_tunes(tbt)
        self.assertAlmostEqual(qx, nx, delta=1e-6)
        self.assertAlmostEqual(qy, ny, delta=1e-6)

    def test_twiss_from_one_turn_matrix(self):
        Mx = self._rot(6.9, 0.3, 0.22); My = self._rot(3.1, -0.2, 0.31)
        R = np.zeros((2, 6, 6))
        for i in range(2):
            R[i] = np.eye(6)
        R[1][:2, :2] = Mx; R[1][2:4, 2:4] = My
        R[0][:2, :2] = self._rot(6.9, 0.3, 0.1); R[0][2:4, 2:4] = self._rot(3.1, -0.2, 0.1)
        tw = self.ra.twiss_from_matrices(R, [1.0, 2.0], 2.0)
        self.assertAlmostEqual(tw["betax"][-1], 6.9, delta=1e-12)
        self.assertAlmostEqual(tw["alphay"][-1], -0.2, delta=1e-12)
        self.assertAlmostEqual(tw["nux"] % 1, 0.22, delta=1e-12)
        self.assertAlmostEqual(tw["nuy"] % 1, 0.31, delta=1e-12)

    def test_resonance_lines_irreducible(self):
        keys = {l[:3] for l in self.ra.resonance_lines(3, (0.15, 0.30, 0.25, 0.40))}
        self.assertEqual(keys, {(-2, 1, 0), (-1, 1, 0), (0, 3, 1), (1, 2, 1)})

    def test_stencil_exact_on_quartic_map(self):
        """4-точечная схема точна для многочленов до 4-й степени: матрица оборота = якобиан в точке."""
        c = np.array([0.3, -1.2, 0.7, 2.0, -0.5, 1.1])
        ring = self._MapRing(lambda z: z + c * z ** 2 + 0.1 * z ** 3 + 0.01 * np.roll(z, 1) ** 4)
        z0 = np.array([1e-3, -2e-3, 5e-4, 0.0, 1e-4, 2e-4])
        _, M = self.ra.one_turn_matrix(ring, orbit=z0, eps=1e-3)
        J = np.eye(6) + np.diag(2 * c * z0 + 0.3 * z0 ** 2)
        J += np.roll(np.diag(0.04 * z0 ** 3), 1, axis=0)          # d out_i / d z_{i−1}
        np.testing.assert_allclose(M, J, atol=1e-12)

    def test_damping_and_equilibrium_1d(self):
        """Затухающий поворот в каждой плоскости: τ из |λ|, равновесный эмиттанс = b/(2(1−λ²))·β-норм."""
        lam, beta, b = math.exp(-1e-3), 5.0, 1e-12
        M = np.zeros((6, 6))
        for i, nu in ((0, 0.22), (2, 0.31), (4, 0.004)):
            M[i:i + 2, i:i + 2] = lam * self._rot(beta, 0.0, nu)
        d = self.ra.damping_from_matrix(M, 1.0)
        for pl in ("x", "y", "s"):
            self.assertAlmostEqual(d[pl]["tau_turns"], 1e3, delta=1e-6)
        self.assertAlmostEqual(d["s"]["tune"], 0.004, delta=1e-12)
        B = np.zeros((6, 6)); B[1, 1] = b
        _, em = self.ra.equilibrium_moments(M, B)
        # диффузия по углу b в β-нормированных координатах: ε = β·b/(2·(1−λ²))
        self.assertAlmostEqual(em[0] / (beta * b / (2 * (1 - lam * lam))), 1.0, delta=1e-6)
        self.assertLess(em[1], 1e-30)


class TestRingMatrix(unittest.TestCase):
    """Аналитические матрицы элементов и стыков (ring_matrix) — против ядра и против симплектичности."""

    @classmethod
    def setUpClass(cls):
        import ring_matrix as rm
        cls.rm = rm

    # пятая координата — ПУТЬ (как у elegant), поэтому сопряжённая пара продольного блока — (−s, δ)
    J6 = np.zeros((6, 6))
    for _i in (0, 2):
        J6[_i, _i + 1] = 1.0; J6[_i + 1, _i] = -1.0
    J6[4, 5] = -1.0; J6[5, 4] = 1.0

    def _sympl(self, R, tol=1e-12):
        err = float(np.max(np.abs(R.T @ self.J6 @ R - self.J6)))
        self.assertLess(err, tol, f"нарушение симплектичности: {err:.2e}")

    def test_drift_and_quad_closed_form(self):
        rm = self.rm
        R = rm.drift(1.3)
        self.assertAlmostEqual(R[0, 1], 1.3); self.assertAlmostEqual(R[4, 5], 0.0)
        K, L = 2.462177415336321, 0.295                      # QF1A из .lte СИЛА
        Q = rm.quad(L, K)
        k = math.sqrt(K)
        self.assertAlmostEqual(Q[0, 0], math.cos(k * L), places=12)
        self.assertAlmostEqual(Q[1, 0], -k * math.sin(k * L), places=12)
        self.assertAlmostEqual(Q[3, 2], k * math.sinh(k * L), places=12)   # вертикаль дефокусируется
        self._sympl(Q)

    def test_bend_matches_kernel_body(self):
        """Матрица изгиба = якобиан тела ядра при сошедшемся интеграторе (40 срезов, порядок 6)."""
        import importlib
        os.environ["SS_SECTOR_NSL"] = "40"; os.environ["SS_SECTOR_ORDER"] = "6"
        try:
            importlib.reload(mt)
            m = make_magnet("dq", 1.0, angle=0.0247680586728496, k1=-1.960219550894432,
                            edge1=-0.0116800000099, edge2=-0.0116800000099)
            _, R = self.rm.element_matrix(m)
            base = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
            F = np.zeros((4, 4)); h = 1e-6
            for j in range(4):
                sp = list(base); sp[j] += h; sm = list(base); sm[j] -= h
                op, om = m.body(tuple(sp)), m.body(tuple(sm))
                for i in range(4):
                    F[i, j] = (op[i] - om[i]) / (2 * h)
            err = float(np.max(np.abs(R[:4, :4] - F)))
            self.assertLess(err, 2e-6, f"матрица изгиба vs тело ядра: {err:.2e}")
            self._sympl(R, tol=1e-10)
        finally:
            os.environ.pop("SS_SECTOR_NSL", None); os.environ.pop("SS_SECTOR_ORDER", None)
            importlib.reload(mt)

    def test_junction_matches_modified_drift(self):
        """Стык с НЕпараллельными гранями: аффинная матрица = точное отображение ядра (разности)."""
        from beam_injection import PlaneMagnet
        ax = np.array([1.0, 0.0, 0.0]); v = np.array([0.0, 0.0, 1.0])
        for alpha, roll, off in ((0.0, 0.0, 0.0), (5e-3, 0.0, 0.0), (5e-2, 0.0, 1e-3), (2e-2, 3e-2, 5e-4)):
            with self.subTest(alpha=alpha, roll=roll, off=off):
                A = PlaneMagnet(np.zeros(3), ax)
                b_ax = mt._rot(ax, v, alpha)
                B = PlaneMagnet(np.array([0.8, off, 0.0]), b_ax)
                if roll:
                    u = mt._rot(B.uhat, b_ax, roll)
                    B.uhat = u; B.vhat = np.cross(b_ax, u); B.fr_in = (B.center, B.axis, u, B.vhat)
                C, R = self.rm.junction_matrix(A, B)
                f = lambda z: np.array(mt.modified_drift(tuple(z), A, B), float)
                z0 = np.zeros(6); Cn = f(z0)
                Rn = np.zeros((6, 6)); h = 1e-6
                for k in range(6):
                    p = z0.copy(); p[k] += h; m_ = z0.copy(); m_[k] -= h
                    Rn[:, k] = (f(p) - f(m_)) / (2 * h)
                self.assertLess(float(np.max(np.abs(C - Cn))), 1e-12)
                self.assertLess(float(np.max(np.abs(R - Rn))), 1e-8)
                if alpha == 0.0 and off == 0.0 and roll == 0.0:
                    self.assertLess(float(np.max(np.abs(C[:4]))), 1e-15,
                                    "у параллельных граней поперечный C обязан быть нулевым")
                    self.assertAlmostEqual(C[4], 0.8, places=12, msg="C[4] — путь опорной частицы")

    def test_affine_composition(self):
        """Композиция (C, R) двух отображений = применение их подряд."""
        rm = self.rm
        C1 = np.array([1e-3, 2e-4, -5e-4, 1e-4, 0.0, 0.0]); R1 = rm.quad(0.3, 1.7)
        C2 = np.array([-2e-3, 1e-4, 1e-3, -3e-4, 0.0, 0.0]); R2 = rm.drift(0.9)
        C, R = rm.compose((C1, R1), (C2, R2))
        z = np.array([1e-3, 2e-4, -1e-3, 5e-5, 0.0, 1e-4])
        np.testing.assert_allclose(C + R @ z, C2 + R2 @ (C1 + R1 @ z), atol=1e-15)


_EXE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "build",
                    "MatrixTracker.exe" if sys.platform == "win32" else "MatrixTracker")


@unittest.skipUnless(os.path.exists(_EXE), "нет собранного MatrixTracker")
class TestRingCpp(unittest.TestCase):
    """Сервер кольца на C++-ядре (ring_cpp.CppRing) против Python-эталона ring_analysis.Ring."""

    LAT, LEAD, MEV, NSL = 2, 1.4335, 3000.0, 10              # решётка Сибири, короткий интегратор

    @classmethod
    def setUpClass(cls):
        import ring_analysis as ra, ring_cpp as rc
        cls.ra, cls.rc = ra, rc
        os.environ["SS_SECTOR_NSL"] = str(cls.NSL); os.environ["SS_SECTOR_ORDER"] = "4"
        try:
            cls.py = ra.Ring(cls.LAT, start_before_first_m=cls.LEAD, design_mev=cls.MEV)
        finally:
            os.environ.pop("SS_SECTOR_NSL", None); os.environ.pop("SS_SECTOR_ORDER", None)
        cls.cpp = rc.CppRing(cls.LAT, start_before_first_m=cls.LEAD, design_mev=cls.MEV, nsl=cls.NSL, order=4)
        rng = np.random.default_rng(3)
        cls.st = rng.normal(0, [1e-3, 1e-4, 1e-3, 1e-4, 1e-3, 1e-3], (4, 6))

    @classmethod
    def tearDownClass(cls):
        cls.cpp.close()

    def test_geometry(self):
        self.assertEqual(self.cpp.n_mag, len(self.py.mags))
        self.assertAlmostEqual(self.cpp.circumference, self.py.circumference, places=9)
        self.assertEqual(self.cpp.names, self.py.names)

    def test_turn_and_elements(self):
        np.testing.assert_allclose(self.cpp.track(self.st, 2), self.py.track(self.st, 2), atol=1e-11)
        np.testing.assert_allclose(self.cpp.track_elements(self.st), self.py.track_elements(self.st), atol=1e-11)

    def _rf_pair(self, rf):
        """(C++-кольцо с ВЧ rf, Python-эталон с тем же rf) — Python-кольцо копия без пересборки."""
        import copy
        py = copy.copy(self.py); py.rf = dict(rf)
        cpp = self.rc.CppRing(self.LAT, start_before_first_m=self.LEAD, design_mev=self.MEV, nsl=self.NSL,
                              order=4, rf=dict(rf))
        return cpp, py

    def test_rf_frequency_parity(self):
        # расстроенный резонатор (freq_hz ≠ h·c/C): C++ и Python считают одну длину ВЧ-оборота C_RF = h·c/f
        f0 = 75 * 299792458.0 / self.py.circumference
        for freq in (None, f0 + 300.0):
            rf = dict(volt_mv=2.5, harmonic=75, phase_deg=170.0, **({"freq_hz": freq} if freq else {}))
            cpp, py = self._rf_pair(rf)
            try:
                np.testing.assert_allclose(cpp.track(self.st, 3), py.track(self.st, 3), atol=1e-11)
                self.assertAlmostEqual(cpp.rf_circumference(), py.rf_circumference(), places=12)
            finally:
                cpp.close()

    def test_rf_frequency_shifts_energy(self):
        # частота ВЧ — актуатор энергии: равновесная δ из 6D-замкнутой орбиты ≈ −Δf/(η·f), η = αc − 1/γ²
        rf = dict(volt_mv=2.5, harmonic=75, phase_deg=180.0)          # без СИ синхронная фаза — 180°
        cpp, _ = self._rf_pair(rf)
        try:
            f0 = cpp.rf_frequency()
            self.assertAlmostEqual(f0, 75 * 299792458.0 / cpp.circumference, delta=1e-6)
            co0 = self.ra.closed_orbit(cpp, dims=6)
            df = 2000.0
            cpp.set_rf(freq_hz=f0 + df)
            co1 = self.ra.closed_orbit(cpp, dims=6)
            alphac = self.ra.twiss(self.cpp)["alphac"]
            gamma = self.MEV / 0.51099895069
            expect = -df / ((alphac - 1.0 / gamma ** 2) * f0)
            self.assertAlmostEqual((co1[5] - co0[5]) / expect, 1.0, delta=0.03)
            # на лету = свежее кольцо с той же частотой; переживает RESET (apply_perturb)
            fresh = self.rc.CppRing(self.LAT, start_before_first_m=self.LEAD, design_mev=self.MEV, nsl=self.NSL,
                                    order=4, rf={**rf, "freq_hz": f0 + df})
            try:
                cpp.apply_perturb(kicks=[(3, 1e-5)]); cpp.apply_perturb()
                np.testing.assert_array_equal(cpp.track(self.st, 2), fresh.track(self.st, 2))
            finally:
                fresh.close()
            cpp.set_rf(freq_hz=0.0)                                   # ≤ 0 ⇒ снова h·c/C, бит-в-бит исходное
            plain, _ = self._rf_pair(rf)
            try:
                np.testing.assert_array_equal(cpp.track(self.st, 2), plain.track(self.st, 2))
            finally:
                plain.close()
        finally:
            cpp.close()

    def test_kick_and_yaw(self):
        import copy
        j = next(i for i, k in enumerate(self.py.kinds) if k == "sext")
        pert = self.ra.kicked(self.py, j, 1e-4)
        ck = self.cpp.with_kick(j, 1e-4)
        np.testing.assert_allclose(ck.track(self.st), pert.track(self.st), atol=1e-11)
        ck.close()
        q = next(i for i, k in enumerate(self.py.kinds) if k == "quad" and i > 5)
        pert = copy.copy(self.py); pert.mags = list(self.py.mags)
        pert.mags[q] = self.ra.yaw_element(copy.copy(self.py.mags[q]), 2e-4)
        cy = self.cpp.with_yaw(q, 2e-4)
        np.testing.assert_allclose(cy.track(self.st), pert.track(self.st), atol=1e-11)
        cy.close()

    def test_field_perturbation_on_zero_element(self):
        """DK2 на элементе с НУЛЕВЫМ полем (секступоль Сибири, mat_S=0) действует и совпадает с Python-эталоном
        (раньше флаг кик-тела замерзал при сборке, и возмущение терялось)."""
        import copy
        j = next(i for i, m in enumerate(self.py.mags) if self.py.kinds[i] == "sext" and not m.k2 and m.Leff > 0)
        base = self.cpp.track(self.st)
        try:
            got = self.cpp.apply_perturb(dk2s=[(j, 50.0)]).track(self.st)
        finally:
            self.cpp.apply_perturb()                            # RESET — прочие тесты класса на чистом кольце
        self.assertGreater(float(np.max(np.abs(got - base))), 1e-9)
        m = copy.copy(self.py.mags[j]); m.k2 = 50.0; m.nonzero = True; m.kick_sector = True
        m._nsl_sector = self.NSL; m._yoshida_dk = mt._yoshida(4)
        pert = copy.copy(self.py); pert.mags = list(self.py.mags); pert.mags[j] = m
        np.testing.assert_allclose(got, pert.track(self.st), atol=1e-11)

    def test_pieces_follow_perturbation(self):
        """Срезы (track_pieces/piece_meta) видят возмущения apply_perturb и совпадают с Python-эталоном: те же
        DK/DK2/KICK на копиях магнитов, срезы изгибов по ring_analysis._bend_slices (раньше копии магнитов в
        срезах собирались один раз при сборке/RESET, и возмущения в них не попадали)."""
        import copy
        mags, kinds = self.py.mags, self.py.kinds
        jb = next(i for i, m in enumerate(mags) if m.sector)                        # изгиб: DK + DK2 (b1, b2 сектора)
        jq = next(i for i, k in enumerate(kinds) if k == "quad" and i > 5)           # квадруполь: DK (кик-тело)
        js = next(i for i, m in enumerate(mags) if kinds[i] == "sext" and not m.k2 and m.Leff > 0)   # KICK (ящик)
        dkb, dkq, dk2b, th = 0.3, 0.2, 5.0, 1e-4
        try:
            self.cpp.apply_perturb(kicks=[(js, th)], dks=[(jb, dkb), (jq, dkq)], dk2s=[(jb, dk2b)])
            meta, got = self.cpp.piece_meta(), self.cpp.track_pieces(self.st)
        finally:
            self.cpp.apply_perturb()                            # RESET — прочие тесты класса на чистом кольце
        pert = list(mags)
        for j, dk, dk2 in ((jb, dkb, dk2b), (jq, dkq, 0.0)):
            m = copy.copy(mags[j]); m.k1 += dk; m.k1v += dk; m.k2 += dk2; pert[j] = m
        pieces = []                                             # (магнит, стык перед куском, кусок)
        for j, m in enumerate(pert):
            pieces += [(j, i == 0, c) for i, c in enumerate(self.ra._bend_slices(m) if m.sector else [m])]
        self.assertEqual(len(meta), len(pieces))
        self.assertEqual([(a, b, c) for a, b, c, *_ in meta], [(j, jn, bool(c.sector)) for j, jn, c in pieces])
        np.testing.assert_allclose(np.array([r[3:] for r in meta]),
                                   np.array([(c.Leff, c.theta0, c.k1, c.k2, c.k3) for _, _, c in pieces]),
                                   rtol=1e-12, atol=1e-15)
        m = copy.copy(mags[js]); m.theta0 = th; m.nonzero = True; m.xref = None   # кик корректора, как ra.kicked
        pert[js] = m
        pieces = [(j, jn, m if j == js else c) for j, jn, c in pieces]
        ref = np.full_like(got, np.nan)
        for p, z in enumerate(self.st):
            cur = tuple(map(float, z)); ref[p, 0] = cur; prev = self.py.plane
            for q, (j, jn, c) in enumerate(pieces):
                if jn:
                    cur = mt.modified_drift(cur, prev, pert[j]); prev = pert[j]
                cur = c.body(cur); ref[p, q + 1] = cur
        np.testing.assert_allclose(got, ref, atol=1e-11)

    def test_pieces_match_elements_after_perturb(self):
        """Срезы после любых возмущений, включая KICK/VKICK на изгибе (у Python-эталона такого нет), сшиваются
        в магниты: состояние после последнего среза = выход магнита в track_elements. Доп. кик у секторного
        кладётся только на последний срез, иначе он входил бы N раз."""
        jb = next(i for i, m in enumerate(self.py.mags) if m.sector)
        jq = next(i for i, k in enumerate(self.py.kinds) if k == "quad" and i > 5)
        try:
            self.cpp.apply_perturb(kicks=[(jb, 1e-4)], vkicks=[(jb, -2e-4)], dsks=[(jq, 0.05)], dk3s=[(jq, 30.0)])
            meta, P, E = self.cpp.piece_meta(), self.cpp.track_pieces(self.st), self.cpp.track_elements(self.st)
        finally:
            self.cpp.apply_perturb()
        last = {}
        for q, r in enumerate(meta):
            last[r[0]] = q + 1
        np.testing.assert_allclose(P[:, [last[j] for j in range(self.cpp.n_mag)]], E[:, :-1], atol=1e-11)

    def test_description_follows_apply_perturb(self):
        """Описание магнитов CppRing.mags (для ring_matrix/ring_response) несёт возмущения apply_perturb: та же
        физика, что у сервера — Python-трекинг описания = C++; после RESET описание снова чистое."""
        import copy
        mags, kinds = self.py.mags, self.py.kinds
        jb = next(i for i, m in enumerate(mags) if m.sector)
        jq = next(i for i, k in enumerate(kinds) if k == "quad" and i > 5)
        js, js2 = [i for i, m in enumerate(mags) if kinds[i] == "sext" and not m.k2 and m.Leff > 0][:2]
        try:
            self.cpp.apply_perturb(kicks=[(js, 1e-4)], dks=[(jb, 0.3), (jq, 0.2)], dk2s=[(jb, 5.0), (js2, 50.0)])
            d = self.cpp.mags
            got = self.cpp.track(self.st)
        finally:
            self.cpp.apply_perturb()
        self.assertAlmostEqual(d[jb].k1, mags[jb].k1 + 0.3, places=14)
        self.assertAlmostEqual(d[jq].k1v, mags[jq].k1v + 0.2, places=14)
        self.assertEqual(d[jb].theta0, mags[jb].theta0)
        self.assertTrue(d[js2].kick_sector)                     # нулевой секступоль с k2 — кик-тело, как в C++
        self.assertEqual(d[js].theta0, 1e-4)                    # кик «ящика» = θ0 box-тела (ra.kicked)
        pr = copy.copy(self.py); pr.mags = d
        np.testing.assert_allclose(got, pr.track(self.st), atol=1e-11)
        self.assertEqual([m.k1 for m in self.cpp.mags], [m.k1 for m in mags])

    def test_base_perturbations_survive_reset(self):
        """Возмущения создания (with_*/perturbed) — часть кольца: apply_perturb() их не сбрасывает, описание их
        держит. KICK/VKICK изгиба не трогает его θ0 (кривизну h для ring_matrix), VKICK — не гор. θ0."""
        import copy
        mags, kinds = self.py.mags, self.py.kinds
        jb = next(i for i, m in enumerate(mags) if m.sector)
        q = next(i for i, k in enumerate(kinds) if k == "quad" and i > 5)
        js = next(i for i, m in enumerate(mags) if kinds[i] == "sext" and not m.k2 and m.Leff > 0)
        yawed = self.ra.yaw_element(copy.copy(mags[q]), 2e-4)
        r = self.cpp.with_yaw(q, 2e-4)
        try:
            ref = r.track(self.st)
            r.apply_perturb(kicks=[(jb, 1e-4)], vkicks=[(jb, -2e-4)])
            m = r.mags[jb]
            self.assertEqual(m.theta0, mags[jb].theta0)
            self.assertEqual((m.hkick, m.vkick), (1e-4, -2e-4))
            np.testing.assert_allclose(r.mags[q].fr_in[1], yawed.fr_in[1], atol=1e-15)
            r.apply_perturb()
            np.testing.assert_array_equal(r.track(self.st), ref)
        finally:
            r.close()
        v = self.cpp.with_vkick(js, 1e-4)
        try:
            self.assertEqual((v.mags[js].theta0, v.mags[js].vkick), (mags[js].theta0, 1e-4))
        finally:
            v.close()

    def test_junction_command(self):
        from beam_injection import PlaneMagnet
        ax = np.array([1.0, 0.0, 0.0]); v = np.array([0.0, 0.0, 1.0])
        A = PlaneMagnet(np.zeros(3), ax)
        B = PlaneMagnet(np.array([0.8, 1e-3, 0.0]), mt._rot(ax, v, 5e-2))
        got = self.cpp.junction(self.st, A.fr_out, B.fr_in)
        ref = np.array([mt.modified_drift(tuple(z), A, B) for z in self.st])
        np.testing.assert_allclose(got, ref, atol=1e-14)


class TestRingMap(unittest.TestCase):
    """Отображения высших порядков (ring_map): алгебра рядов, точные стыки, хроматичность."""

    @classmethod
    def setUpClass(cls):
        import ring_map
        cls.m = ring_map
        cls.da = ring_map.DA(6, 4)

    def _eval(self, a, z):
        return sum(c * np.prod([zi ** e for zi, e in zip(z, ex)]) for c, ex in zip(a, self.da.monos))

    def test_series_functions(self):
        da = self.da
        a = da.const(1.3) + 0.2 * da.var(0) - 0.1 * da.var(5) + 0.05 * da.mul(da.var(1), da.var(1))
        z = np.array([1e-2, -2e-2, 0, 0, 0, 3e-2])
        f = lambda z: 1.3 + 0.2 * z[0] - 0.1 * z[5] + 0.05 * z[1] ** 2
        self.assertAlmostEqual(self._eval(da.sqrt(a), z), math.sqrt(f(z)), places=10)
        self.assertAlmostEqual(self._eval(da.inv(a), z), 1 / f(z), places=10)

    def test_linear_flow_equals_closed_form(self):
        """Линейная часть точного решения квадруполя = матрица ring_matrix.quad."""
        import ring_matrix as rm
        da = self.da
        K, L = 2.462177415336321, 0.295
        M = self.m.flow(da, self.m.field_multipole(da, K, K, 0.0, 0.0), L)
        R = np.array([[M[i][1 + j] for j in range(4)] for i in range(4)])
        np.testing.assert_allclose(R, rm.quad(L, K)[:4, :4], atol=1e-13)

    def test_junction_series_matches_kernel(self):
        """Ряд клинового стыка = точный modified_drift ядра с остатком порядка N+1."""
        from beam_injection import PlaneMagnet
        da = self.da
        ax = np.array([1.0, 0.0, 0.0]); v = np.array([0.0, 0.0, 1.0])
        A = PlaneMagnet(np.zeros(3), ax)
        B = PlaneMagnet(np.array([0.8, 1e-3, 0.0]), mt._rot(ax, v, 5e-2))
        J = self.m.junction(da, da.identity(), A.fr_out, B.fr_in)
        for scale in (1e-3, 5e-4):
            z = scale * np.array([1.0, 0.5, -0.7, 0.3, 0.0, 0.8])
            ref = np.array(mt.modified_drift(tuple(z), A, B))
            got = np.array([self._eval(c, z) for c in J])
            self.assertLess(float(np.max(np.abs(got - ref))), 50 * scale ** 5)

    def test_chromaticity_matches_tracking(self):
        """ξ1 кольца Сибири по отображению = производная ν(δ) трекинга (разности на ±1e-4)."""
        import ring_analysis as ra
        os.environ["SS_SECTOR_NSL"] = "40"; os.environ["SS_SECTOR_ORDER"] = "4"
        try:
            ring = ra.Ring(2, start_before_first_m=1.4335, design_mev=3000.0)
        finally:
            os.environ.pop("SS_SECTOR_NSL", None); os.environ.pop("SS_SECTOR_ORDER", None)
        ch = self.m.RingMap(ring, 3).chromaticity()
        qp, qm = ra.tunes_point(ring, 1e-4), ra.tunes_point(ring, -1e-4)
        self.assertAlmostEqual(ch["xi_x"][1], (qp[0] - qm[0]) / 2e-4, delta=2e-3)
        self.assertAlmostEqual(ch["xi_y"][1], (qp[1] - qm[1]) / 2e-4, delta=2e-3)

    def test_normal_form_octupole(self):
        """Нормальная форма на пробном отображении «поворот + тонкий октуполь» = формула −K₃Lβ²/(16π)."""
        da = self.m.DA(4, 4)
        mux, muy, bx, by, k3 = 2 * math.pi * 0.31, 2 * math.pi * 0.22, 5.0, 3.0, 100.0
        R = np.zeros((4, 4))
        R[:2, :2] = [[math.cos(mux), bx * math.sin(mux)], [-math.sin(mux) / bx, math.cos(mux)]]
        R[2:, 2:] = [[math.cos(muy), by * math.sin(muy)], [-math.sin(muy) / by, math.cos(muy)]]
        x, px, y, py = da.identity()
        kick = [x, px + (k3 / 6.0) * da.mul(da.mul(x, x), x), y, py]
        M = [sum(R[i, j] * kick[j] for j in range(4)) for i in range(4)]
        nf = self.m.normal_form_of_map(da, M)
        self.assertAlmostEqual(nf["nux"], 0.31, places=9)
        self.assertAlmostEqual(nf["nuy"], 0.22, places=9)
        self.assertAlmostEqual(nf["dnux/dJx"], -k3 * bx * bx / (16 * math.pi), delta=1e-6)
        for k in ("dnux/dJy", "dnuy/dJx", "dnuy/dJy"):
            self.assertAlmostEqual(nf[k], 0.0, places=9, msg=f"{k}: октуполь по x не трогает вертикаль")

    def test_normal_form_matches_tracking(self):
        """∂ν/∂J кольца Сибири по нормальной форме = наклон ν(J) по трекингу C++-ядра."""
        import ring_analysis as ra, ring_matrix as rm
        os.environ["SS_SECTOR_NSL"] = "40"; os.environ["SS_SECTOR_ORDER"] = "4"
        try:
            ring = ra.Ring(2, start_before_first_m=1.4335, design_mev=3000.0)
        finally:
            os.environ.pop("SS_SECTOR_NSL", None); os.environ.pop("SS_SECTOR_ORDER", None)
        nf = self.m.normal_form(ring, 4)
        tw = rm.twiss(ring); bx, ax = float(tw["betax"][-1]), float(tw["alphax"][-1])
        co = ra.closed_orbit(ring)
        q = []
        for a in (2e-3, 4e-3):
            st = co.copy(); st[0] += a; st[2] += 1e-5
            tb = ring.track_tbt([st], 512)[0]
            q.append((a * a * (1 + ax * ax) / (2 * bx), ra.tbt_tunes(tb, (bx, 1.0), (ax, 0.0), orbit=co)[0]))
        slope = (q[1][1] - q[0][1]) / (q[1][0] - q[0][0])
        self.assertAlmostEqual(nf["dnux/dJx"] / slope, 1.0, delta=2e-3)
        self.assertAlmostEqual(nf["dnux/dJy"], nf["dnuy/dJx"], delta=1e-6,
                               msg="перекрёстные коэффициенты обязаны совпадать")

    def test_slices_body_equals_integrator(self):
        """slices: ряды тела = срезовый интегратор ядра (самый сильный DQ и секступоль реш. 26, 5 срезов) с
        остатком порядка N+1; точный поток отстоит от интегратора на ошибку срезов (у DQ1B ~1e-5 уже на оси)."""
        import ring_cpp as rc
        r = rc.CppRing(lattice=26, nsl=5, radiation="off", apertures=None)
        try:
            mags = r.mags
        finally:
            r.close()
        dq = max((m for m in mags if m.sector and m.kind == "dq"), key=lambda m: abs(m.k1) * m.Leff ** 2)
        sx = next(m for m in mags if m.kick_sector and m.kind == "sext")
        da = self.da
        z = 1e-3 * np.array([1.0, 0.3, -0.7, 0.2, 0.0, 0.5])
        cut, exact = self.m.RingMap(None, 4, slices="ring"), self.m.RingMap(None, 4)
        for m, body in ((dq, dq._body_sector_symplectic), (sx, sx._body_kick_symplectic)):
            ref = np.array(body(tuple(z)))
            got = np.array([self._eval(c, z) for c in cut.element(da.identity(), m)])
            np.testing.assert_allclose(got, ref, rtol=0, atol=1e-12, err_msg=m.dev)
        off = (np.array([self._eval(c, z) for c in exact.element(da.identity(), dq)])
               - np.array(dq._body_sector_symplectic(tuple(z))))
        self.assertGreater(float(np.max(np.abs(off[:4]))), 1e-6, msg="у DQ1B при 5 срезах ошибка срезов заметна")

    def test_slices_tunes_match_cpp_tracker(self):
        """Реш. 26 при 5 срезах (дефолт ядра): линейные тюны отображения со срезами трекера = твисс C++-ядра;
        точные тела — предел nsl → ∞ (паспорт при nsl = 40), νy у него на 0,031 выше."""
        import ring_cpp as rc, ring_analysis as ra
        r = rc.CppRing(lattice=26, nsl=5, radiation="off", apertures=None)
        try:
            tw = ra.twiss(r)
            cut = self.m.RingMap(r, 2, slices="ring").chromaticity()
            ex = self.m.RingMap(r, 2).chromaticity()
        finally:
            r.close()
        self.assertAlmostEqual(cut["nux"], float(tw["nux"]) % 1.0, delta=3e-6)
        self.assertAlmostEqual(cut["nuy"], float(tw["nuy"]) % 1.0, delta=3e-6)
        self.assertGreater(ex["nuy"] - cut["nuy"], 0.02)

    def test_slices_normal_form_matches_coarse_tracking(self):
        """∂ν/∂J нормальной формы со срезами трекера = наклон ν(J) трекинга C++-ядра при тех же грубых срезах
        (Сибирь, nsl = 2: < 0,5 %), а точные тела от такого трекинга уходят на +2,6 % — сверять ADTS
        с трекингом надо в одном варианте тел."""
        import ring_cpp as rc, ring_analysis as ra
        r = rc.CppRing(lattice=2, start_before_first_m=1.4335, design_mev=3000.0, nsl=2, radiation="off",
                       apertures=None)
        try:
            tw = ra.twiss(r)
            bx, by = float(tw["betax"][-1]), float(tw["betay"][-1])
            ax, ay = float(tw["alphax"][-1]), float(tw["alphay"][-1])
            co = np.asarray(ra.closed_orbit(r), float)
            cut = self.m.normal_form(r, 4, slices="ring")
            ex = self.m.normal_form(r, 4)
            q = []
            for a in (1e-3, 2e-3):
                st = co.copy(); st[0] += a; st[2] += 1e-6
                tb = r.track_tbt([st], 1024)[0]
                q.append((a * a * (1 + ax * ax) / (2 * bx), ra.tbt_tunes(tb, (bx, by), (ax, ay), orbit=co)))
        finally:
            r.close()
        dJ = q[1][0] - q[0][0]
        sx, sy = (q[1][1][0] - q[0][1][0]) / dJ, (q[1][1][1] - q[0][1][1]) / dJ
        self.assertAlmostEqual(cut["nux"], float(tw["nux"]) % 1.0, delta=1e-7)
        self.assertAlmostEqual(cut["nuy"], float(tw["nuy"]) % 1.0, delta=1e-7)
        self.assertAlmostEqual(cut["dnux/dJx"] / sx, 1.0, delta=5e-3)
        self.assertAlmostEqual(cut["dnuy/dJx"] / sy, 1.0, delta=5e-3)
        self.assertGreater(ex["dnux/dJx"] / sx - 1.0, 0.015, msg="точные тела — другая машина (nsl → ∞)")


class TestRadiationIntegrals(unittest.TestCase):
    """Интегралы излучения (ring_matrix.radiation_integrals) — против трекинга ядра и формул."""

    @classmethod
    def setUpClass(cls):
        import ring_analysis as ra, ring_matrix as rm
        cls.ra, cls.rm = ra, rm
        os.environ["SS_SECTOR_NSL"] = "40"; os.environ["SS_SECTOR_ORDER"] = "4"
        try:
            cls.ring = ra.Ring(2, start_before_first_m=1.4335, design_mev=3000.0)
            cls.ring_sr = ra.Ring(2, start_before_first_m=1.4335, design_mev=3000.0, sr=True)
        finally:
            os.environ.pop("SS_SECTOR_NSL", None); os.environ.pop("SS_SECTOR_ORDER", None)
        cls.ri = rm.radiation_integrals(cls.ring)

    def test_u0_matches_tracking(self):
        """U₀ по интегралам = потеря энергии осевой частицы за оборот в ядре с излучением."""
        u0_track = -float(self.ring_sr.track([np.zeros(6)])[0, 5]) * 3000.0
        self.assertAlmostEqual(self.ri["U0"] / u0_track, 1.0, delta=1e-3)

    def test_alphac_matches_matrices(self):
        """αc = I₁/C совпадает с уплотнением орбит из перемножения матриц."""
        self.assertAlmostEqual(self.ri["alphac"] / float(self.rm.twiss(self.ring)["alphac"]), 1.0, delta=1e-7)

    def test_robinson_sum(self):
        """Теорема Робинсона: Jx + Jy + Js = 4."""
        self.assertAlmostEqual(self.ri["Jx"] + self.ri["Jy"] + self.ri["Jdelta"], 4.0, places=12)

    def test_edge_term_present(self):
        """Краевой член I₄: у решётки с наклонными гранями он меняет I₄ (у Сибири грани прямые)."""
        import copy
        ring = copy.copy(self.ring); ring.mags = [copy.copy(m) for m in self.ring.mags]
        i4_0 = self.ri["I4"]
        for m in ring.mags:
            if getattr(m, "sector", False):
                m.kEdge1 = m.kEdge2 = 0.05 * (-m.theta0 / m.Leff)          # tg(E) = 0.05
        i4 = self.rm.radiation_integrals(ring)["I4"]
        self.assertGreater(abs(i4 - i4_0), 1e-4, "краевой член обязан входить в I₄")


class TestDipoleFringe(unittest.TestCase):
    """Фриндж диполя (эффект второго порядка, elegant CSBEND HGAP/FINT, edge_effects=1).

    Мягкий спад поля поворачивает орбиту ВНУТРИ зоны спада ⇒ эффективный угол грани для вертикали
    E → E−ψ, ψ = L_f/ρ·(1+sin²E)/cos E, L_f = 2·HGAP·FINT; горизонталь — прежняя tg E/ρ. В треке ψ/(1+δ).
    Эталоны R43 — elegant 2026.3 (CSBEND L=1, ANGLE=0.1, N_SLICES=5, HGAP=0.01, FINT=0.5 ⇒ L_f=0.01 м)."""
    L, ANG, LF = 1.0, 0.1, 0.01
    ELEGANT_R43 = {0.0: 2.000100451268587e-04, 0.05: -9.783053758787746e-03}   # E1=E2=E → R43 elegant

    def _m(self, E, lf):
        # знак БД: edge = −E, θ0 = −ANGLE (см. s2lattice_to_db)
        return make_magnet("dipole", self.L, angle=self.ANG, edge1=-E, edge2=-E, lf1=lf, lf2=lf)

    def test_lte_fringe_lengths_elegant_defaults(self):
        """L_f = 2·HGAP·FINTi по умолчаниям elegant: HGAP=0 ⇒ 0; FINT=0.5; FINT1/2<0 ⇒ FINT; EDGE*_EFFECTS=0 ⇒ 0."""
        f = mt.lte_fringe_lengths
        self.assertEqual(f({}), (0.0, 0.0))                                   # HGAP по умолчанию 0
        self.assertEqual(f({"FINT": 0.7}), (0.0, 0.0))
        self.assertEqual(f({"HGAP": 0.02}), (0.02, 0.02))                     # FINT по умолчанию 0.5
        self.assertEqual(f({"HGAP": 0.02, "FINT": 0.25, "FINT2": 0.0}), (0.01, 0.0))
        self.assertEqual(f({"HGAP": 0.02, "FINT1": 0.4, "FINT2": -1.0}), (0.016, 0.02))
        self.assertEqual(f({"HGAP": 0.02, "EDGE1_EFFECTS": 0}), (0.0, 0.02))

    def test_importer_edge_effects_off(self):
        """Импорт .lte: EDGE1_EFFECTS=0 выключает ВСЮ входную грань (и tg E, и фриндж), как elegant."""
        import s2lattice_to_db as s2
        e = {"type": "CSBEND", "E1": 0.03, "E2": 0.04, "HGAP": 0.015, "FINT": 0.5, "EDGE1_EFFECTS": 0.0}
        self.assertEqual(s2.edges_of(e), (0.0, 0.04, 0.0, 0.015))

    def test_hard_edge_bitwise(self):
        """Без L_f (нет столбцов / нули) — тело бит-в-бит прежнее: верт. коэффициент = kEdge без пересчёта tg."""
        st = (1e-3, 2e-4, 0.5e-3, -1e-4, 0.0, 1e-3)
        for E in (0.0, 0.05):
            a, b = self._m(E, None), self._m(E, 0.0)
            self.assertEqual(a.body(st), b.body(st))
            self.assertEqual(b.psi1, 0.0)
            self.assertEqual(mt._edge_kv(b.edge1, 0.0, b.rinv, b.kEdge1, 1e-3), b.kEdge1)

    def test_r43_matches_elegant(self):
        """Вертикальная линза граней с фринджем = elegant (R43), горизонталь фринджем не меняется (R21)."""
        base = (0.0,) * 6
        for E, r43_el in self.ELEGANT_R43.items():
            M = jacobian4(self._m(E, self.LF).body, base)
            M0 = jacobian4(self._m(E, 0.0).body, base)
            self.assertAlmostEqual(M[3, 2], r43_el, delta=1e-10, msg=f"E={E}: R43")
            self.assertAlmostEqual(M[1, 0], M0[1, 0], delta=1e-12, msg=f"E={E}: R21 не зависит от фринджа")

    def test_defocus_sign_independent_of_bend_direction(self):
        """При E=0 фриндж ДЕфокусирует по вертикали (R43>0) при изгибе в любую сторону: ∝ 1/ρ²."""
        for ang in (self.ANG, -self.ANG):
            m = make_magnet("dipole", self.L, angle=ang, lf1=self.LF, lf2=self.LF)
            r43 = jacobian4(m.body, (0.0,) * 6)[3, 2]
            self.assertAlmostEqual(r43, self.ELEGANT_R43[0.0], delta=1e-10, msg=f"ANGLE={ang}")

    def test_chromatic_psi(self):
        """Хроматичность края: ψ/(1+δ). R43(δ) = −k₁(δ) − k₂(δ) + k₁k₂·L/(1+δ), kᵢ = tg(E−ψ/(1+δ))/ρ."""
        E, d = 0.05, 2e-3
        m = self._m(E, self.LF)
        k = mt._edge_kv(m.edge1, m.psi1, m.rinv, m.kEdge1, d)
        expect = -2.0 * k + k * k * self.L / (1.0 + d)
        r43 = jacobian4(m.body, (0.0, 0.0, 0.0, 0.0, 0.0, d))[3, 2]
        self.assertAlmostEqual(r43, expect, delta=1e-9)
        k0 = mt._edge_kv(m.edge1, m.psi1, m.rinv, m.kEdge1, 0.0)
        self.assertGreater(abs(k - k0), 1e-8)                                 # δ-зависимость реально есть

    def test_ring_matrix_edge(self):
        """Аналитическая матрица изгиба (ring_matrix) берёт ту же вертикальную линзу tg(E−ψ)/ρ, что тело."""
        import ring_matrix as rm
        for E in (0.0, 0.05):
            m = self._m(E, self.LF)
            _, R = rm.element_matrix(m)
            self.assertAlmostEqual(R[3, 2], self.ELEGANT_R43[E], delta=1e-9, msg=f"E={E}")

    def test_ring_map_edge_series(self):
        """Ряд края в ring_map: коэффициент y → −k(0), y·δ → −∂k/∂δ (хроматичность ψ/(1+δ))."""
        import ring_map as rmap
        da = rmap.DA(6, 3)
        m = self._m(0.05, self.LF)
        st = rmap.edge(da.identity(), m.kEdge1, da, m.edge1, m.psi1, m.rinv)
        py = st[3]
        k = lambda d: mt._edge_kv(m.edge1, m.psi1, m.rinv, m.kEdge1, d)
        h = 1e-5
        self.assertAlmostEqual(da.coef(py, (0, 0, 1, 0, 0, 0)), -k(0.0), delta=1e-15)
        self.assertAlmostEqual(da.coef(py, (0, 0, 1, 0, 0, 1)), -(k(h) - k(-h)) / (2 * h), delta=1e-9)


class TestMultipolesAnyKind(unittest.TestCase):
    """Мультиполи K1/K2/K3 — свойство ПОЛЯ, а не вида: kind задаёт только геометрию тела (изгиб = сектор,
    прочее = прямой кик). Все mat_* абсолютные (у «dipole» доли mat_B отменены). Импорт .lte переносит
    мультиполи любого типа (поле от формы полюсов) и предупреждает о неучтённых параметрах."""
    ST = (1e-3, 2e-4, 0.5e-3, -1e-4, 0.0, 1e-3)

    def test_straight_body_kind_independent(self):
        """Одинаковое поле ⇒ бит-в-бит одинаковое тело у quad/sext/oct/kicker/dq и dipole с θ0=0."""
        f = dict(k1=0.8, k2=-35.0, k3=900.0)
        ref = make_magnet("quad", 0.2, **f).body(self.ST)
        for kind in ("sext", "oct", "kicker", "dq", "dipole", "monitor"):
            m = make_magnet(kind, 0.2, **f)
            self.assertTrue(m.kick_sector, kind)
            self.assertEqual(m.body(self.ST), ref, kind)

    def test_dipole_multipoles_absolute(self):
        """У «dipole» мультиполи абсолютные, как у «dq»: k2 = K2 (не K2·mat_B); тело = dq бит-в-бит."""
        g = dict(angle=0.0094691022946895, k2=-5.0, k3=40.0, edge1=-0.0127, edge2=0.0031)
        a, b = make_magnet("dipole", 0.4178302891796566, **g), make_magnet("dq", 0.4178302891796566, **g)
        self.assertTrue(a.sector)
        self.assertAlmostEqual(a.k2, -5.0, places=12); self.assertAlmostEqual(a.k3, 40.0, places=10)
        self.assertEqual(a.body(self.ST), b.body(self.ST))

    def test_kicker_static_dipole(self):
        """mat_B прямого элемента = дипольный кик: без мультиполей — «ящик» корректора, с ними — член θ0/L
        кик-тела. У опорной частицы Δpx = θ0 в обоих случаях."""
        box = make_magnet("kicker", 0.1, angle=1e-3)
        self.assertFalse(box.kick_sector)
        self.assertAlmostEqual(box.body((0.0,) * 6)[1], box.theta0, delta=1e-15)
        kick = make_magnet("kicker", 0.1, angle=1e-3, k2=30.0)
        self.assertTrue(kick.kick_sector)
        self.assertAlmostEqual(kick.body((0.0,) * 6)[1], kick.theta0, delta=1e-8)   # секступоль на смещении θL/2

    def test_symplectic_new_paths(self):
        for m in (make_magnet("kicker", 0.1, angle=1e-3, k1=0.5, k2=30.0), make_magnet("dq", 0.4, k1=-1.5),
                  make_magnet("sext", 0.166, k1=0.8, k2=-136.0),
                  make_magnet("dq", 1.0, angle=0.0247680586728496, k1=-1.96, k2=3.0, k3=150.0,
                              edge1=-0.01168, edge2=-0.01168)):
            M = jacobian4(m.body, TestSymplecticity.BASE)
            self.assertLess(float(np.max(np.abs(M.T @ J4 @ M - J4))), 1e-6, m.kind)

    def test_ring_matrix_gradient_any_kind(self):
        """Линейная оптика: K1 у секступоля/kicker/dq с θ0=0 — толстая линза (раньше дрейф) = якобиан тела."""
        import ring_matrix as rm
        for kind in ("sext", "kicker", "dq"):
            m = make_magnet(kind, 0.3, k1=0.4)     # слабый градиент: ошибка Йошиды-4 (N=5) ≪ допуска
            _, R = rm.element_matrix(m)
            F = jacobian4(m.body, (0.0,) * 6, h=1e-6)
            self.assertLess(float(np.max(np.abs(R[:4, :4] - F))), 1e-6, kind)

    def test_ring_map_follows_field(self):
        """Ряды ring_map у kicker с полем = тело ядра (раньше kicker в рядах был дрейфом)."""
        import ring_map as rmap
        mp = rmap.RingMap(None, order=4); da = mp.da
        m = make_magnet("kicker", 0.3, k1=1.2, k2=40.0, k3=500.0)
        ser = mp.element(da.identity(), m)
        z = (1e-3, 2e-4, 0.5e-3, -1e-4, 0.0, 0.0)
        val = [s[0] for s in da.compose(ser, [da.const(v) for v in z])]
        self.assertLess(max(abs(a - b) for a, b in zip(val[:4], m.body(z)[:4])), 1e-9)

    def test_importer_multipoles_any_type(self):
        import s2lattice_to_db as s2
        QP = s2.QP
        q = {"type": "KQUSE", "L": 0.3, "K1": 2.0, "K2": 15.0}
        self.assertEqual(s2.kind_of(q), "quad")
        self.assertAlmostEqual(s2.mat_of("quad", q, 0.3)["mat_S"] * QP, 15.0, places=12)
        b = {"type": "CSBEND", "L": 1.0, "ANGLE": 0.025, "K2": 3.0, "K3": 150.0}   # K2/K3 без K1
        self.assertEqual(s2.kind_of(b), "dipole")
        mb = s2.mat_of("dipole", b, 1.0)
        self.assertAlmostEqual(mb["mat_S"] * QP, 3.0, places=12)
        self.assertAlmostEqual(mb["mat_O"] * QP, 150.0, places=10)
        self.assertEqual(s2.kind_of({"type": "KSEXT", "L": 0.1, "K1": 0.5}), "sext")   # градиент — не слот корректора
        self.assertEqual(s2.kind_of({"type": "KSEXT", "L": 0.1}), "kicker")
        self.assertEqual(s2.active_of("quad", q), "k1|k2")

    def test_importer_fractional_multipoles(self):
        """F1…F3 при XREFERENCE (как elegant): профиль поля на радиусе XREF = 1 + F1 + F2 + F3."""
        import s2lattice_to_db as s2
        e = {"type": "CSBEND", "L": 1.0, "ANGLE": 0.02, "XREFERENCE": 0.01, "F1": 0.1, "F2": 0.02, "F3": 0.003}
        K = s2.lte_multipoles(e)
        rho, xr = 1.0 / 0.02, 0.01
        prof = sum(K[n] * rho * xr ** (n + 1) / math.factorial(n + 1) for n in range(3))
        self.assertAlmostEqual(prof, 0.1 + 0.02 + 0.003, places=12)
        self.assertEqual(s2.lte_multipoles({"type": "KQUAD", "L": 0.3, "F1": 0.1, "XREFERENCE": 0.01}),
                         (0.0, 0.0, 0.0))                     # дробная форма — только у изгиба

    def test_importer_reports_unused(self):
        import s2lattice_to_db as s2
        e = {"type": "CSBEND", "L": 1.0, "ANGLE": 0.02, "K4": 10.0, "TILT": 0.0, "DX": 1e-4, "N_SLICES": 5,
             "_str": ["SYSTEMATIC_MULTIPOLES"]}
        self.assertEqual(s2.unused_params(e), ["DX", "K4", "SYSTEMATIC_MULTIPOLES"])
        self.assertEqual(s2.unused_params({"type": "KQUAD", "L": 0.3, "F1": 0.1}), ["F1"])

    def test_importer_parse_comments_and_skipped(self):
        import s2lattice_to_db as s2, tempfile
        txt = ('Q1: KQUAD, L=0.3, K1=2.0 ! K2=99\nM1: MULT, L=0.0, KNL=0.1, ORDER=2\n'
               'S1: KSEXT, L=0.1, SYSTEMATIC_MULTIPOLES="m.sdds"\nring: LINE=(Q1,M1,S1)\n')
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "t.lte")
            with open(p, "w", encoding="utf-8") as f:
                f.write(txt)
            old = s2.LTE; s2.LTE = p
            try:
                elems, seq, skipped = s2.parse()
            finally:
                s2.LTE = old
        self.assertNotIn("K2", elems["Q1"])                  # «!» — комментарий
        self.assertEqual(skipped["M1"][0], "MULT")
        self.assertEqual(elems["S1"]["_str"], ["SYSTEMATIC_MULTIPOLES"])
        self.assertEqual(seq, ["Q1", "M1", "S1"])

    def test_flatten_kquse_and_lost(self):
        import lte_flatten as lf, tempfile
        txt = ('Q1: QUAD, L=0.3, K1=2.0, K2=15.0\nB1: SBEN, L=1.0, ANGLE=0.02, K3=150.0, K4=7.0, '
               'XREFERENCE=0.01, F2=0.01\nR: LINE=(Q1,B1)\n')
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "t.lte")
            with open(p, "w", encoding="utf-8") as f:
                f.write(txt)
            out, rep = lf.flatten(p, "R")
        self.assertIn("Q1: KQUSE", out)                       # у KQUAD нет K2 в elegant
        self.assertIn("K3=150", out); self.assertIn("F2=0.01", out); self.assertIn("XREFERENCE=0.01", out)
        self.assertEqual(rep["не перенесено параметров (типов эл.)"], {"K4": 1})


class _LinearOpticsPlant:
    """Синтетический plant оптики: observable = t0 + M·u + d (линейная модель с известным откликом M).

    Нужен ТОЛЬКО для юнит-теста контура: даёт детерминированную проверку IntegralSVD+Scheduler+ref без
    дорогого кольца. M — «истинная» матрица отклика (её же отдаёт build_response), u — вклад контура
    (state.actual по квад-актуаторам), d — синтетический увод Δk (имитация дрейфа градиентов)."""

    def __init__(self, M, t0, d, ids):
        self.M = np.asarray(M, float); self.t0 = np.asarray(t0, float)
        self.d = np.asarray(d, float); self.ids = list(ids)

    def _u(self, state):
        return np.array([state.actual[i] for i in self.ids])

    def _measure(self, state):
        state.observables["tune"] = self.t0 + self.M @ self._u(state) + self.d

    def schema(self):
        from control.state import Schema
        return Schema(self.ids)

    def history(self):
        from control.state import History
        return History(["opt"], moments=("x",))

    def reset(self, state):
        self._measure(state)

    def step(self, state, dt):
        self._measure(state)

    def build_response(self, actuators, observables):
        from control.controller import ResponseMatrix
        cols = [self.M[:, self.ids.index(a)] for a in actuators]
        R = np.column_stack(cols)
        return ResponseMatrix(R, [f"tune.{i}" for i in range(R.shape[0])], list(actuators))

    def fingerprint(self):
        return ("linopt", tuple(self.ids))


class TestOpticsLoopControl(unittest.TestCase):
    """Контур оптики (IntegralSVD + Scheduler + ref) на синтетическом Δk — быстрая, детерминированная.

    Проверяет: интегральный SVD-регулятор с уставкой (ref) сводит observable к ЦЕЛИ (не к нулю) при
    известной матрице отклика — тот же плагин, что орбитный FOFB, с векторным сенсором `tune`. Это ядро
    трёх новых контуров (квад/секступоль/октуполь); кольцевую правильность знака/масштаба отклика
    проверяет TestOpticsPlant, а сходимость на реальной машине — control/optics_loops_demo.py."""

    def _run(self, gain):
        from control.state import ExperimentState
        from control.scheduler import Scheduler
        from control.controllers.integral_svd import IntegralSVD
        ids = ["quad.A.dk", "quad.B.dk"]
        M = np.array([[3.0, 1.2], [-0.6, -2.4]])          # обусловленная 2×2 (разные знаки — как пара QF/QD)
        t0 = np.array([0.31, 0.22]); d = np.array([0.02, -0.015])
        plant = _LinearOpticsPlant(M, t0, d, ids)
        state = ExperimentState(plant.schema(), history=plant.history())
        state.refs["tune.target"] = t0.copy()             # уставка = проектные частоты (НЕ ноль)
        sch = Scheduler(plant, state, dt=1.0)
        sch.add(IntegralSVD(name="tune", sensor="tune", actuator_key="quad.", gain=gain,
                            rcond=1e-6, ref="tune.target"), rate_hz=1.0)
        e0 = float(np.linalg.norm(state.observables["tune"] - t0))
        errs = [e0]
        for _ in range(30):
            sch.step()
            errs.append(float(np.linalg.norm(state.observables["tune"] - t0)))
        return t0, state.observables["tune"].copy(), errs

    def test_converges_to_target(self):
        """‖tune − уставка‖ падает ниже 1e-9 (синтетический увод d полностью скомпенсирован)."""
        t0, final, errs = self._run(gain=0.6)
        self.assertGreater(errs[0], 1e-3, "в начале увод должен присутствовать")
        self.assertLess(errs[-1], 1e-9, "контур обязан свести увод к машинному нулю")
        self.assertTrue(all(errs[i + 1] <= errs[i] + 1e-12 for i in range(len(errs) - 1)),
                        "ошибка должна монотонно убывать (устойчивый интегральный контур)")

    def test_tracks_reference_not_zero(self):
        """Контур ведёт observable к УСТАВКЕ (ref), а не к нулю — это и даёт каскад контуров."""
        t0, final, errs = self._run(gain=0.6)
        np.testing.assert_allclose(final, t0, atol=1e-9)
        self.assertGreater(float(np.linalg.norm(final)), 0.3,
                           "цель далека от нуля — доказывает слежение за ref, а не зануление")


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет lattice_configs.csv — пропуск оптического plant на кольце")
class TestOpticsPlant(unittest.TestCase):
    """OpticsPlant на кольце: аналитическая оценка оптики на ВОЗМУЩЁННОЙ копии кольца реагирует на
    градиентные актуаторы (quad.<fam>.dk → Δk1). Решётка Сибири (№2, мелкая) — быстрый фикстур.

    Сторож регрессии ключевого решения Stage A: оптику считаем на _python_ring()-КОПИИ с внесённым
    Δk, а НЕ через apply_perturb (он доходит только до C++-трекера, аналитическое кольцо его не видит).
    Если кто-то «упростит» OpticsPlant обратно на apply_perturb/живое кольцо — отклик обнулится и тест
    упадёт. (Вертикальный νy и хроматизм на №2 вырождены — аналитическое кольцо Сибири не отдаёт k2 и
    вертикальный k1 как живые ручки; эти каналы проверяет optics_loops_demo на рабочей №26.)"""

    LAT, NSL = 2, 6

    @classmethod
    def setUpClass(cls):
        from control.ring_model import RingModel
        from control.optics_plant import OpticsPlant
        cls.rm = RingModel(lattice=cls.LAT, nsl=cls.NSL)
        cls.plant = OpticsPlant(model=cls.rm, observe=("tune",), order=4)

    @classmethod
    def tearDownClass(cls):
        cls.plant.close()

    def test_nominal_tune_fractional(self):
        """Проектные частоты чистого кольца — осмысленные дробные числа в (0, 1)."""
        nux, nuy = self.plant.nominal()["tune"]
        self.assertTrue(0.0 < nux < 1.0 and 0.0 < nuy < 1.0, f"νx={nux}, νy={nuy} вне (0,1)")

    def test_quad_tune_response_positive_nux(self):
        """∂νx/∂k1 > 0 для КАЖДОГО квадрупольного семейства (∝ +βx/4π, не зависит от решётки).

        Заодно отклик НЕ вырожден (|∂νx/∂k1| ~ O(1)) — значит градиентный актуатор реально доходит до
        аналитической оценки (внесён в копию кольца), а не теряется в apply_perturb."""
        R = self.plant.build_response(self.rm.dk_ids, ["tune"]).R
        self.assertEqual(R.shape, (2, len(self.rm.dk_ids)))
        nux_row = R[0]
        self.assertTrue(np.all(nux_row > 1e-4),
                        f"∂νx/∂k1 обязана быть > 0 у всех семейств (βx>0): {nux_row}")
        self.assertGreater(float(np.max(np.abs(nux_row))), 0.1,
                           "отклик νx на Δk1 не должен быть вырожденно мал (актуатор дошёл до оценки)")


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет lattice_configs.csv — пропуск модели полюсов ИД на решётке 26")
class TestUndulatorHardEdgePoles(unittest.TestCase):
    """Полюса ондуляторов — эквивалент «жёсткий край» (undulators/migrate_hardedge_poles.py): длина (8/π²)·λu/2,
    грани θ/2 того же знака, что угол (вертикальный ФОКУС краёв), отдельной линзы UFC нет; фокус-элемент старых
    БД (is_id_focus) — не ручка контура тюна."""

    def test_poles_are_hard_edge_without_lens(self):
        import math
        from control.ring_model import RingModel, is_id_focus, id_devices
        self.assertTrue(is_id_focus("und_UFC")); self.assertFalse(is_id_focus("und_QF1A"))
        rm = RingModel(lattice=26, nsl=2)
        try:
            mags = rm.ring.mags
            devs = id_devices(mags)
            if not devs:
                self.skipTest("в решётке 26 нет ондуляторов")
            self.assertEqual(len(devs), 38)
            self.assertFalse(any(is_id_focus(getattr(m, "dev", "")) for m in mags), "в решётке остался UFC")
            Lp = 8.0 / math.pi ** 2 * 0.009
            for i in devs[0][1]:
                m = mags[i]
                self.assertAlmostEqual(float(m.Leff), Lp, places=9)
                self.assertAlmostEqual(float(m.edge1), 0.5 * float(m.theta0), places=12)   # CSV: 15 знаков
                self.assertGreater(float(m.kEdge1), 0.0)                  # tg(E)·θ/L > 0 — вертикальный фокус
            self.assertIn("quad.und_QF1A.dk", rm.dk_ids)
        finally:
            rm.close()


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет lattice_configs.csv — пропуск отклика тюна на зазор ИД на решётке 26")
class TestUndulatorGapTune(unittest.TestCase):
    """Зазор планарного ондулятора двигает только ВЕРТИКАЛЬ: νy и ξy (горизонталь — дрейф при любом зазоре: грани θ/2
    полюсов гасят 1/ρ² при любом масштабе поля), а линейный член кокпита R_gap·(fac − 1) совпадает с полным
    пересчётом аналитической модели (ring_map) на тех же зазорах. Хроматизм — через бета-биение в секступолях."""

    def test_gap_moves_only_vertical_and_cockpit_term_matches(self):
        import types
        import ring_map as rmap
        from control.optics_plant import OpticsPlant
        from control.composite_plant import CompositePlant
        op = OpticsPlant(lattice=26, nsl=2, observe=("tune", "chroma"), order=2)
        try:
            if len(op._und) < 20:
                self.skipTest("в решётке 26 нет ондуляторов")

            def optics(gaps):
                rm = rmap.RingMap(op._perturbed({}, {}, {}, gaps), 2)
                ch = rm.chromaticity(rm.one_turn())
                return np.array([ch["nux"], ch["nuy"], ch["xi_x"][1], ch["xi_y"][1]])

            sub = [op._und[0][0], op._und[19][0]]                       # два ИД на 10 мм, остальные на опорном
            gaps = {g: 10.0 for g in sub}
            d_full = optics(gaps) - optics(None)
            self.assertLess(abs(d_full[0]), 1e-6, "зазор ИД сдвинул горизонтальный тюн")
            self.assertLess(d_full[1], -1e-4, "раскрытие ИД должно снижать νy (слабее верт. фокус)")
            cp = CompositePlant.__new__(CompositePlant)               # только линейный член кокпита, без трекинга
            cp.__dict__.update(optics=op, _gap_key=None, _gap_d={})
            cp._gap_ids, cp._gap_R = op.gap_response(only=sub)
            self.assertEqual(cp._gap_ids, sub)
            state = types.SimpleNamespace(undulators={g: types.SimpleNamespace(gap_mm=v) for g, v in gaps.items()})
            d = cp._gap_shift(state)
            self.assertLess(abs(float(d["tune"][0])), 1e-9)
            self.assertLess(abs(d["tune"][1] - d_full[1]), 0.01 * abs(d_full[1]))
            self.assertLess(abs(d["chroma"][0] - d_full[2]), 1e-6)
            self.assertLess(abs(d["chroma"][1] - d_full[3]), 0.02 * abs(d_full[3]))
        finally:
            op.close()


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет lattice_configs.csv — пропуск канала BSCALE на решётке 26")
class TestUndulatorGapTuneTracking(unittest.TestCase):
    """Живой зазор ИД в трекинге (TbtPlant): команда BSCALE масштабирует угол и грани полюсов (рамки заново) —
    сдвиг тюна C++-кольца = аналитике Σβy·(tgE₁+tgE₂)θ/L·(f²−1)/4π, горизонталь стоит; на опорном зазоре канал
    пуст; дешёвый путь set_bend_scale = полный apply_perturb бит-в-бит. DKV (только k1v) — общий канал ядра."""

    def test_bscale_moves_tracking_tune(self):
        import types
        import ring_cpp as rc
        import ring_analysis as ra
        import ring_response as rr
        import undulator_sr as sr
        from control.tbt_plant import TbtPlant
        from control.ring_model import id_devices
        r = rc.CppRing(lattice=26, nsl=8)
        try:
            devs = dict(id_devices(r.mags))
            if not devs:
                self.skipTest("в решётке 26 нет ондуляторов")
            tp = TbtPlant.__new__(TbtPlant)                            # только логика «зазор → масштаб полюсов»
            tp._und_poles = devs
            tp._und_sr = sr; tp._und_Kref = float(sr.K_of_B0(sr.B0_of_gap(sr.P.gap_ref)))

            def st(g):
                return types.SimpleNamespace(undulators={k: types.SimpleNamespace(gap_mm=g) for k in devs})

            self.assertEqual(tp._und_bscale(st(5.0)), [])             # опорный зазор → канал пуст
            bs = tp._und_bscale(st(10.0))
            self.assertEqual(len(bs), sum(len(v) for v in devs.values()))
            f = bs[0][1]
            py0 = r._python_ring()
            _, dy, _ = rr.tune_response(py0)
            expect = sum(-dy[i] * (py0.mags[i].kEdge1 + py0.mags[i].kEdge2) * (f * f - 1.0) for i, _ in bs)
            j = bs[0][0]; th0 = float(py0.mags[j].theta0)
            tw0 = ra.twiss(r)
            r.apply_perturb(bscales=bs)
            self.assertAlmostEqual(float(r._python_ring().mags[j].theta0), f * th0, places=15)
            tw1 = ra.twiss(r)
            self.assertLess(abs(tw1["nux"] - tw0["nux"]), 1e-5, "масштаб полюсов сдвинул горизонтальный тюн")
            self.assertLess(abs((tw1["nuy"] - tw0["nuy"]) - expect), 0.02 * abs(expect))
            self.assertLess(expect, -1e-3)
            p0 = [[1e-4, 0.0, 5e-5, 0.0, 0.0, 0.0]]
            ref = np.asarray(r.track(p0, 2), float)
            r.apply_perturb(); r.set_bend_scale([(i, 0.7) for i, _ in bs]); r.set_bend_scale(bs)   # без RESET
            self.assertTrue(np.array_equal(np.asarray(r.track(p0, 2), float), ref))
        finally:
            r.apply_perturb(); r.close()

    def test_dkv_vertical_only(self):
        """DKV меняет только вертикальный градиент k1v (описание следует за сервером), DK — обе плоскости."""
        import ring_cpp as rc
        r = rc.CppRing(lattice=26, nsl=2)
        try:
            j = next(i for i, m in enumerate(r.mags) if str(getattr(m, "kind", "")) == "quad")
            k1_0, k1v_0 = float(r.mags[j].k1), float(r.mags[j].k1v)
            r.apply_perturb(dkvs=[(j, 2e-3)])
            m = r._python_ring().mags[j]
            self.assertAlmostEqual(float(m.k1), k1_0, places=14)
            self.assertAlmostEqual(float(m.k1v), k1v_0 + 2e-3, places=14)
            r.apply_perturb(); r.add_perturb(dkvs=[(j, 1e-3)]); r.add_perturb(dkvs=[(j, 1e-3)])
            self.assertAlmostEqual(float(r._python_ring().mags[j].k1v), k1v_0 + 2e-3, places=14)
            with self.assertRaises(ValueError):
                r.add_perturb(kicks=[(j, 1e-6)])                      # кик — не аддитивный канал
            r.apply_perturb(dks=[(j, 1e-3)])
            m = r._python_ring().mags[j]
            self.assertAlmostEqual(float(m.k1), k1_0 + 1e-3, places=14)
            self.assertAlmostEqual(float(m.k1v), k1v_0 + 1e-3, places=14)
        finally:
            r.apply_perturb(); r.close()

    def test_per_device_slices_parity(self):
        """SS_NSL_DEV (срезы по типу устройства — полюса ИД на 1 срезе): C++ и Python-эталон режут одинаково
        (оборот совпадает до 1e-10), кусков меньше, тюн почти не меняется."""
        import ring_cpp as rc
        import ring_analysis as ra
        from control.tbt_plant import ID_POLE_DEVS
        poles = {d: 1 for d in ID_POLE_DEVS}
        c = rc.CppRing(lattice=26, nsl=8, nsl_dev=poles)
        c8 = rc.CppRing(lattice=26, nsl=8)
        saved = {k: os.environ.get(k) for k in ("SS_SECTOR_NSL", "SS_NSL_DEV")}
        try:
            if not any(str(getattr(m, "dev", "")) in poles for m in c8.mags):
                self.skipTest("в решётке 26 нет ондуляторов")
            self.assertLess(c.n_pieces, c8.n_pieces)
            os.environ["SS_SECTOR_NSL"] = "8"; os.environ["SS_NSL_DEV"] = c._nsl_dev_env()
            p0 = [[2e-4, 1e-5, -1e-4, 2e-6, 0.0, 5e-4]]
            d = np.max(np.abs(np.asarray(c.track(p0, 1), float) - np.asarray(ra.Ring(26).track(p0, 1), float)))
            self.assertLess(d, 1e-10, f"C++ ≠ Python при SS_NSL_DEV: {d}")
            os.environ.pop("SS_NSL_DEV")
            self.assertLess(abs(ra.twiss(c)["nux"] - ra.twiss(c8)["nux"]), 1e-6)
        finally:
            for k, v in saved.items():
                os.environ.pop(k, None) if v is None else os.environ.update({k: v})
            c.close(); c8.close()

    def test_set_kicks_equals_full_apply(self):
        """set_kicks без RESET (смена корректоров FOFB) даёт ТОТ ЖЕ трекинг, что полный apply_perturb, бит в бит;
        описание mags следует за ним (последний кик выигрывает)."""
        import ring_cpp as rc
        from orbit_correct import corrector_indices
        r = rc.CppRing(lattice=26, nsl=2)
        try:
            cj = corrector_indices(r)[:3]
            if len(cj) < 3:
                self.skipTest("нет корректоров")
            p0 = [[1e-5, 0.0, -1e-5, 0.0, 0.0, 0.0]]
            A = [(cj[0], 2e-5), (cj[1], -1e-5)]; B = [(cj[0], -3e-5), (cj[2], 1e-5)]
            r.apply_perturb(kicks=B, vkicks=[(cj[1], 4e-6)])
            ref = np.asarray(r.track(p0, 3), float)
            r.apply_perturb(kicks=A)                                     # было A, затем дешёво → B
            r.set_kicks(kicks=[(cj[0], -3e-5), (cj[1], 0.0), (cj[2], 1e-5)], vkicks=[(cj[1], 4e-6)])
            got = np.asarray(r.track(p0, 3), float)
            self.assertTrue(np.array_equal(got, ref), f"set_kicks ≠ apply_perturb: {np.max(np.abs(got - ref))}")
            self.assertEqual(float(r._python_ring().mags[cj[1]].hkick), 0.0)
            self.assertEqual(float(r._python_ring().mags[cj[1]].vkick), 4e-6)
        finally:
            r.apply_perturb(); r.close()

    def test_apply_cheap_paths(self):
        """Дешёвые пути TbtPlant._apply без RESET: движение челюстей — только изменившиеся полюса (set_bend_scale,
        вернувшийся к опорному = 1), смена корректоров — только изменившиеся кики (set_kicks, снятый кик = 0);
        смена «прочих» каналов (dks/…) — полный apply_perturb с текущими киками и масштабом полюсов."""
        from control.tbt_plant import TbtPlant
        calls = []

        class _Ring:
            def apply_perturb(self, **kw): calls.append(("apply", kw))
            def set_bend_scale(self, pairs): calls.append(("bscale", list(pairs)))
            def set_kicks(self, **kw): calls.append(("set", kw))

        tp = TbtPlant.__new__(TbtPlant)
        tp.ring = _Ring(); tp._last_kick = None; tp._apply_rf = lambda s: None
        cfg = {"kk": [(1, 0.0), (2, 5e-7)], "vv": [(1, 0.0)], "bs": [(7, 0.9)], "x": {}}
        tp.kick_lists = lambda s: (list(cfg["kk"]), list(cfg["vv"]), dict(cfg["x"], bscales=list(cfg["bs"])))
        tp._apply(None)
        self.assertEqual(calls[-1], ("apply", dict(kicks=[(1, 0.0), (2, 5e-7)], vkicks=[(1, 0.0)], bscales=[(7, 0.9)])))
        n = len(calls); tp._apply(None); self.assertEqual(len(calls), n)          # ничего не изменилось
        cfg["bs"] = [(9, 0.8)]; tp._apply(None)                                  # одни едут, другие вернулись
        self.assertEqual(calls[-1], ("bscale", [(7, 1.0), (9, 0.8)]))
        cfg["kk"] = [(1, 1e-6)]; cfg["vv"] = [(1, 2e-6)]; tp._apply(None)       # FOFB сменил корректоры
        self.assertEqual(calls[-1], ("set", dict(kicks=[(1, 1e-6), (2, 0.0)], vkicks=[(1, 2e-6)])))
        cfg["x"] = {"dks": [(5, 1e-4)]}; tp._apply(None)                         # другой канал → полный путь
        self.assertEqual(calls[-1][0], "apply")
        self.assertEqual(calls[-1][1]["bscales"], [(9, 0.8)])
        self.assertEqual(calls[-1][1]["kicks"], [(1, 1e-6)])


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "fb_experiments.csv")),
                     "нет fb_experiments.csv — пропуск конфига режима 4")
class TestMode4Config(unittest.TestCase):
    """Режим 4: загрузка конфига эксперимента ОС из БД по ключу + соблюдение подписки рекордерами."""

    def test_config_roundtrip(self):
        """load(1) собирает мастер+сателлиты: решётка, контуры, возмущения, подписка; plant по умолчанию tbt."""
        from control import fb_config
        cfg = fb_config.load(1)
        self.assertEqual(cfg.lattice_id, 26)
        self.assertGreater(cfg.steps, 0)
        self.assertEqual(cfg.plant, "tbt")
        self.assertEqual({l.name for l in cfg.enabled_loops()}, {"fofb_x", "fofb_y"})
        self.assertIn("ground_vibration", {c["name"] for c in cfg.disturbance_spec})
        self.assertIn("screen", {r.signal for r in cfg.enabled_records()})

    def test_optics_experiment_config(self):
        """load(2) = оптический эксперимент: plant=optics, дрейф градиентов, контуры tune/chroma."""
        from control import fb_config
        cfg = fb_config.load(2)
        self.assertEqual(cfg.plant, "optics")
        self.assertGreater(cfg.drift[0], 0.0)                 # drift_k1 прочитан
        self.assertEqual(len(cfg.drift), 3)
        self.assertEqual({l.name for l in cfg.enabled_loops()}, {"tune", "chroma"})   # adts выключен
        self.assertEqual({l.actuator_key for l in cfg.enabled_loops()}, {"quad.", "sext."})

    def test_vector_recorder(self):
        """TuneRecorder пишет компоненты векторной наблюдаемой tune.x/tune.y из state.observables."""
        import types
        from control import recorders
        rec = recorders.TuneRecorder(params="", cadence="per_window")
        st = types.SimpleNamespace(observables={"tune": np.array([0.31, 0.22])})
        rec.sample(st, 0, None); rec.sample(st, 1, None)
        rows = rec.result_rows()
        self.assertEqual(len(rows), 4)                         # 2 компоненты × 2 окна
        d = {(s, w): v for s, w, v in rows}
        self.assertAlmostEqual(d[("tune.x", 0)], 0.31)
        self.assertAlmostEqual(d[("tune.y", 1)], 0.22)

    def test_subscription_honored(self):
        """recorders.build берёт только enabled; отключённый screen НЕ инстанцируется, неизвестный сигнал пропущен."""
        from control import fb_config, recorders
        R = fb_config.Record
        recs = recorders.build([R("orbit_rms", "", "per_window", True),
                                R("screen", "SCR_U19", "final", False),   # отключён
                                R("sf", "channel=b1", "post", True)])      # нереализован в v1
        names = [type(r).__name__ for r in recs]
        self.assertEqual(names, ["OrbitRmsRecorder"], f"подписка нарушена: {names}")
        self.assertNotIn("ScreenRecorder", names, "отключённый screen не должен считаться")

    def test_rf_experiment_config(self):
        """load(3/4) = длина кольца плывёт: возмущение circumference; 4 — + контур ВЧ-частоты rf.delta→rf.freq."""
        from control import fb_config
        c3, c4 = fb_config.load(3), fb_config.load(4)
        for c in (c3, c4):
            self.assertTrue(c.relative_orbit)
            self.assertEqual([d["quantity"] for d in c.disturbance_spec], ["circumference"])
            self.assertIn("rf", {r.signal for r in c.enabled_records()})
        self.assertEqual({l.name for l in c3.enabled_loops()}, {"fofb_x", "fofb_y"})
        rf = [l for l in c4.enabled_loops() if l.name == "rf"]
        self.assertEqual(len(rf), 1)
        self.assertEqual((rf[0].sensor, rf[0].actuator_key), ("rf.delta", "rf.freq"))
        import control.mode4_run as m4
        self.assertEqual(type(m4.make_loop(rf[0])).__name__, "RfFrequencyLoop")   # класс — по датчику
        self.assertFalse(fb_config.load(1).relative_orbit)                        # прежние опыты — как были

    def test_floor_rf_pair_config(self):
        """load(5/6) = пол горизонтали: BPM абсолютно, но пучок на старте центрирован на CO; 6 — + контур ВЧ.
        Прежние опыты center_bunch не задают (None → как relative_orbit, поведение не меняется)."""
        from control import fb_config
        c5, c6 = fb_config.load(5), fb_config.load(6)
        for c in (c5, c6):
            self.assertFalse(c.relative_orbit); self.assertIs(c.center_bunch, True)
        self.assertNotIn("rf", {l.name for l in c5.enabled_loops()})
        self.assertIn("rf", {l.name for l in c6.enabled_loops()})
        self.assertIsNone(fb_config.load(1).center_bunch)
        self.assertIsNone(fb_config.load(3).center_bunch)

    def test_orbit_dc_recorder(self):
        """OrbitRmsRecorder: orbit_dc — СКО орбиты, усреднённой по второй половине окон (колебание гасится)."""
        import types
        from control import recorders
        rec = recorders.OrbitRmsRecorder()
        base = np.array([1e-6, -1e-6, 2e-6, -2e-6])
        osc = np.array([5e-6, 5e-6, -5e-6, -5e-6])
        for w in range(8):                                     # статика + знакопеременное колебание
            o = base + (osc if w % 2 else -osc)
            rec.sample(types.SimpleNamespace(observables={"ebpm.x": o, "ebpm.y": 0.5 * o}), w, None)
        rec.finalize(None, None)
        d = {s: v for s, w, v in rec.result_rows() if s.startswith("orbit_dc")}
        self.assertAlmostEqual(d["orbit_dc.x"], float(np.sqrt(np.mean(base ** 2))) * 1e6, places=9)
        self.assertAlmostEqual(d["orbit_dc.y"], 0.5 * float(np.sqrt(np.mean(base ** 2))) * 1e6, places=9)


class TestRfFrequencyLoop(unittest.TestCase):
    """Контур ВЧ-частоты (control/controllers/rf_frequency.py) и возмущение длины кольца — без 6D-кольца."""

    def test_circumference_disturbance(self):
        import types
        import disturbance as dist
        m = types.SimpleNamespace(Leff=0.1, theta0=0.0, k1=0.0, k2=0.0, k3=0.0)
        ring = types.SimpleNamespace(n_mag=3, kinds=["quad"] * 3, s_out=[1.0, 2.0, 3.0], mags=[m, m, m])
        spec = [dict(name="tide", target="ring", plane="", form="tone", correlation="common",
                     quantity="circumference", amplitude=2e-5, freq_hz=7.5, phase_deg=0.0)]
        d = dist.Disturbance(spec, ring, seed=1)
        t = 0.01
        self.assertAlmostEqual(d.circumference(t, 1e-4), 2e-5 * np.sin(2 * np.pi * 7.5 * t), places=15)
        dx, dy = d.offsets(t, 1e-4)
        self.assertEqual(float(np.abs(dx).max() + np.abs(dy).max()), 0.0)        # не трогает магниты
        self.assertEqual(d.field(t, 1e-4), {})
        self.assertEqual(dist.Disturbance([], ring).circumference(t, 1e-4), 0.0)

    def test_rf_phase_amp_disturbance(self):
        """Шум ВЧ (quantity=rf_phase / rf_amp): тоны — сигналы ядра (waveforms.Wave), блуждания — сдвиг на такт;
        адрес rf.phase — актуатор (act.rf.phase), как rf.freq."""
        import types
        import disturbance as dist
        from synchrotronsim.addresses import canonical
        m = types.SimpleNamespace(Leff=0.1, theta0=0.0, k1=0.0, k2=0.0, k3=0.0)
        ring = types.SimpleNamespace(n_mag=3, kinds=["quad"] * 3, s_out=[1.0, 2.0, 3.0], mags=[m, m, m])
        spec = [dict(name="llrf50", target="ring", plane="", form="tone", correlation="common", quantity="rf_phase",
                     amplitude=0.02, freq_hz=50.0, phase_deg=30.0),
                dict(name="llrf_v", target="ring", plane="", form="tone", correlation="common", quantity="rf_amp",
                     amplitude=1e-4, freq_hz=985.0, phase_deg=0.0),
                dict(name="drift", target="ring", plane="", form="walk", correlation="common", quantity="rf_phase",
                     amplitude=0.01, freq_hz=1.0, phase_deg=0.0)]
        d = dist.Disturbance(spec, ring, seed=1)
        ph, am = d.rf_waves()
        t = 0.0123
        self.assertAlmostEqual(ph(t), 0.02 * np.sin(2 * np.pi * 50 * t + np.radians(30)), places=14)
        self.assertAlmostEqual(am(t), 1e-4 * np.sin(2 * np.pi * 985 * t), places=16)
        o1 = d.rf_offsets(0.0, 1e-3); o2 = d.rf_offsets(1e-3, 1e-3)
        self.assertEqual(o1[1], 0.0); self.assertNotEqual(o1[0], o2[0])                 # блуждание фазы идёт
        dx, dy = d.offsets(t, 1e-4)
        self.assertEqual(float(np.abs(dx).max() + np.abs(dy).max()), 0.0)             # магниты не трогает
        self.assertEqual(d.circumference(t, 1e-4), 0.0)
        self.assertEqual(dist.Disturbance([], ring).rf_waves(), (None, None))
        self.assertEqual(canonical("rf.phase"), "act.rf.phase")
        self.assertEqual(canonical("rf.phase.slew"), "act.rf.phase.slew")

    def test_delta_estimate_projection(self):
        from control.controllers.rf_frequency import delta_estimate
        eta = np.array([0.0, 0.02, 0.01, -0.005, 0.0])
        self.assertAlmostEqual(delta_estimate(eta * 3e-4, eta), 3e-4, places=15)  # чистая дисперсионная орбита
        bump = np.array([1e-6, 0.0, 0.0, 0.0, -1e-6])                            # орбита ⊥ η — энергию не меняет
        self.assertAlmostEqual(delta_estimate(eta * 1e-4 + bump, eta), 1e-4, places=15)

    def test_loop_converges_on_static_plant(self):
        """Интегратор с бокс-фильтром на статическом plant δ̂ = d + R·Δf сходится к Δf = −d/R."""
        import types
        from control import Schema, ResponseMatrix
        from control.controllers.rf_frequency import RfFrequencyLoop
        R = -5.6e-5                                                              # dδ/dΔf, 1/Гц (СИЛА-26)
        res = types.SimpleNamespace(response=lambda a, o: ResponseMatrix([[R]], ["rf.delta.0"], a))
        lp = RfFrequencyLoop(gain=0.5)
        lp.setup(res, Schema(["corr.000.hkick", "rf.freq"])); lp.reset()
        self.assertEqual(lp.act, ["rf.freq"])
        self.assertIn("rf.delta", lp.provides().observables)
        d = -3.5e-4                                                              # ΔC = 20 мкм ⇒ δ ≈ −3.5e-4
        u = 0.0
        for _ in range(80):
            view = types.SimpleNamespace(read=lambda s: np.array([d + R * u]), ref=lambda n: None)
            u = lp.update(0.0, view)["rf.freq"]
        self.assertAlmostEqual(u, -d / R, delta=1e-3 * abs(d / R))               # ≈ −6.25 Гц


class TestMode4Store(unittest.TestCase):
    """Режим 4: писатель результатов — идемпотентность по ключу (перезапись, не дублирование) во ВРЕМЕННОЙ БД."""

    def setUp(self):
        import tempfile
        from control import fb_store
        self.fb_store = fb_store
        self._tb, self._res = fb_store.TB, fb_store.RES
        self.tmp = tempfile.mkdtemp()
        fb_store.TB = self.tmp
        fb_store.RES = os.path.join(self.tmp, "res")

    def tearDown(self):
        import shutil
        self.fb_store.TB, self.fb_store.RES = self._tb, self._res
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_results_keyed_rewrite_is_idempotent(self):
        """Двойная запись одного fb_exp_id не плодит строк; чужой эксперимент сохраняется."""
        rowsA = [("orbit_rms.x", 0, 1.0), ("orbit_rms.x", 1, 2.0)]
        self.fb_store.write_results(1, rowsA)
        self.fb_store.write_results(1, rowsA)                  # повтор
        self.fb_store.write_results(2, [("light.x", 0, 9.0)])  # чужой эксперимент
        r1 = self.fb_store.read_results(1); r2 = self.fb_store.read_results(2)
        self.assertEqual(len(r1["orbit_rms.x"][1]), 2, "повторная запись не должна дублировать")
        self.assertEqual(r2["light.x"][1], [9.0], "чужой эксперимент обязан сохраниться")
        self.fb_store.write_results(1, rowsA)                  # ещё раз — exp2 не трогаем
        self.assertEqual(self.fb_store.read_results(2)["light.x"][1], [9.0])

    def test_artifact_roundtrip(self):
        """write_artifact → .npz + манифест; read_artifacts читает массив; повтор не дублирует строку."""
        self.fb_store.write_artifact(1, "screen", {"ideal": np.ones((3, 3))}, meta="t")
        self.fb_store.write_artifact(1, "screen", {"ideal": np.zeros((3, 3))}, meta="t")  # перезапись
        got = self.fb_store.read_artifacts(1)
        self.assertIn("screen", got)
        np.testing.assert_array_equal(got["screen"]["ideal"], np.zeros((3, 3)))
        import csv
        with open(os.path.join(self.tmp, "fb_artifacts.csv"), encoding="utf-8-sig") as f:
            rows = [r for r in csv.reader(f, delimiter=";")][1:]
        self.assertEqual(len([r for r in rows if r and r[0] == "1"]), 1, "манифест не должен дублировать")


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "..", "configs", "bpm_map_26.json")),
                     "нет bpm_map_26.json — пропуск карты имён BPM")
class TestBpmMap(unittest.TestCase):
    """Карта имён BPM ↔ индексов: имя SP<nn>.BPM<mm> ↔ номер в векторе орбиты, round-trip, sensor_id."""

    def test_name_index_roundtrip(self):
        from control.bpm_map import BpmMap
        m = BpmMap.load(26)
        self.assertEqual(len(m), 400)
        self.assertEqual(len(set(m.names)), len(m), "имена BPM обязаны быть уникальны")
        for name in ("SP01.BPM01", "SP01.BPM06", "SP02.BPM01", "SP10.BPM40"):
            self.assertEqual(m.name(m.index(name)), name, f"round-trip имя↔индекс для {name}")
        self.assertEqual(m.index(5), 5, "int-индекс пропускается как есть")

    def test_sensor_id_and_named(self):
        """Доступ по ground-truth sensor_id и named(vector) → {имя: значение}."""
        from control.bpm_map import BpmMap
        m = BpmMap.load(26)
        idx = m.index("SP01.BPM06")
        self.assertEqual(m.index(m.entries[idx]["sensor_id"]), idx, "sensor_id → тот же индекс, что имя")
        d = m.named(np.arange(len(m), dtype=float))
        self.assertEqual(d["SP01.BPM06"], float(idx), "named() сопоставляет имя значению по его индексу")


class TestLiveStructures(unittest.TestCase):
    """Живые структуры доски для бесконечного режима: NoiseModel (закон шума) + SensorConfig + регионы."""

    def test_noise_model_revision(self):
        """set/touch бампают rev — plant по нему подхватывает смену закона на лету."""
        from control import NoiseModel
        nm = NoiseModel([{"name": "a"}])
        self.assertEqual(nm.rev, 0)
        nm.touch()
        self.assertEqual(nm.rev, 1)
        nm.set([{"name": "b"}, {"name": "c"}])
        self.assertEqual(nm.rev, 2)
        self.assertEqual(len(nm.spec), 2)

    def test_state_has_live_regions(self):
        """ExperimentState даёт позиции sensors (настройки сенсоров) и noise (закон шума)."""
        from control import ExperimentState, Schema, SensorConfig
        st = ExperimentState(Schema(["a"]))
        self.assertEqual(st.sensors, {})
        self.assertIsNone(st.noise)
        st.sensors["ebpm"] = SensorConfig(meas_noise=1e-4, enabled=False, setpoint=0.5)
        self.assertEqual(st.sensors["ebpm"].meas_noise, 1e-4)
        self.assertFalse(st.sensors["ebpm"].enabled)
        self.assertEqual(st.sensors["ebpm"].setpoint, 0.5)

    def test_per_corrector_drive_speed_is_live(self):
        """Карта корректоров + индивидуальный slew-лимит привода: set по pid ограничивает ТОЛЬКО свой
        корректор, apply читает slew каждый такт (→ правка скорости привода подхватывается живьём)."""
        import types
        from control.bpm_map import corrector_entries, BpmMap
        from control import Limits, Schema
        n = 6
        ring = types.SimpleNamespace(
            s_out=list(range(n)),
            mags=[types.SimpleNamespace(center=[float(i), 0.0, 0.0], dev=f"COR{i}", sensor_id=str(100 + i))
                  for i in range(n)])
        cm = BpmMap(corrector_entries(ring, list(range(n)), n_superperiods=2))
        self.assertEqual(len(cm), n)
        self.assertEqual(cm.name(0), "SP01.COR01")
        self.assertEqual(cm.name(3), "SP02.COR01")            # per = n/nsp = 3
        self.assertEqual(cm.index("101"), 1)                   # адресация по sensor_id
        i = cm.index("SP02.COR01")                             # конкретный корректор по имени
        sch = Schema([f"corr.{j:03d}.hkick" for j in range(n)])
        lim = Limits(sch); dt = 1e-3
        lim.set(f"corr.{i:03d}.hkick", slew=1e-4)              # медленный привод этого корректора
        a = lim.apply(np.zeros(n), np.ones(n), dt)
        self.assertAlmostEqual(a[i], 1e-4 * dt)                # ограничен slew*dt
        self.assertEqual(a[0], 1.0)                            # сосед без лимита — мгновенно
        lim.set(f"corr.{i:03d}.hkick", slew=1e-2)              # LIVE: ускорили привод
        a2 = lim.apply(a, np.ones(n), dt)
        self.assertAlmostEqual(a2[i] - a[i], 1e-2 * dt)        # новый кап подхвачен тем же apply


class TestFacilityState(unittest.TestCase):
    """Расширенная структура установки: BeamSnapshot (пучок по линии, запрос по имени магнита) и
    MachineView (lazy положение/поле магнита). Быстрые тесты на фейковых кольце/plant'е — без трекинга."""

    def test_magnet_entries_unique_and_roundtrip(self):
        import types
        from control.bpm_map import magnet_entries, BpmMap
        n = 8
        ring = types.SimpleNamespace(
            circumference=800.0, n_mag=n, s_out=[100.0 * i for i in range(n)],
            mags=[types.SimpleNamespace(center=[float(i), 0.0, 0.0], dev=f"Q{i % 3}", kind="quad")
                  for i in range(n)])          # dev повторяются (Q0/Q1/Q2) → нужен ординал
        mm = BpmMap(magnet_entries(ring, n_superperiods=2))
        self.assertEqual(len(mm), n)
        self.assertEqual(len(set(mm.names)), n, "имена магнитов обязаны быть уникальны (ординал при повторе dev)")
        for i in range(n):
            self.assertEqual(mm.index(mm.name(i)), i)         # round-trip имя↔индекс

    def test_beam_snapshot_query_by_magnet(self):
        from collections import deque
        from control import BeamSnapshot
        from control.bpm_map import BpmMap
        mm = BpmMap([{"index": 0, "name": "m0"}, {"index": 1, "name": "m1"}, {"index": 2, "name": "m2"}])
        s1 = np.arange(4 * 6, dtype=float).reshape(4, 6)      # 4 строки: выходы 3 магнитов + плоскость
        s2 = s1 + 10.0
        bs = BeamSnapshot(deque([s1, s2], maxlen=9), mm)
        np.testing.assert_array_equal(bs.snap, s2)            # snap = последний
        np.testing.assert_allclose(bs.avg, (s1 + s2) / 2)     # avg = среднее по окну
        self.assertEqual(bs.plane(1, "x"), s2[1][0])
        np.testing.assert_array_equal(bs.at_magnet("m1", "exit"), s2[1])    # выход m1 = строка 1 (строка j — выход j)
        np.testing.assert_array_equal(bs.at_magnet("m1", "entry"), s2[0])   # вход m1 = выход m0, строка 0
        np.testing.assert_array_equal(bs.at_magnet("m0", "entry"), s2[3])   # вход первого = плоскость (последняя)

    def test_machine_view_position_and_field(self):
        import types
        from control.bpm_map import BpmMap
        from control.tbt_plant import MachineView
        mm = BpmMap([{"index": 0, "name": "d0"}, {"index": 1, "name": "q1"}])
        ring = types.SimpleNamespace(mags=[
            types.SimpleNamespace(center=[1.0, 0.0, 0.0], theta0=0.01, k1=0.0, k2=0.0, k3=0.0),
            types.SimpleNamespace(center=[2.0, 0.0, 0.0], theta0=0.0, k1=1.5, k2=0.0, k3=0.0)])
        fake = types.SimpleNamespace(magnets=mm, ring=ring,
                                     _applied={"dx": np.array([0.0, 3e-6]), "dy": np.array([0.0, -2e-6]),
                                               "field": {"dks": np.array([0.0, 0.1])}})
        mv = MachineView(fake)
        px, py, pz = mv.position("q1")                        # центр + сдвиг возмущения
        self.assertAlmostEqual(px, 2.0 + 3e-6); self.assertAlmostEqual(py, -2e-6)
        self.assertAlmostEqual(mv.field("q1")["k1"], 1.5 + 0.1)   # номинал k1 + Δ из dks (рябь)
        self.assertAlmostEqual(mv.field("d0")["theta0"], 0.01)    # без применённой Δ — номинал


class TestImperativeLoop(unittest.TestCase):
    """Императивный контур (wants_ctl): читает из доски, пишет в СВОЙ слот через ctl — без возврата словаря.
    Планировщик обнуляет слот перед update и суммирует слоты после → ctl.set доходит до state.actual."""

    class _FakePlant:
        def __init__(self):
            from control import Schema
            self._schema = Schema(["corr.000.hkick", "corr.001.hkick"])

        def schema(self):
            return self._schema

        def history(self):
            return None

        def reset(self, state):
            state.observables["ebpm.x"] = np.array([2.0, -1.0])

        def step(self, state, dt):
            pass

        def fingerprint(self):
            return ("fake",)

    def test_ctl_set_and_ref_reach_state(self):
        from control import ExperimentState, Scheduler, Controller

        class Imp(Controller):
            wants_ctl = True

            def update(self, t, view, ctl):
                m = view.read("ebpm.x")
                ctl.set("corr.000.hkick", -0.5 * float(m[0]))     # пишем СВОЙ слот
                ctl.ref("golden.x", np.array([7.0]))              # уставка другому контуру

        plant = self._FakePlant()
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0)                     # reset() ставит observables
        sch.add(Imp(name="imp"), rate_hz=1.0)
        sch.step()
        self.assertAlmostEqual(state.actual["corr.000.hkick"], -0.5 * 2.0)   # ctl.set → слот → actual
        self.assertEqual(state.actual["corr.001.hkick"], 0.0)               # нетронутый актуатор = 0
        self.assertEqual(float(state.refs["golden.x"][0]), 7.0)             # ctl.ref записал уставку

    def test_return_dict_path_still_works(self):
        """Обратная совместимость: контур БЕЗ wants_ctl по-прежнему возвращает словарь."""
        from control import ExperimentState, Scheduler, Controller

        class Ret(Controller):
            def update(self, t, view):
                return {"corr.001.hkick": 0.3}

        plant = self._FakePlant()
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0)
        sch.add(Ret(name="ret"), rate_hz=1.0)
        sch.step()
        self.assertAlmostEqual(state.actual["corr.001.hkick"], 0.3)


class TestBumplessEnable(unittest.TestCase):
    """Безударное включение контура: после «отпустить» интегратор стартует с нуля (без броска сверх нужной
    поправки), после «заморозить» — продолжает с удержанного вклада (без скачка)."""

    class _Plant:                                   # obs = d + R·Δk: контур гонит obs к нулю → Δk = −d/R
        d, R = 1.0, 2.0

        def __init__(self):
            from control import Schema
            self._schema = Schema(["q.dk"])

        def schema(self):
            return self._schema

        def history(self):
            return None

        def reset(self, state):
            self.step(state, 0.0)

        def step(self, state, dt):
            state.observables["tune"] = np.array([self.d + self.R * state.actual["q.dk"]])

        def fingerprint(self):
            return ("bumpless",)

    def _run(self):
        from control import ExperimentState, Scheduler
        from control.controllers.integral_svd import IntegralSVD

        class Loop(IntegralSVD):
            def setup(self, resources, schema):
                self.act = ["q.dk"]; self.writes = self.act
                self.P = np.array([[1.0 / TestBumplessEnable._Plant.R]]); self.u = np.zeros(1)

        plant = self._Plant()
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0)
        sch.add(Loop(name="tune", sensor="tune", actuator_key="q.", gain=0.7), rate_hz=1.0, enabled=False)
        return sch, state

    def test_release_then_enable_has_no_overshoot(self):
        sch, state = self._run()
        sch.set_enabled("tune", True)
        for _ in range(40):
            sch.step()
        target = -self._Plant.d / self._Plant.R
        self.assertAlmostEqual(state.actual["q.dk"], target, places=9)
        sch.set_enabled("tune", False)                 # «отпустить» (дефолт): вклад обнулён
        sch.step()
        self.assertEqual(state.actual["q.dk"], 0.0)
        sch.set_enabled("tune", True)                  # безударно: с нуля, как при первом включении
        seq = []
        for _ in range(20):
            sch.step(); seq.append(state.actual["q.dk"])
        self.assertAlmostEqual(seq[0], 0.7 * target, places=9)       # без старого интеграла было бы 1,7·target
        self.assertTrue(all(abs(v) <= abs(target) + 1e-12 for v in seq))   # нет перерегулирования
        self.assertTrue(all(abs(b) >= abs(a) - 1e-12 for a, b in zip(seq, seq[1:])))   # монотонно к цели

    def test_freeze_then_enable_keeps_contribution(self):
        sch, state = self._run()
        sch.set_enabled("tune", True)
        for _ in range(40):
            sch.step()
        held = state.actual["q.dk"]
        sch.set_enabled("tune", False, mode="freeze")  # «заморозить»: вклад держится
        for _ in range(3):
            sch.step()
        self.assertAlmostEqual(state.actual["q.dk"], held, places=12)
        sch.set_enabled("tune", True)
        sch.step()
        self.assertAlmostEqual(state.actual["q.dk"], held, places=9)  # продолжает с удержанного — без скачка

    def test_reenable_before_release_takes_effect_is_continuous(self):
        """Выкл и сразу вкл (без такта между ними): слот ещё не обнулён — интегратор подхватывает его, скачка нет."""
        sch, state = self._run()
        sch.set_enabled("tune", True)
        for _ in range(40):
            sch.step()
        held = state.actual["q.dk"]
        sch.set_enabled("tune", False); sch.set_enabled("tune", True)
        sch.step()
        self.assertAlmostEqual(state.actual["q.dk"], held, places=9)


class TestCompositeLinearInline(unittest.TestCase):
    """CompositePlant (линеаризованная оптика) БЕЗ кольца: объединённая схема, inline-модель
    obs=nominal+drift_off+R·u, диспетчер build_response (ebpm→tbt, оптика→кэш). Логику проверяем на
    инъекции модели (минуя дорогой __init__); сквозной прогон на реальном кольце — opt-in smoke."""

    def _plant(self):
        from control.composite_plant import CompositePlant
        from control.state import Schema
        from control.controller import ResponseMatrix
        cp = object.__new__(CompositePlant)                   # минуем __init__ (без ring_cpp)
        cp._opt_ids = ["quad.F.dk", "quad.G.dk", "sext.S.dk2", "oct.O.dk3"]
        cp._fam = {"tune": ["quad.F.dk", "quad.G.dk"], "chroma": ["sext.S.dk2"], "adts": ["oct.O.dk3"]}
        cp._nominal = {"tune": np.array([0.3, 0.4]), "chroma": np.array([5.0, 6.0]), "adts": np.array([1., 2., 3.])}
        cp._drift_off = {"tune": np.array([0.01, -0.02]), "chroma": np.array([0.5, -0.3]), "adts": np.array([0.1, 0.1, 0.1])}
        cp._R = {"tune": np.array([[2.0, 0.0], [0.0, 3.0]]), "chroma": np.array([[1.0], [1.0]]),
                 "adts": np.array([[1.0], [1.0], [1.0]])}

        class _Tbt:
            def schema(self): return Schema(["corr.000.hkick"])
            def history(self): return None
            def build_response(self, act, obs): return ResponseMatrix(np.eye(len(act)), ["ebpm"], list(act))
        cp.tbt = _Tbt()
        return cp

    def test_union_schema_and_inline_and_dispatch(self):
        from control.state import ExperimentState
        cp = self._plant()
        self.assertEqual(cp.schema().ids, ["corr.000.hkick"] + cp._opt_ids)   # ОБЪЕДИНЕНИЕ актуаторов
        state = ExperimentState(cp.schema())
        state.actual["quad.F.dk"] = 0.1; state.actual["quad.G.dk"] = -0.05
        cp._measure_inline(state)                              # obs = nominal + drift_off + R·u
        exp = cp._nominal["tune"] + cp._drift_off["tune"] + cp._R["tune"] @ np.array([0.1, -0.05])
        np.testing.assert_allclose(state.observables["tune"], exp)
        # диспетчер build_response: оптика → кэш-матрица; орбита → tbt
        self.assertEqual(cp.build_response(["quad.F.dk", "quad.G.dk"], ["tune"]).R.shape, (2, 2))
        self.assertEqual(cp.build_response(["corr.000.hkick"], ["ebpm.x"]).rows, ["ebpm"])
        with self.assertRaises(ValueError):                   # неизвестная оптическая наблюдаемая
            cp.build_response(["x"], ["unknown"])


class TestObserver(unittest.TestCase):
    """Слой Observer: подписка, кастомный экстрактор, общий промежуточный считается один раз (кэш ctx)."""

    def test_subscription_and_custom_extractor(self):
        from control import Observer, ObsSpec, ObsContext, ExperimentState, Schema, OBSERVABLES
        reg = {"a": ObsSpec(("raw_a",), lambda ctx: ctx.get("raw_a")),
               "b": ObsSpec(("raw_a",), lambda ctx: ctx.get("raw_a") * 2),   # кастомная производная
               "c": ObsSpec(("raw_a",), lambda ctx: ctx.get("raw_a") * 99)}  # не подписан
        obs = Observer(registry=reg, subscribe=["a", "b"])
        st = ExperimentState(Schema(["x"]))
        ctx = ObsContext(st, None); ctx.set("raw_a", np.array([3.0]))
        obs.update(st, ctx)
        self.assertEqual(sorted(st.observables), ["a", "b"])              # подписка соблюдена (c не считается)
        np.testing.assert_array_equal(st.observables["b"], np.array([6.0]))  # кастомный экстрактор работает
        # МОДУЛЬНОСТЬ: оптика ПЕРЕЕХАЛА из observer.py в файлы-контуры (несут вход вычисления через provides())
        self.assertNotIn("tune", OBSERVABLES)                             # observer.py больше НЕ знает про tune
        from control.obs_assembly import observer_for
        from control.controllers.optics_tune import TuneLoop
        o = observer_for([TuneLoop()], serves={"tune"})
        self.assertIn("tune", o.registry)                                # контур принёс вычисление своей наблюдаемой
        self.assertIn("chroma_raw", o.intermediates)                     # и свой промежуточный (chroma_raw)

    def test_intermediate_built_once(self):
        """Общий промежуточный строится ОДИН раз и дальше берётся из кэша ObsContext."""
        from control import ObsContext
        import control.observer as obsmod
        calls = {"n": 0}

        def _counting(ctx):
            calls["n"] += 1
            return 42

        obsmod._INTERMEDIATES["_test_shared"] = _counting
        try:
            ctx = ObsContext(None, None)
            self.assertEqual(ctx.get("_test_shared"), 42)
            self.assertEqual(ctx.get("_test_shared"), 42)
            self.assertEqual(calls["n"], 1)                               # построен единожды, остальное — кэш
        finally:
            obsmod._INTERMEDIATES.pop("_test_shared", None)


class TestArbiter(unittest.TestCase):
    """Слой Arbiter: дефолт = сумма по слотам (бит-в-бит), кастомный combine, конвейер stages, выгрузка sink,
    и что планировщик реально зовёт combine (команда) и publish (выгрузка) на каждом такте."""

    def test_default_is_sum(self):
        from control import Arbiter, ExperimentState, Schema
        st = ExperimentState(Schema(["a", "b"]))
        st.config.v[:] = [1.0, 2.0]
        st.slot("l1").v[:] = [0.1, 0.0]
        st.slot("l2").v[:] = [0.0, 0.3]
        req = Arbiter().combine(st)
        np.testing.assert_allclose(req, st.effective_target())        # дефолт == прежнее поведение
        np.testing.assert_allclose(req, [1.1, 2.3])

    def test_custom_combine_and_stage(self):
        from control import Arbiter, ExperimentState, Schema
        st = ExperimentState(Schema(["a", "b"]))
        st.config.v[:] = [5.0, 5.0]
        st.slot("l1").v[:] = [1.0, 1.0]
        arb = Arbiter(combine=lambda s: s.config.v.copy(),            # свой закон: игнорирует слоты
                      stages=[lambda s, req: req + 1.0])              # конвейер: +1 (место модели токов)
        np.testing.assert_allclose(arb.combine(st), [6.0, 6.0])

    def test_publish_sink(self):
        from control import Arbiter, ExperimentState, Schema
        st = ExperimentState(Schema(["a"]))
        seen = {"n": 0}
        Arbiter().publish(st)                                         # дефолт no-op — не падает
        Arbiter(sink=lambda s: seen.__setitem__("n", seen["n"] + 1)).publish(st)
        self.assertEqual(seen["n"], 1)

    def test_scheduler_routes_through_arbiter(self):
        from control import Arbiter, ExperimentState, Scheduler, DemoPlant
        calls = {"combine": 0, "publish": 0}

        class Spy(Arbiter):
            def combine(self, state):
                calls["combine"] += 1
                return super().combine(state)

            def publish(self, state):
                calls["publish"] += 1
                return super().publish(state)

        plant = DemoPlant(n_corr=4, n_bpm=6)
        state = ExperimentState(plant.schema(), history=plant.history())
        sch = Scheduler(plant, state, dt=1.0, arbiter=Spy())
        sch.run(3)
        self.assertEqual(calls["combine"], 3)                         # команда собрана на каждом такте
        self.assertEqual(calls["publish"], 3)                         # выгрузка вызвана на каждом такте


class TestUndulatorGap(unittest.TestCase):
    """Живой зазор ондулятора: структура данных (видят контуры), gap→K→E₁, ScreenRecorder читает живой зазор."""

    def test_gap_visible_to_control_and_K_monotonic(self):
        from control import UndulatorConfig, ExperimentState, Schema, StateView
        st = ExperimentState(Schema(["a"]))
        st.undulators["und_01"] = UndulatorConfig(5.0, name="und_01")
        u = StateView(st).undulators["und_01"]                # контур видит зазор через StateView
        self.assertEqual(u.gap_mm, 5.0)
        k5 = u.K()
        u.gap_mm = 10.0                                        # двигаем зазор на лету
        k10 = u.K()
        self.assertIsNotNone(k5); self.assertIsNotNone(k10)
        self.assertLess(k10, k5)                              # открыли зазор → K упал (поле слабее), пересчёт живой

    def test_gap_raises_harmonic_energy(self):
        """Открытие зазора (K↓) монотонно поднимает энергию 1-й гармоники E₁; E₁(5мм)≈7 кэВ."""
        import control.state as cs
        sr = cs._undulator_sr()
        if sr is None:
            self.skipTest("undulator_sr недоступен")
        e = lambda g: sr.harmonic_energy_keV(1, sr.K_of_B0(sr.B0_of_gap(g)), 0.0)
        es = [e(g) for g in (5.0, 7.0, 10.0, 15.0)]
        self.assertTrue(all(b > a for a, b in zip(es, es[1:])))   # монотонно растёт с зазором
        self.assertAlmostEqual(es[0], 7.0, delta=0.6)

    def test_screen_recorder_reads_live_gap(self):
        """ScreenRecorder берёт зазор ондулятора-источника из state.undulators — разный зазор → разная E₁."""
        from control import UndulatorConfig, ExperimentState, Schema
        from control.recorders import ScreenRecorder
        st = ExperimentState(Schema(["a"]))
        st.undulators["und_19"] = UndulatorConfig(5.0, name="und_19")
        st.observables["photon.x"] = np.array([1e-7]); st.observables["photon.y"] = np.array([1e-7])
        rec = ScreenRecorder(params="SCR_U19", mesh=31)
        rec.sample(st, 0, None)                               # зазор 5 мм
        st.undulators["und_19"].gap_mm = 15.0
        rec.sample(st, 1, None)                               # зазор 15 мм (живая правка)
        rec.finalize(st, None)
        art = rec.artifact()[1]
        self.assertAlmostEqual(float(art["gap_start_mm"][0]), 5.0)
        self.assertAlmostEqual(float(art["gap_end_mm"][0]), 15.0)
        self.assertGreater(float(art["energy_end_keV"][0]), float(art["energy_start_keV"][0]))  # E₁ выросла с зазором

    def test_gap_drive_slew_and_odz(self):
        """Привод: реализованный зазор едет к уставке со скоростью slew (не телепорт), клип в ОДЗ; уставка==старт → стоит."""
        from control import UndulatorConfig
        u = UndulatorConfig(5.0, slew_mm_s=0.5, gap_min=5.0, gap_max=20.0)
        u.advance(2.0)
        self.assertEqual(u.gap_mm, 5.0)                   # уставка==старт → привод стоит (no-op)
        u.command(15.0)
        u.advance(2.0)                                     # 0.5 мм/с × 2 с = 1 мм (не телепорт)
        self.assertAlmostEqual(u.gap_mm, 6.0)
        for _ in range(100):
            u.advance(2.0)
        self.assertAlmostEqual(u.gap_mm, 15.0)            # доехал до уставки и встал
        u.command(999.0)                                   # уставка за пределом ОДЗ
        self.assertAlmostEqual(u.gap_target, 20.0)        # клипнута в ОДЗ (ход челюстей)
        for _ in range(200):
            u.advance(2.0)
        self.assertAlmostEqual(u.gap_mm, 20.0)

    def test_orbit_kick_residual(self):
        """Остаточный орбитный кик от зазора: 0 при идеальном замыкании; ненулевой ~мкрад и убывает с открытием."""
        from control import UndulatorConfig
        self.assertEqual(UndulatorConfig(5.0).orbit_kick_rad(), 0.0)      # i1_residual=0 → идеально замкнут, кика нет
        u = UndulatorConfig(5.0, i1_residual=3e-5)
        k5 = u.orbit_kick_rad()
        self.assertGreater(abs(k5), 0.0); self.assertLess(abs(k5), 1e-5)  # есть кик, масштаб ~мкрад
        u.gap_mm = 15.0
        self.assertLess(abs(u.orbit_kick_rad()), abs(k5))                 # открыли зазор → B0↓ → кик меньше


class TestOpticsView(unittest.TestCase):
    """state.optics: OpticsView отдаёт твисс по s и по имени магнита (без кольца, фейковый твисс)."""

    def test_lookup_by_s_and_magnet(self):
        from control import OpticsView
        tw = {"s": [0.0, 1.0, 2.0, 3.0], "betax": [5, 6, 7, 8], "betay": [3, 2, 1, 0.5],
              "alphax": [0, 0.1, 0.2, 0.3], "etax": [0.01, 0.02, 0.03, 0.04],
              "nux": 95.23, "nuy": 33.40, "alphac": 5e-5}

        class _Map:
            def index(self, name):
                return {"A": 1, "B": 3}[name]

        ov = OpticsView(tw, s_out=[0.5, 1.5, 2.5, 3.5], magnets=_Map())
        self.assertEqual(ov.tunes(), (95.23, 33.40))
        self.assertAlmostEqual(ov.alphac, 5e-5)
        self.assertAlmostEqual(ov.at_s(2.0)["betax"], 7.0)        # s=2 — узел сетки
        r = ov.at_magnet("B", where="exit")                       # s_out[3]=3.5 → ближайший срез s=3
        self.assertAlmostEqual(r["betax"], 8.0)
        self.assertIn("etax", r); self.assertIn("alphax", r)


class TestDriveSpeeds(unittest.TestCase):
    """Конечная скорость поля у ВСЕХ магнитов (не только корректоров): Limits.set_drive_speeds по типу актуатора."""

    def test_set_drive_speeds_by_type_and_apply(self):
        from control import Schema, Limits, DRIVE_SPEED_DEFAULTS
        sch = Schema(["corr.000.hkick", "quad.QF1A.dk", "sext.SD.dk2", "oct.OD1B.dk3", "rf.phase"])
        lim = Limits(sch)
        self.assertTrue(np.isinf(lim.slew).all())                 # дефолт — мгновенно (inf) у всех
        n = lim.set_drive_speeds(DRIVE_SPEED_DEFAULTS)
        self.assertEqual(n, 4)                                     # corr/quad/sext/oct получили скорость, rf — нет
        self.assertEqual(lim.slew[sch.index("quad.QF1A.dk")], DRIVE_SPEED_DEFAULTS["quad"])
        self.assertEqual(lim.slew[sch.index("oct.OD1B.dk3")], DRIVE_SPEED_DEFAULTS["oct"])
        self.assertTrue(np.isinf(lim.slew[sch.index("rf.phase")]))  # тип вне словаря → остался inf
        new = lim.apply(np.zeros(len(sch)), np.ones(len(sch)), dt=1.0)   # slew реально ограничивает шаг
        self.assertAlmostEqual(new[sch.index("quad.QF1A.dk")], DRIVE_SPEED_DEFAULTS["quad"])  # шаг ≤ slew·dt
        self.assertAlmostEqual(new[sch.index("rf.phase")], 1.0)                                # inf → мгновенно

    def test_set_profile_and_driveview(self):
        """Богатый профиль set_profile (slew+lag+ОДЗ) + DriveView: инфо о приводе по имени на доске."""
        from control import Schema, Limits, ExperimentState, StateView
        sch = Schema(["corr.000.hkick", "quad.QF1A.dk", "rf.phase"])
        lim = Limits(sch)
        prof = {"corr": {"slew": 1.0, "lag_tau": 2e-4, "odz": (-1e-3, 1e-3)},
                "quad": {"slew": 0.05, "lag_tau": 0.1}}
        n = lim.set_profile(prof)
        self.assertEqual(n, 2)                                            # corr, quad; rf не в профиле
        self.assertEqual(lim.slew[sch.index("corr.000.hkick")], 1.0)
        self.assertEqual(lim.lag_tau[sch.index("quad.QF1A.dk")], 0.1)
        self.assertEqual(lim.odz_hi[sch.index("corr.000.hkick")], 1e-3)   # ОДЗ из профиля
        self.assertTrue(np.isinf(lim.odz_hi[sch.index("quad.QF1A.dk")]))  # quad без odz → остался inf
        st = ExperimentState(sch, limits=lim)
        d = StateView(st).drives.of("corr.000.hkick")                     # инфо привода на доске по имени
        self.assertAlmostEqual(d["slew"], 1.0); self.assertAlmostEqual(d["lag_tau"], 2e-4)
        self.assertEqual(d["odz"], (-1e-3, 1e-3))
        self.assertIn("corr", StateView(st).drives.types())               # сводка по типам

    def test_first_order_lag(self):
        """Лаг 1-го порядка (полоса БП): actual приближается к уставке экспоненциально; τ=0 → без лага."""
        from control import Schema, Limits
        sch = Schema(["quad.QF1A.dk"])
        lim = Limits(sch); lim.set("quad.QF1A.dk", lag_tau=1.0)   # τ=1 с, slew=inf
        a = lim.apply(np.zeros(1), np.ones(1), dt=1.0)
        self.assertAlmostEqual(a[0], 1 - np.exp(-1.0), places=6)  # α=exp(-1): actual=(1-α)·уставка
        a = lim.apply(a, np.ones(1), dt=1.0)
        self.assertAlmostEqual(a[0], 1 - np.exp(-2.0), places=6)  # ещё такт — ближе к уставке
        self.assertAlmostEqual(Limits(sch).apply(np.zeros(1), np.ones(1), dt=1.0)[0], 1.0)  # τ=0 → без лага


class _MagMap:
    """Мини-карта имён магнитов (name→index) для OpticsView.at_magnet в тестах клиента."""
    def __init__(self, m): self._m = dict(m)
    def index(self, name): return self._m[name]


def _seed_client_state():
    """Посеянное состояние для тестов клиента: 2 актуатора, наблюдаемые, ондулятор, оптика, приводы."""
    from control import ExperimentState, Schema, Limits, UndulatorConfig, OpticsView
    sch = Schema(["corr.000.hkick", "corr.000.vkick"])
    lim = Limits(sch)
    lim.set("corr.000.hkick", slew=1.5, lag_tau=2e-4, odz=(-1e-3, 1e-3), res=1e-6, act=True)
    st = ExperimentState(sch, limits=lim)
    st.observables["ebpm.x"] = np.array([1.0e-6, -2.0e-6, 3.0e-6])
    st.observables["ebpm.y"] = np.array([0.0, 4.0e-6])
    st.undulators["und_01"] = UndulatorConfig(7.0, name="und_01", slew_mm_s=10.0, gap_min=5.0, gap_max=20.0)
    tw = {"s": [0.0, 1.0, 2.0], "betax": [10.0, 20.0, 30.0], "betay": [5.0, 6.0, 7.0],
          "etax": [0.1, 0.2, 0.3], "nux": 42.125, "nuy": 15.22, "alphac": 7.0e-5}
    st.optics = OpticsView(tw, s_out=np.array([1.0]), magnets=_MagMap({"q1": 0}))
    return st


class TestClientAddresses(unittest.TestCase):
    """Этап 0: адресная схема клиента — перечисление из посеянного состояния и резолв в верные значения
    (всё сериализуемо: float/bool/list/None, никаких numpy/живых объектов через шов Link)."""

    def setUp(self):
        from control import StateView
        self.st = _seed_client_state()
        self.view = StateView(self.st)

    def test_enumerate_lists_expected_addresses(self):
        from client import addresses as A
        addrs = set(A.enumerate_addresses(self.view))
        for expect in ("obs.ebpm.x", "obs.ebpm.x:rms", "obs.ebpm.y",
                       "act.corr.000.hkick.slew", "act.corr.000.hkick.act",      # канонические (шаг 4)
                       "undulator.und_01.gap", "undulator.und_01.K", "optics.nux"):
            self.assertIn(expect, addrs)
        self.assertFalse(any(a.startswith(("drive.", "actual.")) for a in addrs))   # старые — только псевдонимы

    def test_resolve_observable_vector_and_reductions(self):
        from client import addresses as A
        self.assertEqual(A.resolve(self.view, "obs.ebpm.x"), [1.0e-6, -2.0e-6, 3.0e-6])
        self.assertAlmostEqual(A.resolve(self.view, "obs.ebpm.x:rms"),
                               float(np.sqrt(np.mean(np.array([1e-6, -2e-6, 3e-6]) ** 2))))
        self.assertAlmostEqual(A.resolve(self.view, "obs.ebpm.x:max"), 3.0e-6)
        self.assertAlmostEqual(A.resolve(self.view, "obs.ebpm.x:2"), 3.0e-6)   # индекс элемента
        self.assertIsNone(A.resolve(self.view, "obs.nope.x"))                   # нет такой наблюдаемой

    def test_resolve_drive_fields(self):
        from client import addresses as A
        self.assertAlmostEqual(A.resolve(self.view, "drive.corr.000.hkick.slew"), 1.5)
        self.assertAlmostEqual(A.resolve(self.view, "drive.corr.000.hkick.lag_tau"), 2e-4)
        self.assertAlmostEqual(A.resolve(self.view, "drive.corr.000.hkick.odz_hi"), 1e-3)
        self.assertAlmostEqual(A.resolve(self.view, "drive.corr.000.hkick.odz_lo"), -1e-3)
        self.assertIs(A.resolve(self.view, "drive.corr.000.hkick.act"), True)
        self.assertIsNone(A.resolve(self.view, "drive.corr.000.hkick.bogus"))  # неизвестное поле

    def test_resolve_actual_corrector_kick(self):
        """`actual.<id>` — реализованный кик корректора из state.actual (живой дипольный момент H/V)."""
        from client import addresses as A
        self.st.actual["corr.000.hkick"] = 1.5e-4
        self.st.actual["corr.000.vkick"] = -2.0e-4
        self.assertAlmostEqual(A.resolve(self.view, "actual.corr.000.hkick"), 1.5e-4)
        self.assertAlmostEqual(A.resolve(self.view, "actual.corr.000.vkick"), -2.0e-4)
        self.assertIsNone(A.resolve(self.view, "actual.corr.999.hkick"))        # нет такого актуатора
        m = A.meta("actual.corr.000.hkick")
        self.assertEqual(m.units, "рад")
        self.assertEqual(m.widget, A.W_GRAPH)

    def test_resolve_undulator_gap_and_target(self):
        from client import addresses as A
        self.assertAlmostEqual(A.resolve(self.view, "undulator.und_01.gap"), 7.0)
        self.st.undulators["und_01"].command(9.0)                              # ручка: уставка
        self.assertAlmostEqual(A.resolve(self.view, "undulator.und_01.gap_target"), 9.0)
        self.assertAlmostEqual(A.resolve(self.view, "undulator.und_01.gap"), 7.0)  # реализованный ещё не поехал

    def test_resolve_optics_scalar_and_at_magnet(self):
        from client import addresses as A
        self.assertAlmostEqual(A.resolve(self.view, "optics.nux"), 42.125)
        self.assertAlmostEqual(A.resolve(self.view, "optics.alphac"), 7.0e-5)
        self.assertAlmostEqual(A.resolve(self.view, "optics.beta_x@q1"), 20.0)  # s_out[0]=1 → срез β=20
        self.assertIsNone(A.resolve(self.view, "optics.beta_x@nope"))           # нет магнита → None

    def test_resolve_always_serializable(self):
        from client import addresses as A
        for a in ("obs.ebpm.x", "obs.ebpm.x:rms", "drive.corr.000.hkick.slew",
                  "drive.corr.000.hkick.act", "undulator.und_01.gap", "optics.nux"):
            v = A.resolve(self.view, a)
            self.assertIsInstance(v, (float, bool, list), f"{a}→{type(v)}")
            if isinstance(v, list):
                self.assertTrue(all(isinstance(x, float) for x in v))

    def test_meta_widget_and_units(self):
        from client import addresses as A
        self.assertEqual(A.meta("obs.ebpm.x").widget, A.W_VECTOR)
        self.assertEqual(A.meta("obs.ebpm.x:rms").widget, A.W_GRAPH)
        self.assertEqual(A.meta("undulator.und_01.gap").units, "мм")
        self.assertEqual(A.meta("drive.corr.000.hkick.slew").kind, "act")        # псевдоним → область act
        self.assertEqual(A.meta("drive.corr.000.hkick.slew").addr, "act.corr.000.hkick.slew")


class TestClientDiagnostics(unittest.TestCase):
    """Стандартный график «η-узор и моды FOFB» (diag.orbit_modes): чистая сводка мод, сборка данных на
    фейках (без ring_cpp), сериализуемость через шов Link, кэш движка с инвалидацией по rcond, метаданные адреса."""

    def _fakes(self, rcond=1e-2):
        from types import SimpleNamespace as NS
        from control.controller import ResponseMatrix
        rng = np.random.default_rng(3)
        U, _ = np.linalg.qr(rng.normal(size=(8, 3)))
        V, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        R = U @ np.diag([1.0, 0.5, 0.005]) @ V.T                    # 8 BPM × 3 корректора, одна слабая мода
        eta = 0.6 * U[:, 0] + 0.8 * U[:, 2]                          # η: 60% в сильной моде, 80% — в слабой
        act = ["corr.000.hkick", "corr.001.hkick", "corr.002.hkick"]
        ctrl = NS(act=act, sensor="ebpm.x", params={"rcond": rcond})
        loops = {"fofb_x": NS(controller=ctrl)}
        res = NS(response=lambda a, o: ResponseMatrix(R, [f"b{i}" for i in range(8)], a))
        mon = np.arange(2, 10)
        etax = np.zeros(12); etax[mon] = eta
        plant = NS(mon=mon, ring=None)
        state = NS(optics=NS(etax=etax))
        return R, eta, plant, state, loops, res, ctrl

    def test_modes_summary_counts_and_eta_reach(self):
        from client.diagnostics import modes_summary
        R, eta, *_ = self._fakes()
        d = modes_summary(R, eta, 1e-2)
        self.assertEqual(d["n_modes"], 3)
        self.assertEqual(d["n_kept"], 2)                             # 0.005 < 1e-2 — слабая мода отброшена
        np.testing.assert_allclose(d["sv"], [1.0, 0.5, 0.005], rtol=1e-12)
        self.assertAlmostEqual(d["eta_reach"], 0.6, places=12)       # в подпространстве 2 мод — только 60%
        self.assertAlmostEqual(d["eta_reach_full"], 1.0, places=12)
        self.assertEqual(modes_summary(R, eta, 1e-4)["n_kept"], 3)   # «без усечения» — все моды

    def test_orbit_modes_serializable_and_engine_cache(self):
        import json
        from types import SimpleNamespace as NS
        from client import InProcLink, addresses as A
        from client.diagnostics import orbit_modes
        from client.engine import EngineThread
        R, eta, plant, state, loops, res, ctrl = self._fakes()
        d = orbit_modes(plant, state, loops, res)
        json.dumps(d)                                                 # шов Link: только числа/строки
        np.testing.assert_allclose(d["eta_bpm"], eta)                 # η в BPM — как у датчика контура ВЧ
        np.testing.assert_allclose(np.asarray(d["cols"]).T, R)        # столбцы = бетатронные волны корректоров
        self.assertEqual(d["corr_ids"], ctrl.act)
        self.assertIn("error", orbit_modes(plant, state, {}, res))    # нет контура — ошибка, не исключение
        eng = EngineThread(InProcLink(), NS(state=state, plant=plant, loops=loops, resources=res))
        v1 = eng._diag_value("diag.orbit_modes")
        self.assertIs(eng._diag_value("diag.orbit_modes"), v1)        # статично: считается один раз
        ctrl.params["rcond"] = 1e-4                                   # смена rcond → пересчёт
        v2 = eng._diag_value("diag.orbit_modes")
        self.assertIsNot(v2, v1)
        self.assertEqual(v2["n_kept"], 3)
        self.assertIn("error", eng._diag_value("diag.bogus"))
        m = A.meta("diag.orbit_modes")
        self.assertEqual((m.kind, m.widget, m.name), ("diag", A.W_INFO, "η-узор и моды FOFB"))
        self.assertIsNone(A.resolve(None, "diag.orbit_modes"))        # считает движок, не resolve


class TestClientLink(unittest.TestCase):
    """Этап 0: InProcLink проходит круг subscribe→snapshot на ФЕЙКОВОМ цикле (без реального движка).
    Проверяем транспорт: подписки ведутся, команды/контроль доходят сообщениями, снимок с числами и
    метой возвращается последним-побеждает, poll до публикации — None, unsubscribe снимает подписку."""

    def test_subscribe_command_snapshot_round_trip(self):
        from client import InProcLink, Snapshot, Message, addresses as A
        from client.link import COMMAND, CONTROL
        from control import StateView
        st = _seed_client_state()
        link = InProcLink()

        self.assertIsNone(link.poll_snapshot())                    # до публикации — пусто

        # --- клиент ---
        link.subscribe("obs.ebpm.x")
        link.subscribe("undulator.und_01.gap_target")
        link.command("undulator.und_01.gap_target", 9.0)
        link.control("run")

        # --- фейковый движок: осушить сообщения, применить, опубликовать снимок подписанного ---
        msgs = link.pull()
        kinds = [m.kind for m in msgs]
        self.assertIn(COMMAND, kinds)
        self.assertIn(CONTROL, kinds)
        self.assertEqual(next(m.value for m in msgs if m.kind == CONTROL), "run")
        for m in msgs:                                              # штатный путь ручки: команда → доска
            if m.kind == COMMAND and m.addr == "undulator.und_01.gap_target":
                st.undulators["und_01"].command(m.value)
        self.assertEqual(link.subscriptions(), {"obs.ebpm.x", "undulator.und_01.gap_target"})
        view = StateView(st)
        values = {a: A.resolve(view, a) for a in link.subscriptions()}
        link.publish(Snapshot(values=values, meta={"model_time": 0.0, "cycle": 1, "seq": 1, "speed": 0.0}))

        # --- клиент видит кадр ---
        snap = link.poll_snapshot()
        self.assertIsNotNone(snap)
        self.assertEqual(snap.values["obs.ebpm.x"], [1.0e-6, -2.0e-6, 3.0e-6])
        self.assertAlmostEqual(snap.values["undulator.und_01.gap_target"], 9.0)  # ручка отразилась
        self.assertEqual(snap.meta["cycle"], 1)

    def test_unsubscribe_and_latest_wins(self):
        from client import InProcLink, Snapshot
        link = InProcLink()
        link.subscribe("a"); link.subscribe("b")
        link.pull()
        self.assertEqual(link.subscriptions(), {"a", "b"})
        link.unsubscribe("a"); link.pull()
        self.assertEqual(link.subscriptions(), {"b"})
        link.publish(Snapshot(values={"b": 1.0}, meta={"seq": 1}))
        link.publish(Snapshot(values={"b": 2.0}, meta={"seq": 2}))   # последний побеждает
        self.assertEqual(link.poll_snapshot().values["b"], 2.0)
        self.assertEqual(link.poll_snapshot().meta["seq"], 2)


class _FakeInfinitePlant:
    """Лёгкий plant по контракту Plant для тестов движка БЕЗ ring_cpp: ведёт зазор штатно (plant.advance),
    двигает «орбиту» с каждым шагом (чтобы было что публиковать). Мгновенный привод зазора (slew велик)."""

    def __init__(self):
        from control import Schema
        self._schema = Schema(["corr.000.hkick", "corr.000.vkick"])
        self.stride = 1
        self.TREV = 1.0e-6
        self.turn = 0
        self.alive = True

    def schema(self):
        return self._schema

    def history(self):
        return None

    def reset(self, state):
        from control import UndulatorConfig
        self.turn = 0
        self.alive = True
        state.observables["ebpm.x"] = np.zeros(3)
        state.undulators.setdefault(
            "und_01", UndulatorConfig(7.0, name="und_01", slew_mm_s=1.0e6, gap_min=5.0, gap_max=20.0))

    def step(self, state, dt):
        for u in state.undulators.values():          # ШТАТНЫЙ путь: plant реализует зазор к уставке
            u.advance(dt)
        self.turn += 1
        state.observables["ebpm.x"] = np.array([1.0e-6 * self.turn, -1.0e-6, 2.0e-6])

    def fingerprint(self):
        return ("fake-inf",)


class TestClientEngine(unittest.TestCase):
    """Этап 1 (headless, фейк-plant — всегда): EngineThread гоняет поток, фейк-клиент подписан на obs.ebpm.x
    и зазор, командует смену зазора и видит отражение; оценка скорости > 0; пуск/стоп управляют циклом."""

    def _wait(self, link, cond, timeout=5.0):
        import time as _t
        end = _t.time() + timeout
        snap = None
        while _t.time() < end:
            snap = link.poll_snapshot()
            if snap is not None and cond(snap):
                return snap
            _t.sleep(0.005)
        return snap

    def test_thread_runs_commands_and_reflects_gap(self):
        import time as _t
        from client import InProcLink
        from client.engine import EngineThread
        from control import ExperimentState, Scheduler

        plant = _FakeInfinitePlant()
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0e-3)
        link = InProcLink()
        eng = EngineThread(link, sch, steps_per_cycle=1, idle_sleep=0.002)

        link.subscribe("obs.ebpm.x")
        link.subscribe("undulator.und_01.gap")
        link.subscribe("undulator.und_01.gap_target")
        link.subscribe("meta.speed")
        link.control("run")
        link.command("undulator.und_01.gap", 9.0)      # ручка: штатный путь команда → доска → plant
        link.command("undulator.bogus.gap", 1.0)       # нераспознанное — не должно ронять поток

        eng.start()
        try:
            snap = self._wait(link, lambda s: s.meta.get("cycle", 0) >= 3
                              and abs((s.values.get("undulator.und_01.gap") or 0.0) - 9.0) < 1e-6)
            self.assertIsNotNone(snap, "движок не опубликовал ожидаемый кадр")
            self.assertGreaterEqual(snap.meta["cycle"], 3)                 # поток реально шагал
            self.assertAlmostEqual(snap.values["undulator.und_01.gap_target"], 9.0)
            self.assertAlmostEqual(snap.values["undulator.und_01.gap"], 9.0)   # реализованный зазор отразил ручку
            self.assertEqual(len(snap.values["obs.ebpm.x"]), 3)            # наблюдаемая течёт
            self.assertGreater(snap.meta["speed"], 0.0)                    # оценка скорости > 0
            self.assertEqual(snap.meta.get("unknown_command"), "undulator.bogus.gap")

            # --- стоп замораживает цикл ---
            link.control("stop")
            _t.sleep(0.05)
            c0 = link.poll_snapshot().meta["cycle"]
            _t.sleep(0.1)
            self.assertEqual(link.poll_snapshot().meta["cycle"], c0)       # на паузе цикл не растёт
            self.assertFalse(link.poll_snapshot().meta["running"])
        finally:
            eng.stop()
            eng.join(timeout=5)
        self.assertFalse(eng.is_alive())                                   # поток погашен

    def test_restart_resets_model_time(self):
        import time as _t
        from client import InProcLink
        from client.engine import EngineThread
        from control import ExperimentState, Scheduler

        plant = _FakeInfinitePlant()
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0e-3)
        link = InProcLink()
        eng = EngineThread(link, sch, steps_per_cycle=1, idle_sleep=0.002)
        link.subscribe("meta.model_time")
        link.control("run")
        eng.start()
        try:
            self._wait(link, lambda s: s.meta.get("model_time", 0.0) > 3e-3)
            link.control("stop")                                           # пауза — чтобы рестарт не гнал мгновенно
            link.control("restart")                                        # сброс (сохраняет режим паузы)
            snap = self._wait(link, lambda s: not s.meta.get("running", True)
                              and s.meta.get("model_time", 1.0) == 0.0)
            self.assertIsNotNone(snap)
            self.assertEqual(snap.meta["model_time"], 0.0)                 # время сброшено рестартом
            self.assertFalse(snap.meta["running"])
        finally:
            eng.stop()
            eng.join(timeout=5)

    def test_publish_cadence_decoupled_from_steps(self):
        """Публикация раз в publish_every тактов, развязана от шага. Фейк-plant: turn += 1/такт, stride=1;
        в момент снимка turn == cycle·publish_every (движок трекает КАЖДЫЙ такт, а снимок — раз в K)."""
        from client import InProcLink
        from client.engine import EngineThread
        from control import ExperimentState, Scheduler

        K = 4
        plant = _FakeInfinitePlant()
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0e-3)
        link = InProcLink()
        eng = EngineThread(link, sch, steps_per_cycle=1, publish_every=K, idle_sleep=0.002)
        self.assertEqual(eng.publish_every, K)
        link.subscribe("meta.turn")
        link.control("run")
        eng.start()
        try:
            snap = self._wait(link, lambda s: s.meta.get("cycle", 0) >= 2)
            self.assertIsNotNone(snap, "движок не опубликовал кадр")
            self.assertGreaterEqual(snap.meta["cycle"], 2)
            # инвариант развязки: трекается каждый такт, публикуется раз в K → turn кратен K·cycle
            self.assertEqual(snap.meta["turn"], snap.meta["cycle"] * K)
        finally:
            eng.stop()
            eng.join(timeout=5)
        self.assertFalse(eng.is_alive())

    def test_publish_every_clamped_to_one(self):
        """publish_every < 1 зажимается в 1 (каждый такт = снимок) — не делить на ноль / не зависнуть."""
        from client import InProcLink
        from client.engine import EngineThread
        from control import ExperimentState, Scheduler

        plant = _FakeInfinitePlant()
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0e-3)
        eng = EngineThread(InProcLink(), sch, steps_per_cycle=1, publish_every=0)
        self.assertEqual(eng.publish_every, 1)


class _StubMag:
    def __init__(self, x, y, kind="drift"):
        self.center = np.array([float(x), float(y), 0.0])
        self.kind = kind


class _StubRing:
    def __init__(self, mags):
        self.mags = mags
        self.circumference = 10.0


class _StubRingPlant:
    """Фейк-plant с минимальным кольцом (без ring_cpp) — для headless-тестов геометрии сцены."""
    def __init__(self):
        self.ring = _StubRing([_StubMag(0, 0), _StubMag(1, 0, "monitor"),
                               _StubMag(2, 1), _StubMag(3, 1, "monitor")])
        self.lattice = 26
        self.gap_mm = 5.0
        self._und_anchor = {"und_01": 2}


class TestClientScreenBackground(unittest.TestCase):
    """Экран (тяжёлая интерференция) считается в ФОНОВОМ потоке: _screen_value не ждёт расчёта, пока он идёт —
    отдаёт прежнюю картину с флагом computing (первый раз — только флаг), при неизменном входе не пересчитывает,
    новые настройки окна запускают пересчёт. Вход фонового расчёта — снимок доски, не живое состояние."""

    def test_screen_computed_in_background(self):
        import time as _t
        import types
        from client.engine import EngineThread
        st = types.SimpleNamespace(observables={"photon.x": np.array([1e-6])}, undulators={})
        eng = EngineThread(link=None, scheduler=types.SimpleNamespace(state=st, plant=None))
        calls = []

        def slow(addr, cfg=None, inp=None):
            calls.append((addr, dict(cfg or {}), inp)); _t.sleep(0.3)
            return {"heatmap": [[1.0]], "gap": 5.0}

        eng._compute_screen = slow
        try:
            t0 = _t.perf_counter(); v = eng._screen_value("screen.SCR_X")
            self.assertLess(_t.perf_counter() - t0, 0.1, "поток модели ждал расчёта экрана")
            self.assertEqual(v, {"computing": True})
            inp = calls[0][2]
            self.assertIsNot(inp.observables["photon.x"], st.observables["photon.x"])   # снимок, а не ссылка
            _t.sleep(0.5)
            self.assertEqual(eng._screen_value("screen.SCR_X"), {"heatmap": [[1.0]], "gap": 5.0})
            n = len(calls); eng._screen_value("screen.SCR_X"); self.assertEqual(len(calls), n)  # вход тот же
            eng._screens["screen.SCR_X"] = {"res": 61}
            v = eng._screen_value("screen.SCR_X")
            self.assertTrue(v.get("computing")); self.assertEqual(v.get("gap"), 5.0)   # прежняя картина + флаг
            end = _t.time() + 2.0
            while len(calls) == n and _t.time() < end:                   # фоновый поток взял новый расчёт
                _t.sleep(0.01)
            self.assertEqual(calls[-1][1].get("res"), 61)
        finally:
            eng.stop()

    def test_engine_bend_screen_power_and_flux(self):
        """Экран у линейки диполя (gated на БД): движок отдаёт карту мощности/потока и сплошной спектр, kind=bend."""
        import types
        tb = os.path.join(ROOT, "workspace", "tables")
        if not os.path.exists(os.path.join(tb, "element_groups.csv")):
            self.skipTest("нет element_groups.csv")
        und = os.path.join(ROOT, "undulators")
        if und not in sys.path:
            sys.path.insert(0, und)
        cwd = os.getcwd(); os.chdir(ROOT)
        from client.engine import EngineThread
        st = types.SimpleNamespace(observables={}, undulators={})
        eng = EngineThread(link=None, scheduler=types.SimpleNamespace(state=st, plant=types.SimpleNamespace(lattice=26)))
        try:
            import screen_analysis as sa
            sid = sa.bend_line_screens(26)[0]["sid"]
            p = eng._compute_screen(f"screen.{sid}", {"res": 41, "quantity": "power"}, st)
            f = eng._compute_screen(f"screen.{sid}", {"res": 41, "quantity": "flux", "point": (0.0, 0.0)}, st)
            u = eng._bend_context("SCR_und_01")
        finally:
            eng.stop(); os.chdir(cwd)
        self.assertNotIn("error", p)
        self.assertEqual((p["kind"], p["quantity"], f["quantity"]), ("bend", "power", "flux"))
        self.assertGreater(p["total"], 0.0)
        self.assertEqual(np.asarray(f["heatmap"]).shape, (41, 41))
        self.assertGreater(max(f["spectrum"]["flux"]), 0.0)
        self.assertIsNone(u)                                                    # экран ондулятора — прежний путь

    def test_screen_quantity_switch_recomputes_power(self):
        """Переключатель величины окна экрана: смена flux→power — новый расчёт; power идёт в карту мощности."""
        import time as _t
        import types
        from client.engine import EngineThread, _quantity
        self.assertEqual(_quantity({}), "flux")
        self.assertEqual(_quantity({"quantity": "power"}), "power")
        st = types.SimpleNamespace(observables={}, undulators={})
        eng = EngineThread(link=None, scheduler=types.SimpleNamespace(state=st, plant=None))
        calls = []
        eng._compute_screen = lambda addr, cfg=None, inp=None: calls.append(dict(cfg or {})) or {"heatmap": [[1.0]]}
        eng._compute_power = lambda *a: {"heatmap": [[2.0]], "quantity": "power"}
        try:
            eng._screen_value("screen.SCR_X"); _t.sleep(0.2); eng._screen_value("screen.SCR_X")
            n = len(calls)
            eng._screens["screen.SCR_X"] = {"res": 121, "quantity": "power"}
            eng._screen_value("screen.SCR_X")
            end = _t.time() + 2.0
            while len(calls) == n and _t.time() < end:
                _t.sleep(0.01)
            self.assertEqual(calls[-1].get("quantity"), "power")
        finally:
            eng.stop()
        import control.screens as cs                       # маршрут «мощность → карта мощности» — в control.screens
        real = EngineThread(link=None, scheduler=types.SimpleNamespace(state=st, plant=None))
        orig = cs.compute_power
        try:
            cs.compute_power = lambda sid, mesh, pt, s, machine=None, lattice=26: {"quantity": "power", "sid": sid,
                                                                                   "mesh": mesh}
            self.assertEqual(real._compute_screen("screen.SCR_Y", {"res": 61, "quantity": "power"}, st),
                             {"quantity": "power", "sid": "SCR_Y", "mesh": 61})
        finally:
            cs.compute_power = orig
            real.stop()


class TestClientScene(unittest.TestCase):
    """Этап 2 (headless): чистая геометрия сцены — узел из plant'а и модель актёров, без PyVista/Qt."""

    def test_build_geometry_from_stub_ring(self):
        from client import scene3d
        from control import ExperimentState, Schema, UndulatorConfig
        st = ExperimentState(Schema(["a"]))
        st.undulators["und_01"] = UndulatorConfig(7.0, name="und_01")
        g = scene3d.build_geometry(_StubRingPlant(), st)
        self.assertEqual(len(g["centers"]), 4)
        self.assertEqual(len(g["mon_xy"]), 2)                    # два монитора
        self.assertIn("und_01", g["undulators"])
        self.assertEqual(g["undulators"]["und_01"]["xy"], [2.0, 1.0])
        self.assertAlmostEqual(g["undulators"]["und_01"]["gap_mm"], 7.0)  # живой зазор с доски

    @staticmethod
    def _nav_bundle():
        named = [{"name": "Q1", "xy": [0.0, 0.0], "kind": "quad", "dev": "QF", "s_idx": 0},
                 {"name": "C1", "xy": [1.0, 0.0], "kind": "corrector", "dev": "COR", "s_idx": 1},
                 {"name": "C1.c1", "xy": [1.0, 0.0], "kind": "corrector", "dev": "COR_c1", "s_idx": 2},
                 {"name": "BPM1", "xy": [1.5, 0.0], "kind": "monitor", "dev": "BPM", "s_idx": 3},
                 {"name": "Q2", "xy": [5.0, 0.0], "kind": "quad", "dev": "QF", "s_idx": 10},
                 {"name": "B1", "xy": [6.0, 0.0], "kind": "dipole", "dev": "DP", "s_idx": 11}]
        und = {"u1": {"xy": [3.2, 0.0], "center": [3.0, 0.0], "s_idx": 5},
               "u2": {"xy": [7.2, 0.0], "center": [7.0, 0.0], "s_idx": 12},
               "fake": {"xy": [0.0, 0.0]}}                          # без положения по пучку — не в навигации
        return {"named": named, "undulators": und}

    def test_nearest_screen_by_kind_and_stub_has_no_bend_screens(self):
        """Экран у линейки диполя ищется по ближайшему центру среди своего вида; фейк-кольцо тестов (модулей
        линеек нет) экранов у линеек не получает."""
        from client import scene3d
        m = scene3d.SceneModel({"screens": [
            {"sid": "SCR_u", "kind": "undulator", "center": [0.0, 0.0], "src": [0, 0], "axis": [1, 0]},
            {"sid": "SCR_DP1", "kind": "bend", "center": [10.0, 0.0], "src": [0, 0], "axis": [1, 0]},
            {"sid": "SCR_DP2", "kind": "bend", "center": [20.0, 0.0], "src": [0, 0], "axis": [1, 0]}]})
        self.assertEqual(m.nearest_screen(1.0, 0.0)["sid"], "SCR_u")
        self.assertEqual(m.nearest_screen(1.0, 0.0, kind="bend")["sid"], "SCR_DP1")
        self.assertEqual(m.nearest_screen(18.0, 1.0, kind="bend")["sid"], "SCR_DP2")
        g = scene3d.build_geometry(_StubRingPlant())
        self.assertFalse([s for s in g["screens"] if s.get("kind") == "bend"])

    def test_nav_beam_order_merge_and_same_type(self):
        """Навигация камеры: порядок по пучку, ондулятор — один шаг в своём месте, строки в одной точке
        склеены, мониторы пропущены; same_type — следующий того же типа; кольцо замкнуто."""
        from client import scene3d
        m = scene3d.SceneModel(self._nav_bundle())
        self.assertEqual([it["name"] for it in m.nav], ["Q1", "C1", "u1", "Q2", "B1", "u2"])
        ix = {it["name"]: k for k, it in enumerate(m.nav)}
        self.assertEqual(m.nav[ix["u1"]]["xy"], [3.0, 0.0])              # центр гребёнки, не якорь
        self.assertEqual(m.nav_step(ix["Q1"], +1), ix["C1"])             # → по пучку
        self.assertEqual(m.nav_step(ix["Q1"], -1), ix["u2"])             # ← навстречу, через «конец» кольца
        self.assertEqual(m.nav_step(ix["u1"], +1, same_type=True), ix["u2"])
        self.assertEqual(m.nav_step(ix["u2"], +1, same_type=True), ix["u1"])   # по кругу
        self.assertEqual(m.nav_step(ix["Q1"], +1, same_type=True), ix["Q2"])   # тот же тип устройства
        self.assertEqual(m.nav_step(ix["B1"], +1, same_type=True), ix["B1"])   # единственный своего типа
        self.assertEqual(m.nav_nearest(3.01, 0.0)[0], ix["u1"])
        self.assertIn("ондулятор u1 — 1 из 2", m.nav_label(ix["u1"]))
        self.assertIn("квадруполь Q2 — 2 из 2", m.nav_label(ix["Q2"]))
        self.assertEqual(scene3d.SceneModel({}).nav, [])

    def test_scene_model_jaws_monotonic_in_gap(self):
        from client import scene3d
        model = scene3d.SceneModel({"undulators": {"u": {"xy": [1.0, 2.0]}}}, gap_scale=100.0)
        up5, lo5 = model.undulator_jaws("u", 5.0)
        up10, lo10 = model.undulator_jaws("u", 10.0)
        self.assertEqual(up5[:2], [1.0, 2.0])                    # челюсть над осью пучка (x,y)
        self.assertGreater(up10[2], up5[2])                      # шире зазор → выше верхняя челюсть
        self.assertLess(lo10[2], lo5[2])                         # и ниже нижняя
        self.assertAlmostEqual(up5[2], -lo5[2])                  # симметрично вокруг оси

    def test_scene_model_empty_ring_is_safe(self):
        from client import scene3d
        from control import ExperimentState, Schema
        g = scene3d.build_geometry(_FakeInfinitePlant(), ExperimentState(Schema(["a"])))
        model = scene3d.SceneModel(g)
        self.assertEqual(len(model.ring_polyline()), 0)          # нет кольца — пустой обвод
        self.assertIsNone(model.start_plane())
        self.assertIsNone(model.bbox())

    def test_named_elements_and_picking(self):
        from client import scene3d
        from control import ExperimentState, Schema
        g = scene3d.build_geometry(_StubRingPlant(), ExperimentState(Schema(["a"])))
        self.assertEqual(len(g["named"]), 4)                     # все 4 стаб-элемента адресуемы
        model = scene3d.SceneModel(g)
        hit = model.nearest_named(2.9, 1.1)                      # ближе всего к (3,1) — SP01.BPM.1? имя из стаба нет
        self.assertIsNotNone(hit)
        idx, name, kind, dist = hit
        self.assertEqual(model.named[idx]["xy"], [3.0, 1.0])     # верный ближайший элемент
        self.assertLess(dist, 0.3)
        self.assertEqual(len(model.named_points()), 4)

    def test_composite_plant_delegates_to_tbt(self):
        """CompositePlant делегирует ring-атрибуты в .tbt (фикс пустой 3D-сцены/меты при optics=True)."""
        import types
        from control.composite_plant import CompositePlant
        cp = object.__new__(CompositePlant)
        cp.tbt = types.SimpleNamespace(ring="RING", lattice=26, turn=7, alive=True, corr=[0, 5])
        self.assertEqual(cp.ring, "RING")
        self.assertEqual(cp.lattice, 26)
        self.assertEqual(cp.turn, 7)
        self.assertIs(cp.alive, True)
        self.assertEqual(cp.corr, [0, 5])
        with self.assertRaises(AttributeError):
            _ = cp.no_such_attr_xyz

    def test_corrector_aids_and_tbt_unwrap(self):
        """build_geometry разворачивает CompositePlant (.tbt) и даёт корректору actuator-id (actual-адрес кика)."""
        from client import scene3d
        from control import ExperimentState, Schema

        class _M:
            def __init__(self, x, kind, dev=""):
                self.center = np.array([float(x), 0.0, 0.0]); self.kind = kind; self.dev = dev

        class _Ring:
            def __init__(self, mags): self.mags = mags; self.circumference = 10.0

        class _Tbt:
            def __init__(self):
                self.ring = _Ring([_M(0, "corrector", "und_SH1A"), _M(1, "quad", "QP"), _M(2, "monitor", "BPM")])
                self.lattice = 26; self.gap_mm = 5.0; self._und_anchor = {}; self.corr = [0]   # корректор ring-idx 0 → актуатор 0

        class _Comp:                                       # имитация CompositePlant: делегирует в .tbt
            def __init__(self): self.tbt = _Tbt()
            def __getattr__(self, n): return getattr(self.__dict__["tbt"], n)

        g = scene3d.build_geometry(_Comp(), ExperimentState(Schema(["a"])))
        self.assertGreaterEqual(len(g["named"]), 3)                # сцена НЕ пустая (разворот .tbt сработал)
        corr = [n for n in g["named"] if n["kind"] == "corrector"]
        self.assertTrue(corr and corr[0].get("aids") == ["corr.000.hkick", "corr.000.vkick"])
        quad = [n for n in g["named"] if n["kind"] == "quad"]
        self.assertTrue(quad and "aids" not in quad[0])            # у не-корректора aids нет (семейного id нет в схеме)

    def test_family_gradient_aids_and_realized_dk(self):
        """Квадруполь/секступоль/октуполь получают id СЕМЕЙНОЙ Δk (контур оптики) — если он есть в схеме
        plant'а; info_fields добавляет живое поле actual.<famid>. Так магнит показывает реализованную контуром
        коррекцию (двигается при вкл/выкл ОС), а element.k* остаётся проектным."""
        from client import scene3d
        from client.windows import info_fields
        from control import ExperimentState, Schema

        class _M:
            def __init__(self, x, kind, dev):
                self.center = np.array([float(x), 0.0, 0.0]); self.kind = kind; self.dev = dev

        class _Ring:
            def __init__(self, mags): self.mags = mags; self.circumference = 10.0

        class _P:
            def __init__(self):
                self.ring = _Ring([_M(0, "quad", "und_QF1A"), _M(1, "sext", "und_SD1A"),
                                   _M(2, "oct", "und_OD1B")])
                self.lattice = 26; self.gap_mm = 5.0; self._und_anchor = {}
                # схема содержит семейные градиентные id (как у CompositePlant при optics=True)
                self._ids = ["quad.und_QF1A.dk", "sext.und_SD1A.dk2", "oct.und_OD1B.dk3"]
            def schema(self): return Schema(self._ids)

        g = scene3d.build_geometry(_P(), ExperimentState(Schema(["a"])))
        byk = {n["kind"]: n for n in g["named"]}
        self.assertEqual(byk["quad"].get("aids"), ["quad.und_QF1A.dk"])   # семейный id присвоен
        self.assertEqual(byk["sext"].get("aids"), ["sext.und_SD1A.dk2"])
        self.assertEqual(byk["oct"].get("aids"), ["oct.und_OD1B.dk3"])
        # info_fields проводит его в живое поле actual.<famid> рядом с проектным element.k*
        rows = [r[0] for r in info_fields("quad", byk["quad"]["name"], byk["quad"]["aids"])]
        self.assertIn("act.quad.und_QF1A.dk", rows)                       # ЖИВАЯ Δk контура (бывш. actual.*)
        self.assertIn(f"element.{byk['quad']['name']}.k1", rows)          # проектный градиент остаётся
        # нет семейного id в схеме → aids не присваивается (optics=False), поля actual нет
        class _P0(_P):
            def schema(self): return Schema(["corr.000.hkick"])
        g0 = scene3d.build_geometry(_P0(), ExperimentState(Schema(["a"])))
        self.assertNotIn("aids", [n for n in g0["named"] if n["kind"] == "quad"][0])

    def test_screen_live_gap_fallback_from_id(self):
        """ScreenRecorder._live_gap: экран БЕЗ строки source_ref в screens.csv берёт ондулятор из id экрана
        (SCR_<gid>→<gid>). Раньше такой экран читал зашитый GAP_MM и выглядел как включённый."""
        from control.recorders import ScreenRecorder, GAP_MM
        from control.state import UndulatorConfig

        class _St:
            undulators = {"und_01": UndulatorConfig(gid="und_01", gap_mm=5.0),
                          "und_07": UndulatorConfig(gid="und_07", gap_mm=50.0)}
        st = _St()
        self.assertAlmostEqual(ScreenRecorder(params="SCR_und_07")._live_gap(st), 50.0)   # фолбэк из id
        self.assertNotAlmostEqual(50.0, GAP_MM)                          # и это НЕ зашитый дефолт
        # неизвестный источник → зашитый GAP_MM (поведение по умолчанию сохранено)
        self.assertAlmostEqual(ScreenRecorder(params="SCR_zzz")._live_gap(st), GAP_MM)

    def test_magnet_boxes_oriented_and_typed(self):
        from client import scene3d
        g = {"centers": [[0, 0], [10, 0]],
             "magnets": [{"name": "Q1", "c": [5.0, 0.0], "ax": [1.0, 0.0], "ux": [0.0, 1.0], "L": 0.4, "kind": "quad"},
                         {"name": "B1", "c": [6.0, 0.0], "ax": [1.0, 0.0], "ux": [0.0, 1.0], "L": 1.0, "kind": "dipole"}]}
        boxes = scene3d.SceneModel(g).magnet_boxes()
        self.assertEqual(len(boxes), 2)
        c, a, u, hl, hw, hh, kind = boxes[0]
        self.assertEqual(kind, "quad")
        self.assertTrue(hl > 0 and hw > 0 and hh > 0)            # невырожденный блок
        self.assertAlmostEqual(float(a[0]), 1.0)                 # ось вдоль пучка (x)
        self.assertGreater(boxes[1][3], boxes[0][3])             # диполь длиннее квадруполя → больше блок

    def test_build_geometry_includes_magnet_bodies(self):
        from client import scene3d

        class _M:
            def __init__(self, x, kind, L):
                self.center = np.array([float(x), 0.0, 0.0]); self.kind = kind; self.L = float(L)
                self.dev = ""; self.axis = np.array([1.0, 0.0, 0.0]); self.uhat = np.array([0.0, 1.0, 0.0])

        class _R:
            def __init__(self):
                self.mags = [_M(0, "drift", 0.0), _M(1, "quad", 0.4), _M(2, "dipole", 1.0)]
                self.circumference = 5.0

        class _P:
            def __init__(self):
                self.ring = _R(); self.lattice = 26; self.gap_mm = 5.0; self._und_anchor = {}

        g = scene3d.build_geometry(_P())
        self.assertEqual(sorted(mg["kind"] for mg in g["magnets"]), ["dipole", "quad"])  # дрейф тела не имеет
        self.assertEqual(g["magnets"][0]["ax"], [1.0, 0.0])

    def test_pick_only_magnets_with_distance_gate(self):
        from client import scene3d
        g = {"centers": [[0, 0], [10, 0]],
             "named": [{"name": "Q1", "xy": [0.0, 0.0], "kind": "quad"},
                       {"name": "DR", "xy": [5.0, 0.0], "kind": "drift"}]}
        m = scene3d.SceneModel(g)
        self.assertEqual(m.nearest_named(5.0, 0.0)[1], "Q1")           # дрейф не пикаем → ближайший магнит
        self.assertIsNone(m.nearest_named(100.0, 0.0, max_dist=2.0))   # клик далеко от магнитов → None
        self.assertIsNotNone(m.nearest_named(0.3, 0.0, max_dist=2.0))  # у магнита → есть

    def test_pick_by_body_tag_returns_that_type(self):
        from client import scene3d
        g = {"centers": [[0, 0], [10, 0]],
             "named": [{"name": "QF1A", "xy": [0.0, 0.0], "kind": "quad", "dev": "und_QF1A"},
                       {"name": "DL1E", "xy": [0.3, 0.0], "kind": "dipole", "dev": "und_DL1E"}]}
        m = scene3d.SceneModel(g)
        # точка ближе к центру диполя, НО кликнули по телу квадруполя (tag) → вернётся квадруполь, не сосед
        self.assertEqual(m.nearest_named(0.25, 0.0, tag="und_QF1A")[1], "QF1A")
        self.assertEqual(m.nearest_named(0.25, 0.0)[1], "DL1E")        # без тега — ближайший центр (сосед)

    def test_build_geometry_screens_from_undulator_anchor(self):
        from client import scene3d
        if not os.path.exists(os.path.join(scene3d._project_root(), "workspace", "tables", "screens.csv")):
            self.skipTest("нет screens.csv")
        g = scene3d.build_geometry(_StubRingPlant())
        if "und_01" not in [s["gid"] for s in g["screens"]]:
            self.skipTest("в screens.csv нет источника und_01")
        sc = next(s for s in g["screens"] if s["gid"] == "und_01")
        self.assertEqual(sc["src"], [2.0, 1.0])                        # источник = живой якорь und_01 (mags[2])
        self.assertEqual(len(sc["center"]), 2)                         # центр экрана посчитан

    def test_start_plane_uses_beam_start_at_origin(self):
        from client import scene3d
        g = {"centers": [[5.0, 0.0], [6.0, 0.0]], "beam_start": {"pos": [0.0, 0.0], "dir": [1.0, 0.0]}}
        (cx, cy, _), (nx, ny, _) = scene3d.SceneModel(g).start_plane()
        self.assertEqual([cx, cy], [0.0, 0.0])                         # s=0 в начале координат, НЕ у centers[0]
        self.assertEqual([nx, ny], [1.0, 0.0])
        (cx2, cy2, _), _ = scene3d.SceneModel({"centers": [[5.0, 0.0], [6.0, 0.0]]}).start_plane()
        self.assertEqual([cx2, cy2], [5.0, 0.0])                       # без beam_start — у первого элемента

    def test_build_geometry_sensors_and_nearest(self):
        from client import scene3d
        g = scene3d.build_geometry(_StubRingPlant())
        self.assertEqual(len(g["sensors"]), 2)                        # два монитора → два сенсора
        self.assertEqual([s["idx"] for s in g["sensors"]], [0, 1])    # idx = порядок = индекс ebpm
        s = scene3d.SceneModel(g).nearest_sensor(3.0, 1.0)
        self.assertEqual(s["xy"], [3.0, 1.0])                         # ближайший сенсор к (3,1)

    @unittest.skipUnless(os.environ.get("SS_GUI_SMOKE") == "1",
                         "opt-in: НАСТОЯЩИЕ STL-тела (pyvista+visualize+STL) — SS_GUI_SMOKE=1")
    def test_stl_bodies_real_device(self):
        from client import scene3d
        try:
            import pyvista  # noqa: F401
            import visualize  # noqa: F401
        except Exception as e:
            self.skipTest(f"нет pyvista/visualize: {e}")
        hwp = os.path.join(scene3d._project_root(), "workspace", "tables", "hardware_library.csv")
        if not os.path.exists(hwp):
            self.skipTest("нет hardware_library.csv")
        mags = [{"dev": "und_UFC", "t": [0.0, 0.0, 0.0, 1.0, 2.0, 0.0], "kind": "quad"}]
        meshes = scene3d.build_magnet_stl_meshes(mags)   # STL-инстанс без построения кольца
        if not meshes:
            self.skipTest("STL для und_UFC недоступен в этой сборке")
        self.assertIn("und_UFC", meshes)
        mesh, kind = meshes["und_UFC"]
        self.assertEqual(kind, "quad")
        self.assertGreater(len(mesh.points), 0)          # меш реально собран из STL


class TestClientPanelFormat(unittest.TestCase):
    """Этап 2 (headless): чистое форматирование панели времени/скорости (без Qt-окна)."""

    def test_format_meta_strings(self):
        from client.cockpit import format_meta
        f = format_meta({"running": True, "model_time": 0.01234, "wall_time": 2.5,
                         "speed": 4.9e-3, "cycle": 7, "turn": 105, "alive": True})
        self.assertEqual(f["running"], "БЕЖИТ")
        self.assertIn("мс", f["model_time"])                     # 12.34 мс
        self.assertIn("×реал", f["speed"])
        self.assertEqual(f["cycle"], "7")
        self.assertEqual(f["alive"], "жив")
        self.assertEqual(format_meta({"running": False})["running"], "ПАУЗА")
        self.assertEqual(format_meta({"alive": False})["alive"], "ПОТЕРЯН")


class TestClientLayout(unittest.TestCase):
    """Этап 6 (headless): персистентность раскладки — make_layout + save/load/list round-trip (чистый JSON)."""

    def setUp(self):
        from client import layout as L
        self.L = L
        self.proj = "unittest_tmp_layout"
        import shutil
        shutil.rmtree(L.layout_dir(self.proj), ignore_errors=True)

    def tearDown(self):
        import shutil
        shutil.rmtree(self.L.layout_dir(self.proj), ignore_errors=True)

    def test_make_save_load_list(self):
        wins = [{"kind": "graph", "params": {"addr": "obs.ebpm.x:rms"}, "geom": [0, 0, 400, 300], "state": "normal"},
                {"kind": "info", "params": {"element": "SP01.QF1A"}, "geom": [10, 10, 300, 200], "state": "min"}]
        data = self.L.make_layout(wins, camera=[[1, 2, 3], [0, 0, 0], [0, 0, 1]], docks={"tree": True})
        self.assertEqual(data["version"], self.L.VERSION)
        p = self.L.save_layout(self.proj, "раскладка1", data)
        self.assertTrue(os.path.exists(p))
        got = self.L.load_layout(self.proj, "раскладка1")
        self.assertEqual(got["windows"][0]["params"]["addr"], "obs.ebpm.x:rms")
        self.assertEqual(got["camera"][0], [1, 2, 3])
        self.assertIn("раскладка1", self.L.list_layouts(self.proj))
        self.assertIsNone(self.L.load_layout(self.proj, "нет-такой"))
        self.L.save_last(self.proj, data)
        self.assertIsNotNone(self.L.load_last(self.proj))


@unittest.skipUnless(os.environ.get("SS_GUI_SMOKE") == "1",
                     "opt-in offscreen-smoke кокпита: SS_GUI_SMOKE=1 (PyVista+Qt offscreen)")
class TestClientCockpitOffscreen(unittest.TestCase):
    """Этапы 2–6 (opt-in): кокпит строится и обновляется offscreen без краха — панель отражает мету,
    сцена принимает снимок (зазор) и пикинг открывает инфо, окна-подписчики подписываются/обновляются,
    дерево строится, раскладка сериализуется. Гейт флагом; при ошибке Qt/VTK — skip."""

    def _env(self):
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from PySide6.QtWidgets import QApplication
        import pyvista as pv
        pv.OFF_SCREEN = True
        return QApplication.instance() or QApplication([])

    def test_cockpit_offscreen_tick_and_gap(self):
        try:
            app = self._env()
            from client import InProcLink, Snapshot
            from client.cockpit import Cockpit
            from client.scene3d import make_ring_scene
        except Exception as e:
            self.skipTest(f"нет Qt/PyVista offscreen: {e}")
        link = InProcLink()
        win = Cockpit(link, poll_ms=10)
        try:
            scene = make_ring_scene(gap_scale=100.0)
            scene.set_geometry({"centers": [[0, 0], [1, 0], [2, 1]], "mon_xy": [[1, 0]],
                                "named": [{"name": "SP01.QF1A", "xy": [2.0, 1.0], "kind": "quad"}],
                                "undulators": {"u": {"xy": [1.0, 0.0], "gap_mm": 5.0}}})
            win.bind_scene(scene)
            win.control.set_undulators(["u"])
            link.publish(Snapshot(values={"undulator.u.gap": 12.0},
                                  meta={"running": True, "model_time": 3e-3, "wall_time": 1.0,
                                        "speed": 1.2e-3, "cycle": 5, "seq": 1, "turn": 75, "alive": True}))
            win._tick()
            app.processEvents()
            self.assertEqual(win.control.lbl["cycle"].text(), "5")
            self.assertIn("мс", win.control.lbl["model_time"].text())
        finally:
            win.close()

    def test_bend_line_screens_drawn_as_one_actor(self):
        """Экраны у линеек диполей — одним актёром «bscreens» (+ линии визирования «blos»), не по актёру на экран."""
        try:
            self._env()
            from client.scene3d import make_ring_scene
        except Exception as e:
            self.skipTest(f"нет Qt/PyVista offscreen: {e}")
        scene = make_ring_scene()
        try:
            scr = [{"sid": f"SCR_DP{k}", "kind": "bend", "src": [float(k), 0.0], "center": [float(k), 20.0],
                    "axis": [0.0, 1.0], "w": 0.1, "h": 0.03} for k in range(3)]
            scene.set_geometry({"centers": [[0, 0], [1, 0], [2, 1]], "screens": scr})
            self.assertIn("bscreens", scene.actors)
            self.assertIn("blos", scene.actors)
            self.assertFalse([n for n in scene.actors if str(n).startswith("screen_SCR_DP")])
            self.assertEqual(scene.model.nearest_screen(2.1, 19.0, kind="bend")["sid"], "SCR_DP2")
        finally:
            scene.close()

    def test_windows_wait_while_camera_moves(self):
        """Пока крутят камеру (кнопка мыши, колесо, перелёт), окна графиков не перерисовываются — снимок
        откладывается и отдаётся после; сцена и панель обновляются всегда. Кривые рядов — без сглаживания."""
        try:
            self._env()
            from time import perf_counter
            from client import InProcLink, Snapshot
            from client.cockpit import Cockpit
            from client.scene3d import make_ring_scene
            from client.windows import GraphWindow
        except Exception as e:
            self.skipTest(f"нет Qt/PyVista offscreen: {e}")
        link = InProcLink()
        win = Cockpit(link, poll_ms=10)
        try:
            scene = make_ring_scene()
            scene.set_geometry({"centers": [[0, 0], [1, 0], [2, 1]], "undulators": {"u": {"xy": [1.0, 0.0], "gap_mm": 5.0}}})
            win.bind_scene(scene)

            class Spy:
                def __init__(self):
                    self.got = []

                def on_snapshot(self, snap):
                    self.got.append(int(snap.meta["seq"]))
            spy = Spy(); win._windows.append(spy)
            meta = lambda s: {"running": True, "model_time": 1e-3 * s, "wall_time": 1.0, "speed": 1e-3, "cycle": s,
                              "seq": s, "turn": s, "alive": True}
            self.assertFalse(scene.is_interacting())
            scene._dragging = True                                  # ЛКМ зажата — вращение
            link.publish(Snapshot(values={"undulator.u.gap": 8.0}, meta=meta(1))); win._tick()
            link.publish(Snapshot(values={"undulator.u.gap": 9.0}, meta=meta(2))); win._tick()
            self.assertEqual(spy.got, [])                           # окна ждут
            self.assertEqual(scene._target_gap["u"], 9.0)           # сцена получила снимок
            self.assertEqual(win.control.lbl["cycle"].text(), "2")  # панель тоже
            scene._dragging = False
            win._tick()
            self.assertEqual(spy.got, [2])                          # после — один, последний снимок
            scene._wheel_t = perf_counter()                         # колесо — тоже осмотр
            self.assertTrue(scene.is_interacting())
            scene._wheel_t = -1e9; scene._mmb_down = True           # СКМ (панорама)
            self.assertTrue(scene.is_interacting())
            scene._mmb_down = False
            link.publish(Snapshot(values={}, meta=meta(3))); win._tick()
            self.assertEqual(spy.got, [2, 3])                       # без осмотра — сразу
            win._windows.remove(spy)
            gw = GraphWindow("actual.quad.QF.dk")
            self.assertFalse(gw.curve.opts["antialias"])            # ряды без сглаживания (×2 дешевле перерисовка)
        finally:
            win.close()

    def test_scene_camera_navigation_keys(self):
        """Ctrl/Shift+←/→: камера перелетает на соседний элемент / соседний того же типа (без фокуса — подсказка)."""
        try:
            app = self._env()
            from client import InProcLink
            from client.cockpit import Cockpit
            from client.scene3d import make_ring_scene
        except Exception as e:
            self.skipTest(f"нет Qt/PyVista offscreen: {e}")
        link = InProcLink()
        win = Cockpit(link, poll_ms=10)
        try:
            scene = make_ring_scene()
            scene.set_geometry(dict(TestClientScene._nav_bundle(), centers=[[0, 0], [4, 0], [8, 0]]))
            win.bind_scene(scene)
            scene.fly_steps = 0                                     # без анимации — проверяем итог
            got = []
            scene.focused.connect(got.append)
            scene._center_on(100.0, 100.0)                          # камера не на элементе
            self.assertIsNone(scene.nav_step(+1))
            self.assertIn("не на элементе", got[-1])
            scene._center_on(0.0, 0.0); scene._set_focus_at(0.0, 0.0)   # «клик» по Q1
            win._nav(+1, False)
            self.assertEqual(tuple(round(v, 9) for v in scene.camera.focal_point[:2]), (1.0, 0.0))   # → C1
            win._nav(+1, True); win._nav(+1, True)                  # C1 → C1 (единственный COR)
            self.assertEqual(tuple(round(v, 9) for v in scene.camera.focal_point[:2]), (1.0, 0.0))
            win._nav(+1, False)                                     # → u1 (центр гребёнки)
            self.assertEqual(tuple(round(v, 9) for v in scene.camera.focal_point[:2]), (3.0, 0.0))
            win._nav(+1, True)                                      # Shift+→ — следующий ондулятор
            self.assertEqual(tuple(round(v, 9) for v in scene.camera.focal_point[:2]), (7.0, 0.0))
            self.assertIn("ондулятор u2", win.statusBar().currentMessage())
            win._nav(-1, False)                                     # Ctrl+← — навстречу пучку
            self.assertEqual(tuple(round(v, 9) for v in scene.camera.focal_point[:2]), (6.0, 0.0))
            scene.fly_steps = 4                                     # с анимацией — доезжает до цели
            win._nav(+1, False)                                     # Ctrl+→ B1 → u2 плавным перелётом
            import time as _t
            end = _t.time() + 2.0
            while scene._fly_timer is not None and _t.time() < end:
                app.processEvents(); _t.sleep(0.01)
            self.assertEqual(tuple(round(v, 9) for v in scene.camera.focal_point[:2]), (7.0, 0.0))
            self.assertEqual(len(win._nav_keys), 6)
        finally:
            win.close()

    def test_subscriber_windows_and_refcount(self):
        try:
            app = self._env()
            from client import InProcLink, Snapshot
            from client.cockpit import Cockpit
        except Exception as e:
            self.skipTest(f"нет Qt offscreen: {e}")
        link = InProcLink()
        win = Cockpit(link, poll_ms=10)
        try:
            win._open_graph("obs.ebpm.x:rms")               # окно подписалось на адрес
            link.pull()
            self.assertIn("obs.ebpm.x:rms", link.subscriptions())
            link.publish(Snapshot(values={"obs.ebpm.x:rms": 1.5e-6},
                                  meta={"seq": 1, "model_time": 1e-3}))
            win._tick()
            app.processEvents()
            self.assertEqual(len(win._windows), 1)
            win._windows[0]._toolwin.close()                # крестик окна снимает подписку
            app.processEvents()
            link.pull()
            self.assertEqual(len(win._windows), 0)
            self.assertNotIn("obs.ebpm.x:rms", link.subscriptions())
        finally:
            win.close()

    def test_point_and_screen_windows_construct(self):
        try:
            app = self._env()
            from client import Snapshot
            from client.windows import PointWindow, ScreenWindow, make_window
        except Exception as e:
            self.skipTest(f"нет Qt/pyqtgraph offscreen: {e}")
        pw = PointWindow("obs.ebpm.x:0", "obs.ebpm.y:0", trail=50)
        self.assertEqual(set(pw.addresses()), {"obs.ebpm.x:0", "obs.ebpm.y:0"})
        pw.on_snapshot(Snapshot(values={"obs.ebpm.x:0": 1e-6, "obs.ebpm.y:0": -2e-6}, meta={}))
        sw = ScreenWindow("SCR1", mesh=61)
        self.assertEqual(sw.addresses(), ["screen.SCR1"])
        sw.on_snapshot(Snapshot(values={"screen.SCR1": {"heatmap": [[1.0, 2.0], [3.0, 4.0]],
                                                         "e1_series": [[0, 5.0, 7.0]], "gap": 5.0, "e1": 7.0}},
                                meta={}))
        sw.on_snapshot(Snapshot(values={"screen.SCR1": {"error": "нет модулей"}}, meta={}))  # ошибка — не крах
        round_trip = make_window(pw.to_dict())                 # сериализация окна → пересоздание
        self.assertIsInstance(round_trip, PointWindow)
        self.assertEqual(round_trip.trail, 50)
        from client.windows import ScreenInfoWindow            # справка экрана: кнопка → request_open("screen", sid)
        si = ScreenInfoWindow("SCR_U01")
        self.assertEqual(si.to_dict()["kind"], "screen_info")
        got = {}
        si.request_open.connect(lambda k, a: got.update(kind=k, addr=a))
        si.request_open.emit("screen", "SCR_U01")
        self.assertEqual(got, {"kind": "screen", "addr": "SCR_U01"})
        self.assertIsInstance(make_window(si.to_dict()), ScreenInfoWindow)
        from client.windows import UndulatorInfoWindow                 # окно ондулятора: живой зазор + ручка
        uw = UndulatorInfoWindow("und_01")
        self.assertEqual(uw.addresses(), ["undulator.und_01.gap"])
        uw.on_snapshot(Snapshot(values={"undulator.und_01.gap": 7.5}, meta={}))
        self.assertIn("7.5", uw.val.text())
        self.assertIsInstance(make_window(uw.to_dict()), UndulatorInfoWindow)
        from client.windows import SensorInfoWindow                   # окно сенсора: параметры + живое x/y
        sn = SensorInfoWindow(5, name="SP01.BPM.6", pos=[1.0, 2.0, 0.0], sid="42")
        self.assertEqual(sn.addresses()[:2], ["obs.ebpm.x:5", "obs.ebpm.y:5"])     # живые показания x/y
        self.assertIn("element.SP01.BPM.6.yaw", sn.addresses())                    # + углы ориентации прибора
        sn.on_snapshot(Snapshot(values={"obs.ebpm.x:5": 1e-6, "obs.ebpm.y:5": -2e-6}, meta={}))
        self.assertIn("мкм", sn.vx.text())
        self.assertIsInstance(make_window(sn.to_dict()), SensorInfoWindow)
        app.processEvents()

    def test_orbit_modes_window(self):
        """Стандартный график «η-узор и моды FOFB»: окно рисует данные diag.orbit_modes, ручки δ/корректор
        перерисовывают, ошибка — текстом, раскладка пересоздаёт окно с параметрами."""
        try:
            app = self._env()
            from client import Snapshot
            from client.windows import OrbitModesWindow, DIAG_WINDOWS, make_window
        except Exception as e:
            self.skipTest(f"нет Qt/pyqtgraph offscreen: {e}")
        self.assertIs(DIAG_WINDOWS["orbit_modes"], OrbitModesWindow)
        w = OrbitModesWindow(delta_ppm=50.0, corr=1)
        self.assertEqual(w.addresses(), ["diag.orbit_modes"])
        d = {"eta_bpm": [0.01, 0.07, 0.002], "cols": [[1.0, -2.0, 0.5], [3.0, 0.0, -1.0]],
             "corr_ids": ["corr.000.hkick", "corr.001.hkick"], "sv": [1.0, 0.004], "rcond": 1e-2,
             "n_kept": 1, "n_modes": 2, "eta_reach": 0.19, "eta_reach_full": 0.75}
        w.on_snapshot(Snapshot(values={"diag.orbit_modes": d}, meta={}))
        x, y = w.c_eta.getData()
        np.testing.assert_allclose(y, np.array(d["eta_bpm"]) * 50.0)          # η·δ, мкм
        np.testing.assert_allclose(w.c_bet.getData()[1], d["cols"][1])       # волна корректора 1 (×1 мкрад, мкм)
        self.assertIn("1</b> из 2", w.info.text())
        self.assertIn("19%", w.info.text())
        w.sp_corr.setValue(0)
        np.testing.assert_allclose(w.c_bet.getData()[1], d["cols"][0])
        w.sp_delta.setValue(200.0)
        np.testing.assert_allclose(w.c_eta.getData()[1], np.array(d["eta_bpm"]) * 200.0)
        w.on_snapshot(Snapshot(values={"diag.orbit_modes": {"error": "нет FOFB"}}, meta={}))
        self.assertIn("нет FOFB", w.info.text())
        rt = make_window(w.to_dict())
        self.assertIsInstance(rt, OrbitModesWindow)
        self.assertEqual((rt.delta_ppm, rt.corr), (200.0, 0))
        app.processEvents()

    def test_info_redesign_object_specific_links_and_undulators(self):
        """Редизайн: объекто-специфичное InfoWindow, значения-гиперссылки, цветная карта+спектр+точка,
        конфиг ондуляторов (один включён), перенос точки через Link.set_screen."""
        try:
            self._env()
            from client import Snapshot, InProcLink
            from client.link import SET_SCREEN
            from client.windows import InfoWindow, ValueLink, ScreenWindow, make_window
        except Exception as e:
            self.skipTest(f"нет Qt/pyqtgraph offscreen: {e}")

        iq = InfoWindow("Q1", kind="quad")                          # квадруполь: только k1 (не k2/k3/theta0)
        self.assertIn("element.Q1.k1", iq.addresses())
        self.assertNotIn("element.Q1.k2", iq.addresses())
        self.assertNotIn("element.Q1.theta0", iq.addresses())
        ic = InfoWindow("C1", kind="corrector", aids=["corr.000.hkick", "corr.000.vkick"])
        self.assertIn("act.corr.000.hkick", ic.addresses())         # корректор: живые H/V кики (канон. act.*, шаг 4)
        self.assertIn("act.corr.000.vkick", ic.addresses())
        rt = make_window(ic.to_dict())                              # сериализация сохраняет kind/aids
        self.assertEqual((rt.kind, rt.aids), ("corrector", ["corr.000.hkick", "corr.000.vkick"]))

        got = {}                                                    # значение-ссылка эмитит request_open
        vl = ValueLink("element.Q1.k1", emit=lambda k, a: got.update(k=k, a=a))
        vl._on_link("graph::element.Q1.k1")
        self.assertEqual(got, {"k": "graph", "a": "element.Q1.k1"})
        vl._on_link("point::obs.ebpm.x:5|obs.ebpm.y:5")             # point-адрес 'ax|ay' цел (разделитель '::')
        self.assertEqual(got, {"k": "point", "a": "obs.ebpm.x:5|obs.ebpm.y:5"})

        sw = ScreenWindow("SCR1", mesh=61)                          # цветная карта + extent + настоящий спектр
        self.assertEqual(sw._point, (0.0, 0.0))
        sw.on_snapshot(Snapshot(values={"screen.SCR1": {
            "heatmap": [[1.0, 2.0], [3.0, 4.0]], "extent": [-1, 1, -1, 1],
            "spectrum": {"E_keV": [5.0, 7.0, 9.0], "flux": [1e3, 1e4, 1e2]}, "gap": 5.0, "e1": 7.0}}, meta={}))
        self.assertEqual(sw.params()["point"], [0.0, 0.0])
        self.assertIsInstance(make_window(sw.to_dict()), ScreenWindow)

        from client.cockpit import init_undulators                  # один ондулятор сведён, остальные разведены
        from control import UndulatorConfig, ExperimentState, Schema
        st = ExperimentState(Schema(["a"]))
        for i in (1, 2, 3):
            st.undulators[f"und_{i:02d}"] = UndulatorConfig(5.0, name=f"und_{i:02d}")
        init_undulators(st, 500.0)
        self.assertAlmostEqual(st.undulators["und_01"].gap_mm, 5.0)
        self.assertAlmostEqual(st.undulators["und_02"].gap_mm, 50.0)
        self.assertAlmostEqual(st.undulators["und_03"].gap_max, 50.0)

        lk = InProcLink()                                           # set_screen доносит точку спектра до движка
        lk.set_screen("screen.S", area=None, res=121, point=(0.3, -0.2))
        ss = [m for m in lk.pull() if m.kind == SET_SCREEN]
        self.assertTrue(ss and ss[0].value.get("point") == (0.3, -0.2))

        sw.bind_link(lk); lk.pull()                                 # переключатель «величина»: поток ↔ мощность
        self.assertEqual(sw.quantity, "flux")
        sw.qcmb.setCurrentIndex(1)
        ss = [m for m in lk.pull() if m.kind == SET_SCREEN]
        self.assertEqual(ss[-1].value.get("quantity"), "power")
        sw.on_snapshot(Snapshot(values={"screen.SCR1": {           # кадр мощности: пик и перехват в строке
            "heatmap": [[0.0, 640.0], [10.0, 5.0]], "extent": [-25, 25, -25, 25], "quantity": "power",
            "gap": 5.0, "e1": 7.0, "peak": 640.0, "total": 3370.0, "und_W": 2978.0, "bend_W": 392.0, "n_bend": 2}},
            meta={}))
        self.assertIn("Вт/мм²", sw.info.text())
        rt = make_window(sw.to_dict())
        self.assertEqual(rt.quantity, "power")                      # раскладка помнит величину
        sw.on_snapshot(Snapshot(values={"screen.SCR1": {"heatmap": [[9.0]], "quantity": "flux"}}, meta={}))
        self.assertIn("Вт/мм²", sw.info.text())                     # чужой кадр (до пересчёта) не рисуется

        self.assertEqual(sw._heat_value(25.0, 25.0), 5.0)           # значение карты под курсором ([u, v] = (x, y))
        self.assertIsNone(sw._heat_value(99.0, 0.0))
        sw.chk_log.setChecked(True)                                 # лог. шкала: цвет по log₁₀, данные — как были
        self.assertAlmostEqual(float(sw.item.image.max()), np.log10(640.0), places=9)
        self.assertEqual(sw._heat_value(25.0, 25.0), 5.0)
        E = np.linspace(1.0, 20.0, 191); F = 1e10 * (1 + 100 * np.exp(-((E - 7.0) / 0.2) ** 2))
        sw.on_snapshot(Snapshot(values={"screen.SCR1": {"heatmap": [[1.0, 2.0], [3.0, 4.0]], "quantity": "power",
                                                        "extent": [-1, 1, -1, 1], "spectrum": {"E_keV": E.tolist(),
                                                                                             "flux": F.tolist()}}},
                                meta={}))
        mk = sw._add_mark(7.05)                                     # «к пику»: встаёт на максимум 7.0 кэВ
        self.assertAlmostEqual(mk["E"], 7.0, places=6)
        self.assertEqual(sw.marks_tbl.rowCount(), 1)
        sw.marks_tbl.item(0, 0).setText("E₁")                       # имя правится в таблице → легенда
        sw.marks_tbl.item(0, 1).setText("12,5")                     # энергия правится (запятая тоже) → вертикаль едет
        self.assertEqual(mk["name"], "E₁")
        self.assertAlmostEqual(float(mk["line"].value()), 12.5)
        sw._add_mark(15.0, snap=False)
        rt = make_window(sw.to_dict())                              # раскладка помнит лог-шкалу и метки
        self.assertTrue(rt.log)
        self.assertEqual([(m["name"], round(m["E"], 6)) for m in rt._marks], [("E₁", 12.5), ("метка 2", 15.0)])
        sw.marks_tbl.selectRow(0); sw._delete_selected()
        self.assertEqual([m["name"] for m in sw._marks], ["метка 2"])
        sw._clear_marks()
        self.assertEqual(sw.marks_tbl.rowCount(), 0)

        import re                                                   # подписи осей без латинских SI-приставок
        from client.windows import _plot
        for units, y, log, want in (("1/м²", [-1.2e-3, 0.0], False, "(×10⁻³ 1/м²)"), ("м", [-2e-5, 1.5e-5], False, "(мкм)"),
                                    ("ф/с/мрад²/0.1%BW", [1e10, 3e17], True, "(ф/с/мрад²/0.1%BW)"),
                                    ("", [1e-6, 3e-6], False, "(×10⁻⁶)")):
            pw = _plot(); pw.resize(400, 300); pw.show()
            pw.setLabel("left", "q", units=units or None)
            if log:
                pw.setLogMode(x=False, y=True)
            pw.plot([0.0, 1.0], y)
            self._env().processEvents()
            self.assertIn(want, re.sub("<[^>]+>", "", pw.getAxis("left").labelString()))

        from client.windows import CurveHover                       # значение под курсором на кривой
        import pyqtgraph as pg
        pw = pg.PlotWidget(); cv = pw.plot([1.0, 2.0, 3.0], [10.0, 20.0, 30.0]); pw.resize(400, 300); pw.show()
        hv = CurveHover(pw, [(cv, "ряд", lambda x: f"x={x:g}", lambda y: f"y={y:g}")])
        self._env().processEvents()
        hv._move(pw.getPlotItem().vb.mapViewToScene(pg.Point(2.1, 12.0)))   # ближайшая по x — точка (2, 20)
        self.assertIn("y=20", hv.text.toHtml())

    def test_orientation_noise_and_panel_optics(self):
        """Доп. инфо: углы ориентации прибора (element.*.yaw/pitch/roll), закон+σ шума датчика, и живые
        тюн/хроматизм/adts на панели управления (клик по значению → график)."""
        try:
            self._env()
            from client import addresses as A
            from client.windows import info_fields, InfoWindow, SensorInfoWindow
            from client.cockpit import _optics_specs, ControlPanel
            from PySide6.QtWidgets import QLabel
        except Exception as e:
            self.skipTest(f"нет Qt offscreen: {e}")

        # углы ориентации резолвятся и у любого прибора есть в info_fields (в мрад, scale 1e3)
        class _MV:
            def orientation(self, dev): return {"yaw": -6.283, "pitch": 0.0, "roll": 1.5e-3}
            def position(self, dev): return (0.0, 0.0, 0.0)
            def field(self, dev): return {"theta0": 0, "k1": 0, "k2": 0, "k3": 0}
        view = type("V", (), {"machine": _MV(), "actual": None})()
        self.assertAlmostEqual(A.resolve(view, "element.Q.roll"), 1.5e-3)
        self.assertEqual(A.meta("element.Q.yaw").units, "рад")
        ori = [r for r in info_fields("quad", "Q1", None) if r[0].endswith(".yaw")]
        self.assertTrue(ori and len(ori[0]) > 3 and ori[0][3] == 1e3)          # 4-кортеж со scale рад→мрад
        self.assertIn("element.Q1.yaw", InfoWindow("Q1", kind="quad").addresses())
        self.assertTrue(any(r[0].endswith(".yaw") for r in                      # корректор — тоже прибор
                            info_fields("corrector", "C1", ["corr.000.hkick", "corr.000.vkick"])))

        # сенсор: ориентация + шум (закон + σ в мкм)
        sw = SensorInfoWindow(0, name="BPM1", pos=[0, 0, 0], sid="B01", meas_noise=1e-7)
        self.assertIn("element.BPM1.yaw", sw.addresses())
        texts = " ".join(w.text() for w in sw.findChildren(QLabel))
        self.assertIn("гауссов белый", texts)                                   # закон шума
        self.assertIn("0.100 мкм", texts)                                       # σ = 1e-7 м = 0.1 мкм
        self.assertEqual(SensorInfoWindow.from_params(sw.params()).meas_noise, 1e-7)   # раскладка хранит σ

        # панель: тюн/хроматизм/adts по компонентам, только если наблюдаемая есть
        st = type("S", (), {"observables": {"ebpm.x": 0, "tune": [0.3, 0.2],
                                            "chroma": [5., 6.], "adts": [1., 2., 3.]}})()
        specs = _optics_specs(st)
        self.assertEqual([s[0] for s in specs],
                         ["obs.tune:0", "obs.tune:1", "obs.chroma:0", "obs.chroma:1",
                          "obs.adts:0", "obs.adts:1", "obs.adts:2"])
        self.assertEqual(_optics_specs(type("S0", (), {"observables": {"ebpm.x": 0}})()), [])   # orbit-only пусто
        got = []
        cp = ControlPanel(link=type("L", (), {})())
        cp.set_optics(specs, lambda k, a: got.append((k, a)))
        self.assertEqual(len(cp._opt_links), 7)
        cp.update_optics({"obs.tune:0": 0.3141})
        self.assertIn("0.3141", cp._opt_links["obs.tune:0"].text())             # живое значение
        cp._opt_links["obs.tune:0"]._on_link("graph::obs.tune:0")
        self.assertEqual(got, [("graph", "obs.tune:0")])                        # клик → график (мониторинг)

    def test_pick_opens_info_and_tree_builds(self):
        try:
            app = self._env()
            from client import InProcLink
            from client.cockpit import Cockpit
            from client.scene3d import make_ring_scene
            from control import ExperimentState, Schema, UndulatorConfig
        except Exception as e:
            self.skipTest(f"нет Qt/PyVista offscreen: {e}")
        link = InProcLink()
        win = Cockpit(link, poll_ms=10)
        try:
            scene = make_ring_scene()
            scene.set_geometry({"centers": [[0, 0], [1, 0], [2, 1]],
                                "named": [{"name": "SP01.QF1A", "xy": [2.0, 1.0], "kind": "quad"}],
                                "undulators": {}})
            win.bind_scene(scene)
            scene.pick_nearest(2.0, 1.0)                    # пикинг → picked → _open_info
            app.processEvents()
            self.assertTrue(any(w.KIND == "info" for w in win._windows))
            # дерево
            st = ExperimentState(Schema(["a"]))
            st.observables["ebpm.x"] = np.zeros(3)
            st.undulators["und_01"] = UndulatorConfig(7.0, name="und_01")
            win.build_tree(st, {}, ["SCR1"])
            self.assertGreaterEqual(win.tree.topLevelItemCount(), 5)
            win.build_tree(st, {}, [("SCR_und_01", "undulator"), ("SCR_DP7", "bend")])   # экраны — по видам
            scr = next(win.tree.topLevelItem(i) for i in range(win.tree.topLevelItemCount())
                       if win.tree.topLevelItem(i).text(0) == "экраны")
            self.assertEqual(sorted(scr.child(i).text(0) for i in range(scr.childCount())),
                             ["у линеек диполей (модуль №3)", "у ондуляторов"])
        finally:
            win.close()

    def test_rmb_zoom_not_sticky_gates_hover(self):
        """Регрессия на залипание ПКМ-зума: ПКМ ловится на уровне Qt (`mousePressEvent`/`mouseReleaseEvent`),
        а НЕ через VTK-наблюдатели (их наличие на Right-Button ломало завершение dolly). Пока ПКМ зажата
        (`_rmb_down`), hover НЕ пикает. `_rmb_down` переключается синтезированными Qt-событиями ПКМ."""
        try:
            self._env()
            from client.scene3d import make_ring_scene
        except Exception as e:
            self.skipTest(f"нет Qt/PyVista offscreen: {e}")
        scene = make_ring_scene()
        try:
            scene.set_geometry({"centers": [[0, 0], [1, 0], [2, 1]],
                                "named": [{"name": "SP01.QF1A", "xy": [2.0, 1.0], "kind": "quad"}],
                                "undulators": {}})
            self.assertFalse(scene._rmb_down)                  # _enable_picking инициализировал флаг
            # ПКМ — на уровне Qt-виджета, НЕ VTK-наблюдатель (структурная гарантия от залипания):
            self.assertIn("mousePressEvent", type(scene).__dict__)
            self.assertIn("mouseReleaseEvent", type(scene).__dict__)
            # во время ПКМ-зума hover ДОЛЖЕН молчать (не пикать — иначе мешает dolly):
            scene._rmb_down = True
            scene._hover_name = "SENTINEL"
            scene._on_move()
            self.assertEqual(scene._hover_name, "SENTINEL")    # ранний выход, пик не вызван
            scene._rmb_down = False
            # синтезированные Qt-события ПКМ переключают флаг (super() отрабатывает зум VTK):
            try:
                from PySide6.QtGui import QMouseEvent
                from PySide6.QtCore import QPointF, QEvent, Qt
                def _mev(t):
                    return QMouseEvent(t, QPointF(10, 10), QPointF(10, 10), Qt.MouseButton.RightButton,
                                       Qt.MouseButton.RightButton, Qt.KeyboardModifier.NoModifier)
                scene.mousePressEvent(_mev(QEvent.Type.MouseButtonPress))
                self.assertTrue(scene._rmb_down)               # зажали ПКМ
                scene.mouseReleaseEvent(_mev(QEvent.Type.MouseButtonRelease))
                self.assertFalse(scene._rmb_down)              # отпустили — флаг снят
            except ImportError:
                pass                                           # синтез события недоступен — структурных проверок хватает
        finally:
            scene.close()

    def test_loops_panel_toggles_and_master(self):
        """Панель контуров САУ: список по именам файлов логики, переключатели вкл/выкл, мастер на все сразу,
        синхрон с живым состоянием из снимка."""
        try:
            self._env()
            from client.cockpit import ControlPanel, _loops_info
            from PySide6.QtCore import Qt
        except Exception as e:
            self.skipTest(f"нет Qt offscreen: {e}")

        class _RecLink:                                        # пишет команды, не трогая движок
            def __init__(self): self.cmds = []
            def command(self, a, v): self.cmds.append((a, v))
            def control(self, *a): pass

        # _loops_info достаёт имя файла логики контроллера из Scheduler.loops
        from control.controllers.integral_svd import IntegralSVD

        class _Spec:
            def __init__(self, name, en): self.controller = IntegralSVD(name, sensor="ebpm.x",
                                                                        actuator_key="hkick"); self.enabled = en; self.rate_hz = 2000.0
        info = _loops_info({"fofb_x": _Spec("fofb_x", True), "fofb_y": _Spec("fofb_y", False)})
        self.assertEqual({d["name"] for d in info}, {"fofb_x", "fofb_y"})
        self.assertTrue(all(d["file"].endswith(".py") and "integral_svd" in d["file"] for d in info))

        link = _RecLink()
        cp = ControlPanel(link)
        self.assertFalse(cp.box_loops.isVisible())             # пусто → панель скрыта
        cp.set_loops(info)
        self.assertEqual(set(cp._loop_chk), {"fofb_x", "fofb_y"})
        self.assertTrue(cp._loop_chk["fofb_x"].isChecked())
        self.assertFalse(cp._loop_chk["fofb_y"].isChecked())
        self.assertEqual(cp.chk_all.checkState(), Qt.PartiallyChecked)   # один вкл, один выкл

        cp._toggle_loop("fofb_y", True)                        # переключатель одного контура → команда
        self.assertIn(("loop.fofb_y.enabled", True), link.cmds)

        link.cmds.clear()                                      # мастер: сейчас все вкл → выключить все
        cp._loop_chk["fofb_y"].setChecked(True); cp._refresh_all_state()
        self.assertEqual(cp.chk_all.checkState(), Qt.Checked)
        cp._toggle_all()
        self.assertEqual(sorted(link.cmds), [("loop.fofb_x.enabled", False), ("loop.fofb_y.enabled", False)])
        self.assertEqual(cp.chk_all.checkState(), Qt.Unchecked)
        self.assertFalse(any(c.isChecked() for c in cp._loop_chk.values()))

        # синхрон с движком из снимка (без обратной команды)
        link.cmds.clear()
        cp.update_loops({"loop.fofb_x.enabled": True, "loop.fofb_y.enabled": False})
        self.assertTrue(cp._loop_chk["fofb_x"].isChecked())
        self.assertFalse(cp._loop_chk["fofb_y"].isChecked())
        self.assertEqual(link.cmds, [])                        # синхрон не шлёт команд

    def test_layout_roundtrip_reopens_windows(self):
        try:
            app = self._env()
            from client import InProcLink
            from client.cockpit import Cockpit
        except Exception as e:
            self.skipTest(f"нет Qt offscreen: {e}")
        link = InProcLink()
        win = Cockpit(link, project="unittest_tmp_cockpit", poll_ms=10)
        try:
            win._open_graph("meta.speed")
            win._open_graph("obs.ebpm.y:rms")
            app.processEvents()
            data = win.collect_layout()
            self.assertEqual(len(data["windows"]), 2)
            win.restore_layout(data)                        # закрывает и пересоздаёт окна
            app.processEvents()
            self.assertEqual(len(win._windows), 2)
            kinds = {w.KIND for w in win._windows}
            self.assertEqual(kinds, {"graph"})
        finally:
            win.close()
            import shutil
            from client import layout as L
            shutil.rmtree(L.layout_dir("unittest_tmp_cockpit"), ignore_errors=True)


@unittest.skipUnless(os.environ.get("SS_ENGINE_SMOKE") == "1",
                     "opt-in smoke на РЕАЛЬНОМ TbtPlant: SS_ENGINE_SMOKE=1 (строит 6D-кольцо, ~20 с)")
class TestClientEngineSmoke(unittest.TestCase):
    """Этап 1 (opt-in): build_session + EngineThread против НАСТОЯЩЕГО TbtPlant (ring_cpp). Поток шагает,
    модельное время/скорость идут, наблюдаемая и зазор резолвятся. Гейт флагом, чтобы не утяжелять набор."""

    def test_real_plant_runs(self):
        import time as _t
        try:
            import ring_cpp  # noqa: F401
        except Exception as e:
            self.skipTest(f"нет ring_cpp: {e}")
        from client import InProcLink
        from client.engine import build_session, EngineThread
        from client.scene3d import build_geometry

        plant, state, sch = build_session(settle_turns=30, fofb=True, gap_mm=6.0, steps_per_cycle=2)
        geom = build_geometry(plant, state)                      # геометрия сцены на реальном кольце
        self.assertGreater(len(geom["centers"]), 100)
        self.assertTrue(geom["undulators"])                      # якоря ондуляторов найдены
        link = InProcLink()
        eng = EngineThread(link, sch, steps_per_cycle=2)
        gid = next(iter(state.undulators), None)
        link.subscribe("obs.ebpm.x:rms")
        link.subscribe("meta.speed")
        link.subscribe("meta.cycle")
        if gid:
            link.subscribe(f"undulator.{gid}.gap_target")
            link.command(f"undulator.{gid}.gap", 8.0)
        link.control("run")
        eng.start()
        snap = None
        try:
            end = _t.time() + 90
            while _t.time() < end:
                snap = link.poll_snapshot()
                if snap is not None and snap.meta.get("cycle", 0) >= 2:
                    break
                _t.sleep(0.05)
        finally:
            eng.stop()
            eng.join(timeout=30)
            plant.close()
        self.assertIsNotNone(snap)
        self.assertGreaterEqual(snap.meta["cycle"], 2)
        self.assertGreater(snap.meta["speed"], 0.0)
        self.assertIsInstance(snap.values["obs.ebpm.x:rms"], float)
        if gid:
            self.assertAlmostEqual(snap.values[f"undulator.{gid}.gap_target"], 8.0)


class TestScreenHeatMap(unittest.TestCase):
    """Тепловая карта экранов: точная угловая мощность ондулятора (Льенар по периоду) и веера диполей."""

    @classmethod
    def setUpClass(cls):
        und = os.path.join(ROOT, "undulators")
        if und not in sys.path:
            sys.path.insert(0, und)
        import undulator_sr as sr
        cls.sr = sr

    def test_lienard_peak_and_total_match_closed_forms(self):
        """Таблица dP/dΩ: пик на оси = формула Кима, интеграл = 0.633·E²B0²·(Nλ_u)·I (без подгонки)."""
        sr = self.sr
        for gap in (5.0, 12.0):
            B0 = sr.B0_of_gap(gap); K = sr.K_of_B0(B0)
            tab = sr.angular_power_table(K)
            self.assertAlmostEqual(tab["peak"] / 1e9 / sr.power_density_onaxis(B0, K), 1.0, delta=5e-3)
            P_nlu = 0.633 * sr.P.E ** 2 * B0 ** 2 * sr.P.N * sr.P.lam_u * sr.P.I * 1e3
            self.assertAlmostEqual(tab["total_W"] / P_nlu, 1.0, delta=5e-3)

    def test_lienard_shape_elongated_in_oscillation_plane(self):
        """При K≈1.85 пятно шире в плоскости колебаний (±K/γ), чем поперёк (~1/γ) — не круглый гаусс."""
        sr = self.sr
        K = sr.K_of_B0(sr.B0_of_gap(5.0))
        tab = sr.angular_power_cached(K)
        F, tx, ty = tab["F"], tab["tx"], tab["ty"]

        def fwhm(a, pr):
            i = np.where(pr >= pr.max() / 2)[0]
            return a[i[-1]] - a[i[0]]
        wx = fwhm(tx, F[:, ty.size // 2]); wy = fwhm(ty, F[tx.size // 2, :])
        self.assertGreater(wx / wy, 2.0)
        self.assertAlmostEqual(float(sr.angular_power(tab, 0.0, 0.0)), tab["peak"], delta=1e-6 * tab["peak"])
        self.assertEqual(float(sr.angular_power(tab, 1.0, 0.0)), 0.0)          # вне таблицы — ноль

    def test_interference_summed_over_energy_equals_lienard(self):
        """Парсеваль: интерференционная модель (этап B), просуммированная по энергиям, на оси = Льенар.
        Поэтому интерференция в тепловую карту не входит."""
        sr = self.sr
        import undulator_field as uf
        B0 = sr.B0_of_gap(5.0); K = sr.K_of_B0(B0)
        tr = uf.trajectory(K, sr.P.lam_u, sr.P.N, sr.gamma(), ppp=128)   # ppp=64 даёт алиасинг выше ~150 кэВ
        scale, _ = uf.calibrate(tr)
        Es = np.arange(0.2, 230.0, 0.025)                           # на оси спектр жёсткий: до 120 кэВ лишь ~95%
        d = uf._dirs(np.array([0.0]), np.array([0.0]))
        F = np.concatenate([uf.amplitude(tr, Es[i:i + 1500], d)[0] for i in range(0, Es.size, 1500)]) * scale
        P_par = 1.602176634e-13 * np.trapezoid(F, Es) * 1e6          # Вт/мрад² → Вт/рад²
        P_lie = sr.angular_power_cached(K)["peak"]
        self.assertAlmostEqual(P_par / P_lie, 1.0, delta=0.03)

    def test_bend_fan_reaches_screen_edge_not_center(self):
        """reaches_screen ловит веер, задевающий лишь край экрана (illuminates по центру его пропускает)."""
        import bend_screen as bs
        g = self.sr.gamma()
        d = dict(C=np.zeros(3), axis=np.array([1.0, 0, 0]), vhat=np.array([0, 0, 1.0]), theta0=0.010)
        D, ang = 10.0, 0.0065                                       # центр экрана за краем веера (±5 мрад)
        C = D * np.array([math.cos(ang), math.sin(ang), 0.0])
        scr = dict(C=C, u=np.array([-math.sin(ang), math.cos(ang), 0.0]), v=np.array([0, 0, 1.0]),
                   n=-C / D, w=40.0, h=20.0)                       # ±2 мрад по горизонтали
        self.assertFalse(bs.illuminates(d, C, g))
        self.assertTrue(bs.reaches_screen(d, scr, g))
        scr_far = dict(scr, C=D * np.array([math.cos(0.02), math.sin(0.02), 0.0]))
        self.assertFalse(bs.reaches_screen(d, scr_far, g))

    def test_undulator_screen_gets_flanking_dipole_fans(self):
        """Реш.27, SCR_U01: ондулятор ≈ Nλ_u-мощность целиком + веера двух соседних диполей (gated на БД)."""
        tb = os.path.join(ROOT, "workspace", "tables")
        if not (os.path.exists(os.path.join(tb, "screens.csv")) and os.path.exists(os.path.join(tb, "element_groups.csv"))):
            self.skipTest("нет screens.csv/element_groups.csv")
        cwd = os.getcwd(); os.chdir(ROOT)
        try:
            import screen_analysis as sa
            scr = next((s for s in sa.load_screens(27) if s["sid"] == "SCR_U01"), None)
            if scr is None:
                self.skipTest("нет экрана SCR_U01 в реш.27")
            ci, byid = sa.load_lattice(27, None); groups = sa.load_groups(27)
            emit = sa.make_emitters(groups, ci, byid, 5.0)
            found = sa.find_illuminators(scr, emit)
            bends = sa.find_bends(scr, ci, byid, set().union(*groups.values()))
            fp = sa.footprint(scr, [emit[gid] for gid in found], 161, bends)
        finally:
            os.chdir(cwd)
        self.assertEqual(found, ["und_01"])
        self.assertEqual(fp["n_bend"], 2)
        self.assertGreater(fp["und_W"], 0.98 * 2977.9)
        self.assertTrue(200.0 < fp["bend_W"] < 600.0, fp["bend_W"])

    def test_live_power_map_for_cockpit(self):
        """Карта мощности кокпита (gated на БД): экран, которого нет в этой решётке, строится по оси ИД как в
        сцене; пятно ИД вытянуто по горизонтали; зазор живой (больше зазор — меньше мощность)."""
        tb = os.path.join(ROOT, "workspace", "tables")
        if not (os.path.exists(os.path.join(tb, "screens.csv")) and os.path.exists(os.path.join(tb, "element_groups.csv"))):
            self.skipTest("нет screens.csv/element_groups.csv")
        cwd = os.getcwd(); os.chdir(ROOT)
        try:
            import screen_analysis as sa
            if "und_01" not in sa.load_groups(26):
                self.skipTest("нет und_01 в реш.26")
            gaps = {f"und_{i:02d}": 50.0 for i in range(1, 39)}
            fp5 = sa.live_power_map(26, "SCR_U01", dict(gaps, und_01=5.0), 161, bends=False)
            fp8 = sa.live_power_map(26, "SCR_U01", dict(gaps, und_01=8.0), 161, bends=False)
            self.assertIsNone(sa.live_power_map(26, "SCR_BM08", gaps, 41))   # волноотвод — не ондуляторный экран
        finally:
            os.chdir(cwd)
        self.assertEqual([g for g, _ in fp5["illuminators"]][:1], ["und_01"])
        self.assertAlmostEqual(fp5["D"], 20.0, delta=1e-6)                   # экраны кокпита — 20 м от ИД
        S = fp5["S"]; m = S.shape[0] // 2                                   # ширина по полувысоте (СКО — хвосты)
        wu = int((S[:, m] >= S.max() / 2).sum()); wv = int((S[m, :] >= S.max() / 2).sum())
        self.assertGreater(wu, 2 * wv)                                       # ±K/γ по горизонтали, ~1/γ по вертикали
        self.assertGreater(fp5["und_W"], 0.98 * self.sr.angular_power_cached(
            self.sr.K_of_B0(self.sr.B0_of_gap(5.0)))["total_W"])
        self.assertLess(fp8["peak"], fp5["peak"])

    def test_bend_line_screens_at_central_module(self):
        """Экраны у линеек диполя (gated на БД): у каждой линейки из 5 модулей (и у разбитых вставкой) — экран
        на 20 м по касательной в центре модуля №3; картина по траектории — непрерывная полоса без стыков вееров,
        поток на ε_c в центре = локальная ε_c модуля №3, спектр сплошной с пиком у ε_c."""
        tb = os.path.join(ROOT, "workspace", "tables")
        if not os.path.exists(os.path.join(tb, "element_groups.csv")):
            self.skipTest("нет element_groups.csv")
        cwd = os.getcwd(); os.chdir(ROOT)
        try:
            import screen_analysis as sa
            import sr_trace as st
            bs = sa.bend_line_screens(26)
            if not bs:
                self.skipTest("нет линеек диполей в реш.26")
            b = next(x for x in bs if x["dev"].endswith("_3"))
            v = sa.bend_view(26, b["sid"], 81, "power")
            ctx, trs = sa._bend_traces(26, sa.live_context(26, b["sid"])["scr"])
            ok, psi, ec = st.stationary_points(trs[0], np.array([b["C"]]))
            sp = sa.bend_spectrum(26, b["sid"], 0.0, 0.0)
        finally:
            os.chdir(cwd)
        self.assertEqual(len({x["sid"] for x in bs}), len(bs))
        self.assertEqual(sum(1 for x in bs if x["dev"].startswith("und_J")), 2)   # инжекционные (4+1) — тоже
        for x in bs:
            np.testing.assert_allclose(x["C"], x["P"] + 20.0 * x["t"], atol=1e-9)
            self.assertAlmostEqual(float(np.dot(x["n"], x["t"])), -1.0, places=12)
        S = v["S"]; m = S.shape[1] // 2
        row = S[:, m]
        self.assertGreater(v["total"], 0.0)
        self.assertGreater(float(row.min()), 0.2 * float(row.max()))           # по горизонтали — без провалов
        self.assertTrue(bool(ok[0]))
        self.assertAlmostEqual(float(ec[0]) / b["ec"], 1.0, delta=2e-3)        # в центре — модуль №3
        self.assertAlmostEqual(float(psi[0]), 0.0, delta=1e-9)
        Ep = float(sp["E_keV"][int(np.argmax(sp["flux"]))])
        self.assertTrue(0.6 * b["ec"] < Ep < 1.0 * b["ec"], Ep)                # пик угловой плотности ~0,83·ε_c

    def test_fan_on_orbit_shifts_point_and_tangent(self):
        """Веер по орбите: точка отбора сдвигается на (x, y), касательная поворачивается на (x′, y′)."""
        import electron_source as es
        st = np.array([[2e-6, 3e-6, -1e-6, 4e-6, 0.0, 0.0]])          # вход = выход: орбита постоянна по дуге
        et = dict(inst2mag={"7": 0}, st_in=st, st_out=st)
        U = np.array([0.0, 1.0, 0.0]); V = np.array([0.0, 0.0, 1.0]); t = np.array([1.0, 0.0, 0.0])
        em = dict(iid="7", theta0=-0.01, alpha=0.002, U=U, vn=V, t=t, P=np.zeros(3))
        out = es.fan_on_orbit(em, et)
        np.testing.assert_allclose(out["P"], 2e-6 * U - 1e-6 * V, atol=1e-15)
        self.assertAlmostEqual(float(np.dot(out["t"], U)), 3e-6, delta=1e-12)
        self.assertAlmostEqual(float(np.dot(out["t"], V)), 4e-6, delta=1e-12)
        self.assertAlmostEqual(float(np.dot(out["vn"], out["t"])), 0.0, delta=1e-15)
        self.assertIs(es.fan_on_orbit(dict(em, iid="нет"), et)["P"], em["P"])   # магнита нет — без изменений

    def test_rigid_undulator_pitch_does_not_steer_light(self):
        """Жёсткий наклон ИД на 0.2 мрад поворачивает рамку железа, но НЕ электрон (нулевой интеграл поля):
        источник по орбите — пятно стоит; по рамке железа было бы D·θ (gated на БД и C++-ядро)."""
        import tempfile, shutil
        tb = os.path.join(ROOT, "workspace", "tables")
        if not os.path.exists(os.path.join(tb, "element_groups.csv")):
            self.skipTest("нет element_groups.csv")
        import ring_cpp as rc
        if not os.path.exists(rc.EXE):
            self.skipTest("нет C++-ядра MatrixTracker")
        cwd = os.getcwd(); os.chdir(ROOT)
        tmp = tempfile.mkdtemp(prefix="ss_pitch_")
        try:
            import misalign_demo as md, electron_source as es, screen_analysis as sa
            groups = sa.load_groups(27)
            if "und_19" not in groups:
                self.skipTest("нет und_19 в реш.27")
            md.perturbed_group_ws(27, "und_19", dict(dx=0, dy=0, dz=0, dyaw=0, dpitch=2e-4, droll=0), tmp)
            read0 = es.mt._read
            g = groups["und_19"]
            _, a0, _, v0 = sa.emitter_frame(g, *sa.load_lattice(27, None))
            _, a1, _, _ = sa.emitter_frame(g, *sa.load_lattice(27, tmp))
            _, d0 = es.device_source(es.electron_track(27), g)
            _, d1 = es.device_source(es.electron_track(27, tmp), g)
            self.assertIs(es.mt._read, read0)                         # ws_tables вернул чтение БД
        finally:
            os.chdir(cwd); shutil.rmtree(tmp, ignore_errors=True)
        self.assertAlmostEqual(float(np.dot(a1 - a0, v0)), -2e-4, delta=1e-8)   # железо наклонено
        self.assertLess(abs(float(np.dot(d1 - d0, v0))), 1e-6)                 # электрон — нет (< 1 мкрад)


class TestScreenHeatMapAccurate(unittest.TestCase):
    """Точный режим тепловой карты (sr_trace): Льенар по траектории против замкнутых форм и быстрого режима."""

    @classmethod
    def setUpClass(cls):
        und = os.path.join(ROOT, "undulators")
        if und not in sys.path:
            sys.path.insert(0, und)
        import undulator_sr as sr, sr_trace as st, bend_sr as bsr
        cls.sr, cls.st, cls.bsr = sr, st, bsr
        cls.g = sr.gamma()

    @staticmethod
    def _screen(D, w_m, h_m):
        return dict(C=np.array([D, 0.0, 0.0]), n=np.array([-1.0, 0.0, 0.0]), u=np.array([0.0, 1.0, 0.0]),
                    v=np.array([0.0, 0.0, 1.0]), w=w_m * 1e3, h=h_m * 1e3)

    def _map(self, tr, scr, mesh):
        import screen_analysis as sa
        hw, hh, UU, VV, cell, pts = sa._grid(scr, mesh)
        S = self.st.power_on_screen(tr, pts.reshape(-1, 3), scr["n"], self.g, self.sr.P.I).reshape(mesh, mesh)
        return S, UU, VV, cell, pts

    def _ideal_undulator(self, ppp=32, ends=None):
        sr = self.sr; p = sr.P
        kap0 = sr.B0_of_gap(5.0) / (p.E / 0.299792458)
        n = 2 * p.N
        sj = (np.arange(n) - (n - 1) / 2.0) * p.lam_u / 2.0
        a = np.where(np.arange(n) % 2 == 0, 1.0, -1.0)
        if ends is not None:
            a[0] *= ends; a[-1] *= ends
        return self.st.wiggle_trace(np.zeros(3), [1.0, 0, 0], [0, 1.0, 0], sj, a, kap0, p.lam_u, ppp, self.g,
                                    centered=ends is None), a

    def _module(self, theta=-9.573e-3, L=0.4178, kind="dq"):
        from build_screens import _rot
        st = self.st
        rho, B, ec = self.bsr.bend_geom(theta, L, self.sr.P.E)
        m = dict(C=np.zeros(3), axis=np.array([1.0, 0, 0]), uhat=np.array([0, 1.0, 0]), vhat=np.array([0, 0, 1.0]),
                 theta0=theta, rho=rho, B=B, L=L, dev="TEST", iid="1", kind=kind)
        O = m["C"] + rho * m["uhat"]
        m.update(O=O, P_in=O + _rot(m["C"] - O, m["vhat"], -theta / 2), P_out=O + _rot(m["C"] - O, m["vhat"], theta / 2),
                 t_in=st._unit(_rot(m["axis"], m["vhat"], -theta / 2)), t_out=st._unit(_rot(m["axis"], m["vhat"], theta / 2)))
        return m

    def test_parse_effects(self):
        st = self.st
        self.assertEqual(st.parse_effects(None), frozenset(st.EFFECTS))
        self.assertEqual(st.parse_effects("all,-beam"), frozenset(st.EFFECTS) - {"beam"})
        self.assertEqual(st.parse_effects("-fringe,-poles"), frozenset({"extended", "beam"}))
        self.assertEqual(st.parse_effects("extended,poles"), frozenset({"extended", "poles"}))
        self.assertEqual(st.parse_effects("none"), frozenset())
        with self.assertRaises(ValueError):
            st.parse_effects("all,-магия")

    def test_ideal_undulator_matches_lienard_table(self):
        """N идеальных периодов, далёкий экран: карта ≡ табличный Льенар быстрого режима, интеграл ≡ Лармор."""
        sr, st = self.sr, self.st
        K = sr.K_of_B0(sr.B0_of_gap(5.0)); tab = sr.angular_power_cached(K)
        tr, _ = self._ideal_undulator(ppp=64)
        D = 50.0
        scr = self._screen(D, 2 * (K + 8) / self.g * D, 2 * 8 / self.g * D)
        S, UU, VV, cell, pts = self._map(tr, scr, 81)
        R = np.linalg.norm(pts, axis=2)
        Ft = sr.angular_power(tab, pts[..., 1] / R, pts[..., 2] / R) * (D / R) / R ** 2
        self.assertAlmostEqual(S[40, 40] / Ft[40, 40], 1.0, delta=1e-3)
        self.assertLess(float(np.max(np.abs(S - Ft))) / float(Ft.max()), 3e-3)
        P_tr = st.trace_power(tr, self.g, sr.P.I)
        self.assertAlmostEqual(P_tr / tab["total_W"], 1.0, delta=1e-3)
        self.assertAlmostEqual(float(S.sum() * cell) / P_tr, 1.0, delta=3e-3)
        tr2, _ = self._ideal_undulator(ppp=128)                         # сходимость по шагу (дефолт CLI — 64)
        S2 = self._map(tr2, scr, 81)[0]
        self.assertLess(float(np.max(np.abs(S2 - S))) / float(S.max()), 1e-5)

    def test_end_poles_scale_power_and_close_trajectory(self):
        """Концевые полюса половинной силы: мощность ∝ Σa², электрон выходит параллельно входу, средний угол ~0."""
        st = self.st
        tr0, a0 = self._ideal_undulator()
        tr1, a1 = self._ideal_undulator(ends=0.5)
        r = st.trace_power(tr1, self.g, 0.2) / st.trace_power(tr0, self.g, 0.2)
        self.assertAlmostEqual(r, float(np.sum(a1 ** 2) / np.sum(a0 ** 2)), delta=1e-4)
        K_g = self.sr.K_of_B0(self.sr.B0_of_gap(5.0)) / self.g
        self.assertLess(abs(float(tr1["t"][-1, 1])), 1e-2 * K_g)             # выход ∥ входу (до полушага)
        self.assertLess(abs(float(np.mean(tr1["t"][:, 1]))), 2e-2 * K_g)     # конус по оси, не на K/γ

    def test_hard_edge_dipole_power_profile_and_exit(self):
        """Жёсткий диполь: выход = аналитика дуги, мощность = 1,2654·E²B²LI, верт. профиль = power_vprofile."""
        st, bsr = self.st, self.bsr
        m = self._module()
        tr = st.chain_trace([m], self.g, None, fringe=False)
        self.assertLess(float(np.linalg.norm(tr["exit_t"] - m["t_out"])), 1e-12)
        self.assertLess(float(np.linalg.norm(tr["exit_r"] - m["P_out"])), 1e-10)
        P_tr = st.trace_power(tr, self.g, 0.2)
        self.assertAlmostEqual(P_tr / (bsr.total_power_kW(m["B"], m["L"], 6.0, 0.2) * 1e3 * 1.2654 / 1.266), 1.0, delta=2e-4)
        D = 10.0
        scr = self._screen(D, abs(m["theta0"]) * D * 1.6, 30 / self.g * D)
        S, UU, VV, cell, _ = self._map(tr, scr, 121)
        self.assertAlmostEqual(float(S.sum() * cell) / P_tr, 1.0, delta=2e-3)
        vp = S[60, :]; ref = bsr.power_vprofile(VV[60, :] / D, self.g)
        self.assertLess(float(np.max(np.abs(vp / vp.max() - ref / ref.max()))), 1e-4)

    def test_soft_edge_keeps_bend_angle_and_scales_power(self):
        """Мягкий край (симметричный профиль, ∫f = L): касательная и линия выхода — как у жёсткого края,
        мощность ∝ ∫f²ds/L (меньше жёсткой)."""
        st = self.st
        m = self._module(kind="dipole")
        L, w = m["L"], 0.010
        x = np.linspace(-0.35, 0.35, 7001)
        f = 0.5 * (np.tanh((x + L / 2) / w) - np.tanh((x - L / 2) / w))
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(x))])
        prof = dict(x=x, f=f, cum=cum, half=float(x[-1]), integral=float(cum[-1]))
        hard = st.chain_trace([m], self.g, None, fringe=False)
        soft = st.chain_trace([m], self.g, None, fringe=True, profiles=[prof])
        self.assertLess(float(np.linalg.norm(soft["exit_t"] - hard["exit_t"])), 1e-12)
        dr = soft["exit_r"] - hard["exit_r"]
        self.assertLess(float(np.linalg.norm(dr - np.dot(dr, hard["exit_t"]) * hard["exit_t"])), 1e-7)
        fs = f * (L / prof["integral"])
        ratio = float(np.trapezoid(fs ** 2, x) / L)
        self.assertAlmostEqual(st.trace_power(soft, self.g, 0.2) / st.trace_power(hard, self.g, 0.2), ratio, delta=1e-4)
        self.assertLess(ratio, 1.0)

    def test_beam_blur_adds_second_moments(self):
        """Свёртка с пучком: вторые моменты складываются, интеграл сохраняется (FFT-гауссиана, σ и меньше пикселя)."""
        st = self.st
        n = 201; d = 2e-5
        u = (np.arange(n) - n // 2) * d
        UU, VV = np.meshgrid(u, u, indexing="ij")
        s0 = 3e-4
        S = np.exp(-(UU ** 2 + VV ** 2) / (2 * s0 ** 2))
        for su, sv in ((2e-4, 1e-4), (5e-6, 3e-6)):
            B = st.gauss_blur(S, np.diag([su ** 2, sv ** 2]), d, d)
            self.assertAlmostEqual(float(B.sum() / S.sum()), 1.0, delta=1e-6)      # до вытекания за край
            mu = float((B * UU ** 2).sum() / B.sum()); mv = float((B * VV ** 2).sum() / B.sum())
            self.assertAlmostEqual(mu / (s0 ** 2 + su ** 2), 1.0, delta=1e-3)
            self.assertAlmostEqual(mv / (s0 ** 2 + sv ** 2), 1.0, delta=1e-3)

    def test_scr_u01_accurate_vs_fast(self):
        """Реш.27, SCR_U01 (gated на БД): точный режим находит тот же ИД и обе цепочки соседних диполей; ИД даёт
        Σa²/2N мощности быстрого (концевые полюса); мягкий край уменьшает мощность вееров."""
        tb = os.path.join(ROOT, "workspace", "tables")
        if not (os.path.exists(os.path.join(tb, "screens.csv")) and os.path.exists(os.path.join(tb, "element_groups.csv"))):
            self.skipTest("нет screens.csv/element_groups.csv")
        st = self.st
        cwd = os.getcwd(); os.chdir(ROOT)
        try:
            import screen_analysis as sa
            scr = next((s for s in sa.load_screens(27) if s["sid"] == "SCR_U01"), None)
            if scr is None:
                self.skipTest("нет экрана SCR_U01 в реш.27")
            ctx = st.make_context(27, None, None, 5.0, ppp=32)
            fp = st.footprint_accurate(scr, ctx, "all,-beam", 61)
            nof = st.footprint_accurate(scr, ctx, "all,-beam,-fringe", 61)
            tr = st._und_trace(ctx, "und_01", True)
        finally:
            os.chdir(cwd)
        self.assertEqual(fp["illuminators"], ["und_01"])
        self.assertEqual(len(fp["chains"]), 2)
        self.assertEqual(tr["n_poles"], 60)
        P_tr = st.trace_power(tr, self.g, self.sr.P.I)
        self.assertAlmostEqual(fp["und_W"] / P_tr, 1.0, delta=1e-2)          # экран ловит весь конус ИД
        ideal = self.sr.angular_power_cached(self.sr.K_of_B0(self.sr.B0_of_gap(5.0)))["total_W"]
        self.assertAlmostEqual(P_tr / ideal, tr["sum_a2"] / (2 * self.sr.P.N), delta=2e-3)
        self.assertLess(fp["bend_W"], nof["bend_W"])


import contextlib as _ctx


@_ctx.contextmanager
def _temp_cavities(rows):
    """Временные резонаторы установки в rf_cavities.csv: rows — [(lattice, (точка, нормаль), share|None)];
    по выходе файл возвращается как был."""
    import shutil
    import exp_planes as ep
    path = os.path.join(mt.TB, "rf_cavities.csv"); bak = path + ".testbak"
    had = os.path.exists(path)
    if had:
        shutil.copy2(path, bak)
    try:
        for k, (lat, pl, sh) in enumerate(rows, 1):
            ep.write_cavity(lat, pl, sh, cavity_id=900 + k, note="тест")
        yield
    finally:
        if had:
            shutil.move(bak, path)
        elif os.path.exists(path):
            os.remove(path)


@_ctx.contextmanager
def _temp_kick_tables():
    """Временные строки импульсных кикеров: pulsed_kickers.csv / kicker_timing.csv по выходе как были
    (не было файла — удаляется)."""
    import shutil
    saved = []
    for n in ("pulsed_kickers.csv", "kicker_timing.csv"):
        p = os.path.join(mt.TB, n); had = os.path.exists(p)
        if had:
            shutil.copy2(p, p + ".testbak")
        saved.append((p, had))
    try:
        yield
    finally:
        for p, had in saved:
            if had:
                shutil.move(p + ".testbak", p)
            elif os.path.exists(p):
                os.remove(p)


@_ctx.contextmanager
def _env(**kw):
    saved = {k: os.environ.get(k) for k in kw}
    os.environ.update({k: str(v) for k, v in kw.items()})
    try:
        yield
    finally:
        for k, v in saved.items():
            os.environ.pop(k, None) if v is None else os.environ.update({k: v})


def _mid_gap_plane(lattice, frac=0.5, min_gap=0.3):
    """Плоскость в середине промежутка ≥ min_gap после доли frac кольца → ((точка, нормаль), s, индекс магнита)."""
    import exp_planes as ep
    mags = ep._mags(lattice); ring, lead, s_in, s_out, C = ep._arcs(mags)
    for j in range(int(frac * len(mags)), len(mags) - 1):
        if s_in[j + 1] - s_out[j] > min_gap:
            s = 0.5 * (s_out[j] + s_in[j + 1])
            return ep.plane_at_s(lattice, s, mags), s, j
    raise RuntimeError("нет промежутка")


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет lattice_configs.csv — пропуск явных плоскостей опыта")
class TestExplicitPlanes(unittest.TestCase):
    """Явные старт/финиш-плоскости опыта (experiments.csv), пучок в рамке старта, портал разомкнутой линии,
    резонаторы установки (rf_cavities.csv) — Python-эталон beam_injection / exp_planes / elegant_diag."""

    def test_local_canonical_roundtrip(self):
        import beam_injection as bi
        loc = (1e-3, 2e-4, -5e-4, -1e-4, 0.01, 3e-3)
        back = bi.canonical_to_local(bi.local_to_canonical(loc))
        for a, b in zip(loc, back):
            self.assertAlmostEqual(a, b, places=15)
        pl = bi.PlaneMagnet(np.array([1.0, 2.0, 0.0]), np.array([0.6, 0.8, 0.0]))
        pos, vel = bi.local_to_global(pl, (0, 0, 0, 0, 0, 0))
        self.assertTrue(np.allclose(pos, pl.center))
        self.assertAlmostEqual(float(np.linalg.norm(vel)), 2.967e8, delta=1e-3)     # δ = 0 ⇒ опорная скорость
        self.assertTrue(np.allclose(vel / np.linalg.norm(vel), pl.axis))
        pos, vel = bi.local_to_global(pl, (1e-3, 2e-3, 0, 0, 0, 0))
        self.assertAlmostEqual(float((pos - pl.center) @ pl.uhat), 1e-3, places=15)
        d = vel / np.linalg.norm(vel)
        self.assertAlmostEqual(float(d @ pl.uhat) / float(d @ pl.axis), 2e-3, places=12)   # xp = dx/ds

    def test_tables_migrated(self):
        import beam_injection as bi
        rows = bi._rows("experiments.csv")
        self.assertIn("start_x", rows[0]); self.assertNotIn("p1x", rows[0])
        for r in rows:
            bi.planes_of(r)                                       # у каждого опыта задан старт
        self.assertIsNone(bi.planes_of(bi.experiment_row(1))[1])          # СИЛА — кольцо
        self.assertIsNotNone(bi.planes_of(bi.experiment_row(3))[1])       # SP1 — разомкнутая линия
        self.assertEqual([p["local"][0] for p in bi.load_group(1)][:3], [0.0, -0.00025, 0.00025])
        self.assertTrue(os.path.exists(os.path.join(mt.TB, "rf_cavities.csv")))

    def test_locate_plane_and_path(self):
        import io, contextlib
        import beam_injection as bi
        eff, phys, coup, trans = mt.load_db()
        with contextlib.redirect_stdout(io.StringIO()):
            sp1 = mt.build_line(3, eff, phys, coup, trans)
        st, fin = bi.planes_of(bi.experiment_row(3))
        self.assertEqual(bi.locate_plane(sp1, *st)[0], -1)                 # до первого элемента
        self.assertEqual(bi.locate_plane(sp1, *fin)[0], len(sp1) - 1)      # после последнего
        self.assertFalse(bi.seam_is_drift(sp1))
        m = next(x for x in sp1 if x.L > 0.1)
        with self.assertRaises(ValueError):                                 # плоскость внутри элемента
            bi.locate_plane(sp1, m.center, m.axis)
        with self.assertRaises(ValueError):                                 # не кольцо — финиш обязателен
            bi.build_path(sp1, st, None)
        with self.assertRaises(ValueError):                                 # финиш раньше старта на линии
            bi.build_path(sp1, fin, st)
        path = bi.build_path(sp1, st, fin)
        self.assertFalse(path["closed"]); self.assertEqual(len(path["ordered"]), len(sp1))

    def test_portal_open_line(self):
        """Портал: второй пролёт разомкнутой линии = первый пролёт, применённый к состоянию финиша."""
        import beam_injection as bi
        import matrix_traj_export as mte
        d = mte.long_trajectories(3, 1, n_turns=2)
        self.assertEqual(d["n_turns"], 2); self.assertFalse(d["closed"]); self.assertEqual(d["surv_turns"][0], 2)
        plane, ordered, states, info = bi.inject(3, 1)
        s1 = bi.track_turn(plane, ordered, states[:1], info["finish"])[0][0]
        s2 = bi.track_turn(plane, ordered, [s1], info["finish"])[0][0]
        self.assertTrue(np.array_equal(np.asarray(d["finals"][0]), np.asarray(s2)))

    def test_exp_planes_authoring(self):
        import exp_planes as ep
        import beam_injection as bi
        st, fin = ep.default_planes(26)
        self.assertIsNone(fin)                                              # кольцо
        self.assertLess(float(np.linalg.norm(st[0])), 1e-6)                 # середина шва СИЛА ≈ (0, 0, 0)
        st3, fin3 = ep.default_planes(3)
        self.assertIsNotNone(fin3)                                          # линия: финиш на выходе последнего
        mags = ep._mags(26); _, _, s_in, s_out, _ = ep._arcs(mags)
        j = next(k for k in range(len(mags)) if mags[k].L > 0.2)
        with self.assertRaises(ValueError):
            ep.plane_at_s(26, 0.5 * (s_in[j] + s_out[j]), mags)            # внутри элемента
        pl = ep.plane_after(26, mags[j].dev, 1e-3, mags)
        self.assertEqual(bi.locate_plane(mags, *pl)[0], j)

    def test_ideal_target_energy(self):
        """Идеальный резонатор знает энергию «после себя»: частица с любой начальной δ после него имеет заданную
        δ (пусто — проектная, δ = 0); резонатор в середине — заданная δ минус потеря второй половины пути."""
        import matrix_traj_export as mte
        st = [(0.0, 0.0, 0.0, 0.0, 0.0, 2e-3), (1e-4, 0.0, 0.0, 0.0, 0.0, -3e-3)]
        tgt = dict(type="ideal", delta=1e-3)
        with _env(SS_SR="1", SS_DESIGN_MEV="3000"):
            d0 = mte.long_trajectories(2, 1, n_turns=2, rf="ideal", states_override=st)
            d1 = mte.long_trajectories(2, 1, n_turns=2, rf=tgt, states_override=st)
            pl, s, j = _mid_gap_plane(2)
            with _temp_cavities([(2, pl, None)]):
                dm = mte.long_trajectories(2, 1, n_turns=2, rf=tgt, states_override=st)
                dz = mte.long_trajectories(2, 1, n_turns=2, rf=tgt, states_override=[(0.0,) * 5 + (1e-3,)])
        self.assertEqual([f[5] for f in d0["finals"]], [0.0, 0.0])          # прилетели с ±δ — ушли с проектной
        self.assertEqual([f[5] for f in d1["finals"]], [1e-3, 1e-3])
        loss = 1e-3 - dz["finals"][0][5]                                    # потеря от резонатора до финиша
        self.assertGreater(loss, 0.0)
        for f in dm["finals"]:                       # δ на финише от начальной не зависит (только орбита → СИ)
            self.assertAlmostEqual(f[5], dz["finals"][0][5], delta=0.05 * loss)

    def test_cavity_mid_ring_ideal(self):
        """ideal-резонатор в середине кольца: на нём δ ← заданная (проектная), к финишу — потеря второй
        половины; резонатор в плоскости старта ≡ решётка без резонаторов (бит-в-бит)."""
        import matrix_traj_export as mte
        pl, s, j = _mid_gap_plane(2)
        with _env(SS_SR="1", SS_DESIGN_MEV="3000"):
            ref = mte.long_trajectories(2, 1, n_turns=2, rf="ideal")
            self.assertEqual(ref["finals"][0][5], 0.0)                    # ВЧ в конце: δ восстановлено
            with _temp_cavities([(2, pl, None)]):
                mid = mte.long_trajectories(2, 1, n_turns=2, rf="ideal")
            with _temp_cavities([(2, (np.zeros(3), np.array([1.0, 0.0, 0.0])), None)]):
                seam = mte.long_trajectories(2, 1, n_turns=2, rf="ideal")
        self.assertEqual(len(mid["cavities"]), 1)
        self.assertAlmostEqual(mid["cavities"][0][1], s, delta=0.01)
        d_mid = mid["finals"][0][5]
        self.assertLess(d_mid, 0.0)                                         # теряется после резонатора
        self.assertTrue(np.array_equal(np.asarray(seam["finals"]), np.asarray(ref["finals"])))

    def test_ring_serve_cavity(self):
        """Сервер кольца с резонатором установки в середине: C++ ≡ Python (оборот и ELEM), скачок δ 6D-орбиты
        стоит на резонаторе, отпечаток кэша откликов меняется только при наличии резонаторов."""
        import ring_analysis as ra, ring_cpp as rc
        from control.response import ring_fingerprint
        if not os.path.exists(os.path.join(ROOT, "build", exe_name("MatrixTracker"))):
            self.skipTest("C++ ядро не собрано")
        rf = dict(volt_mv=2.5, harmonic=75, phase_deg=145.0)
        kw = dict(start_before_first_m=1.4335, sr=True, rf=rf, design_mev=3000.0)
        r0 = rc.CppRing(2, nsl=10, order=4, **kw)
        fp0 = ring_fingerprint(r0); r0.close()
        pl, s, j = _mid_gap_plane(2)
        with _temp_cavities([(2, pl, None)]):
            cr = rc.CppRing(2, nsl=10, order=4, **kw)
            with _env(SS_SECTOR_NSL="10", SS_SECTOR_ORDER="4"):
                pr = ra.Ring(2, **kw)
            try:
                st = [[1e-4, 0, 5e-5, 0, 0, 0], [0, 0, 0, 0, 1e-3, 1e-3]]
                self.assertLess(float(np.max(np.abs(np.asarray(cr.track(st, 2)) - pr.track(st, 2)))), 1e-9)
                e1 = np.asarray(cr.track_elements(st[:1]))[0]; e2 = pr.track_elements(st[:1])[0]
                self.assertLess(float(np.nanmax(np.abs(e1 - e2))), 1e-9)
                self.assertNotEqual(ring_fingerprint(cr), fp0)
                co = ra.closed_orbit(cr, dims=6)
                o = np.asarray(cr.track_elements([co]))[0]
                k = int(np.argmax(np.diff(o[:, 5])))
                self.assertEqual(k, j)                                       # скачок δ — между магнитами j и j+1
            finally:
                cr.close()

    def test_elegant_splice_rf(self):
        import elegant_diag as ed
        par = {"D1": {"type": "EDRIFT", "L": 2.0}, "Q": {"type": "KQUAD", "L": 0.5}}
        names, defs = ed._splice_rf(["D1", "Q", "D1"], par, dict(volt_mv=1.0, phase_deg=180.0, at_s=[0.5, 2.0]), 1e8)
        self.assertEqual(names, ["RFD1", "RFC0", "RFD2", "RFC1", "Q", "D1"])
        self.assertIn("RFD1: EDRIFT, L=0.5", defs); self.assertIn("RFD2: EDRIFT, L=1.5", defs)
        with self.assertRaises(ValueError):
            ed._splice_rf(["D1", "Q", "D1"], par, dict(volt_mv=1.0, phase_deg=180.0, at_s=[2.2]), 1e8)


def _kick_spec(center, normal, **kw):
    spec = dict(kicker_id="k", center=np.asarray(center, float), normal=np.asarray(normal, float), shape="half_sine",
                duration=2e-9, rise=0.0, theta_x=0.0, theta_y=0.0, delay=0.0, period=None)
    spec.update(kw)
    return spec


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет lattice_configs.csv — пропуск импульсных кикеров")
class TestPulsedKickers(unittest.TestCase):
    """Импульсные кикеры (pulsed_kickers.csv + kicker_timing.csv) — Python-эталон: форма импульса, загрузка и
    проверки ввода, место на пути (промежуток / старт / финиш), удар по времени прихода частицы, авторинг
    exp_planes, вставка BUMPER для elegant. C++ ≡ Python и аналитика по Твиссу — test_matrix_core_ring."""

    def test_pulse_shape_and_period(self):
        import beam_injection as bi
        D = 2e-9
        self.assertEqual(bi.pulse_shape("half_sine", D, 0.0, -1e-12), 0.0)
        self.assertEqual(bi.pulse_shape("half_sine", D, 0.0, 1.001 * D), 0.0)
        self.assertAlmostEqual(bi.pulse_shape("half_sine", D, 0.0, D / 2), 1.0, places=15)
        self.assertAlmostEqual(bi.pulse_shape("half_sine", D, 0.0, D / 6), 0.5, places=12)
        self.assertAlmostEqual(bi.pulse_shape("trapezoid", 4e-9, 1e-9, 0.5e-9), 0.5, places=12)
        self.assertEqual(bi.pulse_shape("trapezoid", 4e-9, 1e-9, 2e-9), 1.0)
        self.assertAlmostEqual(bi.pulse_shape("trapezoid", 4e-9, 1e-9, 3.75e-9), 0.25, places=12)
        self.assertEqual(bi.pulse_shape("trapezoid", 4e-9, 0.0, 1e-9), 1.0)          # фронт 0 — прямоугольник
        k = bi.KickerNode(np.zeros(3), np.array([1.0, 0.0, 0.0]),
                          _kick_spec(np.zeros(3), (1, 0, 0), theta_x=1e-3, theta_y=-2e-3, delay=1e-6, period=1e-6))
        T = lambda sec: sec * bi.C                                                     # время, с → c·t, м
        self.assertEqual(k.amplitude(T(0.5e-6)), 0.0)                                  # до задержки — 0
        self.assertAlmostEqual(k.amplitude(T(1e-6 + D / 2)), 1.0, places=9)
        self.assertAlmostEqual(k.amplitude(T(5e-6 + D / 2)), 1.0, places=6)            # период повторяет импульс
        self.assertEqual(k.amplitude(T(5.5e-6)), 0.0)                                  # между импульсами
        st = k.kick((1e-3, 2e-4, 0.0, 0.0, 0.3, 1e-3), T(1e-6 + D / 6))
        self.assertAlmostEqual(st[1], 2e-4 + 0.5e-3, places=12); self.assertAlmostEqual(st[3], -1e-3, places=12)
        self.assertEqual((st[0], st[2], st[4], st[5]), (1e-3, 0.0, 0.3, 1e-3))         # x, y, t, δ — не трогает

    def test_load_and_validation(self):
        import beam_injection as bi
        import exp_planes as ep
        pl = _mid_gap_plane(3, 0.5, 0.1)[0]
        with _temp_kick_tables():
            self.assertEqual(bi.load_kickers(3, 3), [])                                # нет таблиц — нет кикеров
            kid = ep.write_kicker(3, pl, 2e-9, note="тест")
            self.assertEqual(bi.load_kickers(3, 3), [])                                # без импульса не стреляет
            ep.write_timing(3, kid, 1e-4, 0.0, 1e-8)
            kk = bi.load_kickers(3, 3)
            self.assertEqual((len(kk), kk[0]["shape"], kk[0]["theta_x"], kk[0]["period"]), (1, "half_sine", 1e-4, None))
            ep.write_timing(3, kid, 2e-4, 0.0, 2e-8, add=True)
            self.assertEqual(len(bi.load_kickers(3, 3)), 2)                            # два импульса одного кикера
            ep.write_timing(3, kid, 1e-4, 0.0, 0.0, period=1e-9)
            with self.assertRaises(ValueError):
                bi.load_kickers(3, 3)                                                  # период короче импульса
            with self.assertRaises(ValueError):
                ep.write_kicker(3, pl, 2e-9, shape="gauss")
            with self.assertRaises(ValueError):
                ep.write_kicker(3, pl, 4e-9, shape="trapezoid", rise=3e-9)             # 2·rise > duration
            with self.assertRaises(ValueError):
                ep.write_timing(3, 999, 1e-4)                                          # кикера нет у решётки

    def test_place_on_path(self):
        import beam_injection as bi
        import exp_planes as ep
        st, fin = bi.planes_of(bi.experiment_row(3))
        mid = _mid_gap_plane(3, 0.5, 0.1)[0]
        path = bi.build_path(ep._mags(3), st, fin, kickers=[_kick_spec(*fin, kicker_id="f"),
                                                             _kick_spec(*st, kicker_id="s"), _kick_spec(*mid)])
        self.assertEqual([k.kicker_id for k in path["kick_end"]], ["f"])              # финиш — конец пролёта
        self.assertEqual([k.kicker_id for k in path["kick_begin"]], ["s"])            # старт линии — начало
        self.assertEqual(len(path["kickers"]), 1)
        self.assertEqual(path["kick_end"][0].s_k, path["line_len"]); self.assertEqual(path["kick_begin"][0].s_k, 0.0)
        self.assertTrue(0.0 < path["kickers"][0].s_k < path["line_len"])
        self.assertIn(path["kickers"][0], path["ordered"])
        st26, _ = bi.planes_of(bi.experiment_row(26))
        p26 = bi.build_path(ep._mags(26), st26, None, kickers=[_kick_spec(*st26)])
        self.assertEqual((len(p26["kick_end"]), p26["kick_begin"]), (1, []))           # кольцо: старт = конец пролёта

    def test_kick_by_arrival_time(self):
        """Δpx на узле = θ·f(τ), τ = T/c − delay, T = ct + Δt_raw/β0 — у каждой частицы по своему времени прихода."""
        import io
        import beam_injection as bi
        import exp_planes as ep
        import matrix_traj_export as mte
        D, TH = 2e-9, 1e-4
        states = [(0, 0, 0, 0, 0.0, 0), (0, 0, 0, 0, 0.15, 0), (0, 0, 0, 0, -0.25, 0)]
        with _temp_kick_tables():
            kid = ep.write_kicker(3, _mid_gap_plane(3, 0.5, 0.1)[0], D, note="тест")
            delay = ep.reference_time(3, kid, 0) - D / 2
            ep.write_timing(3, kid, TH, 0.0, delay)
            with _ctx.redirect_stdout(io.StringIO()):
                d = mte.local_trajectories(3, 1, n_turns=1, exp_id=3, states_override=states)
        ki = d["elem_names"].index(f"PULSE_KICKER_{kid}")
        beta0 = 6000.0 / math.hypot(6000.0, mte.MC2_MEV)
        fs = []
        for st0, L in zip(states, d["locals"]):
            ent, ext = L[L[:, 7] == ki]
            T = st0[4] + (ent[5] - st0[4]) / beta0
            f = bi.pulse_shape("half_sine", D, 0.0, T / bi.C - delay)
            self.assertAlmostEqual(ext[2] - ent[2], TH * f, delta=1e-15)               # px: удар θ·f(τ)
            self.assertEqual((ext[1], ext[3], ext[4], ext[5]), (ent[1], ent[3], ent[4], ent[5]))
            fs.append(f)
        self.assertGreater(fs[0], 0.999999)                                            # опорная — на пике
        self.assertLess(fs[1], 0.75); self.assertLess(fs[2], 0.75)                     # раньше/позже — слабее

    def test_exp_planes_kicker_authoring(self):
        import io
        import beam_injection as bi
        import exp_planes as ep
        with _temp_kick_tables():
            kid = ep.write_kicker(3, _mid_gap_plane(3, 0.5, 0.1)[0], 3e-9, "trapezoid", 1e-9, note="тест")
            self.assertEqual(ep.kicker_row(3, kid)["shape"], "trapezoid")
            t0, t1 = ep.reference_time(3, kid, 0), ep.reference_time(3, kid, 1)
            beta0 = 6000.0 / math.hypot(6000.0, ep.MC2_MEV)
            L = bi.inject(3, 1, exp_id=3)[3]["line_len"]
            self.assertAlmostEqual((t1 - t0) * bi.C, L / beta0, places=9)              # без ВЧ: пролёт = L/β0
            ep.write_timing(3, kid, 1e-4, 0.0, t0)
            out = io.StringIO()
            with _ctx.redirect_stdout(out):
                ep.show(3)
            self.assertIn("кикер : " + str(kid), out.getvalue())
            ep.remove_timing(3, kid)
            self.assertEqual(bi.load_kickers(3, 3), [])
            with self.assertRaises(ValueError):
                ep.remove_timing(3, kid)
            ep.remove_kicker(3, kid)
            with self.assertRaises(ValueError):
                ep.kicker_row(3, kid)

    def test_elegant_splice_kicker(self):
        import elegant_diag as ed
        par = {"D1": {"type": "EDRIFT", "L": 2.0}, "Q": {"type": "KQUAD", "L": 0.5}}
        kk = [dict(at_s=0.5, theta_x=1e-3, theta_y=0.0, shape="half_sine", duration=2e-9, time_offset=1e-9),
              dict(at_s=3.0, theta_x=0.0, theta_y=2e-3, shape="trapezoid", duration=4e-9, rise=1e-9, period=1e-6)]
        try:
            names, defs = ed._splice_rf(["D1", "Q", "D1"], par, dict(volt_mv=1.0, phase_deg=180.0, at_s=[0.5]), 1e8, kk)
            self.assertEqual(names, ["RFD1", "RFC0", "PK0", "RFD2", "Q", "RFD3", "PK1", "RFD4"])
            self.assertIn("RFD2: EDRIFT, L=1.5", defs); self.assertIn("RFD3: EDRIFT, L=0.5", defs)
            pk = {d.split(":")[0]: d for d in defs if ": BUMPER" in d}
            self.assertIn("ANGLE=0.001,", pk["PK0"]); self.assertIn("TILT=0,", pk["PK0"])
            self.assertIn("TIME_OFFSET=1.0000000000000001e-09", pk["PK0"]); self.assertIn("PERIODIC=0", pk["PK0"])
            self.assertIn(f"TILT={math.pi / 2:.17g}", pk["PK1"]); self.assertIn("PERIODIC=1", pk["PK1"])
            with open(os.path.join(ed.DIAG, "PK1_wf.sdds"), encoding="ascii") as f:
                rows = [ln.split() for ln in f.read().splitlines()[6:]]
            self.assertEqual(len(rows), 4002)                                          # импульс + нули до периода
            self.assertEqual((float(rows[-1][0]), float(rows[-1][1])), (1e-6, 0.0))
        finally:
            for n in ("PK0_wf.sdds", "PK1_wf.sdds"):
                p = os.path.join(ed.DIAG, n)
                if os.path.exists(p):
                    os.remove(p)


def _engine_ext_available():
    try:
        import synchrotronsim
        return synchrotronsim.ENGINE_AVAILABLE
    except Exception:
        return False


@unittest.skipUnless(_engine_ext_available() and os.path.exists(_EXE)
                     and os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет собранного расширения synchrotronsim._engine / MatrixTracker / БД")
class TestEngineExtension(unittest.TestCase):
    """Шаг 0 плана библиотеки (docs/LIBRARY_ARCHITECTURE.md): C++-ядро как модуль расширения CPython против
    сервера MatrixTracker --ring-serve — те же числа бит-в-бит (включая квантовое излучение ISR) при той же
    последовательности запросов; разные кольца в разных потоках Python считаются параллельно и одинаково."""

    LAT, MEV = 26, 6000.0
    RF = {"volt_mv": 8.0, "harmonic": 1296.0, "phase_deg": 165.0}   # ВЧ СИЛА-26 (facility_report.info_of)

    @staticmethod
    def _bits_equal(a, b):
        a = np.ascontiguousarray(a, float); b = np.ascontiguousarray(b, float)
        return a.shape == b.shape and np.array_equal(a.view(np.uint64), b.view(np.uint64))

    def _pair(self, source="db", **kw):
        """Сервер (процесс, читает CSV сам) и расширение (по умолчанию — из массивов модели Machine)."""
        import ring_cpp as rc
        from synchrotronsim.engine import ExtRing
        base = dict(lattice=self.LAT, design_mev=self.MEV, nsl=5, seed=4242)
        base.update(kw)
        s, e = rc.CppRing(backend="pipe", **base), ExtRing(source=source, **base)
        self.addCleanup(s.close)
        return s, e

    def _states(self, n):
        g = np.random.default_rng(11)
        st = np.zeros((n, 6))
        st[:, 0] = g.normal(0, 1e-4, n); st[:, 2] = g.normal(0, 3e-5, n); st[:, 5] = g.normal(0, 1e-3, n)
        return st

    def test_geometry_and_tracking_bitwise_sr_isr_rf(self):
        """СИ + ISR + ВЧ, полюса ИД 1 срез: описание кольца и все виды трекинга — бит-в-бит."""
        from control.ring_model import ID_POLE_DEVS
        s, e = self._pair(sr=True, isr=True, rf=dict(self.RF), nsl_dev={d: 1 for d in ID_POLE_DEVS})
        self.assertEqual((s.n_mag, s.n_pieces), (e.n_mag, e.n_pieces))
        self.assertTrue(self._bits_equal([s.circumference], [e.circumference]))
        self.assertTrue(self._bits_equal(s.s_in, e.s_in) and self._bits_equal(s.s_out, e.s_out))
        self.assertEqual((s.kinds, s.names), (e.kinds, e.names))
        st = self._states(12)
        self.assertTrue(self._bits_equal(s.track(st, 2), e.track(st, 2)))
        self.assertTrue(self._bits_equal(s.track_tbt(st, 6), e.track_tbt(st, 6)))
        self.assertTrue(self._bits_equal(s.track_tbt(st * 30, 4, limit=1e-3), e.track_tbt(st * 30, 4, limit=1e-3)))
        self.assertTrue(self._bits_equal(s.track_elements(st[:4]), e.track_elements(st[:4])))
        self.assertTrue(self._bits_equal(s.track_pieces(st[:2]), e.track_pieces(st[:2])))
        self.assertTrue(self._bits_equal(np.array(s.piece_meta(), float), np.array(e.piece_meta(), float)))

    def test_live_perturbations_and_rf_bitwise(self):
        """Возмущения (RESET + набор, кики без RESET, BSCALE, аддитивный DKV) и частота ВЧ на лету — бит-в-бит."""
        s, e = self._pair(sr=True, rf=dict(self.RF))
        quads = [j for j, k in enumerate(s.kinds) if k == "quad"][:3]
        bends = [j for j, k in enumerate(s.kinds) if k in ("dipole", "dq")][:1]
        pert = dict(kicks=[(quads[0], 2e-6)], vkicks=[(quads[1], -1e-6)], dks=[(quads[2], 1e-3)],
                    dk2s=[(quads[0], 0.5)], dsks=[(quads[1], 1e-4)])
        for r in (s, e):
            r.apply_perturb(**pert)
            r.set_kicks(kicks=[(quads[2], 3e-6)]); r.set_bend_scale([(bends[0], 0.97)])
            r.add_perturb(dkvs=[(quads[0], 2e-4)])
            r.set_rf(freq_hz=r.rf_frequency() + 50.0)
        st = self._states(6)
        self.assertTrue(self._bits_equal(s.track_tbt(st, 4), e.track_tbt(st, 4)))
        self.assertTrue(self._bits_equal(s.track_elements(st[:3]), e.track_elements(st[:3])))
        self.assertTrue(self._bits_equal(s.track_pieces(st[:2]), e.track_pieces(st[:2])))
        A = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
        c, sn = math.cos(0.01), math.sin(0.01)
        B = np.array([[0.5, 0.01, 0], [c, sn, 0], [-sn, c, 0], [0, 0, 1]], float)
        self.assertTrue(self._bits_equal(s.junction(st, A, B), e.junction(st, A, B)))

    def test_csv_source_bitwise(self):
        """Расширение, читающее таблицы само (source=csv), — тоже бит-в-бит с сервером (и с источником db)."""
        s, e = self._pair(source="csv", sr=True)
        st = self._states(6)
        self.assertTrue(self._bits_equal(s.track_tbt(st, 3), e.track_tbt(st, 3)))
        self.assertTrue(self._bits_equal(np.array(s.piece_meta(), float), np.array(e.piece_meta(), float)))

    def test_snapshot_restore_clone_reset(self):
        """Шаг 2: снимок/откат возвращают кольцо бит-в-бит; клон независим; RESET без пересборки сохраняет ВЧ."""
        from synchrotronsim.engine import ExtRing
        e = ExtRing(lattice=self.LAT, design_mev=self.MEV, nsl=5, sr=True, rf=dict(self.RF))
        st = self._states(4)
        ref = e.track_tbt(st, 3)
        q = [j for j, k in enumerate(e.kinds) if k == "quad"]
        snap = e.snapshot()
        e.apply_perturb(dks=[(q[0], 1e-3)]); e.set_kicks(kicks=[(q[1], 5e-6)])
        self.assertFalse(self._bits_equal(e.track_tbt(st, 3), ref))
        e.restore(snap)
        self.assertTrue(self._bits_equal(e.track_tbt(st, 3), ref))
        c = e.clone(); c.set_kicks(kicks=[(q[1], 5e-6)])
        self.assertTrue(self._bits_equal(e.track_tbt(st, 3), ref))
        self.assertFalse(self._bits_equal(c.track_tbt(st, 3), ref))
        # RESET (откат к свежему) сохраняет ВЧ на лету — как команда RESET сервера
        s, _ = self._pair(sr=True, rf=dict(self.RF))
        for r in (s, e):
            r.set_rf(freq_hz=r.rf_frequency() + 40.0)
            r.apply_perturb(kicks=[(q[2], 1e-6)])
        self.assertTrue(self._bits_equal(s.track_tbt(st, 3), e.track_tbt(st, 3)))

    def test_cppring_backends_identical(self):
        """CppRing на бэкенде ext (модуль, по умолчанию) и pipe (сервер): одинаковые числа и описание магнитов,
        копии with_*/perturbed, apply_perturb; timeout ⇒ pipe (сторож процесса)."""
        import ring_cpp as rc
        kw = dict(lattice=self.LAT, design_mev=self.MEV, nsl=5, sr=True, rf=dict(self.RF))
        p, x = rc.CppRing(backend="pipe", **kw), rc.CppRing(backend="ext", **kw)
        self.addCleanup(p.close); self.addCleanup(x.close)
        self.assertEqual((p.backend, x.backend), ("pipe", "ext"))
        t = rc.CppRing(lattice=2, design_mev=3000.0, timeout=30)
        self.addCleanup(t.close)
        self.assertEqual(t.backend, "pipe")
        st = self._states(4)
        q = [j for j, k in enumerate(p.kinds) if k == "quad"]
        for r in (p, x):
            r.apply_perturb(dks=[(q[0], 1e-3)], kicks=[(q[1], 2e-6)])
        self.assertTrue(self._bits_equal(p.track_elements(st[:2]), x.track_elements(st[:2])))
        p2, x2 = p.with_kick(q[2], 3e-6), x.with_kick(q[2], 3e-6)
        self.addCleanup(p2.close)
        self.assertEqual(x2.backend, "ext")
        self.assertTrue(self._bits_equal(p2.track_tbt(st, 3), x2.track_tbt(st, 3)))
        self.assertTrue(self._bits_equal(p.track_tbt(st, 3), x.track_tbt(st, 3)))       # родители не задеты
        y2 = x.perturbed(kicks=[(q[2], 3e-6)])
        self.assertTrue(self._bits_equal(y2.track_tbt(st, 3), x2.track_tbt(st, 3)))
        self.assertEqual(len(x.mags), len(p.mags))                                       # Python-описание
        self.assertEqual([m.k1 for m in x.mags[:50]], [m.k1 for m in p.mags[:50]])

    def _kickers(self, ring, theta=2e-5):
        """Два импульсных кикера на кольце: «постоянный» (трапеция без фронта на 1 с — бьёт на каждом обороте)
        в середине кольца и короткий полусинус у четверти, бьющий только на обороте 2 (по абсолютному времени)."""
        import exp_planes as ep
        C = ring.circumference
        mags = ep._mags(self.LAT)

        def gap(frac):                                    # середина первого промежутка > 0,3 м после доли frac кольца
            j = next(k for k in range(len(ring.s_out) - 1)
                     if ring.s_out[k] >= frac * C and ring.s_in[k + 1] - ring.s_out[k] > 0.3)
            return 0.5 * (ring.s_out[j] + ring.s_in[j + 1])
        sq = gap(0.25)
        quarter = ep.plane_at_s(self.LAT, sq, mags); half = ep.plane_at_s(self.LAT, gap(0.5), mags)
        T2 = (2.0 * ring.rf_circumference() + sq) / 299792458.0                 # ≈ приход на обороте 2, с
        return [dict(kicker_id="K1", center=half[0], normal=half[1], shape="trapezoid", duration=1.0, rise=0.0,
                     theta_x=theta, theta_y=-0.5 * theta, delay=0.0, period=None),
                dict(kicker_id="K2", center=quarter[0], normal=quarter[1], shape="half_sine", duration=4e-9,
                     rise=0.0, theta_x=3 * theta, theta_y=0.0, delay=T2 - 2e-9, period=None)]

    def test_kickers_ext_pipe_bitwise(self):
        """Импульсные кикеры в сервере кольца (2026-11-27, инструмент 1 обзора): ext ≡ pipe бит-в-бит в трекинге,
        пооборотном трекинге с turn0 и выходах элементов; переживают RESET; короткий импульс бьёт только на своём
        обороте (turn0 сдвигает часы); удар виден."""
        s0, e0 = self._pair(sr=True, rf=dict(self.RF))
        K = self._kickers(e0)
        s, e = self._pair(sr=True, rf=dict(self.RF), kickers=K)
        self.assertEqual(e._r.n_kickers, 2)
        st = self._states(6)
        for kw in (dict(), dict(turn0=7)):
            self.assertTrue(self._bits_equal(s.track(st, 3, **kw), e.track(st, 3, **kw)))
        self.assertTrue(self._bits_equal(s.track_tbt(st, 4, turn0=1), e.track_tbt(st, 4, turn0=1)))
        self.assertTrue(self._bits_equal(s.track_elements(st[:3], turn0=2), e.track_elements(st[:3], turn0=2)))
        ref = e.track_tbt(st, 4)
        self.assertGreater(float(np.max(np.abs(ref[:, 1:, 1] - e0.track_tbt(st, 4)[:, 1:, 1]))), 1e-6)   # удар есть
        # K2 бьёт только на обороте 2: против кольца с K2 нулевого удара (та же остановка на его плоскости — она
        # сама сдвигает x на ~1e-11 м за 2 оборота округлением в глобальных координатах, как у резонатора)
        # обороты 0–1 бит-в-бит, после оборота 2 — другой
        from synchrotronsim.engine import ExtRing
        k1 = ExtRing(lattice=self.LAT, design_mev=self.MEV, nsl=5, sr=True, rf=dict(self.RF),
                     kickers=[K[0], dict(K[1], theta_x=0.0)])
        r1 = k1.track_tbt(st, 4)
        self.assertTrue(self._bits_equal(r1[:, :3], ref[:, :3]))
        self.assertGreater(float(np.max(np.abs(r1[:, 3, 1] - ref[:, 3, 1]))), 1e-6)
        # turn0 = 2: короткий импульс приходит на ПЕРВОМ обороте запроса
        a = e.track_tbt(st, 1, turn0=2); b = k1.track_tbt(st, 1, turn0=2)
        self.assertGreater(float(np.max(np.abs(a[:, 1, 1] - b[:, 1, 1]))), 1e-6)
        # переживают RESET и откат к свежему кольцу
        q = [j for j, k in enumerate(e.kinds) if k == "quad"]
        for r in (s, e):
            r.apply_perturb(kicks=[(q[0], 1e-6)]); r.apply_perturb()
        self.assertTrue(self._bits_equal(e.track_tbt(st, 4), ref))
        self.assertTrue(self._bits_equal(s.track_tbt(st, 4), ref))
        # снять кикеры — прежнее кольцо бит-в-бит
        e.set_kickers([])
        self.assertTrue(self._bits_equal(e.track_tbt(st, 4), e0.track_tbt(st, 4)))

    def test_waveform_exciters_ext_pipe_bitwise(self):
        """Временные возбудители (инструмент 5): кикер формы wave (тон в окне) и периодический полусинус с шумом
        амплитуды/момента, модуляция фазы и амплитуды ВЧ — ext ≡ pipe бит-в-бит; модуляция переживает RESET,
        продолжение с turn0 ≡ один запрос, снятие — прежнее кольцо бит-в-бит; эффект виден."""
        from synchrotronsim import waveforms as wf
        s0, e0 = self._pair(sr=True, rf=dict(self.RF))
        K = self._kickers(e0)
        trev = e0.circumference / 299792458.0
        K[0] = dict(K[0], shape="wave", duration=6 * trev,
                    wave=wf.tone(1.0, 0.25 / trev).windowed(0.0, 2 * trev, 2 * trev, 2 * trev, "cosine"))
        K[1] = dict(K[1], period=trev, amp_jitter=0.2, time_jitter=3e-10, jitter_seed=17)
        ph = wf.tone(0.5, 985.0) + wf.chirp(0.2, 1e4, 3e4, 4 * trev)
        am = wf.white_noise(1e-3, trev / 2, 12 * trev, seed=2)
        s, e = self._pair(sr=True, rf=dict(self.RF), kickers=K, rf_mod=(ph, am))
        self.assertTrue(e._r.rf_mod_on)
        st = self._states(5)
        for kw in (dict(), dict(turn0=3)):
            self.assertTrue(self._bits_equal(s.track_tbt(st, 4, **kw), e.track_tbt(st, 4, **kw)))
        self.assertTrue(self._bits_equal(s.track_elements(st[:2], turn0=1), e.track_elements(st[:2], turn0=1)))
        ref = e.track_tbt(st, 6)
        self.assertGreater(float(np.max(np.abs(ref[:, 1:, 5] - e0.track_tbt(st, 6)[:, 1:, 5]))), 1e-8)
        # продолжение с turn0: T = 2·L + t восстанавливается по часам ВЧ (β по δ в конце оборота), а внутри запроса
        # часы кикеров копят β(δ) по отрезкам; с СИ δ меняется вдоль оборота ⇒ ~1e-9 м (3 ас) за оборот. На фронте
        # 4-нс импульса, бьющего каждый оборот, это 1e-11 м по x; модуляция ВЧ и прежние кикеры — точно (0)
        a = e.track_tbt(st, 2); b = e.track_tbt(a[:, -1], 4, turn0=2)
        self.assertLess(float(np.max(np.abs(b[:, -1] - ref[:, -1]))), 1e-10)
        q = [j for j, k in enumerate(e.kinds) if k == "quad"]
        for r in (s, e):
            r.apply_perturb(kicks=[(q[0], 1e-6)]); r.apply_perturb()                 # RESET
        self.assertTrue(self._bits_equal(e.track_tbt(st, 6), ref))
        self.assertTrue(self._bits_equal(s.track_tbt(st, 6), ref))
        e.set_rf_mod(); e.set_kickers([])                                            # снять — прежнее кольцо
        self.assertFalse(e._r.rf_mod_on)
        self.assertTrue(self._bits_equal(e.track_tbt(st, 4), e0.track_tbt(st, 4)))

    def test_apertures_and_losses(self):
        """Камеры и учёт потерь (инструмент 2 обзора, 2026-11-27): правила выбора apertures.csv одинаковы у C++
        (сервер/ExtRing source=csv) и Python (synchrotronsim.apertures); частица, задевающая камеру элемента j,
        теряется ровно в j (вход), track_elements после j — NaN (датчик без сигнала), track_loss даёт оборот/место;
        ext ≡ pipe бит-в-бит; камеры переживают RESET; без таблицы — бит-в-бит как раньше; порог limit — место 4."""
        import shutil
        import ring_cpp as rc
        from synchrotronsim.engine import ExtRing
        from synchrotronsim import apertures as apm
        path = os.path.join(mt.TB, "apertures.csv")
        had = os.path.exists(path)
        if had:
            shutil.copy2(path, path + ".testbak")
        self.addCleanup(lambda: shutil.move(path + ".testbak", path) if had else (os.path.exists(path) and os.remove(path)))
        if had:
            os.remove(path)
        kw = dict(design_mev=self.MEV, nsl=5, sr=True, rf=dict(self.RF))
        plain = ExtRing(lattice=self.LAT, **kw)
        st = self._states(6)
        ref = plain.track_tbt(st, 3)
        self.assertFalse(np.any(plain.apertures()[:, 0]))                 # нет таблицы — нет камер
        # частица с x0 = 1 мм: камера элемента j чуть уже её |x| на входе j
        p0 = np.array([[1e-3, 0, 2e-4, 0, 0, 0]])
        rows = plain.track_elements(p0)[0]
        quads = [j for j, k in enumerate(plain.kinds) if k == "quad"]
        j = max(quads[len(quads) // 3:], key=lambda q: abs(rows[q - 1][0]))   # квадруполь, где |x| частицы велик
        xin = float(rows[j - 1][0])                                       # выход j−1 ≈ вход j (дрейф мал)
        jn = next(k for k, kd in enumerate(plain.kinds) if kd != "quad")
        inst = str(plain.machine.elements.instance_id[j])
        with open(path, "w", encoding="utf-8", newline="") as f:
            f.write("lattice_id;match;shape;ax_mm;ay_mm;dx_mm;dy_mm;note\n")
            f.write(f"{self.LAT};*;ellipse;40;30;;;тест\n")
            f.write(f"{self.LAT};kind:quad;rect;35;25;0.1;;тест\n")
            f.write(f"{self.LAT};inst:{inst};ellipse;{abs(xin) * 1e3 * 0.5!r};20;;;тест: уже частицы\n")
        e = ExtRing(lattice=self.LAT, **kw)                               # Python-правила
        c = ExtRing(lattice=self.LAT, source="csv", **kw)                 # C++-правила
        a_py, a_cpp = e.apertures(), c.apertures()
        self.assertTrue(np.array_equal(a_py, a_cpp))
        # камеры — часть машины: переживают документ (отпечаток с камерами другой, без камер — прежний)
        from synchrotronsim.documents import machine_document, machine_from_document
        env, arr = machine_document(e.machine)
        m2 = machine_from_document(env, arr)
        self.assertEqual(m2.fingerprint, e.machine.fingerprint)
        self.assertTrue(np.array_equal(apm.for_machine(m2), a_py))
        self.assertNotEqual(e.machine.fingerprint, plain.machine.fingerprint)
        self.assertEqual(plain.machine.apertures, ())
        self.assertEqual(int(a_py[j, 0]), 1)                               # inst: — сильнее всего
        self.assertEqual(list(a_py[quads[0]]), [2, 0.035, 0.025, 1e-4, 0.0])  # kind:quad
        self.assertEqual(list(a_py[jn]), [1, 0.04, 0.03, 0.0, 0.0])           # *
        L = e.track_loss(p0, 3)
        self.assertFalse(L["alive"][0])
        self.assertEqual((int(L["turn"][0]), int(L["elem"][0]), int(L["where"][0])), (0, j, 1))
        self.assertAlmostEqual(float(L["s"][0]), float(e.s_in[j]))
        tr = e.track_elements(p0)[0]
        self.assertTrue(np.all(np.isfinite(tr[:j])) and np.all(np.isnan(tr[j:])))
        self.assertTrue(np.all(np.isnan(e.track(p0, 1))))
        # ext ≡ pipe бит-в-бит (pipe читает таблицу сам)
        s = rc.CppRing(backend="pipe", lattice=self.LAT, **kw)
        self.addCleanup(s.close)
        big = np.vstack([st, p0, st * 40])
        for a, b in ((s.track_loss(big, 4), e.track_loss(big, 4)),):
            for k in ("final", "turn", "elem", "where", "x", "y"):
                self.assertTrue(self._bits_equal(np.asarray(a[k], float), np.asarray(b[k], float)), k)
        self.assertTrue(self._bits_equal(s.track_tbt(st, 3), e.track_tbt(st, 3)))
        # переживают RESET
        q = [jj for jj, k in enumerate(e.kinds) if k == "quad"]
        for r in (s, e):
            r.apply_perturb(kicks=[(q[0], 1e-6)]); r.apply_perturb()
        self.assertEqual(int(e.track_loss(p0, 2)["elem"][0]), j)
        self.assertEqual(int(s.track_loss(p0, 2)["elem"][0]), j)
        # явное «без камер» — как раньше, бит-в-бит
        n = ExtRing(lattice=self.LAT, apertures=None, **kw)
        self.assertTrue(self._bits_equal(n.track_tbt(st, 3), ref))
        sn = rc.CppRing(backend="pipe", lattice=self.LAT, apertures=None, **kw)
        self.addCleanup(sn.close)
        self.assertTrue(self._bits_equal(sn.track_tbt(st, 3), ref))
        # порог у плоскости
        lim = n.track_loss(p0 * 3, 3, limit=1e-3)
        self.assertEqual((int(lim["where"][0]), int(lim["elem"][0]), int(lim["turn"][0])), (4, n.n_mag, 0))

    def test_matched_beam(self):
        """Согласованный пучок по собственным модам матрицы оборота: эмиттансы мод выборки ≈ заданным, матрица
        вторых моментов инвариантна за оборот (σ' = M·σ·Mᵀ) в пределах статистики; Твисс-пучок — заданные σ."""
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import beam
        r = rc.CppRing(lattice=self.LAT, design_mev=self.MEV, nsl=5, rf=dict(self.RF))
        self.addCleanup(r.close)
        co = ra.closed_orbit(r, dims=6)
        _, M = ra.one_turn_matrix(r, orbit=co)
        eps = (4e-11, 4e-12, 1.1e-3 * 2.7e-3)
        b = beam.matched_gaussian(M, 40000, eps, orbit=co, seed=3)
        S = np.cov((b - co).T)
        S1 = M @ S @ M.T
        rel = np.abs(np.diag(S1) - np.diag(S)) / np.diag(S)
        self.assertLess(float(np.max(rel)), 0.03)
        Jm = beam.symplectic_form(M)
        for (lam, v), e_ in zip(beam.eigenmodes(M), eps):           # эмиттанс моды: ⟨J_k⟩ = ⟨|v̄ᵀ J z|²⟩ = ε
            a = (b - co) @ (Jm.T @ np.conj(v))
            self.assertAlmostEqual(float(np.mean(np.abs(a) ** 2)) / e_, 1.0, delta=0.03)
        from synchrotronsim import ramp as rp                         # и rms: |Im λ(Σ·J)| матрицы вторых моментов
        np.testing.assert_allclose(rp.eigen_emittances(S, Jm), eps, rtol=0.03)
        t = beam.twiss_gaussian(40000, dict(betax=8.0, alphax=-1.0, betay=4.0, alphay=0.5, etax=0.02), 1e-9, 2e-10,
                                sigma_delta=1e-3, seed=1)
        self.assertAlmostEqual(float(np.std(t[:, 2])) / np.sqrt(4.0 * 2e-10), 1.0, delta=0.02)
        self.assertAlmostEqual(float(np.std(t[:, 0])) / np.sqrt(8.0 * 1e-9 + (0.02 * 1e-3) ** 2), 1.0, delta=0.02)

    def test_track_bpm_rows_turn_by_turn(self):
        """track_bpm (режим первого оборота): пооборотные состояния в строках — оборот 0 ≡ track_elements, оборот k ≡
        track_elements от состояния после k оборотов track (ВЧ, СИ, часы) бит-в-бит; строка плоскости x..py ≡ track_tbt;
        ext ≡ pipe; произвольный порядок и повторы строк; после потери (камера элемента) — NaN, до неё — числа."""
        import ring_cpp as rc
        kw = dict(lattice=self.LAT, design_mev=self.MEV, nsl=5, radiation="mean", rf=dict(self.RF, phase_deg=163.0))
        x, p = rc.CppRing(backend="ext", **kw), rc.CppRing(backend="pipe", **kw)
        self.addCleanup(x.close); self.addCleanup(p.close)
        mon = [i for i, k in enumerate(x.kinds) if k == "monitor"] + [x.n_mag]
        st = self._states(3)
        B = x.track_bpm(st, 4, mon)
        self.assertEqual(B.shape, (3, 4, len(mon), 6))
        self.assertTrue(self._bits_equal(B, p.track_bpm(st, 4, mon)))
        self.assertTrue(self._bits_equal(B[:, 0], x.track_elements(st)[:, mon]))
        for k in (1, 3):
            self.assertTrue(self._bits_equal(B[:, k], x.track_elements(x.track(st, k), turn0=k)[:, mon]))
        self.assertTrue(self._bits_equal(B[:, :, -1, :4], x.track_tbt(st, 4)[:, 1:, :4]))
        rows = [mon[7], mon[2], mon[7]]
        B2 = x.track_bpm(st, 2, rows)
        self.assertTrue(self._bits_equal(B2[:, :, 0], B[:, :2, 7]) and self._bits_equal(B2[:, :, 1], B[:, :2, 2])
                        and self._bits_equal(B2[:, :, 2], B[:, :2, 7]))
        with self.assertRaises(IndexError):
            x.track_bpm(st, 1, [x.n_mag + 1])
        j = mon[40] + 1                                            # камера элемента после 41-го BPM: 1 мкм
        ap = np.zeros((x.n_mag, 5)); ap[j] = (1, 1e-6, 1e-6, 0, 0)
        k_db = x.apertures_key()                                   # отпечаток камер для ключей кэшей (ДА)
        x.set_apertures(ap)
        self.assertTrue(k_db.startswith("db:") and x.apertures_key().startswith("arr:"))
        self.assertNotEqual(x.apertures_key(), k_db)
        L = x.track_bpm(st, 2, mon)
        self.assertTrue(np.all(np.isfinite(L[:, 0, :41, 0])) and np.all(np.isnan(L[:, 0, 41:, 0])) and np.all(np.isnan(L[:, 1])))

    def test_radiation_modes(self):
        """Режим излучения off | mean | quantum (вместо флагов sr/isr): флаги ядра, противоречия, отказ анализа
        (замкнутая орбита, матрица оборота) в квантовом режиме — трек стохастичен."""
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim.modes import radiation_flags, radiation_mode, kicker_tuples
        self.assertEqual([radiation_flags(m) for m in ("off", "mean", "quantum")],
                         [(False, False), (True, False), (True, True)])
        self.assertEqual(radiation_flags(None, sr=True), (True, False))
        self.assertEqual([radiation_mode(*radiation_flags(m)) for m in ("off", "mean", "quantum")],
                         ["off", "mean", "quantum"])
        with self.assertRaises(ValueError):
            radiation_flags("classical")
        with self.assertRaises(ValueError):
            radiation_flags("off", sr=True)
        with self.assertRaises(ValueError):
            kicker_tuples([dict(kicker_id="k", center=(0, 0, 0), normal=(1, 0, 0), shape="square", duration=1e-9)])
        q = rc.CppRing(lattice=self.LAT, design_mev=self.MEV, nsl=5, radiation="quantum", rf=dict(self.RF))
        m = rc.CppRing(lattice=self.LAT, design_mev=self.MEV, nsl=5, radiation="mean", rf=dict(self.RF))
        self.addCleanup(q.close); self.addCleanup(m.close)
        self.assertEqual((q.sr, q.isr, q.radiation, m.radiation), (True, True, "quantum", "mean"))
        with self.assertRaises(ValueError):
            ra.closed_orbit(q, dims=6)
        with self.assertRaises(ValueError):
            ra.one_turn_matrix(q, orbit=np.zeros(6))
        co = ra.closed_orbit(m, dims=6)                  # на «mean» — как прежде
        self.assertTrue(np.all(np.isfinite(co)))
        st = np.tile(co, (3, 1))
        self.assertGreater(float(np.max(np.abs(q.track(st, 2)[:, 5] - m.track(st, 2)[:, 5]))), 1e-7)   # шум есть

    def test_description_from_engine(self):
        """Шаг 3: CppRing.mags/plane — из ядра (DESCRIBE): раскладка C++ = Python; ext и pipe дают одно описание;
        оно совпадает с Python-эталоном (геометрия ≤1e-15, силы и флаги точно, тюны ring_matrix одинаковы) и
        следует за возмущениями ядра без повторного проигрывания."""
        import io, contextlib
        import ring_cpp as rc, ring_analysis as ra, ring_matrix as rmx
        import synchrotronsim
        self.assertEqual(rc.DESCRIBE_COLS, synchrotronsim._engine.DESCRIBE_COLS)
        kw = dict(lattice=self.LAT, design_mev=self.MEV, nsl=5)
        p, x = rc.CppRing(backend="pipe", **kw), rc.CppRing(backend="ext", **kw)
        self.addCleanup(p.close); self.addCleanup(x.close)
        dp, dx = p._be.describe(), x._be.describe()
        for k in dp:
            self.assertTrue(self._bits_equal(dp[k], dx[k]), k)
        with contextlib.redirect_stdout(io.StringIO()):
            ref = ra.Ring(self.LAT, design_mev=self.MEV)              # Python-эталон (своя сборка из CSV)
        self.assertEqual(len(x.mags), len(ref.mags))
        geo = max(float(np.max(np.abs(np.asarray(a.fr_out[q]) - np.asarray(b.fr_out[q]))))
                  for a, b in zip(x.mags, ref.mags) for q in range(4))
        self.assertLess(geo, 1e-12)
        for a, b in zip(x.mags[:400], ref.mags[:400]):
            self.assertEqual((a.theta0, a.k1, a.k1v, a.k2, a.k3, a.kEdge1, a.kEdge2, a.sector, a.kick_sector,
                              a.nonzero, a.nsl, a.dev, a.kind),
                             (b.theta0, b.k1, b.k1v, b.k2, b.k3, b.kEdge1, b.kEdge2, b.sector, b.kick_sector,
                              b.nonzero, b.nsl, b.dev, b.kind))
        tx, tr = rmx.twiss(x._python_ring()), rmx.twiss(ref)
        self.assertAlmostEqual(tx["nux"], tr["nux"], places=11); self.assertAlmostEqual(tx["nuy"], tr["nuy"], places=11)
        # описание следует за ядром: DK, BSCALE полюса ИД, кик «ящика» корректора, поворот (YAW)
        from control.ring_model import ID_POLE_DEVS
        q = [j for j, k in enumerate(x.kinds) if k == "quad"]
        kk = [j for j, k in enumerate(x.kinds) if k == "kicker"]
        pole = [j for j, nm in enumerate(x.names) if nm in ID_POLE_DEVS]
        m0 = x.mags
        x.apply_perturb(dks=[(q[0], 1e-3)], kicks=[(kk[0], 2e-6)], bscales=[(pole[0], 0.5)] if pole else ())
        m1 = x.mags
        self.assertEqual(m1[q[0]].k1, m0[q[0]].k1 + 1e-3)
        if m1[kk[0]].kick_sector:
            self.assertEqual(m1[kk[0]].hkick, 2e-6)
        else:
            self.assertEqual(m1[kk[0]].theta0, m0[kk[0]].theta0 + 2e-6)   # «ящик»: кик = θ0 box-тела
        if pole:
            self.assertEqual(m1[pole[0]].theta0, 0.5 * m0[pole[0]].theta0)
            self.assertFalse(np.array_equal(m1[pole[0]].fr_out[1], m0[pole[0]].fr_out[1]))   # рамки заново
        y = x.with_yaw(q[5], 1e-4)
        self.assertGreater(float(np.linalg.norm(y.mags[q[5]].fr_in[1] - m1[q[5]].fr_in[1])), 9e-5)

    def test_parallel_rings_in_python_threads(self):
        """Копии машины в разных потоках Python: GIL отпущен — результаты те же, что у одиночного прогона."""
        import threading
        from synchrotronsim.engine import ExtRing
        rings = [ExtRing(lattice=self.LAT, design_mev=self.MEV, nsl=5, sr=True) for _ in range(4)]
        st = self._states(1)
        ref = rings[0].track(st, 2)
        out = [None] * len(rings)

        def run(i):
            out[i] = rings[i].track(st, 2)

        th = [threading.Thread(target=run, args=(i,)) for i in range(len(rings))]
        [t.start() for t in th]; [t.join() for t in th]
        for o in out:
            self.assertTrue(self._bits_equal(o, ref))


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")), "нет БД")
class TestDataModel(unittest.TestCase):
    """Шаг 1 плана библиотеки: модель данных `synchrotronsim.model` и слой доступа `synchrotronsim.db`.
    Магниты модели — бит-в-бит как `matrix_tracker.build_line` (склейка обмоток, фолбэки на тип устройства);
    отпечаток стабилен, локален (чужая решётка его не меняет) и чувствителен; пути не зависят от текущей папки."""

    @staticmethod
    def _bits(a):
        return np.ascontiguousarray(np.asarray(a, float)).view(np.uint64)

    def _same(self, a, b, what):
        self.assertTrue(np.array_equal(self._bits(a), self._bits(b)), what)

    def test_elements_match_build_line(self):
        import io, contextlib
        import synchrotronsim as ss
        db = ss.open_db()
        eff, phys, coup, trans = mt.load_db()
        for lat in (2, 3, 27):                     # 27 — многообмоточные магниты и ондуляторы
            if lat not in db.lattices():
                continue
            with self.subTest(lattice=lat):
                E = db.machine(lat).elements
                with contextlib.redirect_stdout(io.StringIO()):
                    mags = mt.build_line(lat, eff, phys, coup, trans)
                self.assertEqual(len(E), len(mags))
                self._same(E.centers, [q.center for q in mags], "центры")
                for a in ("yaw", "pitch", "roll", "edge1", "edge2", "lf1", "lf2"):
                    self._same(getattr(E, a), [getattr(q, a) for q in mags], a)
                self._same(E.eff_length, [q.Leff for q in mags], "L_eff")
                self._same(mt.QP * E.mat_B * E.eff_length, [q.theta0 for q in mags], "θ0")
                for col, attr in (("mat_G", "k1"), ("mat_Gv", "k1v"), ("mat_S", "k2"), ("mat_O", "k3")):
                    self._same(mt.QP * getattr(E, col), [getattr(q, attr) for q in mags], attr)
                self.assertEqual(list(np.where(E.n_slices > 0, E.n_slices, mt.Settings().n_slices)),
                                 [q.nsl for q in mags])
                self.assertEqual(list(E.kind), [q.kind for q in mags])
                m = db.machine(lat)
                self.assertEqual([list(m.instances.device_type[E.members(i)]) for i in range(len(E))],
                                 [q.devs for q in mags])
                self.assertEqual(int(E.member_count.sum()), len(m.instances))          # обмотки — разбиение строк
                self.assertTrue(np.array_equal(E.member_start[1:], np.cumsum(E.member_count)[:-1]))

    def test_fingerprint_stable_local_and_sensitive(self):
        import csv, shutil, tempfile
        import synchrotronsim as ss
        lat = 3
        fp = ss.open_db().machine(lat).fingerprint
        self.assertEqual(fp, ss.open_db().machine(lat).fingerprint)
        self.assertEqual(len(fp), 64)
        src = os.path.join(mt.TB, "lattice_configs.csv")
        with open(src, encoding="utf-8", newline="") as fh:
            rows = list(csv.reader(fh, delimiter=";"))
        h = {c: i for i, c in enumerate(rows[0])}
        tmp = tempfile.mkdtemp(prefix="ss_overlay_")
        self.addCleanup(shutil.rmtree, tmp, True)
        os.makedirs(os.path.join(tmp, "tables"))
        dst = os.path.join(tmp, "tables", "lattice_configs.csv")

        def write(mod_lat, col):
            out = [list(r) for r in rows]
            for r in out[1:]:
                if r[h["lattice_id"]] == str(mod_lat) and r[h[col]] not in ("", "0"):
                    r[h[col]] = repr(float(r[h[col]]) * (1 + 1e-9)); break
            with open(dst, "w", encoding="utf-8", newline="") as fh:
                csv.writer(fh, delimiter=";").writerows(out)

        write(2, "x")                                                      # правка ЧУЖОЙ решётки
        self.assertEqual(ss.open_db(overlay=tmp).machine(lat).fingerprint, fp)
        write(lat, "x")                                                    # правка своей — на 1e-9 отн.
        m2 = ss.open_db(overlay=tmp).machine(lat)
        self.assertNotEqual(m2.fingerprint, fp)
        self.assertEqual(m2.source, os.path.join(tmp, "tables"))
        self.assertEqual(len(m2.devices), len(ss.open_db().machine(lat).devices))   # прочие таблицы — основные

    def test_independent_of_cwd(self):
        import tempfile
        import synchrotronsim as ss
        ref = ss.open_db().machine(3)
        cwd = os.getcwd()
        tmp = tempfile.mkdtemp(prefix="ss_cwd_")
        try:
            os.chdir(tmp)
            m = ss.open_db().machine(3)
        finally:
            os.chdir(cwd); os.rmdir(tmp)
        self.assertEqual(m.fingerprint, ref.fingerprint)

    def test_units_devices_immutability(self):
        import dataclasses, csv
        import synchrotronsim as ss
        import facility_report as fr
        db = ss.open_db()
        m = db.machine(27 if 27 in db.lattices() else 26)
        if m.screens:                                                       # мм/мрад таблицы → м/рад модели
            with open(os.path.join(mt.TB, "screens.csv"), encoding="utf-8") as fh:
                raw = {r["screen_id"]: r for r in csv.DictReader(fh, delimiter=";") if r["lattice_id"] == str(m.lattice_id)}
            s = m.screens[0]
            self.assertAlmostEqual(s.width, float(raw[s.screen_id]["width_mm"]) * 1e-3, places=15)
            self.assertAlmostEqual(s.dist, float(raw[s.screen_id]["dist_m"]), places=15)
        ids = set(m.instances.instance_id.tolist())
        for g in m.groups:
            self.assertTrue(set(g.instance_ids) <= ids, g.group_id)
        for dev in m.instances.device_type:
            self.assertIn(dev, m.devices)
        err = db.error_model()
        if "quad" in err:
            with open(os.path.join(mt.TB, "element_errors.csv"), encoding="utf-8") as fh:
                pct = {r["kind"]: float(r["field_pct"]) for r in csv.DictReader(fh, delimiter=";")}
            self.assertAlmostEqual(err["quad"].field_rel, pct["quad"] / 100.0, places=15)
        import synchrotronsim.machines as smach
        self.assertIs(fr.LATTICE_INFO, smach.LATTICE_INFO)                  # один источник паспортных данных
        self.assertEqual(m.meta.design_energy_mev if m.meta else 6000.0, 6000.0)
        with self.assertRaises(ValueError):
            m.elements.mat_G[0] = 1.0                                       # столбцы только для чтения
        with self.assertRaises(dataclasses.FrozenInstanceError):
            m.lattice_id = 1


class TestAddressRegistry(unittest.TestCase):
    """Шаг 4: единый реестр адресов `synchrotronsim.addresses` — грамматика, псевдонимы прежних имён (drive.*,
    actual.*, голые id актуаторов), метаданные (писать ли, цена, владелец), восстановление старых раскладок."""

    def test_canonical_aliases_and_idempotence(self):
        from synchrotronsim import addresses as AD
        cases = {"drive.corr.000.hkick.slew": "act.corr.000.hkick.slew",
                 "actual.corr.000.hkick": "act.corr.000.hkick",
                 "corr.000.vkick": "act.corr.000.vkick", "quad.QF1A.dk": "act.quad.QF1A.dk",
                 "sext.SD1A.dk2": "act.sext.SD1A.dk2", "rf.freq": "act.rf.freq",
                 "actual.rf.freq": "act.rf.freq",
                 "obs.ebpm.x:rms": "obs.ebpm.x:rms", "undulator.und_01.gap": "undulator.und_01.gap"}
        for old, new in cases.items():
            self.assertEqual(AD.canonical(old), new, old)
            self.assertEqual(AD.canonical(new), new, new)               # каноническое не меняется
        p = AD.parse("drive.corr.000.hkick.lag_tau")
        self.assertEqual((p.area, p.obj, p.attr), ("act", "corr.000.hkick", "lag_tau"))
        self.assertEqual(AD.parse("act.quad.QF1A.dk").attr, "")          # реализованное значение — без поля
        self.assertEqual(AD.parse("optics.beta_x@QF1A_03").at, "QF1A_03")
        self.assertEqual(AD.parse("element.SP03.COR05.k1").obj, "SP03.COR05")
        self.assertEqual(AD.parse("obs.ebpm.x:rms").red, "rms")
        self.assertTrue(AD.is_address("rec.orbit_rms.x"))
        for bad in ("sf", "bogus.x", "screen", "obs"):
            self.assertFalse(AD.is_address(bad), bad)

    def test_old_and_new_names_resolve_same(self):
        from control import StateView
        from synchrotronsim import addresses as AD
        st = _seed_client_state(); view = StateView(st)
        st.actual["corr.000.hkick"] = 1.5e-4
        for old, new in (("drive.corr.000.hkick.slew", "act.corr.000.hkick.slew"),
                         ("drive.corr.000.hkick.act", "act.corr.000.hkick.act"),
                         ("actual.corr.000.hkick", "act.corr.000.hkick"),
                         ("corr.000.hkick", "act.corr.000.hkick")):
            self.assertEqual(AD.resolve(view, old), AD.resolve(view, new), old)
            self.assertIsNotNone(AD.resolve(view, new), new)

    def test_meta_writable_owner_cost(self):
        from synchrotronsim import addresses as AD
        self.assertTrue(AD.meta("undulator.und_01.gap_target").writable)
        self.assertFalse(AD.meta("undulator.und_01.K").writable)
        self.assertTrue(AD.meta("drive.corr.000.hkick.slew").writable)
        self.assertFalse(AD.meta("act.corr.000.hkick").writable)          # реализованное — только чтение
        self.assertTrue(AD.meta("loop.fofb_x.gain").writable)
        s = AD.meta("screen.SCR_U01")
        self.assertEqual((s.cost, s.owner, s.widget), ("heavy", "engine", AD.W_SCREEN))
        r = AD.meta("rec.orbit_rms.x")
        self.assertEqual((r.units, r.owner), ("мкм", "recorder"))
        self.assertEqual(AD.meta("rec.rf.df_hz").units, "Гц")

    def test_old_layout_window_is_canonicalized(self):
        """Раскладка со старыми адресами (drive.*, actual.*) открывается: окно получает каноническую форму."""
        try:
            from client import windows as W
        except Exception as e:                                           # нет Qt/pyqtgraph — пропуск
            self.skipTest(f"нет GUI-зависимостей: {e}")
        import os as _os
        _os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        from PySide6.QtWidgets import QApplication
        QApplication.instance() or QApplication([])
        w = W.make_window({"kind": "graph", "params": {"addr": "actual.corr.000.hkick"}})
        self.assertEqual(w.addresses(), ["act.corr.000.hkick"])
        pw = W.make_window({"kind": "point", "params": {"x_addr": "drive.corr.000.hkick.slew",
                                                         "y_addr": "obs.ebpm.x:rms"}})
        self.assertEqual(pw.addresses()[0], "act.corr.000.hkick.slew")


class TestRunAndWatch(unittest.TestCase):
    """Шаг 4: прогон `synchrotronsim.run.Run` (папка с паспортом, ряды, артефакты, индекс runs.csv) и подписка
    `Watch`; WatchRecorder пишет любой адрес из fb_record."""

    def setUp(self):
        import tempfile, shutil
        self.tmp = tempfile.mkdtemp(prefix="ss_runs_")
        os.makedirs(os.path.join(self.tmp, "tables"))
        self.addCleanup(shutil.rmtree, self.tmp, True)

    def test_run_roundtrip_and_provenance(self):
        import json, csv
        from synchrotronsim.run import Run, list_runs
        run = Run.create("test", config={"a": 1, "arr": np.arange(3)}, seed=7, source="unit", root=self.tmp)
        self.assertEqual(run.status, "in_progress")
        self.assertEqual(list_runs(self.tmp)[-1]["status"], "in_progress")   # прерванный — так и останется
        for i in range(5):
            run.record("obs.ebpm.x:rms", i, 1e-6 * (i + 1), t=1e-3 * i)
            run.record("obs.ebpm.x", i, [1e-6, -2e-6, 3e-6 * i])           # векторный ряд
        run.record_rows([("orbit_rms.x", 0, 3.5), ("orbit_rms.x", 1, 2.5)], t_of_step={0: 0.0, 1: 0.01})
        run.record("drive.corr.000.hkick.slew", 0, 1.5)                    # псевдоним → каноническое имя
        run.artifact("bpm", {"x": np.ones(4), "spec": {"E": np.arange(2)}, "none": None}, meta="тест")
        run.finish("done")
        r2 = Run.open(run.run_id, root=self.tmp)
        self.assertEqual(r2.status, "done")
        st, t, v = r2.series("obs.ebpm.x:rms")
        np.testing.assert_array_equal(st, np.arange(5)); np.testing.assert_allclose(v, 1e-6 * np.arange(1, 6))
        np.testing.assert_allclose(t, 1e-3 * np.arange(5))
        self.assertEqual(r2.series("obs.ebpm.x")[2].shape, (5, 3))
        self.assertEqual(list(r2.series("rec.orbit_rms.x")[2]), [3.5, 2.5])
        self.assertIn("act.corr.000.hkick.slew", r2.names())
        self.assertEqual(set(r2.load_artifact("bpm")), {"x", "spec.E"})
        man = json.load(open(os.path.join(r2.path, "manifest.json"), encoding="utf-8"))
        self.assertEqual(man["config"], {"a": 1, "arr": [0, 1, 2]})
        self.assertIn("sha", man["provenance"]["git"])
        self.assertIn("python", man["provenance"])
        self.assertEqual(man["signals"]["rec.orbit_rms.x"]["units"], "мкм")
        with open(os.path.join(r2.path, "tables", "signals.csv"), encoding="utf-8-sig") as f:
            rows = list(csv.reader(f, delimiter=";"))
        self.assertIn("2,5", [r[5] for r in rows[1:]])                     # человеку — десятичная запятая
        self.assertFalse(any(r[0] == "obs.ebpm.x" for r in rows[1:]))      # векторы — только в signals.npz
        idx = list_runs(self.tmp)
        self.assertEqual([r["run_id"] for r in idx].count(run.run_id), 1)
        self.assertEqual(idx[-1]["status"], "done")

    def test_watch_validation(self):
        from synchrotronsim.run import Watch
        w = Watch("actual.corr.000.hkick")
        self.assertEqual(w.addr, "act.corr.000.hkick")
        self.assertEqual(w.meta.units, "рад")
        for bad in (dict(addr="bogus.x"), dict(addr="obs.tune", cadence="hourly"), dict(addr="obs.tune", every=0)):
            with self.assertRaises(ValueError):
                Watch(**bad)
        self.assertEqual(Watch("screen", recorder="screen", params="SCR_U19").addr, "screen")   # рекордер

    def test_watch_recorder_from_fb_record(self):
        """fb_record: signal-адрес → WatchRecorder (ряд под каноническим адресом); имя рекордера → как раньше."""
        from control import fb_config, recorders
        R = fb_config.Record
        recs = recorders.build([R("orbit_rms", "", "per_window", True),
                                R("obs.ebpm.x:rms", "every=2", "per_window", True),
                                R("actual.corr.000.hkick", "", "final", True),
                                R("sf", "", "post", True)])
        self.assertEqual([type(r).__name__ for r in recs], ["OrbitRmsRecorder", "WatchRecorder", "WatchRecorder"])
        st = _seed_client_state(); st.actual["corr.000.hkick"] = 2e-4
        for w in range(4):
            for r in recs[1:]:
                r.sample(st, w, None)
        for r in recs[1:]:
            r.finalize(st, None)
        self.assertEqual([s for s, _, _ in recs[1].series_rows()], ["obs.ebpm.x:rms"] * 2)   # каждое второе окно
        self.assertEqual([st_ for _, st_, _ in recs[1].series_rows()], [0, 2])
        self.assertEqual(recs[2].result_rows(), [("act.corr.000.hkick", 0, 2e-4)])
        self.assertEqual(recs[0].prefix, "rec."); self.assertEqual(recs[1].prefix, "")


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "fb_experiments.csv")), "нет таблиц fb_*")
class TestExperimentAndSimulation(unittest.TestCase):
    """Шаг 5: опыт-объект `synchrotronsim.experiment.Experiment` (из fb_*, кокпит, JSON, пакет), единый сборщик
    `synchrotronsim.simulation` (контуры по LoopSpec, темпы, подписка), запись прогона и лимит в движке кокпита."""

    def test_from_fb_matches_fb_config_and_json_roundtrip(self):
        import tempfile, shutil
        from control import fb_config
        from synchrotronsim.experiment import Experiment
        cfg = fb_config.load(3)
        e = Experiment.from_fb(3)
        self.assertEqual((e.lattice_id, e.seed, e.source, e.plant.kind), (cfg.lattice_id, cfg.seed, "fb_exp_id=3", "tbt"))
        self.assertEqual(e.plant.kwargs["settle_turns"], cfg.settle)
        self.assertEqual([l.name for l in e.loops], [l.name for l in cfg.enabled_loops()])
        self.assertEqual(e.run.steps, cfg.steps)
        sm = Experiment.from_fb(3, smoke=True)
        self.assertEqual((sm.run.steps, sm.plant.kwargs["settle_turns"], sm.run.record_mesh),
                         (min(cfg.steps, 36), min(cfg.settle, 120), 81))
        self.assertIn("rf.delta", e.plant.extra_sensors)                 # подписка rf без контура ВЧ → датчик δ̂
        self.assertEqual({w.recorder for w in e.record}, {"orbit_rms", "rf"})
        tmp = tempfile.mkdtemp(prefix="ss_exp_"); self.addCleanup(shutil.rmtree, tmp, True)
        p = e.to_json(os.path.join(tmp, "e.json"))
        self.assertEqual(Experiment.from_json(p).to_dict(), e.to_dict())
        o = Experiment.from_fb(2)                                         # оптический опыт
        self.assertEqual((o.plant.kind, o.plant.kwargs["observe"]), ("optics", ("tune", "chroma", "adts")))
        self.assertEqual(Experiment.from_json(o.to_json(os.path.join(tmp, "o.json"))).plant.kwargs["observe"],
                         ("tune", "chroma", "adts"))                       # кортеж переживает JSON

    def test_cockpit_experiment_and_loops(self):
        from synchrotronsim.experiment import Experiment
        from synchrotronsim.simulation import make_loop, loop_rate_hz
        e = Experiment.cockpit(optics=True, rf=True, n_part=4)
        self.assertEqual([l.name for l in e.loops], ["fofb_x", "fofb_y", "tune", "chroma", "adts", "rf"])
        self.assertFalse(any(l.enabled for l in e.loops))                 # контуры кокпита — ВЫКЛ на старте
        self.assertEqual(e.plant.kind, "composite"); self.assertEqual(e.plant.kwargs["n_part"], 4)
        classes = [type(make_loop(l)).__name__ for l in e.loops]
        self.assertEqual(classes, ["IntegralSVD", "IntegralSVD", "TuneLoop", "ChromaLoop", "AdtsLoop", "RfFrequencyLoop"])
        t = make_loop(e.loops[2])
        self.assertEqual((t.sensor, t.actuator_key, t.ref, t.params["gain"]), ("tune", "quad.", "tune.target", 0.7))  # умолчания класса
        dt, window = 1e-4, 9
        self.assertAlmostEqual(loop_rate_hz(e.loops[0], dt, window, e.run), 1.0 / (dt * e.run.steps_per_cycle))
        self.assertAlmostEqual(loop_rate_hz(e.loops[2], dt, window, e.run), 1.0 / (dt * e.run.optics_period_ticks))
        f = Experiment.from_fb(3)
        self.assertAlmostEqual(loop_rate_hz(f.loops[0], dt, window, f.run), 1.0 / (dt * window))   # auto = окно
        self.assertEqual(make_loop(f.loops[0]).ref, None)                 # пустая ячейка ref → без уставки

    def test_bundle_reproduces_machine(self):
        import tempfile, shutil, zipfile
        from synchrotronsim.experiment import Experiment
        from synchrotronsim import open_db
        e = Experiment.cockpit(lattice=3)
        tmp = tempfile.mkdtemp(prefix="ss_bundle_"); self.addCleanup(shutil.rmtree, tmp, True)
        path = e.save_bundle(os.path.join(tmp, "b.zip"))
        names = zipfile.ZipFile(path).namelist()
        self.assertIn("tables/lattice_configs.csv", names); self.assertIn("experiment.json", names)
        e2, db2 = Experiment.load_bundle(path, os.path.join(tmp, "ws"))
        self.assertEqual(e2.to_dict(), e.to_dict())
        self.assertEqual(db2.machine(3).fingerprint, open_db().machine(3).fingerprint)
        self.assertEqual(db2.lattices(), [3])                             # в пакете — только своя машина

    def test_engine_records_run_and_turn_limit(self):
        """Кокпит: адреса «● запись» → Watch движка; запись → прогон на каждый проход; лимит оборотов
        завершает проход (done) и, при «повторять», начинает новый с нуля."""
        import tempfile, shutil, time as _t
        from client import InProcLink
        from client.engine import EngineThread
        from control import ExperimentState, Scheduler
        from synchrotronsim.run import Run, list_runs
        tmp = tempfile.mkdtemp(prefix="ss_cockpit_runs_"); self.addCleanup(shutil.rmtree, tmp, True)
        os.makedirs(os.path.join(tmp, "tables"))
        plant = _FakeInfinitePlant()
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0e-3)
        plant.reset(state)
        link = InProcLink()
        eng = EngineThread(link, sch, steps_per_cycle=1, publish_every=1, idle_sleep=0.002, run_root=tmp)
        link.watch("obs.ebpm.x:max"); link.watch("undulator.und_01.gap"); link.watch("bogus.x")
        link.record(True, max_turns=20, repeat=True)
        link.control("run")
        eng.start()
        try:
            end = _t.time() + 10
            while _t.time() < end and len([r for r in list_runs(tmp) if r["status"] == "done"]) < 2:
                _t.sleep(0.01)
            link.record(False)
            _t.sleep(0.1)
        finally:
            eng.stop(); eng.join(timeout=5)
        rows = list_runs(tmp)
        done = [r for r in rows if r["status"] == "done"]
        self.assertGreaterEqual(len(done), 2, rows)                       # два полных прохода по лимиту
        self.assertTrue(all(r["status"] in ("done", "stopped") for r in rows))
        r0 = Run.open(done[0]["run_id"], root=tmp)
        self.assertEqual(r0.names(), ["obs.ebpm.x:max", "undulator.und_01.gap"])   # bogus.x отвергнут
        st, t, v = r0.series("obs.ebpm.x:max")
        self.assertEqual(int(st[-1]), 20)                                 # проход ровно до лимита (оборот = такт)
        self.assertAlmostEqual(float(v[-1]), 2.0e-5)                      # max(1e-6·оборот, …) на 20-м обороте
        self.assertEqual(r0.manifest["source"], "cockpit")
        self.assertEqual(r0.manifest["config"]["max_turns"], 20)          # без опыта — сводка движка

    def test_cockpit_record_ui(self):
        """Кнопка «● запись» окна графика шлёт Watch; блок «запись прогона» панели шлёт record(on, лимит, повтор)
        и показывает текущий прогон из меты движка."""
        try:
            os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
            from PySide6.QtWidgets import QApplication
            from client import windows as W
            from client.cockpit import ControlPanel
        except Exception as e:
            self.skipTest(f"нет GUI-зависимостей: {e}")
        from client import InProcLink
        from client.link import WATCH, UNWATCH, RECORD
        QApplication.instance() or QApplication([])
        got = []
        w = W.GraphWindow("obs.ebpm.x:rms")
        w.request_watch.connect(lambda a, on: got.append((a, on)))
        w.btn_watch.setChecked(True); w.btn_watch.setChecked(False)
        self.assertEqual(got, [("obs.ebpm.x:rms", True), ("obs.ebpm.x:rms", False)])
        link = InProcLink()
        p = ControlPanel(link)
        p.chk_rec.setChecked(True); p.spin_turns.setValue(5000); p.chk_repeat.setChecked(True)
        p._send_record()
        msgs = [m for m in link.pull() if m.kind == RECORD]
        self.assertEqual(msgs[-1].value, {"on": True, "max_turns": 5000, "repeat": True})
        p.update_meta({"run_id": "20261125-x", "watches": ["obs.ebpm.x:rms"], "pass": 2})
        self.assertIn("20261125-x", p.lbl_run.text())
        link.watch("obs.tune"); link.unwatch("obs.tune")
        self.assertEqual([m.kind for m in link.pull()], [WATCH, UNWATCH])

    def test_loop_gain_address_reads_and_commands(self):
        """loop.<имя>.gain — читает и задаёт Controller.params["gain"] (раньше команда молча не применялась)."""
        from client import InProcLink
        from client.engine import EngineThread
        from control import ExperimentState, Scheduler, StateView
        from control.controllers.integral_svd import IntegralSVD
        from synchrotronsim import addresses as AD
        from control.controller import ResponseMatrix

        class _P(_FakeInfinitePlant):
            def build_response(self, actuators, observables):
                return ResponseMatrix(np.ones((3, len(actuators))), ["b0", "b1", "b2"], actuators)
        plant = _P()
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0e-3)
        sch.add(IntegralSVD("fofb_x", sensor="ebpm.x", actuator_key="hkick", gain=0.5), rate_hz=100.0, enabled=False)
        self.assertEqual(AD.resolve(StateView(state), "loop.fofb_x.gain", loops=sch.loops), 0.5)
        eng = EngineThread(InProcLink(), sch)
        eng._command("loop.fofb_x.gain", 0.25)
        self.assertEqual(sch.loops["fofb_x"].controller.params["gain"], 0.25)
        self.assertIsNone(eng._unknown)


class TestCockpitOnExperiment(unittest.TestCase):
    """Клиент на библиотеке: кокпит собирает модель ПО ОПЫТУ (`cockpit_experiment` / JSON / fb:N), окно «Опыт»
    правит точность и контуры и даёт новый опыт, пересборка переносит отметки записи, лимит, зазоры и пуск."""

    def _qt(self):
        try:
            os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
            from PySide6.QtWidgets import QApplication
        except Exception as e:
            self.skipTest(f"нет Qt: {e}")
        return QApplication.instance() or QApplication([])

    def test_cockpit_experiment_matches_previous_launch_and_roundtrips(self):
        try:
            from client.cockpit import cockpit_experiment, START_ON
        except Exception as e:
            self.skipTest(f"нет GUI-зависимостей: {e}")
        from synchrotronsim.experiment import Experiment
        e, note = cockpit_experiment(lattice=26, settle_turns=200, nsl=6, n_part=5, stride=10, nsl_dev=None)
        old = Experiment.cockpit(lattice=26, settle_turns=200, steps_per_cycle=9, nsl=6, n_part=5, stride=10,
                                 relative_orbit=True, optics=True, rf=True)          # прежние аргументы сборщика
        for l in old.loops:
            l.enabled = l.name in START_ON
        self.assertEqual(e.to_dict(), old.to_dict())
        self.assertEqual({l.name for l in e.loops if l.enabled}, {"fofb_x", "fofb_y", "tune", "chroma"})
        off, _ = cockpit_experiment(fofb_on=False, optics=False, nsl_dev={"QF1": 3})
        self.assertFalse(any(l.enabled for l in off.loops))
        self.assertEqual(off.plant.kwargs["nsl_dev"], {"QF1": 3})
        for x in (e, off):                                             # обратное к Experiment.cockpit
            y = Experiment.cockpit(**x.cockpit_params())
            for a, b in zip(y.loops, x.loops):
                a.enabled = b.enabled
            self.assertEqual(y.to_dict(), x.to_dict())

    def test_load_experiment_json_and_fb(self):
        import tempfile, shutil
        try:
            from client.cockpit import load_experiment, cockpit_experiment
        except Exception as e:
            self.skipTest(f"нет GUI-зависимостей: {e}")
        e, _ = cockpit_experiment(nsl_dev=None)
        tmp = tempfile.mkdtemp(prefix="ss_cexp_"); self.addCleanup(shutil.rmtree, tmp, True)
        p = e.to_json(os.path.join(tmp, "c.json"))
        self.assertEqual(load_experiment(p).to_dict(), e.to_dict())
        self.assertIs(load_experiment(e), e)
        self.assertEqual(load_experiment("fb:3").source, "fb_exp_id=3")

    def test_experiment_dialog_form(self):
        self._qt()
        from client.experiment_dialog import ExperimentDialog, slices_for
        from client.cockpit import cockpit_experiment
        from synchrotronsim.experiment import Experiment
        e, _ = cockpit_experiment(optics=False, nsl_dev=None)
        d = ExperimentDialog(e)
        self.assertEqual(d.experiment_from_form().to_dict(), e.to_dict())   # без правок — тот же опыт
        d.sp_nsl.setValue(4); d.sp_part.setValue(3)
        d.loop_chk["fofb_y"].setChecked(False)
        d.chk_optics.setChecked(True)                                  # вид модели: + оптические контуры
        n = d.experiment_from_form()
        self.assertEqual((n.plant.kind, n.plant.kwargs["nsl"], n.plant.kwargs["n_part"]), ("composite", 4, 3))
        en = {l.name: l.enabled for l in n.loops}
        self.assertEqual(en, {"fofb_x": True, "fofb_y": False, "tune": False, "chroma": False, "adts": False,
                              "rf": False})                            # новые контуры — ВЫКЛ, как в Experiment.cockpit
        self.assertEqual((n.name, n.source, n.run.steps_per_cycle), (e.name, "cockpit", e.run.steps_per_cycle))
        # опыт из БД: вид модели не меняется, в аргументы plant'а пишутся только правки
        f = Experiment.from_fb(3)
        df = ExperimentDialog(f)
        self.assertFalse(df.chk_optics.isEnabled())
        self.assertEqual(df.experiment_from_form().to_dict(), f.to_dict())
        self.assertNotIn("n_part", f.plant.kwargs)
        df.sp_part.setValue(5)
        self.assertEqual(df.experiment_from_form().plant.kwargs["n_part"], 5)
        # срезы: «как в опыте» на другой решётке — набор новой решётки (набор прежней к ней не относится)
        self.assertEqual(slices_for("keep", 26, {"X": 2})[0], {"X": 2})
        from synchrotronsim.convergence import cockpit_slices
        self.assertEqual(slices_for("keep", 3, {"X": 2}, same_lattice=False)[0], cockpit_slices(3)[0])
        self.assertIsNone(slices_for("none", 26, {"X": 2})[0])

    def test_attach_and_rebuild_carry_over(self):
        """Сборка → движок; пересборка (detach + attach) переносит отметки «● запись», лимит, зазоры, пуск;
        подписки панели не копятся; опыт без кольца (optics) кокпит не принимает."""
        import time as _t
        from types import SimpleNamespace
        self._qt()
        try:
            from client.cockpit import Cockpit
            import client.scene3d as s3
        except Exception as e:
            self.skipTest(f"нет GUI-зависимостей: {e}")
        from client import InProcLink
        from control import ExperimentState, Scheduler
        from synchrotronsim.experiment import Experiment, PlantSpec, RunLimits

        class _Scene:                                                  # без VTK: сцена-заглушка
            model = SimpleNamespace(screens=[])
            n = 0
            def set_geometry(self, b): self.n += 1
            def fit_view(self): pass
            def update_snapshot(self, s): pass
            def animate_jaws(self): pass
            def is_interacting(self): return False

        orig = s3.build_geometry
        s3.build_geometry = lambda plant, state=None, **k: {}
        self.addCleanup(setattr, s3, "build_geometry", orig)

        def session(name, max_turns=None):
            plant = _FakeInfinitePlant()
            state = ExperimentState(plant.schema())
            plant.reset(state)
            sch = Scheduler(plant, state, dt=1.0e-3)
            sch.experiment = Experiment(name=name, plant=PlantSpec("tbt", {}), run=RunLimits(max_turns=max_turns))
            return plant, state, sch

        link = InProcLink()
        win = Cockpit(link, project="unittest_tmp_cockpit", poll_ms=100000)
        win.scene = _Scene()
        try:
            win._attach(session("t1", max_turns=777))
            e1 = win._engine
            self.assertEqual(win.experiment.name, "t1")
            self.assertEqual(e1.runner.max_turns, 777)                 # лимит — из опыта
            self.assertEqual(win.control.spin_turns.value(), 777)
            link.watch("obs.ebpm.x:max")
            link.command("undulator.und_01.gap", 9.0)
            link.control("run")
            end = _t.time() + 5
            while _t.time() < end and not (e1.running and "obs.ebpm.x:max" in e1.runner.watches
                                           and abs(win._state.undulators["und_01"].gap_mm - 9.0) < 1e-9):
                _t.sleep(0.005)
            cur = win.current_experiment()
            self.assertEqual([w.addr for w in cur.record], ["obs.ebpm.x:max"])
            self.assertEqual(cur.run.max_turns, 777)
            n_subs = len(link.subscriptions())

            win._carry = win._detach()                                 # = rebuild без фоновой сборки
            self.assertFalse(e1.is_alive())
            win._attach(session("t2"))
            e2 = win._engine
            self.assertIsNot(e2, e1)
            self.assertEqual(win.experiment.name, "t2")
            self.assertIn("obs.ebpm.x:max", e2.runner.watches)
            self.assertEqual(e2.runner.max_turns, 777)                 # лимит прежней сборки, не опыта t2
            self.assertTrue(e2._running)
            self.assertAlmostEqual(win._state.undulators["und_01"].gap_mm, 9.0)
            self.assertEqual(len(link.subscriptions()), n_subs)        # подписки панели не копятся
            self.assertEqual(win.scene.n, 2)
            with self.assertRaises(ValueError):                        # optics — без кольца
                win.build(Experiment(name="o", plant=PlantSpec("optics", {})))
        finally:
            win._detach()
            win.close()


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")), "нет БД")
class TestDocumentsAndStore(unittest.TestCase):
    """Протокол данных, этап 1 (docs/DATA_PROTOCOL.md): документ машины (конверт + столбцы) сохраняет отпечаток и
    ядро бит-в-бит; хранилище фиксирует ревизии снимками, опыты — ревизиями с проверкой родителя (конфликт)."""

    def test_machine_document_roundtrip(self):
        from synchrotronsim import open_db
        from synchrotronsim.documents import machine_to_bytes, machine_from_bytes, unpack, pack, DocumentError
        db = open_db()
        for lat in (2, 26, 27):
            m = db.machine(lat)
            b = machine_to_bytes(m)
            m2 = machine_from_bytes(b)
            self.assertEqual(m2.fingerprint, m.fingerprint)
            for tn in ("instances", "elements"):
                A, B = getattr(m, tn), getattr(m2, tn)
                for c in A.column_names():
                    a, bb = getattr(A, c), getattr(B, c)
                    self.assertEqual(a.dtype, bb.dtype, (lat, tn, c))
                    if a.dtype.kind == "f":
                        self.assertTrue(np.array_equal(a, bb, equal_nan=True) and
                                        np.array_equal(np.signbit(a), np.signbit(bb)), (lat, tn, c))
                    else:
                        self.assertTrue((a == bb).all(), (lat, tn, c))
            self.assertEqual((m2.groups, m2.meta, m2.screens, m2.cavities), (m.groups, m.meta, m.screens, m.cavities))
        env, arr = unpack(b)
        self.assertEqual((env["format"], env["kind"], env["id"]), ("synchrotronsim.machine/1", "machine", "27"))
        env2 = dict(env, content=dict(env["content"], lattice_id=99))          # содержимое поправлено, отпечаток — нет
        with self.assertRaises(DocumentError):
            machine_from_bytes(pack(env2, arr))
        with self.assertRaises(DocumentError):                                 # старшая версия формата новее
            machine_from_bytes(pack(dict(env, format="synchrotronsim.machine/2"), arr))
        if _engine_ext_available():                                            # ядро по документу — бит-в-бит
            from synchrotronsim.engine import ExtRing
            m = db.machine(26); m2 = machine_from_bytes(machine_to_bytes(m))
            rf = {"volt_mv": 8.0, "harmonic": 1296, "phase_deg": 165.0}
            x0 = np.array([[1e-4, 0, 5e-5, 0, 0, 1e-3], [2e-4, 1e-5, -5e-5, 0, 0, 0]])
            ta = np.asarray(ExtRing(machine=m, sr=True, rf=rf).track(x0, 5))
            tb = np.asarray(ExtRing(machine=m2, sr=True, rf=rf).track(x0, 5))
            self.assertTrue(np.array_equal(ta, tb))

    def test_store_pins_revisions_and_experiment_conflicts(self):
        import tempfile, shutil, dataclasses
        from synchrotronsim.store import LocalCsvStore, Ref, StoreError, ConflictError
        from synchrotronsim.experiment import Experiment
        tmp = tempfile.mkdtemp(prefix="ss_store_"); self.addCleanup(shutil.rmtree, tmp, True)
        st = LocalCsvStore(store_dir=tmp)
        head = st.get("machine", "2")
        self.assertIs(st.get("machine", "2", head.fingerprint[:10]), head)    # префикс ревизии = последняя
        old = dataclasses.replace(head, meta=dataclasses.replace(head.meta, label="старая ревизия"), fingerprint="")
        self.assertNotEqual(old.fingerprint, head.fingerprint)
        ref = st.pin(old)
        self.assertEqual((ref.kind, ref.id, ref.rev), ("machine", "2", old.fingerprint))
        self.assertEqual(st.pin(old), ref)                                    # повтор — та же ревизия, без записи
        got = st.resolve(str(ref))
        self.assertEqual((got.fingerprint, got.meta.label), (old.fingerprint, "старая ревизия"))
        self.assertEqual(len(st.history("machine", 2)), 1)
        with self.assertRaises(StoreError):
            st.get("machine", "2", "0123456789ab")
        with self.assertRaises(StoreError):                                   # машины пишутся ревизиями на этапе 2
            st.commit("machine", "2", head)
        self.assertEqual(Ref.parse("machine:26@abc"), Ref("machine", "26", "abc"))
        self.assertEqual(str(Ref("experiment", "x")), "experiment:x")
        e = Experiment.cockpit(lattice=2)
        r1 = st.commit("experiment", "demo", e, note="первая")
        with self.assertRaises(ConflictError):                                # поверх «ничего», а ревизия уже есть
            st.commit("experiment", "demo", dataclasses.replace(e, note="b"))
        r2 = st.commit("experiment", "demo", dataclasses.replace(e, note="b"), parent=r1.rev)
        self.assertNotEqual(r1.rev, r2.rev)
        self.assertEqual(st.get("experiment", "demo").note, "b")
        self.assertEqual(st.get("experiment", "demo", r1.rev).to_dict(), e.to_dict())
        self.assertEqual([h["rev"] for h in st.history("experiment", "demo")], [r1.rev, r2.rev])
        self.assertEqual(st.get("experiment", "fb:3").source, "fb_exp_id=3")
        self.assertEqual(e.machine_ref(), Ref("machine", "2", ""))
        h = st.blob_put(b"abc")
        self.assertEqual(st.blob_get(h), b"abc")


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")), "нет БД")
class TestRevisionStore(unittest.TestCase):
    """Протокол данных, этап 2: хранилище ревизий SQLite. Ревизия машины — срез её таблиц без потерь; документ
    Machine из среза = из CSV; рабочая копия (таблицы) — статус, разница, фиксация, конфликт, выгрузка ревизии
    байт-в-байт; обмен с Excel — только настоящие правки (15 значащих цифр), наложение на рабочую копию."""

    def _copy(self):
        import tempfile, shutil
        tmp = tempfile.mkdtemp(prefix="ss_rev_"); self.addCleanup(shutil.rmtree, tmp, True)
        shutil.copytree(mt.TB, os.path.join(tmp, "tables"))
        return tmp

    @staticmethod
    def _md5(tmp):
        import glob, hashlib
        out = {}
        for p in glob.glob(os.path.join(tmp, "tables", "*.csv")):
            with open(p, "rb") as f:
                out[os.path.basename(p)] = hashlib.md5(f.read()).hexdigest()
        return out

    def test_slices_roundtrip_and_machine_equal(self):
        from synchrotronsim import tableset as T, open_db
        tmp = self._copy()
        h0 = self._md5(tmp)
        lib = T.library_slice(tmp)
        db = open_db()
        for lat in (2, 26, 27):
            sl = T.machine_slice(tmp, lat)
            self.assertEqual(T.machine_from_slices(sl, lib).fingerprint, db.machine(lat).fingerprint)
            self.assertEqual(T.write_machine(tmp, sl), [])                 # без изменений — не переписывается
        self.assertEqual(T.write_library(tmp, lib), [])
        self.assertEqual(self._md5(tmp), h0)
        sl = T.machine_slice(tmp, 26)
        lc = sl["tables"]["lattice_configs"]; j = lc["header"].index("mat_G")
        lc["rows"][3][j] = "1.25"
        self.assertEqual(T.write_machine(tmp, sl), ["lattice_configs"])
        d = T.diff_slices(T.machine_slice(tmp, 26), sl)
        self.assertEqual(d, [])                                             # записанное читается тем же срезом
        for lat in (25, 27):                                               # чужие решётки не тронуты
            self.assertEqual(T.diff_slices(T.machine_slice(mt.TB.rsplit(os.sep, 1)[0], lat), T.machine_slice(tmp, lat)), [])

    def test_commit_status_conflict_checkout(self):
        from synchrotronsim import tableset as T
        from synchrotronsim.store_sqlite import SqliteStore
        from synchrotronsim.store import ConflictError, StoreError
        tmp = self._copy()
        h0 = self._md5(tmp)
        st = SqliteStore(os.path.join(tmp, "store", "store.sqlite"), working=tmp)
        refs = st.init_from_working()
        self.assertEqual(len(refs), 1 + len(T.lattices_in(tmp)))           # справочник + все решётки
        self.assertEqual({r["state"] for r in st.status()}, {"clean"})
        self.assertEqual(st.init_from_working(), [])
        r0 = st.head("machine", "26")
        self.assertEqual(st.get("machine", "26", "head").fingerprint, st.get("machine", "26").fingerprint)
        p = os.path.join(tmp, "tables", "lattice_configs.csv")
        s = T.read_sheet(p); L, i, j = s.col("lattice_id"), s.col("instance_id"), s.col("mat_G")
        k = next(k for k, r in enumerate(s.rows) if r[L] == "26" and r[i] == "101")
        s.rows[k][j] = "12.5"; T.write_sheet(p, s)
        st26 = {r["id"]: r["state"] for r in st.status() if r["kind"] == "machine"}
        self.assertEqual(st26["26"], "modified"); self.assertEqual(st26["27"], "clean")
        d = st.diff("machine", "26")
        self.assertEqual([(x.table, x.cells) for x in d], [("lattice_configs", [("101", "mat_G", "0", "12.5")])])
        mw = st.get("machine", "26")
        ref_d = st.pin(mw)                                                 # прогон на рабочей копии — черновик
        self.assertEqual(st.head("machine", "26"), r0)
        self.assertEqual(st.get("machine", "26", ref_d.rev).fingerprint, mw.fingerprint)
        refs = st.commit_working(note="правка 101")
        self.assertEqual([r.short for r in refs], [ref_d.short])           # черновик стал ревизией
        r1 = st.head("machine", "26")
        self.assertEqual(st.history("machine", "26")[-1]["note"], "правка 101")
        other = T.machine_slice(tmp, 26); other["library"] = st.head("library", "devices")
        other["tables"]["lattice_configs"]["rows"][0][j] = "7.0"
        st._commit_machine_slice("26", other, r1, "чужая правка")          # кто-то успел зафиксировать
        s = T.read_sheet(p); s.rows[k][j] = "13.0"; T.write_sheet(p, s)
        with self.assertRaises(ConflictError):
            st.commit_working(note="моя")
        with self.assertRaises(StoreError):                                # изменённую рабочую копию не затираем
            st.checkout("machine", "26", r0)
        st.checkout("machine", "26", r0, force=True)
        self.assertEqual(self._md5(tmp), h0)                               # ревизия выгружена байт-в-байт
        self.assertEqual(st.revision("machine", "26", st.get("machine", "26", r0).fingerprint[:12])["rev"], r0)
        srv = SqliteStore(st.path, working=None)                           # «сервер»: без рабочей копии
        self.assertEqual(srv.get("machine", "26").fingerprint, st.get("machine", "26", "head").fingerprint)
        from synchrotronsim.experiment import Experiment
        ex = Experiment.cockpit(lattice=26)
        er = st.commit("experiment", "demo", ex)
        with self.assertRaises(ConflictError):
            st.commit("experiment", "demo", Experiment.cockpit(lattice=26, nsl=4))
        self.assertEqual(srv.get("experiment", "demo").to_dict(), ex.to_dict())
        self.assertEqual(er.rev, srv.head("experiment", "demo"))

    def test_excel_export_import(self):
        from synchrotronsim import tableset as T
        from synchrotronsim.store_sqlite import SqliteStore
        tmp = self._copy()
        st = SqliteStore(os.path.join(tmp, "store", "store.sqlite"), working=tmp)
        st.init_from_working()
        out = os.path.join(tmp, "xl")
        T.export_slice(st.machine_slice_at("26", st.head("machine", "26")), out, excel=True)
        p = os.path.join(out, "lattice_configs.csv")
        s = T.read_sheet(p)
        self.assertTrue(s.bom)
        i, j, x = s.col("instance_id"), s.col("mat_G"), s.col("x")
        self.assertIn(",", s.rows[5][x])                                   # десятичная запятая
        info, base, edited = T.read_export(out)
        self.assertEqual(T.diff_slices(base, edited), [])                  # без правок — без разницы
        k = next(k for k, r in enumerate(s.rows) if r[i] == "101")
        s.rows[k][j] = "12,75"
        for kk in range(10, 20):                                           # Excel: 15 значащих цифр
            s.rows[kk][x] = f"{float(s.rows[kk][x].replace(',', '.')):.15g}".replace(".", ",")
        T.write_sheet(p, s)
        info, base, edited = T.read_export(out)
        d = T.diff_slices(base, edited)
        self.assertEqual([(x_.table, x_.cells) for x_ in d], [("lattice_configs", [("101", "mat_G", "0", "12.75")])])
        q = os.path.join(tmp, "tables", "lattice_configs.csv")            # независимая правка в рабочей копии
        w = T.read_sheet(q); L = w.col("lattice_id")
        k2 = next(k for k, r in enumerate(w.rows) if r[L] == "26" and r[w.col("instance_id")] == "102")
        w.rows[k2][w.col("mat_G")] = "3.5"; T.write_sheet(q, w)
        new, conflicts = T.apply_edits(st.working_slices([26])[1]["26"], base, edited)
        self.assertEqual(conflicts, [])
        T.write_machine(tmp, new)
        cells = [c for x_ in st.diff("machine", "26") for c in x_.cells]
        self.assertEqual(sorted(cells), [("101", "mat_G", "0", "12.75"), ("102", "mat_G", "0", "3.5")])
        w = T.read_sheet(q)
        k1 = next(k for k, r in enumerate(w.rows) if r[L] == "26" and r[w.col("instance_id")] == "101")
        w.rows[k1][w.col("mat_G")] = "9"
        T.write_sheet(q, w)                                                # та же ячейка с двух сторон — конфликт
        _, conflicts = T.apply_edits(st.working_slices([26])[1]["26"], base, edited)
        self.assertEqual([(c.key, c.column, c.ours, c.theirs) for c in conflicts], [("101", "mat_G", "9", "12.75")])
        self.assertTrue(T.same_in_excel("001", "1") and T.same_in_excel("1e-05", "1,00E-05".replace(",", ".")))


class TestCavityAndTargets(unittest.TestCase):
    """ВЧ-резонатор (synchrotronsim.longitudinal + окно «Резонатор ВЧ») и панель «контуры: текущее → цель»:
    яма из гамильтониана (φs, сепаратриса, δmax, νs) согласована с трекингом ядра; ручки V, φ, Δf — на ходу."""

    def test_bucket_formulas(self):
        from synchrotronsim.longitudinal import bucket, separatrix, inside
        import math
        b = bucket(8.0, 2.6, 6000.0, 1296, 5.12e-5, 165.0, 499.654e6, 499.654e6)
        self.assertTrue(b["ok"])
        self.assertAlmostEqual(math.sin(math.radians(b["phis_deg"])), 2.6 / 8.0, places=12)   # sin φs = U0/V
        self.assertGreater(b["phis_deg"], 90.0)                                   # выше критической: cos φs < 0
        self.assertAlmostEqual(b["phiu_deg"], 180.0 - b["phis_deg"], places=10)
        sx, su = separatrix(b)
        self.assertAlmostEqual(float(np.max(su)), b["delta_max"], delta=1e-4 * b["delta_max"])   # вершина над φs
        self.assertLess(abs(float(su[0])), 1e-6); self.assertLess(abs(float(su[-1])), 1e-3 * b["delta_max"])
        self.assertTrue(inside(b, [b["phis_deg"]], [0.0])[0])
        self.assertFalse(inside(b, [b["phis_deg"]], [1.01 * b["delta_max"]])[0])
        self.assertFalse(inside(b, [b["phiu_deg"] - 5.0], [0.0])[0])
        Eb = 6000.0 ** 2 / math.sqrt(6000.0 ** 2 + 0.51099895069 ** 2)          # β²E: опорная 6000 — p0c (как ядро)
        nus = math.sqrt(-1296 * b["eta"] * 8.0 * math.cos(math.radians(b["phis_deg"])) / (2 * math.pi * Eb))
        self.assertAlmostEqual(b["nus"], nus, places=14)
        b2 = bucket(8.0, 2.6, 6000.0, 1296, 5.12e-5, 165.0, 499.654e6 + 500.0, 499.654e6)
        self.assertAlmostEqual(b2["delta_s"], -(500.0 / (499.654e6 + 500.0)) / b2["eta"], places=12)   # Δf → δs
        self.assertFalse(bucket(2.0, 2.6, 6000.0, 1296, 5.12e-5, 165.0, 1.0, 1.0)["ok"])        # V < U0

    def test_derived_parameters(self):
        """Все параметры окна: исходные → расчётные (периметр, f₀, места для сгустков, шаг, площадь ямы, fs,
        затухание по Робинсону, σδ₀, σz₀, заряд сгустка); каждый параметр каталога форматируется."""
        from synchrotronsim.longitudinal import bucket, derived, format_param, PARAMS, C_GAMMA, C_LIGHT
        import math
        C, h = 1110.0886, 1296
        f = h * C_LIGHT / C
        b = bucket(8.0, 2.6056, 6000.0, h, 5.12e-5, 165.0, f, f)
        b.update(phi_mean=b["phis_deg"] + 1.0, phi_std=0.4, delta_mean=0.0, delta_std=5e-4, n_part=12, n_inside=12,
                 n_lost=0, manual_df_hz=0.0, loop_df_hz=0.0)
        I2 = 2.6056 / (C_GAMMA * 6.0 ** 4 / (2 * math.pi) * 1e3)                          # I₂ ровно под U₀
        rad = {"I2": I2, "I3": 0.02, "I2_id": 0.2 * I2, "n_id": 38,
               "damping": {"s": {"tau_turns": 4316.0, "tune": 3.65e-3}}}
        derived(b, C, rad=rad, current_a=0.2)
        self.assertAlmostEqual(b["f_rev_hz"] * b["T0_s"], 1.0, places=12)
        self.assertAlmostEqual(b["f_rev_hz"], C_LIGHT / C, delta=1e-6 * C_LIGHT / C)        # β ≈ 1
        self.assertEqual(b["n_buckets"], h)
        self.assertAlmostEqual(b["lambda_rf_m"], C / h, places=9)                         # шаг = C/h
        self.assertAlmostEqual(b["U0_i2_mev"], 2.6056, places=9)
        self.assertAlmostEqual(b["Js"], 2 * 6000.0 / (2.6056 * 4316.0), places=12)
        self.assertAlmostEqual(b["Jx"] + b["Jy"] + b["Js"], 4.0, places=12)                # Робинсон
        self.assertAlmostEqual(b["fs_hz"], b["nus"] * b["f_rev_hz"], places=9)
        self.assertAlmostEqual(b["q_bunch_c"] * h / b["T0_s"], 0.2, places=12)            # I = Q·n_b/T₀
        self.assertAlmostEqual(b["dphi_deg"], 1.0, places=9)
        # площадь ямы: интеграл сепаратрисы ≈ малое приближение 16·√(…)·α(q) не проверяем, но > прямоугольника
        self.assertGreater(b["area_evs"], 0.0)
        self.assertLess(b["area_evs"], 2 * b["delta_max"] * b["width_deg"] / 360.0 / f * 6000e6)
        self.assertAlmostEqual(b["sz0_m"], C * b["eta"] * b["sdelta0"] / (2 * math.pi * 3.65e-3), places=12)
        for _g, rows in PARAMS:                                                           # всё отображается
            for row in rows:
                self.assertNotEqual(format_param(row[0], b), "—", row[0])
        self.assertIn("нс", format_param("lambda_rf_m", b))
        self.assertEqual(b["n_bunches"], h)                                               # по умолчанию все места
        self.assertAlmostEqual(b["bunch_spacing_m"], C / h, places=9)
        self.assertAlmostEqual(b["sphi0_deg"], 360.0 * b["sz0_m"] / b["lambda_rf_m"], places=12)
        q_all = b["q_bunch_c"]
        derived(b, C, rad=rad, current_a=0.2, n_bunches=h // 2)                           # половина мест
        self.assertAlmostEqual(b["bunch_spacing_m"], 2 * C / h, places=9)
        self.assertAlmostEqual(b["q_bunch_c"], 2 * q_all, places=15)

    def test_loop_targets_rows(self):
        from types import SimpleNamespace
        from client.engine import loop_targets
        st = SimpleNamespace(observables={"ebpm.x": 0, "ebpm.y": 0, "rf.delta": 0, "tune": 0},
                             refs={"tune.target": np.array([0.23, 0.39])})
        L = lambda sensor, ref=None: SimpleNamespace(controller=SimpleNamespace(sensor=sensor, ref=ref))
        rows = loop_targets(st, {"fofb_x": L("ebpm.x"), "rf": L("rf.delta"), "tune": L("tune", "tune.target"),
                                 "chroma": L("chroma", "chroma.target")})
        by = {(r["loop"], r["label"]): r for r in rows}
        self.assertEqual(by[("fofb_x", "орбита x, СКО")]["cur"], "obs.ebpm.x:rms")
        self.assertEqual(by[("fofb_x", "орбита x, СКО")]["tgt_value"], 0.0)                  # цель — проектная
        self.assertEqual(by[("rf", "энергия δ̂")]["cur"], "obs.rf.delta:0")
        self.assertEqual([r["tgt"] for r in rows if r["loop"] == "tune"], ["ref.tune.target:0", "ref.tune.target:1"])
        self.assertFalse(any(r["loop"] == "chroma" for r in rows))                           # нет наблюдаемой
        from synchrotronsim import addresses as AD
        from control import StateView, ExperimentState, Schema
        s = ExperimentState(Schema([])); s.refs["tune.target"] = np.array([0.23, 0.39])
        self.assertAlmostEqual(AD.resolve(StateView(s), "ref.tune.target:1"), 0.39)
        self.assertEqual(AD.meta("ref.tune.target:0").kind, "ref")
        self.assertTrue(AD.meta("cavity.volt_mv").writable and not AD.meta("cavity.state").writable)

    @unittest.skipUnless(_engine_ext_available() and os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                         "нет собранного расширения или БД")
    def test_cavity_live_model(self):
        """Реальная модель реш. 26: пучок в синхронной фазе; скачок программной фазы на 5° → колебания вокруг φs
        с амплитудой ~5°; V < U0 — ямы нет."""
        from client.cockpit import cockpit_experiment
        from synchrotronsim.simulation import build_session
        from client import InProcLink
        from client.engine import EngineThread
        exp, _ = cockpit_experiment(optics=False)
        for l in exp.loops:
            l.enabled = False
        S = build_session(exp)
        self.addCleanup(S.close)
        S.plant.reset(S.state)
        eng = EngineThread(InProcLink(), S.sch)
        for _ in range(3):
            S.sch.step()
        b = eng._cavity_value("cavity.state")
        self.assertTrue(b["ok"])
        self.assertGreater(b["U0_mev"], 1.0)
        self.assertAlmostEqual(b["U0_i2_mev"] / b["U0_mev"], 1.0, delta=1e-3)               # I₂ изгибов ≡ баланс
        self.assertAlmostEqual(b["nus_m6"] / b["nus"], 1.0, delta=2e-3)                     # матрица 6D ≡ формула
        self.assertTrue(1.5 < b["Jx"] < 2.5 and 0.5 < b["Js"] < 1.5)
        self.assertAlmostEqual(eng._cavity_value("cavity.Ts_turns"), b["Ts_turns"])         # скаляр → график
        self.assertLess(abs(b["phi_mean"] - b["phis_deg"]), 0.05)                           # равновесие = φs
        self.assertEqual(b["n_inside"], b["n_part"])
        eng._command("cavity.phase_deg", b["phase_deg"] + 5.0)
        ph = []
        for _ in range(40):                                                                   # 600 оборотов
            S.sch.step()
            ph.append(np.mean(np.asarray(eng._cavity_value("cavity.bunch")["phase_deg"]), axis=0))
        ph = np.concatenate(ph)
        self.assertAlmostEqual(eng._cavity_value("cavity.phase_deg"), b["phase_deg"] + 5.0)
        self.assertAlmostEqual(0.5 * float(np.ptp(ph)), 5.0, delta=0.5)                     # амплитуда ≈ скачку
        self.assertLess(abs(float(np.mean(ph[-int(1 / b['nus']):])) - b["phis_deg"]), 0.5)   # колебания вокруг φs
        # U₀ — от ТЕКУЩЕЙ машины: развести все ондуляторы (5 → 50 мм) — излучение падает (~14,5 кэВ на ИД)
        import math
        import ring_analysis as ra
        tp = eng._design_plant()
        u_closed = eng._cavity_value("cavity.state")["U0_mev"]
        for u in S.state.undulators.values():
            u.gap_mm = u.gap_target = 50.0
        S.sch.step()
        u_open = eng._cavity_value("cavity.state")["U0_mev"]
        n_id = len(S.state.undulators)
        self.assertGreater(u_closed - u_open, 0.010 * n_id)
        self.assertLess(u_closed - u_open, 0.020 * n_id)
        co = ra.closed_orbit(tp.ring, dims=6)                                                # с нуля, полный Ньютон
        rf = tp.ring.rf
        u_co = float(rf["volt_mv"]) * math.sin(math.radians(float(rf["phase_deg"])) + 2 * math.pi *
                                               float(rf["harmonic"]) * co[4] / tp.ring.rf_circumference())
        self.assertAlmostEqual(u_open, u_co, delta=1e-6)                                     # < 1 эВ
        eng._command("cavity.volt_mv", 0.5 * u_open)
        self.assertFalse(eng._cavity_value("cavity.state")["ok"])
        S.sch.step()
        self.assertAlmostEqual(eng._cavity_value("cavity.state")["U0_mev"], u_open, delta=1e-4)   # и без ямы
        eng._command("cavity.df_hz", 250.0)
        self.assertEqual(eng._cavity_value("cavity.df_hz"), 250.0)
        eng._command("cavity.n_bunches", 100)                                              # заполнение
        st = eng._cavity_value("cavity.state")
        self.assertEqual(st["n_bunches"], 100)
        self.assertAlmostEqual(st["q_bunch_c"], st["I_a"] * st["T0_s"] / 100, places=15)

    def test_windows_offscreen(self):
        try:
            os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
            from PySide6.QtWidgets import QApplication
            from client.windows import CavityWindow, GraphWindow
            from client.cockpit import ControlPanel
        except Exception as e:
            self.skipTest(f"нет Qt: {e}")
        from client import Snapshot, InProcLink
        from synchrotronsim.longitudinal import bucket
        QApplication.instance() or QApplication([])
        b = bucket(8.0, 2.6, 6000.0, 1296, 5.12e-5, 165.0, 499.654e6, 499.654e6)
        b.update(manual_df_hz=0.0, loop_df_hz=0.0, phi_mean=b["phis_deg"], phi_std=0.6, delta_mean=0.0, delta_std=1e-3,
                 n_inside=12, n_part=12)
        rng = np.random.default_rng(1)
        bunch = {"phase_deg": b["phis_deg"] + rng.normal(0, 1, (12, 15)), "delta": rng.normal(0, 1e-3, (12, 15))}
        w = CavityWindow()
        link = InProcLink(); w.bind_link(link)
        self.assertFalse(w.b_apply.isEnabled())                                               # в полях ещё нули
        w.show(); w.activateWindow(); w.sp_v.setFocus(); QApplication.processEvents()
        w.on_snapshot(Snapshot(values={"cavity.state": b, "cavity.bunch": bunch}, meta={}))
        self.assertTrue(w.b_apply.isEnabled())
        self.assertGreater(len(w.c_up.getData()[0]), 100)                                    # сепаратриса нарисована
        self.assertEqual(len(w.s_now.getData()[0]), 12)
        self.assertAlmostEqual(w.sp_v.value(), 8.0)
        self.assertIn("φs", w.info.text())
        self.assertIn("°", w._rows["phis_deg"][0].text(1))                                   # таблица параметров
        self.assertEqual(w._rows["circ_m"][0].text(1), "—")                                  # нет периметра — прочерк
        asked = []
        w.request_open.connect(lambda k, a: asked.append((k, a)))
        w._graph_row(w._rows["delta_max"][0])                                                 # двойной клик → график
        self.assertEqual(asked, [("graph", "cavity.delta_max|100.0|%")])
        w.sp_v.setValue(6.5); w._apply()
        msgs = link.pull()
        self.assertIn(("cavity.volt_mv", 6.5), [(m.addr, m.value) for m in msgs])
        self.assertEqual(w.sp_nb.maximum(), 1296)                                            # не больше мест h
        self.assertIn(("cavity.n_bunches", 1296.0), [(m.addr, float(m.value)) for m in msgs])
        g = GraphWindow("obs.ebpm.x:rms", ref_value=0.0, scale=1e6, units="мкм")
        g.on_snapshot(Snapshot(values={"obs.ebpm.x:rms": 2e-6}, meta={"model_time": 1.0}))
        self.assertEqual(list(g._y), [2.0]); self.assertEqual(list(g._r), [0.0])
        self.assertEqual(g.params()["ref_value"], 0.0)
        cp = ControlPanel(link)
        cp.set_targets([{"loop": "tune", "label": "тюн νx", "cur": "obs.tune:0", "tgt": "ref.tune.target:0",
                         "tgt_value": None, "scale": 1.0, "units": "", "fmt": "{:.4f}"},
                        {"loop": "fofb_x", "label": "орбита x, СКО", "cur": "obs.ebpm.x:rms", "tgt": None,
                         "tgt_value": 0.0, "scale": 1e6, "units": "мкм", "fmt": "{:.3f}"}], lambda *a: None)
        cp.update_optics({"obs.tune:0": 0.231, "ref.tune.target:0": 0.230})
        self.assertIn("0.2310", cp._opt_links["obs.tune:0"].text())
        self.assertIn("0.2300", cp._opt_links["ref.tune.target:0"].text())


@unittest.skipUnless(_engine_ext_available() and os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет собранного расширения или БД")
class TestProjectEdits(unittest.TestCase):
    """Протокол данных, этап 4: журнал правок проекта. Правка ячеек среза машины; горячая (сила) — модель
    применяет ручкой ядра и пересчитывает свою машину (= сборке из среза, ядро — бит-в-бит как пересобранное);
    холодная — пересборкой; отмена/повтор; сохранение — через рабочую копию в ревизию хранилища, конфликт по ячейке."""

    def _store(self):
        import tempfile, shutil
        from synchrotronsim.store_sqlite import SqliteStore
        tmp = tempfile.mkdtemp(prefix="ss_edits_"); self.addCleanup(shutil.rmtree, tmp, True)
        shutil.copytree(mt.TB, os.path.join(tmp, "tables"))
        st = SqliteStore(os.path.join(tmp, "store", "store.sqlite"), working=tmp)
        st.init_from_working()
        return tmp, st

    @staticmethod
    def _quad(m):
        return int(np.nonzero(m.elements.kind == "quad")[0][7])

    def test_journal_undo_redo_save_conflict(self):
        from synchrotronsim.edits import Journal, EditError
        from synchrotronsim import tableset as T
        tmp, st = self._store()
        lib, sls = st.working_slices([26])
        J = Journal(sls["26"], lib, "26")
        m0 = J.machine()
        self.assertEqual(m0.fingerprint, st.get("machine", "26").fingerprint)
        q = self._quad(m0)
        e1 = J.push(J.make(q, "mat_G", 3.25, name="Q"))
        self.assertEqual((e1.cost, e1.addr.split(".")[0], J.rebuild_needed), ("hot", "design", False))
        self.assertAlmostEqual(float(J.machine().elements.mat_G[q]), 3.25)
        e2 = J.push(J.make(q, "x", float(m0.elements.x[q]) + 1e-4, name="Q"))
        self.assertEqual((e2.cost, J.rebuild_needed), ("cold", True))
        self.assertEqual(len(e2.keys), int(m0.elements.member_count[q]))     # положение — все обмотки
        inv, send = J.undo()
        self.assertFalse(send); self.assertFalse(J.rebuild_needed)           # неприменённая холодная — просто убрана
        J.redo(); self.assertTrue(J.rebuild_needed)
        J.mark_rebuilt(); self.assertFalse(J.rebuild_needed)
        inv, send = J.undo(); self.assertTrue(J.rebuild_needed)              # применённую холодную снимет пересборка
        J.redo(); J.mark_rebuilt()
        with self.assertRaises(EditError):
            J.make(q, "device_type_id", "X")                                  # столбец не правится
        with self.assertRaises(EditError):
            J.make(q, "mat_G", "abc")
        # независимая правка в рабочей копии сохраняется, своя — уходит ревизией
        p = os.path.join(tmp, "tables", "lattice_configs.csv")
        s = T.read_sheet(p); L, i, g = s.col("lattice_id"), s.col("instance_id"), s.col("mat_G")
        other = str(m0.instances.instance_id[int(m0.elements.member_start[q + 3])])
        k = next(k for k, r in enumerate(s.rows) if r[L] == "26" and r[i] == other)
        s.rows[k][g] = "1.5"; T.write_sheet(p, s)
        refs = J.save(st, "правки из теста")
        self.assertEqual([r.kind for r in refs], ["machine"])
        self.assertEqual(J.entries, [])
        cells = sorted((c[0], c[1], c[3]) for d in st.diff("machine", "26", a=st.history("machine", "26")[0]["rev"],
                                                            b=st.head("machine", "26")) for c in d.cells)
        self.assertIn((other, "mat_G", "1.5"), cells)                         # независимая — тоже в ревизии
        self.assertIn((e1.keys[0], "mat_G", "3.25"), cells)
        self.assertEqual({r["state"] for r in st.status([26]) if r["kind"] == "machine"}, {"clean"})
        # конфликт: та же ячейка изменена и в рабочей копии, и в журнале
        e3 = J.push(J.make(q, "mat_G", 4.0))
        s = T.read_sheet(p); k2 = next(k for k, r in enumerate(s.rows) if r[L] == "26" and r[i] == e3.keys[0])
        s.rows[k2][g] = "9.0"; T.write_sheet(p, s)
        with self.assertRaises(EditError):
            J.save(st, "конфликт")

    def test_engine_hot_edit_matches_rebuild(self):
        from synchrotronsim.edits import Journal, apply_machine
        from synchrotronsim import tableset as T
        from synchrotronsim.engine import ExtRing
        from client import InProcLink
        from client.engine import EngineThread
        from control import ExperimentState, Scheduler
        import ring_cpp
        lib = T.library_slice(mt.TB.rsplit(os.sep, 1)[0]); sl = T.machine_slice(mt.TB.rsplit(os.sep, 1)[0], 26)
        sl["library"] = T.content_rev(lib)
        J = Journal(sl, lib, "26")
        m0 = J.machine()
        plant = _FakeInfinitePlant()
        plant.machine = m0
        rf = {"volt_mv": 8.0, "harmonic": 1296, "phase_deg": 165.0}
        plant.ring = ring_cpp.CppRing(machine=m0, sr=True, rf=rf, design_mev=6000.0)
        state = ExperimentState(plant.schema())
        sch = Scheduler(plant, state, dt=1.0e-3)
        eng = EngineThread(InProcLink(), sch)
        q = self._quad(m0)
        g0 = float(m0.elements.mat_G[q])
        for col, v in (("mat_G", g0 * 1.01), ("mat_Gv", g0 * 1.02)):           # реальные правки (частица не теряется)
            e = J.push(J.make(q, col, v, name="Q"))
            eng._command(e.addr, e.to_dict())
        self.assertIsNone((eng._design or {}).get("error"))
        self.assertEqual(plant.machine.fingerprint, J.machine().fingerprint)  # машина модели = журнал
        self.assertIs(sch.machine, plant.machine)
        self.assertEqual(len(eng.runner.design_edits), 2)
        plant.ring.apply_perturb()                                            # RESET: базовые правки остаются
        x0 = np.array([[1e-4, 0, 5e-5, 0, 0, 1e-3]])
        ta = np.asarray(plant.ring.track(x0, 20))
        tb = np.asarray(ExtRing(machine=J.machine(), sr=True, rf=rf).track(x0, 20))
        self.assertTrue(np.array_equal(ta, tb))                               # ручка = пересобранное кольцо
        cold = J.make(q, "x", float(m0.elements.x[q]) + 1e-3)
        eng._command(cold.addr, cold.to_dict())                               # холодная — не на ходу
        self.assertIn("пересборкой", eng._design.get("error", ""))
        self.assertTrue(np.all(np.isfinite(ta)))
        self.assertEqual(eng._design_value(f"design.{e.keys[0]}.mat_G"), float(repr(g0 * 1.01)))
        from synchrotronsim import addresses as AD
        mm = AD.meta("design.101.mat_G")
        self.assertEqual((mm.scope, mm.edit, mm.writable), ("project", "hot", True))
        self.assertEqual(AD.meta("design.101.x").edit, "cold")

    def test_cockpit_edit_flow(self):
        from types import SimpleNamespace
        try:
            os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
            from PySide6.QtWidgets import QApplication
            from client.cockpit import Cockpit
        except Exception as e:
            self.skipTest(f"нет Qt: {e}")
        import client.scene3d as s3
        from client import InProcLink
        from client.windows import InfoWindow
        from control import ExperimentState, Scheduler
        from synchrotronsim.experiment import Experiment, PlantSpec
        import ring_cpp
        app = QApplication.instance() or QApplication([])
        tmp, st = self._store()

        class _Scene:
            model = SimpleNamespace(screens=[], named=[])
            def set_geometry(self, b): self.g = b
            def fit_view(self): pass
            def update_snapshot(self, s): pass
            def animate_jaws(self): pass
            def is_interacting(self): return False
        orig = s3.build_geometry
        self.addCleanup(setattr, s3, "build_geometry", orig)

        def session(machine):
            plant = _FakeInfinitePlant()
            plant.machine = machine
            plant.ring = ring_cpp.CppRing(machine=machine, design_mev=6000.0)
            state = ExperimentState(plant.schema()); plant.reset(state)
            sch = Scheduler(plant, state, dt=1.0e-3)
            sch.experiment = Experiment(name="ed", lattice_id=26, plant=PlantSpec("tbt", {}))
            return plant, state, sch
        m0 = st.get("machine", "26")
        q = self._quad(m0)
        s3.build_geometry = lambda plant, state=None, **k: {"named": [{"name": "SP01.Q", "s_idx": q, "kind": "quad"}]}
        win = Cockpit(InProcLink(), project="unittest_tmp_cockpit", poll_ms=100000)
        win.scene = _Scene()
        win._edit_store = lambda: st
        try:
            win._attach(session(m0))
            iw = InfoWindow("SP01.Q", kind="quad", index=q)
            win.open_window(iw)
            self.assertIsNotNone(win.journal)                                 # журнал — по рабочей копии
            self.assertEqual(iw._design["mat_G"][0].text(), win.journal.cell([win.journal.edits and "" or
                                                                              win.journal.machine().instances.instance_id[int(m0.elements.member_start[q])]], "mat_G"))
            iw._design["mat_G"][1].setText("2,5")                             # запятая — тоже число
            iw._apply_design("mat_G")
            self.assertEqual(len(win.journal.entries), 1)
            self.assertEqual(iw._design["mat_G"][0].text(), "2.5")
            win._engine._drain()                                              # движок принял команду правки
            # команду мог забрать и поток движка (он тоже крутит _drain) — тогда ждём, пока правка применится
            import time
            t0 = time.time()
            while (win._plant.machine.fingerprint != win.journal.machine().fingerprint
                   and time.time() - t0 < 20.0):
                time.sleep(0.01)
            self.assertEqual(win._plant.machine.fingerprint, win.journal.machine().fingerprint)
            e = win.design_edit(q, "x", str(float(m0.elements.x[q]) + 1e-4))
            self.assertEqual(e.cost, "cold"); self.assertTrue(win.journal.rebuild_needed)
            win._edits_dialog(); app.processEvents()
            self.assertEqual(win._edits_win.inner.table.rowCount(), 2)
            self.assertTrue(win._edits_win.inner.b_rebuild.isEnabled())
            win._carry = win._detach()                                        # пересборка по машине журнала
            win._attach(session(win.journal.machine()))
            self.assertFalse(win.journal.rebuild_needed)
            self.assertTrue(all(x.applied for x in win.journal.entries))
            refs = win._save_edits("из кокпита")
            self.assertEqual([r.kind for r in refs], ["machine"])
            self.assertEqual(st.get("machine", "26", "head").fingerprint, win._plant.machine.fingerprint)
            self.assertEqual(win.journal.entries, [])
        finally:
            win._detach()
            win.close()


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")), "нет БД")
class TestNetwork(unittest.TestCase):
    """Протокол данных, этап 3: сетевой формат, сервер хранилища (токен, рабочая копия против сервера), площадка
    и её проверка, вычислитель (задание → прогон в хранилище площадки), живой сеанс кокпита по сети (NetLink:
    снимки, ручки, повтор состояния при новом сеансе). Серверы — на 127.0.0.1, порты свободные."""

    def test_wire_roundtrip(self):
        from synchrotronsim import wire
        obj = {"a": np.arange(6, dtype=np.float32).reshape(2, 3), "b": b"\x00\x01", "t": (1, 2.5, "x"),
               "f": [float("nan"), float("inf"), -float("inf"), 1e-300], "m": {1: "один", (2, 3): [4]},
               "n": None, "s": "строка", "i": np.int64(7), "z": np.array(["a", "b"], dtype=object)}
        back = wire.decode(wire.encode(obj))
        self.assertTrue(np.array_equal(back["a"], obj["a"]) and back["a"].dtype == np.float32)
        self.assertEqual((back["b"], back["t"], back["s"], back["i"], back["n"]), (b"\x00\x01", (1, 2.5, "x"), "строка", 7, None))
        self.assertTrue(np.isnan(back["f"][0]) and back["f"][1:] == [float("inf"), -float("inf"), 1e-300])
        self.assertEqual(back["m"], {1: "один", (2, 3): [4]})
        self.assertEqual(back["z"], ("a", "b"))
        with self.assertRaises(ValueError):
            wire.decode(b"XXXX" + b"\x00" * 8)

    def test_store_server_site_check_and_remote_working_copy(self):
        import tempfile, shutil, secrets
        from synchrotronsim.store_sqlite import SqliteStore
        from synchrotronsim.remote import StoreServer, RemoteStore
        from synchrotronsim.store import StoreError
        from synchrotronsim import tableset as T, Site
        srv_dir = tempfile.mkdtemp(prefix="ss_nsrv_"); cli = tempfile.mkdtemp(prefix="ss_ncli_")
        self.addCleanup(shutil.rmtree, srv_dir, True); self.addCleanup(shutil.rmtree, cli, True)
        shutil.copytree(mt.TB, os.path.join(srv_dir, "tables")); shutil.copytree(mt.TB, os.path.join(cli, "tables"))
        loc = SqliteStore(os.path.join(srv_dir, "store", "store.sqlite"), working=srv_dir)
        loc.init_from_working()
        tok = secrets.token_urlsafe(16)
        with self.assertRaises(ValueError):                                # в сеть без токена — отказ
            StoreServer(SqliteStore(loc.path), "0.0.0.0", 0, token=None)
        srv = StoreServer(SqliteStore(loc.path, working=None), "127.0.0.1", 0, token=tok).start()
        self.addCleanup(srv.server_close); self.addCleanup(srv.shutdown)
        rs = RemoteStore(srv.url, tok, working=cli, site_name="t")
        self.assertEqual(rs.get("machine", "26", "head").fingerprint, loc.get("machine", "26").fingerprint)
        self.assertEqual({r["state"] for r in rs.status()}, {"clean"})
        p = os.path.join(cli, "tables", "lattice_configs.csv")
        s = T.read_sheet(p); L, i, j = s.col("lattice_id"), s.col("instance_id"), s.col("mat_G")
        k = next(k for k, r in enumerate(s.rows) if r[L] == "26" and r[i] == "101"); s.rows[k][j] = "12.5"; T.write_sheet(p, s)
        refs = rs.commit_working(note="с клиента")
        self.assertEqual(len(refs), 1)
        self.assertEqual(loc.history("machine", "26")[-1]["note"], "с клиента")   # ревизия — на сервере
        with self.assertRaises(StoreError):
            RemoteStore(srv.url, "wrong-token").head("machine", "26")
        os.environ["SS_TOKEN_TNET"] = tok
        self.addCleanup(os.environ.pop, "SS_TOKEN_TNET", None)
        rep = Site("tnet", store_url=srv.url).check(pings=1)
        self.assertTrue(rep.ok, str(rep))
        self.assertIn("та же сборка", str(rep))
        site = Site("tnet", store_url=srv.url)
        site.publish(SqliteStore(loc.path))
        self.assertEqual(Site.from_store(rs, "tnet").store_url, srv.url)             # профиль — в хранилище

    def _fake_compute(self):
        from synchrotronsim.compute import ComputeServer
        from control import ExperimentState, Scheduler

        class _Fake(ComputeServer):
            def live_session(self, exp, machine):
                plant = _FakeInfinitePlant()
                state = ExperimentState(plant.schema())
                plant.reset(state)
                return plant, state, Scheduler(plant, state, dt=1.0e-3)
        srv = _Fake("127.0.0.1", 0, token="tok-123").start()
        self.addCleanup(srv.close)
        return srv

    def test_live_session_netlink(self):
        import time as _t
        from client.netlink import NetLink
        from synchrotronsim.experiment import Experiment, PlantSpec, RunLimits
        from synchrotronsim.documents import machine_to_bytes
        from synchrotronsim import open_db
        srv = self._fake_compute()
        nl = NetLink(srv.url, "tok-123")
        exp = Experiment(name="fake", lattice_id=2, plant=PlantSpec("tbt", {}), run=RunLimits(steps_per_cycle=1))
        hello = {"experiment": exp.to_dict(), "machine_doc": machine_to_bytes(open_db().machine(2)), "publish_every": 1}
        desc = nl.open(hello)
        self.assertEqual(desc["undulators"], ["und_01"])
        self.assertIn("ebpm.x", desc["observables"])
        nl.subscribe("obs.ebpm.x"); nl.subscribe("undulator.und_01.gap"); nl.watch("obs.ebpm.x:max")
        nl.control("run"); nl.command("undulator.und_01.gap", 9.0)

        def wait(cond, t=10.0):
            end = _t.time() + t
            while _t.time() < end:
                s = nl.poll_snapshot()
                if s is not None and cond(s):
                    return s
                _t.sleep(0.02)
            return nl.poll_snapshot()
        s = wait(lambda s: s.meta.get("cycle", 0) >= 3 and abs((s.values.get("undulator.und_01.gap") or 0) - 9.0) < 1e-9)
        self.assertGreaterEqual(s.meta["cycle"], 3)
        self.assertEqual(len(s.values["obs.ebpm.x"]), 3)
        self.assertIn("obs.ebpm.x:max", s.meta.get("watches", []))
        desc2 = nl.open(dict(hello, gaps={"und_01": (11.0, 11.0, 1.0e6)}))     # новый сеанс: состояние повторено
        s2 = wait(lambda s: s.meta.get("running") and s.meta.get("cycle", 0) >= 2 and
                  "undulator.und_01.gap" in s.values)
        self.assertTrue(s2.meta["running"])
        self.assertAlmostEqual(s2.values["undulator.und_01.gap"], 11.0)          # перенесённый зазор
        self.assertIn("obs.ebpm.x:max", s2.meta.get("watches", []))
        nl.close()
        with self.assertRaises(Exception):                                     # чужой токен
            NetLink(srv.url, "wrong").open(hello)

    def test_cockpit_remote_attach_and_rebuild(self):
        import time as _t
        from types import SimpleNamespace
        try:
            os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
            from PySide6.QtWidgets import QApplication
            from client.cockpit import Cockpit
            from client.netlink import NetLink
        except Exception as e:
            self.skipTest(f"нет Qt: {e}")
        from synchrotronsim.experiment import Experiment, PlantSpec, RunLimits
        from synchrotronsim import Site
        app = QApplication.instance() or QApplication([])
        srv = self._fake_compute()

        class _Scene:
            model = SimpleNamespace(screens=[])
            n = 0
            def set_geometry(self, b): self.n += 1; self.g = b
            def fit_view(self): pass
            def update_snapshot(self, s): pass
            def animate_jaws(self): pass
            def is_interacting(self): return False
        os.environ["SS_TOKEN_TLIVE"] = "tok-123"
        self.addCleanup(os.environ.pop, "SS_TOKEN_TLIVE", None)
        site = Site("tlive", compute_url=srv.url)
        nl = NetLink(site.compute_url, site.token())
        win = Cockpit(nl, project="unittest_tmp_cockpit", poll_ms=100000, site=site)
        win.scene = _Scene()
        win._opts.update(publish_every=1)

        def wait(cond, t=20.0):
            end = _t.time() + t
            while _t.time() < end:
                app.processEvents()
                if cond():
                    return True
                _t.sleep(0.02)
            return False
        try:
            self.assertTrue(win.remote)
            win.build(Experiment(name="r1", lattice_id=2, plant=PlantSpec("tbt", {}), run=RunLimits(steps_per_cycle=1)))
            self.assertTrue(wait(lambda: win._ready), win.statusBar().currentMessage())
            self.assertIsNone(win._engine)                                    # движок — на вычислителе
            self.assertEqual(win.experiment.name, "r1")
            self.assertIn("вычислитель", win.statusBar().currentMessage())
            nl.watch("obs.ebpm.x:max"); nl.control("run"); nl.command("undulator.und_01.gap", 9.0)
            self.assertTrue(wait(lambda: (nl.poll_snapshot() is not None and
                                          abs((nl.poll_snapshot().values.get("undulator.und_01.gap") or 0) - 9.0) < 1e-9)))
            cur = win.current_experiment()
            self.assertEqual([w.addr for w in cur.record], ["obs.ebpm.x:max"])
            win.rebuild(Experiment(name="r2", lattice_id=2, plant=PlantSpec("tbt", {}), run=RunLimits(steps_per_cycle=1)))
            self.assertTrue(wait(lambda: win._ready and win.experiment.name == "r2"))
            self.assertTrue(wait(lambda: (nl.poll_snapshot() is not None and nl.poll_snapshot().meta.get("running") and
                                          abs((nl.poll_snapshot().values.get("undulator.und_01.gap") or 0) - 9.0) < 1e-9)))
            self.assertIn("obs.ebpm.x:max", nl.poll_snapshot().meta.get("watches", []))
            self.assertEqual(win.scene.n, 2)
        finally:
            win._detach()
            win.close()


@unittest.skipUnless(_engine_ext_available() and os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет собранного расширения или БД")
class TestModelFromDocuments(unittest.TestCase):
    """Критерий этапа 1 протокола данных: документы опыта и машины загружены заранее — дальше пакетный прогон,
    сборка и шаги кокпита, экраны (ондулятор и линейка диполей) и сцена НЕ открывают ни одной таблицы. Паспорт
    прогона ссылается на машину с ревизией; пакет опыта считается без БД."""

    ALLOW = ("workspace/results/", "workspace/store/", "workspace/runs/", "workspace/fields_bin/")

    def _guard(self):
        import builtins, io as _io
        root = os.path.dirname(os.path.abspath(mt.__file__))
        seen = []
        o_open, o_io = builtins.open, _io.open

        def h(file, mode="r", *a, **k):
            if isinstance(file, (str, os.PathLike)):
                ap = os.path.abspath(os.fspath(file))
                if ap.lower().startswith(root.lower()) and not ap.endswith((".py", ".pyc", ".pyd")):
                    rel = os.path.relpath(ap, root).replace("\\", "/")
                    if not rel.startswith(self.ALLOW):
                        seen.append(rel)
            return o_open(file, mode, *a, **k)
        builtins.open = h; _io.open = h

        def restore():
            builtins.open = o_open; _io.open = o_io
        return seen, restore

    def test_compute_path_opens_no_tables(self):
        import tempfile, shutil
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(mt.__file__)), "undulators"))
        from synchrotronsim.experiment import Experiment
        from synchrotronsim.simulation import Simulation, build_session
        from synchrotronsim.store import open_store
        from client.cockpit import cockpit_experiment
        from client import InProcLink
        from client.engine import EngineThread
        from client.scene3d import build_geometry
        import screen_analysis as sa
        import control.recorders, control.tbt_plant  # noqa: F401 — импорты до проверки
        tmp = tempfile.mkdtemp(prefix="ss_noread_"); self.addCleanup(shutil.rmtree, tmp, True)
        os.makedirs(os.path.join(tmp, "tables"))
        exp = Experiment.from_fb(3, smoke=True)
        exp.run.steps = 9
        m = open_store().machine(exp.lattice_id)
        ce, _ = cockpit_experiment(optics=False, nsl_dev=None)
        bend_sid = sa.bend_line_screens(m)[0]["sid"]
        seen, restore = self._guard()
        try:
            run = Simulation(exp, root=tmp, legacy_fb=False, machine=m, progress=None).run()
            S = build_session(ce, machine=m)
            for _ in range(2):
                S.sch.step()
            eng = EngineThread(InProcLink(), S.sch)
            g = build_geometry(S.plant, S.state)
            und_sid = next(x["sid"] for x in g["screens"] if x["kind"] == "undulator")
            res = {(sid, q): eng._compute_screen(f"screen.{sid}", {"res": 21, "quantity": q})
                   for sid in (und_sid, bend_sid) for q in ("flux", "power")}
            S.close()
        finally:
            restore()
        self.assertEqual(seen, [], f"модель открыла таблицы: {sorted(set(seen))}")
        self.assertTrue(all(not r.get("error") and r.get("heatmap") for r in res.values()),
                        {k: r.get("error") for k, r in res.items()})
        ref = run.manifest["machine"]["ref"]
        self.assertEqual(ref, f"machine:26@{m.fingerprint}")                  # паспорт: машина с ревизией
        self.assertTrue(os.path.exists(os.path.join(tmp, "store", "machine", "26", f"{m.fingerprint}.ssd")))
        self.assertEqual(und_sid, "SCR_und_01")                               # экраны — из документа машины 26

    def test_bundle_runs_without_db_and_rev_mismatch_rejected(self):
        import tempfile, shutil, dataclasses
        from synchrotronsim.experiment import Experiment
        from synchrotronsim.simulation import build_session, resolve_machine
        tmp = tempfile.mkdtemp(prefix="ss_bundle2_"); self.addCleanup(shutil.rmtree, tmp, True)
        e = Experiment.cockpit(lattice=26, settle_turns=20)
        p = e.save_bundle(os.path.join(tmp, "b.zip"))
        e2, m = Experiment.open_bundle(p)
        self.assertEqual(e2.to_dict(), e.to_dict())
        self.assertTrue(m.source.startswith("document:"))
        seen, restore = self._guard()
        try:
            S = build_session(e2, machine=m)
            S.sch.step()
            S.close()
        finally:
            restore()
        self.assertEqual(seen, [], f"пакет: модель открыла таблицы: {sorted(set(seen))}")
        with self.assertRaises(ValueError):                                   # опыт на другой ревизии
            resolve_machine(dataclasses.replace(e2, machine_rev="0123456789ab"), machine=m)
        with self.assertRaises(ValueError):                                   # опыт на другой решётке
            resolve_machine(dataclasses.replace(e2, lattice_id=27), machine=m)


@unittest.skipUnless(_engine_ext_available() and os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                     "нет собранного расширения или БД")
class TestParallelColumnsAndClosedOrbit(unittest.TestCase):
    """Шаг 6: замкнутая орбита останавливается у шума округления (floor); копии кольца (`CppRing.clone`,
    потоки на кольцо) и параллельные столбцы отклика — бит-в-бит как последовательно."""

    LAT, MEV = 2, 3000.0                                    # Сибирь — маленькая решётка, быстро

    def _ring(self, **kw):
        import ring_cpp as rc
        r = rc.CppRing(lattice=self.LAT, design_mev=self.MEV, nsl=5, **kw)
        self.addCleanup(r.close)
        return r

    def test_closed_orbit_stops_at_noise_floor(self):
        """СИЛА-26 (4882 магнита): шум округления орбиты ~1e-12 м — прежний критерий tol=1e-13 недостижим, Ньютон
        шёл все 10 итераций; с floor — 4–5, то же решение в пределах шума."""
        import ring_analysis as ra
        import ring_cpp as rc
        r = rc.CppRing(lattice=26, design_mev=6000.0, nsl=5)
        self.addCleanup(r.close)
        kk = [j for j, k in enumerate(r.kinds) if k == "kicker"][:1]
        r.apply_perturb(kicks=[(kk[0], 2e-6)])
        calls = {"n": 0}
        orig = r.track

        def counted(*a, **k):
            calls["n"] += 1
            return orig(*a, **k)
        r.track = counted
        co = ra.closed_orbit(r, dims=4)
        n_new = calls["n"]; calls["n"] = 0
        co_old = ra.closed_orbit(r, dims=4, floor=0.0)           # прежнее поведение: все max_iter итераций
        self.assertEqual(calls["n"], 10)
        self.assertLess(n_new, 10)
        r.track = orig
        res = np.max(np.abs(r.track([co])[0][:4] - co[:4]))
        self.assertLess(res, ra.CO_FLOOR * 10)                   # замкнута до шума
        self.assertLess(np.max(np.abs(co - co_old)), 1e-10)      # то же решение (в пределах шума)

    def test_clone_and_threads(self):
        r = self._ring()
        q = [j for j, k in enumerate(r.kinds) if k == "quad"]
        r.apply_perturb(dks=[(q[0], 1e-3)])
        c = r.clone().set_threads(2)
        self.addCleanup(c.close)
        st = np.zeros((3, 6)); st[:, 0] = [1e-4, 0, -1e-4]
        a = r.track_tbt(st, 3)
        self.assertTrue(np.array_equal(c.track_tbt(st, 3).view(np.uint64), a.view(np.uint64)))   # то же состояние
        c.apply_perturb()                                        # RESET копии не трогает оригинал
        self.assertFalse(np.array_equal(c.track_tbt(st, 3), a))
        self.assertTrue(np.array_equal(r.track_tbt(st, 3).view(np.uint64), a.view(np.uint64)))
        self.assertEqual(c._be.x._r.threads, 2)

    def test_parallel_response_bitwise_equals_serial(self):
        from control import response as resp
        import orbit_correct as oc
        r = self._ring()
        kick = [j for j, k in enumerate(r.kinds) if k in ("kicker", "quad")][:6]
        mon = np.arange(r.n_mag + 1)
        applier = lambda ring, j, eps: ring.apply_perturb(kicks=[(j, eps)])
        reader = lambda o, orb: orb[mon, 0]
        R1 = resp.build_response(r, kick, ["x"], applier, reader, workers=1)["x"]
        R4 = resp.build_response(r, kick, ["x"], applier, reader, workers=4)["x"]
        self.assertTrue(np.array_equal(R1.view(np.uint64), R4.view(np.uint64)))
        os.environ["SS_RESP_WORKERS"] = "1"
        try:
            m1 = oc.response_matrix(r, corr=kick[:3])
        finally:
            os.environ.pop("SS_RESP_WORKERS", None)
        m3 = oc.response_matrix(r, corr=kick[:3])                # авто: параллельно
        for k in ("Rx", "Ry"):
            self.assertTrue(np.array_equal(m1[k].view(np.uint64), m3[k].view(np.uint64)), k)


class TestSliceConvergence(unittest.TestCase):
    """Шаг 6: инструмент сходимости срезов — смена срезов элемента на лету (= сборка с nsl_dev, бит-в-бит) и
    жадный подбор по допуску (уложиться при наименьшей цене элементы × срезы)."""

    def test_recommend_greedy_meets_tolerance_cheaply(self):
        from synchrotronsim.convergence import recommend
        cand = [1, 2, 4, 8]
        # тип A: много элементов, ошибка ∝ 1/n⁴; тип B: мало элементов, крупная ошибка
        errs = {"A": {n: (1e-3 / n ** 4, 0.0, 1e-7 / n ** 4) for n in cand},
                "B": {n: (8e-3 / n ** 4, 0.0, 8e-7 / n ** 4) for n in cand}}
        S = {"ref": 40, "candidates": cand, "errors": errs, "count": {"A": 1000, "B": 10}}
        rec = recommend(S, tol_nu=1e-3, tol_map=1e-6)
        tot = sum(max(errs[d][rec[d]][0], errs[d][rec[d]][1]) for d in rec)
        self.assertLessEqual(tot, 1e-3)
        self.assertGreater(rec["B"], rec["A"])                         # дешёвый тип поднимается первым
        self.assertEqual(recommend(S, tol_nu=1.0, tol_map=1.0), {"A": 1, "B": 1})   # допуск широк — минимум
        # немонотонная кривая (как QF8D: карта на 2 срезах хуже, чем на 1) не должна застревать на 1 срезе
        errs["C"] = {1: (0.4, 0.0, 3.7e-4), 2: (0.2, 0.0, 9.5e-4), 4: (1e-2, 0.0, 7e-5), 8: (7e-4, 0.0, 4e-6)}
        S["count"]["C"] = 40
        rec = recommend(S, tol_nu=1e-3, tol_map=1e-5)
        self.assertGreaterEqual(rec["C"], 8)

    @unittest.skipUnless(_engine_ext_available() and os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                         "нет расширения или БД")
    def test_set_nsl_equals_nsl_dev_build(self):
        from synchrotronsim.engine import ExtRing
        a = ExtRing(lattice=2, design_mev=3000.0, nsl=10)
        dev = next(nm for nm, k in zip(a.names, a.kinds) if k in ("dipole", "quad"))
        idx = [j for j, nm in enumerate(a.names) if nm == dev]
        a._r.set_nsl(idx, 3)
        b = ExtRing(lattice=2, design_mev=3000.0, nsl=10, nsl_dev={dev: 3})
        st = np.zeros((2, 6)); st[:, 0] = [1e-3, -5e-4]
        self.assertTrue(np.array_equal(a.track(st, 2).view(np.uint64), b.track(st, 2).view(np.uint64)))
        a._r.set_nsl(idx, 10)                                         # вернуть — снова как исходное
        c0 = ExtRing(lattice=2, design_mev=3000.0, nsl=10)
        self.assertTrue(np.array_equal(a.track(st, 2).view(np.uint64), c0.track(st, 2).view(np.uint64)))

    @unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")), "нет БД")
    def test_cockpit_default_slices_config(self):
        """Кокпит по умолчанию берёт набор срезов из workspace/configs/slices_<lat>.json (tight для реш. 26);
        нет конфига — как раньше (None); другой отпечаток машины — предупреждение в пояснении."""
        import json, tempfile, shutil
        from synchrotronsim import convergence as cv
        if os.path.exists(cv.config_path(26)):
            d, note = cv.cockpit_slices(26)
            self.assertGreater(len(d), 50); self.assertIn("tight", note)
            self.assertEqual(d.get("und_UPM"), 1)                        # полюса ИД — 1 срез
        self.assertEqual(cv.cockpit_slices(9999)[0], None)
        tmp = tempfile.mkdtemp(prefix="ss_slices_"); self.addCleanup(shutil.rmtree, tmp, True)
        fake = os.path.join(tmp, "slices_3.json")
        with open(fake, "w", encoding="utf-8") as f:
            json.dump({"preset": "tight", "tol_nu": 1e-4, "fingerprint": "0" * 64, "nsl_dev": {"X": 3}}, f)
        orig = cv.config_path
        cv.config_path = lambda lattice, root=None: fake
        try:
            d, note = cv.cockpit_slices(3)
        finally:
            cv.config_path = orig
        self.assertEqual(d, {"X": 3}); self.assertIn("решётка изменилась", note)


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")), "нет БД")
class TestGirdersAndBootstrap(unittest.TestCase):
    """Опыт APS-U (co_existence.py): опоры (концы случайно, магниты по прямой), многомодульные магниты одним
    телом, исключённые экземпляры (полюса ИД); подъём секступолей при наладке (set_base + sext_ramp)."""

    @classmethod
    def setUpClass(cls):
        import errors as E
        cls.E = E
        groups = E.load_groups(26)
        cls.skip = set().union(*[g["insts"] for g in groups]) if groups else set()
        cls.G = E.girders_by_gap(26, 0.3, cls.skip)
        cls.B = E.magnet_bodies(26, 1e-3, cls.skip)

    def _ws(self, tol, **kw):
        import tempfile, shutil
        d = tempfile.mkdtemp(prefix="ss_gird_"); self.addCleanup(shutil.rmtree, d, True)
        self.E.perturbed_workspace(26, 7, tol, d, 2.0, **kw)
        return d

    @staticmethod
    def _rows(path):
        import csv as _csv
        rows = list(_csv.reader(open(path, encoding="utf-8-sig"), delimiter=";"))
        ci = {c: i for i, c in enumerate(rows[0])}
        return ci, {r[ci["instance_id"]]: r for r in rows[1:] if r and r[ci["lattice_id"]] == "26"}

    def test_layout(self):
        """Реш. 26: 5 опор на ячейку при разрыве 0,3 м (+ особые промежутки), все магниты вне ИД — на опорах;
        тела — цепочки модулей одного вида (DL ×5, DQ2C ×2, SBM ×2)."""
        self.assertTrue(195 <= len(self.G) <= 215, len(self.G))
        members = [i for g in self.G for i in g]
        self.assertEqual(len(members), len(set(members)))
        self.assertFalse(set(members) & self.skip)
        self.assertTrue(all(2 <= len(b) <= 5 for b in self.B))
        self.assertGreaterEqual(sum(len(b) == 5 for b in self.B), 2 * 39)

    def test_girder_line_and_bitwise_default(self):
        """Сдвиги магнитов опоры лежат на прямой между концами (истина girders_truth.csv), наклон оси — (Δконцов)/L;
        без опор/тел/skip — прежний розыгрыш бит-в-бит (ошибки элементов не зависят от опор)."""
        import csv as _csv, filecmp
        tol = {"girder": {"dx": 100e-6, "dy": 100e-6}}
        d = self._ws(tol, girders=self.G)
        ci, r0 = self._rows(os.path.join(mt.TB, "lattice_configs.csv"))
        _, r1 = self._rows(os.path.join(d, "tables", "lattice_configs.csv"))
        gt = list(_csv.DictReader(open(os.path.join(d, "tables", "girders_truth.csv"), encoding="utf-8"), delimiter=";"))
        g = max(range(len(self.G)), key=lambda k: len(self.G[k]))           # самая длинная опора
        t = gt[g]; L = float(t["length_m"])
        xs, sh = [], []
        for i in self.G[g]:
            ax, u, v = mt.frame(*(float(r0[i][ci[k]] or 0) for k in ("yaw", "pitch", "roll")))
            dd = np.array([float(r1[i][ci[k]]) - float(r0[i][ci[k]]) for k in "xyz"])
            sh.append((dd @ u, dd @ v))
            a1, _, _ = mt.frame(*(float(r1[i][ci[k]] or 0) for k in ("yaw", "pitch", "roll")))
            self.assertAlmostEqual(float(a1 @ u), (float(t["dx_dn"]) - float(t["dx_up"])) / L, delta=1e-9)
            self.assertAlmostEqual(float(a1 @ v), (float(t["dy_dn"]) - float(t["dy_up"])) / L, delta=1e-9)
        sh = np.array(sh)
        for k, (a, b) in enumerate((("dx_up", "dx_dn"), ("dy_up", "dy_dn"))):
            lo, hi = sorted((float(t[a]), float(t[b])))
            self.assertTrue(np.all((sh[:, k] >= lo - 1e-9) & (sh[:, k] <= hi + 1e-9)))   # между концами
        tol_e = {"quad": {"dx": 30e-6, "dy": 30e-6, "droll": 0.4e-3, "field_pct": 0.1}}
        a = self._ws(tol_e)
        b = self._ws(dict(tol_e, girder={"dx": 100e-6, "dy": 100e-6}), girders=self.G)
        with open(os.path.join(a, "tables", "errors_truth.csv"), encoding="utf-8") as fa:
            ta = list(_csv.reader(fa, delimiter=";"))
        with open(os.path.join(b, "tables", "errors_truth.csv"), encoding="utf-8") as fb:
            tb = list(_csv.reader(fb, delimiter=";"))
        self.assertEqual(ta, tb)                                             # отдельный поток RNG опор

    def test_bodies_share_draw_and_skip(self):
        import csv as _csv
        tol = {"dipole": {"dx": 30e-6, "dy": 30e-6, "droll": 0.4e-3, "field_pct": 0.1}}
        d = self._ws(tol, bodies=self.B, skip=self.skip)
        tr = list(_csv.DictReader(open(os.path.join(d, "tables", "errors_truth.csv"), encoding="utf-8"), delimiter=";"))
        _, rows = self._rows(os.path.join(mt.TB, "lattice_configs.csv"))
        order = list(rows)                                                   # instance_id в порядке кольца
        pos = {i: k for k, i in enumerate(order)}
        for b in self.B[:20]:
            vals = {tuple(tr[pos[i]][c] for c in ("dx", "dy", "droll", "field")) for i in b}
            self.assertEqual(len(vals), 1, b)
        und = [pos[i] for i in self.skip]
        self.assertTrue(all(float(tr[k]["dx"]) == 0 and float(tr[k]["field"]) == 0 for k in und))

    def test_overlay_cache_bounded(self):
        """Кэш БД для возмущённых машин ограничен: у каждой машины своя временная папка, и безразмерный кэш по
        пути рос на ~25 МБ на машину (ансамбль 1500 машин исчерпал ОЗУ, 2026-11-26). Основной кэш — прежний."""
        from synchrotronsim.db import Repository
        for k in range(Repository.OV_MACHINES_MAX + 3):
            d = self._ws({"quad": {"dx": 1e-6}})
            m = Repository(overlay=d).machine(26)
            self.assertIs(Repository(overlay=d).machine(26), m)                # повтор той же папки — из кэша
        self.assertLessEqual(len(Repository._ov_machines), Repository.OV_MACHINES_MAX)
        self.assertLessEqual(len(Repository._ov_cache), Repository.OV_TABLES_MAX)
        self.assertTrue(all(k[1] is None for k in Repository._machines))       # overlay не попадает в основной

    def _ideal_tight(self):
        import co_existence as cx, facility_report as frep
        from synchrotronsim.convergence import cockpit_slices
        inf = dict(frep.info_of(26)); inf["_id"] = 26
        r = cx.ring_of(inf, 8, cockpit_slices(26)[0]); self.addCleanup(r.close)
        r.set_threads(0)
        return r

    def test_loco_orm_matches_closed_orbit_differences(self):
        """ORM из матриц переноса (loco.orm: строка j = выход элемента j, кик корректора в его центре) совпадает
        с разностями замкнутых орбит с малым киком — на машине с возмущённой оптикой и ненулевой орбитой."""
        import loco, orbit_correct as oc, ring_analysis as ra
        r = self._ideal_tight()
        q = [j for j, k in enumerate(r.kinds) if k == "quad"]
        kk = oc.corrector_indices(r)
        r.set_base([("DK", q[5], 0.02), ("DSK", q[9], 0.01), ("KICK", kk[3], 2e-5), ("VKICK", kk[40], -1e-5)])
        co = ra.closed_orbit(r, dims=4)
        sel = loco.setup(r, corr_step=40)
        O = loco.orm(r, co, sel["corr"], sel["rows"], sel["lengths"])
        TH = 1e-6
        base = list(r._perturb)

        def orbit_with(c, pl, th):                           # пробный кик ПОВЕРХ базовых (KICK задаёт, не прибавляет)
            cmd = "KICK" if pl == "x" else "VKICK"
            th0 = sum(v for cm, j, v in base if cm == cmd and j == c)
            r.set_base([p for p in base if not (p[0] == cmd and p[1] == c)] + [(cmd, c, th0 + th)])
            c1 = oc._closed_orbit_seeded(r, co[:4])
            return r.track_elements([c1])[0][sel["rows"]]
        for j, c in enumerate(sel["corr"][:2]):
            for pl, blk in (("x", ("xx", "xy")), ("y", ("yx", "yy"))):
                # центральная разность: квадратичный член (орбита в секступолях ∝ θ²) сокращается — он даёт
                # перекрёстным блокам ошибку ~6 % при одностороннем кике 1e-6
                d = (orbit_with(c, pl, TH) - orbit_with(c, pl, -TH)) / (2 * TH)
                for b, col_ in zip(blk, (0, 2)):
                    ref = d[:, col_]
                    if np.linalg.norm(ref) > 1e-3:
                        self.assertLess(np.linalg.norm(O[b][:, j] - ref) / np.linalg.norm(ref), 5e-3, (c, pl, b))
            r.set_base(base)

    def test_loco_recovers_injected_gradients(self):
        """Внесённые ошибки градиента трёх квадруполей LOCO находит и компенсирует: Δk₁ ≈ −внесённое,
        невязка ORM падает на порядки."""
        import tempfile, shutil
        import loco, orbit_correct as oc, ring_analysis as ra
        r = self._ideal_tight()
        resp = oc.cached_response_matrix(r, 26)
        sel = loco.setup(r, corr_step=10)
        sel["quads"] = sel["quads"][:30]; sel["k1"] = sel["k1"][:30]; sel["skews"] = []
        d = tempfile.mkdtemp(prefix="ss_loco_"); self.addCleanup(shutil.rmtree, d, True)
        jd = loco.jacobians(r, sel, 26, cache_dir=d)
        inj = {sel["quads"][4]: 0.01 * sel["k1"][4], sel["quads"][11]: -0.008 * sel["k1"][11],
               sel["quads"][23]: 0.012 * sel["k1"][23]}
        r.set_base([("DK", j, v) for j, v in inj.items()])
        co = ra.closed_orbit(r, dims=4)
        z = np.zeros(len(resp["corr"]))
        lr = loco.correct(r, resp, jd, z, z, co, iters=2, rcond_q=1e-4, skew=False)
        self.assertIsNotNone(lr["co"])
        got = dict(zip(sel["quads"], lr["dk"]))
        for j, v in inj.items():
            self.assertAlmostEqual(got[j] / v, -1.0, delta=0.05)
        self.assertLess(lr["rel_m"][-1], 0.02 * lr["rel_m"][0])

    def test_track_from_element_bitwise(self):
        """Старт с выхода элемента k (CppRing.track_tbt_from: остаток оборота + обороты) продолжает обычный трек
        бит-в-бит — без ВЧ и с ВЧ и излучением (ВЧ в конце пролёта остаётся у плоскости)."""
        import ring_cpp
        from synchrotronsim.convergence import cockpit_slices
        z = np.array([[3e-4, 1e-5, -2e-4, 2e-6, 0.0, 2e-3], [-1e-4, 0.0, 1e-4, 0.0, 0.0, -1e-3]])
        for extra in ({}, dict(rf=dict(volt_mv=8.0, harmonic=1296, phase_deg=165.0), sr=True)):
            r = ring_cpp.CppRing(lattice=26, design_mev=6000.0, nsl=8, order=4,
                                 nsl_dev=dict(cockpit_slices(26)[0]), **extra)
            self.addCleanup(r.close)
            r.set_threads(0)
            full = r.track_tbt(z, 3)
            el = r.track_elements(z)
            for k in (0, 627, r.n_mag - 1):
                tr = r.track_tbt_from(el[:, k, :], k, 2, t0=0.0)
                self.assertTrue(np.array_equal(tr[:, 1:4].view(np.uint64), full[:, 1:4].view(np.uint64)), (k, extra))

    @unittest.skipUnless(os.path.exists(r"C:\Program Files\APS\Elegant x64\touschekLifetime.exe"), "нет elegant")
    def test_touschek_matches_elegant(self):
        """touschek.py (Пивински) = elegant touschekLifetime на оптике реш. 26 и переменном аксептансе (≤ 1e-5)."""
        import subprocess, tempfile, shutil, re, struct
        import ring_analysis as ra, touschek as T
        r = self._ideal_tight()
        tw = ra.twiss(r)
        s = np.asarray(tw["s"]); n = s.size
        opt = {k: np.asarray(tw[k]) for k in ("betax", "alphax", "etax", "etaxp", "betay", "alphay", "etay", "etayp")}
        b = T.beam(6000.0, 42e-12, 4.2e-12, 1.0e-3, 2.77e-3, 2.311e10)
        w = np.abs(opt["etax"]) / np.abs(opt["etax"]).max()
        dp, dn = 0.03 - 0.01 * w, -(0.025 - 0.008 * w)
        mine = T.lifetime(s, *T.local_rates(opt, b, dp, dn)) / 3600
        d = tempfile.mkdtemp(prefix="ss_tl_"); self.addCleanup(shutil.rmtree, d, True)
        d = d.replace("\\", "/")                                   # SDDS-парсер аргументов ест «\»

        def sdds(path, params, cols, data):
            with open(path, "w", encoding="ascii") as f:
                f.write("SDDS1\n")
                for nm in params:
                    f.write(f"&parameter name={nm}, type=double, &end\n")
                for nm, ty in cols:
                    f.write(f"&column name={nm}, type={ty}, &end\n")
                f.write("&data mode=ascii, &end\n")
                for nm in params:
                    f.write(f"{float(params[nm]):.17g}\n")         # не repr: у numpy 2 он «np.float64(…)»
                f.write(f"{n}\n")
                for i in range(n):
                    f.write(" ".join(f"{float(data[nm][i]):.17g}" if ty == "double" else str(data[nm][i])
                                     for nm, ty in cols) + "\n")
        names = [f"E{i}" for i in range(n)]
        sdds(d + "/r.twi", dict(pCentral=float(np.sqrt(b["bg2"])), taux=1.0, tauy=1.0, ex0=b["ex"], Sdelta0=b["sp"]),
             [("s", "double")] + [(k, "double") for k in opt] + [("ElementName", "string"), ("ElementType", "string"),
                                                                 ("ElementOccurence", "long")],
             dict(s=s, **opt, ElementName=names, ElementType=["MARK"] * n, ElementOccurence=[1] * n))
        sdds(d + "/r.mmap", {}, [("s", "double"), ("deltaPositive", "double"), ("deltaNegative", "double"),
                                 ("ElementName", "string")], dict(s=s, deltaPositive=dp, deltaNegative=dn, ElementName=names))
        exe = r"C:\Program Files\APS\Elegant x64\touschekLifetime.exe"
        g = lambda v: f"{float(v):.17g}"
        p = subprocess.run([exe, d + "/r.tl", f"-twiss={d}/r.twi", f"-aperture={d}/r.mmap", f"-particles={g(b['N'])}",
                            f"-emityInput={g(b['ey'])}", f"-emitInput={g(b['ex'])}", f"-deltaInput={g(b['sp'])}",
                            f"-length={g(b['ss'] * 1e3)}", "-ignoreMismatch=silently"], capture_output=True, text=True,
                           timeout=600)
        self.assertEqual(p.returncode, 0, p.stdout + p.stderr)
        raw = open(d + "/r.tl", "rb").read()
        end = raw.index(b"\n", raw.index(b"&data")) + 1
        pos = end + 4; ref = None
        for m in re.finditer(r"&parameter\s+(.*?)&end", raw[:end].decode("latin-1"), re.S):
            body = m.group(1)
            if "fixed_value" in body:
                continue
            nm = re.search(r"name=([^,\s]+)", body).group(1); ty = re.search(r"type=([^,\s]+)", body).group(1)
            if ty == "double":
                v = struct.unpack_from("<d", raw, pos)[0]; pos += 8
            elif ty == "string":
                ln = struct.unpack_from("<i", raw, pos)[0]; pos += 4 + ln; v = None
            else:
                pos += 4; v = None
            if nm == "tLifetime":
                ref = v
        self.assertIsNotNone(ref)
        self.assertAlmostEqual(mine / ref, 1.0, delta=1e-5)

    def test_lma_track_boundary(self):
        """Аксептанс трекингом (touschek.lma_track): δ+ > 0 > δ−, в пределах сетки; на найденной границе частица
        выживает, на шаг мелкой сетки дальше — нет (граница — последний выживший до первой потери)."""
        import ring_cpp, ring_analysis as ra, touschek as T
        from synchrotronsim.convergence import cockpit_slices
        r = ring_cpp.CppRing(lattice=26, design_mev=6000.0, nsl=8, order=4, nsl_dev=dict(cockpit_slices(26)[0]),
                             rf=dict(volt_mv=8.0, harmonic=1296, phase_deg=165.0), sr=True)
        self.addCleanup(r.close)
        r.set_threads(0)
        co6 = ra.closed_orbit(r, dims=6)
        rows = np.array([10, 30])
        turns, dmax, coarse, fine = 64, 0.09, 6, 3
        dp, dn = T.lma_track(r, rows, co6, turns=turns, dmax=dmax, coarse=coarse, fine=fine)
        self.assertTrue(np.all(dp > 0) and np.all(dn < 0) and np.all(dp <= dmax) and np.all(-dn <= dmax))
        el = r.track_elements([co6])[0]
        grid = np.linspace(dmax / coarse, dmax, coarse)

        def alive(k, d):
            st = np.tile(el[k], (1, 1)); st[0, 5] += d
            return bool(np.all(np.isfinite(r.track_tbt_from(st, int(k), turns, t0=float(co6[4]))[0, -1, :])))
        for i, k in enumerate(rows):
            for d, sgn in ((dp[i], 1), (dn[i], -1)):
                if abs(d) >= dmax:
                    continue
                # та же сетка, что в lma_track (бит-в-бит — у границы выживание хаотично)
                hi = grid[np.searchsorted(grid, abs(d), side="right")]
                lo = grid[np.searchsorted(grid, abs(d), side="right") - 1] if abs(d) >= grid[0] else 0.0
                cand = np.r_[np.linspace(lo, hi, fine + 2)[1:-1], hi]
                nxt = cand[cand > abs(d)][0]
                self.assertTrue(alive(k, d), (k, d))
                self.assertFalse(alive(k, sgn * nxt), (k, d, nxt))

    def test_lma_linear_limits(self):
        """Линейный аксептанс: где H = 0 (нет дисперсии) — предел ВЧ; иначе a·√(γ_ref/H) и не больше δ_RF."""
        import touschek as T
        opt = dict(betax=np.array([5.0, 5.0, 2.0]), alphax=np.array([0.0, 0.0, 1.0]),
                   etax=np.array([0.0, 0.1, 0.02]), etaxp=np.array([0.0, 0.0, 0.01]))
        dp, dn = T.lma_linear(opt, (3e-3, 2e-3), ref_row=0, delta_rf=0.08)
        self.assertEqual(dp[0], 0.08)
        H1 = (1 / 5.0) * 0.1 ** 2                                            # → 2e-3·√(0,2/H) = 2 %
        self.assertAlmostEqual(dp[1], 2e-3 * np.sqrt((1 / 5.0) / H1), places=12)
        self.assertTrue(np.all(dp <= 0.08) and np.array_equal(dp, dn))

    def test_set_base_and_sext_ramp(self):
        """Базовые DK2 переживают apply_perturb (кики коррекции); подъём секступолей с нуля возвращает орбиту
        машины с ошибками APS-U ×0,2 и снимает базовые возмущения на полной силе."""
        import tempfile, shutil
        import co_existence as cx, orbit_correct as oc, facility_report as frep
        from synchrotronsim.convergence import cockpit_slices
        inf = dict(frep.info_of(26)); inf["_id"] = 26
        nd, _ = cockpit_slices(26)
        ideal = cx.ring_of(inf, 8, nd); self.addCleanup(ideal.close)
        sx = [j for j, k in enumerate(ideal.kinds) if k == "sext"]
        k20 = float(ideal.mags[sx[0]].k2)
        ideal.set_base([("DK2", sx[0], -k20)])
        kk = oc.corrector_indices(ideal)
        ideal.apply_perturb(kicks=[(kk[0], 1e-6)])
        self.assertAlmostEqual(float(ideal.mags[sx[0]].k2), 0.0, places=9)  # база пережила apply_perturb
        ideal.set_base([])
        self.assertAlmostEqual(float(ideal.mags[sx[0]].k2), k20, places=9)
        resp = oc.cached_response_matrix(ideal, 26)
        tol = cx.scale(self.E.load_tolerances(os.path.join(mt.TB, "element_errors_apsu.csv")), 0.2)
        d = tempfile.mkdtemp(prefix="ss_ramp_"); self.addCleanup(shutil.rmtree, d, True)
        self.E.perturbed_workspace(26, 20000, tol, d, 2.0, girders=self.G, bodies=self.B, skip=self.skip)
        r = cx.ring_of(inf, 8, nd, d); self.addCleanup(r.close)
        nonlin = [("DK2", j, float(ideal.mags[j].k2)) for j in sx]
        res = oc.sext_ramp(r, resp, 0.012, nonlin, steps=(0.0, 0.5, 1.0))
        self.assertIsNotNone(res["co"]); self.assertEqual(res["step"], 1.0)
        self.assertEqual([p for p in r._perturb if p[0] == "DK2"], [])
        fin = r.track([res["co"]])[0][:4]
        self.assertLess(np.max(np.abs(fin - res["co"][:4])), 1e-9)
        orb = r.track_elements([res["co"]])[0]
        self.assertLess(oc.rms(orb[resp["bpm"], 0]), 2e-4)                  # орбита выправлена до ~0,1 мм

    def test_element_shifts_match_truth(self):
        """errors.element_shifts — полный сдвиг центра магнита в номинальной рамке: без опор = собственный сдвиг
        (errors_truth.csv), с опорами — собственный + точка прямой между концами опоры."""
        import csv as _csv
        tol = {"quad": {"dx": 30e-6, "dy": 30e-6}, "sext": {"dx": 30e-6, "dy": 30e-6}}
        d = self._ws(tol)
        dx, dy = self.E.element_shifts(26, d)
        with open(os.path.join(d, "tables", "errors_truth.csv"), encoding="utf-8-sig") as fh:
            tr = list(_csv.DictReader(fh, delimiter=";"))
        self.assertEqual(len(tr), len(dx))
        for rec in tr:
            i = int(rec["idx"])
            self.assertAlmostEqual(dx[i], float(rec["dx"]), delta=1e-12)
            self.assertAlmostEqual(dy[i], float(rec["dy"]), delta=1e-12)
        d2 = self._ws(dict(tol, girder={"dx": 100e-6, "dy": 100e-6}), girders=self.G)
        gx, gy = self.E.element_shifts(26, d2)
        with open(os.path.join(d2, "tables", "errors_truth.csv"), encoding="utf-8-sig") as fh:
            own = {int(r["idx"]): float(r["dx"]) for r in _csv.DictReader(fh, delimiter=";")}
        q = [i for i, r in own.items() if r]
        self.assertGreater(float(np.std([gx[i] - own[i] for i in q])), 30e-6)  # опора добавила свою часть

    def test_diag_reading_kicks_bba(self):
        """diagnostics.Diag: показание (1+g)(x−c)/(1+ĝ) (без шума), кик (1+e)·clip(θ/(1+ê)), упор в предел;
        BBA при σ_bba = 0 ставит центр датчика в центр ближайшего градиентного магнита / секступоля В РАМКЕ ДАТЧИКА
        (сдвиг магнита минус сдвиг монитора — показание в рамке сдвинутого BPM); center_error после него — 0;
        одна и та же машина seed — те же приборы."""
        import diagnostics as D, orbit_correct as oc
        r = self._ideal_tight()
        mon = np.array([i for i, k in enumerate(r.kinds) if k == "monitor"], int)
        corr = oc.corrector_indices(r)
        sh = (np.linspace(-1e-4, 1e-4, r.n_mag), np.linspace(2e-4, -2e-4, r.n_mag))
        dg = D.Diag(r, mon, corr, 5, shifts=sh, noise=0.0, bba=0.0, kick_max=(1e-4, 5e-5))
        dg2 = D.Diag(r, mon, corr, 5, shifts=sh, noise=0.0, bba=0.0, kick_max=(1e-4, 5e-5))
        self.assertTrue(np.array_equal(dg.cx, dg2.cx) and np.array_equal(dg.ex, dg2.ex))
        self.assertAlmostEqual(float(np.std(dg.cx)), 500e-6, delta=80e-6)
        orb = np.zeros((r.n_mag + 1, 6)); orb[:, 0] = 1e-3; orb[:, 2] = -5e-4
        dg.ghx[:] = 0.02
        mx, my = dg.read(orb)
        self.assertTrue(np.allclose(mx, (1 + dg.gx) * (1e-3 - dg.cx) / 1.02, rtol=0, atol=1e-15))
        self.assertTrue(np.allclose(my, (1 + dg.gy) * (-5e-4 - dg.cy), rtol=0, atol=1e-15))
        th = np.full(len(corr), 2e-4); th[0] = 1e-5
        ax, ay = dg.actual(th, -th)
        self.assertAlmostEqual(ax[0], (1 + dg.ex[0]) * 1e-5, delta=1e-18)
        self.assertAlmostEqual(ax[1], (1 + dg.ex[1]) * 1e-4, delta=1e-18)        # упор x: 100 мкрад уставки
        self.assertAlmostEqual(ay[1], -(1 + dg.ey[1]) * 5e-5, delta=1e-18)
        cx_, _ = dg.clip(th, th)
        self.assertEqual(cx_[1], 1e-4); self.assertGreater(dg.n_clip, 0)
        dg.bba("quad")
        idx, dist = D.nearest(r, mon, ("quad", "dq"))
        self.assertTrue(np.array_equal(dg.cx, sh[0][idx] - sh[0][mon]) and np.array_equal(dg.cy, sh[1][idx] - sh[1][mon]))
        ex, ey = dg.center_error(idx)
        self.assertLess(max(float(np.max(np.abs(ex))), float(np.max(np.abs(ey)))), 1e-18)
        self.assertLess(float(np.median(dist)), 0.3)
        pos, ref = D.sext_bpms(r, mon)
        dg.bba("sext", pos, ref)
        self.assertTrue(np.array_equal(dg.cx[pos], sh[0][ref] - sh[0][mon[pos]]))
        self.assertEqual(set(r.kinds[j] for j in ref), {"sext"})
        self.assertGreaterEqual(len(pos), 100)

    def test_loco_fits_calibration(self):
        """LOCO по ИЗМЕРЕННОЙ ORM (калибровки BPM и корректоров 5 %, без шума): совместная подгонка находит
        внесённые ошибки градиента и калибровки (с точностью до необнаружимой общей моды g ↔ e)."""
        import tempfile, shutil
        import loco, diagnostics as D, orbit_correct as oc, ring_analysis as ra
        r = self._ideal_tight()
        resp = oc.cached_response_matrix(r, 26)
        sel = loco.setup(r, corr_step=10)
        sel["quads"] = sel["quads"][:30]; sel["k1"] = sel["k1"][:30]; sel["skews"] = []
        d = tempfile.mkdtemp(prefix="ss_locog_"); self.addCleanup(shutil.rmtree, d, True)
        jd = loco.jacobians(r, sel, 26, cache_dir=d)
        inj = {sel["quads"][4]: 0.01 * sel["k1"][4], sel["quads"][11]: -0.008 * sel["k1"][11],
               sel["quads"][23]: 0.012 * sel["k1"][23]}
        r.set_base([("DK", j, v) for j, v in inj.items()])
        co = ra.closed_orbit(r, dims=4)
        dg = D.Diag(r, sel["rows"], resp["corr"], 11, offset=0.0, noise=0.0, kick_max=None)
        rs = oc.sub_resp(resp, sel["rows"])
        z = np.zeros(len(resp["corr"]))
        lr = loco.correct(r, rs, jd, z, z, co, iters=2, rcond_q=1e-4, skew=False, diag=dg)
        self.assertIsNotNone(lr["co"])
        got = dict(zip(sel["quads"], lr["dk"]))
        for j, v in inj.items():
            self.assertAlmostEqual(got[j] / v, -1.0, delta=0.1)
        self.assertLess(lr["rel_m"][-1], 0.05 * lr["rel_m"][0])
        cpos = [dg.corr.index(c) for c in sel["corr"]]
        ce = dg.calib_error(cpos)
        gx, ex = dg.ghx - dg.gx, dg.ehx[cpos] - dg.ex[cpos]
        self.assertLess(float(np.std(gx)), 1e-3)                           # BPM: остаток — только общая мода
        self.assertLess(float(np.std(ex)), 1e-3)
        self.assertLess(max(ce["gx"], ce["gy"]), 0.02)                    # общая мода g ↔ e ≲ 5 %/√N


@unittest.skipUnless(os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")), "нет БД")
class TestFirstTurn(unittest.TestCase):
    """Режим первого оборота (first_turn.py, инструмент 7 обзора): пучок инжектора, BPM по оборотам с порогом
    сигнала, протяжка/сшивка/баланс по показаниям, траекторный BBA с вычитанием дрожания, захват ВЧ по фазе и
    частоте — на СИЛА-26 (излучение mean, секступоли выключены)."""

    @classmethod
    def setUpClass(cls):
        if not _engine_ext_available():
            raise unittest.SkipTest("нет собранного расширения _engine")
        import first_turn as ft, facility_report as frep, ring_analysis as ra
        cls.ft = ft
        inf = dict(frep.info_of(26)); inf["_id"] = 26
        cls.inf = inf
        r = ft.ring_rf(inf, 5, None)
        cls.mon = np.array([i for i, k in enumerate(r.kinds) if k == "monitor"], int)
        tw = ra.twiss(r)
        cls.eta = np.asarray(tw["etax"], float)[cls.mon]; cls.alphac = float(tw["alphac"])
        cls.nonlin = [("DK2", i, float(r.mags[i].k2)) for i, k in enumerate(r.kinds) if k == "sext"] + \
                     [("DK3", i, float(r.mags[i].k3)) for i, k in enumerate(r.kinds) if k == "oct"]
        ft.nonlinear_off(r, cls.nonlin)
        cls.R = ft.cached_ft_response(r, 26, cls.mon, tag="_rf_test")
        cls.ideal = r

    @classmethod
    def tearDownClass(cls):
        cls.ideal.close()

    def _machine(self, f=0.5, seed=20001):
        import tempfile, shutil, errors as E, co_existence as cx
        d = tempfile.mkdtemp(prefix="ss_ft_"); self.addCleanup(shutil.rmtree, d, True)
        groups = E.load_groups(26)
        skip = set().union(*[g["insts"] for g in groups]) if groups else set()
        tol = E.load_tolerances(os.path.join(mt.TB, "element_errors_apsu.csv"))
        E.perturbed_workspace(26, seed, cx.scale(tol, f), d, 2.0, girders=E.girders_by_gap(26, 0.3, skip),
                              bodies=E.magnet_bodies(26, 1e-3, skip), skip=skip)
        r = self.ft.ring_rf(self.inf, 5, None, d); self.addCleanup(r.close)
        self.ft.nonlinear_off(r, self.nonlin)
        return r, d

    def test_injector_and_signal_threshold(self):
        """Injector: статическая ошибка одна при любом n (поток RNG тянет её первой), выстрелы различаются только
        дрожанием; observe: доля живых частиц, NaN при потере больше доли lost_at (порог суммарного сигнала);
        отклик ft_response — причинный в первом обороте, кэш отказывается от машины с ошибками."""
        ft = self.ft
        a, b = ft.Injector(n=1, seed=7), ft.Injector(n=10, seed=7)
        self.assertTrue(np.array_equal(a.static, b.static))
        s1, s2 = b.shot(), b.shot()
        d = s1 - s2
        self.assertTrue(np.allclose(d, d[0], atol=1e-18))              # разность выстрелов — общее дрожание
        self.assertTrue(np.array_equal(ft.Injector(n=1, seed=7, jitter=None).shot()[0], a.static))
        st = np.zeros((10, 6)); st[:, 0] = np.linspace(-9e-4, 9e-4, 10)
        j = int(self.mon[100]) + 1
        rr = ft.ring_rf(self.inf, 5, None); self.addCleanup(rr.close)
        ap = np.zeros((rr.n_mag, 5)); ap[j] = (2, 5.5e-4, 1e-2, 0, 0)   # пропускает |x| ≤ 0,55 мм на входе j
        rr.set_apertures(ap)
        x0 = rr.track_elements(st)[:, j - 1, 0]
        keep = int(np.sum(np.abs(x0) <= 5.5e-4))
        self.assertTrue(0 < keep < 10)
        o = ft.observe(rr, st, 1, self.mon, lost_at=0.6)
        self.assertAlmostEqual(float(o["tr"][0, 101]), keep / 10, delta=1e-12)
        self.assertEqual(bool(np.isfinite(o["x"][0, 101])), (10 - keep) <= 6)
        o2 = ft.observe(rr, st, 1, self.mon, lost_at=0.0)
        self.assertTrue(np.all(np.isfinite(o2["x"][0, :101])) and np.all(np.isnan(o2["x"][0, 101:])))
        T1 = self.R["T1x"]; c0 = self.R["corr"][10]
        self.assertTrue(np.all(T1[self.mon < c0, 10] == 0.0) and np.any(T1[self.mon > c0, 10] != 0.0))
        r, _ = self._machine(0.3, 5)
        with self.assertRaises(ValueError):
            ft.cached_ft_response(r, 26, self.mon, tag="_rf_test")

    def test_energy_slope_and_rf_capture(self):
        """energy_slope восстанавливает наклон энергии по показаниям x = η·δₙ; на идеальной машине скан фазы находит
        синхронную фазу (180° − asin(U₀/V)) при неизвестной задержке кабеля, скан частоты — частоту, на которой
        синхронная энергия равна энергии ввода. Ввод — без статической ошибки: при выключенных секступолях путь за
        оборот у частицы с бетатронной амплитудой длиннее (∝ хроматизм), и скан честно подстраивает частоту под него
        (ошибка ввода 1 мм — Δf ≈ −100 Гц, δ запасённого на ~10⁻³ выше ввода)."""
        ft = self.ft
        eta = np.linspace(-0.01, 0.07, 50)
        n = np.arange(12)[:, None]
        sl, nt = ft.energy_slope(eta[None, :] * (3e-4 * n) + 1e-4, eta)
        self.assertAlmostEqual(sl, 3e-4, delta=1e-12); self.assertEqual(nt, 12)
        r = self.ideal
        r.apply_perturb()
        inj = ft.Injector(seed=3, static=None, jitter=None)
        V = float(self.inf["rf"][0])
        knobs = ft.RfKnobs(r, V, offset_deg=123.0)
        for it in range(2):                                        # как commission: фаза → частота, дважды
            ph = ft.rf_phase(r, inj, self.R, knobs, self.eta, alphac=self.alphac)
            U0, phis, phis_knob = ft.true_rf(r, knobs, V, inj.static)
            self.assertTrue(ph["ok"])
            self.assertLess(abs(ft._wrap(knobs.phase - phis_knob)), 1.5)
            fq = ft.rf_frequency(r, inj, self.R, knobs, self.eta, self.alphac, n_steps=9, n_turns=150)
            self.assertTrue(fq["ok"] and fq["inside"])
        knobs.on = True; knobs.apply()
        tb = r.track_tbt(inj.static[None, :], 600)[0]
        self.assertTrue(np.all(np.isfinite(tb[:, 5])))
        # энергия запасённого — у энергии ввода с точностью метода SC (на идеальной СИЛА-26 3–5·10⁻⁴; сепаратриса ±8 %)
        self.assertLess(abs(float(np.mean(tb[:, 5])) - inj.static[5]), 6e-4)
        knobs.on = False; knobs.apply()

    def test_threading_and_trajectory_bba(self):
        """Машина с ошибками APS-U ×0,5, реальные приборы: протяжка первого оборота, сшивка и баланс двух оборотов —
        по показаниям; траекторный BBA (без шума и дрожания) находит нуль «пучок в центре квадруполя» с остатком
        ≪ исходного смещения BPM 500 мкм; с дрожанием вычитание по BPM выше опоры не хуже, чем без него."""
        import diagnostics as D
        ft = self.ft
        r, ws = self._machine(0.5, 20001)
        kw = dict(offset=500e-6, gain=0.0, noise=0.0, tbt_noise=0.0, kick_gain=0.0, kick_max=(1.385e-3, 0.801e-3))
        dg = D.from_machine(r, ws, 26, self.mon, self.R["corr"], 20001, **kw)
        inj = ft.Injector(seed=20001, jitter=None)
        a = ft.first_turn(r, inj, self.R, dg)
        self.assertTrue(a["ok"], a)
        b = ft.stitch(r, inj, self.R, a["thx"], a["thy"], dg)
        self.assertTrue(b["ok"])
        c = ft.balance(r, inj, self.R, b["thx"], b["thy"], dg)
        self.assertTrue(c["ok"]); self.assertLess(min(c["rms"]), c["rms"][0])
        self.assertGreater(ft.survival(r, inj, self.R, c["thx"], c["thy"], 10, dg), 5)
        pos = np.arange(5, 400, 40)
        res = ft.trajectory_bba(r, inj, self.R, c["thx"], c["thy"], dg, pos=pos)
        ex, ey = dg.center_error(res["ref"], pos)
        before = np.sqrt(np.mean(dg.cx[pos] ** 2))
        self.assertTrue(np.all(np.isfinite(res["u0x"])) and np.all(np.isfinite(res["u0y"])))
        self.assertLess(float(np.sqrt(np.mean(ex ** 2))), 0.15 * before)
        self.assertLess(float(np.sqrt(np.mean(ey ** 2))), 0.15 * before)
        # дрожание: с вычитанием — не хуже, чем без него
        errs = {}
        for jf in (True, False):
            dj = D.from_machine(r, ws, 26, self.mon, self.R["corr"], 20001, **kw)
            ij = ft.Injector(seed=20001)
            rr = ft.trajectory_bba(r, ij, self.R, c["thx"], c["thy"], dj, pos=pos, jitter_fit=jf)
            e1, e2 = dj.center_error(rr["ref"], pos)
            errs[jf] = float(np.sqrt(np.nanmean(np.r_[e1, e2] ** 2)))
        self.assertLess(errs[True], errs[False])


class TestTrackRowConvention(unittest.TestCase):
    """Соглашение о строках track_elements (2026-11-26): строка j — ВЫХОД элемента j, строка n_mag — плоскость
    после оборота. Кик корректора c впервые виден в строке c; monitor_rows указывает на сами мониторы (прежде
    i+1 — выход следующего элемента); матрица отклика orbit_correct — по тем же строкам (resp_rows)."""

    @classmethod
    def setUpClass(cls):
        if not (_engine_ext_available() and os.path.exists(os.path.join(mt.TB, "lattice_configs.csv"))):
            raise unittest.SkipTest("нет собранного расширения или БД")
        import ring_cpp as rc
        cls.r = rc.CppRing(lattice=26, design_mev=6000.0, nsl=5)

    @classmethod
    def tearDownClass(cls):
        cls.r.close()

    def test_corrector_kick_first_seen_in_row_c(self):
        """Однопроходная траектория из нуля: кик θ корректора c не трогает строки < c, а в строке c даёт
        скачок (L/2·θ, θ) — кик в центре корректора, строка c — его выход."""
        r = self.r
        kk = [j for j, k in enumerate(r.kinds) if k == "kicker"]
        c, th = kk[len(kk) // 2], 1e-6
        r.apply_perturb()
        base = r.track_elements([np.zeros(6)])[0]
        r.apply_perturb(kicks=[(c, th)])
        kick = r.track_elements([np.zeros(6)])[0]
        r.apply_perturb()
        d = kick - base
        self.assertEqual(d.shape, (r.n_mag + 1, 6))
        self.assertEqual(float(np.max(np.abs(d[:c, :4]))), 0.0, "выше по пучку кика нет")
        self.assertAlmostEqual(d[c, 1] / th, 1.0, delta=1e-6)                 # x' в строке c — весь кик
        L = float(r.mags[c].L)
        self.assertAlmostEqual(d[c, 0], 0.5 * L * th, delta=1e-3 * th)       # x на выходе = L/2·θ
        self.assertNotEqual(float(d[c - 1, 1]), d[c, 1])

    def test_transfer_matrix_row0_is_drift_to_first_element(self):
        """R[0] — от плоскости до выхода элемента 0: у СИЛА-26 это монитор нулевой длины в дрейфе ⇒ R12 = s_out[0]."""
        import ring_analysis as ra
        r = self.r
        self.assertEqual(r.kinds[0], "monitor")
        _, R, _ = ra.transfer_matrices(r)
        self.assertEqual(R.shape[0], r.n_mag + 1)
        self.assertAlmostEqual(R[0][0, 1], float(r.s_out[0]), delta=1e-6)
        self.assertAlmostEqual(R[0][0, 0], 1.0, delta=1e-9)

    def test_monitor_rows_point_at_monitors(self):
        import orbit_infer as oi
        from control.bpm_map import from_ring
        r = self.r
        mon = oi.monitor_rows(r)
        self.assertEqual(len(mon), sum(k == "monitor" for k in r.kinds))
        self.assertTrue(all(r.kinds[int(j)] == "monitor" for j in mon), "строка монитора — сам монитор")
        self.assertEqual(int(mon[0]), 0)
        self.assertTrue(all(r.kinds[int(j)] == "quad" for j in oi.bpm_rows_at_quads(r)))
        ent = from_ring(r, mon, 10)
        for e, j in zip(ent[:5], mon[:5]):
            self.assertAlmostEqual(e["s"], round(float(r.s_out[int(j)]), 4))
            self.assertEqual(e["sensor_id"], str(getattr(r.mags[int(j)], "sensor_id", "") or ""))

    def test_resp_rows_maps_track_rows(self):
        import orbit_correct as oc
        resp = {"bpm": np.arange(11), "Rx": np.arange(11.0)[:, None]}
        rows = np.array([0, 3, 10])
        np.testing.assert_array_equal(resp["Rx"][oc.resp_rows(resp, rows), 0], [0.0, 3.0, 10.0])
        with self.assertRaises(KeyError):                                     # старая раскладка 1..n_mag: строки 0 нет
            oc.resp_rows({"bpm": np.arange(1, 11)}, [0])

    def test_id_sources_at_undulator_centers(self):
        """ИД-источники (orbit_infer.id_sources) — центры ондуляторов: по строке на группу und_NN, строка — полюс
        в середине прогона полюсов своей группы; тот же отбор у кокпита (RingModel._source_rows). Прежний отбор
        «центры промежутков > 5 м» на СИЛА-26 с полюсами пуст — источник был NaN."""
        import types
        import orbit_infer as oi
        from control.ring_model import RingModel, id_devices
        r = self.r
        rows, d = oi.id_sources(r)
        runs = dict(id_devices(r.mags))
        gids = [g.group_id for g in oi.id_groups(r.machine)]
        self.assertEqual(len(rows), len(gids)); self.assertEqual(len(rows), len(runs))
        self.assertGreater(len(rows), 0)
        s_in, s_out = np.asarray(r.s_in), np.asarray(r.s_out)
        for gid, j, dj in zip(gids, rows, d):
            run = runs[gid]
            self.assertIn(int(j), run, f"{gid}: строка-источник внутри своего ондулятора")
            self.assertLessEqual(abs(run.index(int(j)) - (len(run) - 1) / 2.0), 1.0, f"{gid}: середина прогона")
            # плечо 0 ⇒ d — дрейф от выхода полюса до pivot: s(pivot) внутри ондулятора, ≈ середина его полюсов
            s_piv = s_out[j] + dj
            self.assertLess(abs(dj), 0.02, f"{gid}: pivot рядом со строкой")
            self.assertAlmostEqual(s_piv, 0.5 * (s_in[run[0]] + s_out[run[-1]]), delta=1e-3, msg=f"{gid}: центр ИД")
        np.testing.assert_array_equal(oi.id_sources(r, n=3)[0], rows[:3])
        fake = types.SimpleNamespace(ring=r, machine=r.machine)
        rm_rows, rm_d = RingModel._source_rows(fake, 3, 15.0)                 # кокпит — тем же помощником
        np.testing.assert_array_equal(rm_rows, rows[:3]); self.assertEqual(rm_d, 15.0)

    def test_id_sources_screen_lever_and_source_xy(self):
        """lever='screen' — плечо до экрана ондулятора (dist по source_ref), без экрана — default_d; source_xy = x + d·x'."""
        import types
        import orbit_infer as oi
        r = self.r
        gids = [g.group_id for g in oi.id_groups(r.machine)][:3]
        scr = types.SimpleNamespace(source_ref=gids[1], dist=20.0)
        m = types.SimpleNamespace(groups=r.machine.groups, screens=[scr])
        rows, d = oi.id_sources(r, machine=m, n=3, lever="screen", default_d=12.5)
        d0 = oi.id_sources(r, n=3)[1]                                          # дрейф до pivot (плечо 0)
        np.testing.assert_allclose(d, d0 + [12.5, 20.0, 12.5], rtol=0, atol=1e-12)
        np.testing.assert_allclose(oi.id_sources(r, n=3, lever=5.0)[1], d0 + 5.0, rtol=0, atol=1e-12)
        with self.assertRaises(ValueError):
            oi.id_sources(r, n=1, lever="экран")
        o = np.zeros((r.n_mag + 1, 6))
        o[rows, 0] = [1e-6, 2e-6, 3e-6]; o[rows, 1] = 1e-7; o[rows, 2] = -1e-6; o[rows, 3] = 2e-7
        x, y = oi.source_xy(o, rows, d)
        np.testing.assert_allclose(x, np.array([1e-6, 2e-6, 3e-6]) + 1e-7 * d, rtol=0, atol=1e-18)
        np.testing.assert_allclose(y, -1e-6 + 2e-7 * d, rtol=0, atol=1e-18)
        x0, _ = oi.source_xy(o, rows)                                           # d = 0 — само положение
        np.testing.assert_array_equal(x0, o[rows, 0])

    def test_source_rms_metric_not_mean(self):
        """regulator.src_rms — СКО во времени в каждом источнике, затем СКО по источникам: противофазные
        источники (знаковое среднее ≡ 0) дают полную амплитуду; один столбец — обычное np.std."""
        import regulator as rg
        t = np.arange(400)
        a = 1e-6 * np.sin(2 * np.pi * t / 40.0)
        src = np.stack([a, -a, 2 * a, -2 * a], axis=1)
        self.assertAlmostEqual(float(np.std(src.mean(axis=1))), 0.0, delta=1e-20)    # среднее сокращается
        self.assertAlmostEqual(rg.src_rms(src), float(np.std(a)) * np.sqrt(2.5), delta=1e-15)
        self.assertAlmostEqual(rg.src_rms(a), float(np.std(a)), delta=1e-18)
        tot, slow, fast = rg.src_bands(np.stack([a, -a], axis=1), tau=30.0)
        self.assertAlmostEqual(tot, rg.src_rms(np.stack([a, -a], axis=1)[100:]) * 1e6, delta=1e-12)
        self.assertGreater(fast, slow)                                       # период 40 тактов ≪ tau·2π

    def test_element_centers_on_straight_line(self):
        """Центр элемента — среднее входа (выход предыдущего + дрейф) и выхода; на прямой x(s)=a+b·s — точно."""
        import types
        import orbit_infer as oi
        s_in = np.array([1.0, 3.0, 6.0]); s_out = np.array([2.0, 4.0, 6.5])
        ring = types.SimpleNamespace(s_in=s_in, s_out=s_out)
        a, b = 1e-4, 2e-5
        o = np.zeros((4, 6))
        o[:3, 0] = a + b * s_out; o[:3, 1] = b
        o[3, 0] = a; o[3, 1] = b                                              # плоскость: s=0 (замкнутый старт)
        cx, _ = oi.element_centers(ring, o, [0, 1, 2])
        np.testing.assert_allclose(cx, a + b * 0.5 * (s_in + s_out), rtol=0, atol=1e-15)

    def test_element_centers_own_frame_of_shifted_magnets(self):
        """Строка track_elements сдвинутого элемента — в ЕГО рамке (2026-11-27), поэтому центр элемента берётся в
        собственной рамке: вход — строка q−1, перенесённая стыковочным дрейфом ядра (carry_frames ≡ ядро на BPM,
        сдвинутых опорами). Центр в номинальной рамке − истинный сдвиг (errors.element_shifts) = центр в своей;
        beam_in_quads_true = центр в своей рамке (без второго вычитания сдвига). Прежний дрейф по s в рамке
        соседа на такой машине ошибается на микроны; на идеальной машине рамки ≡ прежнему дрейфу по s."""
        import tempfile, shutil, types
        import errors as E, ring_cpp as rc, ring_analysis as ra, orbit_correct as oc, orbit_infer as oi
        groups = E.load_groups(26)
        skip = set().union(*[g["insts"] for g in groups]) if groups else set()
        tol = {"girder": {"dx": 10e-6, "dy": 10e-6}, "quad": {"dx": 5e-6, "dy": 5e-6}, "dq": {"dx": 5e-6, "dy": 5e-6},
               "dipole": {"dx": 5e-6, "dy": 5e-6}, "sext": {"dx": 5e-6, "dy": 5e-6}}
        d = tempfile.mkdtemp(prefix="ss_frame_"); self.addCleanup(shutil.rmtree, d, True)
        E.perturbed_workspace(26, 3, tol, d, 2.0, girders=E.girders_by_gap(26, 0.3, skip), skip=skip)
        p = rc.CppRing(lattice=26, design_mev=6000.0, nsl=5, ws=d); self.addCleanup(p.close)
        dx, dy = E.element_shifts(26, d)
        mon = np.array([m for m, k in enumerate(p.kinds) if k == "monitor" and m > 0])
        self.assertGreater(float(np.std(dx[mon])), 3e-6)                   # BPM сдвинуты опорами
        o1 = p.track_elements([np.zeros(6)])[0]                            # 1 проход: монитор L=0 — его вход
        c = oi.carry_frames(o1[mon - 1], [p.mags[m - 1].fr_out for m in mon], [p.mags[m].fr_in for m in mon],
                            [p.mags[m].same_plane_as_prev for m in mon])
        np.testing.assert_allclose(c[:, :4], o1[mon, :4], rtol=0, atol=1e-14)
        co = ra.closed_orbit(p, dims=4)
        self.assertTrue(np.all(np.isfinite(co)))
        o = p.track_elements([co])[0]
        q = np.array(oi.quad_indices(p, kinds=("quad", "dq")))
        own = oi.element_centers(p, o, q)
        nom = oi.element_centers(p, o, q, nominal=self.r)
        old = oi.element_centers(types.SimpleNamespace(s_in=p.s_in, s_out=p.s_out), o, q)   # дрейф по s
        for k, sh in enumerate((dx, dy)):
            np.testing.assert_allclose(nom[k] - sh[q], own[k], rtol=0, atol=1e-8)   # секторные DQ: 2-й порядок, нм
            self.assertGreater(float(np.sqrt(np.mean((old[k] - own[k]) ** 2))), 1e-6)   # смешанная рамка — микроны
        bx, by = oi.beam_in_quads_true(p, dict(elems=list(q)))
        self.assertTrue(np.array_equal(bx, own[0]) and np.array_equal(by, own[1]))
        r = self.r                                                          # идеал: рамки ≡ дрейфу по s
        kk = oc.corrector_indices(r)
        r.apply_perturb(kicks=[(j, 2e-5 * (-1) ** n) for n, j in enumerate(kk)])
        self.addCleanup(r.apply_perturb)
        oid = r.track_elements([ra.closed_orbit(r, dims=4)])[0]
        self.assertGreater(float(np.std(oid[:, 0])), 1e-5)
        a = oi.element_centers(r, oid, q)
        b = oi.element_centers(types.SimpleNamespace(s_in=r.s_in, s_out=r.s_out), oid, q)
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-11)

    def test_rows_in_frames_nominal_rows_of_shifted_magnets(self):
        """Строки track_elements в номинальных рамках (row_frames + rows_in_frames; режим ideal align_combo,
        2026-11-29): перенос нулевого состояния из рамок машины в рамки идеала = истинный сдвиг элемента
        (errors.element_shifts), у несдвинутых строк (мониторы, плоскость) — ноль; measure_orbit(frames=) ≡ переводу
        строк снимка track_elements, а без frames — строки как пишет ядро (своя рамка = номинальная − сдвиг)."""
        import tempfile, shutil
        import errors as E, ring_cpp as rc, ring_analysis as ra, orbit_infer as oi
        tol = {k: {"dx": 5e-6, "dy": 5e-6} for k in ("quad", "dq", "dipole", "sext")}
        d = tempfile.mkdtemp(prefix="ss_rows_"); self.addCleanup(shutil.rmtree, d, True)
        E.perturbed_workspace(26, 5, tol, d, 2.0)
        p = rc.CppRing(lattice=26, design_mev=6000.0, nsl=5, ws=d); self.addCleanup(p.close)
        n = p.n_mag
        own, nom = oi.row_frames(p), oi.row_frames(self.r)
        self.assertEqual(own.shape, (n + 1, 4, 3))
        rows = np.arange(n + 1)
        z = oi.rows_in_frames(np.zeros((n + 1, 6)), rows, own, nom)
        dx, dy = E.element_shifts(26, d)
        self.assertGreater(float(np.std(dx)), 2e-6)
        np.testing.assert_allclose(z[:n, 0], dx, rtol=0, atol=1e-8)       # секторные: 2-й порядок, нм
        np.testing.assert_allclose(z[:n, 2], dy, rtol=0, atol=1e-8)
        mon = oi.monitor_rows(p)
        np.testing.assert_allclose(z[np.r_[mon, n]][:, [0, 2]], 0.0, rtol=0, atol=1e-15)
        co = ra.closed_orbit(p, dims=4)
        self.assertTrue(np.all(np.isfinite(co)))
        o = p.track_elements([co])[0]
        on = oi.rows_in_frames(o, rows, own, nom)
        mx, my = oi.measure_orbit(p, rows, frames=(own, nom))
        np.testing.assert_array_equal(mx, on[:, 0]); np.testing.assert_array_equal(my, on[:, 2])
        rx, ry = oi.measure_orbit(p, rows)
        np.testing.assert_array_equal(rx, o[:, 0]); np.testing.assert_array_equal(ry, o[:, 2])
        np.testing.assert_allclose(on[:n, 0] - o[:n, 0], dx, rtol=0, atol=1e-8)


class TestDrivers(unittest.TestCase):
    """synchrotronsim.drivers: постановка VOCS (формат Xopt), оценщик (пул, журнал, ошибки как данные) и встроенные
    драйверы на эталонных задачах с известным ответом (ZDT1, Ишигами, Бранин)."""

    def test_vocs_xopt_format_and_conventions(self):
        from synchrotronsim.drivers import VOCS, parse_constraints, parse_objectives, parse_variables
        v = VOCS(variables={"a": [0, 2], "b": [-1, 1]}, objectives={"f": "maximize"},
                 constraints={"g": ["less_than", 1.0], "h": ["GREATER_THAN", 0.5]})
        d = v.to_dict()
        self.assertEqual(d["objectives"], {"f": "MAXIMIZE"})
        self.assertEqual(d["constraints"], {"g": ["LESS_THAN", 1.0], "h": ["GREATER_THAN", 0.5]})
        self.assertEqual(VOCS.from_dict(d).to_dict(), d)
        rows = [dict(a=1, b=0, f=3.0, g=0.5, h=1.0), dict(a=1, b=0, f=float("nan"), g=2.0, h=0.0),
                dict(a=0, b=0, _error=True)]
        F = v.objective_matrix(rows)
        self.assertEqual(F[0, 0], -3.0)                                    # максимум → минимизация −f
        self.assertTrue(np.isinf(F[1, 0]) and np.isinf(F[2, 0]))           # нет значения — +∞, не ноль
        cv = v.violation(rows)
        self.assertEqual(cv[0], 0.0)
        self.assertAlmostEqual(cv[1], 1.0 + 0.5)
        self.assertTrue(np.isinf(cv[2]))
        np.testing.assert_allclose(v.from_unit(v.to_unit([[1.5, 0.25]])), [[1.5, 0.25]])
        self.assertEqual(v.salib_problem(), dict(num_vars=2, names=["a", "b"], bounds=[[0.0, 2.0], [-1.0, 1.0]]))
        self.assertEqual(parse_objectives("x:max,y"), {"x": "MAXIMIZE", "y": "MINIMIZE"})
        self.assertEqual(parse_constraints("s>0.5,e<0.1"), {"s": ["GREATER_THAN", 0.5], "e": ["LESS_THAN", 0.1]})
        self.assertEqual(parse_variables("A=-0.2:0.3"), {"A": [-0.2, 0.3]})
        with self.assertRaises(ValueError):
            VOCS(variables={"a": [1, 0]})

    def test_evaluator_pool_journal_resume_errors(self):
        import shutil
        import tempfile
        from synchrotronsim.drivers import Evaluator, read_journal
        from synchrotronsim.drivers import benchmarks as bm
        tmp = tempfile.mkdtemp()
        try:
            path = os.path.join(tmp, "j.jsonl")
            with Evaluator(bm.failing, workers=2, journal=path) as ev:
                out = ev.evaluate_many([{"x": 0.1}, {"x": 0.9}, {"x": 0.1}, {"x": 0.3}])
            self.assertIs(out[0], out[2])                                  # одинаковые входы — одна оценка
            self.assertTrue(out[1]["_error"])
            self.assertIn("пучок потерян", out[1]["_error_str"])
            self.assertAlmostEqual(out[3]["y"], 0.09)
            self.assertEqual(len(read_journal(path)), 3)
            ev2 = Evaluator(bm.failing, journal=path)                     # продолжение: готовое из журнала
            out2 = ev2.evaluate_many([{"x": 0.1}, {"x": 0.3}, {"x": 0.9}])
            self.assertEqual(ev2.n_cached, 2)                              # ошибочная оценка — пересчитана
            self.assertEqual(out2[1]["_id"], out[3]["_id"])
            self.assertEqual(len(read_journal(path)), 4)
            with Evaluator(bm.with_ctx, setup=bm.make_ctx, setup_args=(3.0,), workers=2) as ev3:
                o3 = ev3.evaluate_many([{"x": 1.0}, {"x": 2.0}, {"x": 4.0}])
            self.assertEqual([r["y"] for r in o3], [3.0, 6.0, 12.0])
            self.assertTrue(all(r["pid_ctx"] == r["_worker"] for r in o3))  # контекст — в том же процессе
            f = Evaluator(bm.failing).as_function()
            self.assertEqual(f({"x": 0.2}), {"y": 0.04000000000000001})
            with self.assertRaises(RuntimeError):
                f({"x": 0.9})
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_domination_crowding_hypervolume(self):
        from synchrotronsim.drivers import crowding_distance, hypervolume_2d, nondominated_fronts
        from synchrotronsim.drivers.nsga2 import domination_matrix
        F = np.array([[0.0, 1.0], [1.0, 0.0], [1.0, 1.0], [0.5, 0.5]])
        D = domination_matrix(F, np.zeros(4))
        self.assertTrue(D[0, 2] and D[3, 2] and not D[0, 1] and not D[2, 0])
        CV = np.array([0.0, 0.3, 0.1, 0.0])                                # допустимая бьёт недопустимую
        D = domination_matrix(F, CV)
        self.assertTrue(D[0, 1] and D[2, 1] and not D[1, 2])               # из недопустимых — меньшее нарушение
        fr = nondominated_fronts(F, np.zeros(4))
        self.assertEqual(sorted(fr[0].tolist()), [0, 1, 3])
        cd = crowding_distance(F[[0, 3, 1]])
        self.assertTrue(np.isinf(cd[0]) and np.isinf(cd[2]) and np.isfinite(cd[1]))
        self.assertAlmostEqual(hypervolume_2d([[0, 1], [1, 0]], [2, 2]), 3.0)
        from synchrotronsim.drivers import NSGA2Result, VOCS     # ступенчатые цели: равные векторы — одна точка
        v = VOCS(variables={"a": [0, 1]}, objectives={"f": "MAXIMIZE", "g": "MAXIMIZE"})
        rows = [dict(a=0.1, f=2.0, g=1.0, _id=5), dict(a=0.2, f=2.0, g=1.0, _id=3), dict(a=0.3, f=1.0, g=2.0, _id=4),
                dict(a=0.4, f=0.5, g=0.5, _id=6)]
        fr = NSGA2Result(vocs=v, records=rows, population=[]).front()
        self.assertEqual([r["_id"] for r in fr], [3, 4])                  # представитель — самая ранняя оценка
        self.assertEqual(len(NSGA2Result(vocs=v, records=rows, population=[]).front(unique=False)), 3)

    def test_nsga2_zdt1_front_and_resume(self):
        import shutil
        import tempfile
        from synchrotronsim.drivers import NSGA2, VOCS, Evaluator
        from synchrotronsim.drivers import benchmarks as bm
        v = VOCS(variables={f"x{i}": [0, 1] for i in range(5)}, objectives={"f1": "MINIMIZE", "f2": "MINIMIZE"})
        tmp = tempfile.mkdtemp()
        try:
            path = os.path.join(tmp, "z.jsonl")
            ev1 = Evaluator(bm.zdt1, v, journal=path)
            res = NSGA2(v, ev1, pop=32, seed=3).run(60)
            F = np.array([[r["f1"], r["f2"]] for r in res.front()])
            self.assertLess(np.max(np.abs(F[:, 1] - (1 - np.sqrt(F[:, 0])))), 0.05)   # на теоретическом фронте
            self.assertGreater(F[:, 0].max() - F[:, 0].min(), 0.9)                       # и покрывает его
            hv = [g["hv"] for g in res.generations]
            self.assertTrue(all(b >= a - 1e-12 for a, b in zip(hv, hv[1:])))            # архив не теряет точки
            ev2 = Evaluator(bm.zdt1, v, journal=path)                     # повтор с тем же зерном — из журнала
            res2 = NSGA2(v, ev2, pop=32, seed=3).run(60)
            self.assertEqual(len(ev2.history), len(ev1.history))          # ни одной новой оценки
            self.assertEqual([r["_id"] for r in res2.front()], [r["_id"] for r in res.front()])
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    def test_sobol_ishigami_saltelli_and_pce(self):
        import math
        from synchrotronsim.drivers import VOCS, Evaluator, fit_pce_auto, saltelli_design, sobol_analysis, unit_sample
        from synchrotronsim.drivers import benchmarks as bm
        v = VOCS(variables={n: [-math.pi, math.pi] for n in ("x1", "x2", "x3")}, objectives={"y": "MINIMIZE"})
        D = saltelli_design(v, 2048, seed=1)
        si = sobol_analysis(v, Evaluator(bm.ishigami, v).evaluate_many(v.inputs(D["X"])), ["y"], D["n"],
                            n_boot=50)["y"]
        np.testing.assert_allclose(si["S1"], bm.ISHIGAMI_S1, atol=0.06)
        np.testing.assert_allclose(si["ST"], bm.ISHIGAMI_ST, atol=0.06)
        U = unit_sample(400, 3, "lhs", 2)
        Y = np.array([bm.ishigami(dict(zip(v.names, x)))["y"] for x in v.from_unit(U)])
        m = fit_pce_auto(U, Y, max_degree=10)
        s = m.sobol()
        self.assertLess(m.loo, 1e-2)
        np.testing.assert_allclose(s["S1"], bm.ISHIGAMI_S1, atol=0.02)    # индексы из коэффициентов
        np.testing.assert_allclose(s["ST"], bm.ISHIGAMI_ST, atol=0.02)
        self.assertAlmostEqual(m.mean, 3.5, delta=0.05)
        self.assertAlmostEqual(m.variance, 13.845, delta=0.3)

    def test_morris_linear_function(self):
        from synchrotronsim.drivers import VOCS, morris_design, morris_indices
        v = VOCS(variables={"a": [0, 1], "b": [0, 1], "c": [0, 2]})
        D = morris_design(v, r=12, levels=4, seed=0)
        Y = [3 * x[0] + 0 * x[1] + x[2] ** 2 for x in D["X"]]
        m = morris_indices(Y, D)
        self.assertAlmostEqual(m["mu_star"][0], 3.0, places=12)            # линейный: EE = наклон × диапазон
        self.assertAlmostEqual(m["sigma"][0], 0.0, places=12)
        self.assertAlmostEqual(m["mu_star"][1], 0.0, places=12)
        self.assertGreater(m["sigma"][2], 0.1)                             # нелинейная — разброс EE
        self.assertEqual(m["n_ee"], [12, 12, 12])

    def test_bo_branin_and_safe(self):
        from synchrotronsim.drivers import VOCS, BayesOpt, Evaluator
        from synchrotronsim.drivers import benchmarks as bm
        v = VOCS(variables={"x": [-5, 10], "y": [0, 15]}, objectives={"f": "MINIMIZE"})
        r = BayesOpt(v, Evaluator(bm.branin, v), n_init=6, seed=0).run(24)
        self.assertLess(r.best()["f"], bm.BRANIN_MIN + 0.05)
        vs = VOCS(variables={"x": [-5, 10], "y": [0, 15]}, objectives={"f": "MINIMIZE"},
                  constraints={"g": ["LESS_THAN", 8.0]})
        bo = BayesOpt(vs, Evaluator(bm.branin, vs), seed=0, safe=True, initial=[[0.0, 3.0]], batch=2)
        bo.initial = np.vstack([bo.initial, bo.safe_cloud(4)])
        r = bo.run(30)
        self.assertEqual(r.n_unsafe, 0)                                    # ни одного шага за границу
        self.assertLess(r.best()["f"], 0.6)                                # минимум (π, 2,275) — внутри x+y<8

    def test_adapters_without_packages(self):
        import importlib.util
        from synchrotronsim.drivers import VOCS, Evaluator, adapters
        from synchrotronsim.drivers import benchmarks as bm
        v = VOCS(variables={"x": [0, 1]}, objectives={"y": "MINIMIZE"})
        self.assertEqual(adapters.salib_problem(v)["names"], ["x"])
        if importlib.util.find_spec("pymoo") is None:
            with self.assertRaises(ImportError) as cm:
                adapters.pymoo_problem(Evaluator(bm.failing, v))
            self.assertIn("pip install pymoo", str(cm.exception))
        if importlib.util.find_spec("xopt") is None:
            with self.assertRaises(ImportError):
                adapters.xopt_vocs(v)

    @unittest.skipUnless(_engine_ext_available() and os.path.exists(os.path.join(mt.TB, "lattice_configs.csv")),
                         "нужны _engine и БД")
    def test_ring_problem_chromaticity_lock(self):
        """Задача кольца (реш. 26, пресет sila26): проект — нулевая невязка ξ1 без шагов замков; после ручек замки
        возвращают ξ1 к проекту (≤ xi_tol), тюны не меняются (нелинейные элементы на нулевой орбите)."""
        from synchrotronsim.drivers import ring as dr
        import drivers
        pre = drivers.PRESETS["sila26"]
        ctx = dr.setup(dr.RingSpec(lattice=26, knobs=pre["knobs"], lock=pre["lock"], metrics=[]))
        try:
            o0 = dr.evaluate({k: 0.0 for k in pre["knobs"]}, ctx)
            self.assertEqual(o0["xi_err"], 0.0)
            self.assertTrue(all(o0[k] == 0.0 for k in o0 if k.startswith("lock_")))
            self.assertEqual(o0["stable"], 1)
            o1 = dr.evaluate({"SD1A": 0.3, "SD1E": -0.2, "OD1B": 0.5, "OD1D": 0.0}, ctx)
            self.assertLess(o1["xi_err"], ctx["spec"].xi_tol)
            self.assertGreater(max(abs(o1[k]) for k in o1 if k.startswith("lock_")), 1e-3)
            self.assertAlmostEqual(o1["nux"], o0["nux"], delta=1e-7)       # орбита ~1e-13 м: подмешивание ~1e-9
            self.assertAlmostEqual(o1["nuy"], o0["nuy"], delta=1e-7)
        finally:
            ctx["ring"].close()


def _toy_ring(nux, nuy, bx, by, elems, kicks=None):
    """Игрушечное кольцо (β постоянны, α = 0): поворот нормированных z + тонкие мультиполи elems [(доля фазы x,
    доля y, K2L, K3L)] и тонкие кики kicks [(доля фазы x, Δpx(n))]. Возврат функции оборота (zx, zy, n) → (zx, zy)."""
    def turn(zx, zy, n):
        phx = phy = 0.0
        ev = [(fx, fy, k2, k3, None) for fx, fy, k2, k3 in elems] + [(fx, 0.0, 0.0, 0.0, f) for fx, f in (kicks or [])]
        ev.sort(key=lambda e: e[0])
        for fx, fy, k2, k3, kf in ev:
            zx = zx * np.exp(1j * (2 * math.pi * nux * fx - phx)); phx = 2 * math.pi * nux * fx
            if kf is None:
                zy = zy * np.exp(1j * (2 * math.pi * nuy * fy - phy)); phy = 2 * math.pi * nuy * fy
            x = math.sqrt(bx) * zx.real; px = -zx.imag / math.sqrt(bx)
            y = math.sqrt(by) * zy.real; py = -zy.imag / math.sqrt(by)
            if kf is None:
                px += -0.5 * k2 * (x * x - y * y) - (k3 / 6.0) * (x ** 3 - 3 * x * y * y)
                py += k2 * x * y + (k3 / 6.0) * (3 * x * x * y - y ** 3)
            else:
                px += kf(n)
            zx = (x - 1j * bx * px) / math.sqrt(bx); zy = (y - 1j * by * py) / math.sqrt(by)
        return zx * np.exp(1j * (2 * math.pi * nux - phx)), zy * np.exp(1j * (2 * math.pi * nuy - phy))
    return turn


class TestWaveforms(unittest.TestCase):
    """Сигналы во времени (synchrotronsim.waveforms, инструмент 5 обзора): окно, свип, таблица, шум, упаковка
    для ядра, безсостоятельный шум кикеров, загрузка из БД. C++ ≡ Python по трекингу — test_matrix_core_ring."""

    def test_tone_window_chirp_table(self):
        from synchrotronsim import waveforms as wf
        w = wf.ac_dipole(2.0, 1000.0, ramp=1e-3, flat=2e-3, t_on=1e-3, kind="cosine")
        self.assertEqual(w(0.5e-3), 0.0)                                                # до окна
        self.assertAlmostEqual(w(1e-3 + 0.5e-3), 0.5 * 2.0 * math.sin(2 * math.pi * 1000 * 0.5e-3), places=12)
        self.assertAlmostEqual(w(2.25e-3), 2.0 * math.sin(2 * math.pi * 1000 * 1.25e-3), places=12)   # плато
        self.assertEqual(w(5.01e-3), 0.0)                                               # после спада
        lin = wf.tone(1.0, 0.0, 90.0).windowed(0.0, 1.0, 0.0, 1.0, "linear")
        self.assertAlmostEqual(lin(0.25), 0.25, places=14); self.assertAlmostEqual(lin(1.5), 0.5, places=14)
        c = wf.chirp(1.0, 100.0, 300.0, 1.0)                                            # мгновенная частота 100 → 300
        ph = lambda t: 2 * math.pi * (100.0 * t + 0.5 * 200.0 * t * t)
        self.assertAlmostEqual(c(0.37), math.sin(ph(0.37)), places=10)
        self.assertEqual(c(1.2), 0.0)
        t = wf.table([0.0, 1.0, 2.0], [0.0, 2.0, -2.0])
        self.assertEqual((t(0.5), t(1.75), t(2.5), t(-0.1)), (1.0, -1.0, 0.0, 0.0))
        tp = wf.table([0.0, 1.0, 2.0], [0.0, 2.0, -2.0], periodic=True)
        self.assertAlmostEqual(tp(3.5), 1.0, places=14); self.assertAlmostEqual(tp(2.5), -1.0, places=14)
        s = w + wf.white_noise(0.1, 1e-5, 6e-3, seed=4)
        back = wf.Wave.from_flat(s.flat())
        for x in np.linspace(0, 6e-3, 101):
            self.assertEqual(s(float(x)), back(float(x)))                              # упаковка без потерь
        with self.assertRaises(ValueError):
            wf.white_noise(1, 1e-3, 1e-2) + wf.white_noise(1, 1e-3, 1e-2)             # две таблицы
        with self.assertRaises(ValueError):
            wf.table([0.0, 1.0, 3.0], [0.0, 1.0, 2.0])                                 # неравномерная сетка

    def test_noise_statistics_and_gauss(self):
        from synchrotronsim import waveforms as wf
        g = np.array([wf.gauss_at(123, i) for i in range(20000)])
        self.assertLess(abs(g.mean()), 0.03); self.assertLess(abs(g.std() - 1.0), 0.03)
        self.assertEqual(wf.gauss_at(123, 7), wf.gauss_at(123, 7))
        self.assertNotEqual(wf.gauss_at(123, 7), wf.gauss_at(124, 7))
        self.assertAlmostEqual(wf.gauss_at(7, 0), 0.0648270, places=6)                 # = mc::gaussAt (смоук ядра)
        a = wf.ar1_noise(2.0, 1e-3, 1e-5, 2.0, seed=1).table[2]
        self.assertLess(abs(a.std() - 2.0), 0.15)
        rho = np.corrcoef(a[:-100], a[100:])[0, 1]                                      # лаг 1 мс = τc ⇒ e⁻¹
        self.assertLess(abs(rho - math.exp(-1.0)), 0.08)
        b = wf.band_noise(0.5, 100.0, 400.0, 1e-4, 4.0, seed=2)
        self.assertLess(abs(b.table[2].std() - 0.5), 0.03)
        f, S = wf.spectrum(b, 0.0, 4.0, 1e-4)
        inb = (f > 120) & (f < 380); out = (f > 600) & (f < 3000)
        self.assertGreater(S[inb].mean(), 100 * S[out].mean())                         # спектр в полосе

    def test_db_roundtrip(self):
        from synchrotronsim import waveforms as wf
        with _ctx_tempdir() as d:
            wf.db_put_wave("a", [dict(kind="tone", amp="1.5", freq_hz="50", phase_deg="90", env="linear",
                                      t_on_s="0", rise_s="0.01", flat_s="1", fall_s="0.01"),
                                 dict(kind="chirp", amp="0.5", freq_hz="10", freq_end_hz="30", duration_s="2")],
                            tables=d)
            wf.db_put_samples("n", wf.white_noise(0.2, 1e-3, 0.1, seed=3), note="белый", tables=d)
            wf.db_put_rf_mod(5, "phase_deg", "a", tables=d); wf.db_put_rf_mod(5, "amp_rel", "n", tables=d)
            W = wf.load_waves(d)
            ref = (wf.tone(1.5, 50, 90) + wf.Wave([(0.5, 10.0, 10.0, 0.0, 0.0)])).windowed(0, 0.01, 1, 0.01, "linear")
            for t in (0.003, 0.4, 1.005, 1.5):
                self.assertAlmostEqual(W["a"](t), ref(t), places=12)
            self.assertEqual(len(W["n"].table[2]), 101)
            ph, am = wf.load_rf_mod(5, d)
            self.assertIs(type(ph), wf.Wave); self.assertIsNotNone(am)
            self.assertEqual(wf.load_rf_mod(6, d), (None, None))
            wf.db_put_rf_mod(5, "amp_rel", "", tables=d)                                # снять канал
            self.assertIsNone(wf.load_rf_mod(5, d)[1])

    def test_kicker_wave_and_jitter_reference(self):
        """Python-эталон кикера: форма wave на [0, D], шум амплитуды/момента от импульса к импульсу (gauss_at)."""
        import beam_injection as bi
        from synchrotronsim import waveforms as wf
        T = lambda sec: sec * bi.C
        w = wf.tone(1.0, 1e6)
        k = bi.KickerNode(np.zeros(3), np.array([1.0, 0, 0]),
                          _kick_spec(np.zeros(3), (1, 0, 0), shape="wave", duration=3e-6, theta_x=1e-5, delay=1e-6,
                                     wave=w))
        self.assertEqual(k.amplitude(T(0.9e-6)), 0.0)
        self.assertAlmostEqual(k.amplitude(T(1.25e-6)), 1.0, places=9)               # τ = 0,25 мкс: sin(π/2)
        self.assertEqual(k.amplitude(T(4.1e-6)), 0.0)                                  # вне окна D
        P = 1e-6
        kj = bi.KickerNode(np.zeros(3), np.array([1.0, 0, 0]),
                           _kick_spec(np.zeros(3), (1, 0, 0), shape="trapezoid", duration=4e-9, rise=1e-9,
                                      theta_x=1e-5, period=P, amp_jitter=0.1, time_jitter=1e-10, jitter_seed=5))
        for n in (0, 3, 17):
            tau = 2e-9 - 1e-10 * wf.gauss_at(5, 2 * n + 1)
            want = bi.pulse_shape("trapezoid", 4e-9, 1e-9, tau) * (1 + 0.1 * wf.gauss_at(5, 2 * n))
            self.assertAlmostEqual(kj.amplitude(T(n * P + 2e-9)), want, places=9)
        from synchrotronsim.modes import kicker_tuples
        tup = kicker_tuples([_kick_spec(np.zeros(3), (1, 0, 0), shape="wave", duration=1e-6, wave=w),
                             _kick_spec(np.zeros(3), (1, 0, 0), amp_jitter=0.1, jitter_seed=3)])
        self.assertEqual(tup[0][1], 2); self.assertEqual(tup[0][14][:3], [0.0, 0.0, 0.0])
        self.assertEqual(tup[0][14][3:], w.flat()); self.assertEqual(tup[1][14], [0.1, 0.0, 3.0])
        with self.assertRaises(ValueError):
            kicker_tuples([_kick_spec(np.zeros(3), (1, 0, 0), shape="wave")])         # wave без сигнала


class TestSpectral(unittest.TestCase):
    """Спектр пооборотных данных (synchrotronsim.spectral): RDT по линиям ≡ первый порядок модели (модуль и фаза),
    опознание линий, ADTS октуполя ≡ аналитика, вынужденные колебания AC-диполя ≡ формула."""

    NUX, NUY, BX, BY = 0.2234, 0.3141, 8.0, 3.0
    ELEMS = [(0.13, 0.11, 1.2, 0.0), (0.41, 0.47, -0.8, 0.0), (0.77, 0.69, 0.5, 0.0)]

    def _tbt(self, turn, ax, ay, N):
        zx, zy = ax / math.sqrt(self.BX) + 0j, ay / math.sqrt(self.BY) + 0j
        rows = []
        for n in range(N):
            x = math.sqrt(self.BX) * zx.real; px = -zx.imag / math.sqrt(self.BX)
            y = math.sqrt(self.BY) * zy.real; py = -zy.imag / math.sqrt(self.BY)
            rows.append((x, px, y, py, 0.0, 0.0))
            zx, zy = turn(zx, zy, n)
        return np.array(rows)

    def test_rdt_lines_match_first_order(self):
        from synchrotronsim import spectral as sp
        turn = _toy_ring(self.NUX, self.NUY, self.BX, self.BY, self.ELEMS)
        sp_ = sp.spectrum(self._tbt(turn, 2e-4, 1e-4, 2048), (self.BX, self.BY), (0.0, 0.0))
        meas = sp.rdt_from_lines(sp_, ["f3000", "f1200", "f1020", "f1002", "f1020y"])
        # модель: тот же вид h_jklm, что lattice_rdts (β постоянны, фазы — доли набега)
        for name, f in meas.items():
            (j, k, l, m), _p, _l = sp.RDT_LINES[name]
            h = 0j
            for fx, fy, k2, _k3 in self.ELEMS:
                c = -k2 / (math.factorial(j) * math.factorial(k) * math.factorial(l) * math.factorial(m) * 8) \
                    * (1j) ** (l + m) * self.BX ** ((j + k) / 2) * self.BY ** ((l + m) / 2)
                h += c * np.exp(1j * ((j - k) * 2 * math.pi * self.NUX * fx + (l - m) * 2 * math.pi * self.NUY * fy))
            th = h / (1 - np.exp(2j * math.pi * ((j - k) * self.NUX + (l - m) * self.NUY)))
            self.assertLess(abs(f - th) / abs(th), 2e-3, f"{name}: {f} vs {th}")
        self.assertEqual(len(meas), 5)
        fx, ax = sp_["x"]
        ids = sp.identify(fx[:4], self.NUX, self.NUY)
        self.assertEqual(ids[0], (1, 0, 0))
        self.assertTrue(set(ids[1:]) & {(-2, 0, 0), (2, 0, 0), (0, 2, 0), (0, -2, 0)})

    def test_adts_octupole(self):
        """Тонкий октуполь K3L: dνx/dJx = K3L·βx²/(16π) (первый порядок, J — действие)."""
        from synchrotronsim import spectral as sp
        K3 = 40.0
        turn = _toy_ring(self.NUX, self.NUY, self.BX, self.BY, [(0.3, 0.3, 0.0, K3)])
        J, nu = [], []
        for a in (2e-4, 4e-4, 6e-4, 8e-4):
            s = sp.spectrum(self._tbt(turn, a, 1e-6, 1024), (self.BX, self.BY), (0.0, 0.0))
            J.append(s["Jx"]); nu.append(s["nux"])
        _nu0, slope, _res = sp.adts_fit(J, nu)
        want = K3 * self.BX ** 2 / (16 * math.pi)
        self.assertLess(abs(slope - want) / want, 0.02, f"{slope} vs {want}")

    def test_driven_amplitude_formula(self):
        """AC-диполь (кик θ·cos(2πν_d n) в доле 0,6 набега), установившиеся колебания ≡ driven_amplitude."""
        from synchrotronsim import spectral as sp
        th, nud, fk = 1e-6, self.NUX + 0.012, 0.6
        ramp = 600
        env = lambda n: math.sin(0.5 * math.pi * min(1.0, n / ramp)) ** 2
        turn = _toy_ring(self.NUX, self.NUY, self.BX, self.BY, [],
                         kicks=[(fk, lambda n: th * env(n) * math.cos(2 * math.pi * nud * n))])
        X = self._tbt(turn, 0.0, 0.0, ramp + 2048)[ramp:, 0]
        amp, _ph = sp.driven_optics(X[:, None], nud)
        want, _X = sp.driven_amplitude(th, self.BX, 2 * math.pi * self.NUX * fk, self.BX, self.NUX, nud)
        self.assertLess(abs(amp[0] - want) / want, 5e-3, f"{amp[0]} vs {want}")
        approx = th * self.BX / (4 * abs(math.sin(math.pi * (nud - self.NUX))))
        self.assertLess(abs(want - approx) / approx, 0.2)                                # малая расстройка


class TestRdtEngine(unittest.TestCase):
    """Собственные RDT первого порядка (synchrotronsim.rdt, инструмент 6 обзора): хроматичность ≡ трекинг ν(δ),
    геометрические f ≡ линии пооборотного спектра реш. 26, f в строке плоскости ≡ f у плоскости."""

    @classmethod
    def setUpClass(cls):
        import ring_cpp as rc
        cls.sib = rc.CppRing(lattice=2, start_before_first_m=1.4335, design_mev=3000.0, nsl=8, radiation="off",
                             apertures=None)

    @classmethod
    def tearDownClass(cls):
        cls.sib.close()

    def test_chromaticity_first_order(self):
        """ξ¹ = −h11001/π, −h00111/π (Сибирь, секступоли выключены — естественная хроматичность) ≡ наклон ν(δ)
        трекинга ядра до 1,5 % (остаток — краевые и кривизные члены изгибов, их в формуле нет, как у elegant)."""
        import ring_analysis as ra
        from synchrotronsim import rdt
        d = rdt.driving_terms(self.sib, ["h11001", "h00111"], nodes=4)
        ch = ra.chromaticity(self.sib, order=2)
        self.assertAlmostEqual(d["xi1"][0] / ch["xi_x"][1], 1.0, delta=0.015)
        self.assertAlmostEqual(d["xi1"][1] / ch["xi_y"][1], 1.0, delta=0.015)

    def test_geometric_rdts_match_tbt_lines(self):
        """Реш. 26 (секступоли на проектных силах): |f3000|, |f1002| узлов ≡ линии пооборотного спектра частицы
        малой амплитуды до 2 %, фаза — до 0,03 рад."""
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import rdt, spectral as sp
        r = rc.CppRing(lattice=26, nsl=5, radiation="off", apertures=None)
        try:
            tw = ra.twiss(r)
            co = np.asarray(ra.closed_orbit(r), float)
            st = co.copy(); st[0] += 0.3e-3; st[2] += 0.12e-3
            tb = r.track_tbt([st], 2048)[0]
            d = rdt.driving_terms(r, ["h30000", "h10020"], nodes=2)
        finally:
            r.close()
        s = sp.spectrum(tb[:2048], (float(tw["betax"][-1]), float(tw["betay"][-1])),
                        (float(tw["alphax"][-1]), float(tw["alphay"][-1])), orbit=co, n_lines=24)
        f = sp.rdt_from_lines(s, ["f3000", "f1002"])
        for fn, hn in (("f3000", "h30000"), ("f1002", "h10020")):
            m = d["f"][hn]
            self.assertLess(abs(abs(f[fn]) / abs(m) - 1.0), 0.02, fn)
            self.assertLess(abs(np.angle(f[fn] / m)), 0.03, fn)

    def test_f_at_plane_row_equals_plane(self):
        """f в строке n_mag (снова плоскость) по формуле распространения ≡ f у плоскости."""
        from synchrotronsim import rdt
        self.sib.apply_perturb(dsks=[(j, 3e-3) for j in [i for i, k in enumerate(self.sib.kinds) if k == "quad"][2::9]])
        try:
            d = rdt.driving_terms(self.sib, ["h10010", "h10100"], nodes=4, at=[self.sib.n_mag, 7])
        finally:
            self.sib.apply_perturb()
        for nm in ("h10010", "h10100"):
            self.assertAlmostEqual(abs(d["f_at"][nm][0] - d["f"][nm]) / abs(d["f"][nm]), 0.0, delta=1e-9)
            self.assertGreater(abs(d["f"][nm]), 1e-4)


class TestCoupledOptics(unittest.TestCase):
    """Связанная оптика (synchrotronsim.coupling): RDT связи по нормальным модам ≡ анализ пооборотных данных
    (точно) и ≡ первый порядок rdt (при слабой связи), Эдвардс–Тенг ≡ Рипкен (γ²·βa = βIx), без связи — твисс."""

    @classmethod
    def setUpClass(cls):
        import ring_cpp as rc
        cls.r = rc.CppRing(lattice=2, start_before_first_m=1.4335, design_mev=3000.0, nsl=8, radiation="off",
                           apertures=None)
        q = [j for j, m in enumerate(cls.r.mags) if m.kind == "quad"]
        cls.ks = [(q[3], 0.012), (q[11], -0.009), (q[20], 0.015)]

    @classmethod
    def tearDownClass(cls):
        cls.r.close()

    def test_uncoupled_limit(self):
        import ring_analysis as ra
        from synchrotronsim import coupling as cp
        self.r.apply_perturb()
        tw = ra.twiss(self.r)
        c = cp.coupled_optics(self.r)
        np.testing.assert_allclose(c["betaIx"], tw["betax"], rtol=1e-8)
        np.testing.assert_allclose(c["betaIIy"], tw["betay"], rtol=1e-8)
        np.testing.assert_allclose(c["betaa"], tw["betax"], rtol=1e-6)
        self.assertLess(float(np.max(np.abs(c["f1001"]))), 1e-12)
        self.assertAlmostEqual(c["nuI"], float(tw["nux"]) % 1.0, delta=1e-8)          # пол разностных матриц

    def test_coupling_rdts_tbt_first_order_edwards_teng(self):
        import ring_analysis as ra
        from synchrotronsim import coupling as cp, rdt, spectral as sp
        self.r.apply_perturb(dsks=self.ks)
        try:
            co = np.asarray(ra.closed_orbit(self.r), float)
            c = cp.coupled_optics(self.r, orbit=co)
            d = rdt.driving_terms(self.r, ["h10010", "h10100"], nodes=4)
            st = co.copy(); st[0] += 1e-4; st[2] += 5e-5
            tb = self.r.track_tbt([st], 2048)[0]
        finally:
            self.r.apply_perturb()
        i = -1
        s = sp.spectrum(tb[:2048], (c["betaIx"][i], c["betaIIy"][i]), (c["alphaIx"][i], c["alphaIIy"][i]),
                        orbit=co, n_lines=8)
        fm = sp.rdt_from_lines(s, ["f1001", "f1010", "f0110"])
        for k in ("f1001", "f1010", "f0110"):                           # точно ≡ анализ спектра
            self.assertLess(abs(fm[k] - c[k][i]) / abs(c[k][i]), 1e-4, k)
        self.assertLess(abs(d["f"]["h10010"] - c["f1001"][i]) / abs(c["f1001"][i]), 5e-3)   # первый порядок
        self.assertLess(abs(d["f"]["h10100"] - c["f1010"][i]) / abs(c["f1010"][i]), 5e-3)
        self.assertAlmostEqual(c["nuI"], s["nux"], delta=1e-6)
        np.testing.assert_allclose(c["gamma"] ** 2 * c["betaa"], c["betaIx"], rtol=1e-4)    # ЭТ ≡ Рипкен
        np.testing.assert_allclose(c["gamma"] ** 2 * c["betab"], c["betaIIy"], rtol=1e-4)
        self.assertLess(c["et_offdiag"], 1e-5)
        self.assertGreater(float(np.max(np.abs(c["etay"]))), 1e-3)     # скью у дисперсии → ηy


class TestKickBodyDistributed(unittest.TestCase):
    """Кик коррекции hkick/vkick у ПРЯМОГО полевого элемента распределён по длине (как b0 = θ0/L у Python-эталона
    ra.kicked и как у «ящика» корректора): корректор с киком непрерывен по ks (раньше ks = 1e-12 переводил кик на
    выход и сдвигал орбиту на θ·L/2), кик квадруполя ≡ Python-эталон."""

    def test_kick_continuous_in_ks_and_matches_python(self):
        import copy
        import ring_analysis as ra, ring_cpp as rc
        lat, lead, mev, nsl = 2, 1.4335, 3000.0, 10
        os.environ["SS_SECTOR_NSL"] = str(nsl); os.environ["SS_SECTOR_ORDER"] = "4"
        try:
            py = ra.Ring(lat, start_before_first_m=lead, design_mev=mev)
        finally:
            os.environ.pop("SS_SECTOR_NSL", None); os.environ.pop("SS_SECTOR_ORDER", None)
        cpp = rc.CppRing(lat, start_before_first_m=lead, design_mev=mev, nsl=nsl, order=4)
        st = np.random.default_rng(5).normal(0, [1e-3, 1e-4, 1e-3, 1e-4, 0.0, 1e-3], (3, 6))
        try:
            j = next(i for i, m in enumerate(py.mags) if py.kinds[i] == "sext" and not m.k2 and m.Leff > 0)
            a = cpp.apply_perturb(kicks=[(j, 2e-4)], vkicks=[(j, -1e-4)]).track_elements(st)
            b = cpp.apply_perturb(kicks=[(j, 2e-4)], vkicks=[(j, -1e-4)], dsks=[(j, 1e-12)]).track_elements(st)
            # «ящик» (дрейф–кик–дрейф) и кик-тело (Йошида) расходятся лишь нелинейностью дрейфа (~1e-13);
            # прежний скачок — сдвиг кика на выход, θ·L/2 ~ 1e-5
            self.assertLess(float(np.max(np.abs(a - b))), 1e-11)
            q = next(i for i, k in enumerate(py.kinds) if k == "quad" and i > 5)
            got = cpp.apply_perturb(kicks=[(q, 1e-4)]).track(st)
            pert = ra.kicked(py, q, 1e-4)
            np.testing.assert_allclose(got, pert.track(st), atol=1e-11)
        finally:
            cpp.close()


class TestIBS(unittest.TestCase):
    """IBS (synchrotronsim.ibs, инструмент 8): Бьоркен–Мтингва ≡ Нагайцев (две независимые реализации), скорости
    ∝ N, равновесие без IBS = распределение по декрементам, с IBS — εx растёт с током. Сверка с elegant
    ibsEmittance — bunch_ibs.py --exp validate (у elegant свой кулоновский логарифм)."""

    @classmethod
    def setUpClass(cls):
        import ring_cpp as rc
        from synchrotronsim import ibs
        r = rc.CppRing(lattice=2, start_before_first_m=1.4335, design_mev=3000.0, nsl=4, radiation="off", apertures=None)
        try:
            cls.opt = ibs.optics(r)
        finally:
            r.close()
        cls.ibs = ibs

    def test_bm_equals_nagaitsev_and_scaling(self):
        ex, ey, sp, ss, N = 8e-9, 8e-11, 8e-4, 6e-3, 5e10
        bm = self.ibs.bm_rates(self.opt, ex, ey, sp, ss, N, 3000.0, clog=12.0)
        na = self.ibs.nagaitsev_rates(self.opt, ex, ey, sp, ss, N, 3000.0, clog=12.0)
        for a, b in zip(bm, na):
            self.assertAlmostEqual(a / b, 1.0, delta=1e-7)
        bm2 = self.ibs.bm_rates(self.opt, ex, ey, sp, ss, 2 * N, 3000.0, clog=12.0)
        for a, b in zip(bm, bm2):
            self.assertAlmostEqual(b / a, 2.0, delta=1e-12)
        self.assertGreater(bm[0], 0.0); self.assertGreater(bm[2], 0.0)

    def test_equilibrium(self):
        rad = dict(ex0=8e-9, sp0=8e-4, ss0=6e-3, taux=8e-3, tauy=12e-3, taup=6e-3)
        lo = self.ibs.equilibrium(self.opt, rad, 1.0, 3000.0, coupling=0.2, clog=12.0)
        self.assertAlmostEqual(lo["ex"] / (rad["ex0"] / (1 + 0.2 * 8 / 12)), 1.0, delta=1e-6)   # без IBS
        hi = self.ibs.equilibrium(self.opt, rad, 3e11, 3000.0, coupling=0.2, clog=12.0)
        self.assertTrue(hi["converged"])
        self.assertGreater(hi["ex"], lo["ex"] * 1.01)
        self.assertAlmostEqual(hi["ey"] / hi["ex"], 0.2, delta=1e-12)
        den_x = (1 - rad["taux"] * hi["gx"] / 2) + 0.2 * (8 / 12) * (1 - rad["tauy"] * hi["gy"] / 2)
        self.assertAlmostEqual(hi["ex"] * den_x / rad["ex0"], 1.0, delta=1e-5)                    # формула ibsEmittance
        self.assertAlmostEqual(hi["ss"] / rad["ss0"], hi["sp"] / rad["sp0"], delta=1e-12)         # одна ВЧ: σs ∝ σδ


class TestDualRF(unittest.TestCase):
    """Двойная ВЧ (synchrotronsim.dualrf): одна ВЧ ≡ σt = ηT0σδ/(2πνs); плоский потенциал — V(0) = U0, V′ = V″ = 0;
    наведённое пассивным резонатором напряжение коротким сгустком = 2·I0·Rs·F·cos ψ; ν_s малых амплитуд по
    потенциалу ≡ νs0. Сверка с elegant haissinski и трекингом — bunch_ibs.py --exp validate."""

    P = dict(E_mev=6000.0, U0_mev=2.6, alphac=5.1e-5, circumference=1110.0, h=1296, V1_mv=8.0, sigma_delta=1.1e-3)

    def test_single_rf_and_tune(self):
        from synchrotronsim import dualrf as dr
        m = dr.DoubleRF(**self.P)
        s = m.solve(span=0.6)
        self.assertTrue(s["converged"])
        self.assertAlmostEqual(s["sigma_t"] / s["sigma_t0"], 1.0, delta=5e-4)              # нелинейность синуса
        nus = dr.synchrotron_tune(s, m.eta, m.T0, [0.3 * s["sigma_t0"]])[0]
        self.assertAlmostEqual(nus / s["nus0"], 1.0, delta=1e-3)

    def test_flat_potential_conditions(self):
        from synchrotronsim import dualrf as dr
        fp = dr.flat_potential(8.0, 2.6, 3)
        m = dr.DoubleRF(**self.P, active=dict(n=3, V_mv=fp["Vh"], phi=fp["phih"]), phi1=fp["phi1"])
        V = float(m.v_main(np.array([0.0]))[0] + m.v_active(np.array([0.0]))[0])
        V1 = 8.0 * m.w * math.cos(fp["phi1"]) + fp["Vh"] * 3 * m.w * math.cos(fp["phih"])          # V′(0)
        V2 = -8.0 * m.w ** 2 * math.sin(fp["phi1"]) - fp["Vh"] * 9 * m.w ** 2 * math.sin(fp["phih"])  # V″(0)
        self.assertAlmostEqual(V, 2.6, delta=1e-12)
        self.assertLess(abs(V1), 1e-12 * 8.0 * m.w)
        self.assertLess(abs(V2), 1e-12 * 8.0 * m.w ** 2)
        self.assertAlmostEqual(fp["k"], math.sqrt(1 / 9 - (2.6 / 8) ** 2 / 8), delta=1e-12)
        s = m.solve(span=0.6)
        self.assertGreater(s["lengthening"], 3.0)

    def test_passive_induced_voltage(self):
        from synchrotronsim import dualrf as dr
        Rs, Q, df, I0 = 4e6, 31000.0, 30e3, 0.2
        m = dr.DoubleRF(**self.P, passive=[dict(n=3, Rs_ohm=Rs, Q=Q, detune_hz=df)], current_a=I0)
        s = m.solve(span=0.6)
        p = s["passive"][0]
        want = 2 * I0 * Rs * p["F"] * math.cos(p["psi"]) * 1e-6
        self.assertAlmostEqual(p["V_amp_mv"] / want, 1.0, delta=3e-3)
        self.assertGreater(p["loss_mev"], 0.0)

    def test_solution_is_stationary_under_tracking(self):
        """Распределение solve — равновесие продольного трекинга (затухание + квантовый шум, пассивный резонатор с
        наведённым напряжением по текущему профилю): старт из решения — σt через 3000 оборотов та же (±2 %).
        Пассивный 8 МОм / 15 кГц при 200 мА — у порога перерастяжения (простая итерация там не сходилась)."""
        from synchrotronsim import dualrf as dr
        P = dict(self.P, U0_mev=2.605823, alphac=5.1269e-5, circumference=1110.0886397769054, sigma_delta=1.105e-3)
        fp = dr.flat_potential(8.0, P["U0_mev"], 3)
        cases = (dict(active=dict(n=3, V_mv=fp["Vh"], phi=fp["phih"]), phi1=fp["phi1"]),
                 dict(passive=[dict(n=3, Rs_ohm=8e6, Q=31000.0, detune_hz=15e3)], current_a=0.2))
        rng = np.random.default_rng(7)
        for kw in cases:
            s = dr.DoubleRF(**P, **kw).solve()
            self.assertTrue(s["converged"])
            self.assertLess(abs(s["mean_t"]), 5e-12)                                     # сгусток в своей яме
            cdf = np.cumsum(s["rho"]); cdf /= cdf[-1]
            t0 = np.interp(rng.random(20000), cdf, s["t"])
            m = dr.DoubleRF(**P, **kw)
            m.phi1 = s["phi1"]
            tr = dr.track_longitudinal(m, n_particles=20000, n_turns=3000, tau_delta_s=0.015968, n_avg=1000, t_init=t0,
                                       seed=3)
            self.assertAlmostEqual(tr["sigma_t"] / s["sigma_t"], 1.0, delta=0.02)


def _have(mod):
    import importlib.util
    return importlib.util.find_spec(mod) is not None


class TestExchange(unittest.TestCase):
    """Обмен (synchrotronsim.exchange, инструмент 9): та же решётка в pyAT и MAD-X — третий эталон. Сибирь:
    частоты ядра ≡ pyAT при тех же шагах (1e-6), радиационные интегралы ≡ pyAT, точный квадруполь pyAT ≡ ядро
    (1e-13), частоты при 40 срезах ≡ MAD-X (точные матрицы); openPMD — круг записи/чтения."""

    @classmethod
    def setUpClass(cls):
        import ring_cpp as rc
        cls.r = rc.CppRing(lattice=2, start_before_first_m=1.4335, design_mev=3000.0, nsl=8, radiation="off",
                           apertures=None)

    @classmethod
    def tearDownClass(cls):
        cls.r.close()

    @unittest.skipUnless(_have("at"), "нет pyAT (accelerator-toolbox)")
    def test_pyat_tunes_radiation_and_quad(self):
        import at, ring_analysis as ra, ring_matrix as rm
        from synchrotronsim import exchange as xc
        tw = ra.twiss(self.r)
        lat = xc.to_pyat(self.r, exact=False)
        lat.disable_6d()
        _, rd, _ = at.linopt6(lat)
        self.assertAlmostEqual(rd.tune[0], float(tw["nux"]) % 1, delta=3e-6)
        self.assertAlmostEqual(rd.tune[1], float(tw["nuy"]) % 1, delta=3e-6)
        ri = rm.radiation_integrals(self.r)
        p = lat.radiation_parameters()
        for a, b in ((ri["U0"], p.U0 * 1e-6), (ri["ex0"], p.emittances[0]), (ri["Sdelta0"], p.sigma_e),
                     (ri["alphac"], p.alphac)):
            self.assertAlmostEqual(a / b, 1.0, delta=5e-5)       # константы C_γ, Cq, m_e у кодов разнятся ~1e-5
        # точный квадруполь pyAT ≡ кик-тело ядра (та же схема Йошиды) вне импульса
        els = xc.element_list(self.r)
        pos = {e["j"]: i for i, e in enumerate(els) if e.get("j") is not None}
        jq = next(j for j, m in enumerate(self.r.mags) if m.kick_sector and j > 0)
        late = xc.to_pyat(self.r, exact=True); late.disable_6d()
        co = np.asarray(ra.closed_orbit(self.r, delta=1e-3), float)
        _, R, orb = ra.transfer_matrices(self.r, delta=1e-3, orbit=co)
        Mss = R[jq] @ np.linalg.inv(R[jq - 1])
        z = orb[jq - 1]
        sub = at.Lattice(late[pos[jq - 1] + 1: pos[jq] + 1], energy=late.energy, periodicity=1); sub.disable_6d()
        m66, _ = at.find_m66(sub, orbit=np.array([z[0], z[1], z[2], z[3], z[5], z[4]]))
        np.testing.assert_allclose(m66[:4, :4], Mss[:4, :4], atol=1e-9)

    @unittest.skipUnless(_have("cpymad"), "нет cpymad")
    def test_madx_tunes_exact(self):
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import exchange as xc
        r40 = rc.CppRing(lattice=2, start_before_first_m=1.4335, design_mev=3000.0, nsl=40, radiation="off",
                         apertures=None)
        try:
            tw = ra.twiss(r40)
            m = xc.madx(r40)
            m.twiss(sequence="SSRING")
            s = m.table.summ
            q = (float(s.q1[0]), float(s.q2[0]))
            m.exit()
        finally:
            r40.close()
        self.assertAlmostEqual(q[0], float(tw["nux"]), delta=2e-5)
        self.assertAlmostEqual(q[1], float(tw["nuy"]), delta=2e-5)

    @unittest.skipUnless(_have("h5py"), "нет h5py")
    def test_openpmd_roundtrip(self):
        import tempfile, shutil
        from synchrotronsim import exchange as xc
        st = np.random.default_rng(1).normal(0, [1e-5, 1e-6, 2e-6, 2e-7, 3e-3, 1e-3], (500, 6))
        d = tempfile.mkdtemp()
        try:
            p = xc.write_openpmd(os.path.join(d, "b.h5"), st, 6000.0, charge_c=1e-9, s=3.0)
            back, meta = xc.read_openpmd(p)
        finally:
            shutil.rmtree(d, ignore_errors=True)
        np.testing.assert_allclose(back, st, atol=1e-14)
        self.assertAlmostEqual(meta["totalCharge"], 1e-9, delta=1e-21)
        self.assertEqual(meta["numParticles"], 500)


class TestEdgeOrder2(unittest.TestCase):
    """Грань изгиба второго порядка (edge_order=2 ≡ elegant EDGE_ORDER=2, TRANSPORT): C++ (pipe, ext) ≡ Python-
    эталон (SS_EDGE_ORDER=2), порядок переживает RESET, по умолчанию — прежний первый; ξy Сибири с гранью 2-го
    порядка ≡ MAD-X (член T432: грань видна под углом E − x′). Сверка с трекингом elegant EDGE_ORDER=2 (4e-9) —
    в журнале инструмента 9."""

    KW = dict(start_before_first_m=1.4335, design_mev=3000.0)

    def test_cpp_python_parity_and_reset(self):
        import ring_analysis as ra, ring_cpp as rc
        st = np.random.default_rng(3).normal(0, [1e-3, 1e-4, 1e-3, 1e-4, 1e-3, 1e-3], (4, 6))
        os.environ["SS_SECTOR_NSL"] = "8"; os.environ["SS_SECTOR_ORDER"] = "4"; os.environ["SS_EDGE_ORDER"] = "2"
        try:
            ref = ra.Ring(2, **self.KW).track(st, 1)
        finally:
            for k in ("SS_SECTOR_NSL", "SS_SECTOR_ORDER", "SS_EDGE_ORDER"):
                os.environ.pop(k, None)
        for be in ("pipe", "ext"):
            c2 = rc.CppRing(2, nsl=8, order=4, edge_order=2, backend=be, apertures=None, **self.KW)
            c1 = rc.CppRing(2, nsl=8, order=4, backend=be, apertures=None, **self.KW)
            try:
                g2, g1 = c2.track(st, 1), c1.track(st, 1)
                c2.apply_perturb()
                np.testing.assert_array_equal(c2.track(st, 1), g2)                     # переживает RESET
            finally:
                c2.close(); c1.close()
            np.testing.assert_allclose(g2, ref, atol=1e-11, err_msg=be)
            self.assertGreater(float(np.max(np.abs(g2 - g1))), 1e-7)                   # член второго порядка есть

    @unittest.skipUnless(_have("cpymad"), "нет cpymad")
    def test_vertical_chromaticity_matches_madx(self):
        import ring_analysis as ra, ring_cpp as rc
        from synchrotronsim import exchange as xc
        r = rc.CppRing(2, nsl=40, edge_order=2, radiation="off", apertures=None, **self.KW)
        try:
            ch = ra.chromaticity(r, deltas=np.linspace(-2e-3, 2e-3, 9), order=2)
            m = xc.madx(r)
            m.twiss(sequence="SSRING", chrom=True)
            s = m.table.summ
            xi = (float(s.dq1[0]), float(s.dq2[0]))
            m.exit()
        finally:
            r.close()
        self.assertAlmostEqual(ch["xi_y"][1] / xi[1], 1.0, delta=2e-4)
        self.assertAlmostEqual(ch["xi_x"][1] / xi[0], 1.0, delta=2e-4)


class TestRamp(unittest.TestCase):
    """Подъём энергии и цепочка машин (synchrotronsim.ramp, synchrotronsim.chain, инструмент 14): энергия ядра на ходу
    ≡ сборке на этой энергии (оба бэкенда, после RESET, снимок); адиабатика без СИ (εp постоянен, σδ — продольный
    инвариант), ν_s ≡ формуле; FSE: все магниты ×(1+ε) ⇒ δ = ε при тех же частотах; градиентное рассогласование и
    секступоль вихревых токов ≡ интегралам первого порядка; огибающая сходится к равновесию; канал и цепочка."""

    SIB = dict(lattice=2, start_before_first_m=1.4335)
    RF = dict(volt_mv=2.5, harmonic=75, phase_deg=180.0)

    def ring(self, E=450.0, radiation="off", backend=None, phase=180.0):
        import ring_cpp as rc
        r = rc.CppRing(nsl=8, radiation=radiation, apertures=None, design_mev=E, backend=backend,
                       rf=dict(self.RF, phase_deg=phase), **self.SIB)
        self.addCleanup(r.close)
        return r

    @staticmethod
    def m6(r):
        import ring_analysis as ra
        co = np.asarray(ra.closed_orbit(r, dims=6), float)
        return co, ra.one_turn_matrix(r, orbit=co)[1]

    def test_energy_on_the_fly_bitwise(self):
        Z = np.zeros((6, 6)); Z[:, 0] = np.linspace(-1e-3, 1e-3, 6); Z[:, 5] = 1e-3
        for be in ("ext", "pipe"):
            a = self.ring(2500.0, "quantum", be, 165.0)
            b = self.ring(450.0, "quantum", be, 165.0)
            b.set_energy(2500.0)
            self.assertEqual(b.design_mev, 2500.0)
            self.assertTrue(np.array_equal(a.track(Z, 20), b.track(Z, 20)))
            a.apply_perturb(dks=[(5, 1e-3)]); b.apply_perturb(dks=[(5, 1e-3)])   # энергия переживает RESET
            self.assertTrue(np.array_equal(a.track(Z, 20), b.track(Z, 20)))
        from synchrotronsim.engine import ExtRing
        x = ExtRing(nsl=8, radiation="mean", design_mev=450.0, rf=dict(self.RF), apertures=None, **self.SIB)
        snap = x.snapshot()
        x.set_energy(2500.0)
        self.assertEqual(x._r.energy(), 2500.0)
        x.restore(snap)
        self.assertEqual((x.design_mev, x._r.energy()), (450.0, 450.0))

    def test_adiabatic_ramp_and_nu_s(self):
        import math
        from synchrotronsim import beam, ramp as rp
        r = self.ring(450.0)
        scal = rp.RingScaling.from_ring(r)
        co, M = self.m6(r)
        np.testing.assert_array_equal(beam.symplectic_form(M), rp.KERNEL_J)
        lam = np.linalg.eigvals(M)
        nus = float(np.min(np.angle(lam[np.angle(lam) > 0]))) / (2 * math.pi)
        self.assertAlmostEqual(nus / float(scal.nu_s(450.0, 2.5, 0.0)), 1.0, delta=1e-3)
        st = 3e-4 * float(scal.eta(450.0)) * scal.T0 * rp.C_LIGHT / (2 * math.pi * nus)
        Z = beam.matched_gaussian(M, 200, (20e-9, 2e-9, 3e-4 * st), orbit=co, seed=2)
        prog = rp.EnergyProgram.cosine(450.0, 2500.0, 3000 * scal.T0)       # ~60 синхротронных периодов — адиабатично
        rf = rp.RfProgram(volt=2.5)
        _, rec = rp.track_ramp(r, prog, Z, rf=rf, record_every=1000)
        self.assertEqual(r.design_mev, 2500.0)
        p = rp.momentum(rec["E"])
        self.assertAlmostEqual(rec["eps"][-1, 0] * p[-1] / (rec["eps"][0, 0] * p[0]), 1.0, delta=0.02)
        self.assertAlmostEqual(rec["eps"][-1, 1] * p[-1] / (rec["eps"][0, 1] * p[0]), 1.0, delta=0.01)
        self.assertAlmostEqual(rec["eps"][-1, 2] * rec["E"][-1] / (rec["eps"][0, 2] * rec["E"][0]), 1.0, delta=0.01)
        env = rp.envelope(scal, prog, rf, rec["eps"][0, 0], rec["eps"][0, 1], None, eps_z0=rec["eps"][0, 2],
                          radiation=False, n_steps=4000, n_out=50)       # огибающая: σ согласованного пучка с тем же εz
        self.assertAlmostEqual(env["sigma_delta"][-1] * env["sigma_z"][-1] / rec["eps"][-1, 2], 1.0, delta=0.01)

    def test_fse_uniform_and_quad_mistrack(self):
        import ring_analysis as ra
        from synchrotronsim import ramp as rp
        r = self.ring(2500.0)
        S = rp._strengths(r)
        co0, M0 = self.m6(r)
        t0 = ra.tunes_from_matrix(M0[:4, :4])
        eps = 1e-3
        r.apply_perturb(**rp.perturbation(S, 2500.0, 0.0, [rp.Mistrack([q[0] for q in S], eps)]))
        co, M = self.m6(r)
        t1 = ra.tunes_from_matrix(M[:4, :4])
        self.assertAlmostEqual((co[5] - co0[5]) / eps, 1.0, delta=1e-4)     # пучок уходит на энергию полей
        np.testing.assert_allclose(t1, t0, atol=1e-6)                       # динамика та же
        quads = [q[0] for q in S if q[4] != 0.0 and not q[7]]
        r.apply_perturb()
        mt = rp.Mistrack(quads, 1e-4)
        f = rp.mistrack_tune_shift(r, [mt], 2500.0)
        r.apply_perturb(**rp.perturbation(S, 2500.0, 0.0, [mt]))
        _, M = self.m6(r)
        t2 = ra.tunes_from_matrix(M[:4, :4])
        np.testing.assert_allclose(np.asarray(t2) - np.asarray(t0), f, rtol=0.01)

    def test_eddy_chromaticity_and_envelope_equilibrium(self):
        import ring_analysis as ra
        from synchrotronsim import ramp as rp
        r = self.ring(2500.0)
        scal = rp.RingScaling.from_ring(r)                                  # интегралы — при ВЧ с напряжением
        r.set_rf(volt_mv=0.0)
        ed = rp.Eddy(sigma=1.35e6, d=1.5e-3, g=15e-3)
        dl = np.linspace(-2e-3, 2e-3, 5)
        c0 = ra.chromaticity(r, dl, order=2)
        pdot = 20.0
        r.apply_perturb(**rp.perturbation(rp._strengths(r), 2500.0, pdot * float(rp.momentum(2500.0)) ** 2 / 2500.0,
                                          eddy=ed))
        c1 = ra.chromaticity(r, dl, order=2)
        fx, fy = rp.eddy_chromaticity(r, ed, pdot)
        self.assertGreater(fx, 0.0); self.assertLess(fy, 0.0)               # подъём: Δξx > 0, Δξy < 0
        self.assertAlmostEqual((c1["xi_x"][1] - c0["xi_x"][1]) / fx, 1.0, delta=0.01)
        self.assertAlmostEqual((c1["xi_y"][1] - c0["xi_y"][1]) / fy, 1.0, delta=0.01)
        tx = float(scal.taus(2500.0)[0])
        env = rp.envelope(scal, rp.EnergyProgram.constant(2500.0, 12 * tx), rp.RfProgram(volt=2.5), 1e-9, 1e-9, 1e-4,
                          n_steps=4000, n_out=10)
        self.assertAlmostEqual(env["eps_x"][-1] / float(scal.eps_x_eq(2500.0)), 1.0, delta=1e-6)
        self.assertAlmostEqual(env["sigma_delta"][-1] / float(scal.sigma_delta_eq(2500.0)), 1.0, delta=1e-6)
        U = float(scal.U0(2500.0))
        V = scal.volt_for_acceptance(2500.0, U, 0.01)
        self.assertAlmostEqual(float(scal.delta_max(2500.0, V, U)), 0.01, delta=1e-9)

    def test_chain_transfer_and_storage(self):
        from synchrotronsim import beam, chain as cx, ramp as rp
        tin = dict(betax=8.0, alphax=-1.0, betay=4.0, alphay=0.5)
        tout = dict(betax=3.0, alphax=0.4, betay=9.0, alphay=-0.2)
        Z = beam.twiss_gaussian(40000, tin, 2e-9, 1e-9, 1e-3, 1e-3, seed=1)
        tr = cx.Transfer("канал", twiss_in=tin, twiss_out=tout, energy_mev=2000.0)
        b, _ = tr.apply(cx.Beam(Z, 1000.0))
        self.assertEqual(b.E_mev, 2000.0)
        np.testing.assert_allclose(b.Z[:, 5], (1.0 + Z[:, 5]) * 0.5 - 1.0, rtol=0, atol=1e-15)
        bb = b.rereference(1000.0)                                           # обратно — те же частицы
        S = np.cov(bb.Z.T)
        for i, p, e in ((0, "x", 2e-9), (2, "y", 1e-9)):
            self.assertAlmostEqual(S[i, i] / (tout[f"beta{p}"] * e), 1.0, delta=0.03)
            self.assertAlmostEqual(-S[i, i + 1] / (tout[f"alpha{p}"] * e), 1.0, delta=0.06)
        r = self.ring(2500.0, "mean")
        co, M = self.m6(r)
        src = cx.Source.matched("согл.", M, 64, (5e-8, 5e-9, 1e-7), 2500.0, orbit=co)
        res = cx.Complex([src, cx.Transfer("стык"), cx.RingStage("Сибирь", r, turns=200, record_every=50)]).run(seed=3)
        self.assertEqual([s["kind"] for s in res.stages], ["source", "transfer", "ring"])
        self.assertEqual(res.stages[-1]["efficiency"], 1.0)
        self.assertAlmostEqual(res.beam.t_s, 200 * r.rf_circumference() / rp.C_LIGHT, delta=1e-15)
        self.assertEqual(list(res.records["Сибирь"]["turn"]), [0, 50, 100, 150, 200])


class TestSpin(unittest.TestCase):
    """Спин (synchrotronsim.spin, инструмент 13): спиновый тюн плоского кольца ≡ aγ (без ВЧ) и aγ(1+δ_s) (с ВЧ);
    поворот на элементе ≡ интегрированию Т-БМТ по спирали (с членом B∥); ДК идеального кольца ≡ СТ, I3 ≡ интегралам
    излучения; инвариантность n(z) = n0 + W·z на машине с ошибками; Фруассар–Стора; кватернионы ≡ поэлементному циклу."""

    SIB = dict(lattice=2, start_before_first_m=1.4335, design_mev=2500.0)
    RF = dict(volt_mv=1.8, harmonic=75, phase_deg=165.0)

    def test_spin_tune_and_st(self):
        import ring_analysis as ra, ring_cpp as rc, ring_matrix as rmx
        from synchrotronsim import spin as sp
        r = rc.CppRing(nsl=8, radiation="off", apertures=None, **self.SIB)
        try:
            s = sp.SpinRing(r)
            b = s.closed_orbit_spin(np.asarray(ra.closed_orbit(r), float))
            self.assertAlmostEqual(b["nu"], s.ag, delta=1e-10)
            np.testing.assert_allclose(b["n0"], [0, 1, 0], atol=1e-12)
        finally:
            r.close()
        r = rc.CppRing(nsl=8, radiation="off", apertures=None, rf=self.RF, **self.SIB)
        try:
            s = sp.SpinRing(r)
            co = np.asarray(ra.closed_orbit(r, dims=6), float)
            P = s.polarization(s.linear(co))
            self.assertAlmostEqual(P["nu"], s.ag * (1 + co[5]), delta=1e-11)
            self.assertAlmostEqual(P["P_DK"], sp.P_ST, delta=1e-9)                 # плоское кольцо без ошибок: d = 0
            self.assertAlmostEqual(P["I3"] / rmx.radiation_integrals(r)["I3"], 1.0, delta=1e-6)
            self.assertAlmostEqual(1.0 / (sp.C_ST * (1000.0 / sp.ME_MEV) ** 5), 98.66, delta=0.05)
        finally:
            r.close()

    def test_element_rotation_vs_helix(self):
        from synchrotronsim import spin as sp
        ag = 13.6; a_gm1 = sp.A_E * (ag / sp.A_E - 1)
        rng = np.random.default_rng(1)
        for yp, phi in ((0.0, 0.25), (0.01, 0.25), (0.03, -0.1)):
            v_in = np.array([0.0, 1.0, yp]); v_in /= np.linalg.norm(v_in)
            S0 = rng.normal(size=3); S0 /= np.linalg.norm(S0)
            Sref, v_out = sp.helix_spin_exact(S0, v_in, np.array([0.0, 0.0, 1.0]), phi, ag, a_gm1, n_steps=2000)
            rr = sp.element_rotations(v_in[None], v_out[None], np.array([0, 1.0, 0])[None], np.array([ag]),
                                      np.array([a_gm1]))
            S = S0.copy()
            for (k, c, s_) in ((rr[0][0], rr[1][0], rr[2][0]), (rr[3][0], rr[4][0], rr[5][0])):
                S = S * c + np.cross(k, S) * s_ + k * (k @ S) * (1 - c)
            np.testing.assert_allclose(S, Sref, atol=1e-11)

    def test_invariant_field_and_quaternions(self):
        import tempfile
        import ring_analysis as ra, ring_cpp as rc, errors as errmod
        from synchrotronsim import spin as sp
        tol = {k: {c: v for c, v in d.items()} for k, d in errmod.load_tolerances().items()}
        with tempfile.TemporaryDirectory() as d:
            ws = errmod.perturbed_workspace(2, 7, tol, d)
            r = rc.CppRing(nsl=8, radiation="mean", apertures=None, rf=self.RF, ws=ws, **self.SIB)
            try:
                s = sp.SpinRing(r, energy_mev=2620.0)
                co = np.asarray(ra.closed_orbit(r, dims=6), float)
                lin = s.linear(co)
                base, W = lin["base"], lin["W"]
                self.assertGreater(float(np.linalg.norm(W[:, 5])), 1e-3)              # с ошибками d ≠ 0
                dz = np.array([[2e-4, 0, 1e-4, 0, 0, 5e-4], [-3e-4, 1e-5, -5e-5, 0, 2e-4, -4e-4]])
                nz = base["n0"][None] + (dz @ W.T) @ np.array([base["m0"], base["l0"]])
                nz /= np.linalg.norm(nz, axis=1, keepdims=True)
                n0 = np.repeat(base["n0"][None], 2, 0)
                S = s.to_global(np.stack([nz, n0], axis=1))                          # (2 частицы, 2 спина)
                Zt, St = s.track(co + dz, S, 200)
                a0, b0 = s.deviation_at_plane(lin, Zt, St[:, :, 0])
                a1, b1 = s.deviation_at_plane(lin, Zt, St[:, :, 1])
                dev_nz = float(np.max(np.hypot(a0, b0))); dev_n0 = float(np.max(np.hypot(a1, b1)))
                self.assertLess(dev_nz, 0.2 * dev_n0)                                # спин из n(z) держится у n(z)
                B = r.track_bpm(co + dz, 5, list(range(s.n_rows)))                   # кватернионы ≡ поэлементному циклу
                zz, S2 = co + dz, S.copy()
                for k in range(5):
                    _, S2 = s.turn(zz, S2, rows=B[:, k]); zz = B[:, k, -1]
                np.testing.assert_allclose(St[:, 4], S2, atol=1e-12)
            finally:
                r.close()

    def test_froissart_stora(self):
        from synchrotronsim import spin as sp
        ag, kick = 13.6, 1e-3
        eps = (1 + ag) * kick / (4 * math.pi)
        for val in (0.3, 1.5):
            alpha = math.pi * eps * eps / (2 * val)
            sweep = 2 * math.pi * alpha
            n = int(0.2 / sweep)                                                     # окно ±0,1 ≈ ±86ε
            res = sp.depolarizer_model(0.3, 1.0, n, kick, 0.7 - sweep * n / 2, sweep_hz_per_turn=sweep, ag=ag)
            self.assertAlmostEqual(float(np.mean(res["Py"][-n // 20:])), sp.froissart_stora(eps, alpha), delta=0.03)


class TestBeamLoading(unittest.TestCase):
    """Нагрузка пучком (synchrotronsim.beamloading, инструмент 12): равновесие жёстких сгустков — неподвижная точка
    карты (в т. ч. с пропуском и активным резонатором); фазор равномерного заполнения ≡ замкнутой формуле; Робинсон
    трекингом ≡ формуле (пассивный ±расстройка, активный с контуром LLRF — эффективный импеданс Z/(1 + H·Z));
    баланс мощностей при оптимальной связи; поле внутри сгустка; swap-out."""

    E, U0, AC, C, H, V1 = 6e9, 2.605823e6, 5.1266e-5, 1110.0886, 1296, 8e6

    def _mb(self, fill, cavs, **kw):
        from synchrotronsim import beamloading as bl
        phi = math.pi - math.asin(self.U0 / self.V1)
        kw.setdefault("ideal", dict(V=self.V1, phi=phi))
        return bl.MultiBunch(self.E, self.U0, self.AC, self.C, self.H, fill, cavs, **kw)

    @property
    def T0(self):
        return self.C / 299792458.0

    def test_fixed_point_and_closed_form(self):
        from synchrotronsim import beamloading as bl
        fill = bl.uniform_fill(self.H, 0.05, self.T0)
        mb = self._mb(fill, [bl.Cavity(n=3, R=16e6, Q0=31000, detune_hz=36e3)], sigma_delta=1e-3, tau_delta=0.016,
                      quantum=False)
        _, _, k, a = mb._consts(0)
        d = np.exp(a * mb.Trf)
        seen0 = mb.periodic_phasor(0, np.zeros(self.H), fill)[1]
        self.assertAlmostEqual(float(seen0[0]), float(np.real(-k * fill[0] * (1 + d) / (1 - d))), delta=1e-6)
        ref, info = mb.equilibrium(tol=1e-13)
        mb.tau = ref[mb.bucket].copy(); mb.V[0] = mb.periodic_phasor(0, ref, fill)[0][0]
        mb.step()
        self.assertLess(float(np.max(np.abs(mb.tau - ref[mb.bucket]))), 1e-20)
        self.assertLess(float(np.max(np.abs(mb.delta))), 1e-17)

    def test_gap_equilibrium_with_active_cavity(self):
        from synchrotronsim import beamloading as bl
        I0 = 0.2
        cav = bl.Cavity(n=1, R=26e6, Q0=36000, beta=1.42, active=True)
        mb = self._mb(bl.train_fill(self.H, I0, self.T0, 1166), [cav], ideal=None, sigma_delta=1e-3, tau_delta=0.016,
                      quantum=False)
        mb.compensate(0, bl.phasor(self.V1, math.pi - math.asin(self.U0 / self.V1)), I0)
        ref, info = mb.equilibrium(tol=1e-13)
        self.assertGreater(float(np.ptp(ref[mb.fill > 0])), 1e-12)           # переходная нагрузка есть
        mb.tau = ref[mb.bucket].copy(); mb.V[0] = mb.periodic_phasor(0, ref, mb.fill)[0][0]
        mb.step()
        self.assertLess(float(np.max(np.abs(mb.tau - ref[mb.bucket]))), 1e-19)
        self.assertLess(float(np.max(np.abs(mb.delta))), 1e-15)

    def _rate(self, mb, ref, n, amp=1e-12):
        from scipy.signal import hilbert
        mb.tau = ref[mb.bucket] + amp
        A = np.empty(n)
        for i in range(n):
            mb.step(); A[i] = np.mean(mb.tau) - ref[0]
        an = np.abs(hilbert(A - np.mean(A[-n // 3:])))
        t = np.arange(n) * mb.T0
        return float(np.polyfit(t[400:n - 400], np.log(an[400:n - 400]), 1)[0])

    def test_robinson_passive(self):
        from synchrotronsim import beamloading as bl
        for df in (-10e3, 10e3):
            fill = bl.uniform_fill(self.H, 0.1, self.T0)
            mb = self._mb(fill, [bl.Cavity(n=1, R=20e6, Q0=1e4, detune_hz=df)])
            ref, _ = mb.equilibrium(tol=1e-13)
            Vb, _ = mb.periodic_phasor(0, ref, fill); mb.V[0] = Vb[0]
            sl = self.V1 * mb.w * math.cos(mb.ideal["phi"] + mb.w * ref[0]) + \
                float(np.real(1j * mb.w * Vb[0] * np.exp(1j * mb.w * ref[0])))
            rate, _ = bl.robinson_rate(mb, 0, 0.1, sl)
            self.assertAlmostEqual(self._rate(mb, ref, 3000) / rate, 1.0, delta=0.05)
            self.assertEqual(np.sign(rate), np.sign(df))                    # выше ω_RF — рост, ниже — затухание

    def test_active_cavity_power_and_llrf_mode0(self):
        from synchrotronsim import beamloading as bl
        I0 = 0.2
        Vset = bl.phasor(self.V1, math.pi - math.asin(self.U0 / self.V1))
        Pc = self.V1 ** 2 / (2 * 26e6)
        for ll in (None, bl.LLRF(setpoint=Vset, kp=2.0, ki=0.05), bl.LLRF(setpoint=Vset, kp=0.0, ki=0.0, direct=1.0)):
            cav = bl.Cavity(n=1, R=26e6, Q0=36000, beta=1 + I0 * self.U0 / Pc, active=True)
            mb = self._mb(bl.uniform_fill(self.H, I0, self.T0), [cav], ideal=None, llrf=({0: ll} if ll else None))
            mb.compensate(0, Vset, I0)
            ref, _ = mb.equilibrium(tol=1e-13)
            Vb, _ = mb.periodic_phasor(0, ref, mb.fill); mb.V[0] = Vb[0]
            if ll is None:
                for _ in range(50):
                    mb.step()
                p = mb.powers(0)                                         # оптимальная связь: отражённая — ноль
                self.assertLess(abs(p["reflected"]), 1e-4 * p["forward"])
                self.assertAlmostEqual(p["beam"] / (I0 * self.U0), 1.0, delta=1e-4)
            sl = float(np.real(1j * mb.w * Vb[0] * np.exp(1j * mb.w * ref[0])))
            rate, _ = bl.robinson_rate(mb, 0, I0, sl, ll)
            self.assertAlmostEqual(self._rate(mb, ref, 3000, amp=0.2e-12) / rate, 1.0, delta=0.05)

    def test_own_bunch_field_and_swap(self):
        from synchrotronsim import beamloading as bl
        fill = np.zeros(self.H); fill[5] = 1e-9
        cav = bl.Cavity(n=3, R=16e6, Q0=31000, detune_hz=36e3)
        mb = self._mb(fill, [cav], n_macro=2)
        mb.tau = np.array([-10e-12, 20e-12]); mb.delta = np.zeros(2)
        out = mb.step()
        _, _, k, _ = mb._consts(0)
        q = 0.5e-9
        e1, e2 = np.exp(-3j * mb.w * -10e-12), np.exp(-3j * mb.w * 20e-12)
        want2 = np.real((-2 * k * q * e1 - k * q * e2) * np.conj(e2))     # задний: весь передний + половина своего
        want1 = np.real((-k * q * e1) * np.conj(e1))
        np.testing.assert_allclose(out[0][1], [want1, want2], rtol=1e-12)
        mb2 = self._mb(bl.uniform_fill(self.H, 0.1, self.T0), [cav], n_macro=4)
        n0 = mb2.tau.size
        mb2.kill(7)
        self.assertEqual(mb2.tau.size, n0 - 4); self.assertEqual(mb2.fill[7], 0.0)
        mb2.inject(7, 1e-10)
        self.assertEqual(mb2.tau.size, n0); self.assertAlmostEqual(mb2.fill[7], 1e-10)
        mb2.step()


class TestGateway(unittest.TestCase):
    """Шлюз в пультовую (synchrotronsim.gateway, инструмент 11): soft-IOC CA на 127.0.0.1 над DemoPlant — запись
    уставки → орбита ровно на столбец отклика, контур включается по CA; shadow/twin следуют за источником по CA
    (зеркало точное, twin сходится к измерению); среда CAEnvironment; ступень токов Arbiter (control.current_stage)."""

    PORT = 5974

    @staticmethod
    def _session(drift=None):
        from control.state import ExperimentState
        from control.plant import DemoPlant
        from control.scheduler import Scheduler
        from control.controllers.integral_svd import IntegralSVD
        p = DemoPlant(seed=0, meas_noise=0.0, sig_drift=0.0, rho=1.0)
        st = ExperimentState(p.schema(), history=p.history())
        sch = Scheduler(p, st, dt=1e-3)                                  # reset обнуляет дрейф — скрытая ошибка после
        if drift is not None:
            p.drift[:] = drift
            p._measure(st)
        sch.add(IntegralSVD(name="fofb", gain=0.5), rate_hz=1000, enabled=False)
        return sch

    @staticmethod
    def _wait(follower, src, timeout=5.0):
        import time
        t0 = time.perf_counter()
        want = {a: float(src.state.actual[a]) for a in follower.act_ids}
        while time.perf_counter() - t0 < timeout:
            with follower._lock:
                ra, me = dict(follower._remote_act), dict(follower._measured)
            if all(ra.get(a) == v for a, v in want.items()) and "bpm" in me and \
                    np.array_equal(me["bpm"], src.state.observables["bpm"]):
                return
            time.sleep(0.002)
        raise AssertionError("последователь не получил состояние источника по CA")

    def setUp(self):
        if not _have("caproto"):
            self.skipTest("нет caproto")
        import logging
        from synchrotronsim import gateway as gw
        logging.getLogger("caproto").setLevel(logging.ERROR)
        gw.local_env(self.PORT)

    def test_model_mode_put_get_and_loop(self):
        from caproto.threading.client import Context
        from synchrotronsim import gateway as gw
        sch = self._session()
        g = gw.Gateway(sch, prefix="TG1:").start(run=False)
        try:
            ctx = Context()
            sp, rb, bpm, rms, en = ctx.get_pvs("TG1:act:corr:03:SP", "TG1:act:corr:03:RB", "TG1:obs:bpm",
                                               "TG1:obs:bpm:RMS", "TG1:loop:fofb:enabled", timeout=5)
            sp.write([1e-6], wait=True, timeout=5)
            g.step(wait=True)
            o = np.array(bpm.read(timeout=5).data)
            np.testing.assert_allclose(o, sch.plant.R[:, 3] * 1e-6, rtol=0, atol=1e-21)
            self.assertEqual(float(rb.read(timeout=5).data[0]), 1e-6)
            self.assertAlmostEqual(float(rms.read(timeout=5).data[0]), float(np.sqrt(np.mean(o * o))), delta=1e-18)
            en.write([1], wait=True, timeout=5)
            g.step(wait=True)
            self.assertTrue(sch.loops["fofb"].enabled)
            ctx.disconnect()
        finally:
            g.stop()

    def test_shadow_and_twin_follow_source(self):
        from synchrotronsim import gateway as gw
        hidden = np.random.default_rng(5).normal(0, 2e-6, 12)
        srv = gw.CAServer()
        real = gw.Gateway(self._session(hidden), prefix="TR:", server=srv)
        real.sch.set_enabled("fofb", True)                               # источник со своим контуром
        shd = gw.Gateway(self._session(), prefix="TS:", mode="shadow", source="TR:", server=srv)
        twn = gw.Gateway(self._session(), prefix="TT:", mode="twin", source="TR:", server=srv, twin_gain=0.5,
                         twin={"bpm": [f"corr.{i:02d}" for i in range(12)]})
        self.assertFalse(shd.sch.loops["fofb"].enabled)                  # у последователя свои контуры выключены
        srv.start()
        try:
            real.start(run=False); shd.start(run=False); twn.start(run=False)
            d0 = None
            for k in range(14):
                real.step(wait=True)
                self._wait(shd, real); self._wait(twn, real)
                shd.step(wait=True); twn.step(wait=True)
                self.assertEqual(shd.mirror_error(), 0.0)
                self.assertEqual(twn.mirror_error(), 0.0)
                d0 = d0 or twn.diff_rms()["bpm"]
            self.assertLess(twn.diff_rms()["bpm"], 1e-3 * d0)                # калибровка сошлась к измерению
            self.assertGreater(shd.diff_rms()["bpm"], 0.1 * d0)              # тень скрытой ошибки не видит
        finally:
            twn.stop(); shd.stop(); real.stop(); srv.stop()

    def test_ca_environment(self):
        from synchrotronsim import gateway as gw
        sch = self._session()
        g = gw.Gateway(sch, prefix="TE:").start(rate_hz=200)
        try:
            env = gw.CAEnvironment({"TE:act:corr:01:SP": [-1e-5, 1e-5]}, {"rms": "TE:obs:bpm:RMS"},
                                   tick_pv="TE:meta:tick", settle_ticks=2)
            env.set_variables({"TE:act:corr:01:SP": 2e-6})
            self.assertEqual(env.get_variables(["TE:act:corr:01:SP"])["TE:act:corr:01:SP"], 2e-6)
            want = float(np.sqrt(np.mean((sch.plant.R[:, 1] * 2e-6) ** 2)))
            self.assertAlmostEqual(env.get_observables(["rms"])["rms"], want, delta=1e-18)
            with self.assertRaises(ValueError):
                env.set_variables({"TE:act:corr:01:SP": 1.0})               # вне диапазона среды
            env.close()
        finally:
            g.stop()

    def test_current_stage(self):
        from control.current_stage import ExcitationCurve, Channel, CurrentStage
        from control.state import ExperimentState, Schema
        I = np.linspace(0.0, 150.0, 61)
        c = ExcitationCurve(I, 110.0 * np.tanh(I / 70.0))
        for v in (3.0, 50.0, 92.06):
            self.assertAlmostEqual(float(c(c.inverse(v))), v, delta=1e-11)
        with self.assertRaises(ValueError):
            c.inverse(200.0)                                             # выше насыщения таблицы
        m = Channel(c, -4.6, 20.0, calibration="model")
        lin = Channel(c, 4.6, 20.0, calibration="linear")
        self.assertAlmostEqual(m.realized(m.current(3e-3)), 3e-3, delta=1e-12)
        self.assertEqual(lin.realized(lin.current(0.0)), 0.0)            # проектная точка точна
        g_small = lin.realized(lin.current(1e-7)) / 1e-7
        self.assertAlmostEqual(g_small, float(c.slope(lin.i_design)) * lin.i_design / lin.g_design, delta=1e-6)
        self.assertLess(lin.gain(), 1.0)                                 # насыщение: дифф. крутизна < секущей
        st = ExperimentState(Schema(["quad.a.dk", "quad.b.dk"]))
        stage = CurrentStage({"quad.a.dk": lin})
        out = stage(st, np.array([1e-4, 2e-4]))
        self.assertAlmostEqual(out[0], lin.realized(lin.current(1e-4)), delta=1e-15)
        self.assertEqual(out[1], 2e-4)                                   # без канала — как есть
        self.assertGreater(stage.currents["quad.a.dk"], lin.i_design)


class TestKickMap(unittest.TestCase):
    """Кик-карты ИД (synchrotronsim.kickmap, инструмент 10): аналитика Эллома плоского ондулятора со спадом поля ≡
    численный интеграл Эллома и прямой трекинг RK4 через 3D-поле; RADIA туда-обратно; эталон прохода ≡ pyAT
    IdTablePass; элемент ядра KMAP (pipe, ext) ≡ эталон, переживает RESET, снимается; на полевом элементе — отказ."""

    KW = dict(start_before_first_m=1.4335, design_mev=3000.0)

    @staticmethod
    def _map(B0=1.1, lam=0.018, L=0.54, kx=28.0, nx=13, ny=9):
        from synchrotronsim import kickmap as kmp
        return kmp.planar_undulator(B0, lam, L, np.linspace(-6e-3, 6e-3, nx), np.linspace(-2.5e-3, 2.5e-3, ny), kx=kx)

    def test_analytic_vs_numeric_and_field_tracking(self):
        from synchrotronsim import kickmap as kmp
        B0, lam, L, kx = 1.1, 0.018, 0.54, 28.0
        ana = self._map(B0, lam, L, kx, nx=7, ny=5)
        fld = kmp.planar_field(B0, lam, kx=kx)
        num = kmp.from_field(fld, L, ana.x[::3], ana.y[::2], nz=3000)
        for a, n in ((ana.kx, num.kx), (ana.ky, num.ky)):
            self.assertLess(float(np.max(np.abs(n - a[::2, ::3]))) / float(np.max(np.abs(a))), 1e-3)
        b = kmp.brho(6000.0)
        s = kmp.track_field(fld, L, 4e-3, 2e-3, 6000.0, nz=4000)
        pt = kmp.planar_undulator(B0, lam, L, [4e-3, 5e-3], [2e-3, 3e-3], kx=kx)  # аналитика точно в узле
        kxa, kya = pt.kx[0], pt.ky[0]
        self.assertAlmostEqual(s[1] * b * b / float(kxa[0]), 1.0, delta=2e-3)
        self.assertAlmostEqual(s[3] * b * b / float(kya[0]), 1.0, delta=2e-3)

    def test_natural_vertical_focusing_limit(self):
        from synchrotronsim import kickmap as kmp
        B0, L = 1.1, 0.54
        km = kmp.planar_undulator(B0, 0.018, L, np.array([-1e-4, 0.0, 1e-4]), np.array([-1e-5, 0.0, 1e-5]), kx=0.0)
        g = (km.ky[2, 1] - km.ky[0, 1]) / 2e-5                          # dKy/dy, Т²·м
        self.assertAlmostEqual(g / (-L * B0 ** 2 / 2), 1.0, delta=2e-5)  # Δy′ = −∫B²dz/(Bρ)²·y; ch: +(ky·y)²/2
        self.assertTrue(np.all(km.kx == 0))                              # без спада — гор. удара нет

    def test_radia_roundtrip_and_pyat(self):
        import tempfile
        from synchrotronsim import kickmap as kmp
        km = self._map()
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "id.txt")
            km.write_radia(p)
            back = kmp.KickMap.read_radia(p)
            np.testing.assert_allclose(back.kx, km.kx, rtol=1e-9, atol=0)
            np.testing.assert_allclose(back.ky, km.ky, rtol=1e-9, atol=0)
            self.assertEqual(back.L, km.L)
            if not _have("at"):
                return
            import at
            st = np.random.default_rng(2).normal(0, [1.5e-3, 1e-5, 8e-4, 1e-5, 0.0, 1e-3], (50, 6))
            for ns in (1, 5):
                ref = kmp.apply(st, back, 6000.0, length=km.L, nslice=ns)
                Et = math.sqrt(6000.0 ** 2 + 0.51099895069 ** 2)          # у pyAT Energy — полная, у ядра — p0c
                lat = at.Lattice([at.InsertionDeviceKickMap("ID", ns, p, Et / 1e3)], energy=Et * 1e6)
                lat.disable_6d()
                pa = np.asfortranarray(np.vstack([st[:, 0], st[:, 1], st[:, 2], st[:, 3], st[:, 5], st[:, 4]]))
                o = lat.track(pa, nturns=1)[0][:, :, 0, -1]
                np.testing.assert_allclose(o[:4].T, ref[:, :4], rtol=0, atol=1e-13, err_msg=f"nslice {ns}")

    def test_kernel_element_parity_reset_and_remove(self):
        import ring_cpp as rc
        from synchrotronsim import kickmap as kmp
        st = np.random.default_rng(5).normal(0, [2e-3, 1e-4, 1e-3, 1e-4, 1e-3, 1e-3], (6, 6))
        for be in ("pipe", "ext"):
            r = rc.CppRing(2, nsl=8, backend=be, radiation="off", apertures=None, **self.KW)
            try:
                j = 3                                                    # s2_SZ — элемент без поля
                self.assertFalse(r.mags[j].sector or r.mags[j].kick_sector)
                L = float(r.mags[j].Leff)
                km = kmp.planar_undulator(1.6, 0.04, L, np.linspace(-0.02, 0.02, 41), np.linspace(-0.01, 0.01, 21),
                                          kx=40.0)
                plain = r.track_elements(st)
                gap = float(r.s_in[j] - r.s_out[j - 1])
                for ns in (1, 3):
                    r.set_kickmap(j, km, nslice=ns)
                    rows = r.track_elements(st)
                    ent = np.column_stack(kmp._drift([rows[:, j - 1, i] for i in range(6)], gap))
                    ref = kmp.apply(ent, km, 3000.0, length=L, nslice=ns)
                    np.testing.assert_allclose(rows[:, j, :4], ref[:, :4], rtol=0, atol=1e-15, err_msg=f"{be} {ns}")
                    self.assertGreater(float(np.max(np.abs(rows[:, j, 3] - plain[:, j, 3]))), 1e-7)
                    g = r.track(st, 2)
                    r.apply_perturb()                                    # RESET: карта остаётся
                    np.testing.assert_array_equal(r.track(st, 2), g)
                    r.set_base([("KICK", 10, 0.0)])
                    np.testing.assert_array_equal(r.track(st, 2), g)
                c = r.clone()                                            # копия несёт карту, снятие — только у неё
                try:
                    np.testing.assert_array_equal(c.track(st, 2), g)
                    c.remove_kickmap(j)
                    np.testing.assert_array_equal(r.track(st, 2), g)
                finally:
                    c.close()
                r.remove_kickmap(j)
                np.testing.assert_array_equal(r.track_elements(st), plain)
                dip = next(i for i, m in enumerate(r.mags) if m.sector)
                with self.assertRaises(Exception):
                    r.set_kickmap(dip, km)
            finally:
                r.close()

    def test_map_dormant_while_element_has_field(self):
        """Полюс ИД реш. 26: BSCALE 0 + карта; set_base([]) возвращает полю полюс — трек как без карты; BSCALE 0
        снова — карта снова действует."""
        import itertools
        import ring_cpp as rc
        from synchrotronsim import kickmap as kmp
        r = rc.CppRing(lattice=26, design_mev=6000.0, nsl=5, radiation="off", apertures=None)
        try:
            devs = [str(m.dev) for m in r.mags]
            idx = [j for j, d in enumerate(devs) if d.split("_")[-1] in ("UPM", "UPP", "UE0", "UE1")]
            g = [j for _, j in next(itertools.groupby(enumerate(idx), lambda t: t[1] - t[0]))[1]]
            st = np.array([[3e-4, 0, 2e-4, 0, 0, 0]])
            poles = r.track(st, 3)
            off = [("BSCALE", j, 0.0) for j in g]
            r.set_base(off)
            bare = r.track(st, 3)
            km = kmp.planar_undulator(1.09, 0.018, 0.538, np.linspace(-0.01, 0.01, 41), np.linspace(-3e-3, 3e-3, 61))
            r.set_kickmap(g[len(g) // 2], km)
            with_map = r.track(st, 3)
            self.assertGreater(float(np.max(np.abs(with_map - bare))), 1e-9)
            r.set_base([])                                               # полюс снова изгиб — карта ждёт
            np.testing.assert_array_equal(r.track(st, 3), poles)
            r.set_base(off)                                              # снова без поля — карта действует
            np.testing.assert_array_equal(r.track(st, 3), with_map)
        finally:
            r.close()


class TestHarmonicCavityKernel(unittest.TestCase):
    """Активный гармонический резонатор в ядре (rf: harm_n, harm_volt_mv, harm_phase_deg; RFH / set_rf_harm):
    C++ (pipe и ext) ≡ Python-эталон ra.Ring.rf_kick; снятие напряжения возвращает одну ВЧ."""

    def test_cpp_python_parity(self):
        import ring_analysis as ra, ring_cpp as rc
        rf = dict(volt_mv=1.8, harmonic=75, phase_deg=160.0, harm_n=3, harm_volt_mv=0.5, harm_phase_deg=-12.0)
        os.environ["SS_SECTOR_NSL"] = "10"; os.environ["SS_SECTOR_ORDER"] = "4"
        try:
            py = ra.Ring(2, start_before_first_m=1.4335, design_mev=3000.0, rf=rf)
        finally:
            os.environ.pop("SS_SECTOR_NSL", None); os.environ.pop("SS_SECTOR_ORDER", None)
        st = np.random.default_rng(3).normal(0, [1e-3, 1e-4, 1e-3, 1e-4, 3e-3, 1e-3], (4, 6))
        ref = py.track(st, 3)
        plain = dict(rf); plain["harm_volt_mv"] = 0.0
        for be in ("pipe", "ext"):
            c = rc.CppRing(2, start_before_first_m=1.4335, design_mev=3000.0, nsl=10, order=4, rf=rf, backend=be)
            try:
                got = c.track(st, 3)
                c.set_rf(harm_volt_mv=0.0)
                off = c.track(st, 3)
            finally:
                c.close()
            np.testing.assert_allclose(got, ref, atol=1e-11, err_msg=be)
            self.assertGreater(float(np.max(np.abs(got - off))), 1e-6)
            c2 = rc.CppRing(2, start_before_first_m=1.4335, design_mev=3000.0, nsl=10, order=4,
                            rf={k: v for k, v in rf.items() if not k.startswith("harm_")}, backend=be)
            try:
                np.testing.assert_array_equal(c2.track(st, 3), off)
            finally:
                c2.close()


@_ctx.contextmanager
def _ctx_tempdir():
    import tempfile, shutil
    d = tempfile.mkdtemp(prefix="ss_wave_")
    try:
        yield d
    finally:
        shutil.rmtree(d, ignore_errors=True)


class TestCollective(unittest.TestCase):
    """Импеданс и вейки, сосредоточенный трекер (synchrotronsim.impedance / collective, инструмент 15): соглашения
    Z ↔ W (частотная ≡ временная ≡ аналитика), полюса резистивной стенки, многосгустковый рост трекинга ≡ точной
    сумме по полюсам ≡ сумме по импедансу, Хаиссински ≡ трекинг, сдвиг моды 0 ≡ фактор удара, ОС ≡ точной петле."""

    @staticmethod
    def toy(rf=True, **kw):
        from synchrotronsim import collective as co
        V = 8e6
        d = dict(E=6e9, C=1110.0, h=1296, alphac=8e-5, U0=2.5e6,
                 rf=[(V, 1, co.LumpedRing.phase_for(V, 2.5e6))] if rf else [], nux=95.22, nuy=33.31, betax=5.0,
                 betay=5.0, tau_x=7e-3, tau_y=10e-3, tau_z=5e-3, eps_x=40e-12, eps_y=4e-12, sigma_delta=9e-4)
        d.update(kw)
        return co.LumpedRing(**d)

    def test_conventions(self):
        import math
        from synchrotronsim import impedance as im
        st = 10e-12
        bz = im.Impedance([im.Resonator(15e3, 1.0, 20e9, "z")])
        bx = im.Impedance([im.Resonator(0.5e6, 1.0, 15e9, "x", beta=5.0)])
        self.assertLess(abs(im.loss_factor(bz, st) / im.loss_factor_time(bz, st) - 1), 1e-5)
        self.assertLess(abs(im.kick_factor(bx, st, "x") / im.kick_factor_time(bx, st, "x") - 1), 1e-5)
        rw = im.ResistiveWall(1000.0, 0.011, 5.8e7, "x", beta=5.0)
        an = rw._A() * rw.beta * math.gamma(0.25) / (2 * math.sqrt(2 * math.pi * st))
        self.assertLess(abs(im.kick_factor(im.Impedance([rw]), st, "x") / an - 1), 1e-4)
        # импеданс резонатора ≡ преобразованию Фурье его вейка (поперечный: Z⊥ = j∫W⊥e^{−jωt})
        r = im.Resonator(0.3e6, 1.0, 15e9, "x")
        t = np.linspace(0, 2e-9, 400001)
        Zw = 1j * np.trapezoid(r.wake(t) * np.exp(-2j * math.pi * 7e9 * t), t)
        self.assertLess(abs(Zw / r.impedance(7e9) - 1), 1e-4)

    def test_rw_poles_and_multibunch_growth(self):
        from synchrotronsim import impedance as im, collective as co
        ring = self.toy(rf=False, tau_x=None, tau_y=None, tau_z=None)
        rw = im.ResistiveWall(1000.0, 0.011, 5.8e7, "y", beta=5.0)
        imp = im.Impedance([rw])
        P = imp.poles("y", ring.Trf, 300 * ring.T0)
        tt = np.logspace(np.log10(ring.Trf), np.log10(300 * ring.T0), 200)
        self.assertLess(np.max(np.abs(im.poles_wake(P, tt) / (rw.beta * rw.wake(tt)) - 1)), 5e-5)  # полюса β-взвешены
        M = 24
        fill = co.uniform_fill(ring.h, 0.2, ring.T0, n=M)
        q = fill[fill > 0][0]
        g_p = im.growth_rate(im.cb_tune_shifts_poles(P, M, ring.nuy, q / ring.E, ring.T0), ring.T0)
        g_z = im.growth_rate(im.cb_tune_shifts_impedance(lambda f: imp.impedance(f, "y"), M, ring.nuy, q / ring.E,
                                                         ring.T0, p_max=200000), ring.T0)
        mu = int(np.argmax(g_p))
        self.assertLess(abs(g_z[mu] / g_p[mu] - 1), 1e-2)                # хвост дальше 300 оборотов
        beam = co.Beam(ring, fill, n_macro=1)
        rng = np.random.default_rng(1)
        beam.uy[:] = 1e-6 * rng.standard_normal(M); beam.py[:] = 1e-6 * rng.standard_normal(M)
        trk = co.Tracker(ring, beam, imp, short_range=False, t_max=300 * ring.T0, radiation=False, longitudinal=False)
        amp = []
        for n in range(1500):
            trk.step()
            if n % 10 == 0:
                amp.append(co.mode_amplitudes(beam.uy, beam.py, M, ring.nuy)[mu])
        g_tr = co.growth_fit(np.arange(0, 1500, 10) * ring.T0, np.array(amp), (0.5, 1.0))
        self.assertLess(abs(g_tr / g_p[mu] - 1), 1e-3)

    def test_haissinski_and_mode0(self):
        import math
        from synchrotronsim import impedance as im, collective as co
        ring = self.toy()
        imp = im.Impedance([im.Resonator(6e3, 1.0, 20e9, "z")])
        tau = np.linspace(-60e-12, 60e-12, 1201)
        K = imp.bin_kernel(tau[1] - tau[0], tau.size, "z")
        Q = 0.3e-3 * ring.T0
        lam, Vw, info = im.haissinski(tau, ring.voltage(tau), ring.U0, ring.E, ring.eta, ring.T0, ring.sigma_delta, Q, K)
        self.assertTrue(info["converged"])
        m, s = im.moments(tau, lam)
        self.assertGreater(s, 1.1 * ring.sigma_t())                     # удлинение заметно
        cdf = np.cumsum(lam); cdf /= cdf[-1]
        fill = np.zeros(ring.h); fill[0] = Q
        beam = co.Beam(ring, fill, n_macro=30000, tau_sampler=lambda rng, n: np.interp(rng.random(n), cdf, tau), seed=3)
        trk = co.Tracker(ring, beam, imp, long_range=False, window=60e-12, nb=300, transverse=False)
        rec = []
        for n in range(1500):
            trk.step()
            if n >= 300 and n % 5 == 0:
                c = beam.centroids(); sz = beam.sizes()
                rec.append((c[4, 0], sz[2, 0]))
        rec = np.array(rec)
        self.assertLess(abs(rec[:, 1].mean() / s - 1), 5e-3)
        self.assertLess(abs(rec[:, 0].mean() - m), 0.02 * s)
        # сдвиг моды 0 от поперечного резонатора ≡ −Q·k⊥/(4π·E/e)
        ring0 = self.toy()
        bx = im.Impedance([im.Resonator(0.3e6, 1.0, 15e9, "x", beta=5.0)])
        kx = im.kick_factor(bx, ring0.sigma_t(), "x")
        Q = 0.1e-3 * ring0.T0
        fill = np.zeros(ring0.h); fill[0] = Q
        beam = co.Beam(ring0, fill, n_macro=8000, seed=4)
        beam.ux += 1e-5
        trk = co.Tracker(ring0, beam, bx, long_range=False, window=12 * ring0.sigma_t(), nb=200, radiation=False)
        zs = []
        for n in range(1500):
            trk.step()
            c = beam.centroids(); zs.append(c[0, 0] - 1j * c[1, 0])
        ph = np.unwrap(np.angle(np.array(zs)))
        dnu = np.polyfit(np.arange(ph.size), ph, 1)[0] / (2 * math.pi) - ring0.nux % 1
        self.assertLess(abs(dnu / (-Q * kx / (4 * math.pi * ring0.E)) - 1), 1e-2)

    def test_feedback_exact_loop(self):
        import math
        from synchrotronsim import collective as co
        ring = self.toy(rf=False, xi_y=(0.0,), tau_y=None)
        for gain in (0.004, 0.02):
            taps = co.BunchFeedback.design_taps(ring.nuy % 1, 5, 1)
            fb = co.BunchFeedback("y", gain=gain, taps=taps, delay=1)
            self.assertAlmostEqual(abs(fb.response(ring.nuy % 1) - 1j), 0.0, delta=1e-12)
            fill = np.zeros(ring.h); fill[0] = 1e-10
            beam = co.Beam(ring, fill, n_macro=1)
            beam.uy[:] = 1e-6
            trk = co.Tracker(ring, beam, None, feedback=[fb], radiation=False, longitudinal=False)
            a = []
            for n in range(300):
                trk.step(); a.append(math.hypot(beam.uy[0], beam.py[0]))
            g_tr = -co.growth_fit(np.arange(300), np.array(a), (0.3, 1.0))
            g_ex, _ = fb.closed_loop(ring.nuy % 1, ring.betay)
            self.assertLess(abs(g_tr / g_ex - 1), 1e-3)


class TestIons(unittest.TestCase):
    """Ионы остаточного газа (synchrotronsim.ions + src/ions.h): C++ ≡ эталон, таблица поля ≡ Бассетти–Эрскин,
    баланс импульсов, частота пробного иона ≡ карте кик–дрейф, порог критической массы, сечение CO."""

    def setUp(self):
        try:
            from synchrotronsim import _engine
            if not hasattr(_engine, "IonPoint"):
                self.skipTest("_engine без IonPoint — пересоберите build-py")
        except ImportError:
            self.skipTest("нет _engine")

    def test_cross_section_and_table(self):
        from synchrotronsim import ions as io
        self.assertLess(abs(io.cross_section("CO", 7e3 / 0.51099895069) / 1.9e-22 - 1), 0.03)
        sx, sy = 12e-6, 4e-6
        p = io.make_point(sx, sy, 1.0, 11742.0, [(28.0, 0.0)])
        rng = np.random.default_rng(1)
        X = rng.uniform(-11, 11, 1000) * sx; Y = rng.uniform(-11, 11, 1000) * sy
        Fx, Fy = io.be_field(X, Y, sx, sy)
        T = np.array([p.field(x, y) for x, y in zip(X, Y)])
        self.assertLess(np.max(np.hypot(T[:, 0] - Fx, T[:, 1] - Fy) / np.hypot(Fx, Fy)), 5e-3)

    def test_cpp_matches_reference_and_momentum(self):
        from synchrotronsim import ions as io
        sx, sy, g = 12e-6, 4e-6, 11742.0
        rates = io.ion_rates(io.MIXES["APS-U"], 1.0, g)
        a = io.make_point(sx, sy, 20.0, g, rates, n_macro=2, seed=5, backend="cpp")
        b = io.make_point(sx, sy, 20.0, g, rates, n_macro=2, seed=5, backend="py")
        rng = np.random.default_rng(2)
        M = 20
        Ne = np.full(M, 4e9); xb = 1e-6 * rng.standard_normal(M); yb = 1e-6 * rng.standard_normal(M)
        for turn in range(2):
            t = turn * 3.7e-6 + np.arange(M) * 2.84e-9
            ka, kb = a.pass_bunches(t, Ne, xb, yb), b.pass_bunches(t, Ne, xb, yb)
            for u, v in zip(ka, kb):
                self.assertLess(np.max(np.abs(np.asarray(u) - v)), 1e-12 * np.max(np.abs(v)) + 1e-30)
        sa, sb = a.state(), b.state()
        self.assertEqual(sa.shape, sb.shape)
        self.assertLess(np.max(np.abs(sa - sb) / (np.abs(sb) + 1e-30)), 1e-9)
        p = io.make_point(sx, sy, 20.0, g, [(28.0, 0.0)])
        for k in range(100):
            p.add_ion(3 * sx * rng.standard_normal(), 3 * sy * rng.standard_normal(), 0.0, 0.0, 1e3, 0)
        s0 = p.state()
        dx, dy = p.pass_bunches(np.array([0.0]), np.array([4e9]), np.array([1e-6]), np.array([-2e-6]))
        s1 = p.state()
        me_mp = 0.51099895069 / 938.27208816
        lhs = np.sum(s1[:, 4] * 28.0 * (s1[:, 3] - s0[:, 3]))
        self.assertLess(abs(lhs / (-4e9 * g * me_mp * io.C_LIGHT * dy[0]) - 1), 1e-12)

    def test_ion_frequency_and_critical_mass(self):
        import math
        from synchrotronsim import ions as io
        sx, sy, Ne, dt = 12e-6, 4e-6, 1e9, 2.84e-9            # CO (A = 28) захвачен: A_c ≈ 10 при 10⁹
        p = io.make_point(sx, sy, 1.0, 11742.0, [(28.0, 0.0)])
        p.clear_x = p.clear_y = 1.0
        p.add_ion(0.0, 0.01 * sy, 0.0, 0.0, 1.0, 0)
        ys = []
        for k in range(2000):
            p.pass_bunches(np.array([k * dt]), np.array([Ne]), np.array([0.0]), np.array([0.0]))
            ys.append(p.state()[0, 1])
        sp = np.abs(np.fft.rfft(np.array(ys) * np.hanning(2000), 64000))
        f = np.fft.rfftfreq(64000, dt)[int(np.argmax(sp[1:])) + 1]
        K = 2 * Ne * io.R_P * io.C_LIGHT / (28.0 * sy * (sx + sy))
        f_map = math.acos(1 - K * dt / 2) / (2 * math.pi * dt)
        self.assertLess(abs(f / f_map - 1), 2e-3)
        # критическая масса — порог устойчивости МАЛЫХ колебаний (дальше нелинейное поле слабеет и «лёгкий» ион
        # застревает на конечной амплитуде — нелинейный захват): 0,9·A_c — малая амплитуда растёт, 1,1·A_c — нет
        Ne = 4e9
        Ax, Ay = io.critical_mass(Ne, dt * io.C_LIGHT, sx, sy)
        for fr, grows in ((0.9, True), (1.1, False)):
            p = io.make_point(sx, sy, 1.0, 11742.0, [(fr * Ay, 0.0)])
            p.clear_x = p.clear_y = 1.0
            p.add_ion(0.0, 1e-3 * sy, 0.0, 0.0, 1.0, 0)
            amp = 0.0
            for k in range(300):
                p.pass_bunches(np.array([k * dt]), np.array([Ne]), np.array([0.0]), np.array([0.0]))
                amp = max(amp, abs(p.state()[0, 1]))
            self.assertEqual(amp > 100 * 1e-3 * sy, grows, (fr, amp / (1e-3 * sy)))


class TestLocoAnalytic(unittest.TestCase):
    """Точный якобиан LOCO по касательному отображению (loco.jacobians_analytic) ≡ разностному (loco.jacobians)
    до ошибки интегратора; LOCO с ним находит внесённые ошибки так же."""

    def test_analytic_matches_fd(self):
        import tempfile, shutil
        import loco, ring_analysis as ra
        r = TestGirdersAndBootstrap._ideal_tight(self)
        sel = loco.setup(r, corr_step=10)
        sel["quads"] = sel["quads"][:6]; sel["k1"] = sel["k1"][:6]; sel["skews"] = sel["skews"][:3]
        d = tempfile.mkdtemp(prefix="ss_loco_"); self.addCleanup(shutil.rmtree, d, True)
        fd = loco.jacobians(r, sel, 26, cache_dir=d)
        an = loco.jacobians_analytic(r, sel)
        self.assertLess(np.linalg.norm(an["m0"] - fd["m0"]) / np.linalg.norm(fd["m0"]), 1e-9)

        def m_of(dks):
            r.apply_perturb(dks=dks)
            m, _ = loco.vec(loco.orm(r, ra.closed_orbit(r, dims=4), sel["corr"], sel["rows"], sel["lengths"]))
            r.apply_perturb()
            return m
        dk = 1e-3                                       # центральная разность: разностный якобиан без усечения O(dk)
        J = np.stack([(m_of([(q, dk)]) - m_of([(q, -dk)])) / (2 * dk) for q in sel["quads"]], axis=1)
        err = np.linalg.norm(an["Jq"] - J, axis=0) / np.linalg.norm(J, axis=0)
        self.assertLess(err.max(), 1.5e-3, err)
        err = np.linalg.norm(an["Js"] - fd["Js"], axis=0) / np.linalg.norm(fd["Js"], axis=0)
        self.assertLess(err.max(), 1e-2, err)

    def test_loco_with_analytic_jacobian(self):
        """LOCO с точным якобианом находит внесённые ошибки градиента так же, как с разностным."""
        import loco, orbit_correct as oc, ring_analysis as ra
        r = TestGirdersAndBootstrap._ideal_tight(self)
        resp = oc.cached_response_matrix(r, 26)
        sel = loco.setup(r, corr_step=10)
        sel["quads"] = sel["quads"][:30]; sel["k1"] = sel["k1"][:30]; sel["skews"] = []
        jd = loco.jacobians_analytic(r, sel)
        inj = {sel["quads"][4]: 0.01 * sel["k1"][4], sel["quads"][11]: -0.008 * sel["k1"][11],
               sel["quads"][23]: 0.012 * sel["k1"][23]}
        r.set_base([("DK", j, v) for j, v in inj.items()])
        co = ra.closed_orbit(r, dims=4)
        z = np.zeros(len(resp["corr"]))
        lr = loco.correct(r, resp, jd, z, z, co, iters=2, rcond_q=1e-4, skew=False)
        got = dict(zip(sel["quads"], lr["dk"]))
        for j, v in inj.items():
            self.assertAlmostEqual(got[j] / v, -1.0, delta=0.05)
        self.assertLess(lr["rel_m"][-1], 0.02 * lr["rel_m"][0])


class TestResponse(unittest.TestCase):
    """synchrotronsim.response: живое рассогласование ядра ≡ пересборке; отклик орбиты ≡ аналитике (матрицы
    переноса); параллельно ≡ последовательно бит-в-бит; кольцо после вызова — прежнее; дисперсия, feed-down сдвига
    квадруполя, частоты и хроматизм ≡ формулам первого порядка; проектная сила ≡ k1/Bρ; селекторы, кэш, around."""

    @classmethod
    def setUpClass(cls):
        from synchrotronsim import response as rs
        cls.rs = rs
        cls.ring = rs.make_ring(26)
        cls.idx = rs.Index(cls.ring)

    def test_misalign_live_equals_rebuild(self):
        import copy
        import errors
        import ring_analysis as ra
        r0 = self.ring
        m = r0.machine
        kinds = list(m.elements.kind)
        js = [next(i for i, k in enumerate(kinds) if k == want and i > 50) for want in ("quad", "sext", "dipole", "dq")]
        D = dict(dx=50e-6, dy=-30e-6, dz=1e-4, dyaw=2e-5, dpitch=-1e-5, droll=3e-4)
        m2 = copy.deepcopy(m)
        E2 = m2.elements
        for j in js:                                       # ссылка — та же ошибка в таблице (как errors.py) + сборка
            axis, uhat, vhat = (np.asarray(v, float) for v in mt.frame(float(E2.yaw[j]), float(E2.pitch[j]),
                                                                       float(E2.roll[j])))
            sh = D["dx"] * uhat + D["dy"] * vhat + D["dz"] * axis
            E2.x[j] += sh[0]; E2.y[j] += sh[1]; E2.z[j] += sh[2]
            ax, uu, vv = axis, uhat, vhat
            ax, uu = errors._rotate(ax, vv, D["dyaw"]), errors._rotate(uu, vv, D["dyaw"])
            ax, vv = errors._rotate(ax, uu, D["dpitch"]), errors._rotate(vv, uu, D["dpitch"])
            uu, vv = errors._rotate(uu, ax, D["droll"]), errors._rotate(vv, ax, D["droll"])
            E2.yaw[j], E2.pitch[j], E2.roll[j] = errors._angles_from_frame(ax, uu)
        ref = self.rs.make_ring(m2)
        live = r0.clone()
        self.addCleanup(live.close); self.addCleanup(ref.close)
        live.apply_perturb(dxs=[(j, D["dx"]) for j in js], dys=[(j, D["dy"]) for j in js],
                           dzs=[(j, D["dz"]) for j in js], dyaws=[(j, D["dyaw"]) for j in js],
                           dpitches=[(j, D["dpitch"]) for j in js], drolls=[(j, D["droll"]) for j in js])
        co = ra.closed_orbit(live)
        p = co + np.array([1e-4, 0, -5e-5, 0, 0, 1e-3])
        self.assertLess(np.max(np.abs(live.track_elements([p])[0] - ref.track_elements([p])[0])[:, :4]), 1e-12)
        self.assertLess(np.max(np.abs(co - ra.closed_orbit(ref))), 1e-10)
        self.assertGreater(np.max(np.abs(co[:4])), 1e-6)   # рассогласование заметно двигает орбиту
        self.assertEqual(live.set_values()[("DROLL", js[0])], D["droll"])
        live.apply_perturb()                               # снять — номинал бит-в-бит
        self.assertTrue(np.array_equal(live.track_elements([p])[0], r0.track_elements([p])[0]))

    def test_orbit_analytic_parallel_restore(self):
        ring = self.ring
        kick = [j for j, k in enumerate(ring.kinds) if k == "kicker"][:4]
        knobs = [f"element.#{j}.hkick" for j in kick] + [f"element.#{kick[0]}.vkick"]
        p = np.array([1e-4, 0, -5e-5, 0, 0, 1e-3])
        before = ring.track_elements([p])[0]
        Rc = self.rs.response(ring, knobs, ["obs.ebpm.x", "obs.ebpm.y"], workers=3)
        Ra = self.rs.response(ring, knobs, ["obs.ebpm.x", "obs.ebpm.y"], method="analytic")
        Rs = self.rs.response(ring, knobs, ["obs.ebpm.x", "obs.ebpm.y"], workers=1)
        self.assertTrue(np.array_equal(Rc.matrix, Rs.matrix))                 # параллельно ≡ последовательно
        sc = np.max(np.abs(Ra.matrix))
        self.assertLess(np.max(np.abs(Rc.matrix - Ra.matrix)) / sc, 3e-5)    # центральная: h² + шум орбиты
        R4 = self.rs.response(ring, knobs, ["obs.ebpm.x", "obs.ebpm.y"], method="fd4", step=1e-5)
        self.assertLess(np.max(np.abs(R4.matrix - Ra.matrix)) / sc, 3e-6)    # 4-й порядок: только шум
        self.assertEqual(Ra.info["evaluations"], 0)                           # все столбцы — аналитика
        self.assertEqual(Rc.matrix.shape, (2 * len(self.idx.monitors()), len(knobs)))
        self.assertTrue(np.array_equal(ring.track_elements([p])[0], before))   # кольцо — прежнее
        self.assertTrue(Rc.rows[0].startswith("obs.ebpm.x@SP01."))
        u = Rc.solve(Rc.matrix[:, 1] * 2e-6)                                   # МНК находит ручку
        self.assertAlmostEqual(u[1], 2e-6, delta=1e-9)

    def test_dispersion_feeddown_design(self):
        import ring_analysis as ra
        ring = self.ring
        tw = ra.twiss(ring)
        mon = self.idx.monitors()
        Rd = self.rs.response(ring, ["beam.delta"], ["orbit.x@BPM"])
        eta = tw["etax"][mon]
        self.assertLess(np.max(np.abs(Rd.matrix[:, 0] - eta)) / np.max(np.abs(eta)), 1e-5)
        q = self.idx.select("und_QF1A")[0][3]
        m = ring.mags[q]
        Rs = self.rs.response(ring, [f"element.#{q}.dx", f"element.#{q}.hkick"], ["obs.ebpm.x"], method="fd4",
                              step=1e-5)
        k1l = float(m.k1) * float(m.L)                     # сдвиг на dx ≡ кик K1L·dx (feed-down)
        np.testing.assert_allclose(Rs.matrix[:, 0], k1l * Rs.matrix[:, 1], rtol=0, atol=2e-5 * np.max(np.abs(Rs.matrix[:, 0])))
        iid = str(ring.machine.elements.instance_id[q])
        # проектная сила — ячейка БД на суррогатной энергии: ядро собирает k1 = QP·mat_G (QP ≈ −84,9, не 1/Bρ
        # проектной энергии). Сверка с самим ядром: кольцо из машины с изменённой ячейкой mat_G
        import copy
        qp = float(mt.QP)
        m2 = copy.deepcopy(ring.machine)
        m2.elements.mat_G[q] += 1e-5
        m2.elements.mat_Gv[q] += 1e-5
        r2 = self.rs.make_ring(m2); self.addCleanup(r2.close)
        self.assertAlmostEqual(float(r2.mags[q].k1) - float(m.k1), qp * 1e-5, delta=1e-12)
        Rg = self.rs.response(ring, [f"design.{iid}.mat_G", f"element.#{q}.k1"], ["optics.nux", "optics.nuy"],
                              step={f"design.{iid}.mat_G": 1e-3 / abs(qp), "k1": 1e-3})   # те же точки Δk = ±10⁻³
        np.testing.assert_allclose(Rg.matrix[:, 0], qp * Rg.matrix[:, 1], rtol=1e-9)

    def test_tunes_chroma_first_order(self):
        import math
        from synchrotronsim import rdt
        ring = self.ring
        R = self.rs.response(ring, ["element.und_QF1A.k1", "element.und_QD2A.k1", "element.und_SF2A.k2"],
                             ["optics.nux", "optics.nuy", "optics.xi_x", "optics.xi_y"])
        opt = rdt.node_optics(ring, nodes=8)

        def s(fam, f):
            js = set(self.idx.select(fam)[0])
            mk = np.array([e in js for e in opt["elem"]])
            return float(np.sum(f(mk) * opt["w"][mk]))
        for c, fam in enumerate(("und_QF1A", "und_QD2A")):      # Δν = ±Σβ·Δk1·L/4π
            self.assertAlmostEqual(R.matrix[0, c] / (s(fam, lambda mk: opt["betax"][mk]) / (4 * math.pi)), 1, delta=2e-4)
            self.assertAlmostEqual(R.matrix[1, c] / (-s(fam, lambda mk: opt["betay"][mk]) / (4 * math.pi)), 1, delta=2e-4)
        xi_x = s("und_SF2A", lambda mk: opt["etax"][mk] * opt["betax"][mk]) / (4 * math.pi)
        xi_y = -s("und_SF2A", lambda mk: opt["etax"][mk] * opt["betay"][mk]) / (4 * math.pi)
        self.assertAlmostEqual(R.matrix[2, 2] / xi_x, 1, delta=2e-3)          # Δξ = ±Σηβ·Δk2·L/4π
        self.assertAlmostEqual(R.matrix[3, 2] / xi_y, 1, delta=2e-3)
        self.assertEqual(R.nonlinearity.shape, (4, 3))

    def test_selectors_cache_around(self):
        import tempfile, shutil
        rs, ring, idx = self.rs, self.ring, self.idx
        from control import bpm_map
        self.assertEqual(idx.names, [e["name"] for e in bpm_map.magnet_entries(ring, bpm_map.DEFAULT_SP[26])])
        fam = idx.select("und_QF1A")[0]
        names = rs.expand(ring, "element.und_QF1A[*].k1")
        self.assertEqual(len(names), len(fam))
        self.assertEqual(idx.select(names[2][len("element."):-len(".k1")])[0], [fam[2]])
        self.assertEqual(idx.select(f"#{fam[0]}")[0], [fam[0]])
        self.assertEqual(sorted(idx.select("fam:und_DL1A")[0]),
                         sorted(j for j, d in enumerate(idx.devs) if d.startswith("und_DL1A_")))
        self.assertEqual(idx.select("kind:monitor")[0], list(idx.monitors()))
        self.assertEqual(idx.select("und_SF*")[0], [j for j, d in enumerate(idx.devs) if d.startswith("und_SF")])
        iid = str(ring.machine.elements.instance_id[fam[0]])
        self.assertEqual(idx.select(f"inst:{iid}")[0], [fam[0]])
        with self.assertRaises(ValueError):
            rs.response(ring, ["element.und_QF1A.k9"], ["optics.nux"])
        with self.assertRaises(ValueError):
            rs.response(ring, ["element.und_QF1A.k1", "element.und_QF1A.k1"], ["optics.nux"])
        with self.assertRaises(ValueError):
            rs.response(ring, ["rf.freq"], ["optics.nux"])                     # кольцо без ВЧ
        d = tempfile.mkdtemp(prefix="ss_resp_"); self.addCleanup(shutil.rmtree, d, True)
        old = rs.CACHE_DIR; rs.CACHE_DIR = d; self.addCleanup(setattr, rs, "CACHE_DIR", old)
        knob = f"element.#{fam[0]}.k1"
        R1 = rs.response(ring, [knob], ["obs.ebpm.x"], cache=True)
        R2 = rs.response(ring, [knob], ["obs.ebpm.x"], cache=True)
        self.assertIn("cached", R2.info); self.assertTrue(np.array_equal(R1.matrix, R2.matrix))
        ring.set_kicks(kicks=[(fam[0], 2e-4)])             # орбита в квадруполе — отклик на k1 есть только около неё
        self.addCleanup(ring.apply_perturb)
        Rc = rs.response(ring, [knob], ["obs.ebpm.x"], around="current", cache=True)
        Rn = rs.response(ring, [knob], ["obs.ebpm.x"], around="clean")
        self.assertNotIn("cached", Rc.info)                # другое состояние ядра — другой отпечаток
        self.assertGreater(np.max(np.abs(Rc.matrix)), 100 * np.max(np.abs(Rn.matrix)))
        self.assertEqual(ring.set_values()[("KICK", fam[0])], 2e-4)   # кик пережил вызов


class TestKnobs(unittest.TestCase):
    """Живые ручки `ring.knob(...)` (synchrotronsim.knobs, §4.4): get/set/add/reset векторно, без пересборки;
    аддитивные каналы считают приращение от описания ядра, «задающие» — от set_values; поза ≡ apply_perturb."""

    @classmethod
    def setUpClass(cls):
        from synchrotronsim import response as rs
        cls.rs = rs
        cls.ring = rs.make_ring(26)

    def tearDown(self):
        self.ring.apply_perturb()

    def test_element_k1_vector_and_family(self):
        import time as _t
        r = self.ring
        k = r.knob("element.und_QF1A[*].k1")
        base = k.get().copy()
        self.assertEqual(len(k), len(self.rs.Index(r).select("und_QF1A")[0]))
        t = base * (1 + 1e-3 * np.arange(len(k)) / len(k))
        k.set(t)
        np.testing.assert_allclose(r.describe()["k1"][k.members], t, rtol=1e-15)
        k.add(2e-3)
        np.testing.assert_allclose(k.get(), t + 2e-3, rtol=1e-15)
        k.reset()
        np.testing.assert_allclose(k.get(), base, rtol=1e-15)
        fam = r.knob("act.quad.und_QF1A.dk")                     # адрес контура: приращение семейства
        self.assertTrue(fam.relative)
        fam.set(1e-3)
        np.testing.assert_allclose(r.describe()["k1"][fam.members] - base, 1e-3, rtol=1e-9)
        r.apply_perturb()                                        # чистое кольцо — эталон киков ниже с RESET
        c = r.knob("element.kind:kicker.hkick")                  # все корректоры — вектор киков
        v = np.linspace(-1e-5, 1e-5, len(c))
        t0 = _t.perf_counter(); c.set(v); dt = _t.perf_counter() - t0
        np.testing.assert_array_equal(c.get(), v)
        self.assertLess(dt, 0.5, f"{len(c)} киков — {dt:.3f} с")
        ref = r.clone(); self.addCleanup(ref.close)
        ref.apply_perturb(kicks=list(zip(c.members.tolist(), v.tolist())))
        p = np.array([1e-4, 0, -5e-5, 0, 0, 1e-3])
        np.testing.assert_array_equal(r.track_elements([p])[0], ref.track_elements([p])[0])
        self.assertEqual(r.knob("act.corr.003.vkick").members.tolist(), [c.members[3]])

    def test_pose_rf_undulator(self):
        r = self.ring
        q = self.rs.Index(r).select("und_QD2A")[0][:3]
        k = r.knob(f"element.#{q[0]}.droll")
        k.set(2e-4)
        ref = r.clone(); self.addCleanup(ref.close)
        ref.apply_perturb(drolls=[(q[0], 2e-4)])
        p = np.array([1e-4, 0, -5e-5, 0, 0, 1e-3])
        np.testing.assert_array_equal(r.track_elements([p])[0], ref.track_elements([p])[0])
        self.assertEqual(k.get()[0], 2e-4)
        g = r.knob("undulator.und_01.gap")
        self.assertAlmostEqual(float(g.get()[0]), 5.0, delta=1e-9)
        g.set(8.0)
        self.assertAlmostEqual(float(g.get()[0]), 8.0, delta=1e-6)
        self.assertLess(r.set_values()[("BSCALE", g.poles[0])], 1.0)    # шире зазор — слабее поле
        rr = self.rs.make_ring(26, rf=True); self.addCleanup(rr.close)
        f = rr.knob("rf.freq", relative=True)
        f.set(10.0)
        self.assertAlmostEqual(rr.rf_frequency() - f._base[0], 10.0, delta=1e-6)
        with self.assertRaises(ValueError):
            r.knob("rf.freq")                                    # кольцо без ВЧ


class TestBpmMoments(unittest.TestCase):
    """Моменты пучка в мониторах со свёрткой в ядре (track_bpm_moments, §4.5): ≡ numpy-свёртке полного track_bpm
    (включая потери), не зависят от числа потоков (бит-в-бит), ext ≡ pipe."""

    def test_moments_match_full_tbt(self):
        import ring_cpp
        from synchrotronsim import response as rs
        r = rs.make_ring(26); self.addCleanup(r.close)
        mon = rs.Index(r).monitors()
        rows = list(mon[::10]) + [int(mon[3])]                   # с повтором и не по порядку — как у track_bpm
        rng = np.random.default_rng(3)
        S = np.zeros((300, 6))
        S[:, 0] = rng.normal(0, 1.5e-3, 300); S[:, 2] = rng.normal(0, 1e-3, 300)   # крупные — часть теряется
        S[:, 5] = rng.normal(0, 1e-3, 300)
        full = r.track_bpm(S, 12, rows)
        mom = r.track_bpm_moments(S, 12, rows)
        ok = np.all(np.isfinite(full), axis=-1)
        n_ref = ok.sum(axis=0)
        np.testing.assert_array_equal(mom["n"], n_ref)
        self.assertLess(int(n_ref.min()), 300)                   # потери есть
        for k in (0, 5, 11):
            for i in range(len(rows)):
                X = full[ok[:, k, i], k, i, :]
                np.testing.assert_allclose(mom["mean"][k, i], X.mean(axis=0), rtol=1e-12, atol=1e-18)
                C = np.cov(X.T, ddof=0)
                s = np.sqrt(np.clip(np.diag(C), 0, None)); m_ = np.abs(X.mean(axis=0))
                tol = 1e-9 * np.outer(s, s) + 1e-13 * (np.outer(s, m_) + np.outer(m_, s))   # σσ + округление средних
                self.assertTrue(np.all(np.abs(mom["cov"][k, i] - C) <= tol + 1e-30),
                                np.max(np.abs(mom["cov"][k, i] - C) - tol))
        r.set_threads(1)
        m1 = r.track_bpm_moments(S, 12, rows)
        r.set_threads(0)
        for key in ("n", "mean", "cov"):
            np.testing.assert_array_equal(m1[key], mom[key])
        rp = ring_cpp.CppRing(lattice=26, design_mev=6000.0, nsl=8, order=4, backend="pipe"); self.addCleanup(rp.close)
        mp = rp.track_bpm_moments(S, 12, rows)
        for key in ("n", "mean", "cov"):
            np.testing.assert_array_equal(mp[key], mom[key])


class TestMachineVariant(unittest.TestCase):
    """Вариант машины как дельта (synchrotronsim.variant, §3.3): тот же розыгрыш, что errors.perturbed_workspace;
    поза и поле мультиполей живыми командами ≡ пересобранному кольцу из рабочей папки; поле секторного изгиба — FSE
    (≡ пересборке у диполя); базовые возмущения переживают apply_perturb; файл туда-обратно."""

    def test_variant_equals_workspace_and_fse(self):
        import tempfile, shutil, copy
        import errors, ring_cpp, ring_analysis as ra
        from synchrotronsim import response as rs
        from synchrotronsim.variant import MachineVariant
        tol0 = errors.load_tolerances()
        tol = {k: dict(v) for k, v in tol0.items()}
        for k in ("dipole", "dq"):                          # поле изгибов — отдельно ниже (FSE)
            if k in tol:
                tol[k]["field_pct"] = 0.0
        grd, bod = errors.girders_by_gap(26), errors.magnet_bodies(26)
        base = rs.make_ring(26); self.addCleanup(base.close)
        v = MachineVariant.sample(26, 7, tol, girders=grd, bodies=bod)
        self.assertGreater(len(v.instance_ids), 4000)
        rv = v.on(base); self.addCleanup(rv.close)
        d = tempfile.mkdtemp(prefix="ss_var_"); self.addCleanup(shutil.rmtree, d, True)
        errors.perturbed_workspace(26, 7, tol, d, girders=grd, bodies=bod)
        rw = ring_cpp.CppRing(lattice=26, ws=d, design_mev=6000.0, nsl=8, order=4); self.addCleanup(rw.close)
        cv, cw = ra.closed_orbit(rv), ra.closed_orbit(rw)
        ov, ow = rv.track_elements([cv])[0][:, [0, 2]], rw.track_elements([cw])[0][:, [0, 2]]
        self.assertGreater(np.max(np.abs(ow)), 1e-4)                    # машина с ошибками — орбита ~мм
        self.assertLess(np.max(np.abs(ov - ow)) / np.max(np.abs(ow)), 1e-7)
        rv.apply_perturb()                                              # базовые возмущения переживают RESET
        self.assertTrue(np.allclose(ra.closed_orbit(rv), cv, atol=1e-10))
        p = np.array([1e-4, 0, -5e-5, 0, 0, 1e-3])
        fresh = rs.make_ring(26); self.addCleanup(fresh.close)
        self.assertTrue(np.array_equal(base.track_elements([p])[0], fresh.track_elements([p])[0]))  # база чиста
        f = os.path.join(d, "v.json"); v.save(f); v2 = MachineVariant.load(f)
        self.assertEqual(v2.commands(base), v.commands(base))
        # поле главного диполя: FSE ≡ пересборке с mat_* ×(1+δ)
        m = base.machine
        devs = [str(x) for x in m.elements.device_type]
        j = next(i for i, k in enumerate(m.elements.kind) if k == "dipole" and devs[i].startswith("und_DL") and i > 100)
        vf = MachineVariant(26, None, [str(m.elements.instance_id[j])], np.zeros((1, 6)), np.array([1e-3]))
        self.assertEqual(vf.commands(base), [("FSE", j, 1e-3)])
        r1 = vf.on(base); self.addCleanup(r1.close)
        m2 = copy.deepcopy(m)
        for c in ("mat_B", "mat_G", "mat_Gv", "mat_S", "mat_O"):
            getattr(m2.elements, c)[j] *= 1.001
        r2 = rs.make_ring(m2); self.addCleanup(r2.close)
        mon = rs.Index(base).monitors()
        o1 = r1.track_elements([ra.closed_orbit(r1)])[0][mon, 0]
        o2 = r2.track_elements([ra.closed_orbit(r2)])[0][mon, 0]
        self.assertLess(np.max(np.abs(o1 - o2)) / np.max(np.abs(o2)), 1e-4)


class TestScreenVideo(unittest.TestCase):
    """Запись экранов в прогон (control.screens): подписка `screen.<id>` в пакетном прогоне — кадр на окно,
    артефакт с кадрами и спектрами, анимация GIF, ряды E₁/зазора; у кокпита Runner берёт готовые фоновые кадры
    и один и тот же кадр второй раз не пишет."""

    def test_simulation_records_frames_and_gif(self):
        import tempfile, shutil, dataclasses, io
        from PIL import Image
        from synchrotronsim.experiment import Experiment
        from synchrotronsim.simulation import Simulation
        from synchrotronsim.run import Watch
        from synchrotronsim.store import open_store
        tmp = tempfile.mkdtemp(prefix="ss_scrvid_"); self.addCleanup(shutil.rmtree, tmp, True)
        exp = Experiment.from_fb(3, smoke=True)
        exp = dataclasses.replace(exp, record=list(exp.record) + [
            Watch("screen.SCR_und_01", every=1, params="quantity=flux;res=21")])
        exp.run.steps = 36                                   # окно 9 шагов → 4 окна → 4 кадра
        m = open_store().machine(exp.lattice_id)
        run = Simulation(exp, root=tmp, legacy_fb=False, machine=m, progress=None).run()
        A = run.load_artifact("screen_SCR_und_01")
        self.assertEqual(A["frames"].shape, (4, 21, 21))
        self.assertTrue(np.all(np.isfinite(A["frames"])) and float(A["frames"].max()) > 0)
        self.assertEqual(A["spectrum_flux"].shape[0], 4)
        self.assertTrue(np.all(np.diff(A["t"]) > 0))
        with open(os.path.join(run.path, "artifacts", "screen_SCR_und_01.gif"), "rb") as f:
            g = f.read()
        self.assertEqual(Image.open(io.BytesIO(g)).n_frames, 4)
        from synchrotronsim.viz import mp4_available
        if mp4_available():                                           # то же видео H.264 рядом с GIF
            with open(os.path.join(run.path, "artifacts", "screen_SCR_und_01.mp4"), "rb") as f:
                self.assertEqual(f.read(12)[4:8], b"ftyp")
        step, t, e1 = run.series("rec.screen_SCR_und_01.e1_keV")
        self.assertEqual(len(step), 4)
        self.assertAlmostEqual(float(e1[0]), 7.008, delta=0.01)   # E₁ при зазоре 5 мм

    def test_runner_takes_ready_frames_once(self):
        import tempfile, shutil, io
        from PIL import Image
        from synchrotronsim.experiment import Experiment
        from synchrotronsim.simulation import Runner, build_session
        from synchrotronsim.store import open_store
        tmp = tempfile.mkdtemp(prefix="ss_scrrun_"); self.addCleanup(shutil.rmtree, tmp, True)
        m = open_store().machine(26)
        S = build_session(Experiment.cockpit(lattice=26, settle_turns=20), machine=m)
        self.addCleanup(S.close)
        R = Runner(S.sch, run_root=tmp)
        a = {"heatmap": [[0.0, 1.0], [2.0, 3.0]], "extent": [-1, 1, -1, 1], "gap": 5.0, "e1": 7.0, "quantity": "flux"}
        b = dict(a, heatmap=[[1.0, 1.0], [2.0, 4.0]], gap=6.0)
        seq = [None, a, a, dict(a, computing=True, heatmap=None), b]
        R.screen_source = lambda addr: seq.pop(0)
        self.assertTrue(R.watch("screen.SCR_und_01"))
        R.set_recording(True)
        for k in range(5):
            R.record_tick(k)
        run = R.run
        R.set_recording(False)
        A = run.load_artifact("screen_SCR_und_01")
        self.assertEqual(list(A["step"]), [1, 4])               # пустой, повтор и «считается» — не кадры
        self.assertEqual(list(A["gap_mm"]), [5.0, 6.0])
        with open(os.path.join(run.path, "artifacts", "screen_SCR_und_01.gif"), "rb") as f:
            g = f.read()
        self.assertEqual(Image.open(io.BytesIO(g)).n_frames, 2)


class TestPackaging(unittest.TestCase):
    """Установка пакетом (pip install . → scikit-build-core, Linux/Colab): самопроверка ядра без данных, список
    модулей корня в колесе покрывает импорты библиотеки, документ машины выгружается и читается, pyproject.toml цел."""

    ROOT = os.path.dirname(os.path.abspath(__file__))

    def _wheel_modules(self, var="SS_ROOT_MODULES"):
        import re
        txt = open(os.path.join(self.ROOT, "CMakeLists.txt"), encoding="utf-8").read()
        body = re.search(r"set\(" + var + r"(.*?)\)", txt, re.S).group(1)
        return {t[:-3] for t in body.split() if t.endswith(".py")}

    def test_wheel_covers_experiment_runtime(self):
        """По факту: опыт с ондулятором, экраном, ПИД и самописцем (tbt, composite, optics), паспорт, сцена —
        загруженные модули корня и undulators/ все в колесе (SS_ROOT_MODULES, SS_UND_MODULES)."""
        import subprocess
        code = (
            "import os, sys, tempfile; root = sys.argv[1]; sys.path.insert(0, root); os.chdir(root)\n"
            "import numpy as np\n"
            "from synchrotronsim import lattice as lt, passport as pp, viz, recording\n"
            "from synchrotronsim.experiment import Experiment, PlantSpec, LoopSpec, RunLimits\n"
            "from synchrotronsim.simulation import Simulation\n"
            "from synchrotronsim.run import Watch\n"
            "import math\n"
            "ang = 2 * math.pi / 16\n"
            "lat = lt.Lattice('t', energy_mev=1000.0, rf=(1.0, 20))\n"
            "for i in range(8):\n"
            "    c = [lt.Drift(0.5), lt.Quad('QF', 0.2, 2.5), lt.Drift(0.3), lt.Bend('B', 1.0, ang), lt.Drift(0.3),\n"
            "         lt.Quad('QD', 0.2, -2.5), lt.Drift(0.3), lt.Bend('B', 1.0, ang), lt.Drift(0.3), lt.Monitor('BPM'),\n"
            "         lt.Drift(0.05), lt.Kicker('HC'), lt.Drift(0.15)]\n"
            "    if i == 0:\n"
            "        lat.undulator(0.02, 20, B0=0.8, name='U1', gap_mm=6.0); lat.add(lt.Drift(0.1)); c = c[1:]\n"
            "    lat.extend(c)\n"
            "lat.screen('SCR_U1', 'U1', dist_m=10.0)\n"
            "m = lat.machine(1600); tmp = tempfile.mkdtemp()\n"
            "for kind in ('tbt', 'composite', 'optics'):\n"
            "    kw = dict(nsl=4, settle_turns=10, n_part=4) if kind != 'optics' else dict(nsl=4)\n"
            "    rec = [Watch('obs.ebpm.x:rms'), Watch('screen.SCR_U1', every=1, params='quantity=flux;res=21')] "
            "if kind == 'tbt' else []\n"
            "    loops = [LoopSpec('fb', kind='pid_svd', sensor='ebpm.x', actuator='hkick', params=dict(ki=0.3))] "
            "if kind == 'tbt' else []\n"
            "    Simulation(Experiment(name='c', lattice_id=1600, plant=PlantSpec(kind, kw), loops=loops, record=rec,\n"
            "               run=RunLimits(steps=18)), root=tmp, machine=m, progress=None).run()\n"
            "pp.passport(lat); s = viz.Scene(lat); s.track(np.zeros((1, 6)), 1)\n"
            "und = os.path.join(root, 'undulators')\n"
            "def where(mo):\n"
            "    return os.path.dirname(os.path.abspath(mo.__file__)).lower()\n"
            "mods = [m_ for m_ in list(sys.modules.values()) if getattr(m_, '__file__', None)]\n"
            "print('ROOT', ' '.join(sorted(os.path.basename(m_.__file__)[:-3] for m_ in mods if where(m_) == root.lower())))\n"
            "print('UND', ' '.join(sorted(os.path.basename(m_.__file__)[:-3] for m_ in mods if where(m_) == und.lower())))\n")
        r = subprocess.run([sys.executable, "-c", code, self.ROOT], capture_output=True, text=True, encoding="utf-8",
                           env={**os.environ, "PYTHONIOENCODING": "utf-8"}, timeout=1200)
        self.assertEqual(r.returncode, 0, r.stderr[-3000:])
        lines = {ln.split(" ", 1)[0]: set(ln.split()[1:]) for ln in r.stdout.splitlines() if ln.startswith(("ROOT", "UND"))}
        self.assertFalse(lines["ROOT"] - self._wheel_modules(), f"модули корня вне колеса: {sorted(lines['ROOT'] - self._wheel_modules())}")
        und = self._wheel_modules("SS_UND_MODULES")
        self.assertFalse(lines["UND"] - und, f"модули undulators/ вне колеса: {sorted(lines['UND'] - und)}")

    def test_selfcheck_engine(self):
        from synchrotronsim import selfcheck
        out = selfcheck.check_engine(verbose=False)
        self.assertLess(out["fodo_vs_matrices"], 1e-6)
        self.assertTrue(out["openmp_bitwise"])

    def test_wheel_module_list_covers_imports(self):
        import subprocess
        mods = self._wheel_modules()
        for mname in mods:
            self.assertTrue(os.path.exists(os.path.join(self.ROOT, mname + ".py")), mname)
        code = ("import os, sys; root = sys.argv[1]; sys.path.insert(0, root)\n"
                "import synchrotronsim, synchrotronsim.response, synchrotronsim.selfcheck, synchrotronsim.documents\n"
                "import synchrotronsim.rdt, synchrotronsim.coupling, synchrotronsim.spectral, synchrotronsim.drivers\n"
                "import ring_cpp, ring_analysis, ring_matrix, ring_map, ring_response, loco, touschek, errors, undulator_sr\n"
                "print(' '.join(sorted(os.path.basename(m.__file__)[:-3] for m in list(sys.modules.values())\n"
                "      if getattr(m, '__file__', None) and os.path.dirname(os.path.abspath(m.__file__)) == root)))")
        r = subprocess.run([sys.executable, "-c", code, self.ROOT], capture_output=True, text=True, encoding="utf-8",
                           env={**os.environ, "PYTHONIOENCODING": "utf-8"})
        self.assertEqual(r.returncode, 0, r.stderr[-2000:])
        loaded = set(r.stdout.split())
        self.assertFalse(loaded - mods, f"модули корня вне колеса (SS_ROOT_MODULES): {sorted(loaded - mods)}")

    def test_machine_document_cli(self):
        import tempfile, shutil, io, contextlib
        from synchrotronsim import documents
        from synchrotronsim.store import open_store
        d = tempfile.mkdtemp(prefix="ss_doc_"); self.addCleanup(shutil.rmtree, d, True)
        p = os.path.join(d, "m26.ssmachine")
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(documents.main(["export", "26", p]), 0)
            self.assertEqual(documents.main(["info", p]), 0)
        m = documents.load_machine(p)
        self.assertEqual(m.fingerprint, open_store().machine(26).fingerprint)
        self.assertTrue(str(m.source).startswith("document:"))

    def test_pyproject(self):
        import tomllib
        with open(os.path.join(self.ROOT, "pyproject.toml"), "rb") as f:
            pp = tomllib.load(f)
        self.assertEqual(pp["build-system"]["build-backend"], "scikit_build_core.build")
        self.assertTrue(any(r.startswith("nanobind") for r in pp["build-system"]["requires"]))
        self.assertEqual(pp["tool"]["scikit-build"]["wheel"]["packages"], ["synchrotronsim", "control"])
        self.assertIn("numpy>=1.24", pp["project"]["dependencies"])


class TestMultipoles(unittest.TestCase):
    """Мультиполи произвольного порядка со скью (конвенция MAD-X): таблица Machine.multipoles ≡ живые команды
    DMN/DMS (бит-в-бит), RESET снимает; кик-тело C++ ≡ Python-эталон бит-в-бит; CSV-путь сервера ≡ модель; свёртка
    нормальных 1–3 и скью-1 в k1/k2/k3/ks; тонкий мультиполь; документ и отпечаток (без мультиполей — прежний);
    ручки b<n>/a<n> и отклик; pyAT ≡ ядро на толстом и тонком мультиполе; знак скью в обмене (J₁ = −ks)."""

    LAT = 2
    ST = np.array([[1.5e-3, 1e-4, -8e-4, 2e-4, 0.0, 1e-3], [-2e-3, -1e-4, 1.2e-3, -1e-4, 0.0, -5e-4]], float)

    @classmethod
    def setUpClass(cls):
        import dataclasses
        import ring_cpp as rc
        from synchrotronsim import db
        from synchrotronsim.model import MultipoleTable
        cls.M = db.open_db().machine(cls.LAT)
        E = cls.M.elements; kinds = list(E.kind)
        cls.jq = [i for i, k in enumerate(kinds) if k == "quad"][3]
        cls.js = [i for i, k in enumerate(kinds) if k == "sext"][2]
        cls.jd = [i for i, k in enumerate(kinds) if k == "dipole"][1]
        cls.jk = [i for i, k in enumerate(kinds) if k == "quad"][5]
        iid = lambda j: str(E.instance_id[j])
        cls.rows = [(iid(cls.jq), 4, 20.0, 0.0), (iid(cls.jq), 1, 0.0, 5e-4), (iid(cls.jq), 0, 1e-5, -2e-5),
                    (iid(cls.js), 2, 0.0, 0.3), (iid(cls.js), 5, 1e3, -2e3), (iid(cls.js), 3, 5.0, 3.0),
                    (iid(cls.jd), 1, 2e-4, 0.0), (iid(cls.jd), 2, 0.0, 0.05), (iid(cls.jd), 0, 0.0, 1e-6),
                    (iid(cls.jk), 0, 2e-7, -3e-7), (iid(cls.jk), 3, 0.0, 3.0)]
        r = cls.rows
        cls.T = MultipoleTable(instance_id=np.array([x[0] for x in r], dtype=object), order=np.array([x[1] for x in r]),
                               normal=np.array([x[2] for x in r], float), skew=np.array([x[3] for x in r], float))
        cls.M2 = dataclasses.replace(cls.M, multipoles=cls.T, fingerprint="")
        cls.r0 = rc.CppRing(lattice=cls.LAT, machine=cls.M, backend="ext")
        cls.r1 = rc.CppRing(lattice=cls.LAT, machine=cls.M2, backend="ext")

    @classmethod
    def tearDownClass(cls):
        cls.r0.close(); cls.r1.close()

    def _live(self):
        cmds = []
        for iid, n, a, b in self.rows:
            j = int(np.nonzero(self.M.elements.instance_id == iid)[0][0])
            if a:
                cmds.append((j, n, False, -mt.QP * a if n == 0 else mt.QP * a))
            if b:
                cmds.append((j, n, True, mt.QP * b))
        return cmds

    def test_table_equals_live_and_reset(self):
        base = self.r0.track(self.ST, 2)
        tab = self.r1.track(self.ST, 2)
        self.assertGreater(np.abs(tab - base).max(), 1e-6)
        self.r0.apply_perturb(mpoles=self._live())
        try:
            self.assertTrue(np.array_equal(self.r0.track(self.ST, 2), tab))      # бит-в-бит
            self.assertEqual(self.r0.fingerprint(), self.r1.fingerprint())
        finally:
            self.r0.apply_perturb()
        self.assertTrue(np.array_equal(self.r0.track(self.ST, 2), base))

    def test_fold_and_spectrum(self):
        D0, D1 = self.r0.describe(), self.r1.describe()
        QP = mt.QP
        # нормальный 1 диполя → k1 сектора; скью-1 квада → ks = −J₁
        self.assertEqual(D1["k1"][self.jd], D0["k1"][self.jd] + QP * 2e-4)
        self.assertEqual(D1["ks"][self.jq], -(QP * 5e-4))
        self.assertEqual(D1["k3"][self.js], D0["k3"][self.js] + QP * 5.0)
        sp = self.r1.multipoles()
        K, J = sp[self.jq]
        self.assertAlmostEqual(K[4], QP * 20.0, delta=1e-9 * abs(QP * 20.0))
        self.assertEqual(K[0], -QP * 1e-5)                   # нормальный «диполь» таблицы ≡ mat_B (Δpx = +QP·b·L)
        self.assertEqual(J[0], QP * -2e-5)
        self.assertEqual(J[1], QP * 5e-4)
        K, J = sp[self.js]
        self.assertEqual(J[2], QP * 0.3); self.assertEqual(K[5], QP * 1e3); self.assertEqual(J[5], QP * -2e3)
        self.assertEqual(len(self.r0.multipoles()[self.jq][0]), 4)              # без мультиполей — только k1…k3

    def test_cpp_python_kick_body_bitwise(self):
        py = self.r1._python_ring(); mags = py.mags
        el = np.asarray(self.r1.track_elements(self.ST))
        for j in (self.jq, self.js, self.jk):
            self.assertTrue(mags[j].mp_on and mags[j].kick_sector)
            for p in range(len(self.ST)):
                cj = np.asarray(self.r1.junction(np.asarray([el[p, j - 1]]), mags[j - 1].fr_out, mags[j].fr_in))[0]
                out = np.asarray(mags[j].body(tuple(map(float, cj))))
                self.assertTrue(np.array_equal(out, el[p, j]), f"элемент {j}: {np.abs(out - el[p, j]).max()}")
        j = self.jd                                           # сектор: тождество сложения углов ядра (~1e-15)
        cj = np.asarray(self.r1.junction(np.asarray([el[0, j - 1]]), mags[j - 1].fr_out, mags[j].fr_in))[0]
        np.testing.assert_allclose(mags[j].body(tuple(map(float, cj))), el[0, j], atol=1e-13)

    def test_thin_multipole(self):
        """Элемент нулевой длины: интегральные Kₙ/Jₙ, Δpx = −Re S, Δpy = +Im S (S Горнером)."""
        import matrix_tracker as m_t
        m = object.__new__(m_t.Magnet)
        m.Leff = m.L = 0.0; m.k1 = m.k1v = m.k2 = m.k3 = 0.0
        m.add_multipole(2, False, 3.0, derive=False); m.add_multipole(1, False, 0.5, derive=False)
        m.add_multipole(0, True, 1e-4, derive=False); m.add_multipole(4, True, 2e3, derive=False)
        self.assertEqual((m.k1, m.ks), (0.0, 0.0))                              # тонкий — без свёртки
        x, y = 1.2e-3, -0.7e-3
        S = (0.5 * (x + 1j * y) + 3.0 / 2 * (x + 1j * y) ** 2 + 1j * 1e-4 + 1j * 2e3 / 24 * (x + 1j * y) ** 4)
        out = m.body((x, 1e-5, y, -2e-5, 0.0, 0.0))
        self.assertAlmostEqual(out[1], 1e-5 - S.real, delta=1e-18)
        self.assertAlmostEqual(out[3], -2e-5 + S.imag, delta=1e-18)
        self.assertEqual((out[0], out[2]), (x, y))

    def test_documents_and_fingerprint(self):
        import dataclasses
        from synchrotronsim import documents
        from synchrotronsim.model import MultipoleTable
        self.assertIsNone(self.M.multipoles)
        same = dataclasses.replace(self.M, multipoles=MultipoleTable.empty(), fingerprint="")
        self.assertEqual(same.fingerprint, self.M.fingerprint)               # пусто — прежний отпечаток
        self.assertNotEqual(self.M2.fingerprint, self.M.fingerprint)
        env, arr = documents.machine_document(self.M)
        self.assertFalse(any(k.startswith("multipoles.") for k in arr))
        env, arr = documents.machine_document(self.M2)
        back = documents.machine_from_document(env, arr)
        self.assertEqual(back.fingerprint, self.M2.fingerprint)
        self.assertEqual(list(back.multipoles.order), list(self.T.order))

    def test_csv_path_server_equals_model(self):
        import csv, shutil, tempfile, ring_cpp as rc
        from synchrotronsim import db
        ws = tempfile.mkdtemp(prefix="ss_mp_")
        try:
            tb = os.path.join(ws, "tables"); os.makedirs(tb)
            src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "workspace", "tables")
            for f in os.listdir(src):
                if f.endswith(".csv"):
                    shutil.copyfile(os.path.join(src, f), os.path.join(tb, f))
            E = self.M.elements
            iq, is_ = str(E.instance_id[self.jq]), str(E.instance_id[self.js])
            p = os.path.join(tb, "lattice_configs.csv")
            with open(p, encoding="utf-8") as f:
                rows = list(csv.reader(f, delimiter=";"))
            rows[0] += ["mat_Gs", "mat_Bs"]
            ci, cl = rows[0].index("instance_id"), rows[0].index("lattice_id")
            for r in rows[1:]:
                r += ["0,0004", "2e-6"] if (r[cl] == str(self.LAT) and r[ci] == iq) else ["", ""]
            with open(p, "w", encoding="utf-8", newline="") as f:
                csv.writer(f, delimiter=";").writerows(rows)
            with open(os.path.join(tb, "multipoles.csv"), "w", encoding="utf-8", newline="") as f:
                w = csv.writer(f, delimiter=";")
                w.writerow(["lattice_id", "instance_id", "order", "normal", "skew"])
                w.writerows([[self.LAT, iq, 4, "20.0", ""], [self.LAT, is_, 2, "", "0.3"],
                             [self.LAT, is_, 6, "1e4", "-2e4"], [self.LAT, iq, 1, "0", "0.0001"]])
            Mo = db.open_db(overlay=tb).machine(self.LAT)
            self.assertEqual(len(Mo.multipoles), 6)
            rp = rc.CppRing(lattice=self.LAT, ws=ws + os.sep, backend="pipe")
            rx = rc.CppRing(lattice=self.LAT, ws=ws + os.sep, backend="ext")
            try:
                self.assertTrue(np.array_equal(rp.track(self.ST, 2), rx.track(self.ST, 2)))
                self.assertEqual(rp.fingerprint(), rx.fingerprint())
                np.testing.assert_array_equal(rp.multipoles()[self.js][1], rx.multipoles()[self.js][1])
                self.assertEqual(rx.multipoles()[self.jq][1][1], mt.QP * 0.0004 + mt.QP * 0.0001)   # столбец + таблица
            finally:
                rp.close(); rx.close()
            with open(os.path.join(tb, "multipoles.csv"), "a", encoding="utf-8", newline="") as f:
                csv.writer(f, delimiter=";").writerow([self.LAT, "999999", 3, "1", ""])
            with self.assertRaises(ValueError):
                db.open_db(overlay=tb).machine(self.LAT)
        finally:
            shutil.rmtree(ws, ignore_errors=True)

    def test_knobs_and_response(self):
        r = self.r0
        k = r.knob(f"element.#{self.js}.a2")
        self.assertEqual(k.unit, "1/м^3")
        self.assertEqual(float(k.get()[0]), 0.0)
        try:
            k.set(mt.QP * 0.3)
            self.assertEqual(float(k.get()[0]), mt.QP * 0.3)
            ref = self.r1.multipoles()[self.js][1][2]
            self.assertEqual(r.multipoles()[self.js][1][2], ref)
            a1 = r.knob(f"element.#{self.jq}.a1")
            a1.set(0.01)
            self.assertEqual(float(r.describe()["ks"][self.jq]), -0.01)        # a1 = J₁ = −ks
            b1 = r.knob(f"element.#{self.jq}.b1")
            self.assertEqual(float(b1.get()[0]), float(r.describe()["k1"][self.jq]))
        finally:
            r.apply_perturb()
        R = r.response([f"element.#{self.js}.a0", f"element.#{self.jq}.b0"], ["orbit.y", "orbit.x"], around="clean")
        self.assertEqual(R.matrix.shape[1], 2)
        self.assertTrue(np.all(np.isfinite(R.matrix)))

    def test_exchange_skew_sign_and_pyat(self):
        from synchrotronsim import exchange as xc
        els = xc.element_list(self.r1)
        e = next(e for e in els if e.get("j") == self.jq)
        self.assertEqual(e["J"][1], -e["ks"])
        self.assertIn(f"k1s={-e['ks']!r}", xc.to_madx(self.r1))
        if not _have("at"):
            self.skipTest("нет pyAT")
        import at
        r = self.r1
        pos = {x["j"]: i for i, x in enumerate(els) if x.get("j") is not None}
        lat = xc.to_pyat(r, exact=True); lat.disable_6d()
        el = np.asarray(r.track_elements(self.ST))
        for j in (self.jq, self.js, self.jk):
            sub = at.Lattice(lat[pos[j - 1] + 1: pos[j] + 1], energy=lat.energy, periodicity=1); sub.disable_6d()
            for p in range(len(self.ST)):
                z = el[p, j - 1]
                z6 = np.array([[z[0], z[1], z[2], z[3], z[5], 0.0]]).T.copy(order="F")
                out = at.lattice_pass(sub, z6, 1)[:, 0, 0, 0]
                np.testing.assert_allclose(out[:4], el[p, j][:4], atol=1e-12)


class TestCorrectorModel(unittest.TestCase):
    """Многообмоточный корректор (synchrotronsim.corrector): линейная модель linear_coupling → нормальные и скью-
    компоненты всех порядков модели; живые ручки токов ≡ Machine с токами (одна обмотка — бит-в-бит); ток читается
    по полю ядра и снимается RESET; обратная задача (чистый горизонтальный кик); ручка тока в отклике."""

    LAT = 3

    @classmethod
    def setUpClass(cls):
        import ring_cpp as rc
        from synchrotronsim import db, corrector as cr
        cls.cr = cr
        cls.M = db.open_db().machine(cls.LAT)
        cls.model = cr.CorrectorModel.load()
        cls.js = [j for j in range(len(cls.M.elements)) if cr.corrector_windings(cls.M, j)]
        cls.r = rc.CppRing(lattice=cls.LAT, machine=cls.M, backend="ext")

    @classmethod
    def tearDownClass(cls):
        cls.r.close()

    def test_model_components_and_windings(self):
        m = self.model
        self.assertEqual(m.windings, ("c1", "c2", "c3", "c4", "main"))
        for c in ((0, False), (0, True), (1, False), (1, True), (2, False), (2, True)):
            self.assertIn(c, m.components)
        self.assertTrue(self.js)
        self.assertEqual(set(self.cr.corrector_windings(self.M, self.js[0])), set(m.windings))
        dq = [j for j in range(len(self.M.elements)) if str(self.M.elements.kind[j]) == "dq"]
        if dq:
            self.assertEqual(self.cr.corrector_windings(self.M, dq[0]), {})          # обмотки DQ — не корректор
        f = m.fields({"main": 1.0}, 0.1)
        self.assertEqual(f[(0, True)], 0.0)                     # main: скью закреплён нулём симметрией обмотки
        A = m.matrix(0.1)
        self.assertEqual(np.linalg.matrix_rank(A), 5)           # пять обмоток — пять независимых сочетаний
        L = 0.1
        th = 1e-4 / (mt.QP * L)
        tg = {c: 0.0 for c in m.components}
        tg[(0, False)] = th
        I = m.currents(tg, leff=L)
        got = m.fields(I, L)
        self.assertAlmostEqual(got[(0, False)] / th, 1.0, delta=1e-3)
        self.assertLess(abs(got[(1, False)]) * 0.01, 1e-3 * abs(th))   # квадруполь на 1 см ≪ диполя

    def test_live_currents_equal_machine_and_reset(self):
        j = self.js[0]
        st = np.array([[1e-3, 1e-4, -5e-4, 2e-4, 0.0, 1e-3], [-1e-3, 0, 2e-4, 0, 0.0, 0.0]], float)
        M1 = self.cr.with_currents(self.M, {j: {"c2": 0.8}}, self.model)
        import ring_cpp as rc
        r1 = rc.CppRing(lattice=self.LAT, machine=M1, backend="ext")
        try:
            base = np.asarray(self.r.track_elements(st))
            k = self.r.knob(f"element.#{j}.I_c2")
            self.assertEqual(float(k.get()[0]), 0.0)
            k.set(0.8)
            a = np.asarray(self.r.track_elements(st)); b = np.asarray(r1.track_elements(st))
            self.assertTrue(np.array_equal(a, b, equal_nan=True))                # одна обмотка — бит-в-бит
            self.assertAlmostEqual(float(k.get()[0]), 0.8, delta=1e-12)
            self.assertEqual(self.r.fingerprint(), r1.fingerprint())
            km = self.r.knob(f"element.#{j}.I_main")
            km.set(0.25)
            self.assertAlmostEqual(float(km.get()[0]), 0.25, delta=1e-12)
            self.assertAlmostEqual(float(k.get()[0]), 0.8, delta=1e-12)         # МНК разделяет обмотки
            self.assertNotEqual(np.nanmax(np.abs(a - base)), 0.0)
        finally:
            self.r.apply_perturb(); r1.close()
        self.assertEqual(float(k.get()[0]), 0.0)
        self.assertTrue(np.array_equal(np.asarray(self.r.track_elements(st)), base, equal_nan=True))

    def test_current_knob_in_response(self):
        j = self.js[0]
        R = self.r.response([f"element.#{j}.I_main", f"element.#{j}.I_c1"],
                            [f"trajectory.x@#{j + 2}", f"trajectory.y@#{j + 2}"], around="clean")
        self.assertEqual(R.matrix.shape, (2, 2))
        self.assertTrue(np.all(np.isfinite(R.matrix)))
        self.assertGreater(abs(R.matrix[0, 0]), 0.0)            # main — горизонтальный кик
        self.assertGreater(abs(R.matrix[1, 1]), 0.0)            # c1 — в т.ч. вертикальный
        self.assertEqual(R.col_units, ["А", "А"])


class TestLatticeBuilder(unittest.TestCase):
    """Конструктор решётки (synchrotronsim.lattice): .lte Сибири ≡ решётка 2 БД (геометрия, силы, частоты); FODO
    руками ≡ матрицы толстых линз; TILT ≡ правило MAD-X (π/4 ⇒ J₁ = −K₁); CSV-папка ≡ Machine (сервер бит-в-бит);
    разбор .lte: вложенные линии, повторы, обращение, тонкий MULT, RFCA → резонатор и паспорт ВЧ, отчёт о
    неперенесённом."""

    LTE_SIB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "workspace", "lte", "configuration_v3_syberia",
                           "s2lattice.lte")

    @staticmethod
    def _fodo(n=8, k=1.0, special=None):
        from synchrotronsim import lattice as lt
        qf = lt.Quad("QF", 0.3, k1=k); qd = lt.Quad("QD", 0.3, k1=-k)
        b = lt.Bend("B", 1.0, angle=2 * math.pi / (2 * n))
        cell = [qf, lt.Drift(0.5), b, lt.Drift(0.5), qd, lt.Drift(0.5), b, lt.Drift(0.5)]
        els = []
        for i in range(n):
            els += cell
            if special is not None and i == n // 2:
                els += [special]
        return lt.Lattice("FODO", els, energy_mev=1000.0)

    def test_siberia_lte_equals_db(self):
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import db, lattice as lt
        lat = lt.from_lte(self.LTE_SIB, energy_mev=3000.0, rf=(2.5, 75), superperiods=6)
        c = lat.closure()
        self.assertTrue(c["closed"]); self.assertEqual(lat.report, {})
        M, Md = lat.machine(900), db.open_db().machine(2)
        E, Ed = M.elements, Md.elements
        mag = [j for j in range(len(E)) if str(E.kind[j]) != "monitor"]
        self.assertEqual(len(mag), len(Ed))
        self.assertEqual(sum(1 for k in E.kind if k == "monitor"), 24)
        for col, tol in (("x", 1e-9), ("y", 1e-9), ("yaw", 1e-9), ("mat_B", 1e-15), ("mat_G", 1e-15),
                         ("eff_length", 0.0), ("edge1", 0.0), ("edge2", 0.0)):
            np.testing.assert_allclose(np.asarray(getattr(E, col), float)[mag], np.asarray(getattr(Ed, col), float),
                                       atol=tol, rtol=0, err_msg=col)
        self.assertEqual(M.meta.design_energy_mev, 3000.0); self.assertEqual(M.meta.rf_harmonic, 75)
        r = rc.CppRing(machine=M, backend="ext", radiation="off", apertures=None)
        r2 = rc.CppRing(lattice=2, backend="ext", radiation="off", apertures=None)
        try:
            tw, tw2 = ra.twiss(r), ra.twiss(r2)
            self.assertAlmostEqual(r.circumference, r2.circumference, delta=1e-9)
            self.assertAlmostEqual(tw["nux"], tw2["nux"], delta=1e-8)
            self.assertAlmostEqual(tw["nuy"], tw2["nuy"], delta=1e-8)
        finally:
            r.close(); r2.close()

    def test_fodo_thick_lens_and_closure(self):
        import ring_cpp as rc, ring_analysis as ra
        lat = self._fodo()
        self.assertTrue(lat.closure()["closed"])
        r = rc.CppRing(machine=lat.machine(901), backend="ext", radiation="off", apertures=None, nsl=40)
        try:
            tw = ra.twiss(r)
        finally:
            r.close()

        def quad(L, K):
            s = math.sqrt(abs(K))
            if K > 0:
                return np.array([[math.cos(s * L), math.sin(s * L) / s], [-s * math.sin(s * L), math.cos(s * L)]])
            return np.array([[math.cosh(s * L), math.sinh(s * L) / s], [s * math.sinh(s * L), math.cosh(s * L)]])
        D = lambda L: np.array([[1.0, L], [0.0, 1.0]])
        rho = 1.0 / (2 * math.pi / 16)
        phi = 1.0 / rho
        Bx = np.array([[math.cos(phi), rho * math.sin(phi)], [-math.sin(phi) / rho, math.cos(phi)]])
        tunes = []
        for plane in (0, 1):
            Kf, Kd = (1.0, -1.0) if plane == 0 else (-1.0, 1.0)
            B = Bx if plane == 0 else D(1.0)
            cell = D(0.5) @ B @ D(0.5) @ quad(0.3, Kd) @ D(0.5) @ B @ D(0.5) @ quad(0.3, Kf)
            mu = math.acos(np.trace(cell) / 2.0)
            tunes.append(8 * mu / (2 * math.pi))
        self.assertAlmostEqual(tw["nux"], tunes[0], delta=1e-7)      # 40 срезов: ошибка интегратора ~N⁻⁴
        self.assertAlmostEqual(tw["nuy"], tunes[1], delta=1e-7)

    def test_tilt_is_madx_skew(self):
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        st = np.array([[1e-3, 1e-4, -5e-4, 2e-4, 0.0, 0.0], [-2e-3, 0, 1e-3, -1e-4, 0, 0]], float)
        out = []
        for el in (lt.Quad("QT", 0.25, k1=0.7, tilt=math.pi / 4), lt.Multipole("QS", 0.25, ksl={1: -0.7})):
            r = rc.CppRing(machine=self._fodo(special=el).machine(902), backend="ext", radiation="off",
                           apertures=None)
            try:
                out.append(np.asarray(r.track(st, 1)))
            finally:
                r.close()
        np.testing.assert_allclose(out[0], out[1], atol=1e-13)       # MAD-X: TILT π/4 ⇒ k1s = −k1 (= J₁)
        if _have("cpymad"):
            from cpymad.madx import Madx
            m = Madx(stdout=False)
            try:
                m.input("beam, particle=electron, energy=1.0; qt: quadrupole, l=0.25, k1=0.7, tilt=pi/4;"
                        "s1: sequence, l=1, refer=entry; qt, at=0.1; endsequence;")
                m.use(sequence="s1")
                t = m.twiss(betx=1, bety=1, rmatrix=True)
                self.assertLess(t.re23[-1], 0.0)                       # ∂px/∂y = J₁·L < 0
            finally:
                m.exit()

    def test_csv_folder_equals_machine_and_lte_parsing(self):
        import tempfile, shutil, ring_cpp as rc
        from synchrotronsim import lattice as lt
        d = tempfile.mkdtemp(prefix="ss_lat_")
        try:
            p = os.path.join(d, "t.lte")
            with open(p, "w", encoding="utf-8") as f:
                f.write("! проба разбора\n"
                        "D: DRIF, L=0.5\nDS: DRIF, L=0.25\n"
                        "QF: KQUAD, L=0.3, K1=1.0, N_SLICES=8\nQD: QUAD, L=0.3, K1=-1.0, DX=1e-4\n"
                        "B: CSBEND, L=1.0, ANGLE=0.39269908169872414, E1=0.05, E2=0.05, HGAP=0.02, FINT=0.5\n"
                        "MT: MULT, L=0, ORDER=2, KNL=3.0\nSK: KSEXT, L=0.1, K2=5, J1=0.01\n"
                        "BPM: MONI\nW: WATCH, FILENAME=\"w.sdds\"\nAP: MAXAMP, X_MAX=0.01\n"
                        "HC: HKICK, L=0.1, KICK=1e-5\nRF: RFCA, L=0, VOLT=1.0e6, FREQ=499654096.6, PHASE=180\n"
                        "HALF: LINE=(QF, D, B, D, QD, &\n DS, BPM)\n"
                        "CELL: LINE=(HALF, -HALF)\n"
                        "D2: DRIF, L=0.2\nINS: LINE=(MT, SK, HC, AP, W)\n"     # вставки по 0,2 м напротив
                        "RING: LINE=(4*CELL, INS, 4*CELL, D2, RF)\n")          # друг друга — кольцо замкнуто
            lat = lt.from_lte(p, energy_mev=1000.0)
            self.assertTrue(lat.closure()["closed"], lat.closure())
            self.assertIsNone(lat.report.get("MAXAMP"))                   # MAXAMP переносится (фаза 6): камера
            qs = [e for e in lat.elements if e.kind == "quad"]             # следующим элементам, Y_MAX нет — ∞
            self.assertIsNone(qs[0].aperture)
            self.assertEqual(qs[-1].aperture[:3], ("rect", 0.01, math.inf))     # без ELLIPTICAL — прямоугольник (elegant)
            self.assertEqual(lat.report.get("QUAD.DX"), 16)               # по позициям в линии
            self.assertEqual(lat.nsl_dev(), {"QF": 8})
            self.assertEqual(lat.rf[0], 1.0)
            self.assertEqual(lat.rf[1], int(round(499654096.6 * lat.length / 299792458.0)))
            kinds = [e.kind for e in lat.elements]
            self.assertEqual(kinds.count("dipole"), 16)                  # 8 ячеек × 2 половины
            M = lat.machine(903)
            self.assertEqual(len(M.cavities), 1)
            self.assertEqual(M.cavities[0].volt_share, 1.0)
            mp = M.multipoles
            j_mt = int(np.nonzero(M.instances.device_type == "MT")[0][0])
            self.assertIn(str(M.instances.instance_id[j_mt]), set(mp.instance_id))
            ws = os.path.join(d, "ws")
            lat.write_tables(ws, 903)
            st = np.array([[1e-3, 1e-4, -5e-4, 2e-4, 0.0, 1e-3]], float)
            rx = rc.CppRing(machine=M, backend="ext", radiation="off", apertures=None)
            rp = rc.CppRing(lattice=903, ws=ws + os.sep, backend="pipe", radiation="off", apertures=None)
            try:
                self.assertTrue(np.array_equal(rx.track(st, 2), rp.track(st, 2)))
                K, J = rx.multipoles()[int(np.nonzero(M.elements.device_type == "MT")[0][0])]
                self.assertAlmostEqual(K[2], 3.0, delta=1e-12)            # тонкий KNL порядка 2 (интегральный)
                jk = int(np.nonzero(M.elements.device_type == "SK")[0][0])
                self.assertAlmostEqual(rx.describe()["ks"][jk], -0.01, delta=1e-15)   # J1 KSEXT → ks = −J₁
            finally:
                rx.close(); rp.close()
        finally:
            shutil.rmtree(d, ignore_errors=True)


class TestCodeDocuments(unittest.TestCase):
    """Логика контуров в хранилище (synchrotronsim.code): исходник + хэш, замыкание по папке контура, отпечаток не
    зависит от переводов строк и подписи, доверие (своё — сразу, чужое — после trust), версия API, трассировка по
    файлу кэша; контур опыта вида «code» (старые опыты — прежний отпечаток), пакет опыта несёт исходники; прогон с
    встроенным IntegralSVD из хранилища ≡ встроенному бит-в-бит."""

    LOOP = ("import numpy as np\nfrom control.controller import Controller\nfrom helpers import scale\n\n\n"
            "class Smart(Controller):\n    def __init__(self, name='smart', k=2.0):\n"
            "        super().__init__(name, k=k)\n\n    def update(self, t, view):\n"
            "        return {'q': scale(self.params['k'])}\n\n    def boom(self):\n        raise ValueError('здесь')\n")
    HELP = "def scale(k):\n    return 3.0 * k\n"

    def setUp(self):
        import tempfile, shutil
        from synchrotronsim.store import LocalCsvStore
        self.tmp = tempfile.mkdtemp(prefix="ss_code_"); self.addCleanup(shutil.rmtree, self.tmp, True)
        self.src = os.path.join(self.tmp, "loops"); os.makedirs(self.src)
        with open(os.path.join(self.src, "smart.py"), "w", encoding="utf-8", newline="\n") as f:
            f.write(self.LOOP)
        with open(os.path.join(self.src, "helpers.py"), "w", encoding="utf-8", newline="\n") as f:
            f.write(self.HELP)
        self.store = LocalCsvStore(store_dir=os.path.join(self.tmp, "store"))
        old = os.environ.get("SS_CODE_DIR")                  # кэш связок без хранилища — во временной папке
        os.environ["SS_CODE_DIR"] = os.path.join(self.tmp, "default")
        self.addCleanup(lambda: os.environ.pop("SS_CODE_DIR", None) if old is None
                        else os.environ.__setitem__("SS_CODE_DIR", old))

    def test_pack_put_load_trust(self):
        from synchrotronsim import code
        b = code.pack(os.path.join(self.src, "smart.py"))
        self.assertEqual(set(b.modules), {"smart", "helpers"})                # замыкание по папке контура
        self.assertEqual(b.entry, "smart:Smart")
        crlf = code.CodeBundle(b.entry, {k: v.replace("\n", "\r\n") for k, v in b.modules.items()}, b.package, b.api,
                               name="другая подпись")
        self.assertEqual(crlf.sha, b.sha)                                      # переводы строк и подпись — не в хэше
        ref = code.put(os.path.join(self.src, "smart.py"), self.store, name="умный")
        self.assertEqual(ref.id, b.sha)
        self.assertEqual(code.put(b, self.store).id, b.sha)                    # повтор — та же ревизия
        self.assertEqual(len(code.listing(self.store)), 1)
        self.assertEqual(str(self.store.get("code", ref.id[:12]).entry), "smart:Smart")
        cls = code.load(ref, self.store)
        obj = cls(k=1.5)
        self.assertEqual(obj.update(0.0, None), {"q": 4.5})
        self.assertNotIn("helpers", sys.modules)                               # имя вспомогательного освобождено
        try:
            obj.boom()
        except ValueError as e:
            tb = e.__traceback__
            while tb.tb_next:
                tb = tb.tb_next
            self.assertIn(os.path.join("code", "modules", b.sha), tb.tb_frame.f_code.co_filename)   # файл кэша
        # чужая связка (из файла) — не доверена, пока не trust
        p = code.export(ref, os.path.join(self.tmp, "x.sscode"), self.store)
        with open(p, encoding="utf-8") as f:
            txt = f.read()
        with open(p, "w", encoding="utf-8") as f:
            f.write(txt.replace("3.0 * k", "4.0 * k"))
        with self.assertRaises(code.CodeError):                                # отпечаток в файле ≠ содержимому
            code.import_file(p, self.store)
        other = code.pack(os.path.join(self.src, "smart.py"), note="x")
        other = code.CodeBundle(other.entry, dict(other.modules, helpers="def scale(k):\n    return 4.0 * k\n"),
                                other.package, other.api)
        r2 = code.put(other, self.store, trusted=False)
        with self.assertRaises(code.UntrustedCodeError):
            code.load(r2, self.store)
        code.trust(r2, self.store)
        self.assertEqual(code.load(r2, self.store)(k=1.0).update(0, None), {"q": 4.0})
        bad = code.CodeBundle(b.entry, b.modules, b.package, "9.0")
        with self.assertRaises(code.CodeError):
            code.load(bad, trust=True)                                         # другая старшая версия API

    def test_code_over_network(self):
        """Связка через сервер хранилища: кладёт один клиент, берёт другой; доверие — у каждого своё."""
        import secrets
        from synchrotronsim import code
        from synchrotronsim.store_sqlite import SqliteStore
        from synchrotronsim.remote import StoreServer, RemoteStore
        tok = secrets.token_urlsafe(16)
        srv = StoreServer(SqliteStore(os.path.join(self.tmp, "srv", "store", "store.sqlite"), working=None),
                          "127.0.0.1", 0, token=tok).start()
        self.addCleanup(srv.server_close); self.addCleanup(srv.shutdown)
        a = RemoteStore(srv.url, tok, working=os.path.join(self.tmp, "a"), site_name="a")
        b = RemoteStore(srv.url, tok, working=os.path.join(self.tmp, "b"), site_name="b")
        p = code.pack(os.path.join(self.src, "smart.py"))
        bundle = code.CodeBundle(p.entry, dict(p.modules, helpers="def scale(k):\n    return 5.0 * k\n"), p.package,
                                 p.api)
        ref = code.put(bundle, a, name="сетевой")
        self.assertTrue(code.is_trusted(ref, a))
        self.assertFalse(code.is_trusted(ref, b))
        self.assertEqual(code.get(ref, b).sha, ref.id)                        # байты — блоб сервера
        self.assertEqual(code.load(ref, a)(k=1.0).update(0, None), {"q": 5.0})
        with self.assertRaises(code.UntrustedCodeError):                       # у клиента b — не доверена
            code.load(ref, b)
        code.trust(ref, b)
        self.assertEqual(code.load(ref, b)(k=2.0).update(0, None), {"q": 10.0})

    def test_experiment_loop_by_code_and_bundle(self):
        import dataclasses, json
        from synchrotronsim import code
        from synchrotronsim.experiment import Experiment, LoopSpec, LOOP_KINDS
        from synchrotronsim.simulation import make_loop
        e = Experiment.from_fb(3, smoke=True)
        self.assertNotIn("code", json.dumps(e.to_dict()["loops"]))            # без кода — прежняя запись
        with self.assertRaises(ValueError):
            LoopSpec("x", kind="code")
        b = code.pack(os.path.join(self.src, "smart.py"))
        sha = code.register(b, trusted=True)
        l = LoopSpec("smart", kind="code", code=f"code:{sha}", params={"k": 2.0})
        self.assertEqual(make_loop(l).update(0, None), {"q": 6.0})
        self.assertIn("code", LOOP_KINDS)
        e2 = dataclasses.replace(e, loops=list(e.loops) + [l])
        d = e2.to_dict()
        self.assertEqual(Experiment.from_dict(d).loops[-1].params, {"k": 2.0})
        z = os.path.join(self.tmp, "exp.zip")
        e2.save_bundle(z)
        import zipfile
        with zipfile.ZipFile(z) as f:
            self.assertIn(f"code/{sha}.sscode", f.namelist())
        code._REGISTERED.pop(sha, None); code._TRUSTED_SESSION.discard(sha); code._LOADED.pop(sha, None)
        ex, m = Experiment.open_bundle(z)
        with self.assertRaises(code.UntrustedCodeError):
            make_loop(ex.loops[-1])                                            # чужой код из пакета — не выполняем
        Experiment.open_bundle(z, trust_code=True)
        self.assertEqual(make_loop(ex.loops[-1]).update(0, None), {"q": 6.0})

    def test_builtin_loop_from_store_equals_builtin(self):
        import dataclasses, tempfile, shutil
        from synchrotronsim import code
        from synchrotronsim.experiment import Experiment, LoopSpec
        from synchrotronsim.simulation import Simulation
        from synchrotronsim.store import open_store
        from control.controllers.integral_svd import IntegralSVD
        b = code.pack(IntegralSVD)
        self.assertEqual(set(b.modules), {"integral_svd"})                     # платформа не копируется
        self.assertEqual(b.package, "control.controllers")
        sha = code.register(b, trusted=True)
        exp = Experiment.from_fb(3, smoke=True)
        loops = []
        for l in exp.loops:
            if l.kind != "integral_svd":
                loops.append(l); continue
            p = {k: v for k, v in (("sensor", l.sensor), ("actuator_key", l.actuator), ("gain", l.gain),
                                   ("rcond", l.rcond)) if v is not None}
            if l.ref is not None:
                p["ref"] = l.ref or None
            loops.append(dataclasses.replace(l, kind="code", code=f"code:{sha}", params=p))
        exp2 = dataclasses.replace(exp, loops=loops)
        self.assertTrue(any(l.kind == "code" for l in exp2.loops))
        tmp = tempfile.mkdtemp(prefix="ss_codesim_"); self.addCleanup(shutil.rmtree, tmp, True)
        m = open_store().machine(exp.lattice_id)
        r1 = Simulation(exp, root=tmp, legacy_fb=False, machine=m, progress=None).run()
        r2 = Simulation(exp2, root=tmp, legacy_fb=False, machine=m, progress=None).run()
        c1, c2 = r1.manifest["code"], r2.manifest["code"]                     # паспорт: чей код у контуров
        svd = [n for n, l in zip([l.name for l in exp.loops], exp.loops) if l.kind == "integral_svd" and l.enabled]
        self.assertTrue(svd)
        for n in svd:
            self.assertTrue(c1[n].startswith("control.controllers.integral_svd.IntegralSVD@"), c1[n])
            self.assertEqual(c2[n], f"code:{sha}")
        names = r1.names()
        self.assertEqual(names, r2.names())
        for n in names:
            a, c = r1.series(n), r2.series(n)
            np.testing.assert_array_equal(np.asarray(a[2], float), np.asarray(c[2], float), err_msg=n)


class TestPassportTableAndOrder(unittest.TestCase):
    """§7.2/§7.11 docs/LIBRARY_ARCHITECTURE.md: паспорт установок — таблица machines (главнее встроенного, с учётом
    overlay, запись/чтение без потерь); порядок обхода — instance_id, связность prev/next обязана с ним совпадать."""

    def test_connectivity_must_agree_with_order(self):
        from synchrotronsim.db import check_connectivity
        order = ["1", "2", "3"]
        check_connectivity(9, order, {"1": ("3", "2"), "2": ("1", "3"), "3": ("2", "1")})   # кольцо
        check_connectivity(9, order, {"1": ("", "2"), "2": ("1", "3"), "3": ("2", "")})     # линия
        check_connectivity(9, order, {})                                                    # связности нет
        with self.assertRaises(ValueError):
            check_connectivity(9, order, {"1": ("", "3"), "2": ("1", "3"), "3": ("2", "")})
        with self.assertRaises(ValueError):
            check_connectivity(9, order, {"2": ("3", "3")})

    def test_passport_table(self):
        import tempfile, shutil
        from synchrotronsim import machines, db
        tmp = tempfile.mkdtemp(prefix="ss_mach_"); self.addCleanup(shutil.rmtree, tmp, True)
        p = machines.write_table(machines._BUILTIN, os.path.join(tmp, "machines.csv"))
        self.assertEqual(machines.load_table(p), machines._BUILTIN)            # запись/чтение без потерь
        for lat, inf in machines._BUILTIN.items():
            self.assertEqual(machines.LATTICE_INFO[lat]["rf"], inf["rf"])
        base = db.open_db().machine(2)
        info = dict(machines._BUILTIN)
        info[2] = dict(info[2], label="Сибирь (overlay)", rf=(2.6, 75))
        machines.write_table(info, p)
        m = db.open_db(overlay=tmp).machine(2)                                  # таблица overlay главнее
        self.assertEqual((m.meta.label, m.meta.rf_volt_mv), ("Сибирь (overlay)", 2.6))
        self.assertNotEqual(m.fingerprint, base.fingerprint)                     # паспорт — часть отпечатка
        self.assertEqual(db.open_db().machine(2).meta.label, base.meta.label)


class TestExperimentToml(unittest.TestCase):
    """Текстовая форма опыта (synchrotronsim.textform, Experiment.to_toml/from_file): без потерь для опытов ОС и
    кокпита (None в аргументах plant'а — служебным _none, float/inf точно), короткий опыт руками — умолчания полей."""

    def test_roundtrip_and_hand_written(self):
        import tempfile, shutil, math
        from synchrotronsim.experiment import Experiment, LoopSpec
        from synchrotronsim import textform
        for e in (Experiment.from_fb(3), Experiment.from_fb(2), Experiment.cockpit(optics=True, rf=True, n_part=4)):
            self.assertEqual(Experiment.from_toml(e.to_toml()).to_dict(), e.to_dict(), e.name)
        e = Experiment.from_fb(3)
        self.assertIsNone(e.plant.kwargs["center_bunch"])
        self.assertIn('_none = ["center_bunch"]', e.to_toml())
        d = {"a": 0.1 + 0.2, "b": float("inf"), "s": 'кавычка " и \\ слэш\nстрока', "t": {"x": None, "y": [1, 2]}}
        back = textform.loads(textform.dumps(d, keep_none=("t",)))
        self.assertEqual(back["a"], 0.1 + 0.2); self.assertTrue(math.isinf(back["b"]))
        self.assertEqual(back["s"], d["s"]); self.assertEqual(back["t"], {"x": None, "y": [1, 2]})
        tmp = tempfile.mkdtemp(prefix="ss_toml_"); self.addCleanup(shutil.rmtree, tmp, True)
        p = os.path.join(tmp, "my.toml")
        with open(p, "w", encoding="utf-8") as f:
            f.write('name = "проба"\nlattice_id = 2\n\n[plant]\nkind = "optics"\n\n'
                    '[[loops]]\nname = "tune"\nkind = "optics_tune"\nrate = "optics"\n\n[run]\nsteps = 10\n')
        h = Experiment.from_file(p)
        self.assertEqual((h.name, h.lattice_id, h.plant.kind, h.run.steps, h.run.steps_per_cycle),
                         ("проба", 2, "optics", 10, 9))
        self.assertEqual(h.loops, [LoopSpec("tune", kind="optics_tune", rate="optics")])
        self.assertEqual(Experiment.from_file(h.to_toml(os.path.join(tmp, "h.toml"))).to_dict(), h.to_dict())


class TestMatch(unittest.TestCase):
    """Подгонка решётки (synchrotronsim.match): частоты FODO из конструктора — до 1e-10 за несколько итераций;
    частоты и хроматизм вместе (секступоли на орбите-невязке интегратора сдвигают частоты — потому вместе);
    остановка на шумовом полу хроматизма; пределы ручек; перенос в решётку ≡ живому кольцу."""

    @staticmethod
    def _fodo():
        from synchrotronsim import lattice as lt
        qf = lt.Quad("QF", 0.3, k1=1.0); qd = lt.Quad("QD", 0.3, k1=-1.0)
        sf = lt.Sext("SF", 0.1, k2=0.0); sd = lt.Sext("SD", 0.1, k2=0.0)
        b = lt.Bend("B", 1.0, angle=2 * math.pi / 32)
        cell = [qf, lt.Drift(0.2), sf, lt.Drift(0.2), b, lt.Drift(0.5), qd, lt.Drift(0.2), sd, lt.Drift(0.2), b,
                lt.Drift(0.5)]
        return lt.Lattice("FODO", cell * 16, energy_mev=1000.0), qf, sf

    def test_tunes_chroma_apply_and_limits(self):
        import ring_cpp as rc
        from synchrotronsim import match
        lat, qf, sf = self._fodo()
        r = rc.CppRing(machine=lat.machine(930), backend="ext", radiation="off", apertures=None)
        self.addCleanup(r.close)
        res = match.match(r, ["element.QF.k1", "element.QD.k1"], {"optics.nux": 4.30, "optics.nuy": 4.20})
        self.assertTrue(res.converged, res.summary())
        self.assertLessEqual(res.iterations, 10)
        both = match.match(r, ["element.QF.k1", "element.QD.k1", "element.SF.k2", "element.SD.k2"],
                           {"optics.nux": 4.30, "optics.nuy": 4.20, "optics.xi_x": 0.5, "optics.xi_y": 0.5})
        self.assertTrue(both.converged or both.stalled, both.summary())
        v = match.values(r, ["optics.nux", "optics.nuy", "optics.xi_x", "optics.xi_y"])
        self.assertAlmostEqual(float(v["optics.nux"][0]), 4.30, delta=1e-7)
        self.assertAlmostEqual(float(v["optics.xi_x"][0]), 0.5, delta=1e-5)
        k1_0 = qf.k1
        lat.apply_match(res).apply_match(both)
        self.assertAlmostEqual(qf.k1, k1_0 + res.deltas["element.QF.k1"] + both.deltas["element.QF.k1"], delta=1e-15)
        r2 = rc.CppRing(machine=lat.machine(931), backend="ext", radiation="off", apertures=None)
        self.addCleanup(r2.close)
        D, D2 = r.describe(), r2.describe()
        np.testing.assert_allclose(D2["k1"], D["k1"], atol=1e-13)            # решётка ≡ живому кольцу
        np.testing.assert_allclose(D2["k2"], D["k2"], atol=1e-12)
        r.apply_perturb()                                                  # подгонка — транзитно: RESET снимает
        lim = match.match(r, ["element.QF.k1", "element.QD.k1"], {"optics.nux": 4.30, "optics.nuy": 4.20},
                          limits={"element.QF.k1": (-0.05, 0.05)})
        self.assertLessEqual(abs(lim.deltas["element.QF.k1"]), 0.05 + 1e-15)
        self.assertFalse(lim.converged)



class TestOpenLine(unittest.TestCase):
    """Открытая линия (порталы): финишная плоскость ядра вместо замыкающего стыка — матрица линии ≡ толстым линзам
    (ядро ext, Python-эталон), проходы через портал ≡ степени матрицы, Твисс от заданных β0/α0 ≡ перенос руками,
    подгонка β на финише; BPM и корректор нулевой длины в одной точке — два элемента (не склеиваются)."""

    @staticmethod
    def _m(L):
        return np.array([[1.0, L], [0.0, 1.0]])

    @staticmethod
    def _q(k, L):
        w = math.sqrt(abs(k))
        if k > 0:
            return np.array([[math.cos(w * L), math.sin(w * L) / w], [-w * math.sin(w * L), math.cos(w * L)]])
        return np.array([[math.cosh(w * L), math.sinh(w * L) / w], [w * math.sinh(w * L), math.cosh(w * L)]])

    def _line(self, k=2.5):
        from synchrotronsim import lattice as lt
        return lt.Lattice("line", [lt.Drift(0.5), lt.Quad("QF", 0.2, k), lt.Drift(1.0), lt.Quad("QD", 0.2, -k),
                                   lt.Drift(1.0), lt.Monitor("BPM"), lt.Drift(0.7)], energy_mev=3000.0)

    def test_line_matrix_portal_and_mirror(self):
        import ring_cpp as rc, ring_analysis as ra
        lat = self._line()
        self.assertTrue(lat.is_line())
        p = lat.passport()
        self.assertAlmostEqual(p["start_m"], 0.5, delta=1e-15); self.assertAlmostEqual(p["finish_m"], 0.7, delta=1e-12)
        m = lat.machine(941)
        self.assertTrue(m.meta.is_line)
        r = rc.CppRing(machine=m, design_mev=3000.0, nsl=40, backend="ext", apertures=None)
        self.addCleanup(r.close)
        self.assertAlmostEqual(r.circumference, 3.6, delta=1e-12)
        np.testing.assert_allclose(r.s_in, [0.5, 1.7, 2.9], atol=1e-12)
        Mx = self._m(0.7) @ self._m(1.0) @ self._q(-2.5, 0.2) @ self._m(1.0) @ self._q(2.5, 0.2) @ self._m(0.5)
        My = self._m(0.7) @ self._m(1.0) @ self._q(2.5, 0.2) @ self._m(1.0) @ self._q(-2.5, 0.2) @ self._m(0.5)
        _, R, _ = ra.transfer_matrices(r, orbit=np.zeros(6))
        np.testing.assert_allclose(R[-1][:2, :2], Mx, atol=1e-8)
        np.testing.assert_allclose(R[-1][2:4, 2:4], My, atol=1e-8)
        st = np.array([[1e-4, -2e-5, 3e-5, 1e-5, 0.0, 0.0]])
        three = r.track(st, 3)[0]                                       # порталы: финиш → старт, те же координаты
        np.testing.assert_allclose(three[:2], np.linalg.matrix_power(Mx, 3) @ st[0, :2], atol=1e-12)
        py = r._python_ring()
        self.assertTrue(ra.is_line(py))
        np.testing.assert_array_equal(py.track(st, 1), r.track(st, 1))            # эталон бит-в-бит
        np.testing.assert_allclose(ra.closed_orbit(r), np.zeros(6), atol=0)         # опорная — вход пучка

    def test_line_twiss_and_match(self):
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import match
        t0 = dict(beta_x=3.0, alpha_x=-0.4, beta_y=2.0, alpha_y=0.3, eta_x=0.1)
        r = rc.CppRing(machine=self._line().machine(942), design_mev=3000.0, nsl=40, backend="ext", apertures=None,
                       twiss0=t0)
        self.addCleanup(r.close)
        tw = ra.twiss(r)
        _, R, _ = ra.transfer_matrices(r, orbit=np.zeros(6))
        b0, a0 = t0["beta_x"], t0["alpha_x"]
        B0 = np.array([[b0, -a0], [-a0, (1 + a0 * a0) / b0]])
        Bf = R[-1][:2, :2] @ B0 @ R[-1][:2, :2].T                     # σ-матрица Твисса: B = R·B0·Rᵀ
        self.assertAlmostEqual(float(tw["betax"][-1]), Bf[0, 0], delta=1e-9)
        self.assertAlmostEqual(float(tw["alphax"][-1]), -Bf[0, 1], delta=1e-9)
        self.assertAlmostEqual(float(tw["etax"][-1]), float(R[-1][0, 0] * 0.1), delta=1e-9)   # дрейфы/квадруполи: η = R11·η0
        per = rc.CppRing(machine=self._line().machine(943), design_mev=3000.0, nsl=40, backend="ext", apertures=None)
        self.addCleanup(per.close)
        tp = ra.twiss(per)                                            # без twiss0 — периодическое решение линии
        self.assertEqual(tp["twiss0_source"], "periodic")
        t0p = tp["twiss0"]
        self.assertAlmostEqual(float(tp["betax"][-1]), t0p["beta_x"], delta=1e-9)      # период: β на финише = β0
        self.assertAlmostEqual(float(tp["alphay"][-1]), t0p["alpha_y"], delta=1e-9)
        from synchrotronsim import lattice as lt
        weak = lt.Lattice("weak", [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(10.0)], energy_mev=3000.0,
                          line=True)                                  # линия как период неустойчива
        rw = rc.CppRing(machine=weak.machine(947), design_mev=3000.0, nsl=40, backend="ext", apertures=None)
        self.addCleanup(rw.close)
        with self.assertRaises(ValueError) as cm:
            ra.twiss(rw)
        self.assertIn("twiss0_from_beam", str(cm.exception))
        rng = np.random.default_rng(3)                                # статистический Твисс пучка ≡ заданному
        bx, ax_, by, ay, ex, ey = 4.0, -0.7, 1.5, 0.4, 2e-9, 5e-11
        def mk(b, a, e, n):
            u = rng.standard_normal((n, 2))
            x = math.sqrt(e * b) * u[:, 0]
            p = math.sqrt(e / b) * (u[:, 1] - a * u[:, 0])
            return x, p
        n = 400000
        Z = np.zeros((n, 6))
        Z[:, 0], Z[:, 1] = mk(bx, ax_, ex, n); Z[:, 2], Z[:, 3] = mk(by, ay, ey, n)
        Z[:, 5] = 1e-3 * rng.standard_normal(n); Z[:, 0] += 0.2 * Z[:, 5]
        tb = ra.twiss0_from_beam(Z)
        self.assertAlmostEqual(tb["beta_x"], bx, delta=0.03); self.assertAlmostEqual(tb["alpha_x"], ax_, delta=0.01)
        self.assertAlmostEqual(tb["beta_y"], by, delta=0.01); self.assertAlmostEqual(tb["eta_x"], 0.2, delta=0.005)
        ta = ra.twiss0_at(per, 1)                                     # Твисс машины в точке — начальные условия
        self.assertAlmostEqual(ta["beta_x"], float(tp["betax"][1]), delta=1e-12)
        ref = rc.CppRing(machine=self._line(k=2.8).machine(946), design_mev=3000.0, nsl=40, backend="ext",
                         apertures=None, twiss0=t0)                    # достижимая цель: β при других силах
        self.addCleanup(ref.close)
        twr = ra.twiss(ref)
        bx, by = float(twr["betax"][-1]), float(twr["betay"][-1])
        res = match.match(r, ["element.QF.k1", "element.QD.k1"], {"optics.beta_x@plane": bx, "optics.beta_y@plane": by})
        self.assertTrue(res.converged, res.summary())
        tw2 = ra.twiss(r)
        self.assertAlmostEqual(float(tw2["betax"][-1]), bx, delta=1e-8)
        self.assertAlmostEqual(float(tw2["betay"][-1]), by, delta=1e-8)

    def test_bpm_and_kicker_at_one_point_stay_separate(self):
        import ring_cpp as rc
        from synchrotronsim import lattice as lt, response as rs
        cell = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, 2 * math.pi / 16),
                lt.Drift(0.3), lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, 2 * math.pi / 16),
                lt.Drift(0.3), lt.Monitor("BPM"), lt.Kicker("HC"), lt.Drift(0.2)]
        m = lt.Lattice("toy", cell * 8, energy_mev=3000.0).machine(944)
        self.assertEqual(len(m.elements), 48)
        r = rc.CppRing(machine=m, design_mev=3000.0, nsl=8, backend="ext", apertures=None)
        self.addCleanup(r.close)
        self.assertEqual(sum(k == "kicker" for k in r.kinds), 8)
        self.assertEqual(sum(k == "monitor" for k in r.kinds), 8)
        R = rs.response(r, ["element.HC[*].hkick"], ["obs.ebpm.x"])
        self.assertEqual(R.matrix.shape, (8, 8))
        self.assertGreater(float(np.min(np.abs(np.diag(R.matrix)))), 0.0)

    def test_noise_targets(self):
        import ring_cpp as rc
        import disturbance as dist
        from synchrotronsim import lattice as lt
        cell = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, 2 * math.pi / 16),
                lt.Drift(0.3), lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, 2 * math.pi / 16),
                lt.Drift(0.5)]
        r = rc.CppRing(machine=lt.Lattice("toy", cell * 8, energy_mev=3000.0).machine(945), design_mev=3000.0, nsl=4,
                       backend="ext", apertures=None)
        self.addCleanup(r.close)
        cnt = lambda t: int(dist.target_mask(r, t).sum())
        self.assertEqual(cnt("all"), 32)
        self.assertEqual(cnt("quad"), 16)                    # вид элемента — как раньше
        self.assertEqual(cnt("QF"), 8)                       # тип устройства — группа
        self.assertEqual(cnt("#3"), 1)                       # один элемент
        self.assertEqual(cnt("QF,QD,#0"), 16)                # объединение (#0 — первый QF, без повтора)
        self.assertEqual(cnt("kind:dipole"), 16)
        with self.assertRaises(ValueError):
            dist.target_mask(r, "NOPE")
        spec = [dict(name="one", target="#3", plane="x", form="tone", correlation="independent", quantity="position",
                     amplitude=1e-6, freq_hz=50.0, phase_deg=0.0)]
        D = dist.Disturbance(spec, r, seed=1)
        self.assertEqual(int(np.count_nonzero(D.pos[0]["B"])), 1)



def _toy_cells(E=1000.0, ncell=8, und=None):
    """Игрушечное кольцо FODO из конструктора (BPM и корректор в каждой ячейке); und — kwargs Lattice.undulator
    вместо первого дрейфа 0,5 м (длина ондулятора 0,4 м + дрейф 0,1 м)."""
    from synchrotronsim import lattice as lt
    ang = 2 * math.pi / (2 * ncell)
    lat = lt.Lattice("toy", energy_mev=E, rf=(1.0, 20))
    for i in range(ncell):
        c = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
             lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3), lt.Monitor("BPM"),
             lt.Drift(0.05), lt.Kicker("HC"), lt.Drift(0.15)]
        if i == 0 and und is not None:
            lat.undulator(**und)
            lat.add(lt.Drift(0.1)); c = c[1:]
        lat.extend(c)
    return lat


class TestJsonApi(unittest.TestCase):
    """JSON-форма сообщений (jsonwire: base64 и списки, NaN, метки) и JSON-API симулятора по HTTP чистым JSON —
    как из чужой среды: линия из текста .lte ≡ матрица толстых линз, кольцо из списка элементов, воздействия,
    наблюдаемые, отклик, BPM, внятная ошибка; сервер хранилища отвечает JSON на application/json."""

    def test_jsonwire_roundtrip(self):
        from synchrotronsim import jsonwire as jw
        a = np.array([[1.0, np.nan], [np.inf, -2.5]])
        obj = {"a": a, "t": (1, 2), "b": b"\x00\xff", "f": float("nan"), "i": np.arange(3, dtype=np.int64),
               "m": {1: "x"}}
        back = jw.loads(jw.dumps(obj))
        np.testing.assert_array_equal(back["a"], a)
        self.assertEqual(back["t"], (1, 2)); self.assertEqual(back["b"], b"\x00\xff")
        self.assertTrue(math.isnan(back["f"])); self.assertEqual(back["i"].dtype, np.int64)
        self.assertEqual(back["m"], {1: "x"})
        lst = json.loads(jw.dumps({"a": a}, arrays="list"))
        self.assertEqual(lst["a"], [[1.0, None], [None, -2.5]])
        np.testing.assert_array_equal(jw.array([[1, None], [2, 3]]), [[1, np.nan], [2, 3]])

    def test_http_session_flow(self):
        import urllib.request
        from synchrotronsim.jsonapi import SimServer
        srv = SimServer(port=0).start()
        self.addCleanup(srv.close)

        def raw(body):
            rq = urllib.request.Request(srv.url + "/v1/call", data=json.dumps(body).encode(), method="POST",
                                        headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(rq, timeout=300) as f:
                return json.loads(f.read())

        lte = ("D05: DRIF, L=0.5\nD10: DRIF, L=1.0\nQF: KQUAD, L=0.2, K1=2.5\nQD: KQUAD, L=0.2, K1=-2.5\n"
               "BPM: MONI\nLN: LINE=(D05, QF, D10, QD, D10, BPM, D05)\n")
        o = raw({"op": "open", "lte": lte, "energy_mev": 3000, "line": True, "nsl": 40, "arrays": "list",
                 "twiss0": {"beta_x": 3.0, "alpha_x": -0.4, "beta_y": 2.0, "alpha_y": 0.3}})
        self.assertTrue(o["ok"], o.get("message"))
        r = o["result"]; sid = r["session"]
        self.assertTrue(r["line"]); self.assertEqual(r["names"], ["QF", "QD", "BPM"])
        self.assertAlmostEqual(r["length"], 3.4, delta=1e-12)
        M = raw({"op": "matrix", "session": sid, "arrays": "list"})["result"]["R"]
        q = lambda k, L: (np.array([[math.cos(math.sqrt(k) * L), math.sin(math.sqrt(k) * L) / math.sqrt(k)],
                                    [-math.sqrt(k) * math.sin(math.sqrt(k) * L), math.cos(math.sqrt(k) * L)]])
                          if k > 0 else
                          np.array([[math.cosh(math.sqrt(-k) * L), math.sinh(math.sqrt(-k) * L) / math.sqrt(-k)],
                                    [math.sqrt(-k) * math.sinh(math.sqrt(-k) * L), math.cosh(math.sqrt(-k) * L)]]))
        d = lambda L: np.array([[1.0, L], [0.0, 1.0]])
        Mx = d(0.5) @ d(1.0) @ q(-2.5, 0.2) @ d(1.0) @ q(2.5, 0.2) @ d(0.5)
        np.testing.assert_allclose(np.array(M)[:2, :2], Mx, atol=1e-8)
        t = raw({"op": "track", "session": sid, "particles": [[1e-3, 0, 0, 0, 0, 0]], "arrays": "list"})["result"]
        self.assertAlmostEqual(t[0][0], float(Mx[0, 0] * 1e-3), delta=1e-9)      # 1 мм: нелинейность ~1e-10
        b64 = raw({"op": "twiss", "session": sid})["result"]["betax"]
        self.assertIn("$nd", b64)                                 # по умолчанию — base64
        s = raw({"op": "set", "session": sid, "values": {"element.QF.k1": 2.8}, "arrays": "list"})["result"]
        self.assertAlmostEqual(s["element.QF.k1"][0], 2.8, delta=1e-12)
        ob = raw({"op": "observe", "session": sid, "observables": ["optics.beta_x@plane"], "arrays": "list"})
        self.assertTrue(ob["ok"])
        lat = _toy_cells()
        els = []
        for e in lat.elements:                                    # то же кольцо — списком элементов JSON
            typ = {"dipole": "bend"}.get(e.kind, e.kind)
            el = {"type": typ, "L": e.L}
            if typ != "drift":
                el["name"] = e.name
                for k in ("angle", "k1"):
                    if getattr(e, k):
                        el[k] = getattr(e, k)
                if typ == "monitor" or typ == "kicker":
                    el = {"type": typ, "name": e.name}
            els.append(el)
        ring = raw({"op": "open", "elements": els, "energy_mev": 1000, "arrays": "list"})
        self.assertTrue(ring["ok"], ring.get("message")); self.assertFalse(ring["result"]["line"])
        sid2 = ring["result"]["session"]
        R = raw({"op": "response", "session": sid2, "knobs": ["element.HC[*].hkick"], "observables": ["obs.ebpm.x"],
                 "arrays": "list"})["result"]
        self.assertEqual(np.array(R["matrix"]).shape, (8, 8))
        bpm = raw({"op": "track", "session": sid2, "particles": [[1e-4, 0, 0, 0, 0, 0]], "turns": 4, "mode": "bpm",
                   "arrays": "list"})["result"]
        self.assertEqual(np.array(bpm["states"]).shape, (1, 4, 8, 6))
        bad = raw({"op": "track", "session": 999, "particles": [[0] * 6]})
        self.assertFalse(bad["ok"]); self.assertEqual(bad["error"], "ApiError")
        self.assertEqual(len(raw({"op": "sessions"})["result"]), 2)
        self.assertTrue(raw({"op": "close", "session": sid})["ok"])


class TestVizScene(unittest.TestCase):
    """synchrotronsim.viz по ядру: блоки по видам (изгиб — дугой), траектория в глобальных координатах ≡ рамка
    выхода элемента + x·u + y·v, HTML (plotly внутри), кадр pyvista, GIF по оборотам, фазовые портреты."""

    def test_scene_track_html_gif(self):
        import tempfile, shutil
        from PIL import Image
        from synchrotronsim import viz
        tmp = tempfile.mkdtemp(prefix="ss_viz_"); self.addCleanup(shutil.rmtree, tmp, True)
        sc = viz.Scene(_toy_cells(), scale=100.0)
        self.assertEqual(sc.counts["dipole"], 16); self.assertEqual(sc.counts["kicker"], 8)
        sc.track(np.array([[1e-3, 0, 0, 0, 0, 0], [0, 0, 5e-4, 0, 0, 0]]), turns=2)
        self.assertEqual(sc.states.shape, (2, 2, sc.ring.n_mag + 1, 6))
        P = sc.paths
        D = sc.D
        j = 5
        exp = D["fr_out"][j][0] + 100.0 * sc.states[0, 0, j, 0] * D["fr_out"][j][2] + \
            100.0 * sc.states[0, 0, j, 2] * D["fr_out"][j][3]
        np.testing.assert_allclose(P[0, 0, j], exp, atol=1e-12)
        pts, lab = sc._particle_path(0)
        self.assertEqual(len(pts), len(lab))
        self.assertTrue(np.all(np.isfinite(pts)))
        html = sc.to_html(os.path.join(tmp, "s.html"))
        self.assertGreater(os.path.getsize(html), 1_000_000)          # plotly внутри файла
        png = sc.screenshot(os.path.join(tmp, "s.png"), view="xy")
        self.assertGreater(os.path.getsize(png), 1000)
        gif = sc.animate(os.path.join(tmp, "s.gif"))
        self.assertEqual(Image.open(gif).n_frames, 2)
        if viz.mp4_available():                                       # видео H.264 (imageio-ffmpeg)
            mp4 = sc.animate(os.path.join(tmp, "s.mp4"))
            with open(mp4, "rb") as fh:
                self.assertEqual(fh.read(12)[4:8], b"ftyp")
            import imageio.v2 as iio
            self.assertEqual(iio.get_reader(mp4).count_frames(), 2)
        B = np.random.default_rng(1).normal(0, 1e-4, (500, 6))
        fig = viz.phase_space(B, sc.ring.track(B, 3), os.path.join(tmp, "b.html"))
        self.assertEqual(len(fig.data), 8)


class TestPassportAnyMachine(unittest.TestCase):
    """synchrotronsim.passport: паспорт кольца из конструктора — те же секции, что facility_report, частоты ≡
    ra.twiss; паспорт линии — матрица ≡ transfer_matrices, Твисс на финише от twiss0; HTML-отчёты пишутся;
    ВЧ ниже потерь — синхротронные величины NaN, а не исключение."""

    def test_ring_and_line(self):
        import tempfile, shutil, ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import passport as pp, lattice as lt
        tmp = tempfile.mkdtemp(prefix="ss_pp_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat = _toy_cells()
        d = pp.passport(lat)
        for k in ("geom", "lin", "chroma", "rad", "detune", "fam"):
            self.assertIn(k, d)
        r = rc.CppRing(machine=lat.machine(990), design_mev=1000.0, nsl=40, backend="ext", apertures=None)
        self.addCleanup(r.close)
        tw = ra.twiss(r)
        self.assertAlmostEqual(d["lin"]["nux"], float(tw["nux"]), delta=1e-6)
        self.assertGreater(d["rad"]["ex0"], 0)
        self.assertTrue(os.path.getsize(pp.report(lat, os.path.join(tmp, "r.html"), d=d)) > 10000)
        hot = _toy_cells(E=3000.0)                                    # U0 ≈ 2,8 МэВ > 1 МВ ВЧ
        dh = pp.passport(hot)
        self.assertTrue(dh["rad"].get("rf_below_U0"))
        line = lt.Lattice("line", [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(1.0), lt.Quad("QD", 0.2, -2.5),
                                   lt.Drift(1.0), lt.Monitor("BPM"), lt.Drift(0.7)], energy_mev=3000.0)
        t0 = dict(beta_x=3.0, alpha_x=-0.4, beta_y=2.0, alpha_y=0.3)
        dl = pp.passport(line, twiss0=t0)
        self.assertTrue(dl["line"]); self.assertAlmostEqual(dl["geom"]["length"], 3.6, delta=1e-12)
        rl = rc.CppRing(machine=line.machine(991), design_mev=3000.0, nsl=40, backend="ext", apertures=None,
                        twiss0=t0)
        self.addCleanup(rl.close)
        _, R, _ = ra.transfer_matrices(rl, orbit=np.zeros(6))
        np.testing.assert_allclose(dl["R"], R[-1], atol=1e-12)
        self.assertAlmostEqual(dl["final"]["betax"], float(ra.twiss(rl)["betax"][-1]), delta=1e-12)
        self.assertTrue(os.path.getsize(pp.report(line, os.path.join(tmp, "l.html"), d=dl)) > 10000)


class TestBuilderUndulatorScreens(unittest.TestCase):
    """Ондулятор конструктора — модель полюсов БД (замыкание I1 = I2 = 0: орбита вне ондулятора не меняется),
    опознаётся как und_01 (группа, ручки field/gap, шум group:), естественная вертикальная фокусировка ∝ B0²;
    экраны (ось ондулятора, касательная изгиба) — геометрия как build_screens; камеры — правила и элемент;
    незамкнутое «кольцо» — предупреждение."""

    def test_undulator_screens_apertures(self):
        import warnings
        import ring_cpp as rc, ring_analysis as ra, disturbance as dist
        from synchrotronsim import lattice as lt, response as rs
        lat = _toy_cells(und=dict(period=0.02, n_periods=20, B0=0.8, name="U1", gap_mm=6.0))
        self.addCleanup(lt.undulator_model, reset=True)
        lat.set_aperture("*", "ellipse", 0.015, 0.008)
        lat.elements[3].aperture = None
        lat.screen("SCR_U1", "U1", dist_m=10.0)
        lat.screen("SCR_B", "B", dist_m=5.0, mode="bend")
        self.assertTrue(lat.closure()["closed"])
        m = lat.machine(992)
        self.assertEqual([g.group_id for g in m.groups], ["und_01"])
        self.assertEqual(len(m.groups[0].instance_ids), 40)
        self.assertEqual([s.screen_id for s in m.screens], ["SCR_U1", "SCR_B"])
        g = m.groups[0]
        c = np.array(m.screens[0].center)
        self.assertAlmostEqual(float(np.linalg.norm(c - np.array(g.pivot))), 10.0, delta=1e-9)
        self.assertAlmostEqual(float(np.dot(m.screens[0].normal, (c - np.array(g.pivot)) / 10.0)), -1.0, delta=1e-12)
        r = rc.CppRing(machine=m, design_mev=1000.0, nsl=8, backend="ext")
        self.addCleanup(r.close)
        A = r._be.x.apertures()
        self.assertTrue(np.all(A[:, 0] == 1) and np.allclose(A[:, 1:3], [0.015, 0.008]))
        idx = rs.Index(r)
        und = idx.undulators()
        self.assertEqual([(u, len(p)) for u, p in und], [("und_01", 40)])
        poles = und[0][1]
        D = r.describe()
        th = D["theta0"][poles]
        self.assertLess(abs(float(np.sum(th))), 1e-18)                      # I1 = Σθ = 0
        self.assertLess(abs(float(np.sum(np.arange(40) * th))), 1e-16)      # I2 = Σiθ = 0
        bpm = [j for j, k in enumerate(r.kinds) if k == "monitor"]
        o1 = r.track_elements([ra.closed_orbit(r)])[0][bpm, 0]
        self.assertAlmostEqual(float(r.knob("undulator.und_01.gap").get()[0]), 6.0, delta=1e-9)
        nuy1 = float(ra.twiss(r)["nuy"])
        r.knob("undulator.und_01.field").set(0.0)
        nuy0 = float(ra.twiss(r)["nuy"])
        o0 = r.track_elements([ra.closed_orbit(r)])[0][bpm, 0]
        self.assertLess(float(np.max(np.abs(o1 - o0))), 1e-9)              # ондулятор не трогает орбиту вне себя
        self.assertGreater(nuy1 - nuy0, 1e-4)                                # естественная верт. фокусировка
        r.knob("undulator.und_01.field").set(0.5)
        nuyh = float(ra.twiss(r)["nuy"])
        self.assertAlmostEqual((nuyh - nuy0) / (nuy1 - nuy0), 0.25, delta=0.01)   # ∝ B0²
        self.assertEqual(int(dist.target_mask(r, "group:und_01").sum()), 40)
        bad = _toy_cells(und=dict(period=0.02, n_periods=20, B0=0.8))
        bad.add(lt.Drift(0.5))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            self.assertTrue(bad.is_line())
        self.assertTrue(any("не замыкается" in str(x.message) for x in w))


class TestProgramAndPid(unittest.TestCase):
    """Программа опыта (уставки по времени: рампа зазора при ограниченной скорости привода, ступенька, таблица),
    контрольные точки долгого прогона, вид контура pid_svd: при kp = kd = 0 совпадает с integral_svd."""

    def test_program_checkpoint_and_pid(self):
        import tempfile, shutil
        from synchrotronsim import lattice as lt
        from synchrotronsim.experiment import Experiment, PlantSpec, LoopSpec, RunLimits
        from synchrotronsim.simulation import Simulation
        from synchrotronsim.run import Watch
        from synchrotronsim.program import value_at
        tmp = tempfile.mkdtemp(prefix="ss_prog_"); self.addCleanup(shutil.rmtree, tmp, True)
        self.assertEqual(value_at({"addr": "a", "table": [[0, 1], [2, 3]]}, 1.0), 2.0)
        self.assertIsNone(value_at({"addr": "a", "ramp": [1, 2], "from": 0, "to": 1}, 0.5))
        with self.assertRaises(ValueError):
            Experiment(name="x", program=[{"addr": "undulator.und_01.gap", "at": 0}])
        lat = _toy_cells(und=dict(period=0.02, n_periods=20, B0=0.8, name="U1", gap_mm=6.0))
        self.addCleanup(lt.undulator_model, reset=True)
        m = lat.machine(993)
        exp = Experiment(name="prog", lattice_id=993, plant=PlantSpec("tbt", dict(nsl=4, settle_turns=10, n_part=4,
                                                                                    gap_mm=6.0)),
                         record=[Watch("undulator.und_01.gap")], run=RunLimits(steps=45, save_every=2),
                         program=[{"addr": "undulator.und_01.slew", "at": 0, "value": 1e9},
                                  {"addr": "undulator.und_01.gap", "ramp": [0, 36], "from": 6.0, "to": 12.0,
                                   "unit": "step"}])
        d = exp.to_dict()
        self.assertEqual(Experiment.from_dict(d).program, exp.program)
        self.assertNotIn("program", Experiment(name="y").to_dict())          # без программы — прежняя запись
        self.assertNotIn("save_every", Experiment(name="y").to_dict()["run"])
        run = Simulation(exp, root=tmp, machine=m, progress=None).run()
        _, _, g = run.series("undulator.und_01.gap")
        self.assertAlmostEqual(float(np.asarray(g)[-1]), 12.0, delta=1e-9)
        _, _, pg = run.series("prog.undulator.und_01.gap")
        self.assertAlmostEqual(float(np.asarray(pg)[0]), 6.0, delta=1e-12)
        self.assertTrue(os.path.exists(os.path.join(run.path, "checkpoint.npz")))
        m2 = _toy_cells().machine(994)
        noise = [dict(name="q", target="QF", plane="x", form="walk", correlation="independent",
                      quantity="position", amplitude=1e-6, freq_hz=2000.0, phase_deg=0.0)]
        out = {}
        for kind, kw in (("integral_svd", dict(gain=0.3)), ("pid_svd", dict(params=dict(kp=0.0, ki=0.3, kd=0.0)))):
            e = Experiment(name=kind, lattice_id=994,
                           plant=PlantSpec("tbt", dict(nsl=4, settle_turns=10, n_part=4)),
                           loops=[LoopSpec("fb", kind=kind, sensor="ebpm.x", actuator="hkick", rcond=1e-2, **kw)],
                           noise=noise, record=[Watch("obs.ebpm.x:rms")], run=RunLimits(steps=36))
            out[kind] = np.asarray(Simulation(e, root=tmp, machine=m2, progress=None).run()
                                   .series("obs.ebpm.x:rms")[2])
        np.testing.assert_allclose(out["pid_svd"], out["integral_svd"], rtol=1e-9)



class TestRecordingForms(unittest.TestCase):
    """Запись результата в трёх формах (папка Run(path=…), один файл H5Run, память MemoryRun) — каналы всех типов,
    переменная длина (частицы), события, вложения, массивы; перенос папка → .h5 → папка → память без потерь;
    кольцевой буфер; видео канала-карты; HDF5 читается без нашей библиотеки (h5py — как MATLAB h5read);
    запись в хранилище ревизий."""

    def _fill(self, r):
        rng = np.random.default_rng(1)
        for k in range(150):                                         # > CHUNK — несколько кусков на диске
            r.put("rms", 1e-6 * k, step=k, t=1e-3 * k, turn=10 * k)
            r.put("bpm", np.arange(4) * k, step=k, labels=["B1", "B2", "B3", "B4"], unit="м")
            if k % 10 == 0:
                r.put("map", np.full((3, 5), float(k)), step=k, kind="map", extent=[-1, 1, -2, 2], unit="Вт/мм²")
                r.put("spec", (np.linspace(0, 1, 7 + k // 10), np.ones(7 + k // 10) * k), step=k, kind="spectrum")
                r.put("beam", rng.normal(0, 1e-4, (20 - k // 10, 6)), step=k, t=1e-3 * k)
                r.put("hist", (np.ones(4) * k, np.arange(5.0)), step=k, kind="histogram")
                r.put("R", np.eye(3) * k, step=k, kind="matrix")
        r.event("loss", step=7, n=3, where="QF")
        r.attach("note.txt", b"hello", meta="m")
        r.artifact("arr", {"a": np.arange(3)}, meta="x")

    def _check(self, r):
        ch = r.channels()
        self.assertEqual({ch[k]["kind"] for k in ("rms", "bpm", "map", "spec", "beam", "hist", "R")},
                         {"scalar", "vector", "map", "spectrum", "particles", "histogram", "matrix"})
        c = r.channel("rms")
        self.assertEqual(len(c["step"]), 150)
        self.assertAlmostEqual(float(c["value"][149]), 149e-6, delta=1e-18)
        self.assertEqual(int(c["turn"][3]), 30)
        self.assertEqual(r.channel("bpm")["value"].shape, (150, 4))
        m = r.channel("map")
        self.assertEqual(m["value"].shape, (15, 3, 5)); self.assertEqual(float(m["value"][14, 0, 0]), 140.0)
        np.testing.assert_array_equal(m["extent"][0], [-1, 1, -2, 2])
        b = r.channel("beam")
        self.assertEqual(b["value"].shape, (15, 20, 6))
        self.assertEqual(list(b["len_value"][:3]), [20, 19, 18])
        self.assertTrue(np.all(np.isnan(b["value"][14, 6:])))               # дополнение NaN
        sp = r.channel("spec")
        self.assertEqual(int(sp["len_value"][14]), 21)
        self.assertEqual(r.channel("hist")["x"].shape, (15, 5))
        self.assertEqual(r.events()[0]["where"], "QF")
        self.assertEqual(r.files()["note.txt"], b"hello")
        np.testing.assert_array_equal(r.load_artifact("arr")["a"], [0, 1, 2])
        st, t, v = r.series("rms")
        self.assertEqual(len(v), 150)

    def test_forms_export_keep_video_store(self):
        import tempfile, shutil, h5py
        from synchrotronsim import recording as RC
        from synchrotronsim.run import Run
        from synchrotronsim.store_sqlite import SqliteStore
        tmp = tempfile.mkdtemp(prefix="ss_recf_"); self.addCleanup(shutil.rmtree, tmp, True)
        folder = RC.create(os.path.join(tmp, "my_results"), kind="script", config={"a": 1})
        self._fill(folder); folder.finish()
        self.assertFalse(os.path.exists(os.path.join(tmp, "my_results", "..", "tables", "runs.csv")))  # без индекса
        r1 = RC.open_recording(os.path.join(tmp, "my_results"))
        self._check(r1)
        self.assertGreater(len(r1.manifest["channels"]["map"]["parts"]), 0)
        h5 = RC.create(os.path.join(tmp, "one.h5"), kind="script")
        self._fill(h5); h5.finish()
        r2 = RC.open_recording(os.path.join(tmp, "one.h5"))
        self._check(r2)
        with h5py.File(os.path.join(tmp, "one.h5"), "r") as f:                   # без нашей библиотеки
            self.assertEqual(f["channels/map/value"].shape, (15, 3, 5))
            self.assertEqual(f["channels/map"].attrs["kind"], "map")
            self.assertIn("manifest", f.attrs)
        mem = RC.create(None, kind="script")
        self._fill(mem); mem.finish()
        self._check(mem)
        r3 = r1.to_h5(os.path.join(tmp, "conv.h5"))                               # папка → .h5 → папка → память
        self._check(r3)
        r4 = RC.export(r3, os.path.join(tmp, "back"))
        self._check(r4)
        np.testing.assert_array_equal(r4.channel("beam")["value"], r1.channel("beam")["value"])
        self._check(RC.open_recording(mem.save(os.path.join(tmp, "mem.h5")).path))
        ring = RC.create(os.path.join(tmp, "ring"), kind="script")                # кольцевой буфер
        ring.declare("big", "map", keep=100)
        ring.declare("s", "scalar", keep=10)
        for k in range(300):
            ring.put("big", np.ones((2, 2)) * k, step=k)
            ring.put("s", float(k), step=k)
        ring.finish()
        rr = Run.open(os.path.join(tmp, "ring"))
        st, _, v = rr.series("s")
        self.assertEqual(list(st), list(range(290, 300)))
        big = rr.channel("big")
        self.assertGreaterEqual(len(big["step"]), 100); self.assertLess(len(big["step"]), 100 + Run.CHUNK + 1)
        self.assertEqual(int(big["step"][-1]), 299)
        out = r1.video("map", os.path.join(tmp, "map.gif"))
        from PIL import Image
        self.assertEqual(Image.open(out).n_frames, 15)
        st_ = SqliteStore(os.path.join(tmp, "store", "store.sqlite"), working=tmp)
        r2.to_store(st_)
        self.assertIn(r2.run_id, [x["run_id"] for x in st_.list_runs()])


class TestRecorder(unittest.TestCase):
    """Самописец: свой цикл скрипта (кольцо ядра, частицы) — адреса по кольцу (живые ручки, наблюдаемые отклика),
    функции, every/period/on_change/window/at; запись в .h5; ошибка источника — событие; в прогоне Simulation —
    свой самописец и подписка опыта с новыми полями Watch (on_change, keep) пишут в тот же прогон."""

    def test_script_loop_h5(self):
        import tempfile, shutil, ring_cpp as rc
        from synchrotronsim.recorder import Recorder
        from synchrotronsim import recording as RC
        tmp = tempfile.mkdtemp(prefix="ss_rec_"); self.addCleanup(shutil.rmtree, tmp, True)
        r = rc.CppRing(machine=_toy_cells().machine(995), design_mev=1000.0, nsl=8, backend="ext", apertures=None)
        self.addCleanup(r.close)
        rec = Recorder(os.path.join(tmp, "loop.h5"), kind="script")
        rec.watch(lambda c: float(np.sqrt(np.mean(c.states[:, 0] ** 2))), name="x_rms", unit="м")
        rec.watch("element.QF.k1", on_change=True)
        rec.watch("orbit.x", kind="vector", every=5)
        rec.watch(lambda c: c.states, name="beam", kind="particles", at=("start", "end"))
        rec.watch(lambda c: float(c.turn), name="turn_avg", window=4)
        rec.watch(lambda c: 1 / 0, name="bad")
        Z = np.random.default_rng(2).normal(0, 1e-4, (50, 6)); Z[:, 4:] = 0
        k1 = r.knob("element.QF.k1")
        for k in range(20):
            if k == 10:
                k1.set(float(k1.get()[0]) + 0.01)
            Z = r.track(Z, 1, k)
            rec.sample(ring=r, states=Z, turn=k, step=k)
        R = rec.close(final=None, ring=r, states=Z, turn=20, step=20)
        self.assertIsInstance(R, RC.H5Run)
        self.assertEqual(len(R.channel("x_rms")["step"]), 20)
        self.assertEqual(len(R.channel("element.QF.k1")["step"]), 2)                 # только при изменении
        self.assertEqual(list(R.channel("orbit.x")["step"]), [0, 5, 10, 15])
        b = R.channel("beam")
        self.assertEqual(list(b["step"]), [0, 20]); self.assertEqual(b["value"].shape, (2, 50, 6))
        self.assertEqual(list(R.channel("turn_avg")["value"]), [1.5, 5.5, 9.5, 13.5, 17.5])
        self.assertTrue(any(e["name"] == "channel_error" and e["channel"] == "bad" for e in R.events()))

    def test_simulation_with_recorder_and_watch_options(self):
        import tempfile, shutil
        from synchrotronsim import lattice as lt
        from synchrotronsim.experiment import Experiment, PlantSpec, RunLimits
        from synchrotronsim.simulation import Simulation
        from synchrotronsim.run import Watch
        from synchrotronsim.recorder import Recorder
        tmp = tempfile.mkdtemp(prefix="ss_recsim_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat = _toy_cells(und=dict(period=0.02, n_periods=20, B0=0.8, name="U1", gap_mm=6.0))
        self.addCleanup(lt.undulator_model, reset=True)
        m = lat.machine(996)
        exp = Experiment(name="rec", lattice_id=996, plant=PlantSpec("tbt", dict(nsl=4, settle_turns=10, n_part=4,
                                                                                   gap_mm=6.0)),
                         record=[Watch("undulator.und_01.gap", on_change=True), Watch("obs.ebpm.x:rms", keep=3)],
                         run=RunLimits(steps=36),
                         program=[{"addr": "undulator.und_01.slew", "at": 0, "value": 1e9},
                                  {"addr": "undulator.und_01.gap", "at": 18, "value": 9.0, "unit": "step"}])
        d = exp.to_dict()
        self.assertTrue(d["record"][0]["on_change"]); self.assertNotIn("kind", d["record"][0])
        rec = Recorder()
        rec.watch(lambda c: float(c.turn), name="turn", every=6)
        rec.watch(lambda c: c.plant.ring.n_mag, name="n_mag", at="end")
        run = Simulation(exp, root=tmp, machine=m, progress=None, recorder=rec).run()
        _, _, g = run.series("undulator.und_01.gap")
        self.assertEqual(list(g), [6.0, 9.0])                                       # только изменения
        st, _, _ = run.series("obs.ebpm.x:rms")
        self.assertEqual(len(st), 3)                                                # кольцевой буфер
        self.assertEqual(len(run.series("turn")[0]), 6)
        self.assertEqual(int(run.series("n_mag")[2][0]), m.n_elements)



class TestExperimentWithoutDb(unittest.TestCase):
    """Работа без БД: машина → решётка конструктора (from_machine; игрушка с ондулятором, мультиполем, кикером и
    резонатором — ядро то же; решётка Сибири из БД — те же частоты), опыт файлом/папкой/текстом с машиной рядом и в
    хранилище, начальное состояние ручек (setup) — базовыми возмущениями кольца объекта."""

    def test_from_machine_roundtrip(self):
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import lattice as lt, db
        lat = _toy_cells(und=dict(period=0.02, n_periods=20, B0=0.8, name="U1", gap_mm=6.0))
        self.addCleanup(lt.undulator_model, reset=True)
        lat.add(lt.Multipole("M4", 0.0, knl={4: 120.0}, ksl={2: 0.3}))
        lat.elements[5].k2 = 1.5
        lat.elements.insert(1, lt.Cavity("RF", volt_mv=1.0))
        m1 = lat.machine(997)
        back = lt.Lattice.from_machine(m1)
        self.assertEqual(back.report, {})
        m2 = back.machine(998)
        r1 = rc.CppRing(machine=m1, design_mev=1000.0, nsl=8, backend="ext", apertures=None)
        r2 = rc.CppRing(machine=m2, design_mev=1000.0, nsl=8, backend="ext", apertures=None)
        self.addCleanup(r1.close); self.addCleanup(r2.close)
        D1, D2 = r1.describe(), r2.describe()
        for k in ("Leff", "theta0", "k1", "k1v", "k2", "k3", "ks", "hkick", "vkick", "edge1", "edge2"):
            np.testing.assert_allclose(D2[k], D1[k], atol=1e-12, err_msg=k)
        np.testing.assert_allclose(r2.s_out, r1.s_out, atol=1e-9)
        self.assertEqual(len(m2.cavities), 1)
        mp1, mp2 = r1.multipoles(), r2.multipoles()
        for (a1, b1), (a2, b2) in zip(mp1, mp2):
            np.testing.assert_allclose(a2, a1, atol=1e-12); np.testing.assert_allclose(b2, b1, atol=1e-12)
        sib = db.open_db().machine(2)                               # решётка БД → конструктор → те же частоты
        ls = lt.Lattice.from_machine(sib)
        rs1 = rc.CppRing(machine=sib, design_mev=3000.0, nsl=8, backend="ext", apertures=None)
        rs2 = rc.CppRing(machine=ls.machine(999), design_mev=3000.0, nsl=8, backend="ext", apertures=None)
        self.addCleanup(rs1.close); self.addCleanup(rs2.close)
        t1, t2 = ra.twiss(rs1), ra.twiss(rs2)
        self.assertAlmostEqual(float(t2["nux"]), float(t1["nux"]), delta=1e-8)
        self.assertAlmostEqual(float(t2["nuy"]), float(t1["nuy"]), delta=1e-8)

    def test_save_load_store_setup(self):
        import tempfile, shutil
        from synchrotronsim import lattice as lt
        from synchrotronsim.experiment import Experiment, PlantSpec, RunLimits
        from synchrotronsim.simulation import Simulation, build_session
        from synchrotronsim.run import Watch
        from synchrotronsim.store_sqlite import SqliteStore
        tmp = tempfile.mkdtemp(prefix="ss_nodb_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat = _toy_cells(und=dict(period=0.02, n_periods=20, B0=0.8, name="U1", gap_mm=6.0))
        self.addCleanup(lt.undulator_model, reset=True)
        m = lat.machine(1001)
        exp = Experiment(name="nodb", lattice_id=1001, plant=PlantSpec("tbt", dict(nsl=4, settle_turns=10, n_part=4,
                                                                                     gap_mm=6.0)),
                         record=[Watch("undulator.und_01.gap")], run=RunLimits(steps=18),
                         setup={"element.QF.k1": 2.6, "undulator.und_01.gap": 8.0})
        self.assertNotIn("setup", Experiment(name="y").to_dict())
        outs = []
        for path in (os.path.join(tmp, "one.ssexp"), os.path.join(tmp, "txt", "exp.toml"),
                     os.path.join(tmp, "folder")):
            exp.save(path, machine=m)
            e2, m2 = Experiment.load(path)
            self.assertEqual(e2.setup, exp.setup)
            self.assertEqual(m2.fingerprint, m.fingerprint)
            outs.append(e2)
        self.assertTrue(os.path.exists(os.path.join(tmp, "txt", "exp.ssmachine")))
        e_txt = outs[1]
        S = build_session(e_txt)                                     # машина — по machine_file, без БД
        self.addCleanup(S.close)
        D = S.plant.ring.describe()
        qf = [j for j, d in enumerate(S.plant.ring.names) if d == "QF"]
        np.testing.assert_allclose(D["k1"][qf], 2.6, atol=1e-12)    # setup — базой: пережил сброс plant'а
        S.plant.ring.apply_perturb()
        np.testing.assert_allclose(S.plant.ring.describe()["k1"][qf], 2.6, atol=1e-12)
        self.assertAlmostEqual(S.state.undulators["und_01"].gap_mm, 8.0, delta=1e-12)
        run = Simulation(e_txt, root=tmp, progress=None).run()
        self.assertAlmostEqual(float(run.series("undulator.und_01.gap")[2][0]), 8.0, delta=1e-12)
        st = SqliteStore(os.path.join(tmp, "store", "store.sqlite"), working=tmp)
        ref = e_txt.to_store(st, note="опыт без БД")
        e3 = st.get("experiment", ref.id, ref.rev)
        self.assertEqual(e3.setup, exp.setup)
        self.assertEqual(st.get("machine", str(e3.lattice_id), e3.machine_rev).fingerprint, m.fingerprint)



class TestCavityOwnParams(unittest.TestCase):
    """Резонатор со своими параметрами (V, φ, кратность): с теми же, что общие, ≡ доле общего ВЧ бит-в-бит; кик ≡
    V·sin φ; set_cavity и ручка rf.<id>.volt|phase|harmonic переживают сброс и копию; таблица папкой ≡ документ
    (сервер pipe читает колонки volt_mv/phase_deg/harmonic); .lte с RFCA на третьей гармонике → свой резонатор;
    резонатор со своими параметрами в плоскости наблюдения — ошибка."""

    def _ring(self, cavs, volt, lid, backend="ext", phase=150.0, h=20, ws=None):
        import ring_cpp as rc
        lat = _toy_cells(E=1000.0)
        lat.rf = (volt, h)
        for k, c in enumerate(cavs):
            lat.elements.insert(1 + 26 * k, c)
        m = lat.machine(lid)
        kw = dict(machine=m) if ws is None else dict(lattice=lid, ws=ws)
        r = rc.CppRing(design_mev=1000.0, nsl=8, backend=backend, apertures=None,
                       rf=dict(volt_mv=volt, harmonic=h, phase_deg=phase), **kw)
        self.addCleanup(r.close)
        return r, lat

    def test_ring_ending_with_bend_closes(self):
        """Кольцо, последний МАГНИТ которого — изгиб (дрейф после него не элемент ядра), с резонатором: шов берётся
        по концам дуги (fr_out/fr_in), не по точке выхода ящика — замыкается (прежде «линия не замкнута»)."""
        import math
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        ang = 2 * math.pi / 16
        lat = lt.Lattice("bend_last", energy_mev=3000.0, rf=(6.0, 20))
        for i in range(8):
            c = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
                 lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.5)]
            if i == 0:
                c = [lt.Drift(0.25), lt.Cavity("RF", volt_mv=6.0), lt.Drift(0.25)] + c[1:]
            lat.extend(c)
        import tempfile, shutil
        tmp = tempfile.mkdtemp(prefix="ss_seam_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat.write_tables(tmp, lattice_id=1903)                                  # сервер pipe — таблицы папкой
        Z = np.array([[1e-4, 0, 0, 0, 0, 0]])
        out = []
        for kw in (dict(machine=lat.machine(1903), backend="ext"), dict(lattice=1903, ws=tmp + os.sep, backend="pipe")):
            r = rc.CppRing(design_mev=3000.0, nsl=8, apertures=None, rf=dict(volt_mv=6.0, harmonic=20, phase_deg=150.0),
                           **kw)
            self.addCleanup(r.close)
            out.append(r.track(Z, 3))
            self.assertTrue(np.all(np.isfinite(out[-1])))
        np.testing.assert_array_equal(out[0], out[1])

    def test_own_equals_shared_kick_knob_persistence(self):
        import math, tempfile, shutil
        from synchrotronsim import lattice as lt
        Z = np.array([[1e-4, 0, 0, 0, 0.01, 1e-4], [0, 0, 0, 0, -0.02, -2e-4]])
        a, _ = self._ring([lt.Cavity("A", volt_mv=0.5), lt.Cavity("B", volt_mv=0.5)], 1.0, 1801)
        b, latb = self._ring([lt.Cavity("A", volt_mv=0.5), lt.Cavity("B", volt_mv=0.5, phase_deg=150.0, harmonic=20)],
                             0.5, 1802)
        np.testing.assert_array_equal(a.track(Z, 5), b.track(Z, 5))
        c = {x["id"]: x for x in b.cavities()}
        self.assertTrue(c["B_2"]["own"]); self.assertFalse(c["A_1"]["own"])
        b.set_cavity("B_2", harmonic=60, volt_mv=0.2, phase_deg=10.0)
        t1 = b.track(Z, 5)
        b.apply_perturb()
        np.testing.assert_array_equal(b.track(Z, 5), t1)                       # переживает сброс
        cl = b.clone()
        self.addCleanup(cl.close)
        np.testing.assert_array_equal(cl.track(Z, 5), t1)                       # и копию
        k = b.knob("rf.B_2.volt")
        self.assertAlmostEqual(float(k.get()[0]), 0.2, delta=1e-15)
        k.set(0.3)
        self.assertAlmostEqual(c and {x["id"]: x for x in b.cavities()}["B_2"]["volt_mv"], 0.3, delta=1e-15)
        o, _ = self._ring([lt.Cavity("H", volt_mv=0.5, phase_deg=30.0, harmonic=60)], 0.0, 1803)
        z1 = o.track(np.zeros((1, 6)), 1)
        mc2 = 0.51099895069
        pc = math.sqrt((math.sqrt(1000.0 ** 2 + mc2 ** 2) + 0.5 * math.sin(math.radians(30.0))) ** 2 - mc2 ** 2)
        self.assertAlmostEqual(float(z1[0, 5]), pc / 1000.0 - 1.0, delta=1e-9)
        tmp = tempfile.mkdtemp(prefix="ss_cav_"); self.addCleanup(shutil.rmtree, tmp, True)
        latb.write_tables(tmp, lattice_id=1804)                                 # таблица папкой → сервер pipe
        p, _ = self._ring([], 0.5, 1804, backend="pipe", ws=tmp + os.sep)
        b2, _ = self._ring([lt.Cavity("A", volt_mv=0.5), lt.Cavity("B", volt_mv=0.5, phase_deg=150.0, harmonic=20)],
                           0.5, 1805)
        np.testing.assert_array_equal(p.track(Z, 3), b2.track(Z, 3))
        bad = _toy_cells(E=1000.0); bad.rf = (1.0, 20)
        bad.add(lt.Cavity("END", volt_mv=0.1, harmonic=60))                     # в самом конце — плоскость наблюдения
        with self.assertRaises(Exception):
            import ring_cpp as rc
            rc.CppRing(machine=bad.machine(1806), design_mev=1000.0, nsl=8, backend="ext",
                       rf=dict(volt_mv=1.0, harmonic=20, phase_deg=150.0), start_before_first_m=0.5)

    def test_python_reference_parity(self):
        import tempfile, shutil, ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import lattice as lt
        lat = _toy_cells(E=1000.0); lat.rf = (0.5, 20)
        lat.elements.insert(1, lt.Cavity("A", volt_mv=0.5))
        lat.elements.insert(27, lt.Cavity("B", volt_mv=0.3, phase_deg=10.0, harmonic=60))
        rf = dict(volt_mv=0.5, harmonic=20, phase_deg=150.0)
        cx = rc.CppRing(machine=lat.machine(1820), design_mev=1000.0, nsl=5, backend="ext", apertures=None, rf=rf)
        self.addCleanup(cx.close)
        tmp = tempfile.mkdtemp(prefix="ss_cavpy_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat.write_tables(os.path.join(tmp, "workspace"), lattice_id=1820)
        cwd = os.getcwd(); self.addCleanup(os.chdir, cwd)
        os.chdir(tmp)                                          # эталон читает workspace/tables текущей папки
        py = ra.Ring(lattice=1820, rf=rf, design_mev=1000.0)
        self.assertEqual(sorted(getattr(n, "own", False) for v in py._cav_before.values() for n in v), [False, True])
        Z = np.array([[1e-4, 0, 0, 0, 0.01, 1e-4], [0, 0, 0, 0, -0.02, -2e-4]])
        np.testing.assert_allclose(py.track(Z, 3), cx.track(Z, 3), rtol=0, atol=1e-12)

    def test_lte_harmonic_cavity(self):
        import tempfile, shutil
        from synchrotronsim import lattice as lt
        tmp = tempfile.mkdtemp(prefix="ss_lte_"); self.addCleanup(shutil.rmtree, tmp, True)
        C = 8 * 4.0
        f1 = 20 * 299792458.0 / C
        txt = "\n".join([
            "D1: DRIF, L=0.4", "QF: KQUAD, L=0.2, K1=2.5", "QD: KQUAD, L=0.2, K1=-2.5",
            "B: CSBEND, L=1.0, ANGLE=0.39269908169872414", "D2: DRIF, L=0.3",
            "RF1: RFCA, VOLT=1.0e6, FREQ=%r, PHASE=150" % f1, "RF3: RFCA, VOLT=0.3e6, FREQ=%r, PHASE=10" % (3 * f1),
            "CELL: LINE=(D1, QF, D2, B, D2, QD, D2, B, D2)", "R: LINE=(RF1, 3*CELL, RF3, 5*CELL)", ""])
        p = os.path.join(tmp, "x.lte")
        with open(p, "w") as f:
            f.write(txt)
        lat = lt.from_lte(p, energy_mev=1000.0)
        self.assertEqual(lat.rf, (1.0, 20))
        h3 = [e for e in lat.elements if e.kind == "cavity" and e.cav_own]
        self.assertEqual(len(h3), 1)
        self.assertEqual(h3[0].harmonic, 60.0); self.assertEqual(h3[0].phase_deg, 10.0)
        m = lat.machine(1807)
        own = [c for c in m.cavities if c.own]
        self.assertEqual(len(own), 1); self.assertAlmostEqual(own[0].volt_mv, 0.3, delta=1e-12)


class TestCommissioningAnyMachine(unittest.TestCase):
    """Ввод в строй на машине конструктора: ошибки по допускам «вид/тип → σ» (обрезанный гаусс, обмотки одной
    позой), коррекция орбиты (SVD; протяжка, когда орбиты нет), ансамбль с task; имена SP по паспорту машины;
    составной объект на решётке без секступолей (оптические контуры не заданы)."""

    def test_random_errors_and_correction(self):
        from synchrotronsim import commissioning as cm, response as rs
        m = _toy_cells().machine(1810)
        tol = {"quad": dict(dx=50e-6, dy=50e-6, droll=1e-4, field=1e-3), "Q*": dict(dx=40e-6),
               "dipole": dict(field=1e-3)}
        v = cm.random_errors(m, tol, seed=3, cutoff=2.0)
        k = {str(m.elements.device_type[j]) for j in range(len(m.elements))}
        self.assertTrue(all(abs(p[0]) <= 2.0 * 50e-6 + 1e-18 for p in v.pose))
        self.assertEqual(len(v.instance_ids), 32)                              # 16 квадруполей + 16 изгибов
        qd = [i for i, iid in enumerate(v.instance_ids) if str(m.elements.kind[[str(x) for x in m.elements.instance_id].index(iid)]) == "quad"]
        self.assertTrue(all(v.pose[i, 2] == 0.0 for i in qd))                  # dz не задан
        self.assertIn("QF", k)
        with self.assertRaises(ValueError):
            cm.random_errors(m, {"quad": dict(bad=1.0)}, seed=1)
        rows = cm.ensemble(m, tol, seeds=range(4), task=lambda r, v_, res: {"n": int(r.n_mag)})
        self.assertTrue(all(r["ok"] for r in rows))
        self.assertTrue(all(r["rms_after"][0] < r["rms_before"][0] for r in rows))
        self.assertEqual(rows[0]["n"], 48)
        r = cm.ring(m)
        self.addCleanup(r.close)
        names = rs.Index(r).names
        self.assertTrue(all(nm.startswith("SP01.") for nm in names))           # паспорт: 1 суперпериод

    def test_composite_without_optics_loops(self):
        import tempfile, shutil
        from synchrotronsim.experiment import Experiment, PlantSpec, RunLimits
        from synchrotronsim.simulation import Simulation
        tmp = tempfile.mkdtemp(prefix="ss_comp_"); self.addCleanup(shutil.rmtree, tmp, True)
        m = _toy_cells().machine(1811)
        exp = Experiment(name="c", lattice_id=1811, plant=PlantSpec("composite", dict(nsl=4, settle_turns=10,
                                                                                       n_part=4)),
                         run=RunLimits(steps=18))
        run = Simulation(exp, root=tmp, machine=m, progress=None).run()
        self.assertEqual(run.status, "done")


class TestExperimentBeamKernel(unittest.TestCase):
    """Пучок опыта (gaussian, twiss, matched, particles со смещением инжекции) и блок настроек ядра (order,
    edge_order, radiation, apertures) доходят до объекта управления; неизвестный ключ ядра — ошибка."""

    def test_beam_and_kernel(self):
        from synchrotronsim.experiment import Experiment, PlantSpec
        from synchrotronsim.simulation import build_session
        from synchrotronsim.beam import from_spec
        m = _toy_cells().machine(1812)
        for beam, n in (({"kind": "gaussian", "n": 50, "sigma": [1e-4, 0, 5e-5, 0, 0, 1e-3]}, 50),
                        ({"kind": "twiss", "n": 200, "emit_x": 1e-8, "emit_y": 1e-9, "sigma_delta": 1e-3}, 200),
                        ({"kind": "matched", "n": 100, "emittances": [1e-8, 1e-9]}, 100),
                        ({"kind": "particles", "states": [[1e-3, 0, 0, 0, 0, 0]], "offset": [2e-3, 0, 0, 0, 0, 0]}, 1)):
            exp = Experiment(name="b", lattice_id=1812, plant=PlantSpec("tbt", dict(nsl=4, settle_turns=10)),
                             beam=beam, kernel=dict(radiation="mean", edge_order=2, order=2, apertures=None))
            S = build_session(exp, machine=m)
            self.addCleanup(S.close)
            self.assertEqual(S.plant._bunch0.shape, (n, 6))
            self.assertEqual(S.plant.ring.edge_order, 2); self.assertEqual(S.plant.ring.order, 2)
            if beam["kind"] == "particles":
                self.assertAlmostEqual(float(S.plant._bunch0[0, 0] - S.plant.CO[0]), 3e-3, delta=1e-15)
        Z = from_spec({"kind": "gaussian", "n": 20000, "sigma": [1e-4, 0, 0, 0, 0, 0], "seed": 1})
        self.assertAlmostEqual(float(np.std(Z[:, 0])), 1e-4, delta=3e-6)
        with self.assertRaises(ValueError):
            build_session(Experiment(name="k", lattice_id=1812, plant=PlantSpec("tbt", dict(nsl=4)),
                                     kernel=dict(foo=1)), machine=m)
        self.assertNotIn("beam", Experiment(name="y").to_dict())


class TestPaperBenchmarks(unittest.TestCase):
    """Эталоны по статьям (examples/papers, параметры FAST): демпфирование ИД (PETRA IV) — ΔU₀ на ИД по формуле
    Видеманна; двойная ВЧ (SOLEIL II) — σδ и σt трекинга ≡ интегралы и Хаиссински, удлинение плоским потенциалом;
    ADTS по пооборотным BPM + NAFF (LHC) ≡ нормальная форма; существование орбиты (APS-U) — доля падает с ошибками."""

    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, os.path.join(ROOT, "examples", "papers"))
        import run_all
        cls.ra = run_all

    def _check(self, name):
        mod = self.ra.load(name)
        r = mod.run(**mod.FAST)
        for c in r["checks"]:
            self.assertTrue(c["ok"], f"{name}: {c['name']}: {c['value']} против {c['reference']} ({c['rel']})")
        return r

    def test_petra4_id_damping(self):
        r = self._check("petra4_id_damping")
        self.assertLess(r["rows"][-1]["ex0_pm"], r["rows"][0]["ex0_pm"])
        self.assertGreater(r["rows"][-1]["U0_mev"], r["rows"][0]["U0_mev"])

    def test_double_rf(self):
        r = self._check("double_rf_flat_potential")
        self.assertGreater(r["cases"]["flat"]["sigma_t"], 1.5 * r["cases"]["single"]["sigma_t"])

    def test_adts_tbt(self):
        self._check("lhc_adts_tbt")

    def test_orbit_existence(self):
        r = self._check("apsu_orbit_existence")
        self.assertEqual(r["rows"][0]["n"], 6)

    def test_csv_summary(self):
        import tempfile
        rows = [dict(benchmark="b", name="x", value=1.5, reference=1.25, rel=0.2, ok=True, seconds=3.0)]
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "s.csv")
            self.ra.write_csv(rows, p)
            with open(p, encoding="utf-8-sig") as f:
                self.assertEqual(f.read().splitlines()[1], "b;x;1,5;1,25;0,2;да;3")


class TestModels3D(unittest.TestCase):
    """3D-модели элементов (synchrotronsim.models3d): точность селекторов (элемент > тип > шаблон > вид > все; при
    равной — позже), рамка модели → рамка элемента (единицы, оси, доворот, origin, растяжение по length, сдвиг),
    набор файлом и упаковка с опытом (папка, .toml, .ssexp), справочник БД, сцена viz и тела кокпита."""

    @classmethod
    def setUpClass(cls):
        import math, tempfile
        import pyvista as pv
        from synchrotronsim import lattice as lt
        cls.tmp = tempfile.mkdtemp(prefix="ss_m3_")
        cls.cube = os.path.join(cls.tmp, "cad", "quad.stl")
        os.makedirs(os.path.dirname(cls.cube))
        pv.Cube(x_length=300.0, y_length=400.0, z_length=200.0).triangulate().save(cls.cube)   # мм
        ang = 2 * math.pi / 16
        cls.lat = lt.Lattice("m3", energy_mev=1000.0)
        for i in range(8):
            cls.lat.extend([lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang),
                            lt.Drift(0.3), lt.Quad("QD", 0.4, -2.5), lt.Drift(0.3), lt.Monitor("BPM"),
                            lt.Bend("B", 1.0, ang), lt.Drift(0.5)])

    @classmethod
    def tearDownClass(cls):
        import shutil
        shutil.rmtree(cls.tmp, True)

    def test_selectors_precedence_and_table(self):
        from synchrotronsim import models3d as m3, viz
        ms = (m3.ModelSet().assign("kind:quad", self.cube).assign("QF", m3.box(0.1, 0.1))
              .assign("#2", None).assign("XX*", m3.box()).assign("quad", m3.cylinder(0.1)))
        sc = viz.Scene(self.lat, models=ms)
        self.assertEqual(sc.unmatched, ["XX*"])
        t = sc.model_table()
        self.assertEqual(t[0]["device"], "QF")
        self.assertEqual((t[0]["selector"], t[0]["model"]), ("QF", "box"))                     # тип > вид
        self.assertEqual((t[2]["device"], t[2]["model"]), ("QD", "скрыт"))                      # элемент > тип
        qd = [r for r in t if r["device"] == "QD" and r["index"] != 2]
        self.assertEqual({(r["selector"], r["model"]) for r in qd}, {("quad", "cylinder")})    # вид: позже — сильнее
        self.assertEqual(t[1]["model"], "—")                                                    # диполь — блок
        self.assertEqual(sc.box_counts["dipole"], 16)
        self.assertNotIn("quad", sc.box_counts)
        self.assertEqual(sum(p["count"] for p in sc.model_parts()), 15)                         # QF 8 + QD 7

    def test_frame_units_axes_length(self):
        from synchrotronsim import models3d as m3
        ext = lambda V: V.max(0) - V.min(0)
        V, F = m3.Model3D(file=self.cube).local(0.2)
        np.testing.assert_allclose(ext(V), [0.3, 0.4, 0.2], atol=1e-12)                      # мм → м, оси как есть
        self.assertEqual(F.shape[1], 3)
        V, _ = m3.Model3D(file=self.cube, beam="+y", up="+x").local(0.2)                       # y модели — вдоль
        np.testing.assert_allclose(ext(V), [0.4, 0.2, 0.3], atol=1e-12)
        V, _ = m3.Model3D(file=self.cube, length=0.3).local(0.6)                               # растяжение L/length
        np.testing.assert_allclose(ext(V), [0.6, 0.4, 0.2], atol=1e-12)
        V, _ = m3.Model3D(file=self.cube, length="bbox").local(0.15)
        np.testing.assert_allclose(ext(V), [0.15, 0.4, 0.2], atol=1e-12)
        V, _ = m3.Model3D(file=self.cube, origin="entry", length=0.3).local(0.6)               # передняя грань на входе
        self.assertAlmostEqual(float(V[:, 0].min()), -0.3, delta=1e-12)
        self.assertAlmostEqual(float(V[:, 0].max()), 0.3, delta=1e-12)
        V, _ = m3.Model3D(file=self.cube, rot_deg=(0, 0, 90), offset=(0, 0, 0.05)).local(0.2)
        np.testing.assert_allclose(ext(V), [0.4, 0.3, 0.2], atol=1e-12)
        self.assertAlmostEqual(float(V[:, 2].mean()), 0.05, delta=1e-12)
        with self.assertRaises(ValueError):
            m3.Model3D(file=self.cube, beam="+z", up="-z")
        with self.assertRaises(ValueError):
            m3.Model3D(file=self.cube, shape="box")
        Vb, Fb = m3._read_builtin(self.cube)                                                    # без pyvista — то же
        Vp, Fp = m3.read_mesh(self.cube)
        self.assertEqual(len(Fb), len(Fp))
        np.testing.assert_allclose(np.sort(Vb[Fb].reshape(-1, 3), 0), np.sort(Vp[Fp].reshape(-1, 3), 0), atol=1e-4)

    def test_scene_placement_follows_element_frame(self):
        from synchrotronsim import models3d as m3, viz
        sc = viz.Scene(self.lat, models=m3.ModelSet().assign("QD", self.cube, length=0.3))
        part = sc.model_parts()[0]
        self.assertEqual(part["count"], 8)
        j = sc.names.index("QD")
        D = sc.D
        c, a = np.asarray(D["center"][j]), np.asarray(D["axis"][j])
        V = part["V"][: len(part["V"]) // 8]                                                    # первый QD
        np.testing.assert_allclose(V.mean(0), c, atol=1e-12)
        along = (V - c) @ a
        self.assertAlmostEqual(float(along.max() - along.min()), float(D["Leff"][j]), delta=1e-12)   # 0,4 м

    def test_files_pack_and_experiment_forms(self):
        import pyvista as pv
        from synchrotronsim import models3d as m3
        from synchrotronsim.experiment import Experiment, PlantSpec
        ms = m3.ModelSet().assign("kind:quad", self.cube, length=0.3, color="#123456").assign("#1", None)
        for ext in ("toml", "json"):
            f = ms.save(os.path.join(self.tmp, "sets", f"models.{ext}"))
            self.assertEqual(m3.ModelSet.load(f).rules, ms.rules)
        exp = Experiment(name="m3", lattice_id=1960, plant=PlantSpec("tbt", dict(nsl=4)), models=ms.to_dict())
        self.assertEqual(Experiment.from_toml(exp.to_toml()).models, exp.models)
        m = self.lat.machine(1960)
        for form in ("dir", "e.toml", "e.ssexp"):
            dst = os.path.join(self.tmp, "exp_" + form.replace(".", "_"))
            os.makedirs(dst, exist_ok=True)
            path = exp.save(dst if form == "dir" else os.path.join(dst, form), machine=m)
            e2, _ = Experiment.load(path)
            ms2 = e2.model_set()
            self.assertEqual(len(ms2.rules), 2)
            self.assertTrue(all(os.path.exists(f) for f in ms2.files))
            self.assertNotEqual(os.path.dirname(ms2.files[0]), os.path.dirname(self.cube))   # копия, не оригинал
            self.assertEqual(pv.read(ms2.files[0]).n_cells, pv.read(self.cube).n_cells)
            self.assertEqual([r[1].length for r in ms2.rules], [0.3, None])

    def test_from_machine_db_and_budget(self):
        from synchrotronsim import models3d as m3, viz
        from synchrotronsim.store import open_store
        m = open_store().machine(26)
        ms = m3.ModelSet.from_machine(m)
        self.assertGreater(len(ms), 50)
        self.assertEqual(ms.missing, [])
        dq = next(mm for s, mm in ms.rules if m.devices[s].kind == "dq" and abs(m.devices[s].rot_z) > 1)
        self.assertAlmostEqual(dq.rot_deg[2], 180.0, delta=1e-9)                              # rot_z_deg справочника
        sc = viz.Scene(26, tri_cap=500_000)
        n = sum(len(p["F"]) for p in sc.model_parts())
        self.assertLess(n, 600_000)
        self.assertGreater(n, 300_000)
        self.assertEqual(len(viz.Scene(26, models=None).model_parts()), 0)

    def test_cockpit_bodies(self):
        from synchrotronsim import models3d as m3
        from synchrotronsim.experiment import Experiment, PlantSpec
        from synchrotronsim.simulation import build_session
        from client import scene3d
        ms = m3.ModelSet().assign("kind:quad", self.cube, length=0.3, color="#123456").assign("BPM", m3.cylinder(0.05))
        exp = Experiment(name="m3", lattice_id=1961, plant=PlantSpec("tbt", dict(nsl=4, settle_turns=5)),
                         models=ms.to_dict())
        S = build_session(exp, machine=self.lat.machine(1961))
        self.addCleanup(S.close)
        g = scene3d.build_geometry(S.plant, S.state, models=exp.model_set())
        self.assertEqual(len(g["models"]), 2)
        meshes, covered = scene3d.magnet_meshes(g["magnets"], models=g["models"])
        self.assertEqual(len(covered), 24)                                                     # 16 квадруполей + 8 BPM
        self.assertEqual(meshes["model0"][2], "#123456")
        sm = scene3d.SceneModel(g)
        self.assertEqual(len(sm.magnet_boxes(exclude=covered)), 16)                            # диполи — блоками
        g0 = scene3d.build_geometry(S.plant, S.state)                                         # без набора — как прежде
        self.assertNotIn("models", g0)
        self.assertFalse(any("model" in x for x in g0["magnets"]))


def _has_elegant():
    try:
        import elegant_diag as ed
        ed._exe("elegant"); ed._exe("sdds2stream")
        return True
    except Exception:
        return False

def _ring3d(kind, E=3000.0, ncell=8, rf=(6.0, 20)):
    """Кольцо FODO конструктора: planar | dogleg (вертикальные дог-леги вниз в ячейке 1 и вверх в 5) | vertical (все
    изгибы TILT = π/2 — кольцо в вертикальной плоскости) | tilt45 (TILT = π/4 — плоскость под 45°)."""
    from synchrotronsim import lattice as lt
    ang = 2 * math.pi / (2 * ncell)
    tilt = {"vertical": math.pi / 2, "tilt45": math.pi / 4}.get(kind, 0.0)
    lat = lt.Lattice(kind, energy_mev=E, rf=rf)
    for i in range(ncell):
        c = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang, tilt=tilt),
             lt.Drift(0.3), lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang, tilt=tilt),
             lt.Drift(0.3), lt.Monitor("BPM"), lt.Drift(0.2)]
        if kind == "dogleg" and i in (1, 5):
            th = 0.04 if i == 1 else -0.04
            c = [lt.Bend("BV1", 0.15, th, tilt=math.pi / 2), lt.Drift(0.2),
                 lt.Bend("BV2", 0.15, -th, tilt=math.pi / 2)] + c[1:]
        if i == 0 and rf:
            c = [lt.Drift(0.2), lt.Cavity("RF", volt_mv=rf[0]), lt.Drift(0.3)] + c[1:]
        lat.extend(c)
    return lat


class TestNonPlanarLattice(unittest.TestCase):
    """Неплоская решётка: изгиб с TILT поворачивает плоскость изгиба (конструктор — 3D-обход, позы в соглашении
    ядра; плоские таблицы прежние), проектный крен — столбец tilt (Machine.tilts, документ), строки трекинга и
    аналитики — в опорной рамке (финиш линии тоже), интегралы излучения с вертикальной дисперсией ≡ Чао, матрица
    линии ≡ elegant (CSBEND/KQUAD с TILT)."""

    def _ring(self, lat, lid, nsl=8, **kw):
        import ring_cpp as rc
        r = rc.CppRing(machine=lat.machine(lid), design_mev=float(lat.energy_mev), nsl=nsl, apertures=None,
                       backend="ext", **kw)
        self.addCleanup(r.close)
        return r

    def test_survey_closure_and_poses(self):
        import matrix_tracker as mt
        from synchrotronsim import lattice as lt
        for kind in ("dogleg", "vertical", "tilt45"):
            lat = _ring3d(kind)
            c = lat.closure()
            self.assertFalse(c["planar"]); self.assertTrue(c["closed"], c)
            for ps in lat.survey():                                  # поза ящика ≡ frame(yaw, pitch, roll) ядра
                A, U, V = mt.frame(ps.yaw, ps.pitch, ps.roll)
                ba, bu, bv = ps.box_frame()
                self.assertLess(max(np.abs(A - ba).max(), np.abs(U - bu).max(), np.abs(V - bv).max()), 1e-12)
        self.assertTrue(_ring3d("planar").closure()["planar"])
        z = [ps.center[2] for ps in _ring3d("dogleg").survey()]
        self.assertAlmostEqual(min(z), -2 * 0.075 * 0.04 / 2 * 2 - 0.2 * math.sin(0.04), delta=2e-4)   # ступень вниз
        bad = _ring3d("dogleg"); bad.elements = [e for e in bad.elements if e.name != "BV2" or e.angle > 0]
        self.assertFalse(bad.closure()["closed"])                    # одна ступень — уровень не вернулся
        line = lt.Lattice("dog", [lt.Drift(0.5), lt.Bend("BV1", 1.0, 0.1, tilt=math.pi / 2), lt.Drift(1.0),
                                  lt.Bend("BV2", 1.0, -0.1, tilt=math.pi / 2), lt.Quad("Q", 0.2, 1.0), lt.Drift(0.5)],
                          energy_mev=3000.0, line=True)
        r = self._ring(line, 2001, nsl=40)
        Z = r.track_elements(np.zeros((1, 6)))[0]
        self.assertLess(np.abs(Z[:, :4]).max(), 1e-8)                 # частица на оси не сходит с опорной орбиты

    def test_tilt_column_document_and_planar_tables(self):
        import tempfile, shutil
        from synchrotronsim import lattice as lt
        from synchrotronsim.documents import save_machine, load_machine
        from synchrotronsim.store import open_store
        lat = _ring3d("dogleg")
        t = lat.tables(2002)["lattice_configs"]
        self.assertEqual(t["header"][-1], "tilt")
        m = lat.machine(2002)
        et = m.element_tilts()
        self.assertEqual(sorted(set(np.round(et, 12))), [0.0, round(math.pi / 2, 12)])
        tmp = tempfile.mkdtemp(prefix="ss_np_"); self.addCleanup(shutil.rmtree, tmp, True)
        p = save_machine(m, os.path.join(tmp, "m.ssmachine")) or os.path.join(tmp, "m.ssmachine")
        m2 = load_machine(os.path.join(tmp, "m.ssmachine"))
        self.assertEqual(m2.fingerprint, m.fingerprint)
        np.testing.assert_array_equal(m2.element_tilts(), et)
        self.assertNotIn("tilt", _ring3d("planar").tables(2003)["lattice_configs"]["header"])
        self.assertIsNone(_ring3d("planar").machine(2003).tilts)
        self.assertIsNone(open_store().machine(26).tilts)            # решётки БД — прежние, без столбца
        back = lt.from_machine(m)                                     # машина → конструктор: крен из tilts, 3D-обход
        self.assertFalse(back.planar)
        self.assertEqual(sum(1 for e in back.elements if e.tilt), 4)
        self.assertFalse(back.report.get("наклон pitch / высота z (вне плоскости)"))
        self.assertTrue(back.closure()["closed"])

    def test_vertical_ring_is_swapped_planar(self):
        import ring_analysis as ra
        v = self._ring(_ring3d("vertical", rf=None), 2004, nsl=40)
        lat_p = _ring3d("planar", rf=None)
        for e in lat_p.elements:                                     # x ↔ y: квадруполи меняют знак
            if e.kind == "quad":
                e.k1 = -e.k1
        p = self._ring(lat_p, 2005, nsl=40)
        Mv, Mp = ra.one_turn_matrix(v)[1], ra.one_turn_matrix(p)[1]
        P = np.eye(6)[[2, 3, 0, 1, 4, 5]]
        np.testing.assert_allclose(Mv, P @ Mp @ P.T, atol=1e-8)
        tv, tp = ra.twiss(v), ra.twiss(p)                             # строки — в опорной рамке
        self.assertLess(np.abs(tv["etax"]).max(), 1e-9)
        np.testing.assert_allclose(tv["etay"], tp["etax"], atol=1e-7)
        np.testing.assert_allclose(tv["betay"], tp["betax"], rtol=1e-6)
        self.assertAlmostEqual(float(tv["nuy"]), float(tp["nux"]), delta=1e-7)
        self.assertAlmostEqual(float(tv["nux"]), float(tp["nuy"]), delta=1e-7)

    def test_rows_reference_frame_bpm_and_restart(self):
        import ring_analysis as ra
        r = self._ring(_ring3d("dogleg", rf=None), 2006)
        k = list(r.names).index("BV1")
        self.assertAlmostEqual(float(r.row_tilt[k]), math.pi / 2, delta=1e-15)
        Z0 = np.array([[2e-4, 1e-5, -1e-4, 2e-5, 0.0, 1e-4]])
        raw = r._be.track_elements(r._states(Z0), 0)
        ref = r.track_elements(Z0)
        np.testing.assert_allclose(ref[0, k, [0, 1, 2, 3]], [-raw[0, k, 2], -raw[0, k, 3], raw[0, k, 0], raw[0, k, 1]],
                                   atol=1e-18)                        # ψ = π/2: x = −y′, y = x′
        q = next(j for j in range(k + 1, r.n_mag) if not r.row_tilt[j])
        np.testing.assert_array_equal(ref[0, q], raw[0, q])           # неповёрнутый элемент — без изменений
        b = r.track_bpm(Z0, 1, [k, q])
        np.testing.assert_allclose(b[0, 0], ref[0, [k, q]], atol=1e-18)
        two = np.vstack([Z0, -0.5 * Z0])
        mo = r.track_bpm_moments(two, 1, [k])
        rows2 = r.track_elements(two)[:, k, :]
        np.testing.assert_allclose(mo["mean"][0, 0], rows2.mean(0), atol=1e-15)
        np.testing.assert_allclose(mo["cov"][0, 0], np.cov(rows2.T, bias=True), atol=1e-15)
        rest = r.track_tbt_from(ref[:, k, :], k, 1)                   # старт со строки повёрнутого изгиба
        np.testing.assert_allclose(rest[0, 1], r.track(Z0, 1)[0], atol=1e-15)

    def test_line_finish_reference_frame(self):
        """Финиш линии ядро строит «по уровню»; после наклонного изгиба опорная рамка накатывается — состояния на
        финише переводятся в опорную (end_tilt), матрица линии ≡ трекинг по элементам."""
        import ring_analysis as ra
        from synchrotronsim import lattice as lt
        line = lt.Lattice("t", [lt.Drift(0.5), lt.Quad("QF", 0.2, 1.0), lt.Drift(0.3),
                                lt.Bend("BT", 0.8, 0.12, tilt=0.3), lt.Drift(0.5)], energy_mev=3000.0, line=True)
        r = self._ring(line, 2007, nsl=40)
        poses, P_end, (a, u, v) = line._walk()
        F = r.describe()["finish_fr_in"]
        roll = math.atan2(float(np.cross(u, F[2]) @ a), float(u @ F[2]))
        self.assertAlmostEqual(r.end_tilt, roll, delta=1e-12)
        self.assertGreater(abs(r.end_tilt), 1e-3)
        Z0 = np.array([[1e-4, 0, 2e-4, 0, 0, 0]])
        np.testing.assert_allclose(r.track(Z0, 1)[0][[0, 1, 2, 3, 5]], r.track_elements(Z0)[0, -1][[0, 1, 2, 3, 5]],
                                   atol=1e-18)                        # 5-я: у track — отклонение пути, у строк — путь

    @unittest.skipUnless(_has_elegant(), "нет elegant")
    def test_tilted_line_matches_elegant(self):
        import ring_analysis as ra, elegant_diag as ed
        from synchrotronsim import lattice as lt
        E = 3000.0
        spec = [("drift", 0.5, {}), ("quad", 0.2, dict(k1=1.0)), ("drift", 0.3, {}),
                ("bend", 1.0, dict(angle=0.1, tilt=math.pi / 2)), ("drift", 0.5, {}), ("quad", 0.2, dict(k1=-1.0)),
                ("drift", 0.3, {}), ("bend", 1.0, dict(angle=0.1)), ("drift", 0.5, {}),
                ("bend", 0.8, dict(angle=0.12, tilt=0.3)), ("drift", 0.5, {}), ("quad", 0.2, dict(k1=0.8, tilt=0.2)),
                ("drift", 0.4, {})]
        els, defs = [], []
        for i, (k, L, q) in enumerate(spec):
            if k == "drift":
                els.append(lt.Drift(L)); defs.append(f"E{i}: DRIF, L={L!r}")
            elif k == "quad":
                els.append(lt.Quad(f"Q{i}", L, q["k1"], tilt=q.get("tilt", 0.0)))
                defs.append(f"E{i}: KQUAD, L={L!r}, K1={q['k1']!r}, TILT={q.get('tilt', 0.0)!r}, N_KICKS=200")
            else:
                els.append(lt.Bend(f"B{i}", L, q["angle"], tilt=q.get("tilt", 0.0)))
                defs.append(f"E{i}: CSBEND, L={L!r}, ANGLE={q['angle']!r}, TILT={q.get('tilt', 0.0)!r}, E1=0, E2=0, "
                            f"N_KICKS=400, INTEGRATION_ORDER=4")
        r = self._ring(lt.Lattice("t", els, energy_mev=E, line=True), 2008, nsl=80)
        Ro = ra.transfer_matrices(r)[1][-1]
        os.makedirs(ed.DIAG, exist_ok=True)
        with open(os.path.join(ed.DIAG, "ss_tilt_test.lte"), "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(defs) + "\nL: LINE=(" + ",".join(f"E{i}" for i in range(len(spec))) + ")\n")
        ed.run("ss_tilt_test.ele", '&run_setup lattice="ss_tilt_test.lte", use_beamline="L", p_central_mev=%r, '
               'default_order=1 &end\n&matrix_output SDDS_output="ss_tilt_test.mat", SDDS_output_order=1, '
               'individual_matrices=0, &end\n&run_control &end\n&bunched_beam &end\n&track &end\n' % E)
        cols = [f"R{i}{j}" for i in range(1, 7) for j in range(1, 7)]
        c = ed.columns("ss_tilt_test.mat", cols)
        Re = np.stack([c[k] for k in cols], 1).reshape(-1, 6, 6)[-1]
        idx = [0, 1, 2, 3, 5]
        np.testing.assert_allclose(Ro[np.ix_(idx[:4], idx)], Re[np.ix_(idx[:4], idx)], atol=1e-7)
        self.assertGreater(Ro[2, 5], 0.1)                             # TILT = +π/2 с ANGLE > 0 — вниз, как elegant

    def test_radiation_integrals_vs_chao(self):
        import ring_analysis as ra, ring_matrix as rm
        from synchrotronsim import response as rs
        for kind, ey_ref in (("dogleg", None), ("vertical", None)):
            lat = _ring3d(kind)
            m = lat.machine(2010)
            r = self._ring(lat, 2010)
            rad = rm.radiation_integrals(r)
            self.assertFalse(rad["coupled_bends"])
            ph = 180.0 - math.degrees(math.asin(rad["U0"] / 6.0))
            rq = rs.make_ring(m, nsl=16, radiation="mean", rf=dict(volt_mv=6.0, harmonic=20, phase_deg=ph))
            self.addCleanup(rq.close)
            o6 = ra.closed_orbit(rq, dims=6)
            M, B = ra.isr_diffusion_matrix(rq, o6)
            _, em = ra.equilibrium_moments(M, B)
            self.assertAlmostEqual(rad["ey0"] / em[1], 1.0, delta=0.01)   # εy от вертикальной дисперсии
            if kind == "vertical":
                self.assertLess(rad["ex0"], 1e-30)
                self.assertLess(em[0], 1e-15)
        p = rm.radiation_integrals(self._ring(_ring3d("planar"), 2011))
        t = rm.radiation_integrals(self._ring(_ring3d("tilt45"), 2012))
        self.assertTrue(t["coupled_bends"])
        self.assertTrue(math.isnan(t["ex0"]) and math.isnan(t["Jx"]))   # раздельных плоскостей нет — NaN, не число
        self.assertAlmostEqual(t["U0"], p["U0"], delta=1e-12 * p["U0"])  # U0 — только от I2
        self.assertEqual(p["ey0"], 0.0); self.assertFalse(p["coupled_bends"])

    def test_lte_tilted_bend_and_scene(self):
        import tempfile, shutil
        from synchrotronsim import lattice as lt, viz
        tmp = tempfile.mkdtemp(prefix="ss_np_"); self.addCleanup(shutil.rmtree, tmp, True)
        f = os.path.join(tmp, "v.lte")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("D: DRIF, L=0.5\nQ: QUAD, L=0.2, K1=1.0\nBV: SBEN, L=1.0, ANGLE=0.1, TILT=1.5707963267948966\n"
                     "BW: SBEN, L=1.0, ANGLE=-0.1, TILT=1.5707963267948966\nL: LINE=(D, Q, D, BV, D, BW, D)\n")
        lat = lt.from_lte(f, energy_mev=3000.0)
        lat.line = True
        self.assertFalse(lat.planar)
        sc = viz.Scene(lat)
        sc.track(np.array([[1e-3, 0, 0, 0, 0, 0]]), turns=1)
        P = sc.paths[0, 0]
        self.assertLess(float(P[:, 2].min()), -0.05)                 # траектория уходит вниз и возвращается
        j = list(sc.ring.names).index("BV")
        np.testing.assert_allclose(P[j], sc.Drows["fr_out"][j][0] + sc.states[0, 0, j, 0] * sc.Drows["fr_out"][j][2]
                                   + sc.states[0, 0, j, 2] * sc.Drows["fr_out"][j][3], atol=1e-12)


class TestRotatePlanes(unittest.TestCase):
    """Плоскость поворота (lt.Rotate — SROT MAD-X / ROTATE elegant): поворачивает систему координат опорной орбиты
    вокруг оси пучка для всего, что дальше. Rotate(ψ) + изгиб + Rotate(−ψ) ≡ изгиб с tilt ψ (геометрия, трекинг;
    строка самого изгиба — в повёрнутой системе), кольцо с дог-легами через повороты ≡ дог-легам TILT, хвостовой
    поворот линии поворачивает координаты финиша, ROTATE elegant ≡ импорт, машина → конструктор сохраняет повороты,
    экспорт pyAT/MAD-X с TILT ≡ частотам ядра."""

    def _ring(self, lat, lid, nsl=8):
        import ring_cpp as rc
        r = rc.CppRing(machine=lat.machine(lid), design_mev=float(lat.energy_mev), nsl=nsl, apertures=None,
                       backend="ext")
        self.addCleanup(r.close)
        return r

    @staticmethod
    def _dogleg_rot(E=3000.0, ncell=8):
        from synchrotronsim import lattice as lt
        ang = 2 * math.pi / (2 * ncell)
        lat = lt.Lattice("rotdog", energy_mev=E, rf=(6.0, 20))
        for i in range(ncell):
            c = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
                 lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3), lt.Monitor("BPM"),
                 lt.Drift(0.2)]
            if i in (1, 5):
                th = 0.04 if i == 1 else -0.04
                c = [lt.Rotate(math.pi / 2), lt.Bend("BV1", 0.15, th), lt.Drift(0.2), lt.Bend("BV2", 0.15, -th),
                     lt.Rotate(-math.pi / 2)] + c[1:]
            if i == 0:
                c = [lt.Drift(0.2), lt.Cavity("RF", volt_mv=6.0), lt.Drift(0.3)] + c[1:]
            lat.extend(c)
        return lat

    def test_rotate_bend_equals_tilted_bend(self):
        from synchrotronsim import lattice as lt
        tail = [lt.Drift(0.5), lt.Quad("Q", 0.2, 1.0), lt.Drift(0.4)]
        A = lt.Lattice("a", [lt.Drift(0.5), lt.Rotate(math.pi / 2), lt.Bend("BV", 1.0, 0.1), lt.Rotate(-math.pi / 2)]
                       + tail, energy_mev=3000.0, line=True)
        B = lt.Lattice("b", [lt.Drift(0.5), lt.Bend("BV", 1.0, 0.1, tilt=math.pi / 2)] + tail, energy_mev=3000.0,
                       line=True)
        self.assertFalse(A.planar)
        pa = [x for x in A.survey() if x.element.kind not in ("drift", "srot")]
        pb = [x for x in B.survey() if x.element.kind != "drift"]
        for x, y in zip(pa, pb):                                  # ящики магнитов — та же поза
            np.testing.assert_allclose(x.center, y.center, atol=1e-13)
            for q in ("yaw", "pitch", "roll"):
                self.assertAlmostEqual(getattr(x, q), getattr(y, q), delta=1e-13)
        ra_, rb_ = self._ring(A, 2101, nsl=40), self._ring(B, 2102, nsl=40)
        Z = np.array([[1e-4, 2e-5, -2e-4, 1e-5, 0.0, 1e-4]])
        za, zb = ra_.track_elements(Z), rb_.track_elements(Z)
        np.testing.assert_allclose(za[0, 1:], zb[0, 1:], atol=1e-15)   # после обратного поворота — одинаково
        # строка изгиба: у A — в повёрнутой (π/2) системе, у B — в исходной: x_A = y_B, y_A = −x_B
        np.testing.assert_allclose(za[0, 0, [0, 1, 2, 3]], [zb[0, 0, 2], zb[0, 0, 3], -zb[0, 0, 0], -zb[0, 0, 1]],
                                   atol=1e-15)

    def test_ring_with_rotate_doglegs_and_roundtrip(self):
        import ring_analysis as ra
        from synchrotronsim import lattice as lt
        A = self._dogleg_rot()
        self.assertTrue(A.closure()["closed"])
        B = _ring3d("dogleg")
        ra_, rb_ = self._ring(A, 2103), self._ring(B, 2104)
        np.testing.assert_allclose(ra.one_turn_matrix(ra_)[1], ra.one_turn_matrix(rb_)[1], atol=1e-9)
        ta, tb = ra.twiss(ra_), ra.twiss(rb_)
        inside = np.array([nm.startswith("BV") for nm in ra_.names] + [False])   # строки внутри поворота на π/2
        np.testing.assert_allclose(ta["etay"][~inside], tb["etay"][~inside], atol=1e-9)
        np.testing.assert_allclose(ta["etay"][inside], -tb["etax"][inside], atol=1e-9)   # x_A = y_B, y_A = −x_B
        fr = ra_.frame_rolls()
        self.assertEqual(int(np.count_nonzero(fr)), 4)
        back = lt.from_machine(A.machine(2103))                  # машина → конструктор: повороты восстановлены
        self.assertEqual(sum(1 for e in back.elements if e.kind == "srot"), 4)
        self.assertTrue(back.closure()["closed"])
        np.testing.assert_allclose(ra.one_turn_matrix(self._ring(back, 2105))[1], ra.one_turn_matrix(ra_)[1],
                                   atol=1e-9)

    def test_line_tail_rotation(self):
        from synchrotronsim import lattice as lt
        phi = 0.4
        base = [lt.Drift(0.5), lt.Quad("QF", 0.2, 1.0), lt.Drift(0.3), lt.Bend("B", 1.0, 0.1), lt.Drift(0.5)]
        A = lt.Lattice("a", base + [lt.Rotate(phi)], energy_mev=3000.0, line=True)
        B = lt.Lattice("b", list(base), energy_mev=3000.0, line=True)
        self.assertAlmostEqual(A.passport()["finish_roll"], phi, delta=1e-15)
        ra_, rb_ = self._ring(A, 2106, nsl=40), self._ring(B, 2107, nsl=40)
        Z = np.array([[1e-4, 2e-5, -2e-4, 1e-5, 0.0, 1e-4]])
        za, zb = ra_.track(Z, 1)[0], rb_.track(Z, 1)[0]
        c, s_ = math.cos(phi), math.sin(phi)                     # координаты в повёрнутой на φ системе
        np.testing.assert_allclose(za[[0, 1, 2, 3]], [c * zb[0] + s_ * zb[2], c * zb[1] + s_ * zb[3],
                                                      -s_ * zb[0] + c * zb[2], -s_ * zb[1] + c * zb[3]], atol=1e-15)
        self.assertEqual(lt.from_machine(A.machine(2106)).elements[-1].kind, "srot")

    @unittest.skipUnless(_has_elegant(), "нет elegant")
    def test_rotate_matches_elegant(self):
        import tempfile, shutil, ring_analysis as ra, elegant_diag as ed
        from synchrotronsim import lattice as lt
        txt = ("D1: DRIF, L=0.5\nQF: KQUAD, L=0.2, K1=1.0, N_KICKS=200\nR1: ROTATE, TILT=0.3\n"
               "B1: CSBEND, L=1.0, ANGLE=0.1, E1=0, E2=0, N_KICKS=400, INTEGRATION_ORDER=4\nR2: ROTATE, TILT=-0.3\n"
               "QD: KQUAD, L=0.2, K1=-0.8, N_KICKS=200\nR3: ROTATE, TILT=1.0\nQS: KQUAD, L=0.2, K1=0.6, N_KICKS=200\n"
               "L: LINE=(D1, QF, D1, R1, B1, R2, D1, QD, D1, R3, QS, D1)\n")
        os.makedirs(ed.DIAG, exist_ok=True)
        with open(os.path.join(ed.DIAG, "ss_rot_test.lte"), "w", encoding="utf-8", newline="\n") as f:
            f.write(txt)
        ed.run("ss_rot_test.ele", '&run_setup lattice="ss_rot_test.lte", use_beamline="L", p_central_mev=3000.0, '
               'default_order=1 &end\n&matrix_output SDDS_output="ss_rot_test.mat", SDDS_output_order=1, '
               'individual_matrices=0, &end\n&run_control &end\n&bunched_beam &end\n&track &end\n')
        cols = [f"R{i}{j}" for i in range(1, 7) for j in range(1, 7)]
        c = ed.columns("ss_rot_test.mat", cols)
        Re = np.stack([c[k] for k in cols], 1).reshape(-1, 6, 6)[-1]
        lat = lt.from_lte(os.path.join(ed.DIAG, "ss_rot_test.lte"), energy_mev=3000.0)
        lat.line = True
        self.assertEqual(sum(1 for e in lat.elements if e.kind == "srot"), 3)
        Ro = ra.transfer_matrices(self._ring(lat, 2108, nsl=80))[1][-1]
        idx = [0, 1, 2, 3, 5]
        np.testing.assert_allclose(Ro[np.ix_(idx[:4], idx)], Re[np.ix_(idx[:4], idx)], atol=1e-7)

    @unittest.skipUnless(_have("at") and _have("cpymad"), "нет pyAT / cpymad")
    def test_export_tilts_pyat_madx(self):
        import at, ring_analysis as ra
        from synchrotronsim import exchange as xc
        for lat, lid in ((_ring3d("vertical", rf=None), 2109), (self._dogleg_rot(), 2110)):
            r = self._ring(lat, lid, nsl=40)
            nu = ra.eigen_tunes(ra.one_turn_matrix(r)[1])[:2]
            pl = xc.to_pyat(r, exact=False)
            pl.disable_6d()
            _, rd, _ = at.linopt6(pl)
            self.assertAlmostEqual(rd.tune[0], nu[0], delta=3e-6)
            self.assertAlmostEqual(rd.tune[1], nu[1], delta=3e-6)
            self.assertIn("tilt=", xc.to_madx(r))
            m = xc.madx(r)
            try:
                m.twiss(sequence="SSRING")
                q = (float(m.table.summ.q1[0]) % 1, float(m.table.summ.q2[0]) % 1)
            finally:
                m.exit()
            self.assertAlmostEqual(q[0], nu[0], delta=3e-5)
            self.assertAlmostEqual(q[1], nu[1], delta=3e-5)


def _elegant_track_line(defs, names, Z, E=3000.0, tag="ss_trk"):
    """Частицы Z (n, 6) SynchrotronSim через линию elegant: определения defs, линия names → выход (n, 6) в
    координатах SynchrotronSim (pCentral — самого elegant)."""
    import elegant_diag as ed
    os.makedirs(ed.DIAG, exist_ok=True)
    with open(os.path.join(ed.DIAG, tag + ".lte"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(defs) + "\nL: LINE=(" + ",".join(names) + ")\n")
    pc = E / ed.elegant_me(tag + ".lte", "L", E)
    ed.write_particles(tag + "_in.sdds", ed.to_elegant(Z), e_mev=E, pc=pc)
    ed.run(tag + ".ele", f'&run_setup lattice="{tag}.lte", use_beamline="L", p_central_mev={E!r}, '
           f'output="{tag}.out", default_order=3 &end\n&run_control &end\n'
           f'&sdds_beam input="{tag}_in.sdds" &end\n&track &end\n')
    c = ed.columns(tag + ".out", ["x", "xp", "y", "yp", "t", "p", "particleID"])
    o = np.argsort(c["particleID"])
    pc_ = pc if pc else E / ed.ME_MEV
    el = np.stack([c["x"][o], c["xp"][o], c["y"][o], c["yp"][o], c["t"][o], c["p"][o] / pc_ - 1.0], 1)
    return ed.from_elegant(el)


class TestSolenoidMatrixFringe(unittest.TestCase):
    """Новые элементы, фаза 1: соленоид (точное каноническое тело, связь x–y), матричный элемент (C + R·z + T·z·z),
    жёсткие края квадруполя (Ли-Уайтинг/Форест). Параметры элементов — таблица element_params (Machine.params,
    документ, оба бэкенда), set_param на ходу; аналитика ring_matrix и ring_map; сверка с elegant и pyAT."""

    def _ring(self, lat, lid, nsl=8, backend="ext"):
        import ring_cpp as rc
        r = rc.CppRing(machine=lat.machine(lid), design_mev=float(lat.energy_mev), nsl=nsl, apertures=None,
                       backend=backend)
        self.addCleanup(r.close)
        return r

    @staticmethod
    def _line(els, E=3000.0):
        from synchrotronsim import lattice as lt
        return lt.Lattice("p1", els, energy_mev=E, line=True)

    def test_solenoid_exact_body_symplectic_linear(self):
        import ring_analysis as ra, ring_matrix as rm
        from synchrotronsim import lattice as lt
        lat = self._line([lt.Drift(0.3), lt.Solenoid("SOL", 0.5, 1.2), lt.Drift(0.3)])
        r = self._ring(lat, 2201, nsl=8)
        z0 = np.array([1e-3, 2e-4, -5e-4, 1e-4, 0.0, 0.0])
        _, M = ra.one_turn_matrix(r, orbit=z0)
        J = np.array([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]], float)
        A = M[:4, :4]
        np.testing.assert_allclose(A.T @ J @ A, J, atol=1e-9)             # симплектично (точное тело)
        R = ra.transfer_matrices(r)[1][-1]
        Ran = rm.drift(0.3) @ rm.solenoid(0.5, 1.2) @ rm.drift(0.3)
        np.testing.assert_allclose(R[:4, :4], Ran[:4, :4], atol=1e-9)    # линейная часть ≡ аналитике
        self.assertGreater(abs(R[0, 2]), 1e-3)                            # связь x–y
        r0 = self._ring(self._line([lt.Drift(0.3), lt.Solenoid("SOL", 0.5, 0.0), lt.Drift(0.3)]), 2202)
        r0 = self._ring(self._line([lt.Drift(0.3), lt.Solenoid("SOL", 0.5, 0.0), lt.Drift(0.3), lt.Monitor("M")]),
                        2209)
        r1 = self._ring(self._line([lt.Drift(1.1), lt.Monitor("M")]), 2203)
        Z = np.array([[1e-3, 2e-4, -5e-4, 1e-4, 0.0, 1e-3]])
        np.testing.assert_allclose(r0.track(Z, 1), r1.track(Z, 1), atol=1e-16)   # ks = 0 — дрейф

    def test_solenoid_params_live_reset_clone_backends_documents(self):
        import tempfile, shutil
        from synchrotronsim import lattice as lt
        from synchrotronsim.documents import save_machine, load_machine
        lat = self._line([lt.Drift(0.3), lt.Solenoid("SOL", 0.5, 1.2), lt.Drift(0.3), lt.Quad("Q", 0.2, 1.0, fringe=True),
                          lt.Drift(0.3)])
        t = lat.tables(2204)
        self.assertEqual([r[2] for r in t["element_params"]["rows"]], ["Bs", "fringe"])
        m = lat.machine(2204)
        self.assertIsNotNone(m.params)
        r = self._ring(lat, 2204)
        Z = np.array([[1e-3, 2e-4, -5e-4, 1e-4, 0.0, 1e-3]])
        z1 = r.track(Z, 1)
        tmp = tempfile.mkdtemp(prefix="ss_p1_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat.write_tables(tmp, lattice_id=2204)
        import ring_cpp as rc
        rp = rc.CppRing(lattice=2204, ws=tmp + os.sep, design_mev=3000.0, nsl=8, apertures=None, backend="pipe",
                        start_before_first_m=0.3, finish_m=0.3)
        self.addCleanup(rp.close)
        np.testing.assert_array_equal(rp.track(Z, 1), z1)                 # CSV-путь ≡ массивы
        save_machine(m, os.path.join(tmp, "m.ssmachine"))
        m2 = load_machine(os.path.join(tmp, "m.ssmachine"))
        self.assertEqual(m2.fingerprint, m.fingerprint)
        r2 = self._ring(lat, 2205)
        r2.set_param(0, "Bs", 2.0 * r2.element_params(0)["Bs"])          # поле ×2 на ходу
        ref = self._ring(self._line([lt.Drift(0.3), lt.Solenoid("SOL", 0.5, 2.4), lt.Drift(0.3),
                                     lt.Quad("Q", 0.2, 1.0, fringe=True), lt.Drift(0.3)]), 2206)
        np.testing.assert_allclose(r2.track(Z, 1), ref.track(Z, 1), atol=1e-15)
        r2.apply_perturb()                                                # RESET — параметр остаётся
        np.testing.assert_allclose(r2.track(Z, 1), ref.track(Z, 1), atol=1e-15)
        np.testing.assert_allclose(r2.clone().track(Z, 1), ref.track(Z, 1), atol=1e-15)
        with self.assertRaises(Exception):
            r2.set_param(3, "Bs", 1.0)                                     # Bs — только у соленоида
        back = lt.from_machine(m)
        sol = next(e for e in back.elements if e.kind == "solenoid")
        self.assertAlmostEqual(sol.sol_ks, 1.2, delta=1e-12)
        self.assertEqual(next(e for e in back.elements if e.kind == "quad").fringe, 3)

    def test_matrix_element_and_ematrix_import(self):
        import tempfile, shutil, ring_analysis as ra, ring_matrix as rm, ring_map as rmap
        from synchrotronsim import lattice as lt
        R = np.eye(6); R[1, 0] = -0.5; R[3, 2] = 0.3; R[4, 5] = 0.01; R[0, 5] = 0.02
        C = np.zeros(6); C[1] = 1e-5
        T = np.zeros((6, 6, 6)); T[1, 0, 0] = 2.0
        lat = self._line([lt.Drift(0.2), lt.Matrix("M", 0.4, R=R, C=C, T=T), lt.Drift(0.2)])
        r = self._ring(lat, 2207)
        z = np.array([1e-3, 0.0, 2e-3, 0.0, 0.0, 1e-3])
        out = r.track(z[None], 1)[0]
        zin = z.copy()
        zin[0] += 0.2 * 0; mid = r._be.track_elements(r._states(z[None]), 0)[0, 0]   # выход матрицы
        zd = z.copy()                                                     # вход матрицы: дрейф 0,2 при px = py = 0
        exp = C + R @ np.r_[zd[:4], 0.0, zd[5]] + np.einsum("ijk,j,k->i", T, np.r_[zd[:4], 0, zd[5]], np.r_[zd[:4], 0, zd[5]])
        np.testing.assert_allclose(mid[[0, 1, 2, 3, 5]], exp[[0, 1, 2, 3, 5]], atol=1e-17)
        np.testing.assert_allclose(mid[4], zd[4] + 0.2 * (1 + 1e-3) / (1 + 1e-3) + 0.4 + exp[4], atol=1e-15)
        r_nc = self._ring(self._line([lt.Drift(0.2), lt.Matrix("M", 0.4, R=R, T=T), lt.Drift(0.2)]), 2217)
        Ra = ra.transfer_matrices(r_nc)[1][-1]                          # без постоянного удара C — орбита 0
        Rb = rm.drift(0.2) @ R @ rm.drift(0.2)
        np.testing.assert_allclose(Ra[:4, [0, 1, 2, 3, 5]], Rb[:4, [0, 1, 2, 3, 5]], atol=1e-9)
        tmp = tempfile.mkdtemp(prefix="ss_p1_"); self.addCleanup(shutil.rmtree, tmp, True)
        f = os.path.join(tmp, "m.lte")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("D: DRIF, L=0.2\nM: EMATRIX, L=0.4, R11=1, R22=1, R33=1, R44=1, R55=1, R66=1, R21=-0.5, "
                     "R43=0.3, R16=0.02, C2=1e-5\nL: LINE=(D, M, D)\n")
        lm = lt.from_lte(f, energy_mev=3000.0); lm.line = True
        e = next(x for x in lm.elements if x.kind == "matrix")
        self.assertEqual(e.params, {"C2": 1e-5, "R16": 0.02, "R21": -0.5, "R43": 0.3,   # наклоны → импульсы:
                                    "T216": -0.5, "T436": 0.3})                          # px = x′(1+δ)
        with self.assertRaises(Exception):                               # продольный столбец запрещён
            self._ring(self._line([lt.Matrix("X", 0.0, R=np.eye(6) + np.eye(6, k=4) * 0.1)]), 2208)

    def test_quad_fringe_formula_linear_and_pyat(self):
        import ring_analysis as ra
        from synchrotronsim import lattice as lt
        k1, L = 3.0, 0.25
        rf = self._ring(self._line([lt.Drift(0.1), lt.Quad("Q", L, k1, fringe=True), lt.Drift(0.1)]), 2210, nsl=10)
        r0 = self._ring(self._line([lt.Drift(0.1), lt.Quad("Q", L, k1), lt.Drift(0.1)]), 2211, nsl=10)
        np.testing.assert_allclose(ra.transfer_matrices(rf)[1][-1], ra.transfer_matrices(r0)[1][-1], atol=1e-10)

        def fringe(z, sgn):                                          # Форест/Ли-Уайтинг (pyAT QuadFringePassP/N)
            x, px, y, py, t, d = z
            u = sgn * k1 / (12 * (1 + d))
            x2, y2, xy = x * x, y * y, x * y
            gx, gy = u * (x2 + 3 * y2) * x, u * (y2 + 3 * x2) * y
            dpx = 3 * u * (2 * xy * py - (x2 + y2) * px); dpy = 3 * u * (2 * xy * px - (x2 + y2) * py)
            return np.array([x + gx, px + dpx, y - gy, py - dpy, t - (gy * py - gx * px) / (1 + d), d])
        z = np.array([4e-3, 1e-4, -3e-3, 2e-4, 0.0, 1e-3])
        rq = self._ring(self._line([lt.Quad("Q", L, k1)]), 2212, nsl=10)
        rqf = self._ring(self._line([lt.Quad("Q", L, k1, fringe=True)]), 2213, nsl=10)
        exp = fringe(rq.track(fringe(z, 1.0)[None], 1)[0], -1.0)
        got = rqf.track(z[None], 1)[0]
        np.testing.assert_allclose(got[[0, 1, 2, 3, 5]], exp[[0, 1, 2, 3, 5]], atol=1e-17)
        self.assertGreater(abs(got[1] - rq.track(z[None], 1)[0][1]), 1e-8)   # край заметен на 4 мм

    @unittest.skipUnless(_has_elegant(), "нет elegant")
    def test_solenoid_fringe_matrix_vs_elegant(self):
        from synchrotronsim import lattice as lt
        Z = np.array([[1e-3, 1e-4, -8e-4, 2e-4, 0.0, 0.0], [-7e-4, -1e-4, 5e-4, 0.0, 0.0, 1e-3],
                      [1e-4, 0.0, 1e-4, 0.0, 0.0, -1e-3]])                      # SOLE elegant — 2-й порядок
        defs = ["D: DRIF, L=0.3", "S: SOLE, L=0.5, KS=1.2",
                "Q: KQUAD, L=0.25, K1=3.0, N_KICKS=400",
                "M: EMATRIX, L=0.1, R11=1, R22=1, R33=1, R44=1, R55=1, R66=1, R21=-0.5, R43=0.3, R16=0.02"]
        import elegant_diag as ed
        el = _elegant_track_line(defs + ["MK: MONI"], ["D", "S", "D", "Q", "D", "M", "D", "MK"], Z)
        lat = lt.from_lte(os.path.join(ed.DIAG, "ss_trk.lte"), energy_mev=3000.0)   # тот же .lte
        lat.line = True
        import ring_cpp as rc
        r = rc.CppRing(machine=lat.machine(2214), design_mev=3000.0, nsl=400, apertures=None, backend="ext",
                       nsl_dev=lat.nsl_dev())
        self.addCleanup(r.close)
        ss = r.track(Z, 1)
        np.testing.assert_allclose(ss[:, :4], el[:, :4], atol=3e-9, rtol=0)   # SOLE elegant — до 2-го порядка

    @unittest.skipUnless(_have("at"), "нет pyAT")
    def test_export_pyat_solenoid_fringe(self):
        import at
        from synchrotronsim import lattice as lt, exchange as xc
        lat = self._line([lt.Drift(0.3), lt.Solenoid("S", 0.5, 1.2), lt.Drift(0.3), lt.Quad("Q", 0.25, 3.0, fringe=True),
                          lt.Drift(0.3)])
        r = self._ring(lat, 2215, nsl=10)
        import ring_analysis as ra
        R = ra.transfer_matrices(r)[1][-1]
        pl = xc.to_pyat(r, exact=False)
        m44, _ = at.find_m44(pl, orbit=np.zeros(6))
        np.testing.assert_allclose(m44, R[:4, :4], atol=1e-9)
        q = next(e for e in pl if e.FamName.startswith("Q"))
        self.assertEqual((q.FringeQuadEntrance, q.FringeQuadExit), (1, 1))
        z = np.array([4e-3, 0.0, -3e-3, 0.0, 0.0, 0.0])               # нелинейный край: эффект ≡ ядру
        r0 = self._ring(self._line([lt.Drift(0.3), lt.Solenoid("S", 0.5, 1.2), lt.Drift(0.3),
                                    lt.Quad("Q", 0.25, 3.0), lt.Drift(0.3)]), 2218, nsl=10)
        p0 = xc.to_pyat(r0, exact=False)
        pat = lambda lat_: at.lattice_pass(lat_, np.array([z[0], z[1], z[2], z[3], 0.0, 0.0])[:, None].copy(),
                                           nturns=1)[:4, 0, 0, 0]
        d_ss = r.track(z[None], 1)[0][:4] - r0.track(z[None], 1)[0][:4]
        d_at = pat(pl) - pat(p0)
        np.testing.assert_allclose(d_at, d_ss, atol=3e-9)

    def test_param_knobs_and_response(self):
        import ring_analysis as ra
        from synchrotronsim import lattice as lt, response as rs

        def ring_ks(ks, lid):
            ang = 2 * math.pi / 16
            lat = lt.Lattice("kn", energy_mev=3000.0)
            for i in range(8):
                head = [lt.Solenoid("SOL", 0.4, ks), lt.Drift(0.1)] if i == 3 else [lt.Drift(0.5)]
                lat.extend(head + [lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
                                   lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.5)])
            return self._ring(lat, lid)
        r = ring_ks(0.3, 2219)
        k = r.knob("element.SOL.ksol")
        self.assertAlmostEqual(float(k.get()[0]), 0.3, delta=1e-12)
        Z = np.array([[1e-3, 2e-4, -5e-4, 1e-4, 0.0, 1e-3]])
        k.set(0.35)                                                   # транзитно (PARAM:Bs)
        np.testing.assert_allclose(r.track(Z, 3), ring_ks(0.35, 2220).track(Z, 3), atol=1e-15)
        r.apply_perturb()                                             # RESET снимает ручку
        self.assertAlmostEqual(float(r.knob("element.SOL.ksol").get()[0]), 0.3, delta=1e-12)
        np.testing.assert_allclose(r.track(Z, 3), ring_ks(0.3, 2221).track(Z, 3), atol=1e-15)
        res = rs.response(r, ["element.SOL.ksol"], ["optics.nux"])
        h = 1e-3
        nu = []
        for v in (0.3 + h, 0.3 - h):
            r.knob("element.SOL.ksol").set(v)
            nu.append(float(ra.twiss(r)["nux"]))
            r.apply_perturb()
        self.assertAlmostEqual(float(res.matrix[0, 0]), (nu[0] - nu[1]) / (2 * h), delta=1e-6)
        self.assertGreater(abs(float(res.matrix[0, 0])), 1e-4)

    def test_ring_map_new_bodies_match_tracking(self):
        import ring_map as rmap, ring_analysis as ra
        from synchrotronsim import lattice as lt
        ang = 2 * math.pi / 16
        lat = lt.Lattice("p1r", energy_mev=3000.0)
        Rm = np.eye(6); Rm[0, 1] = 0.1; Rm[1, 0] = -0.3; Rm[2, 3] = 0.1; Rm[3, 2] = 0.2; Rm[0, 5] = 0.01
        Tm = np.zeros((6, 6, 6)); Tm[1, 0, 0] = 5.0; Tm[3, 0, 2] = -3.0
        heads = {3: [lt.Solenoid("SOL", 0.4, 0.3), lt.Drift(0.1)], 5: [lt.Drift(0.4), lt.Matrix("MX", 0.1, R=Rm, T=Tm)],
                 6: [lt.Drift(0.5), lt.Multipole("M4", 0.0, knl={3: 30.0})]}     # вместо дрейфа той же длины
        for i in range(8):
            lat.extend(heads.get(i, [lt.Drift(0.5)])
                       + [lt.Quad("QF", 0.2, 2.5, fringe=True), lt.Drift(0.3), lt.Bend("B", 1.0, ang),
                          lt.Drift(0.3), lt.Quad("QD", 0.2, -2.5, fringe=True), lt.Drift(0.3), lt.Bend("B", 1.0, ang),
                          lt.Drift(0.5)])
        self.assertTrue(lat.closure()["closed"])
        r = self._ring(lat, 2216, nsl=8)
        m = rmap.RingMap(r, order=4, slices="ring")
        M = m.one_turn()
        mons = m.da.monos
        ev = lambda a, z: sum(c * np.prod([zi ** e for zi, e in zip(z, ex)]) for c, ex in zip(a, mons))
        z = np.array([4e-4, -1e-5, 3e-4, 2e-5, 0.0, 2e-4])
        got = np.array([ev(M[i], z) for i in range(4)])
        trk = r.track(z[None], 1)[0][:4]
        np.testing.assert_allclose(got, trk, atol=1e-11)
        z0 = z.copy(); z0[5] = 0.0                                     # строка пути: δ = 0 (β-часы ядра — константа)
        dt_map = ev(M[4], z0) - ev(M[4], np.zeros(6))
        dt_trk = r.track(z0[None], 1)[0][4] - r.track(np.zeros((1, 6)), 1)[0][4]
        self.assertAlmostEqual(dt_map, dt_trk, delta=1e-11)


class TestCrabCavity(unittest.TestCase):
    """Краб-резонатор (ВЧ-дефлектор) — вид резонатора с плоскостью отклонения (rf_cavities.crab_deg): θ = φ + 2πh·τ/C,
    Δp⊥ = V/(p0c)·sin θ, ΔE = −V·k·x·cos θ (Панофский–Венцель); симплектичен; ≡ pyAT CrabCavityPass; ручки
    rf.<id>.*; импорт RFDF; экспорт в pyAT на своё место."""

    H = 20

    def _line(self, crab_kw=None, lid=2501):
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        kw = dict(volt_mv=3.0, harmonic=self.H, phase_deg=0.0, plane="x")
        kw.update(crab_kw or {})
        els = [lt.Drift(0.1), lt.Monitor("M0"), lt.Drift(0.5), lt.CrabCavity("CR", **kw), lt.Drift(0.5),
               lt.Monitor("M1"), lt.Drift(0.1)]
        lat = lt.Lattice("crab", els, energy_mev=3000.0, line=True, rf=(0.0, self.H))
        r = rc.CppRing(machine=lat.machine(lid), design_mev=3000.0, nsl=8, apertures=None, backend="ext",
                       rf=dict(volt_mv=0.0, harmonic=self.H, phase_deg=0.0))
        self.addCleanup(r.close)
        return r, lat

    def test_kick_formula_plane_and_knobs(self):
        r, lat = self._line()
        C = float(r.rf_circumference())
        z = np.array([[1e-3, 0.0, 5e-4, 0.0, 0.02, 1e-3]])
        out = r.track(z, 1)[0]
        k = 2 * math.pi * self.H / C
        th = k * 0.02                                              # τ ≈ t (β ≈ 1; px = py = 0 — путь не меняется)
        self.assertAlmostEqual(out[1], 3.0 / 3000.0 * math.sin(th), delta=2e-9)   # τ ещё несёт (1/β−1)·путь
        self.assertAlmostEqual(out[3], 0.0, delta=1e-18)
        self.assertAlmostEqual(out[5] - 1e-3, -3.0 / 3000.0 * k * 1e-3 * math.cos(th), delta=2e-9)   # Панофский–Венцель
        c = {x["id"]: x for x in r.cavities()}
        cid = next(iter(c))
        self.assertEqual(c[cid]["crab_deg"], 0.0)
        r.knob(f"rf.{cid}.volt").set(6.0)                          # ручка напряжения краба
        self.assertAlmostEqual(r.track(z, 1)[0][1], 6.0 / 3000.0 * math.sin(th), delta=4e-9)
        ry, _ = self._line(dict(plane="y"), lid=2502)
        oy = ry.track(z, 1)[0]
        self.assertAlmostEqual(oy[3], out[1], delta=1e-15)          # плоскость y — тот же удар по py
        self.assertAlmostEqual(oy[1], 0.0, delta=1e-18)

    def test_symplectic(self):
        import ring_analysis as ra
        from synchrotronsim import lattice as lt
        import ring_cpp as rc
        r, _ = self._line(dict(phase_deg=30.0))
        z0 = np.array([1e-3, 2e-5, -5e-4, 1e-5, 0.01, 1e-4])
        _, M = ra.one_turn_matrix(r, orbit=z0)
        J = np.zeros((6, 6))
        for i in (0, 2, 4):
            J[i, i + 1], J[i + 1, i] = 1.0, -1.0
        err = [np.abs(M.T @ (s * J) @ M - s * J).max() for s in (1.0,)]
        Jt = J.copy(); Jt[4, 5], Jt[5, 4] = -1.0, 1.0                 # пара (−t, δ) — как у ускоряющего
        e1, e2 = np.abs(M.T @ J @ M - J).max(), np.abs(M.T @ Jt @ M - Jt).max()
        self.assertLess(min(e1, e2), 1e-9)

    @unittest.skipUnless(_have("at"), "нет pyAT")
    def test_matches_pyat(self):
        import at
        from synchrotronsim import exchange as xc
        r, _ = self._line(dict(phase_deg=20.0, plane=30.0))
        pl = xc.to_pyat(r, exact=True)
        self.assertIn("CrabCavityPass", [e.PassMethod for e in pl])
        Z = np.array([[1e-3, 1e-5, 5e-4, -1e-5, 0.03, 1e-3], [-2e-3, 0.0, 1e-3, 2e-5, -0.05, -5e-4]])
        ss = r.track(Z, 1)
        zin = np.stack([Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3], Z[:, 5], Z[:, 4]])
        o = at.lattice_pass(pl, zin.copy(), nturns=1)[:, :, 0, 0]
        np.testing.assert_allclose(o[[0, 1, 2, 3]].T, ss[:, [0, 1, 2, 3]], atol=2e-9)
        # τ: у pyAT ct — только разность путей, у нас ещё запаздывание L·(1/β − 1) по скорости частицы
        g = 3000.0 * (1 + Z[:, 5]) / 0.51099895069
        L = float(r.circumference)
        np.testing.assert_allclose(ss[:, 4] - o[5], L * (1 / np.sqrt(1 - 1 / g ** 2) - 1), atol=2e-9)
        # энергия: у pyAT Δδ = −V·k·x·cos θ/(E0·(1+δ)) (сверено пробой), у нас точно ΔE = −V·k·x·cos θ (Панофский–Венцель)
        np.testing.assert_allclose(ss[:, 5] - Z[:, 5], (o[4] - Z[:, 5]) * (1 + Z[:, 5]), atol=5e-10)   # θ по ct pyAT (без β)

    def test_lte_rfdf_import(self):
        import tempfile, shutil
        from synchrotronsim import lattice as lt
        tmp = tempfile.mkdtemp(prefix="ss_crab_"); self.addCleanup(shutil.rmtree, tmp, True)
        f = os.path.join(tmp, "c.lte")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("D: DRIF, L=0.5\nCR: RFDF, L=0, VOLTAGE=3e6, FREQUENCY=5.0e9, PHASE=10, TILT=1.5707963267948966\n"
                     "M: MONI\nL: LINE=(M, D, CR, D, M)\n")
        lat = lt.from_lte(f, energy_mev=3000.0)
        e = next(x for x in lat.elements if x.kind == "cavity")
        self.assertAlmostEqual(e.crab_deg, 90.0, delta=1e-9)
        self.assertAlmostEqual(e.volt_mv, 3.0, delta=1e-12)
        self.assertAlmostEqual(e.phase_deg, 100.0, delta=1e-12)              # elegant: удар ∝ cos ⇒ +90°
        self.assertAlmostEqual(e.harmonic, 5.0e9 * lat.length / 299792458.0, delta=1e-12)   # точная частота
        self.assertEqual(lat.tables(2503)["rf_cavities"]["header"][-1], "crab_deg")

    def test_backends_documents_round_trip(self):
        """Краб одинаков в обоих бэкендах (pipe читает таблицы рабочей папки — столбец crab_deg), переживает документ
        .ssmachine и from_machine (машина → конструктор)."""
        import tempfile, shutil
        import ring_cpp as rc
        from synchrotronsim import lattice as lt, documents
        r, lat = self._line(dict(phase_deg=25.0, plane=30.0), lid=2505)
        Z = np.array([[1e-3, 1e-5, 5e-4, -1e-5, 0.03, 1e-3], [-2e-3, 0.0, 1e-3, 2e-5, -0.05, -5e-4]])
        ref = r.track(Z, 1)
        tmp = tempfile.mkdtemp(prefix="ss_crabws_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat.write_tables(tmp, 2505)
        mm = lat.machine(2505).meta
        rp = rc.CppRing(lattice=2505, ws=tmp + os.sep, design_mev=3000.0, nsl=8, apertures=None, backend="pipe",
                        start_before_first_m=mm.start_m, finish_m=mm.finish_m,
                        rf=dict(volt_mv=0.0, harmonic=self.H, phase_deg=0.0))
        self.addCleanup(rp.close)
        np.testing.assert_array_equal(rp.track(Z, 1), ref)
        f = lat.save(os.path.join(tmp, "crab.ssmachine"), 2505)
        M = documents.load_machine(f)
        self.assertEqual([c.crab_deg for c in M.cavities], [30.0])
        rd = rc.CppRing(machine=M, design_mev=3000.0, nsl=8, apertures=None, backend="ext",
                        rf=dict(volt_mv=0.0, harmonic=self.H, phase_deg=0.0))
        self.addCleanup(rd.close)
        np.testing.assert_array_equal(rd.track(Z, 1), ref)
        lat2 = lt.from_machine(lat.machine(2505))
        self.assertEqual([e.crab_deg for e in lat2.elements if e.kind == "cavity"], [30.0])
        r2 = rc.CppRing(machine=lat2.machine(2506), design_mev=3000.0, nsl=8, apertures=None, backend="ext",
                        rf=dict(volt_mv=0.0, harmonic=self.H, phase_deg=0.0))
        self.addCleanup(r2.close)
        np.testing.assert_array_equal(r2.track(Z, 1), ref)

    @unittest.skipUnless(_has_elegant(), "нет elegant")
    def test_matches_elegant_rfdf(self):
        """Импорт RFDF ≡ трекингу elegant: поперечные ≤ 1e-9; энергия — Панофский–Венцель плюс у elegant второй
        порядок |Δp⊥|²/2 (его модель отклоняющего поля держит p_z), этот член вычитается."""
        import tempfile, shutil
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        defs = ["D: DRIF, L=0.4", "DS: DRIF, L=0.1", "M0: MONI",
                "CR: RFDF, L=0, VOLTAGE=3e6, FREQUENCY=5.0e9, PHASE=20, TILT=0.4", "M: MONI"]
        names = ["DS", "M0", "D", "CR", "D", "M", "DS"]
        tmp = tempfile.mkdtemp(prefix="ss_crab_"); self.addCleanup(shutil.rmtree, tmp, True)
        f = os.path.join(tmp, "c.lte")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("\n".join(defs) + "\nL: LINE=(" + ",".join(names) + ")\n")
        lat = lt.from_lte(f, energy_mev=3000.0)
        lat.line = True
        r = rc.CppRing(machine=lat.machine(2504), design_mev=3000.0, nsl=8, apertures=None, backend="ext",
                       rf=dict(volt_mv=0.0, harmonic=1, phase_deg=0.0))
        self.addCleanup(r.close)
        # px = py = 0 на входе: τ у краба = начальному, а опора elegant по времени — центроид (среднее τ = 0)
        Z = np.array([[1e-3, 0, 5e-4, 0, 0.0, 1e-3], [-2e-3, 0, 1e-3, 0, 0.0075, -5e-4],
                      [5e-4, 0, -1e-3, 0, -0.0075, 0.0], [0.0, 0, 0.0, 0, 0.003, 2e-3], [1e-3, 0, 0.0, 0, -0.003, 0.0]])
        ss = r.track(Z, 1)
        Ze = Z.copy(); Ze[:, 4] /= 299792458.0                           # elegant: t в секундах
        el = _elegant_track_line(defs, names, Ze, E=3000.0, tag="ss_rfdf")
        np.testing.assert_allclose(el[:, :4], ss[:, :4], atol=1e-9)
        dp2 = (el[:, 1] ** 2 + el[:, 3] ** 2 - Z[:, 1] ** 2 - Z[:, 3] ** 2) / 2
        np.testing.assert_allclose(el[:, 5] - dp2, ss[:, 5], atol=1e-9)


def _bassetti_erskine(X, Y, sx, sy):
    """(X·I_x, Y·I_y) по формуле Бассетти–Эрскина с функцией Фаддеевой (scipy wofz), σx ≠ σy."""
    from scipy.special import wofz
    if sx < sy:
        b, a = _bassetti_erskine(Y, X, sy, sx)
        return a, b
    sgx, sgy = (1.0 if X >= 0 else -1.0), (1.0 if Y >= 0 else -1.0)
    X, Y = abs(X), abs(Y)
    S = math.sqrt(2 * (sx * sx - sy * sy))
    v = wofz(complex(X, Y) / S) - math.exp(-X * X / (2 * sx * sx) - Y * Y / (2 * sy * sy)) * wofz(
        complex(X * sy / sx, Y * sx / sy) / S)
    return sgx * math.sqrt(math.pi) / S * v.imag, sgy * math.sqrt(math.pi) / S * v.real


class TestLenses(unittest.TestCase):
    """Фаза 3: линзы-пучки (вид lens) — гаусс (встречный пучок, электронная линза, замороженный пространственный
    заряд), круглые профили (диск, полое кольцо), НЛ-линза Данилова–Нагайцева. Удар ≡ Бассетти–Эрскину (функция
    Фаддеевой), MAD-X beambeam/nllens, elegant BEAMBEAM; сдвиг частот ≡ точной формуле тонкой линзы; ring_matrix и
    ring_map ≡ трекингу; ручки, параметры, документы, импорт, пространственный заряд."""

    def _line(self, els, lid, E=3000.0):
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        lat = lt.Lattice("lens", [lt.Drift(0.1), lt.Monitor("M0")] + els + [lt.Monitor("M1"), lt.Drift(0.1)],
                         energy_mev=E, line=True)
        r = rc.CppRing(machine=lat.machine(lid), design_mev=E, nsl=8, apertures=None, backend="ext")
        self.addCleanup(r.close)
        return r, lat

    def _ring(self, extra, lid, E=3000.0, nsl=8):
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        ang = 2 * math.pi / 16
        lat = lt.Lattice("lensring", energy_mev=E)
        for i in range(8):
            lat.extend(extra.get(i, [lt.Drift(0.5)])
                       + [lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
                          lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.5)])
        r = rc.CppRing(machine=lat.machine(lid), design_mev=E, nsl=nsl, apertures=None, backend="ext")
        self.addCleanup(r.close)
        return r, lat

    def test_gauss_and_round_profiles_kick(self):
        from synchrotronsim import lattice as lt
        K, sx, sy, x0, y0 = 2e-9, 1e-4, 3e-5, 1e-5, -2e-5               # встречный пучок ~1e10 частиц при 3 ГэВ
        r, _ = self._line([lt.GaussLens("GL", K, sx, sy, x0=x0, y0=y0)], 2601)
        Z = np.array([[1e-4, 0, 2e-5, 0, 0, 0], [5e-4, 0, -1e-4, 0, 0, 1e-3], [3e-3, 0, 1e-3, 0, 0, 0],
                      [x0 + 1e-6, 0, y0 + 1e-6, 0, 0, 0], [-2e-4, 0, 0.0, 0, 0, -1e-3]])
        out = r.track(Z, 1)
        for z, o in zip(Z, out):
            fx, fy = _bassetti_erskine(z[0] - x0, z[2] - y0, sx, sy)
            self.assertAlmostEqual(o[1], -K * fx, delta=1e-11 * abs(K * fx) + 1e-18)    # БЭ у центра — 1e-13
            self.assertAlmostEqual(o[3], -K * fy, delta=1e-11 * abs(K * fy) + 1e-18)
            self.assertEqual(o[5], z[5])                                   # энергия не меняется
        # круглый гаусс — замкнутая формула; модуляция по τ
        r, _ = self._line([lt.GaussLens("GR", -K, 2e-4, sigma_z=5e-3, z0=1e-3)], 2602)
        Z = np.array([[3e-4, 0, -1e-4, 0, 4e-3, 0], [1e-5, 0, 2e-5, 0, -2e-3, 0]])
        for z, o in zip(Z, r.track(Z, 1)):
            r2 = z[0] ** 2 + z[2] ** 2
            g = math.exp(-0.5 * ((z[4] - 1e-3) / 5e-3) ** 2)
            f = -math.expm1(-r2 / (2 * 4e-8)) / r2
            self.assertAlmostEqual(o[1], K * g * z[0] * f, delta=1e-9 * abs(K * g * z[0] * f))
            self.assertAlmostEqual(o[3], K * g * z[2] * f, delta=1e-9 * abs(K * g * z[2] * f))
        # диск и полое кольцо
        for prof, kw in ((1, dict(r2=3e-4)), (2, dict(r1=1e-4, r2=3e-4))):
            r, _ = self._line([lt.RoundLens("RL", K, **kw)], 2603 + prof)
            Z = np.array([[5e-5, 0, 0.0, 0, 0, 0], [2e-4, 0, 1e-4, 0, 0, 0], [6e-4, 0, -2e-4, 0, 0, 0]])
            for z, o in zip(Z, r.track(Z, 1)):
                u = z[0] ** 2 + z[2] ** 2
                a1, a2 = kw.get("r1", 0.0) ** 2, kw["r2"] ** 2
                fr = min(u / a2, 1.0) if prof == 1 else (0.0 if u < a1 else min((u - a1) / (a2 - a1), 1.0))
                self.assertAlmostEqual(o[1], -K * z[0] * fr / u, delta=1e-15)
                self.assertAlmostEqual(o[3], -K * z[2] * fr / u, delta=1e-15)

    @unittest.skipUnless(_have("cpymad"), "нет cpymad")
    def test_beam_beam_and_nllens_match_madx(self):
        from synchrotronsim import lattice as lt, exchange as xc
        bb = lt.BeamBeam("BB", 1e11, 1e-4, 3e-5, energy_mev=3000.0, x0=1e-5, y0=-1e-5)
        nl = lt.NonlinearLens("NL", 2e-3, 1e-2)
        for el, lid, tol in ((bb, 2611, 5e-8), (nl, 2612, 1e-12)):
            r, _ = self._line([lt.Drift(0.3), el, lt.Drift(0.3)], lid)
            Z = np.array([[1e-4, 0, 2e-5, 0, 0, 0], [-5e-4, 1e-5, 3e-4, -2e-5, 0, 0], [3e-3, 0, -1e-3, 0, 0, 0]])
            ss = r.track(Z, 1)
            m = xc.madx(r)
            self.addCleanup(m.quit)
            for z, o in zip(Z, ss):
                x_, px_, y_, py_ = (float(v) for v in z[:4])
                m.input(f"track, onepass, onetable; start, x={x_!r}, px={px_!r}, y={y_!r}, py={py_!r}, "
                        f"t=0, pt=0; run, turns=1; endtrack;")
                t = m.table.trackone
                got = np.array([float(t.px[-1]), float(t.py[-1])])
                np.testing.assert_allclose(got - z[[1, 3]], o[[1, 3]] - z[[1, 3]], rtol=tol, atol=1e-18)

    @unittest.skipUnless(_has_elegant(), "нет elegant")
    def test_beam_beam_lte_import_matches_elegant(self):
        import tempfile, shutil
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        q = 1.602176634e-19 * 1e11
        defs = ["D: DRIF, L=0.3", "DS: DRIF, L=0.1", "M0: MONI", "M: MONI",
                f"BB: BEAMBEAM, CHARGE={q!r}, XSIZE=1e-4, YSIZE=3e-5, XCENTER=1e-5, YCENTER=-2e-5"]
        names = ["DS", "M0", "D", "BB", "D", "M", "DS"]
        tmp = tempfile.mkdtemp(prefix="ss_bb_"); self.addCleanup(shutil.rmtree, tmp, True)
        f = os.path.join(tmp, "bb.lte")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("\n".join(defs) + "\nL: LINE=(" + ",".join(names) + ")\n")
        lat = lt.from_lte(f, energy_mev=3000.0); lat.line = True
        e = next(x for x in lat.elements if x.kind == "lens")
        self.assertAlmostEqual(e.params["lens_sx"], 1e-4); self.assertAlmostEqual(e.params["lens_y0"], -2e-5)
        self.assertGreater(e.params["lens_K"], 0.0)                        # позитроны притягивают электроны
        r = rc.CppRing(machine=lat.machine(2613), design_mev=3000.0, nsl=8, apertures=None, backend="ext")
        self.addCleanup(r.close)
        Z = np.array([[1e-4, 0, 2e-5, 0, 0, 0], [5e-4, 0, -1e-4, 0, 0, 1e-3], [2e-5, 0, 1e-5, 0, 0, 0]])
        ss = r.track(Z, 1)
        el = _elegant_track_line(defs, names, Z, E=3000.0, tag="ss_bb")
        # elegant: 2N·r_e/γ (без β-множителя) и свои константы — 2,4e-8; к энергии прибавляет |Δp⊥|²/2
        np.testing.assert_allclose(el[:, [1, 3]], ss[:, [1, 3]], rtol=5e-8, atol=1e-18)
        # x, y за линзой: у elegant p_z после удара прежний (энергия +|Δp⊥|²/2) ⇒ наклон px/(1+δ), у нас px/p_z
        xe = Z[:, [0, 2]] + 0.4 * ss[:, [1, 3]] / (1 + Z[:, [5]])
        np.testing.assert_allclose(el[:, [0, 2]], xe, rtol=0, atol=1e-11)          # 0,4 м × удар × 2,4e-8
        dp2 = (el[:, 1] ** 2 + el[:, 3] ** 2) / 2
        np.testing.assert_allclose(el[:, 5] - dp2, ss[:, 5], atol=2e-12)

    def test_tune_shift_and_symplectic(self):
        import ring_analysis as ra, ring_matrix as rm
        from synchrotronsim import lattice as lt, lenses
        r0, _ = self._ring({}, 2621)
        K, sx, sy = 5e-10, 2e-4, 5e-5                                    # ξ ~ 0,01 (как у коллайдеров)
        r1, _ = self._ring({0: [lt.GaussLens("BB", K, sx, sy), lt.Drift(0.5)]}, 2622)
        # точная формула тонкой линзы — на аналитических матрицах (опорная орбита — ноль; у трекинга тестовое
        # кольцо имеет свою орбиту ~2 мкм, и линза линеаризуется в ней: поправка ~3x²/4σ²)
        A0 = rm.line_matrices(r0._python_ring())["one_turn_R"]
        A1 = rm.line_matrices(r1._python_ring())["one_turn_R"]
        for i, kk in enumerate((K / (sx * (sx + sy)), K / (sy * (sx + sy)))):
            B0 = A0[2 * i:2 * i + 2, 2 * i:2 * i + 2]                  # матрица оборота у линзы (плоскость r0)
            c1 = np.trace(B0) / 2 - kk / 2 * B0[0, 1]
            self.assertAlmostEqual(np.trace(A1[2 * i:2 * i + 2, 2 * i:2 * i + 2]) / 2, c1, delta=1e-9)
        tw0 = ra.twiss(r0)
        _, M0 = ra.one_turn_matrix(r0)
        _, M1 = ra.one_turn_matrix(r1)
        nu0 = ra.tunes_from_matrix(M0); nu1 = ra.tunes_from_matrix(M1)
        xi = lenses.tune_shift(K, float(tw0["betax"][-1]), float(tw0["betay"][-1]), sx, sy)
        self.assertGreater(xi[1], 1e-3)
        self.assertAlmostEqual(nu1[0] - nu0[0], xi[0], delta=0.1 * abs(xi[0]))   # ξ — первый порядок
        # симплектичность (смещённая линза + НЛ-линза): удар из потенциала
        r2, _ = self._ring({0: [lt.GaussLens("BB", K, sx, sy, x0=3e-5), lt.Drift(0.1),   # линзы в одной точке
                                lt.NonlinearLens("NL", 1e-7, 1e-2), lt.Drift(0.4)]}, 2623)   # склеились бы
        _, M = ra.one_turn_matrix(r2, orbit=np.array([1e-4, 0, -5e-5, 0, 0, 0]))
        J = np.zeros((4, 4)); J[0, 1] = J[2, 3] = 1.0; J[1, 0] = J[3, 2] = -1.0
        self.assertLess(np.abs(M[:4, :4].T @ J @ M[:4, :4] - J).max(), 1e-7)      # шум разностей шага σ/100

    def test_ring_map_series_body(self):
        """Ряд удара линзы (ring_map) в точке разложения: значение и производные ≡ скаляру lens_field."""
        import types, ring_map as rmap, lens_field as lf
        da = rmap.DA(6, 4)
        host = types.SimpleNamespace(da=da)
        cases = [dict(lens_K=1e-3, lens_sx=1e-4, lens_sy=3e-5, lens_x0=1e-5, lens_y0=-2e-5, lens_sz=5e-3),
                 dict(lens_K=1e-3, lens_prof=2.0, lens_r1=1e-4, lens_r2=3e-4),
                 dict(nl_k=2e-3, nl_c=1e-2)]
        z0 = np.array([1.5e-4, 0.0, 7e-5, 0.0, 2e-3, 0.0])
        for pr in cases:
            p = lf.lens_params(pr)
            st = [da.var(v, z0[v]) for v in range(6)]
            out = rmap.RingMap._lens_kick(host, st, p, 1.0)
            kx, ky = lf.kick(p, z0[0], z0[2], z0[4])
            self.assertAlmostEqual(out[1][0], kx, delta=1e-13 * abs(kx))
            self.assertAlmostEqual(out[3][0], ky, delta=1e-13 * abs(ky))
            J = lf.kick_jacobian(p, z0[0], z0[2], z0[4])
            for row, jr in ((1, J[0]), (3, J[1])):
                got = [out[row][1 + v] for v in (0, 2, 4)]
                np.testing.assert_allclose(got, jr, rtol=1e-10, atol=1e-12 * np.abs(jr).max())
            h = 1e-8                                                      # второй порядок — разностью якобиана
            d2 = (lf.kick_jacobian(p, z0[0] + h, z0[2], z0[4])[0, 0]
                  - lf.kick_jacobian(p, z0[0] - h, z0[2], z0[4])[0, 0]) / (2 * h)
            self.assertAlmostEqual(2 * out[1][da.index[(2, 0, 0, 0, 0, 0)]], d2, delta=1e-6 * abs(d2) + 1e-6)

    def test_ring_matrix_and_ring_map_match_tracking(self):
        import ring_map as rmap, ring_matrix as rm
        from synchrotronsim import lattice as lt
        extra = {0: [lt.GaussLens("GL", 5e-10, 2e-4, 6e-5, x0=1e-5, y0=-1e-5, sigma_z=0.01, z0=1e-3), lt.Drift(0.5)],
                 2: [lt.RoundLens("HL", 5e-10, 3e-4, r1=1e-4, x0=2e-4), lt.Drift(0.5)],
                 4: [lt.NonlinearLens("NL", 1e-7, 1e-2), lt.Drift(0.5)],
                 6: [lt.Drift(0.2), lt.GaussLens("GT", 2e-10, 1e-4, L=0.1), lt.Drift(0.2)]}
        r, _ = self._ring(extra, 2631)
        m = rmap.RingMap(r, order=4, slices="ring")
        M = m.one_turn()
        mons = m.da.monos
        ev = lambda a, z: sum(c * np.prod([zi ** e for zi, e in zip(z, ex)]) for c, ex in zip(a, mons))
        for z in (np.array([4e-7, -1e-8, 3e-7, 2e-8, 1e-4, 0.0]), np.zeros(6)):   # z ≪ σ: обрезание ряда ~1e-17
            got = np.array([ev(M[i], z) for i in range(4)])
            trk = r.track(z[None], 1)[0][:4]
            np.testing.assert_allclose(got, trk, atol=2e-14)                # шум суммирования по кольцу
        # ring_matrix (точные матрицы тел; по кольцу отличается от срезов ядра и без линз) — на линии: смещённая
        # линза, C — дипольный удар, R — якобиан там, куда пришла опорная частица
        h = 1e-8
        rl, _ = self._line([lt.Drift(0.3), lt.GaussLens("GL", 1e-9, 2e-4, 6e-5, x0=3e-5, y0=-1e-5, L=0.2),
                            lt.Drift(0.3)], 2633)
        lm = rm.line_matrices(rl._python_ring())
        jl = rl.n_mag - 1                                       # строка выхода последнего элемента (line_matrices
        te = lambda z: rl.track_elements(np.asarray(z)[None])[0][jl]   # замыкает на старт — у линии строкой)
        np.testing.assert_allclose(lm["C"][jl][:4], te(np.zeros(6))[:4], atol=1e-15)
        for k in (0, 1, 2, 3):
            e = np.zeros(6); e[k] = h
            col = (te(e) - te(-e)) / (2 * h)
            np.testing.assert_allclose(lm["R"][jl][:4, k], col[:4], atol=1e-7)

    def test_pipe_backend_matches_ext(self):
        """Сервер (pipe) читает линзы из element_params рабочей папки и ставит опорную дугу (τ модуляции) — бит в бит
        с ext."""
        import tempfile, shutil
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        els = [lt.Drift(0.7), lt.GaussLens("GL", 2e-9, 1e-4, 3e-5, sigma_z=5e-3, z0=1e-3), lt.Drift(0.2),
               lt.NonlinearLens("NL", 1e-7, 1e-2), lt.Drift(0.3), lt.RoundLens("HL", 1e-9, 3e-4, r1=1e-4)]
        r, lat = self._line(els, 2645)
        Z = np.array([[1e-4, 0, 2e-5, 0, 3e-3, 0], [2e-4, 1e-6, -1e-4, 0, -2e-3, 1e-3]])
        ref = r.track(Z, 1)
        tmp = tempfile.mkdtemp(prefix="ss_lensws_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat.write_tables(tmp, 2645)
        mm = lat.machine(2645).meta
        rp = rc.CppRing(lattice=2645, ws=tmp + os.sep, design_mev=3000.0, nsl=8, apertures=None, backend="pipe",
                        start_before_first_m=mm.start_m, finish_m=mm.finish_m)
        self.addCleanup(rp.close)
        np.testing.assert_array_equal(rp.track(Z, 1), ref)

    def test_knobs_params_documents_round_trip(self):
        import tempfile, shutil, warnings
        import ring_cpp as rc
        from synchrotronsim import lattice as lt, documents, exchange as xc
        r, lat = self._line([lt.GaussLens("BB", 2e-9, 1e-4, 3e-5), lt.Drift(0.1),       # дрейф: иначе склейка
                             lt.NonlinearLens("NL", 1e-3, 1e-2)], 2641)                  # в одну строку (точка+вид)
        z = np.array([[1e-4, 0, 2e-5, 0, 0, 0]])
        base = r.track(z, 1)[0]
        kn = r.knob("element.BB.lens_K")
        self.assertAlmostEqual(float(kn.get()[0]), 2e-9)
        kn.set(0.0)
        r.knob("element.NL.nl_k").set(0.0)
        np.testing.assert_allclose(r.track(z, 1)[0][[1, 3]], [0.0, 0.0], atol=1e-18)
        kn.set(2e-9)
        r.knob("element.NL.nl_k").set(1e-3)
        np.testing.assert_array_equal(r.track(z, 1)[0], base)
        jbb = [j for j, d in enumerate(r.machine.elements.device_type) if str(d) == "BB"][0]
        r.set_param(jbb, "lens_sx", 2e-4)                               # постоянно
        self.assertEqual(r.element_params(jbb)["lens_sx"], 2e-4)
        self.assertNotEqual(r.track(z, 1)[0][1], base[1])
        tmp = tempfile.mkdtemp(prefix="ss_lens_"); self.addCleanup(shutil.rmtree, tmp, True)
        f = lat.save(os.path.join(tmp, "lens.ssmachine"), 2641)
        M = documents.load_machine(f)
        r2 = rc.CppRing(machine=M, design_mev=3000.0, nsl=8, apertures=None, backend="ext"); self.addCleanup(r2.close)
        np.testing.assert_array_equal(r2.track(z, 1), base[None])
        lat3 = lt.from_machine(lat.machine(2641))
        self.assertEqual([e.kind for e in lat3.elements if e.kind == "lens"], ["lens", "lens"])
        r3 = rc.CppRing(machine=lat3.machine(2642), design_mev=3000.0, nsl=8, apertures=None, backend="ext")
        self.addCleanup(r3.close)
        np.testing.assert_array_equal(r3.track(z, 1), base[None])
        if _have("at"):
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                xc.to_pyat(r3)
            self.assertTrue(any("линзы-пучка" in str(x.message) for x in w))
        with self.assertRaises(Exception):                                 # σ гаусса — обязателен
            rb, _ = self._line([lt.Element("X", "lens", 0.0, params={"lens_K": 1e-9})], 2643)
            rb.track(z, 1)
        with self.assertRaises(Exception):                                 # параметр линзы — только у линзы
            self._line([lt.Element("Q", "quad", 0.2, k1=1.0, params={"lens_K": 1e-3})], 2644)

    def test_physical_strengths_and_space_charge(self):
        import ring_analysis as ra, ring_cpp as rc
        from synchrotronsim import lattice as lt, lenses
        g = 3000.0 / lenses.MC2_MEV
        self.assertAlmostEqual(lenses.beam_beam_K(1e11, 3000.0) / (2 * 1e11 * lenses.R_E / g), 1.0, delta=2e-8)
        ke = lenses.electron_lens_K(1.0, 2.0, 10.0, 3000.0)
        self.assertLess(ke, 0.0)                                            # электроны на электронах — расталкивают
        el = lt.ElectronLens("EL", 2.0, 1.0, 10.0, sigma=5e-4, energy_mev=3000.0)
        self.assertAlmostEqual(el.params["lens_K"], ke)
        with self.assertRaises(ValueError):
            lt.BeamBeam("BB", 1e11, 1e-4)                                   # без энергии — нельзя
        # пространственный заряд: места → силы по оптике → сдвиг частот ≈ Σ β·K/(4π σx(σx+σy)) (K < 0)
        _, lat = self._ring({}, 2651, E=50.0)
        sl = lenses.with_space_charge_slots(lat, max_ds=0.25)
        r = rc.CppRing(machine=sl.machine(2652), design_mev=50.0, nsl=8, apertures=None, backend="ext")
        self.addCleanup(r.close)
        _, M0 = ra.one_turn_matrix(r)
        nu0 = ra.tunes_from_matrix(M0)
        tw = ra.twiss(r)
        p = lenses.set_space_charge(r, 1e9, 0.02, 1e-7, 1e-8)
        _, M1 = ra.one_turn_matrix(r)
        nu1 = ra.tunes_from_matrix(M1)
        est = sum(tw["betax"][j] * kv["lens_K"] / (4 * math.pi * kv["lens_sx"] * (kv["lens_sx"] + kv["lens_sy"]))
                  for j, kv in p.items())
        self.assertLess(nu1[0] - nu0[0], -1e-4)
        self.assertAlmostEqual((nu1[0] - nu0[0]) / est, 1.0, delta=0.1)
        self.assertAlmostEqual(sum(1 for _ in p), len([d for d in r.machine.elements.device_type
                                                        if str(d) == lenses.SC_DEVICE]))


class TestMatter(unittest.TestCase):
    """Фаза 4: вещество (MATTER elegant) — многократное рассеяние Хайленда/PDG с совместным распределением смещения и
    угла, средняя потеря импульса p → p·exp(−t/X0); случайные удары (SCATTER). Случайное — при шуме (quantum), среднее —
    всегда (аналитика работает). Статистика ≡ формуле и elegant MATTER; импорт; ring_matrix/ring_map; бэкенды."""

    E = 3000.0

    def _line(self, els, lid, radiation="quantum", backend="ext", seed=12345):
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        lat = lt.Lattice("matter", [lt.Drift(0.1), lt.Monitor("M0")] + els + [lt.Monitor("M1"), lt.Drift(0.1)],
                         energy_mev=self.E, line=True)
        r = rc.CppRing(machine=lat.machine(lid), design_mev=self.E, nsl=8, apertures=None, backend=backend,
                       radiation=radiation, seed=seed)
        self.addCleanup(r.close)
        return r, lat

    def _theta0(self, t, delta=0.0):
        pc = self.E * (1 + delta)
        beta = pc / math.sqrt(pc * pc + 0.51099895069 ** 2)
        return 13.6 / (beta * pc) * math.sqrt(t) * (1 + 0.038 * math.log(t / beta ** 2))

    def test_scattering_statistics_and_mean_loss(self):
        from synchrotronsim import lattice as lt
        L, X0 = 1e-3, lt.X0_M["Al"]
        r, _ = self._line([lt.Matter("AL", L, "Al")], 2701)
        n = 40000
        out = r.track(np.zeros((n, 6)), 1)
        t = L / X0
        th = self._theta0(t)
        f = math.exp(-t)
        np.testing.assert_allclose(out[:, 5], f - 1.0, rtol=0, atol=1e-15)      # потеря — точно, без разброса
        sp = 3.0 / math.sqrt(2 * n)                                             # 3σ статистики СКО
        xp =out[:, 1] / (1 + out[:, 5]); yp = out[:, 3] / (1 + out[:, 5])
        self.assertAlmostEqual(xp.std() / th, 1.0, delta=sp)
        self.assertAlmostEqual(yp.std() / th, 1.0, delta=sp)
        self.assertLess(abs(np.corrcoef(xp, yp)[0, 1]), 4 / math.sqrt(n))
        x_at = out[:, 0] - 0.1 * xp                                             # смещение на выходе вещества
        self.assertAlmostEqual(x_at.std() / (L * th / math.sqrt(3)), 1.0, delta=sp)
        self.assertAlmostEqual(np.corrcoef(x_at, xp)[0, 1], math.sqrt(3) / 2, delta=0.01)
        # без шума — только средняя потеря (детерминированно, аналитика работает)
        rm_, _ = self._line([lt.Matter("AL", L, "Al")], 2702, radiation="mean")
        o = rm_.track(np.array([[1e-4, 2e-5, -1e-4, 1e-5, 0.0, 1e-3]]), 1)[0]
        self.assertAlmostEqual(o[5], (1 + 1e-3) * f - 1, delta=1e-15)
        self.assertAlmostEqual(o[1], 2e-5 * f, delta=1e-20)
        # тонкая фольга и случайные удары
        rf_, _ = self._line([lt.Foil("F", 50e-6, "Be", scatter=False), lt.Drift(0.2),
                             lt.Scatter("SC", xp=1e-5, dp=1e-4)], 2703)
        o = rf_.track(np.zeros((n, 6)), 1)
        f2 = math.exp(-50e-6 / lt.X0_M["Be"])
        d0 = (o[:, 5] + 1) - f2                                                 # потеря фольги + удар δ после неё
        self.assertAlmostEqual(d0.std() / 1e-4, 1.0, delta=sp)
        self.assertAlmostEqual((o[:, 1] / (1 + o[:, 5])).std() / 1e-5, 1.0, delta=sp)

    @unittest.skipUnless(_has_elegant(), "нет elegant")
    def test_matches_elegant_matter(self):
        """Импорт MATTER (XO, ENERGY_DECAY) и статистика ≡ elegant: потеря точно, СКО угла/смещения и корреляция — в
        пределах статистики (генераторы разные)."""
        import tempfile, shutil
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        defs = ["DS: DRIF, L=0.1", "M0: MONI", "M: MONI", "MA: MATTER, L=1e-3, XO=0.08897, ENERGY_DECAY=1",
                "SC: SCATTER, XP=1e-5, DP=1e-4"]
        names = ["DS", "M0", "MA", "SC", "M", "DS"]
        tmp = tempfile.mkdtemp(prefix="ss_mat_"); self.addCleanup(shutil.rmtree, tmp, True)
        f = os.path.join(tmp, "m.lte")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("\n".join(defs) + "\nL: LINE=(" + ",".join(names) + ")\n")
        lat = lt.from_lte(f, energy_mev=self.E); lat.line = True
        kinds = [(e.kind, e.params) for e in lat.elements if e.kind == "matter"]
        self.assertEqual(kinds[0][1], {"matter_X0": 0.08897})
        self.assertEqual(kinds[1][1], {"scat_xp": 1e-5, "scat_dp": 1e-4})
        self.assertFalse(any("MATTER" in k or "SCATTER" in k for k in lat.report))
        r = rc.CppRing(machine=lat.machine(2704), design_mev=self.E, nsl=8, apertures=None, backend="ext",
                       radiation="quantum")
        self.addCleanup(r.close)
        n = 40000
        ss = r.track(np.zeros((n, 6)), 1)
        el = _elegant_track_line(defs, names, np.zeros((n, 6)), E=self.E, tag="ss_mat")
        sp = 4.0 / math.sqrt(2 * n)
        self.assertAlmostEqual(np.mean(ss[:, 5]) - np.mean(el[:, 5]), 0.0, delta=4 * 1e-4 * math.sqrt(2.0 / n))
        for k in (1, 3, 0, 2, 5):
            self.assertAlmostEqual(ss[:, k].std() / el[:, k].std(), 1.0, delta=2 * sp, msg=f"столбец {k}")
        self.assertAlmostEqual(np.corrcoef(ss[:, 0], ss[:, 1])[0, 1], np.corrcoef(el[:, 0], el[:, 1])[0, 1],
                               delta=0.02)

    def test_analytic_twins_and_backends(self):
        import tempfile, shutil
        import ring_cpp as rc, ring_map as rmap, ring_matrix as rm
        from synchrotronsim import lattice as lt
        els = [lt.Drift(0.2), lt.Matter("AL", 1e-3, "Al"), lt.Drift(0.3), lt.Foil("F", 1e-4, "Ti")]
        r, lat = self._line(els, 2705, radiation="mean")
        z = np.array([1e-4, 2e-5, -1e-4, 1e-5, 0.0, 1e-3])
        jl = r.n_mag - 1
        lm = rm.line_matrices(r._python_ring())
        te = lambda q: r.track_elements(np.asarray(q)[None])[0][jl]
        np.testing.assert_allclose(lm["C"][jl][[0, 1, 2, 3, 5]], te(np.zeros(6))[[0, 1, 2, 3, 5]], atol=1e-16)
        got = lm["C"][jl] + lm["R"][jl] @ z
        np.testing.assert_allclose(got[[1, 3, 5]], te(z)[[1, 3, 5]], atol=1e-15)
        # x, y: дрейфы ring_matrix линейны (без 1/(1+δ)), а опорная частица после вещества потеряла 1 − f импульса ⇒
        # расхождение ≈ (1 − f)·px·L за веществом — свойство линейной модели, не вещества
        f_tot = math.exp(-1e-3 / lt.X0_M["Al"]) * math.exp(-1e-4 / lt.X0_M["Ti"])
        self.assertLess(abs(got[0] - te(z)[0]), 1.5 * (1 - f_tot) * 2e-5 * 0.4)
        # pipe ≡ ext (то же зерно — тот же шум)
        rq, latq = self._line(els, 2706, radiation="quantum", seed=777)
        Z = np.zeros((5, 6))
        ref = rq.track(Z, 1)
        tmp = tempfile.mkdtemp(prefix="ss_matws_"); self.addCleanup(shutil.rmtree, tmp, True)
        latq.write_tables(tmp, 2706)
        mm = latq.machine(2706).meta
        rp = rc.CppRing(lattice=2706, ws=tmp + os.sep, design_mev=self.E, nsl=8, apertures=None, backend="pipe",
                        start_before_first_m=mm.start_m, finish_m=mm.finish_m, radiation="quantum", seed=777)
        self.addCleanup(rp.close)
        np.testing.assert_array_equal(rp.track(Z, 1), ref)
        lat3 = lt.from_machine(latq.machine(2706))
        self.assertEqual([e.params for e in lat3.elements if e.kind == "matter"],
                         [e.params for e in latq.elements if e.kind == "matter"])
        with self.assertRaises(Exception):
            self._line([lt.Element("Q", "quad", 0.2, k1=1.0, params={"matter_X0": 0.1})], 2707)


class TestSeparator(unittest.TestCase):
    """Фаза 5: электростатический сепаратор (вид esep, MAD-X ELSEPARATOR) — точное решение в однородном поле: ≡
    интегрированию уравнений движения (РК4) до 1e-15, δ у выхода прежний, симплектичен; ≡ MAD-X elseparator до
    m²/2E² (MAD-X берёт энергию полной, ядро — p0c); поле → 0 — дрейф; ring_matrix/ring_map; ручки; бэкенды."""

    E = 3000.0

    def _line(self, els, lid, backend="ext"):
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        lat = lt.Lattice("sep", [lt.Drift(0.1), lt.Monitor("M0")] + els + [lt.Monitor("M1"), lt.Drift(0.1)],
                         energy_mev=self.E, line=True)
        r = rc.CppRing(machine=lat.machine(lid), design_mev=self.E, nsl=8, apertures=None, backend=backend)
        self.addCleanup(r.close)
        return r, lat

    @staticmethod
    def _rk(z, Ex, Ey, L, E0, n=4000):
        """Эталон: РК4 по s в поле с потенциалом φ = −E·r (энергия ê = ê_tot + κ·r), края жёсткие."""
        kx, ky = -Ex / E0, -Ey / E0
        mm = 0.51099895069 / E0
        x, px, y, py, t, dl = z
        P = 1 + dl
        et = math.sqrt(P * P + mm * mm)

        def f(u):
            e = et + kx * u[0] + ky * u[2]
            ps = math.sqrt(e * e - mm * mm - u[1] ** 2 - u[3] ** 2)
            return np.array([u[1] / ps, kx * e / ps, u[3] / ps, ky * e / ps, e / ps])
        u = np.array([x, px, y, py, 0.0])
        h = L / n
        for _ in range(n):
            k1 = f(u); k2 = f(u + h / 2 * k1); k3 = f(u + h / 2 * k2); k4 = f(u + h * k3)
            u = u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        return np.array([u[0], u[1], u[2], u[3], t + P / et * u[4], dl])

    def test_exact_vs_integration_and_drift_limit(self):
        import lens_field as lf
        from synchrotronsim import lattice as lt
        L, Ex, Ey = 2.0, 4.0, -1.5
        r, _ = self._line([lt.Separator("SEP", L, Ex, Ey)], 2801)
        jl = r.n_mag - 2                                                   # строка выхода сепаратора
        Z = np.array([[0, 0, 0, 0, 0, 0], [1e-3, 2e-4, -5e-4, 1e-4, 1e-3, 1e-3], [-2e-3, -1e-4, 1e-3, 0, 0, -2e-3]])
        te = r.track_elements(Z)
        for z, row in zip(Z, te):
            zin = row[jl - 1].copy()                                          # выход M0 = вход сепаратора
            ref = self._rk(zin, Ex, Ey, L, self.E)
            np.testing.assert_allclose(row[jl][:4], ref[:4], rtol=0, atol=2e-15)
            self.assertEqual(row[jl][5], z[5])                               # δ у выхода прежний
            np.testing.assert_allclose(lf.esep_track(list(zin), Ex, Ey, L, self.E)[:4], row[jl][:4], atol=1e-18)
        # поле → 0: дрейф (сходимость без сокращения), ровно ноль — тот же путь, что дрейф
        r0, _ = self._line([lt.Separator("SEP", L, 1e-9)], 2802)
        rd, _ = self._line([lt.Drift(L, "D")], 2803)
        z = np.array([[1e-3, 2e-4, -5e-4, 1e-4, 0.0, 1e-3]])
        np.testing.assert_allclose(r0.track(z, 1)[0][:4], rd.track(z, 1)[0][:4], atol=1e-12)
        self.assertAlmostEqual(r0.track(z, 1)[0][4], rd.track(z, 1)[0][4], delta=1e-12)

    def test_symplectic_and_madx(self):
        import ring_analysis as ra
        from synchrotronsim import lattice as lt, exchange as xc
        L, Ex = 2.0, 4.0
        r, _ = self._line([lt.Separator("SEP", L, Ex)], 2804)
        o = r.track(np.zeros((1, 6)), 1)[0]
        h = 1e-7
        M = np.zeros((4, 4))
        for k in range(4):
            e = np.zeros(6); e[k] = h
            M[:, k] = ((r.track(e[None], 1)[0] - r.track(-e[None], 1)[0]) / (2 * h))[:4]
        J = np.zeros((4, 4)); J[0, 1] = J[2, 3] = 1.0; J[1, 0] = J[3, 2] = -1.0
        self.assertLess(np.abs(M.T @ J @ M - J).max(), 1e-8)
        if _have("cpymad"):
            m = xc.madx(r)
            self.addCleanup(m.quit)
            self.assertIn("elseparator", xc.to_madx(r))
            m.twiss(betx=1, bety=1)
            t = m.table.twiss
            i_s = [k for k, nm in enumerate(t.name) if str(nm).lower().startswith("sep")][0]
            o_s = r.track_elements(np.zeros((1, 6)))[0][r.n_mag - 2]            # выход сепаратора
            # MAD-X: energy — полная энергия, у ядра design — p0c: удар отличается на m²/2E² = 1,45e-8; за выходом
            # MAD-X оставляет энергию сдвинутой на κ·Δx (край не возвращает её), поэтому сверка — на самом выходе
            self.assertAlmostEqual(float(t.px[i_s]) / o_s[1], 1.0, delta=3e-8)
            self.assertAlmostEqual(float(t.x[i_s]) / o_s[0], 1.0, delta=3e-8)
            self.assertAlmostEqual(float(t.px[-1]) / o[1], 1.0, delta=3e-8)

    def test_analytic_twins_knobs_round_trip(self):
        import tempfile, shutil
        import ring_cpp as rc, ring_map as rmap, ring_matrix as rm
        from synchrotronsim import lattice as lt
        r, lat = self._line([lt.Drift(0.3), lt.Separator("SEP", 1.5, 2.0, 1.0, tilt=0.2), lt.Drift(0.3)], 2805)
        jl = r.n_mag - 1
        lm = rm.line_matrices(r._python_ring())
        te = lambda q: r.track_elements(np.asarray(q, float)[None])[0][jl]
        js = r.n_mag - 2                                               # C — на выходе сепаратора (дальше дрейф
        np.testing.assert_allclose(lm["C"][js][:4], r.track_elements(np.zeros((1, 6)))[0][js][:4], atol=1e-15)
        # ring_matrix линеен — px²-поправка дрейфа ~1e-10 не входит)
        h = 1e-8
        tes = lambda q: r.track_elements(np.asarray(q, float)[None])[0][js]
        for k in (0, 1, 2, 3, 5):                                      # якобиан сепаратора (с δ) — на его выходе
            e = np.zeros(6); e[k] = h
            np.testing.assert_allclose(lm["R"][js][:4, k], ((tes(e) - tes(-e)) / (2 * h))[:4], atol=1e-8)
        for k in (0, 1, 2, 3):                                         # за дрейфом: линейный дрейф ring_matrix
            e = np.zeros(6); e[k] = h                                  # (без px²; −L·px·δ при отклонённой опорной
            np.testing.assert_allclose(lm["R"][jl][:4, k], ((te(e) - te(-e)) / (2 * h))[:4], atol=3e-6)  # — нет)
        # ring_map — на кольце с сепаратором в промежутке (ряды ≡ трекингу)
        ang = 2 * math.pi / 16
        ring = lt.Lattice("sepring", energy_mev=self.E)
        for i in range(8):
            ring.extend(([lt.Separator("SEP", 0.4, 0.5)] if i == 0 else [lt.Drift(0.4)]) + [lt.Drift(0.1),
                        lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
                        lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.5)])
        rr = rc.CppRing(machine=ring.machine(2806), design_mev=self.E, nsl=8, apertures=None, backend="ext")
        self.addCleanup(rr.close)
        mp = rmap.RingMap(rr, order=4, slices="ring")
        Mt = mp.one_turn()
        ev = lambda a, z: sum(c * np.prod([zi ** q for zi, q in zip(z, ex)]) for c, ex in zip(a, mp.da.monos))
        for z in (np.zeros(6), np.array([2e-5, -1e-6, 1e-5, 2e-6, 0.0, 1e-4])):
            np.testing.assert_allclose([ev(Mt[i], z) for i in range(4)], rr.track(z[None], 1)[0][:4], atol=1e-12)
        # ручка, параметр, документ, from_machine, pipe
        z = np.array([[1e-4, 0, 2e-5, 0, 0, 0]])
        base = r.track(z, 1)[0]
        kn = r.knob("element.SEP.es_Ex")
        kn.set(0.0); r.knob("element.SEP.es_Ey").set(0.0)
        np.testing.assert_allclose(r.track(z, 1)[0][[1, 3]], [0.0, 0.0], atol=1e-18)
        kn.set(2.0); r.knob("element.SEP.es_Ey").set(1.0)
        np.testing.assert_array_equal(r.track(z, 1)[0], base)
        lat3 = lt.from_machine(lat.machine(2805))
        r3 = rc.CppRing(machine=lat3.machine(2807), design_mev=self.E, nsl=8, apertures=None, backend="ext")
        self.addCleanup(r3.close)
        np.testing.assert_allclose(r3.track(z, 1)[0], base, atol=1e-18)
        tmp = tempfile.mkdtemp(prefix="ss_sepws_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat.write_tables(tmp, 2805)
        mm = lat.machine(2805).meta
        rp = rc.CppRing(lattice=2805, ws=tmp + os.sep, design_mev=self.E, nsl=8, apertures=None, backend="pipe",
                        start_before_first_m=mm.start_m, finish_m=mm.finish_m)
        self.addCleanup(rp.close)
        np.testing.assert_array_equal(rp.track(z, 1)[0], base)
        with self.assertRaises(Exception):
            lt.Separator("S0", 0.0, 1.0)


class TestApertures(unittest.TestCase):
    """Фаза 6: камеры — лезвия скрепера (blade±x/±y, край со знаком), бесконечная полуось, коллиматоры и скреперы
    конструктора, импорт ECOL/RCOL/SCRAPER/MAXAMP — потери ≡ elegant; ручка aperture.<сел>.edge; оба бэкенда."""

    E = 3000.0
    XS = np.array([-3e-3, -1.5e-3, -0.5e-3, 0.5e-3, 1.5e-3, 3e-3])

    def _Z(self):
        Z = np.zeros((2 * len(self.XS), 6))
        Z[:len(self.XS), 0] = self.XS
        Z[len(self.XS):, 2] = self.XS
        return Z

    def _ring(self, lat, lid, backend="ext", ws=None):
        import ring_cpp as rc
        kw = dict(machine=lat.machine(lid)) if ws is None else dict(lattice=lid, ws=ws + os.sep)
        if ws is not None:
            mm = lat.machine(lid).meta
            kw.update(start_before_first_m=mm.start_m, finish_m=mm.finish_m)
        r = rc.CppRing(design_mev=self.E, nsl=8, backend=backend, **kw)
        self.addCleanup(r.close)
        return r

    def _lost(self, r):
        res = r.track_loss(self._Z(), 1)
        return set(int(i) for i in np.nonzero(~res["alive"])[0])

    def test_blades_collimators_and_knob(self):
        from synchrotronsim import lattice as lt
        D = lambda: lt.Drift(0.1)
        cases = [(lt.Scraper("S", 1e-3, "+x", L=0.1), {4, 5}), (lt.Scraper("S", 1e-3, "-x", L=0.1), {0, 1, 2, 3} | set(range(6, 12))),
                 (lt.Scraper("S", 1e-3, "+y", L=0.1), {10, 11}), (lt.Scraper("S", -1e-3, "+x", L=0.1), {2, 3, 4, 5} | set(range(6, 12))),
                 (lt.Collimator("C", 0.1, "ellipse", 2e-3, 1e-3, dx=1e-3), {0, 1, 6, 7, 10, 11}),
                 (lt.Collimator("C", 0.1, "ellipse", math.inf, 1e-3), {6, 7, 10, 11}),
                 (lt.Collimator("C", 0.1, "rect", 1e-3, 2e-3), {0, 1, 4, 5, 6, 11})]
        for k, (el, lost) in enumerate(cases):
            lat = lt.Lattice("ap", [D(), lt.Monitor("M0"), D(), el, D(), lt.Monitor("M1"), D()], energy_mev=self.E,
                             line=True)
            r = self._ring(lat, 2901 + k)
            self.assertEqual(self._lost(r), lost, msg=f"случай {k}: {el.aperture}")
        # ручка края скрепера: отвести лезвие на 2 мм — теряется только x = 3 мм
        lat = lt.Lattice("ap", [D(), lt.Monitor("M0"), D(), lt.Scraper("SCR", 1e-3, "+x", L=0.1), D(),
                                lt.Monitor("M1"), D()], energy_mev=self.E, line=True)
        r = self._ring(lat, 2910)
        kn = r.knob("aperture.SCR.edge")
        self.assertAlmostEqual(float(kn.get()[0]), 1e-3)
        kn.set(2e-3)
        self.assertEqual(self._lost(r), {5})
        with self.assertRaises(ValueError):
            r.knob("aperture.M0.edge")                                    # не лезвие
        with self.assertRaises(ValueError):
            lt.Scraper("S", 1e-3, "x")
        # второй бэкенд читает формы лезвий и inf из apertures.csv
        import tempfile, shutil
        lat2 = lt.Lattice("ap", [D(), lt.Monitor("M0"), D(), lt.Scraper("S", -5e-4, "-y", L=0.1), D(),
                                 lt.Collimator("C", 0.1, "rect", math.inf, 2e-3), D(), lt.Monitor("M1"), D()],
                          energy_mev=self.E, line=True)
        tmp = tempfile.mkdtemp(prefix="ss_apws_"); self.addCleanup(shutil.rmtree, tmp, True)
        lat2.write_tables(tmp, 2911)
        ref = self._lost(self._ring(lat2, 2911))
        self.assertEqual(ref, {6, 7, 11})
        self.assertEqual(self._lost(self._ring(lat2, 2911, backend="pipe", ws=tmp)), ref)
        self.assertEqual(self._lost(self._ring(lat2, 2911, backend="ext", ws=tmp)), ref)

    @unittest.skipUnless(_has_elegant(), "нет elegant")
    def test_lte_import_losses_match_elegant(self):
        import tempfile, shutil
        import elegant_diag as ed
        from synchrotronsim import lattice as lt
        defs = ["D: DRIF, L=0.1", "M0: MONI", "M1: MONI", "Q: QUAD, L=0.1, K1=0.5",
                "C1: ECOL, L=0.1, X_MAX=2.5e-3, Y_MAX=0, DX=-5e-4",
                "C2: RCOL, L=0.1, X_MAX=0, Y_MAX=2e-3",
                "S1: SCRAPER, L=0.05, POSITION=1.2e-3, DIRECTION=0",
                "S2: SCRAPER, L=0.05, POSITION=-1e-3, DIRECTION=3",
                "A: MAXAMP, X_MAX=2.8e-3, Y_MAX=2.8e-3, ELLIPTICAL=1", "AOFF: MAXAMP, X_MAX=0, Y_MAX=0"]
        names = ["D", "M0", "D", "C1", "D", "C2", "D", "S1", "D", "S2", "A", "D", "Q", "D", "M1", "AOFF", "D"]
        tmp = tempfile.mkdtemp(prefix="ss_aplte_"); self.addCleanup(shutil.rmtree, tmp, True)
        f = os.path.join(tmp, "a.lte")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("\n".join(defs) + "\nL: LINE=(" + ",".join(names) + ")\n")
        lat = lt.from_lte(f, energy_mev=self.E); lat.line = True
        self.assertFalse([k for k in lat.report if k.split(".")[0] in ("ECOL", "RCOL", "SCRAPER", "MAXAMP")])
        q = next(e for e in lat.elements if e.kind == "quad")
        self.assertEqual(q.aperture[0], "ellipse")                       # MAXAMP — камера следующим элементам
        rng = np.random.default_rng(5)
        Z = np.zeros((400, 6))
        Z[:, 0] = rng.uniform(-3.5e-3, 3.5e-3, 400); Z[:, 2] = rng.uniform(-3.5e-3, 3.5e-3, 400)
        # px = py = 0: до квадруполя координаты неизменны — проверки на входе/выходе совпадают с elegant по построению
        r = self._ring(lat, 2920)
        res = r.track_loss(Z, 1)
        ours = set(int(i) for i in np.nonzero(res["alive"])[0])
        os.makedirs(ed.DIAG, exist_ok=True)
        tag = "ss_ap"
        with open(os.path.join(ed.DIAG, tag + ".lte"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(defs) + "\nL: LINE=(" + ",".join(names) + ")\n")
        pc = self.E / ed.elegant_me(tag + ".lte", "L", self.E)
        ed.write_particles(tag + "_in.sdds", ed.to_elegant(Z), e_mev=self.E, pc=pc)
        ed.run(tag + ".ele", f'&run_setup lattice="{tag}.lte", use_beamline="L", p_central_mev={self.E!r}, '
               f'output="{tag}.out" &end\n&run_control &end\n&sdds_beam input="{tag}_in.sdds" &end\n&track &end\n')
        theirs = set(int(i) - 1 for i in ed.columns(tag + ".out", ["particleID"])["particleID"])
        # проверка на входе и выходе: у elegant коллиматор и скрепер режут на входе/по длине — частицы у самого края
        # могут разойтись; таких здесь нет (зазор ≥ 1 мкм)
        self.assertEqual(ours, theirs)
        self.assertGreater(len(ours), 50); self.assertLess(len(ours), 350)

    def test_documents_and_rules(self):
        import tempfile, shutil
        import ring_cpp as rc
        from synchrotronsim import lattice as lt, documents
        lat = lt.Lattice("ap", [lt.Drift(0.1), lt.Monitor("M0"), lt.Drift(0.1), lt.Scraper("S", 1e-3, "+x"),
                                lt.Drift(0.1), lt.Monitor("M1"), lt.Drift(0.1)], energy_mev=self.E, line=True)
        lat.set_aperture("kind:monitor", "rect", math.inf, 2e-3)
        tmp = tempfile.mkdtemp(prefix="ss_apdoc_"); self.addCleanup(shutil.rmtree, tmp, True)
        f = lat.save(os.path.join(tmp, "ap.ssmachine"), 2930)
        M = documents.load_machine(f)
        r1 = rc.CppRing(machine=M, design_mev=self.E, nsl=8, backend="ext"); self.addCleanup(r1.close)
        r0 = self._ring(lat, 2930)
        np.testing.assert_array_equal(r1.aperture_array(), r0.aperture_array())
        self.assertEqual(self._lost(r1), self._lost(r0))
        with self.assertRaises(ValueError):
            lat.set_aperture("*", "blade+x", float("nan"), 0.0)


class TestGirders(unittest.TestCase):
    """Фаза 7: опоры без БД — конструктор (add_girder, girders_by_gap → element_groups вида girder; документ,
    from_machine), machines.girders_by_gap по кольцу, розыгрыш MachineVariant.random ≡ рабочей папке
    (errors.perturbed_rows: тот же генератор и арифметика), ондуляторные потребители опор не видят. Заодно
    from_machine переносит камеры."""

    E = 3000.0

    def _lat(self):
        from synchrotronsim import lattice as lt
        ang = 2 * math.pi / 16
        lat = lt.Lattice("gir", energy_mev=self.E)
        for i in range(8):
            lat.extend([lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.1), lt.Monitor("BPM"), lt.Drift(0.3),
                        lt.Bend("B", 1.0, ang), lt.Drift(0.3), lt.Quad("QD", 0.2, -2.5), lt.Drift(0.5),
                        lt.Bend("B", 1.0, ang), lt.Drift(0.5)])
        return lat

    def test_builder_groups_documents_from_machine(self):
        import tempfile, shutil
        import ring_cpp as rc, errors
        from synchrotronsim import lattice as lt, documents, machines
        lat = self._lat().girders_by_gap(0.4)
        self.assertEqual(len(lat.girders), 16)                    # QF–BPM–B–QD | B на ячейку (0,5 м рвут)
        M = lat.machine(3001)
        gs = [g for g in M.groups if g.kind == "girder"]
        self.assertEqual(len(gs), 16)
        self.assertEqual(machines.groups_of(M), [])                # ондуляторов нет — опоры не они
        self.assertEqual(len(machines.girders_of(M)), 16)
        r = rc.CppRing(machine=M, design_mev=self.E, nsl=8, apertures=None, backend="ext"); self.addCleanup(r.close)
        self.assertEqual([sorted(g) for g in machines.girders_by_gap(r, 0.4)],
                         [sorted(g) for g in machines.girders_of(M)])
        tmp = tempfile.mkdtemp(prefix="ss_gir_"); self.addCleanup(shutil.rmtree, tmp, True)
        M2 = documents.load_machine(lat.save(os.path.join(tmp, "g.ssmachine"), 3001))
        self.assertEqual([g.instance_ids for g in M2.groups], [g.instance_ids for g in M.groups])
        # from_machine: опоры и камеры (inst: — на элемент, правило по виду — правилом)
        lat.set_aperture("kind:quad", "ellipse", 0.01, 0.005)
        lat.elements[3].aperture = ("rect", 0.02, 0.01, 0.0, 0.0)          # монитор первой ячейки
        M3 = lat.machine(3002)
        lat2 = lt.from_machine(M3)
        self.assertEqual([len(ks) for _, ks in lat2.girders], [len(ks) for _, ks in lat.girders])
        self.assertEqual(lat2.aperture_rules["kind:quad"], ("ellipse", 0.01, 0.005, 0.0, 0.0))
        bpm = [e for e in lat2.elements if e.kind == "monitor"]
        self.assertEqual(bpm[0].aperture[:3], ("rect", 0.02, 0.01))
        self.assertIsNone(bpm[1].aperture)
        from synchrotronsim.apertures import for_machine
        np.testing.assert_array_equal(for_machine(lat2.machine(3003)), for_machine(M3))
        # errors.load_groups — только ондуляторы
        f = os.path.join(tmp, "eg.csv")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("group_id;lattice_id;kind;pivot_x;pivot_y;pivot_z;yaw;pitch;roll;instance_ids\n"
                     "und_01;9;undulator;0;0;0;0;0;0;1|2\nG001;9;girder;0;0;0;0;0;0;3|4\n")
        self.assertEqual([g["group_id"] for g in errors.load_groups(9, f)], ["und_01"])

    def test_variant_random_girders_equals_workspace_draw(self):
        import errors
        from synchrotronsim import machines
        from synchrotronsim.variant import MachineVariant
        lat = self._lat().girders_by_gap(0.4)
        lid = 3010
        M = lat.machine(lid)
        t = lat.tables(lid)["lattice_configs"]
        rows0 = [list(t["header"])] + [list(map(str, r)) for r in t["rows"]]
        tol = {"girder": {"dx": 1e-4, "dy": 5e-5}}
        v1 = MachineVariant.random(M, tol, seed=11)
        v2 = MachineVariant.sample(lid, 11, tol=tol, girders=machines.girders_of(M), rows=rows0)
        self.assertEqual(v1.instance_ids, v2.instance_ids)
        np.testing.assert_allclose(v1.pose, v2.pose, rtol=0, atol=1e-12)
        self.assertGreater(np.abs(v1.pose[:, 0]).max(), 1e-5)
        # по опоре — прямая: dx линейно по центрам, наклон одинаков у членов
        g = machines.girders_of(M)[0]
        pos = {i: k for k, i in enumerate(v1.instance_ids)}
        P = np.array([v1.pose[pos[i]] for i in g])
        self.assertLess(np.ptp(P[:, 3]), 1e-15)                      # рыскание опоры — общее
        self.assertLess(np.ptp(P[:, 4]), 1e-15)
        # своя ошибка поверх опоры: первый порядок — сумма (второй ~ σ_угла·σ_сдвига)
        tol2 = {"girder": {"dx": 1e-4, "dy": 5e-5}, "quad": {"dx": 3e-5, "dyaw": 1e-4}}
        v3 = MachineVariant.random(M, tol2, seed=11)
        v4 = MachineVariant.random(M, {"quad": {"dx": 3e-5, "dyaw": 1e-4}}, seed=11)
        q = {i: k for k, i in enumerate(v4.instance_ids)}
        for i in v4.instance_ids:
            k1, k3 = pos[i], v3.instance_ids.index(i)
            np.testing.assert_allclose(v3.pose[k3], v1.pose[k1] + v4.pose[q[i]], atol=1e-7)
        # без опор — розыгрыш прежний (бит в бит)
        v5 = MachineVariant.random(M, {"quad": {"dx": 3e-5, "dyaw": 1e-4}}, seed=11, girders=[])
        np.testing.assert_array_equal(v5.pose, v4.pose)


class TestKickMapElement(unittest.TestCase):
    """Фаза 8: кик-карта ИД — элемент машины (kick_maps → Machine.kickmaps, документ, from_machine; кольцо ставит
    карту само, ≡ set_kickmap бит в бит; оба бэкенда; экспорт pyAT InsertionDeviceKickMap ≡ ядру); эллиптический
    ондулятор — сумма плоских карт Эллома ≡ численному интегралу поля, фазонезависимо; правки сохраняют поля машины."""

    E = 3000.0

    def _line(self, el, lid, backend="ext", ws=None, lat_only=False):
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        lat = lt.Lattice("km", [lt.Drift(0.1), lt.Monitor("M0"), lt.Drift(0.2), el, lt.Drift(0.2), lt.Monitor("M1"),
                                lt.Drift(0.1)], energy_mev=self.E, line=True)
        if lat_only:
            return lat
        r = rc.CppRing(machine=lat.machine(lid), design_mev=self.E, nsl=8, apertures=None, backend=backend)
        self.addCleanup(r.close)
        return r, lat

    def test_elliptical_map_vs_field_integral(self):
        from synchrotronsim import kickmap as kmp
        lam, N = 0.05, 10
        L = lam * N
        x = np.linspace(-4e-3, 4e-3, 5); y = np.linspace(-2e-3, 2e-3, 5)
        for ph in (0.0, math.pi):                                  # первые интегралы без среднего — эталон честный
            km = kmp.elliptical_undulator(0.4, 0.7, lam, L, x, y, kx=30.0, ky=20.0, phase=ph)
            num = kmp.from_field(kmp.elliptical_field(0.4, 0.7, lam, ph, kx=30.0, ky=20.0), L, x, y, nz=20000,
                                 h=1e-6)
            sc = np.abs(km.ky).max()
            np.testing.assert_allclose(num.kx, km.kx, rtol=0, atol=2e-4 * sc)
            np.testing.assert_allclose(num.ky, km.ky, rtol=0, atol=2e-4 * sc)
        # со спадом — связь ∝ cos φ (знак меняется с фазой), без спада — карты при φ = 0, π/2, π одинаковы
        a0 = kmp.elliptical_undulator(0.4, 0.7, lam, L, x, y, kx=30.0, ky=20.0, phase=0.0)
        a1 = kmp.elliptical_undulator(0.4, 0.7, lam, L, x, y, kx=30.0, ky=20.0, phase=math.pi)
        ah = kmp.elliptical_undulator(0.4, 0.7, lam, L, x, y, kx=30.0, ky=20.0, phase=math.pi / 2)
        np.testing.assert_allclose(ah.kx, 0.5 * (a0.kx + a1.kx), rtol=0, atol=1e-15 * np.abs(a0.kx).max())
        self.assertGreater(np.abs(a0.kx[0, 2]), 1e-3 * np.abs(a0.kx).max())   # x = 0: удар ∝ y — связь
        f0 = [kmp.elliptical_undulator(0.4, 0.7, lam, L, x, y, phase=p_) for p_ in (0.0, math.pi / 2, math.pi)]
        np.testing.assert_allclose(f0[0].ky, f0[1].ky, rtol=1e-14); np.testing.assert_allclose(f0[0].ky, f0[2].ky, rtol=1e-14)
        # линейная фокусировка у оси: Ky/y → −L·By0²/2, Kx/x → −L·Bx0²/2 (Т²·м)
        k0 = kmp.elliptical_undulator(0.4, 0.7, lam, L, np.array([-1e-6, 0, 1e-6]), np.array([-1e-6, 0, 1e-6]))
        self.assertAlmostEqual(k0.ky[2, 1] / 1e-6, -L * 0.7 ** 2 / 2, delta=1e-6)
        self.assertAlmostEqual(k0.kx[1, 2] / 1e-6, -L * 0.4 ** 2 / 2, delta=1e-6)

    def test_machine_element_backends_documents_pyat(self):
        import tempfile, shutil
        import ring_cpp as rc
        from synchrotronsim import lattice as lt, documents, exchange as xc, kickmap as kmp
        und = lt.EllipticalUndulator("EU", 0.05, 20, Bx0=0.5, By0=0.8, kx=20.0, ky=10.0)
        r, lat = self._line(und, 3101)
        M = lat.machine(3101)
        self.assertEqual(len(M.kickmaps), 1)
        Z = np.random.default_rng(1).normal(0, [1.5e-3, 1e-5, 8e-4, 1e-5, 0.0, 1e-3], (40, 6))
        ref = r.track(Z, 1)
        # ≡ ручной set_kickmap на элементе без карты (та же геометрия)
        bare = lt.Element("EU", "kickmap", und.L)
        rb, latb = self._line(bare, 3102)
        jb = [j for j, d in enumerate(rb.machine.elements.device_type) if str(d) == "EU"][0]
        rb.set_kickmap(jb, und.kickmap, und.kick_nslice)
        np.testing.assert_array_equal(rb.track(Z, 1), ref)
        self.assertTrue(np.any(ref[:, 3] != Z[:, 3]))              # карта действует
        # документ, from_machine, pipe по рабочей папке
        tmp = tempfile.mkdtemp(prefix="ss_km_"); self.addCleanup(shutil.rmtree, tmp, True)
        M2 = documents.load_machine(lat.save(os.path.join(tmp, "km.ssmachine"), 3101))
        self.assertEqual(M2.fingerprint, M.fingerprint)
        r2 = rc.CppRing(machine=M2, design_mev=self.E, nsl=8, apertures=None, backend="ext"); self.addCleanup(r2.close)
        np.testing.assert_array_equal(r2.track(Z, 1), ref)
        lat3 = lt.from_machine(M)
        r3 = rc.CppRing(machine=lat3.machine(3103), design_mev=self.E, nsl=8, apertures=None, backend="ext")
        self.addCleanup(r3.close)
        np.testing.assert_array_equal(r3.track(Z, 1), ref)
        lat.write_tables(tmp, 3101)
        mm = M.meta
        for be in ("pipe", "ext"):
            rp = rc.CppRing(lattice=3101, ws=tmp + os.sep, design_mev=self.E, nsl=8, apertures=None, backend=be,
                            start_before_first_m=mm.start_m, finish_m=mm.finish_m)
            self.addCleanup(rp.close)
            np.testing.assert_array_equal(rp.track(Z, 1), ref)
        if _have("at"):
            import at
            pl = xc.to_pyat(r, exact=True)
            self.assertIn("IdTablePass", [e.PassMethod for e in pl])
            pl.disable_6d()
            pa = np.asfortranarray(np.vstack([Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3], Z[:, 5], Z[:, 4]]))
            o = pl.track(pa, nturns=1)[0][:, :, 0, -1]
            np.testing.assert_allclose(o[:4].T, ref[:, :4], rtol=0, atol=1e-12)

    def test_ring_tune_shift_and_edits_keep_fields(self):
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import lattice as lt, kickmap as kmp, edits
        ang = 2 * math.pi / 16

        def ring(first, lid):
            lat = lt.Lattice("kmr", energy_mev=self.E)
            for i in range(8):
                lat.extend(first(i) + [lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
                                       lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang),
                                       lt.Drift(0.5)])
            r = rc.CppRing(machine=lat.machine(lid), design_mev=self.E, nsl=8, apertures=None, backend="ext")
            self.addCleanup(r.close)
            return r, lat
        und = lambda: lt.EllipticalUndulator("EU", 0.05, 4, Bx0=0.3, By0=0.5)
        r0, _ = ring(lambda i: [lt.Drift(0.5)] if i else [lt.Drift(0.15), lt.Element("EU", "kickmap", 0.2),
                                                          lt.Drift(0.15)], 3110)
        r1, lat1 = ring(lambda i: [lt.Drift(0.5)] if i else [lt.Drift(0.15), und(), lt.Drift(0.15)], 3111)
        tw = ra.twiss(r0)
        j = [k for k, d in enumerate(r0.machine.elements.device_type) if str(d) == "EU"][0]
        b2 = (kmp.brho(self.E)) ** 2
        nu0 = ra.tunes_from_matrix(ra.one_turn_matrix(r0)[1]); nu1 = ra.tunes_from_matrix(ra.one_turn_matrix(r1)[1])
        u = (np.arange(4) + 0.5) * 0.05                              # удары карты (4 среза) — от выхода назад
        avg = lambda b, a: float(np.mean(b + 2 * a * u + (1 + a * a) / b * u * u))   # β по дрейфу от выхода
        bx = avg(tw["betax"][j], tw["alphax"][j]); by = avg(tw["betay"][j], tw["alphay"][j])
        self.assertAlmostEqual((nu1[0] - nu0[0]) / (bx * 0.2 * 0.3 ** 2 / (8 * math.pi * b2)), 1.0, delta=0.05)
        self.assertAlmostEqual((nu1[1] - nu0[1]) / (by * 0.2 * 0.5 ** 2 / (8 * math.pi * b2)), 1.0, delta=0.05)
        # правки машины сохраняют кик-карты, параметры и прочие поля
        M = lat1.machine(3111)
        sl = {"tables": lat1.tables(3111)}
        jq = [k for k, kd in enumerate(M.elements.kind) if str(kd) == "quad"][0]
        e = edits.make_edit(M, sl, jq, "x", float(M.instances.x[M.elements.member_start[jq]]) + 1e-6)
        M2 = edits.apply_machine(M, e)
        self.assertEqual(M2.kickmaps, M.kickmaps)
        self.assertNotEqual(M2.fingerprint, M.fingerprint)


class TestBeamBeam6D(unittest.TestCase):
    """6D встречный пучок (слабый–сильный, синхро-бета Хираты): буст в рамку лобовой встречи и точный обратный, срезы
    сильного сгустка (равнозарядные; квантили ядра ≡ statistics.NormalDist), «песочные часы», удар по энергии
    (∂W/∂Σ через I_x, P1); ядро ≡ двойнику; φ = 0 и один срез ≡ 4D-линзе бит в бит; симплектичность; сдвиг частот с
    углом Пивинского ≡ формуле; оба бэкенда, документ, from_machine, ручка, проверки."""

    E = 3000.0

    def _line(self, els, lid, backend="ext"):
        import ring_cpp as rc
        from synchrotronsim import lattice as lt
        lat = lt.Lattice("bb6", [lt.Drift(0.1), lt.Monitor("M0")] + els + [lt.Monitor("M1"), lt.Drift(0.1)],
                         energy_mev=self.E, line=True)
        r = rc.CppRing(machine=lat.machine(lid), design_mev=self.E, nsl=8, apertures=None, backend=backend)
        self.addCleanup(r.close)
        return r, lat

    def _bb(self, **kw):
        from synchrotronsim import lattice as lt
        a = dict(n_particles=1e11, sigma_x=1e-4, sigma_y=3e-5, sigma_z=8e-3, energy_mev=self.E, phi=0.012,
                 n_slices=7, beta_x=0.3, beta_y=0.02, alpha_x=0.1, x0=1e-5, y0=-5e-6)
        a.update(kw)
        return lt.BeamBeam6D("BB", **a)

    def test_kernel_matches_twin_and_boost(self):
        import lens_field as lf
        v = [1e-4, 2e-5, -5e-5, 1e-5, 3e-3, 1e-3]
        np.testing.assert_allclose(lf.boost_inv(lf.boost(v, 0.02), 0.02), v, rtol=0, atol=1e-17)
        bb = self._bb()
        r, _ = self._line([bb], 3401)
        Z = np.array([[1e-4, 2e-5, -3e-5, 1e-5, 2e-3, 1e-3], [-2e-4, 0, 5e-5, -1e-5, -4e-3, -5e-4],
                      [0, 0, 0, 0, 0, 0], [3e-4, -1e-5, 1e-4, 2e-5, 1.2e-2, 2e-3]])
        te = r.track_elements(Z)
        p = lf.bb6_params(bb.params)
        s0 = float(r.s_in[1])
        for row in te:
            a = row[0]                                               # выход M0 = вход встречи (без промежутка)
            v = lf.bb6_map(p, [a[0], a[1], a[2], a[3], -(a[4] - s0), a[5]])
            b = row[1]
            np.testing.assert_allclose([b[0], b[1], b[2], b[3], b[5]], [v[0], v[1], v[2], v[3], v[5]],
                                       rtol=0, atol=1e-15)
            self.assertAlmostEqual(b[4] - a[4], -(v[4] + (a[4] - s0)), delta=1e-15)
        # ring_matrix: аффинная карта на строке встречи ≡ трекингу (смещённый сильный — дипольный удар в C)
        import ring_matrix as rm
        lm = rm.line_matrices(r._python_ring())
        row = lambda q: r.track_elements(np.asarray(q, float)[None])[0][1]
        np.testing.assert_allclose(lm["C"][1][[0, 1, 2, 3, 5]], row(np.zeros(6))[[0, 1, 2, 3, 5]], atol=1e-15)
        self.assertGreater(abs(lm["C"][1][1]), 1e-8)
        for k in (0, 1, 2, 3, 5):
            e = np.zeros(6); e[k] = 1e-8
            np.testing.assert_allclose(lm["R"][1][[0, 1, 2, 3, 5], k], ((row(e) - row(-e)) / 2e-8)[[0, 1, 2, 3, 5]],
                                       atol=1e-6)
        # то же у 4D-линзы с продольной модуляцией (карта зависит от τ — ring_matrix переводит на абсолютный путь)
        from synchrotronsim import lattice as lt
        rl, _ = self._line([lt.Drift(0.3), lt.GaussLens("GL", 2e-9, 1e-4, 3e-5, x0=1e-5, sigma_z=5e-3, z0=2e-3)], 3405)
        lm = rm.line_matrices(rl._python_ring())
        row = lambda q: rl.track_elements(np.asarray(q, float)[None])[0][1]
        np.testing.assert_allclose(lm["C"][1][[0, 1, 2, 3, 5]], row(np.zeros(6))[[0, 1, 2, 3, 5]], atol=1e-15)
        e = np.zeros(6); e[4] = 1e-6
        np.testing.assert_allclose(lm["R"][1][1, 4], (row(e) - row(-e))[1] / 2e-6, rtol=1e-6)
        # квантили срезов ядра ≡ NormalDist: центры срезов задают «размазку» Пивинского — сверяем дисперсию
        u = lf.gauss_slices(41)
        self.assertAlmostEqual(np.mean(u), 0.0, delta=1e-15)
        self.assertLess(np.var(u), 1.0); self.assertGreater(np.var(u), 0.99)

    def test_limits_4d_and_energy_kick(self):
        from synchrotronsim import lattice as lt
        K = 2e-9
        r6, _ = self._line([lt.Element("BB", "lens", 0.0, params={"bb6_K": K, "bb6_sx": 1e-4, "bb6_sy": 3e-5,
                                                                    "bb6_x0": 1e-5, "bb6_y0": -2e-5})], 3402)
        r4, _ = self._line([lt.GaussLens("BB", K, 1e-4, 3e-5, x0=1e-5, y0=-2e-5)], 3403)
        # на строке встречи (дальше дрейф видит новый δ); px = py = 0 ⇒ у встречи z = 0 точно (путь = длине)
        Z0 = np.array([[1e-4, 0, 2e-5, 0, 0, 0], [5e-4, 0, -1e-4, 0, 0, 1e-3], [-2e-4, 0, 0.0, 0, 0, -1e-3]])
        b6, b4 = r6.track_elements(Z0)[:, 1], r4.track_elements(Z0)[:, 1]
        np.testing.assert_array_equal(b6[:, :4], b4[:, :4])          # φ = 0, один срез, z = 0 — ≡ 4D бит в бит
        np.testing.assert_array_equal(b4[:, 5], Z0[:, 5])
        Z = np.array([[1e-4, 3e-6, 2e-5, -1e-6, 0, 0], [-2e-4, 1e-6, 0.0, 2e-6, 0, -1e-3]])
        a6, a4 = r6.track_elements(Z)[:, 1], r4.track_elements(Z)[:, 1]
        Fx, Fy = a4[:, 1] - a4[:, 1] + (a6[:, 1] - Z[:, 1]), a6[:, 3] - Z[:, 3]
        np.testing.assert_allclose(Fx, a4[:, 1] - Z[:, 1], rtol=1e-12, atol=0)    # z ≈ 1e-13 у встречи — S·px мал
        np.testing.assert_allclose(a6[:, 5] - Z[:, 5], 0.5 * (Fx * (Z[:, 1] + 0.5 * Fx) + Fy * (Z[:, 3] + 0.5 * Fy)),
                                   rtol=1e-12, atol=5e-19)           # удар по энергии Хираты (ulp δ ~ 2e-19)

    def test_symplectic(self):
        bb = self._bb(n_slices=5)
        r, _ = self._line([bb], 3404)
        z0 = np.array([1e-4, 2e-5, -3e-5, 1e-5, 2e-3, 1e-3])
        h = np.array([1e-8, 1e-9, 1e-8, 1e-9, 1e-7, 1e-8])
        M = np.zeros((6, 6))
        for k in range(6):
            e = np.zeros(6); e[k] = h[k]
            M[:, k] = (r.track((z0 + e)[None], 1)[0] - r.track((z0 - e)[None], 1)[0]) / (2 * h[k])
        J = np.zeros((6, 6))
        for i in (0, 2, 4):
            J[i, i + 1], J[i + 1, i] = 1.0, -1.0
        Jt = J.copy(); Jt[4, 5], Jt[5, 4] = -1.0, 1.0                 # пара (−t, δ) ядра — как (z, δ) Хираты
        self.assertLess(min(np.abs(M.T @ J @ M - J).max(), np.abs(M.T @ Jt @ M - Jt).max()), 1e-7)

    def test_piwinski_tune_shift(self):
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import lattice as lt, lenses
        ang = 2 * math.pi / 16
        sx, sy, sz, phi = 2e-4, 5e-5, 1e-2, 0.02                      # Φ = σz·tg φ/σx = 1
        N = 2e8                                                       # ξ ~ 1e-3

        def ring(first, lid):
            lat = lt.Lattice("bb6r", energy_mev=self.E)
            for i in range(8):
                lat.extend((first if i == 0 else [lt.Drift(0.5)]) + [lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3),
                           lt.Bend("B", 1.0, ang), lt.Drift(0.3), lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3),
                           lt.Bend("B", 1.0, ang), lt.Drift(0.5)])
            r = rc.CppRing(machine=lat.machine(lid), design_mev=self.E, nsl=8, apertures=None, backend="ext")
            self.addCleanup(r.close)
            return r
        r0 = ring([lt.Drift(0.5)], 3410)
        r1 = ring([lt.BeamBeam6D("BB", N, sx, sy, sz, energy_mev=self.E, phi=phi, n_slices=61), lt.Drift(0.5)], 3411)
        tw = ra.twiss(r0)
        bx, by = float(tw["betax"][-1]), float(tw["betay"][-1])
        z = np.zeros(6)
        cos_mu = lambda r, i: np.trace(ra.one_turn_matrix(r, orbit=z)[1][2 * i:2 * i + 2, 2 * i:2 * i + 2]) / 2
        K = lenses.beam_beam_K(N, self.E)
        sxe = sx * math.sqrt(1 + (sz * math.tan(phi) / sx) ** 2)
        for i, (b, k) in enumerate(((bx, K / (sxe * (sxe + sy))), (by, K / (sy * (sxe + sy))))):
            mu0 = math.acos(cos_mu(r0, i))
            mu1 = math.acos(cos_mu(r1, i))
            dnu = (mu1 - mu0) / (2 * math.pi) * (1 if math.sin(mu0) > 0 else -1)
            xi = b * k / (4 * math.pi)                               # Пивинский: σx → σx·√(1 + Φ²)
            self.assertAlmostEqual(dnu / xi, 1.0, delta=0.03, msg=f"плоскость {'xy'[i]}")

    def test_round_trip_knob_checks(self):
        import tempfile, shutil, warnings
        import ring_cpp as rc, ring_map as rmap
        from synchrotronsim import lattice as lt, documents, exchange as xc
        bb = self._bb()
        r, lat = self._line([bb], 3420)
        Z = np.array([[1e-4, 2e-5, -3e-5, 1e-5, 2e-3, 1e-3], [-2e-4, 0, 5e-5, -1e-5, -4e-3, -5e-4]])
        ref = r.track(Z, 1)
        tmp = tempfile.mkdtemp(prefix="ss_bb6_"); self.addCleanup(shutil.rmtree, tmp, True)
        M2 = documents.load_machine(lat.save(os.path.join(tmp, "bb6.ssmachine"), 3420))
        r2 = rc.CppRing(machine=M2, design_mev=self.E, nsl=8, apertures=None, backend="ext"); self.addCleanup(r2.close)
        np.testing.assert_array_equal(r2.track(Z, 1), ref)
        r3 = rc.CppRing(machine=lt.from_machine(lat.machine(3420)).machine(3421), design_mev=self.E, nsl=8,
                        apertures=None, backend="ext"); self.addCleanup(r3.close)
        np.testing.assert_array_equal(r3.track(Z, 1), ref)
        lat.write_tables(tmp, 3420)
        mm = lat.machine(3420).meta
        rp = rc.CppRing(lattice=3420, ws=tmp + os.sep, design_mev=self.E, nsl=8, apertures=None, backend="pipe",
                        start_before_first_m=mm.start_m, finish_m=mm.finish_m); self.addCleanup(rp.close)
        np.testing.assert_array_equal(rp.track(Z, 1), ref)
        kn = r.knob("element.BB.bb6_phi")
        self.assertAlmostEqual(float(kn.get()[0]), 0.012)
        kn.set(0.0)
        self.assertFalse(np.array_equal(r.track(Z, 1), ref))
        kn.set(0.012)
        np.testing.assert_array_equal(r.track(Z, 1), ref)
        with self.assertRaises(ValueError):
            rmap.RingMap(r, order=2).one_turn()
        if _have("at"):
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                xc.to_pyat(r)
            self.assertTrue(any("6D встречного" in str(x.message) for x in w))
        with self.assertRaises(Exception):                                  # σ сильного — обязательны
            self._line([lt.Element("X", "lens", 0.0, params={"bb6_K": 1e-9})], 3422)
        with self.assertRaises(Exception):                                  # 6D и 4D на одном элементе
            self._line([lt.Element("X", "lens", 0.0, params={"bb6_K": 1e-9, "bb6_sx": 1e-4, "bb6_sy": 1e-5,
                                                             "lens_K": 1e-9, "lens_sx": 1e-4, "lens_sy": 1e-5})], 3423)


# ==================================================================== вид частицы и критическая энергия
# (2026-12-03): ядро, аналитика, спин/коллективные/подъём через γₜ, модель машины и обмен

def _pfodo(lid, pc=2000.0, extra=None):
    """Протонное кольцо FODO из 8 ячеек (αc ≈ 0,2165, γₜ ≈ 2,149): машина конструктора."""
    from synchrotronsim import lattice as lt
    ang = 2 * math.pi / 16
    els = []
    for i in range(8):
        els += (extra or {}).get(i, [lt.Drift(1.0)]) + [
            lt.Quad("QF", 0.3, 1.2), lt.Drift(0.5), lt.Bend("B", 1.5, ang), lt.Drift(0.5),
            lt.Quad("QD", 0.3, -1.2), lt.Drift(0.5), lt.Bend("B", 1.5, ang), lt.Drift(0.5)]
    return lt.Lattice("pfodo", els, energy_mev=pc).machine(lid)


class TestParticleKernel(unittest.TestCase):
    """Вид частицы в ядре (synchrotronsim.particles; 2026-12-03): масса, заряд — параметр кольца; β часов и ВЧ,
    удар |q|·V, СИ ×q²·m_e/m и ×|q|·m_e/m, вещество, сепаратор; f_RF по умолчанию h·β0c/C у не-электрона."""

    def _ring(self, M, pc, **kw):
        import ring_cpp as rc
        kw.setdefault("backend", "ext")
        kw.setdefault("nsl", 16)
        r = rc.CppRing(machine=M, design_mev=pc, start_before_first_m=1.0, **kw)
        self.addCleanup(r.close)
        return r

    def test_particles_module(self):
        from synchrotronsim import particles as pt, energy as en
        self.assertIs(pt.get(None), pt.ELECTRON)
        self.assertIs(pt.get("p"), pt.PROTON)
        self.assertEqual(pt.get({"mass_mev": 1.0, "charge": 2.0}).charge, 2.0)
        with self.assertRaises(ValueError):
            pt.get("нейтрон")
        with self.assertRaises(ValueError):
            pt.Particle("n", 939.6, 0.0)
        u = pt.ion(A=208, Z=82, q=54)
        self.assertAlmostEqual(u.mass_mev, 208 * pt.AMU_MEV - 28 * pt.M_E_MEV, places=6)
        self.assertAlmostEqual(pt.PROTON.classical_radius, 1.5346982e-18, delta=1e-24)
        self.assertEqual(en.gamma(6000.0), en.gamma(6000.0, "electron"))          # электрон — прежняя арифметика
        self.assertAlmostEqual(en.brho(1000.0, pt.ion(A=4, Z=2)), en.brho(1000.0) / 2, delta=1e-15)
        ac = 0.2165
        self.assertAlmostEqual(en.gamma(en.transition_pc(ac, "proton"), "proton"), en.gamma_t(ac), delta=1e-12)
        self.assertLess(en.slip_factor(ac, 1500.0, "proton"), 0.0)
        self.assertGreater(en.slip_factor(ac, 6000.0, "proton"), 0.0)

    def test_backends_and_python_reference(self):
        """ext ≡ pipe бит в бит, C++ ≡ Python-эталон (ra.Ring) для протона и иона с ВЧ (Сибирь, решётка БД 2)."""
        import ring_cpp as rc, ring_analysis as ra
        from synchrotronsim import particles as pt
        if not os.path.exists(os.path.join(ROOT, "build", exe_name("MatrixTracker"))):
            self.skipTest("C++ ядро не собрано")
        st = [[1e-4, 0, 5e-5, 0, 0, 1e-3], [0, 0, 0, 0, 1e-3, 0]]
        for P, ph in ((pt.PROTON, 150.0), (pt.ion(A=12, Z=6), 30.0)):
            rf = dict(volt_mv=2.5, harmonic=75, phase_deg=ph)
            kw = dict(start_before_first_m=1.4335, design_mev=3000.0, nsl=8, sr=True, particle=P, rf=rf)
            e = rc.CppRing(2, backend="ext", **kw)
            p = rc.CppRing(2, backend="pipe", **kw)
            self.addCleanup(e.close); self.addCleanup(p.close)
            a = e.track(st, 5)
            self.assertEqual(float(np.max(np.abs(a - p.track(st, 5)))), 0.0)
            self.assertAlmostEqual(e.rf_circumference(), e.circumference / e.beta(0.0), delta=1e-9)
            with _env(SS_SECTOR_NSL="8", SS_SECTOR_ORDER="4"):
                pr = ra.Ring(2, start_before_first_m=1.4335, sr=True, rf=rf, design_mev=3000.0, particle=P)
            self.assertLess(float(np.max(np.abs(a - pr.track(st, 5)))), 1e-10)

    @unittest.skipUnless(_has_elegant(), "нет elegant")
    def test_proton_ring_matches_elegant(self):
        """Протон без ВЧ: оптика и время пролёта ≡ elegant (&change_particle; масса протона — как у elegant)."""
        import elegant_diag as ed, ring_cpp as rc
        from synchrotronsim import lattice as lt, particles as pt
        PC, NP, ang = 2000.0, 5, 2 * math.pi / 16
        lte = ("D1: DRIF, L=1.0\nD2: DRIF, L=0.5\nQF: KQUAD, L=0.3, K1=1.2, N_KICKS=40\n"
               "QD: KQUAD, L=0.3, K1=-1.2, N_KICKS=40\n"
               f"B: CSBEND, L=1.5, ANGLE={ang!r}, E1=0, E2=0, N_KICKS=40, INTEGRATION_ORDER=4\n"
               "CELL: LINE=(D1, QF, D2, B, D2, QD, D2, B, D2)\nRING: LINE=(8*CELL)\n")
        os.makedirs(ed.DIAG, exist_ok=True)
        with open(os.path.join(ed.DIAG, "ss_pp.lte"), "w", encoding="utf-8", newline="\n") as f:
            f.write(lte)
        ele = ('&change_particle name="proton" &end\n'
               f'&run_setup lattice="ss_pp.lte", use_beamline="RING", p_central_mev={PC!r}, output="ss_pp.out", '
               'default_order=2 &end\n' f'&run_control n_passes={NP} &end\n&sdds_beam input="ss_pp_in.sdds" &end\n'
               '&track &end\n')
        Z = np.array([[0, 0, 0, 0, 0, 0], [1e-3, 0, 0, 0, 0, 0], [0, 2e-4, 1e-3, 0, 0, 0], [0, 0, 0, 0, 0, 1e-3],
                      [5e-4, -1e-4, 2e-4, 1e-4, 0, -2e-3]], float)
        ed.write_particles("ss_pp_in.sdds", ed.to_elegant(Z), pc=PC / pt.PROTON.mass_mev)
        ed.run("ss_pp.ele", ele)
        pce = ed.parameters("ss_pp.out", ["pCentral"])["pCentral"]          # масса протона elegant ≠ CODATA
        P = pt.Particle("proton-elegant", PC / pce, 1.0)
        ed.write_particles("ss_pp_in.sdds", ed.to_elegant(Z), pc=pce)
        ed.run("ss_pp.ele", ele)
        c = ed.columns("ss_pp.out", ["x", "xp", "y", "yp", "t", "p", "particleID"])
        o = np.argsort(c["particleID"])
        el = ed.from_elegant(np.stack([c["x"], c["xp"], c["y"], c["yp"], c["t"], c["p"] / pce - 1.0], 1)[o])
        lat = lt.from_lte(os.path.join(ed.DIAG, "ss_pp.lte"), energy_mev=PC, line="RING")
        r = rc.CppRing(machine=lat.machine(2952), design_mev=PC, nsl=40, backend="ext", particle=P,
                       start_before_first_m=1.0)
        self.addCleanup(r.close)
        ss = r.track(Z, NP)
        self.assertLess(float(np.max(np.abs(ss[:, :4] - el[:, :4]))), 1e-7)
        dts = ss[:, 4] - ss[0, 4]
        dte = (el[:, 4] - el[0, 4]) * 299792458.0
        self.assertGreater(abs(dts[3]), 1e-2)                                # время пролёта δ = 1e-3 видно
        self.assertLess(float(np.max(np.abs(dts - dte))), 1e-7)

    def test_rf_below_and_above_transition(self):
        """νs трекингом ≡ √(h|η|·|q|V·|cos φ|/(2πβ²E)); ниже перехода устойчива φ = 0°, выше — 180°."""
        from synchrotronsim import energy as en
        M = _pfodo(2953)
        ac = 0.21650
        for pc, ok in ((1500.0, 0.0), (6000.0, 180.0)):
            for ph in (0.0, 180.0):
                r = self._ring(M, pc, particle="proton", rf=dict(volt_mv=0.05, harmonic=4, phase_deg=ph))
                d = np.asarray(r.track_tbt([[0, 0, 0, 0, 0, 2e-5]], 3000))[0][:, 5]
                stable = bool(np.all(np.isfinite(d)) and np.max(np.abs(d)) < 1e-3)
                self.assertEqual(stable, ph == ok, (pc, ph))
                if stable:
                    f = np.abs(np.fft.rfft(d - d.mean(), 1 << 16))
                    nus = (int(np.argmax(f[1:])) + 1) / (1 << 16)
                    b, E = en.beta(pc, "proton"), en.total_energy(pc, "proton")
                    th = math.sqrt(4 * abs(en.slip_factor(ac, pc, "proton")) * 0.05 / (2 * math.pi * b * b * E))
                    self.assertAlmostEqual(nus / th, 1.0, delta=0.02)

    def test_radiation_scaling_and_charge(self):
        """СИ: потеря за оборот U0 ∝ r·m·β³γ⁴ (Лармор; r = q²·r_e·m_e/m, γ = E/m); удар ВЧ ∝ |q|."""
        from synchrotronsim import particles as pt
        M = _pfodo(2954)
        U = {}
        Q2 = pt.Particle("q2", 10 * pt.M_E_MEV, 2.0)                 # модельная: γ ≈ 391, r = 0,4·r_e
        for P in (pt.ELECTRON, pt.MUON, Q2):
            r = self._ring(M, 2000.0, particle=P, sr=True)
            d = r.track([[0, 0, 0, 0, 0, 0]], 1)[0][5]
            E0 = math.sqrt(2000.0 ** 2 + P.mass_mev ** 2)
            E1 = math.sqrt((2000.0 * (1 + d)) ** 2 + P.mass_mev ** 2)
            U[P.name] = E0 - E1
        g = lambda P: math.sqrt(2000.0 ** 2 + P.mass_mev ** 2) / P.mass_mev
        for P in (pt.MUON, Q2):
            b = lambda P: math.sqrt(1.0 - 1.0 / g(P) ** 2)
            # Лармор за оборот: U0 ∝ r·m·β³γ⁴ (r = q²·r_e·m_e/m)
            want = P.rad_scale * (g(P) / g(pt.ELECTRON)) ** 4 * (P.mass_mev / pt.M_E_MEV) * (b(P) / b(pt.ELECTRON)) ** 3
            # допуск: потеря электрона за оборот δ ≈ 1,9e-4, множитель (1+δ)² формулы СИ снижает её на ~2δ
            self.assertAlmostEqual(U[P.name] / U["electron"] / want, 1.0, delta=1e-3)
        dq = {}
        for q in (1.0, 2.0):
            r = self._ring(M, 2000.0, particle=pt.Particle("x", pt.M_P_MEV, q),
                           rf=dict(volt_mv=0.05, harmonic=4, phase_deg=90.0))
            dq[q] = r.track([[0, 0, 0, 0, 0, 0]], 1)[0][5]
        E0 = math.sqrt(2000.0 ** 2 + pt.M_P_MEV ** 2)
        for q in (1.0, 2.0):                                            # ΔE = |q|·V·sin 90° — δ из энергии точно
            self.assertAlmostEqual(dq[q], math.sqrt((E0 + q * 0.05) ** 2 - pt.M_P_MEV ** 2) / 2000.0 - 1.0,
                                   delta=1e-15)

    def test_matter_and_separator_particle(self):
        """Вещество: у протона экспонента тормозного — ошибка (нужен matter_dedx), dE/dx·t — точно;
        сепаратор: удар q·E — у позитрона противоположен электрону."""
        from synchrotronsim import lattice as lt, particles as pt
        foil = lt.Element("F", "matter", 0.0, params={"matter_X0": 0.089, "matter_t": 1e-4, "matter_scatter": 0.0})
        with self.assertRaises(Exception):
            self._ring(_pfodo(2955, extra={0: [foil, lt.Drift(1.0)]}), 2000.0, particle="proton")
        foil2 = lt.Element("F", "matter", 0.0, params={"matter_X0": 0.089, "matter_t": 1e-3, "matter_scatter": 0.0,
                                                        "matter_dedx": 400.0})
        r = self._ring(_pfodo(2956, extra={0: [foil2, lt.Drift(1.0)]}), 2000.0, particle="proton")
        d = np.asarray(r.track_elements([[0, 0, 0, 0, 0, 0]]))[0, 0, 5]
        E0 = math.sqrt(2000.0 ** 2 + pt.M_P_MEV ** 2)
        want = math.sqrt((E0 - 0.4) ** 2 - pt.M_P_MEV ** 2) / 2000.0 - 1.0
        self.assertAlmostEqual(d, want, delta=1e-15)
        sep = lt.Separator("S", 0.5, Ex=2.0)
        px = {}
        for P in (pt.ELECTRON, pt.POSITRON):
            r = self._ring(_pfodo(2957, extra={0: [sep, lt.Drift(0.5)]}), 2000.0, particle=P)
            px[P.name] = np.asarray(r.track_elements([[0, 0, 0, 0, 0, 0]]))[0, 0, 1]
        self.assertGreater(abs(px["electron"]), 1e-4)
        self.assertAlmostEqual(px["positron"], -px["electron"], delta=1e-15)


def _pa1_fodo(pc=1000.0, els=None):
    from synchrotronsim import lattice as lt
    cell = [lt.Drift(1.0), lt.Quad("QF", 0.3, 1.2), lt.Drift(0.5), lt.Bend("B", 1.5, 2 * math.pi / 16),
            lt.Drift(0.5), lt.Quad("QD", 0.3, -1.2), lt.Drift(0.5), lt.Bend("B", 1.5, 2 * math.pi / 16),
            lt.Drift(0.5)]
    return lt.Lattice("FODO", els or cell * 8, energy_mev=pc)


_PA1_LID = [3600]


def _pa1_ring(particle=None, pc=1000.0, rf=None, radiation=None, nsl=16, lat=None):
    import ring_cpp
    _PA1_LID[0] += 1
    lat = lat or _pa1_fodo(pc)
    return ring_cpp.CppRing(machine=lat.machine(_PA1_LID[0]), design_mev=pc, nsl=nsl, backend="ext", particle=particle,
                            start_before_first_m=0.5, rf=rf, radiation=radiation)


class TestParticleAnalytics(unittest.TestCase):

    def _r(self, *a, **kw):
        r = _pa1_ring(*a, **kw)
        self.addCleanup(r.close)
        return r

    # ---- 1. интегралы излучения
    def test_radiation_electron_formulas_unchanged(self):
        import ring_matrix as rm
        from synchrotronsim import energy as en
        r = self._r(None, pc=1000.0, rf=dict(volt_mv=0.5, harmonic=4, phase_deg=170.0))
        ri = rm.radiation_integrals(r)
        E = en.total_energy(1000.0)
        self.assertEqual(ri["U0"], rm.C_GAMMA * (E / 1e3) ** 4 * ri["I2"] / (2 * math.pi) * 1e3)
        g = en.gamma(1000.0)
        self.assertEqual(ri["ex0"], rm.C_Q * g ** 2 * ri["I5"] / (ri["Jx"] * ri["I2"]))
        self.assertEqual(ri["taux"], 2 * E * (r.circumference / rm.C_LIGHT) / (ri["Jx"] * ri["U0"]))
        self.assertEqual(ri["Jdelta"], 2.0 + ri["I4"] / ri["I2"])
        self.assertEqual(ri["particle"], "electron")

    def test_radiation_muon_scaling_tracking(self):
        import ring_matrix as rm
        from synchrotronsim import particles as pt, energy as en
        ue = rm.radiation_integrals(self._r(None, pc=1000.0))["U0"]
        um = rm.radiation_integrals(self._r("muon", pc=1000.0))["U0"]
        p = pt.MUON          # U0 ∝ q²·(m_e/m)⁴·E⁴·β³ при одном p0c
        pred = ue * (pt.M_E_MEV / p.mass_mev) ** 4 * (en.total_energy(1000, p) / en.total_energy(1000)) ** 4 \
            * en.beta(1000, p) ** 3
        self.assertAlmostEqual(um / pred, 1.0, delta=1e-12)
        r = self._r("muon", pc=20000.0, radiation="mean")       # потеря за оборот трекингом ядра
        ri = rm.radiation_integrals(r)
        d = r.track(np.zeros((1, 6)), 1)[0][5]
        dE = en.total_energy(20000.0, p) - en.total_energy(20000.0 * (1 + d), p)
        self.assertAlmostEqual(dE / ri["U0"], 1.0, delta=2e-5)
        self.assertAlmostEqual(ri["gamma_t"], 1 / math.sqrt(ri["alphac"]), delta=1e-12)

    def test_radiation_heavy_particle_vs_kernel_chao(self):
        """Частица с β0 < 1 и сильным СИ: τ — против матрицы оборота ядра, εx/σδ — против Чао (диффузия ISR)."""
        import ring_matrix as rm, ring_analysis as ra
        from synchrotronsim import particles as pt, energy as en
        X = pt.Particle("X", 1.0, -1e4)                         # β0 = 0,949 при p0c = 3 МэВ
        pc = 3.0
        u0 = rm.radiation_integrals(self._r(X, pc=pc))["U0"]
        V = 50.0 * u0 / 1e4
        ph = 180.0 - math.degrees(math.asin(u0 / (1e4 * V)))
        r = self._r(X, pc=pc, rf=dict(volt_mv=V, harmonic=4, phase_deg=ph), radiation="mean", nsl=64)
        ri = rm.radiation_integrals(r)
        o6 = ra.closed_orbit(r, dims=6)
        M, B = ra.isr_diffusion_matrix(r, o6)
        dm = ra.damping_from_matrix(M, r.circumference)
        S, em = ra.equilibrium_moments(M, B)
        T0 = r.circumference / (en.beta(pc, X) * 299792458.0)
        self.assertAlmostEqual(dm["y"]["tau_turns"] * T0 / ri["tauy"], 1.0, delta=1e-4)     # U0 и β0²E
        self.assertAlmostEqual(dm["x"]["tau_turns"] * T0 / ri["taux"], 1.0, delta=5e-3)     # срезы ядра
        self.assertAlmostEqual(dm["s"]["tau_turns"] * T0 / ri["taudelta"], 1.0, delta=3e-3)  # Js с 1/γ²
        self.assertAlmostEqual(em[0] / ri["ex0"], 1.0, delta=5e-3)
        self.assertAlmostEqual(math.sqrt(S[5, 5]) / ri["Sdelta0"], 1.0, delta=2e-3)
        self.assertAlmostEqual(dm["s"]["tune"] / ri["Qs"], 1.0, delta=2e-3)

    def test_radiation_muon_vs_madx(self):
        try:
            from cpymad.madx import Madx
        except ImportError:
            self.skipTest("нет cpymad")
        import ring_matrix as rm
        out = {}
        for part, ours, pc in (("posmuon", "antimuon", 20000.0), ("positron", "positron", 1000.0)):
            mad = Madx(stdout=False)
            self.addCleanup(mad.quit)
            mad.input(f"""qf: quadrupole, l=0.3, k1=1.2; qd: quadrupole, l=0.3, k1=-1.2;
b: sbend, l=1.5, angle={2 * math.pi / 16!r}; cav: rfcavity, l=0, volt=0.5, harmon=4, lag=0.5;
cell: sequence, l=6.6, refer=entry; qf, at=1.0; b, at=1.8; qd, at=3.8; b, at=4.6; endsequence;
ring: sequence, l=52.8, refer=entry; cav, at=0; cell, at=0; cell, at=6.6; cell, at=13.2; cell, at=19.8;
cell, at=26.4; cell, at=33.0; cell, at=39.6; cell, at=46.2; endsequence;
beam, particle={part}, pc={pc / 1e3!r}, radiate; use, sequence=ring; twiss, chrom; emit, deltap=0.0;""")
            t = mad.table.emitsumm
            ri = rm.radiation_integrals(self._r(ours, pc=pc))
            self.assertAlmostEqual(mad.table.summ.synch_5[0] / ri["I5"], 1.0, delta=1e-6)   # summ после emit
            out[ours] = (t.u0[0] * 1e3 / ri["U0"], t.ex[0] / ri["ex0"], t.sige[0] / ri["Sdelta0"])
        # U0: MAD-X — без β³ (у мюона 20 ГэВ 3(1 − β) = 4,2e-5), позитрон — бит в бит формулы
        self.assertAlmostEqual(out["antimuon"][0], 1.0, delta=6e-5)
        self.assertAlmostEqual(out["positron"][0], 1.0, delta=1e-5)
        # εx, σδ: emit MAD-X отличается от интегралов на этом кольце (ВЧ в дисперсии) одинаково для e⁺ и μ⁺
        self.assertAlmostEqual(out["antimuon"][1] / out["positron"][1], 1.0, delta=1e-3)
        self.assertAlmostEqual(out["antimuon"][2] / out["positron"][2], 1.0, delta=1e-3)

    # ---- 2. диффузия ISR электрона — прежняя
    def test_isr_scale_electron_and_particle(self):
        import ring_analysis as ra, matrix_tracker as mt
        from synchrotronsim import particles as pt
        r = self._r(None, pc=1000.0)
        g, k = ra._isr_scale(r)
        self.assertEqual(g, mt._design_gamma(1000.0)); self.assertEqual(k, mt._ISR_K)
        r = self._r("muon", pc=1000.0)
        g, k = ra._isr_scale(r)
        self.assertAlmostEqual(g, pt.MUON.gamma(1000.0), delta=1e-12)
        self.assertAlmostEqual(k / mt._ISR_K, pt.M_E_MEV / pt.M_MU_MEV, delta=1e-15)

    # ---- 4. яма ВЧ протона ниже и выше перехода
    def test_bucket_proton_below_above_transition(self):
        import ring_analysis as ra
        from synchrotronsim import particles as pt, energy as en, longitudinal as lg
        ac = float(ra.twiss(self._r("proton", pc=1000.0))["alphac"])
        self.assertAlmostEqual(en.gamma_t(ac), 2.149168, delta=1e-5)
        for pc, ph, below in ((1000.0, 0.0, True), (5000.0, 180.0, False)):
            r = self._r("proton", pc=pc, rf=dict(volt_mv=0.05, harmonic=4, phase_deg=ph))
            rn = self._r("proton", pc=pc)
            f = r.rf_frequency()
            b = lg.bucket(0.05, 0.0, pc, 4, ac, ph, f, f, particle="proton")
            self.assertEqual(b["below_transition"], below)
            self.assertAlmostEqual(b["phis_deg"], ph, delta=1e-9)
            tb = r.track_tbt([ra.closed_orbit(rn, delta=1e-5)], 3000)[0]
            z = (tb[:, 4] - tb[:, 4].mean()) / tb[:, 4].std() - 1j * (tb[:, 5] - tb[:, 5].mean()) / tb[:, 5].std()
            nu = float(ra.naff(z)[0][0]); nu = min(nu, 1 - nu)
            self.assertAlmostEqual(nu / b["nus"], 1.0, delta=1e-3)
            crf = r.rf_circumference()
            for k, inside in ((0.97, True), (1.03, False)):              # сепаратриса по δ в φs
                tb = r.track_tbt([ra.closed_orbit(rn, delta=k * b["delta_max"])], 4000)[0]
                dphi = np.max(np.abs(ph + 360.0 * 4 * tb[:, 4] / crf - b["phis_deg"]))
                self.assertEqual(bool(dphi < 180.0), inside)
            d = lg.derived(dict(b), r.circumference)
            self.assertAlmostEqual(d["E_t_mev"], pt.PROTON.mass_mev * en.gamma_t(ac), delta=1e-9)
            self.assertAlmostEqual(d["f_rev_hz"], en.beta(pc, "proton") * 299792458.0 / r.circumference, delta=1e-6)
            self.assertEqual(lg.format_param("particle", d), "proton")

    def test_bucket_electron_unchanged(self):
        from synchrotronsim import longitudinal as lg, energy as en
        b = lg.bucket(8.0, 2.0, 6000.0, 1296, 1e-4, 165.0, 5e8, 5e8)
        g = en.gamma(6000.0)
        eta = 1e-4 - 1 / g ** 2
        self.assertEqual(b["nus"], math.sqrt(-1296 * eta * 8.0 * math.cos(math.radians(b["phis_deg"]))
                                             / (2 * math.pi * en.beta2E(6000.0))))
        self.assertEqual(b["particle"], "electron")

    # ---- 7. η1 против времени пролёта
    def test_slip_factor_eta1_tracking(self):
        import ring_analysis as ra, ring_map as rmap
        from synchrotronsim import energy as en
        for pc in (1000.0, 5000.0):
            r = self._r("proton", pc=pc)
            sf = rmap.RingMap(r, order=3).slip_factor()
            b0 = en.beta(pc, "proton")
            T = {d: r.track([ra.closed_orbit(r, delta=d)])[0][4] * b0 / r.circumference for d in (0.0, -1e-3, 1e-3)}
            odd = 0.5 * (T[1e-3] - T[-1e-3]); even = 0.5 * (T[1e-3] + T[-1e-3]) - T[0.0]
            self.assertAlmostEqual(odd / (sf["eta0"] * 1e-3), 1.0, delta=1e-5)
            self.assertAlmostEqual(even / (sf["eta1"] * 1e-6), 1.0, delta=1e-3)
            self.assertEqual(sf["below_transition"], pc < en.transition_pc(sf["alphac"], "proton"))

    # ---- 3. сепаратор и вещество
    def test_esep_matter_particle(self):
        import ring_matrix as rm, ring_map as rmap, lens_field as lf
        from synchrotronsim import lattice as lt
        z = [1e-3, 2e-4, -5e-4, 1e-4, 0.0, 2e-3]
        self.assertEqual(lf.esep_track(z, 3.0, 1.0, 1.0, 1000.0),
                         lf.esep_track(z, 3.0, 1.0, 1.0, 1000.0, mass_mev=lf.MC2_MEV, charge=-1.0))
        lat = _pa1_fodo(1000.0)
        els = list(lat.elements) if hasattr(lat, "elements") else None
        cell = [lt.Drift(1.0), lt.Quad("QF", 0.3, 1.2), lt.Drift(0.5), lt.Bend("B", 1.5, 2 * math.pi / 16),
                lt.Drift(0.5), lt.Quad("QD", 0.3, -1.2), lt.Drift(0.5), lt.Bend("B", 1.5, 2 * math.pi / 16),
                lt.Drift(0.5)]
        els = cell * 8
        els[0] = lt.Separator("ES", 1.0, Ex=3.0, Ey=1.0)
        els[2] = lt.Element("MT", "matter", 0.5, params={"matter_X0": 0.1, "matter_dedx": 5.0,
                                                        "matter_scatter": 0.0})
        for name in ("proton", "antiproton"):
            r = self._r(name, pc=1000.0, lat=_pa1_fodo(1000.0, els))
            lm = rm.line_matrices(r)
            js = r.kinds.index("esep"); jm = r.kinds.index("matter")
            st = [np.zeros(6), np.array([0, 0, 0, 0, 0, 1e-6]), np.array([0, 0, 0, 0, 0, -1e-6])]
            el = r.track_elements(st)
            for j in (js, jm):                                          # строка j — выход элемента j
                np.testing.assert_allclose(lm["C"][j][[0, 1, 2, 3, 5]], el[0][j][[0, 1, 2, 3, 5]], atol=1e-7)
            dP = (el[1][jm][5] - el[2][jm][5]) / 2e-6                  # dδ_out/dδ_in ионизационной потери
            self.assertAlmostEqual(rm.element_matrix(r.mags[jm], **rm._particle_kw(r))[1][5, 5] / dP, 1.0, delta=1e-6)
            mp = rmap.RingMap(r, order=3); da = mp.da
            for j in (js, jm):                                          # ряды ≡ матрица
                ser = mp.element(da.identity(), r.mags[j])
                Ce, Re = rm.element_matrix(r.mags[j], **rm._particle_kw(r))
                np.testing.assert_allclose([s[0] for s in ser], Ce, atol=1e-14)
                Rs = np.array([[da.coef(ser[i], np.eye(6, dtype=int)[k]) for k in (0, 1, 2, 3, 5)] for i in range(6)])
                np.testing.assert_allclose(Rs, Re[:, [0, 1, 2, 3, 5]], atol=1e-8)

    def test_matter_exponent_only_for_electrons(self):
        import ring_matrix as rm
        from synchrotronsim import particles as pt

        class M:
            matter_f = 0.9; params = {}; kind = "matter"; Leff = 0.1
        self.assertEqual(rm.matter_momentum(M(), None, 1000.0), ("exp", 0.9))
        self.assertEqual(rm.matter_momentum(M(), pt.POSITRON, 1000.0), ("exp", 0.9))
        with self.assertRaises(ValueError):
            rm.matter_momentum(M(), pt.PROTON, 1000.0)

    # ---- 5. IBS, Тушек, двойная ВЧ
    def test_ibs_touschek_particle_scaling(self):
        from synchrotronsim import ibs, particles as pt, energy as en
        import touschek as tk
        r = self._r(None, pc=1000.0)
        opt = ibs.optics(r)
        P = pt.PROTON
        ex, ey, sp, ss, N = 1e-8, 1e-9, 1e-3, 0.01, 1e10
        g = en.gamma(1000.0)
        pcp = P.mass_mev * math.sqrt(g * g - 1)                         # тот же γ
        k2 = (P.classical_radius / pt.R_E_M) ** 2
        for model in (ibs.bm_rates, ibs.nagaitsev_rates):
            e_ = np.array(model(opt, ex, ey, sp, ss, N, 1000.0, clog=10.0)[:3])
            p_ = np.array(model(opt, ex, ey, sp, ss, N, pcp, clog=10.0, particle=P)[:3])
            np.testing.assert_allclose(p_ / e_, k2, rtol=1e-9)
        for pc in (300.0, 5000.0):                                      # Б–М ≡ Нагайцев у протона при γ ≈ 1
            bm = np.array(ibs.bm_rates(opt, ex, ey, sp, ss, N, pc, particle=P, n_lambda=1200))
            na = np.array(ibs.nagaitsev_rates(opt, ex, ey, sp, ss, N, pc, particle=P))
            np.testing.assert_allclose(bm, na, rtol=1e-7)
        dl = np.mean(ibs.coulomb_log(opt, ex, ey, sp, pcp, particle=P) - ibs.coulomb_log(opt, ex, ey, sp, 1000.0))
        self.assertAlmostEqual(dl, math.log(P.mass_mev / pt.M_E_MEV), delta=1e-6)     # ƛ ∝ 1/m
        self.assertAlmostEqual(ibs.bunch_population(1.0, 52.8, particle=P, energy_mev=1000.0)
                               / ibs.bunch_population(1.0, 52.8), 1 / en.beta(1000.0, P), delta=1e-12)
        tw = {k: opt[k][:12] for k in ("betax", "alphax", "etax", "etaxp", "betay", "alphay", "etay", "etayp")}
        Re, _ = tk.local_rates(tw, tk.beam(1000.0, ex, ey, sp, ss, N), 0.01, 0.01)
        Rp, _ = tk.local_rates(tw, tk.beam(pcp, ex, ey, sp, ss, N, particle=P), 0.01, 0.01)
        np.testing.assert_allclose(Rp / Re, k2, rtol=1e-12)
        self.assertNotIn("r", tk.beam(1000.0, ex, ey, sp, ss, N))       # словарь электрона — прежний

    def test_dualrf_and_acceptance_proton(self):
        from synchrotronsim import dualrf as dr, longitudinal as lg
        import touschek as tk
        for pc in (1000.0, 5000.0):
            m = dr.DoubleRF(E_mev=pc, U0_mev=0.0, alphac=0.2165, circumference=52.8, h=4, V1_mv=0.05,
                            sigma_delta=1e-4, particle="proton")
            s = m.solve(span=0.6)
            b = lg.bucket(0.05, 0.0, pc, 4, 0.2165, math.degrees(m.phi1), m.frf, m.frf, particle="proton")
            self.assertEqual(m.eta < 0, pc == 1000.0)
            self.assertAlmostEqual(s["nus0"] / b["nus"], 1.0, delta=1e-9)
            self.assertAlmostEqual(s["delta_acc"] / b["delta_max"], 1.0, delta=1e-5)
            self.assertAlmostEqual(s["sigma_t"] / s["sigma_t0"], 1.0, delta=2e-3)      # малый сгусток — гаусс
            self.assertAlmostEqual(tk.rf_acceptance(0.05, 0.0, 0.2165, 4, pc, particle="proton") / b["delta_max"],
                                   1.0, delta=1e-9)

    # ---- 6. паспорт
    def test_passport_particle_transition(self):
        from synchrotronsim import passport as pp, energy as en
        _PA1_LID[0] += 1
        d = pp.passport(_pa1_fodo(1000.0).machine(_PA1_LID[0]), particle="proton")
        tr = d["transition"]
        self.assertEqual(d["particle"]["name"], "proton")
        self.assertTrue(tr["below"])
        self.assertAlmostEqual(tr["gamma_t"], 2.149168, delta=1e-5)
        self.assertAlmostEqual(tr["pc_t_mev"], en.transition_pc(tr["alphac"], "proton"), delta=1e-9)
        self.assertAlmostEqual(tr["eta1"], tr["alpha1"] - tr["eta0"] / tr["gamma"] ** 2
                               + 1.5 * (1 - 1 / tr["gamma"] ** 2) / tr["gamma"] ** 2, delta=1e-12)
        self.assertIn("критическая энергия", pp._transition_html(d))


def _pa2_fodo_machine(lid=941, sc=False):
    import ramp_check as rk
    from synchrotronsim import lenses as ls
    lat = rk.fodo_proton()
    if sc:
        lat = ls.with_space_charge_slots(lat, max_ds=0.25)
    return lat.machine(lid)


def _pa2_ring(M, pc, particle="proton", rf=None, radiation="off"):
    import ring_cpp as rc
    return rc.CppRing(machine=M, design_mev=pc, nsl=16, backend="ext", particle=particle, start_before_first_m=1.0,
                      apertures=None, radiation=radiation, rf=rf)


class TestA2Ramp(unittest.TestCase):
    def test_scaling_particle_and_branch(self):
        """RingScaling по частице кольца: γₜ ≈ 2,149, p0c перехода ≈ 1785 МэВ; ветвь фазы программы по знаку η:
        ниже перехода asin, выше 180° − asin; без скачка — ветвь старта; числовая фаза со скачком — 180° − φ."""
        from synchrotronsim import ramp as rp
        r = _pa2_ring(_pa2_fodo_machine(), 1500.0, rf=dict(volt_mv=0.2, harmonic=8, phase_deg=0.0))
        try:
            sc = rp.RingScaling.from_ring(r)
        finally:
            r.close()
        self.assertAlmostEqual(sc.alphac, 0.2165, places=4)
        self.assertAlmostEqual(float(sc.gamma_t), 2.149, places=3)
        self.assertAlmostEqual(float(sc.pc_t), 1785.0, delta=1.0)
        self.assertGreater(sc.alpha1, 0.1)                     # ring_map: α1 ≈ 0,1575
        self.assertTrue(sc.follow_beta)
        self.assertAlmostEqual(sc.T(1500.0), 52.8 / (1500.0 / math.hypot(1500.0, 938.27208816) * 299792458.0),
                               delta=1e-18)
        U = 0.05
        rf = rp.RfProgram(volt=0.2)
        rf.begin(1500.0, sc)
        self.assertAlmostEqual(rf.phase_deg(0.2, U, 1500.0, sc), math.degrees(math.asin(0.25)), places=12)
        self.assertAlmostEqual(rf.phase_deg(0.2, U, 2000.0, sc), 180 - math.degrees(math.asin(0.25)), places=12)
        nj = rp.RfProgram(volt=0.2, transition_jump=False).begin(1500.0, sc)
        self.assertAlmostEqual(nj.phase_deg(0.2, U, 2000.0, sc), math.degrees(math.asin(0.25)), places=12)
        fx = rp.RfProgram(volt=0.2, phase=20.0).begin(1500.0, sc)
        self.assertEqual(fx.phase_deg(0.2, U, 1600.0, sc), 20.0)
        self.assertEqual(fx.phase_deg(0.2, U, 2000.0, sc), 160.0)
        self.assertTrue(rp.stable_branch(sc, 1500.0, 20.0) and not rp.stable_branch(sc, 2000.0, 20.0))
        # электронный путь без scal — прежняя ветвь (выше перехода)
        self.assertEqual(rp.RfProgram(volt=2.0).phase_deg(2.0, 0.5), 180.0 - math.degrees(math.asin(0.25)))
        # ν_s и сепаратриса — по |η| по обе стороны
        self.assertTrue(float(sc.nu_s(1500.0, 0.2, 0.0)) > 0 and float(sc.nu_s(2200.0, 0.2, 0.0)) > 0)
        self.assertTrue(math.isfinite(float(sc.delta_max(1500.0, 0.2, 0.05))))

    def test_universal_transition_constants(self):
        """Универсальная задача φ′ = x·w, w′ = ±φ: эмиттанс сохраняется (PW − R² = 1), у перехода σφ² = 0,8418·ε_u,
        σw² = 1,5838·ε_u, ⟨φw⟩ = ε_u/√3; со скачком — симметрично (сгусток выходит согласованным), без — рост
        ~exp((4/3)x^{3/2})."""
        import numpy as np
        from synchrotronsim import ramp as rp
        C0, D0, R0 = rp.transition_constants()
        self.assertAlmostEqual(C0, 0.8418, delta=3e-4)
        self.assertAlmostEqual(D0, 1.5838, delta=3e-4)
        self.assertAlmostEqual(R0, 1 / math.sqrt(3), delta=3e-4)
        x = np.array([-3.0, -1.0, 0.0, 1.0, 3.0])
        P, R, W = rp.transition_moments(x, True)
        np.testing.assert_allclose(P * W - R * R, 1.0, atol=1e-8)
        np.testing.assert_allclose(P[3:], P[:2][::-1], rtol=1e-6)
        P2, _, _ = rp.transition_moments(np.array([3.0]), False)
        self.assertGreater(P2[0], 1000.0)

    def test_proton_adiabatic_invariant_and_nus(self):
        """Протон, подъём далеко от перехода (1000 → 1300 МэВ/c, γ < γₜ): продольный эмиттанс выборки ∝ 1/(β·p)
        (∮ΔE·dt; не 1/p), как огибающая (A = β·E·εz/c); ν_s трекингом при неподвижной энергии ≡ RingScaling.nu_s
        (η < 0, фаза на подъёме)."""
        import numpy as np
        import ring_analysis as ra
        from synchrotronsim import ramp as rp, beam as bm, chain as cx, energy as en
        pc0, pc1, V, h = 1000.0, 1300.0, 0.2, 8
        r = _pa2_ring(_pa2_fodo_machine(942), pc0, rf=dict(volt_mv=V, harmonic=h, phase_deg=0.0))
        try:
            sc = rp.RingScaling.from_ring(r)
            # ν_s: малая амплитуда по z, стационарная корзина (U = 0, φ = 0 — ниже перехода)
            z = np.zeros((1, 6)); z[0, 4] = 1e-3
            zs = []
            for _ in range(1024):
                z = r.track(z, 1); zs.append(z[0, 4])
            nus = ra.naff(np.asarray(zs) - np.mean(zs), 1)[0][0]
            self.assertAlmostEqual(abs(nus), float(sc.nu_s(pc0, V, 0.0)), delta=2e-3 * float(sc.nu_s(pc0, V, 0.0)))
            tw = cx.ring_twiss(r)
            prog = rp.EnergyProgram.cosine(pc0, pc1, 5000 * 0.5 * (sc.T(pc0) + sc.T(pc1)))
            nus0 = float(sc.nu_s(pc0, V, 0.0))
            sz0 = abs(float(sc.eta(pc0))) * 3e-4 * sc.T(pc0) * rp.C_LIGHT / (2 * math.pi * nus0)
            Z0 = bm.twiss_gaussian(64, tw, 1e-7, 1e-7, 3e-4, sz0, None, 5)
            _, rec = rp.track_ramp(r, prog, Z0, rf=rp.RfProgram(volt=V), record_every=100, scal=sc)
        finally:
            r.close()
        ratio = rec["eps"][-1, 2] / rec["eps"][0, 2]
        want = en.beta(pc0, "proton") * pc0 / (en.beta(pc1, "proton") * pc1)
        self.assertAlmostEqual(ratio, want, delta=0.02 * want)         # нелинейность корзины у 64 частиц ~1 %
        self.assertGreater(abs(ratio - pc0 / pc1), 0.05)          # 1/p отличим
        self.assertAlmostEqual(rec["t"][-1], prog.duration, delta=sc.T(pc1))   # время — по оборотам C/(β0·c)
        env = rp.envelope(sc, prog, rp.RfProgram(volt=V), 1e-7, 1e-7, None, eps_z0=rec["eps"][0, 2],
                          radiation=False, n_out=5)
        e_env = env["sigma_delta"][-1] * env["sigma_z"][-1]
        self.assertAlmostEqual(e_env / rec["eps"][0, 2], want, delta=1e-3 * want)

    def test_transition_crossing_proton(self):
        """Протон через γₜ (FODO, 1500 → 2200 МэВ/c): со скачком фазы φs → π − φs сгусток проходит (весь в корзине,
        εz ~ сохраняется), длина и разброс у перехода — по неадиабатической теории (±15 %); без скачка — распад
        (εz ×>20, в корзине < 5 %)."""
        import ramp_check as rk
        out = rk.transition(n=64, turns=4000, volt=0.4, h=8, save_out=False)
        j, nj = out["cases"]["jump"], out["cases"]["no_jump"]
        self.assertGreater(j["in_bucket_ref"], 0.95)
        self.assertLess(j["eps_z_growth"], 1.0)                  # адиабатическое ∝ 1/(βp) ≈ 0,63 плюс рост на переходе
        th = j["theory"]
        self.assertAlmostEqual(j["sigma_z_min_window"] / th["sigma_z"], 1.0, delta=0.15)
        self.assertAlmostEqual(j["sigma_delta_max_window"] / th["sigma_delta"], 1.0, delta=0.15)
        self.assertGreater(nj["eps_z_growth"], 20.0)
        self.assertLess(nj["in_bucket_ref"], 0.05)
        self.assertAlmostEqual(th["pc_t"], 1784.92, delta=0.5)

    def test_transition_crossing_errors(self):
        """Программа не проходит переход / кольцо без перехода — понятные ValueError."""
        from synchrotronsim import ramp as rp
        sc = rp.RingScaling([1.0, 1.0, 1.0, 0.0, 1.0], 0.2165, 52.8, 8, 2e-7, particle="proton")
        with self.assertRaises(ValueError):
            rp.transition_crossing(sc, rp.EnergyProgram.linear(1000.0, 1200.0, 1e-3), rp.RfProgram(volt=0.2))
        sc2 = rp.RingScaling([1.0, 1.0, 1.0, 0.0, 1.0], -0.01, 52.8, 8, 2e-7, particle="proton")
        with self.assertRaises(ValueError):
            rp.transition_crossing(sc2, rp.EnergyProgram.linear(1000.0, 3000.0, 1e-3), rp.RfProgram(volt=0.2))


class TestA2Spin(unittest.TestCase):
    def test_spin_tune_G_gamma(self):
        """Плоское FODO: ν (матрица спина за оборот) и угол трекинга горизонтального спина ≡ Gγ частицы — протон
        (G = 1,79), дейтрон (G < 0), гелион (q = 2, G < 0); электрон — прежняя aγ (A_E)."""
        import numpy as np
        import ring_analysis as ra
        from synchrotronsim import spin as sp
        M = _pa2_fodo_machine(943)
        for name, pc in (("proton", 1500.0), ("deuteron", 2000.0), ("helion", 3000.0), ("electron", 1500.0)):
            r = _pa2_ring(M, pc, name)
            try:
                s = sp.SpinRing(r)
                co = np.asarray(ra.closed_orbit(r, dims=4), float)
                b = s.closed_orbit_spin(co)
                ag = sp.agamma(pc, name)
                self.assertAlmostEqual(b["nu"], ag, delta=1e-12, msg=name)
                S = s.to_global(np.array([[1.0, 0.0, 0.0]]))[None]
                _, S = s.turn(co[None], S)
                loc = s.to_local(S[0, 0])
                d = math.atan2(loc[2], loc[0]) - 2 * math.pi * ag
                self.assertAlmostEqual((d + math.pi) % (2 * math.pi) - math.pi, 0.0, delta=1e-12, msg=name)
            finally:
                r.close()
        self.assertEqual(sp.agamma(1500.0, "electron"), sp.agamma(1500.0))
        self.assertLess(sp.agamma(2000.0, "deuteron"), 0.0)
        self.assertAlmostEqual(sp.energy_of_spin_tune(sp.agamma(3000.0, "proton"), "proton"), 3000.0, places=8)
        self.assertTrue(sp.is_lepton("muon") and sp.is_lepton("e+") and not sp.is_lepton("proton"))
        # Фруассар–Стора: α по Gγ частицы
        a = sp.fs_crossing_rate("proton", 1.0, 3000.0)
        self.assertAlmostEqual(a, 1.79284734463 * (3000 / math.hypot(3000, 938.27208816)) / 938.27208816
                               / (2 * math.pi), delta=1e-15)

    def test_polarization_hadron_vs_lepton(self):
        """Соколов–Тернов: у протона τ = ∞, P = nan (lepton=False); у мюона при том же γ, что у электрона, τ_ST
        больше ровно в (m_μ/m_e)² (c_ST ∝ r·ħ/m)."""
        import numpy as np
        import ring_analysis as ra
        from synchrotronsim import spin as sp, particles as pt
        M = _pa2_fodo_machine(944)
        res = {}
        g = 10.0
        for name, m in (("electron", pt.M_E_MEV), ("muon", pt.M_MU_MEV), ("proton", pt.M_P_MEV)):
            pc = m * math.sqrt(g * g - 1)
            r = _pa2_ring(M, pc, name, rf=dict(volt_mv=0.2 * pc / 1000, harmonic=8, phase_deg=180.0))
            try:
                s = sp.SpinRing(r)
                co = np.asarray(ra.closed_orbit(r, dims=6), float)
                res[name] = s.polarization(co=co)
            finally:
                r.close()
        self.assertTrue(math.isinf(res["proton"]["tau_ST"]) and math.isnan(res["proton"]["P_DK"]))
        self.assertFalse(res["proton"]["lepton"])
        self.assertAlmostEqual(res["muon"]["tau_ST"] / res["electron"]["tau_ST"], (pt.M_MU_MEV / pt.M_E_MEV) ** 2,
                               delta=1e-9 * (pt.M_MU_MEV / pt.M_E_MEV) ** 2)


class TestA2Lenses(unittest.TestCase):
    def test_space_charge_laslett_tracking(self):
        """Пространственный заряд протонов (500 МэВ/c, FODO с линзами SC_LENS через 0,25 м): сдвиг тюна трекингом ядра
        ≡ сумме tune_shift по линзам = формуле Ласлетта для эллиптического пучка (±1,5 %); у круглого пучка
        laslett_tune_shift — та же формула."""
        import numpy as np
        import ring_analysis as ra
        from synchrotronsim import lenses as ls
        N, sz, ex, ey, pc = 5e9, 1.0, 5e-6, 5e-6, 500.0
        r = _pa2_ring(_pa2_fodo_machine(945, sc=True), pc)
        try:
            tw0 = ra.twiss(r)

            def tune(n=512):
                z = np.zeros((1, 6)); z[0, 0] = 1e-6; z[0, 2] = 1e-6
                B = []
                for _ in range(n):
                    z = r.track(z, 1); B.append(z[0].copy())
                B = np.array(B)
                return (ra.naff(B[:, 0] - 1j * B[:, 1] * tw0["betax"][-1], 1)[0][0] % 1,
                        ra.naff(B[:, 2] - 1j * B[:, 3] * tw0["betay"][-1], 1)[0][0] % 1)
            t0 = tune()
            p = ls.set_space_charge(r, N, sz, ex, ey)
            t1 = tune()
        finally:
            r.close()
        js = sorted(p)
        sx = sum(ls.tune_shift(p[j]["lens_K"], tw0["betax"][j], tw0["betay"][j], p[j]["lens_sx"], p[j]["lens_sy"])[0]
                 for j in js)
        sy = sum(ls.tune_shift(p[j]["lens_K"], tw0["betax"][j], tw0["betay"][j], p[j]["lens_sx"], p[j]["lens_sy"])[1]
                 for j in js)
        self.assertAlmostEqual((t1[0] - t0[0]) / sx, 1.0, delta=0.015)
        self.assertAlmostEqual((t1[1] - t0[1]) / sy, 1.0, delta=0.015)
        # круглый пучок постоянных размеров: Σ по кольцу tune_shift ≡ Ласлетт
        C = 52.8
        K = ls.space_charge_K(N, sz, C, pc, particle="proton")
        sig = math.sqrt(ex * 10.0)
        self.assertAlmostEqual(ls.tune_shift(K, 10.0, 10.0, sig, sig)[0],
                               ls.laslett_tune_shift(N, C, sz, ex, pc, particle="proton"), delta=1e-15)

    def test_beam_beam_and_electron_lens_particles(self):
        """Встречный пучок протон–протон (LHC: N = 1,15·10¹¹, εn = 3,75 мкм, 7 ТэВ): ξ = N·r_p/(4π·εn) ≈ 0,0037;
        электронная линза на протонах фокусирует (K > 0), на электронах — расталкивает; электрон бит в бит."""
        from synchrotronsim import lenses as ls, particles as pt
        pc = 7e6
        g = math.hypot(pc, pt.M_P_MEV) / pt.M_P_MEV
        en_ = 3.75e-6
        bstar = 0.55
        sig = math.sqrt(en_ / math.sqrt(g * g - 1) * bstar)
        K = ls.beam_beam_K(1.15e11, pc, particle="proton", opposing_particle="proton")
        xi = ls.tune_shift(K, bstar, bstar, sig, sig)[0]
        self.assertAlmostEqual(xi, -1.15e11 * pt.PROTON.classical_radius / (4 * math.pi * en_), delta=1e-6)
        self.assertAlmostEqual(abs(xi), 0.0037, delta=1e-4)        # p–p отталкиваются (одинаковые заряды) — ξ < 0
        self.assertGreater(ls.electron_lens_K(1.0, 2.0, 5.0, 980e3, particle="proton"), 0.0)
        self.assertLess(ls.electron_lens_K(1.0, 2.0, 5.0, 3000.0), 0.0)
        self.assertEqual(ls.beam_beam_K(1e11, 3000.0, particle="electron"), ls.beam_beam_K(1e11, 3000.0))
        self.assertEqual(ls.space_charge_K(1e10, 0.01, 0.5, 300.0, particle=pt.ELECTRON),
                         ls.space_charge_K(1e10, 0.01, 0.5, 300.0))


class TestA2Collective(unittest.TestCase):
    def test_lumped_ring_proton_below_transition(self):
        """LumpedRing протона ниже перехода: фаза на подъёме синуса, T0 = C/(βc), ν_s трекингом сосредоточенной карты
        ≡ nu_s() (|η|, |q|V/(β²E)) ≡ ramp.RingScaling.nu_s; гелий (q = 2) — ν_s ∝ √|q|."""
        import numpy as np
        import ring_analysis as ra
        from synchrotronsim import collective as co, energy as en, ramp as rp
        pc = 1500.0
        E = en.total_energy(pc, "proton") * 1e6
        eta = 0.2165 - 1 / en.gamma(pc, "proton") ** 2
        out = {}
        for name in ("proton", "helion"):
            E_ = en.total_energy(pc, name) * 1e6
            lr = co.LumpedRing(E=E_, C=52.8, h=8, alphac=0.2165, U0=0.0,
                               rf=[(2e5, 1, co.LumpedRing.phase_for(2e5, 0.0, -1.0))], particle=name)
            self.assertLess(lr.eta, 0)
            fill = np.zeros(8); fill[0] = 1e-12
            b = co.Beam(lr, fill, n_macro=1, rigid=True)
            b.tau[:] = 1e-10
            tr = co.Tracker(lr, b, None, radiation=False, transverse=False)
            taus = []
            for _ in range(1024):
                tr.step(); taus.append(b.tau[0])
            out[name] = (abs(ra.naff(np.array(taus), 1)[0][0]), lr.nu_s())
            self.assertAlmostEqual(out[name][0], out[name][1], delta=2e-3 * out[name][1])
        self.assertAlmostEqual(lr.T0 if False else co.LumpedRing(E=E, C=52.8, h=8, alphac=0.2165, U0=0.0,
                                                                 particle="proton").T0,
                               52.8 / (en.beta(pc, "proton") * 299792458.0), delta=1e-20)
        sc = rp.RingScaling([1, 1, 1, 0, 1], 0.2165, 52.8, 8, 0.0, particle="proton")
        self.assertAlmostEqual(out["proton"][1], float(sc.nu_s(pc, 0.2, 0.0)), delta=1e-9)
        self.assertAlmostEqual(eta, sc.eta(pc), delta=1e-15)

    def test_ions_sign_and_thresholds(self):
        """FBII: положительный пучок (протоны, позитроны) — ValueError (ионы выталкиваются, e-cloud не моделируется);
        антипротоны — работают. Буссар/TMCI: E → β²E/|q|; по умолчанию — электронная арифметика."""
        import numpy as np
        from synchrotronsim import collective as co, ions as io_, impedance as im, energy as en
        pts = [dict(s=0.0, betax=10.0, betay=5.0, alphax=0.0, alphay=0.0, psix=0.0, psiy=0.0, etax=0.0)]
        fill = np.zeros(8); fill[:4] = 1e-9
        for name in ("proton", "positron"):
            lr = co.LumpedRing(E=3e9, C=52.8, h=8, alphac=0.2, U0=0.0, eps_x=1e-7, eps_y=1e-9, particle=name)
            with self.assertRaises(ValueError):
                io_.IonRing(lr, pts, fill, eps=(1e-7, 1e-9), backend="py")
        lr = co.LumpedRing(E=3e9, C=52.8, h=8, alphac=0.2, U0=0.0, particle="antiproton")
        ir = io_.IonRing(lr, pts, fill, eps=(1e-6, 1e-7), n_macro=2, backend="py")
        ir.step()
        self.assertGreater(ir.ions_total(), 0.0)
        b2 = en.beta(1500.0, "proton") ** 2
        self.assertAlmostEqual(im.boussard_threshold(1.0, 0.05, 1e9, 1e-3, 1e-9, 1e-6, beta=math.sqrt(b2), charge=2.0)
                               / im.boussard_threshold(1.0, 0.05, 1e9, 1e-3, 1e-9, 1e-6), b2 / 2, delta=1e-12)
        self.assertAlmostEqual(im.tmci_threshold(1e15, 10.0, 0.005, 1e9, 1e-6, beta=0.5, charge=1.0)
                               / im.tmci_threshold(1e15, 10.0, 0.005, 1e9, 1e-6), 0.25, delta=1e-12)

    def test_beamloading_proton(self):
        """MultiBunch протона ниже перехода (идеальная ВЧ на подъёме синуса): T0 = C/(βc), центроид колеблется с ν_s
        = √(|η|·|q|·V·ω·T0·cos φ/(β²E))/(2π)."""
        import numpy as np
        import ring_analysis as ra
        from synchrotronsim import beamloading as bl, energy as en
        pc = 1500.0
        E = en.total_energy(pc, "proton") * 1e6
        V = 2e5
        mb = bl.MultiBunch(E, 0.0, 0.2165, 52.8, 8, np.r_[1e-12, np.zeros(7)], [], ideal=dict(V=V, phi=0.0),
                           tau0=1e-10, particle="proton")
        taus = []
        for _ in range(1024):
            mb.step(); taus.append(mb.tau[0])
        nu = ra.naff(np.array(taus), 1)[0][0] % 1
        nu = min(nu, 1.0 - nu)                               # вещественный сигнал: ±ν
        want = math.sqrt(abs(mb.eta) * V * mb.w * mb.T0 / mb.bE) / (2 * math.pi)
        self.assertAlmostEqual(nu, want, delta=2e-3 * want)
        self.assertAlmostEqual(mb.T0, 52.8 / (en.beta(pc, "proton") * 299792458.0), delta=1e-20)


class TestA2Chain(unittest.TestCase):
    def test_chain_particle(self):
        """Цепочка: частица одна — источник берёт частицу кольца; кольцо другой частицы — ValueError; время звена —
        по оборотам C/(β0c); перевод энергии — по p0c."""
        import numpy as np
        from synchrotronsim import chain as cx, particles as pt
        M = _pa2_fodo_machine(946)
        r = _pa2_ring(M, 1500.0)
        try:
            tw = cx.ring_twiss(r)
            src = cx.Source.twiss("src", 8, 1490.0, tw, 1e-7, 1e-7, 1e-4, 1e-2)
            res = cx.Complex([src, cx.Transfer("t", energy_mev=1500.0), cx.RingStage("p", r, turns=5)]).run()
            self.assertEqual(res.beam.particle, pt.PROTON)
            self.assertAlmostEqual(res.beam.t_s, 5 * 52.8 / (r.beta(0.0) * 299792458.0), delta=1e-18)
            self.assertEqual(res.stages[1]["E_mev"], 1500.0)
            src_e = cx.Source.twiss("e", 8, 1500.0, tw, 1e-7, 1e-7, 0.0, 0.0, particle="electron")
            with self.assertRaises(ValueError):
                cx.Complex([src_e, cx.RingStage("p", r, turns=1)]).run()
        finally:
            r.close()


def _fodo_particle(pc=1500.0, particle=None, rf=(1.0, 10)):
    """Протонное кольцо брифа: 8×[Drift 1, QF 0,3 (k1 1,2), Drift 0,5, B 1,5 (2π/16), Drift 0,5, QD, Drift 0,5, B,
    Drift 0,5] — γₜ ≈ 2,149: при p0c = 1500 МэВ протон ниже перехода, при 6000 — выше."""
    from synchrotronsim import lattice as lt
    cell = [lt.Drift(1.0), lt.Quad("QF", 0.3, 1.2), lt.Drift(0.5), lt.Bend("B", 1.5, 2 * math.pi / 16), lt.Drift(0.5),
            lt.Quad("QD", 0.3, -1.2), lt.Drift(0.5), lt.Bend("B", 1.5, 2 * math.pi / 16), lt.Drift(0.5)]
    return lt.Lattice("FODO", cell * 8, energy_mev=pc, rf=rf, particle=particle)


def _toy_cells_p(E=1000.0, ncell=8):
    """Как _toy_cells test_synchrotronsim (BPM и корректор в каждой ячейке)."""
    from synchrotronsim import lattice as lt
    ang = 2 * math.pi / (2 * ncell)
    lat = lt.Lattice("toy", energy_mev=E, rf=(1.0, 20))
    for i in range(ncell):
        lat.extend([lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
                    lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3), lt.Monitor("BPM"),
                    lt.Drift(0.05), lt.Kicker("HC"), lt.Drift(0.15)])
    return lat


def _qs_eig(M):
    """Синхротронный тюн — наименьшая фаза собственных чисел матрицы оборота 6×6."""
    return min(abs(np.angle(z)) / (2 * math.pi) for z in np.linalg.eigvals(np.asarray(M, float)))


class TestParticleMachine(unittest.TestCase):
    """Частица в паспорте машины (MachineMeta.particle, таблица machines, конструктор, документ): электрон — None и
    прежний отпечаток; пресет — имя, прочие — Particle; переживает from_machine, write_tables → open_db, .ssmachine,
    срезы хранилища, правки и копии кольца; CppRing берёт её из паспорта."""

    def test_canon_and_fingerprint(self):
        from synchrotronsim import particles as pt
        from synchrotronsim.model import MachineMeta, particle_canon, with_particle
        self.assertIsNone(particle_canon(None)); self.assertIsNone(particle_canon("")); self.assertIsNone(particle_canon("e-"))
        self.assertIsNone(particle_canon(pt.ELECTRON))
        self.assertEqual(particle_canon("p"), "proton"); self.assertEqual(particle_canon(pt.POSITRON), "positron")
        self.assertEqual(particle_canon(dict(name="x", mass_mev=pt.M_P_MEV, charge=1.0, anomaly=pt.PROTON.anomaly)),
                         "proton")                                                   # пресет — по числам, не по имени
        c = particle_canon(dict(name="p_el", mass_mev=938.2865, charge=1.0))
        self.assertIsInstance(c, pt.Particle)
        meta = MachineMeta("x", 1500.0, 1.0, 10, 1, particle="pbar")
        self.assertEqual(meta.particle, "antiproton")
        hash(MachineMeta("x", 1500.0, 1.0, 10, 1, particle=dict(name="q", mass_mev=10.0, charge=2.0)))
        M0 = _fodo_particle().machine()
        Me = _fodo_particle(particle="electron").machine()
        Mp = _fodo_particle(particle="proton").machine()
        self.assertIsNone(M0.meta.particle)
        self.assertEqual(Me.fingerprint, M0.fingerprint)                          # явный электрон — прежний отпечаток
        self.assertNotEqual(Mp.fingerprint, M0.fingerprint)
        self.assertEqual(Mp.meta.particle, "proton"); self.assertEqual(Mp.particle, pt.PROTON)
        self.assertIs(with_particle(Mp, "p"), Mp)
        self.assertEqual(with_particle(Mp, None).fingerprint, M0.fingerprint)
        self.assertEqual(with_particle(M0, "proton").fingerprint, Mp.fingerprint)
        from synchrotronsim import db
        m2 = db.open_db().machine(2)                                               # решётка БД: без частицы
        self.assertIsNone(m2.meta.particle)
        self.assertEqual(m2.compute_fingerprint(), m2.fingerprint)
        self.assertIs(with_particle(m2, "electron"), m2)

    def test_passport_table(self):
        import tempfile, shutil
        from synchrotronsim import machines
        tmp = tempfile.mkdtemp(prefix="ss_mpart_"); self.addCleanup(shutil.rmtree, tmp, True)
        info = {k: dict(v) for k, v in machines._BUILTIN.items()}
        info[2]["particle"] = "proton"
        info[25]["particle"] = dict(name="ion", mass_mev=1000.0, charge=2.0, anomaly=0.0, spin=0.0)
        p = machines.write_table(info, os.path.join(tmp, "machines.csv"))
        self.assertEqual(machines.load_table(p), info)                             # имя и словарь (JSON) — без потерь
        back = machines.load_table(p)
        self.assertNotIn("particle", back[26])                                     # пусто — электрон, ключа нет
        self.assertEqual(machines.particle_of_cell(""), None)
        self.assertEqual(machines.particle_of_cell("e+"), "positron")
        self.assertEqual(machines.particle_cell("electron"), "")

    def test_lattice_machine_roundtrip(self):
        import tempfile, shutil
        import ring_cpp
        from synchrotronsim import lattice as lt, db, particles as pt
        from synchrotronsim.machines import info_of
        from synchrotronsim.documents import save_machine, load_machine
        tmp = tempfile.mkdtemp(prefix="ss_lpart_"); self.addCleanup(shutil.rmtree, tmp, True)
        L = _fodo_particle(particle="proton")
        M = L.machine(905)
        self.assertEqual(L.passport()["particle"], "proton")
        self.assertEqual(info_of(M)["particle"], "proton")
        self.assertNotIn("particle", info_of(_fodo_particle().machine()))
        t = L.tables(905)["machines"]
        self.assertEqual(t["rows"][0][t["header"].index("particle")], "proton")
        r = ring_cpp.CppRing(machine=M, design_mev=1500.0, backend="ext")         # частица — из паспорта
        self.addCleanup(r.close)
        self.assertEqual(r.particle, pt.PROTON)
        self.assertEqual(lt.from_machine(M).particle.name, "proton")
        tb = L.write_tables(tmp, 905)
        m3 = db.open_db(overlay=tb).machine(905)
        self.assertEqual((m3.meta.particle, m3.fingerprint), ("proton", M.fingerprint))
        Mc = _fodo_particle(particle=dict(name="ion", mass_mev=1000.0, charge=2.0)).machine(906)
        for m in (M, Mc):
            m2 = load_machine(save_machine(m, os.path.join(tmp, f"m{m.lattice_id}.ssmachine")))
            self.assertEqual((m2.meta.particle, m2.fingerprint), (m.meta.particle, m.fingerprint))
        self.assertEqual(Mc.particle.charge, 2.0)
        from synchrotronsim import tableset as ts                                    # срез хранилища (паспорт)
        sl = ts.machine_slice(tmp, 905)
        self.assertEqual(sl["passport"]["particle"], "proton")
        try:
            lib = ts.library_slice(tmp)
        except Exception:                                                           # noqa: BLE001
            lib = None
        if lib is not None and lib.get("tables"):
            self.assertEqual(ts.machine_from_slices(sl, lib).meta.particle, "proton")

    def test_edits_and_variant_keep_particle(self):
        from synchrotronsim import edits as ed, particles as pt
        from synchrotronsim.variant import MachineVariant
        from synchrotronsim import response as rs
        M = _toy_cells_p().machine(1813)
        from synchrotronsim.model import with_particle
        Mp = with_particle(M, "proton")
        j = int(np.where(np.asarray(Mp.elements.kind) == "quad")[0][0])
        keys = tuple(ed.element_rows(Mp, j)[:1])
        e = ed.Edit(column="mat_G", keys=keys, old=("",), new=("0.5",), element=j)
        M2 = ed.apply_machine(Mp, e)
        self.assertEqual(M2.meta.particle, "proton")
        r = rs.make_ring(Mp, nsl=4)
        self.addCleanup(r.close)
        v = MachineVariant.random(Mp, {"quad": {"dx": 1e-5}}, seed=1)
        r2 = v.on(r)
        self.addCleanup(r2.close)
        self.assertEqual((r.particle, r2.particle), (pt.PROTON, pt.PROTON))
        r3 = rs.make_ring(M, nsl=4, particle="antiproton")                         # аргумент поверх паспорта
        self.addCleanup(r3.close)
        self.assertEqual(r3.particle, pt.ANTIPROTON)
        from synchrotronsim import commissioning as cm
        r4 = cm.ring(M, particle="proton")
        self.addCleanup(r4.close)
        self.assertEqual(r4.particle, pt.PROTON)

    def test_matter_dedx_proton(self):
        """Вещество у протона: ионизационная потеря matter_dedx (ΔE = dedx·t) — параметр конструктора, таблиц и
        ручка; экспонента тормозного у протона — ошибка сборки ядра."""
        import ring_cpp
        from synchrotronsim import lattice as lt, particles as pt, knobs
        self.assertIn("matter_dedx", lt._MATTER_KEYS)
        self.assertEqual(knobs.param_attr("matter_dedx"), ("matter_dedx", 1.0, "МэВ/м"))
        pc, t, dedx = 1500.0, 1e-3, 2.0
        L = _fodo_particle(pc, "proton")
        L.elements.insert(0, lt.Matter("FOIL", 0.0, "Al", thickness=t, dedx=dedx, scatter=False))
        M = L.machine(907)
        r = ring_cpp.CppRing(machine=M, design_mev=pc, backend="ext")
        self.addCleanup(r.close)
        d = float(np.asarray(r.track([np.zeros(6)]), float)[0, 5])
        m = pt.M_P_MEV
        E1 = math.hypot(pc, m) - dedx * t
        self.assertAlmostEqual(d, math.sqrt(E1 * E1 - m * m) / pc - 1.0, delta=1e-13)
        L2 = _fodo_particle(pc, "proton")
        L2.elements.insert(0, lt.Matter("FOIL", 0.0, "Al", thickness=t, scatter=False))
        with self.assertRaises(Exception):                                           # экспонента тормозного у p
            r2 = ring_cpp.CppRing(machine=L2.machine(908), design_mev=pc, backend="ext")
            r2.track([np.zeros(6)])
            r2.close()

    def test_from_lte_rf_harmonic(self):
        import tempfile, shutil
        from synchrotronsim import lattice as lt, particles as pt
        tmp = tempfile.mkdtemp(prefix="ss_lte_"); self.addCleanup(shutil.rmtree, tmp, True)
        C, h, pc = 52.8, 10, 1500.0
        b0 = pc / math.hypot(pc, pt.M_P_MEV)
        f_p, f_e = h * b0 * 299792458.0 / C, h * 299792458.0 / C
        for f, part, want in ((f_p, "proton", h), (f_e, None, h), (f_p, None, round(h * b0))):
            path = os.path.join(tmp, "r.lte")
            with open(path, "w") as fh:
                fh.write(f"D: DRIF, L=1.0\nQF: KQUAD, L=0.3, K1=1.2\nQD: KQUAD, L=0.3, K1=-1.2\n"
                         f"B: CSBEND, L=1.5, ANGLE={2 * math.pi / 16!r}\nD5: DRIF, L=0.5\n"
                         f"RF: RFCA, L=0, VOLT=1e6, FREQ={f!r}, PHASE=180\n"
                         f"CELL: LINE=(D,QF,D5,B,D5,QD,D5,B,D5)\nRING: LINE=(8*CELL,RF)\n")
            L = lt.from_lte(path, energy_mev=pc, particle=part)
            self.assertAlmostEqual(L.length, C, delta=1e-12)
            self.assertEqual(L.rf[1], want)
            self.assertEqual(L.machine().meta.particle, None if part is None else "proton")


class TestParticleExperiment(unittest.TestCase):
    """Частица опыта (kernel["particle"]): JSON/TOML без потерь, сборка — машина с частицей в паспорте, кольца plant'а
    с ней; фаза ВЧ по умолчанию у протона ниже перехода 180° − 165° (устойчивая яма), у электрона прежняя."""

    def test_kernel_particle(self):
        from synchrotronsim import particles as pt
        from synchrotronsim.experiment import Experiment, PlantSpec
        from synchrotronsim.simulation import build_session
        import ring_analysis as ra
        d = dict(name="ion", mass_mev=1000.0, charge=2.0, anomaly=0.0, spin=0.0)
        for p, want in (("proton", "proton"), (pt.PROTON, "proton"), (pt.ELECTRON, "electron"), (d, d)):
            e = Experiment(name="k", lattice_id=1812, kernel=dict(nsl=4, particle=p))
            self.assertEqual(e.kernel["particle"], want)
            self.assertEqual(Experiment.from_dict(e.to_dict()).kernel, e.kernel)
            self.assertEqual(Experiment.from_toml(e.to_toml()).kernel, e.kernel)
        with self.assertRaises(ValueError):
            Experiment(name="k", kernel=dict(particle="pion"))
        m = _toy_cells_p().machine(1812)
        S0 = build_session(Experiment(name="e", lattice_id=1812, plant=PlantSpec("tbt", dict(nsl=4, settle_turns=5)),
                                      kernel=dict(radiation="off")), machine=m)
        self.addCleanup(S0.close)
        self.assertEqual(S0.machine.fingerprint, m.fingerprint)
        self.assertEqual((S0.plant.ring.particle, S0.plant.ring.rf["phase_deg"]), (pt.ELECTRON, 165.0))
        S = build_session(Experiment(name="p", lattice_id=1812, plant=PlantSpec("tbt", dict(nsl=4, settle_turns=5)),
                                     kernel=dict(radiation="off", particle="proton")), machine=m)
        self.addCleanup(S.close)
        self.assertEqual(S.machine.meta.particle, "proton")
        self.assertNotEqual(S.machine.fingerprint, m.fingerprint)
        pl = S.plant
        self.assertEqual(pl.ring.particle, pt.PROTON)
        self.assertEqual(pl.ring.rf["phase_deg"], 15.0)                           # 1 ГэВ: γ 1,7 < γₜ — ниже перехода
        b0 = 1000.0 / math.hypot(1000.0, pt.M_P_MEV)
        self.assertAlmostEqual(pl.TREV, pl.ring.circumference / (b0 * 299792458.0), delta=1e-20)
        self.assertAlmostEqual(pl.F0, 20 * b0 * 299792458.0 / pl.ring.circumference, delta=1e-6)
        _, M6 = ra.one_turn_matrix(pl.ring, orbit=pl.CO)
        self.assertLess(max(abs(np.linalg.eigvals(np.asarray(M6)))), 1.0 + 1e-9)  # яма устойчива
        S2 = build_session(Experiment(name="o", lattice_id=1812, plant=PlantSpec("optics", dict(nsl=2)),
                                      kernel=dict(particle="proton")), machine=m)
        self.addCleanup(S2.close)
        self.assertEqual(S2.plant.rm.ring.particle, pt.PROTON)                     # optics — машина с частицей

    def test_jsonapi_open_particle(self):
        from synchrotronsim.jsonapi import SimService, ApiError
        svc = SimService()
        els = [dict(type="drift", L=1.0), dict(type="quad", name="QF", L=0.3, k1=1.2), dict(type="drift", L=0.5),
               dict(type="bend", name="B", L=1.5, angle=2 * math.pi / 16), dict(type="drift", L=0.5),
               dict(type="quad", name="QD", L=0.3, k1=-1.2), dict(type="drift", L=0.5),
               dict(type="bend", name="B", L=1.5, angle=2 * math.pi / 16), dict(type="drift", L=0.5)] * 8
        r = svc.call(dict(op="open", elements=els, energy_mev=1500.0, particle="proton"))
        self.assertEqual(r["particle"]["name"], "proton")
        r0 = svc.call(dict(op="open", elements=els, energy_mev=1500.0))
        self.assertEqual(r0["particle"]["name"], "electron")
        self.assertNotEqual(r["fingerprint"], r0["fingerprint"])
        with self.assertRaises(ApiError):
            svc.call(dict(op="open", elements=els, particle="pion"))
        for s in (r["session"], r0["session"]):
            svc.call(dict(op="close", session=s))


class TestParticleExchange(unittest.TestCase):
    """Обмен с частицей: протонное FODO (p0c 1500 МэВ — ниже перехода, 6000 — выше) — тюны, αc, γₜ и
    синхротронный тюн SynchrotronSim ≡ MAD-X (twiss summary; EMIT — 6D, с ВЧ) до ~2·10⁻⁵ (как у электрона: толстые
    элементы MAD-X); pyAT — частица, полная энергия и f_RF = h·β0c/C точно, 4D-оптика; openPMD — mass/charge."""

    @classmethod
    def setUpClass(cls):
        warnings.filterwarnings("ignore")

    def _ring(self, pc, part, rf=None):
        import ring_cpp
        r = ring_cpp.CppRing(machine=_fodo_particle(pc, part).machine(), design_mev=pc, backend="ext", rf=rf)
        self.addCleanup(r.close)
        return r

    def test_madx_proton(self):
        from synchrotronsim import exchange as ex, particles as pt
        from synchrotronsim.energy import slip_factor, gamma_t
        import ring_analysis as ra
        try:
            import cpymad  # noqa: F401
        except ImportError:
            self.skipTest("нет cpymad")
        for pc in (1500.0, 6000.0):
            r = self._ring(pc, "proton")
            txt = ex.to_madx(r, rf=dict(volt_mv=1.0, harmonic=10))
            self.assertIn(f"beam, particle=proton, mass={pt.M_P_MEV / 1e3!r}, charge=1.0, pc={pc / 1e3!r};", txt)
            tw = ra.twiss(r)
            ac = float(tw["alphac"])
            eta = float(slip_factor(ac, pc, "proton"))
            self.assertIn(f"lag={0.0 if eta < 0 else 0.5!r};", txt)                   # ниже перехода — lag 0
            mx = ex.madx(r)
            mx.twiss()
            sm = mx.table.summ
            self.assertAlmostEqual(sm.q1[0], tw["psix"][-1] / (2 * math.pi), delta=5e-5)
            self.assertAlmostEqual(sm.q2[0], tw["psiy"][-1] / (2 * math.pi), delta=5e-5)
            self.assertAlmostEqual(sm.alfa[0] / ac, 1.0, delta=5e-5)
            self.assertAlmostEqual(sm.gammatr[0] / float(gamma_t(ac)), 1.0, delta=5e-5)
            self.assertAlmostEqual(mx.sequence["SSRING"].beam.gamma, pt.PROTON.gamma(pc), delta=1e-9)
            rr = self._ring(pc, "proton", rf=dict(volt_mv=1.0, harmonic=10, phase_deg=0.0 if eta < 0 else 180.0))
            _, M6 = ra.one_turn_matrix(rr, orbit=ra.closed_orbit(rr, dims=6))
            qs = _qs_eig(M6)
            m2 = ex.madx(r, rf=dict(volt_mv=1.0, harmonic=10))
            m2.input("emit, deltap=0.0;")
            self.assertAlmostEqual(m2.table.emitsumm.qs[0] / qs, 1.0, delta=5e-5)   # SS 8,998565e-3 / MAD-X 8,998470e-3
        re_ = self._ring(1500.0, None)                                              # электрон — прежняя строка beam
        self.assertIn("beam, particle=electron, pc=1.5;", ex.to_madx(re_))

    def test_pyat_proton(self):
        from synchrotronsim import exchange as ex, particles as pt
        import ring_analysis as ra
        try:
            import at
        except ImportError:
            self.skipTest("нет pyAT")
        pc = 1500.0
        r = self._ring(pc, "proton", rf=dict(volt_mv=1.0, harmonic=10, phase_deg=0.0))
        ring = ex.to_pyat(r, rf=dict(volt_mv=1.0, harmonic=10))
        self.assertEqual(float(ring.particle.rest_energy), pt.M_P_MEV * 1e6)
        self.assertEqual(float(ring.particle.charge), 1.0)
        self.assertAlmostEqual(ring.energy, math.hypot(pc, pt.M_P_MEV) * 1e6, delta=1e-3)
        self.assertAlmostEqual(ring.get_rf_frequency(), r.rf_frequency(), delta=1e-6)   # h·β0c/C
        r4 = ring.disable_6d(copy=True)
        _, rd, _ = at.get_optics(r4)
        tw = ra.twiss(self._ring(pc, "proton"))
        self.assertAlmostEqual(rd.tune[0], (tw["psix"][-1] / (2 * math.pi)) % 1.0, delta=5e-5)
        self.assertAlmostEqual(r4.get_mcf() / float(tw["alphac"]), 1.0, delta=5e-5)
        re_ = ex.to_pyat(self._ring(pc, None))                                      # электрон — как прежде
        self.assertEqual(str(re_.particle), "relativistic")

    def test_openpmd_particle(self):
        import tempfile, shutil
        try:
            import h5py  # noqa: F401
        except ImportError:
            self.skipTest("нет h5py")
        from synchrotronsim import exchange as ex, particles as pt
        tmp = tempfile.mkdtemp(prefix="ss_opmd_"); self.addCleanup(shutil.rmtree, tmp, True)
        rng = np.random.default_rng(3)
        st = rng.normal(0, 1e-3, (50, 6))
        for part, want in ((None, pt.ELECTRON), ("proton", pt.PROTON), (pt.ion(208, 82, 54), None)):
            p = ex.write_openpmd(os.path.join(tmp, "b.h5"), st, 1500.0, particle=part)
            back, meta = ex.read_openpmd(p)
            P = meta["particle"]
            if want is not None:
                self.assertIs(P, want)
            else:
                self.assertEqual((P.mass_mev, P.charge), (pt.ion(208, 82, 54).mass_mev, 54.0))
            self.assertLess(float(np.max(np.abs(back - st))), 1e-15)
            import h5py
            with h5py.File(p) as f:
                g = f["data/0/particles/" + P.name]
                m_kg = g["mass"].attrs["value"] * g["mass"].attrs["unitSI"]
                self.assertAlmostEqual(m_kg / (P.mass_mev * 1.78266192e-30), 1.0, delta=1e-8)


class TestParticleRadiationEnv(unittest.TestCase):
    """matrix_tracker: коэффициенты СИ Magnet по частице из окружения (SS_PARTICLE_MASS/CHARGE) ≡ ядру C++
    (×q²·m_e/m·β0, ×|q|·m_e/m) до 1 ULP — как у электрона; e± и пустое окружение — прежние бит в бит;
    radiation_params: столбцы particle / particle_mass_mev / particle_charge."""

    def test_env_vs_cpp(self):
        import ring_analysis as ra
        import ring_cpp
        from synchrotronsim import particles as pt

        def py_ring(**env):
            old = {k: os.environ.get(k) for k in env}
            os.environ.update(env)
            try:
                return ra.Ring(lattice=2, sr=True, isr=True, design_mev=3000.0)
            finally:
                for k, v in old.items():
                    if v is None:
                        os.environ.pop(k, None)
                    else:
                        os.environ[k] = v
        coef = lambda r: np.array([(m.rad_coef, m.isr_coef) for m in r.mags])
        e0 = coef(py_ring())
        self.assertTrue(np.array_equal(coef(py_ring(SS_PARTICLE_MASS=repr(pt.M_E_MEV), SS_PARTICLE_CHARGE="1")), e0))
        pp = coef(py_ring(SS_PARTICLE_MASS=repr(pt.M_P_MEV), SS_PARTICLE_CHARGE="1"))
        D = ring_cpp.CppRing(lattice=2, sr=True, isr=True, design_mev=3000.0, particle="proton", backend="ext")
        self.addCleanup(D.close)
        d = D.describe()
        cp = np.c_[np.asarray(d["rad_coef"], float), np.asarray(d["isr_coef"], float)]
        nz = cp[:, 0] != 0
        self.assertGreater(int(nz.sum()), 10)
        self.assertTrue(np.array_equal(pp[~nz], cp[~nz]))
        self.assertLess(float(np.max(np.abs(pp[nz] / cp[nz] - 1.0))), 5e-16)
        g = pt.PROTON.gamma(3000.0); ge = math.hypot(3000.0, pt.M_E_MEV) / pt.M_E_MEV
        b0 = 3000.0 / math.hypot(3000.0, pt.M_P_MEV)
        k = nz.argmax()
        self.assertAlmostEqual(pp[k, 0] / e0[k, 0] / ((g / ge) ** 3 * pt.M_E_MEV / pt.M_P_MEV * b0), 1.0, delta=1e-12)

    def test_rad_particle_columns(self):
        import matrix_tracker as mt
        from synchrotronsim import particles as pt
        g = lambda d: (lambda k: d.get(k, ""))
        self.assertIsNone(mt._rad_particle(g({})))
        self.assertIsNone(mt._rad_particle(g({"particle": "electron"})))
        self.assertEqual(mt._rad_particle(g({"particle": "proton"})), "proton")
        self.assertEqual(pt.get(mt._rad_particle(g({"particle_mass_mev": "938.2865", "particle_charge": "1"}))).mass_mev,
                         938.2865)
        self.assertEqual(mt._rad_particle(g({"particle": '{"name": "q", "mass_mev": 10, "charge": 2}'}))["charge"], 2.0)
        self.assertIsNone(mt._rad_particle(g({"particle_mass_mev": repr(pt.M_E_MEV)})))


# ==================================================================== время жизни и светимость (2026-12-03)

class TestLifetimeFormulas(unittest.TestCase):
    """Формулы против литературы, предельных случаев и независимого численного интегрирования."""

    def test_radiation_length_vs_pdg(self):
        from synchrotronsim import lifetime as lf
        for k, v in lf.X0_PDG_G_CM2.items():
            self.assertAlmostEqual(lf.radiation_length({k: 1}) * 0.1 / v, 1.0, delta=5e-4, msg=k)
        # смесь: 1/X0 аддитивна по массе
        x_mix = lf.radiation_length({"H2": 0.8, "CO": 0.2})
        m_h2, m_co = 2 * 1.008, 12.011 + 15.999
        w_h2 = 0.8 * m_h2 / (0.8 * m_h2 + 0.2 * m_co)
        x_co = lf.radiation_length({"CO": 1})
        self.assertAlmostEqual(1 / x_mix, w_h2 / lf.radiation_length({"H2": 1}) + (1 - w_h2) / x_co, delta=1e-9 / x_mix)

    def test_loss_cross_section_vs_2d_integral(self):
        import lifetime_check as lc
        from synchrotronsim import lifetime as lf
        a2 = float(lf.rutherford_a2(7, 6000.0))
        for tx, ty, mu, shape, up in [(1e-4, 3e-4, 5e-5, "ellipse", None), (1e-4, 3e-4, 5e-5, "rect", None),
                                      (1e-4, 3e-4, 0.0, "ellipse", 2e-4), (1e-4, 3e-4, 3e-5, "rect", 2e-4)]:
            m = mu * mu
            if up is None and shape == "ellipse":
                mod = math.pi * a2 / m * (1 - 1 / math.sqrt((1 + m / tx ** 2) * (1 + m / ty ** 2)))
            else:
                mod = 0.5 * a2 * float(lf._phi_integral(np.array([tx * tx]), np.array([ty * ty]), np.array([m]),
                                                         np.array([np.inf if up is None else up * up]), shape)[0])
            ref = lc.rutherford_2d(a2, tx, ty, m, shape, up)
            self.assertAlmostEqual(mod / ref, 1.0, delta=1e-8, msg=(shape, up))

    def test_limits_leduff_and_screening(self):
        from synchrotronsim import lifetime as lf
        g = lf.kin(6000.0)["gamma"]
        s0 = float(lf.elastic_cross_section(7, 1e-4, 3e-4, 6000.0, shape="ellipse", screening=False))
        self.assertAlmostEqual(s0 / (2 * math.pi * 49 * lf.R_E_M ** 2 / g ** 2 * (1e8 + 1e8 / 9)), 1.0, delta=1e-6)
        s1 = float(lf.elastic_cross_section(7, 1e-4, 3e-4, 6000.0, shape="ellipse", screening=True))
        self.assertLess(abs(s1 / s0 - 1), 1e-3)                    # при ГэВ экранирование пренебрежимо
        self.assertLess(s1, s0)
        # одна плоскость: эллипс ≡ прямоугольник ≡ πa²/(2θx²)·… — сечение 2πZ²r²/γ²/θx²
        sx = float(lf.elastic_cross_section(7, 1e-4, np.inf, 6000.0, shape="rect", screening=False))
        self.assertAlmostEqual(sx / (2 * math.pi * 49 * lf.R_E_M ** 2 / g ** 2 * 1e8), 1.0, delta=1e-7)   # β⁻⁴ − 1 = 2/γ²
        # прямоугольник ≤ эллипса; равные пороги: rect/ellipse = (4/π)(π/4+1/2)/2 = 1/2 + 1/π
        e = float(lf.elastic_cross_section(7, 2e-4, 2e-4, 6000.0, shape="ellipse", screening=False))
        r = float(lf.elastic_cross_section(7, 2e-4, 2e-4, 6000.0, shape="rect", screening=False))
        self.assertAlmostEqual(r / e, 0.5 + 1 / math.pi, delta=1e-9)
        # частица: протон 6 ГэВ/c — a ∝ 1/(pβ)
        ap = float(lf.rutherford_a2(1, 1000.0, "proton")); k = lf.kin(1000.0, "proton")
        self.assertAlmostEqual(ap, (2 * lf.R_E_M * lf.M_E_MEV / (1000.0 * k["beta"])) ** 2, delta=1e-12 * ap)

    def test_brems_and_moller(self):
        from scipy import integrate
        from synchrotronsim import lifetime as lf
        for d in (0.01, 0.05):
            v, _ = integrate.quad(lambda y: (4 / 3 - 4 / 3 * y + y * y) / y, d, 1.0)
            self.assertAlmostEqual(float(lf.brems_shape(d)), v, delta=1e-10)
        for Z in (6, 7, 8, 18):
            self.assertLess(abs(float(lf.brems_cross_section_approx(Z, 0.03) / lf.brems_cross_section(Z, 0.03)) - 1), 0.01)
        g = lf.kin(6000.0)["gamma"]
        se = float(lf.electron_inelastic_cross_section(0.03, 6000.0))
        self.assertAlmostEqual(se / (2 * math.pi * lf.R_E_M ** 2 / (g * 0.03)), 1 - 180.0 / lf.t_max(6000.0), delta=2e-4)
        self.assertAlmostEqual(lf.t_max(6000.0), lf.kin(6000.0)["E"] - lf.M_E_MEV, delta=1e-9)   # e: T_max = E_кин
        # протон: T_max ≈ 2m_e β²γ² при γ ≪ M/m_e
        k = lf.kin(1000.0, "proton")
        self.assertAlmostEqual(lf.t_max(1000.0, "proton") / (2 * lf.M_E_MEV * (k["beta"] * k["gamma"]) ** 2), 1.0, delta=2e-3)

    def test_gas_and_other_channels(self):
        from synchrotronsim import lifetime as lf
        g = lf.gas("H2:0.8,CO:0.2", 1.0, unit="nTorr", temperature_k=300.0)
        n = float(g.molecule_density(0.0))
        self.assertAlmostEqual(n, 1e-9 * 101325 / 760 / (lf.K_BOLTZMANN * 300.0), delta=1e-6 * n)
        at = g.atoms()
        self.assertAlmostEqual(at[1][1], 1.6); self.assertAlmostEqual(at[6][1], 0.2); self.assertAlmostEqual(at[8][1], 0.2)
        # профиль давления — периодическая интерполяция
        gp = lf.gas({"N2": 1}, [1.0, 3.0], unit="Pa", s_points=[0.0, 50.0], circumference=100.0)
        self.assertAlmostEqual(float(gp.pressure_at(25.0)), 2.0)
        self.assertAlmostEqual(float(gp.pressure_at(75.0)), 2.0)
        self.assertAlmostEqual(gp.mean_pressure(), 2.0, delta=1e-6)
        with self.assertRaises(ValueError):
            lf.gas({"XX": 1}, 1.0)
        # ядерное: p+C ≈ 231 мб (PDG), лептон — 0; ион больше протона
        self.assertAlmostEqual(lf.nuclear_cross_section(6, 12.011, "proton") / (231 * lf.MB_M2), 1.0, delta=0.05)
        self.assertEqual(lf.nuclear_cross_section(7, 14.0, None), 0.0)
        from synchrotronsim import particles as pt
        self.assertGreater(lf.nuclear_cross_section(7, 14.0, pt.ion(208, 82)), lf.nuclear_cross_section(7, 14.0, "p"))
        self.assertAlmostEqual(lf.decay_lifetime(3000.0, "mu-"), lf.kin(3000.0, "mu-")["gamma"] * 2.1969811e-6)
        self.assertEqual(lf.decay_lifetime(3000.0, "proton"), math.inf)
        # Сэндс
        self.assertAlmostEqual(lf.quantum_lifetime(2.0, 5.0), 1.0 * math.exp(5) / 5)
        self.assertEqual(lf.quantum_lifetime(1.0, 800.0), math.inf)

    def test_rutherford_sampling(self):
        from synchrotronsim import lifetime as lf
        rng = np.random.default_rng(5)
        tx, ty = lf.sample_rutherford(200000, 1e-4, rng)
        th = np.hypot(tx, ty)
        for t in (2e-4, 5e-4):
            self.assertAlmostEqual(np.mean(th > t), (1e-4 / t) ** 2, delta=4 * math.sqrt((1e-4 / t) ** 2 / 2e5))
        self.assertTrue(np.all(th >= 1e-4 * (1 - 1e-12)))


class TestLifetimeToyRing(unittest.TestCase):
    """Игрушечное кольцо конструктора с коллиматором: аксептанс против трекинга ядра, МК упругого, сводка."""

    def test_grid_and_kick_threshold(self):
        import lifetime_check as lc
        from synchrotronsim import lifetime as lf
        r = lc.toy_ring()
        self.addCleanup(r.close)
        G = lf.ring_grid(r)
        self.assertAlmostEqual(float(G["nodes"]["w"].sum()), r.circumference, delta=1e-9)
        acc = lf.acceptance(G)
        self.assertEqual(str(r.mags[acc["where_x"]["elem"]].dev), "COL")
        self.assertEqual(str(r.mags[acc["where_y"]["elem"]].dev), "COL")
        self.assertEqual(lf.auto_shape(G, acc), "rect")
        tw = G["tw"]
        rows = np.array([0, 5, 20, 27])
        for pl in ("x", "y"):
            th = lf.kick_threshold(r, rows, pl, turns=200, theta_grid=np.geomspace(1e-5, 1e-2, 80), fine=30)
            pred = np.sqrt(acc["A" + pl] / tw["beta" + pl][rows])
            np.testing.assert_allclose(th, pred, rtol=5e-3, err_msg=pl)
        # динамический аксептанс ограничивает сверху
        acc2 = lf.acceptance(G, dynamic=(1e-6, None))
        self.assertEqual(acc2["Ax"], 1e-6); self.assertEqual(acc2["Ay"], acc["Ay"])
        # закон 1/A: вдвое меньший аксептанс — вдвое большая скорость (без экранирования, без электронов)
        g = lf.gas({"N2": 1}, 1e-6)
        r1 = lf.gas_rates(G, g, 3000.0, acc=acc, screening=False, electrons=False)["rates"]["elastic"]
        acc_h = dict(acc, Ax=acc["Ax"] / 2, Ay=acc["Ay"] / 2)
        r2 = lf.gas_rates(G, g, 3000.0, acc=acc_h, shape="rect", screening=False, electrons=False)["rates"]["elastic"]
        self.assertAlmostEqual(r2 / r1, 2.0, delta=1e-9)

    def test_elastic_monte_carlo(self):
        import lifetime_check as lc
        res = lc.elastic_mc(n_kicks=3000, turns=60, seed=11)
        self.assertEqual(res["shape"], "rect")
        self.assertLess(abs(res["rate_mc"] - res["formula"]["auto"]), 4 * res["err"])

    def test_budget_and_scan(self):
        import lifetime_check as lc
        import ring_matrix as rm
        from synchrotronsim import lifetime as lf
        rf = dict(volt_mv=6.0, harmonic=20, phase_deg=150.0)
        r = lc.toy_ring(rf_mv=6.0, ring=dict(rf=rf, radiation="mean"))
        self.addCleanup(r.close)
        ri = rm.radiation_integrals(r)
        g = lf.gas({"H2": 0.8, "CO": 0.2}, 1.0, unit="nTorr")
        b = lf.budget(r, g, ri=ri, coupling=0.1, bunch_current_a=1e-3)
        for k in ("touschek", "elastic", "elastic_e", "brems", "inelastic_e"):
            self.assertTrue(math.isfinite(b["rates"][k]) and b["rates"][k] > 0, k)
        self.assertEqual(b["rates"]["nuclear"], 0.0); self.assertEqual(b["rates"]["decay"], 0.0)
        self.assertAlmostEqual(b["rate"], sum(b["rates"].values()), delta=1e-12 * b["rate"])
        self.assertIn("ИТОГО", lf.table(b))
        sc = lf.scan(b, pressure_factors=(1.0, 2.0), bunch_currents_a=[1e-3, 2e-3])
        gas_r = sum(b["rates"][c] for c in lf.GAS_CHANNELS)
        row = [x for x in sc if x["P_factor"] == 2.0 and x["I_b"] == 2e-3][0]
        self.assertAlmostEqual(1 / row["tau_s"], b["rate"] + gas_r + b["rates"]["touschek"], delta=1e-9 * b["rate"])
        # газ ∝ P: удвоенное давление — удвоенные газовые скорости
        b2 = lf.budget(r, g.scaled(2.0), ri=ri, coupling=0.1, touschek_s=1.0)
        for c in lf.GAS_CHANNELS:
            self.assertAlmostEqual(b2["rates"][c], 2 * b["rates"][c], delta=1e-9 * max(b["rates"][c], 1e-30))
        # протон на той же решётке: тормозного нет, ядерное есть; мюон — распад
        bp = lf.budget(r, g, ri=ri, coupling=0.1, particle="proton", touschek_s=math.inf)
        self.assertEqual(bp["rates"]["brems"], 0.0); self.assertGreater(bp["rates"]["nuclear"], 0.0)
        bm = lf.budget(r, g, ri=ri, coupling=0.1, particle="mu-", touschek_s=math.inf)
        self.assertGreater(bm["rates"]["decay"], 0.0)


class TestLifetimeQuantum(unittest.TestCase):
    """Квантовое время жизни (Сэндс) против трекинга ядра radiation=quantum: x-коллиматор и мелкая ВЧ-яма."""

    def test_quantum_x_vs_tracking(self):
        import lifetime_check as lc
        res = lc.quantum_check("x", (2.5,), n=500, relax=1200, run=1800)[0]
        self.assertGreater(res["lost"], 60)
        self.assertLess(abs(math.log(res["tau_track_turns"] / res["tau_sands_turns"])), math.log(1.4))

    def test_quantum_s_vs_tracking(self):
        import lifetime_check as lc
        res = lc.quantum_check("s", (3.0,), n=1000, relax=500, run=1500)[0]
        self.assertGreater(res["lost"], 100)
        # мелкая яма (V/U0 ≈ 1,1) нелинейна: Сэндс — оценка порядка (трекинг ×1,2–1,7)
        self.assertLess(abs(math.log(res["tau_track_turns"] / res["tau_sands_turns"])), math.log(2.5))


class TestLifetimeSila26(unittest.TestCase):
    """СИЛА-26 с камерами БД: аксептанс и сводка (Тушек — готовым числом)."""

    def test_sila26_acceptance_and_budget(self):
        import ring_cpp as rc
        import ring_matrix as rm
        from synchrotronsim import lifetime as lf
        r = rc.CppRing(lattice=26, design_mev=6000.0, radiation="off", rf=dict(volt_mv=8.0, harmonic=1296, phase_deg=165.0))
        self.addCleanup(r.close)
        G = lf.ring_grid(r)
        acc = lf.acceptance(G)
        if not np.isfinite(acc["Ay"]):
            self.skipTest("нет камер решётки 26 в apertures.csv")
        self.assertAlmostEqual(acc["where_y"]["a"], 2.4e-3, delta=1e-6)               # ИД ±2,4 мм (допущение БД)
        self.assertTrue(str(r.mags[acc["where_y"]["elem"]].dev).startswith("und_"))
        ri = rm.radiation_integrals(r)
        g = lf.gas({"N2": 1}, 1.0, unit="nTorr")
        b = lf.budget(r, g, grid=G, ri=ri, coupling=0.1, delta_acc=0.03, touschek_s=20 * 3600.0)
        # Le Duff вручную (без экранирования и электронов, прямоугольная граница ≈ сумма по плоскостям):
        N = G["nodes"]
        n_at = 2 * float(g.molecule_density(0.0))
        gam = lf.kin(6000.0)["gamma"]
        led = lf.C_LIGHT * n_at * 2 * math.pi * 49 * lf.R_E_M ** 2 / gam ** 2 * float(
            np.sum(N["w"] * (N["betax"] / acc["Ax"] + N["betay"] / acc["Ay"])) / G["C"])
        el = lf.gas_rates(G, g, 6000.0, acc=acc, shape="ellipse", screening=False, electrons=False)["rates"]["elastic"]
        self.assertAlmostEqual(el / led, 1.0, delta=1e-7)                             # β ≠ 1: 2/γ² ≈ 1,5e-8
        self.assertLess(b["rates"]["elastic"], el)                                    # rect < ellipse
        self.assertGreater(b["rates"]["elastic"], 0.6 * el)
        self.assertEqual(b["rates"]["quantum_x"], 0.0)                               # ξ ~ 10³ — квантовых потерь нет
        tau_h = b["tau_s"] / 3600
        self.assertTrue(5 < tau_h < 20, tau_h)


class TestLumiClosedForms(unittest.TestCase):
    """Замкнутые формы ≡ численному интегралу перекрытия ∫ρ1ρ2 и предельные случаи."""

    def test_head_on_and_unequal(self):
        from synchrotronsim import luminosity as lu
        b = lu.Bunch(2e10, 1e-5, 1e-6, 1e-2)
        L0 = lu.lumi0(2e10, 2e10, 1e4, 1e-5, 1e-6, 3)
        self.assertAlmostEqual(L0, 3 * 1e4 * 4e20 / (4 * math.pi * 1e-11), delta=L0 * 1e-15)
        for meth in ("gaussian", "numeric"):
            self.assertAlmostEqual(lu.luminosity(b, b, 1e4, 3, method=meth) / L0, 1.0, delta=1e-12)
        b1, b2 = lu.Bunch(1, 1.3e-5, 2e-6, 1e-2), lu.Bunch(1, 0.7e-5, 1e-6, 3e-2)
        Lu = lu.lumi_head_on(1, 1, 1, 1.3e-5, 2e-6, 0.7e-5, 1e-6)
        self.assertAlmostEqual(lu.overlap_gaussian(b1, b2) / Lu, 1.0, delta=1e-13)
        self.assertAlmostEqual(lu.overlap_numeric(b1, b2) / Lu, 1.0, delta=1e-12)
        # равные пучки: формула разных пучков → L0
        self.assertAlmostEqual(lu.lumi_head_on(1, 1, 1, 1e-5, 1e-6) / lu.lumi0(1, 1, 1, 1e-5, 1e-6), 1.0, delta=1e-15)

    def test_piwinski_exact(self):
        """1/√(1+Φ²), Φ = σz·tg φ/σx — точно (вывод из интеграла) при любых Φ, в т. ч. разные σ и σz."""
        from synchrotronsim import luminosity as lu
        b = lu.Bunch(1, 1e-5, 1e-6, 1e-2)
        L0 = lu.lumi0(1, 1, 1, 1e-5, 1e-6)
        for phi in (1e-4, 1e-3, 0.015, 0.1, 0.3):
            S = lu.crossing_factor(phi, 1e-2, 1e-5)
            self.assertAlmostEqual(lu.overlap_gaussian(b, b, phi) / (L0 * S), 1.0, delta=1e-12)
            self.assertAlmostEqual(lu.overlap_numeric(b, b, phi) / (L0 * S), 1.0, delta=1e-11)
            self.assertAlmostEqual(lu.geometric_factor(1e-5, 1e-6, 1e-2, phi) / S, 1.0, delta=1e-10)
        # кинематический множитель 2cos²φ (и v < c: лоб — β1 + β2)
        self.assertAlmostEqual(lu.kinematic_factor(0.2), 2 * math.cos(0.2) ** 2, delta=1e-15)
        self.assertAlmostEqual(lu.kinematic_factor(0.0, 0.6, 0.8), 1.4, delta=1e-15)
        b1, b2 = lu.Bunch(1, 1.2e-5, 2e-6, 8e-3), lu.Bunch(1, 0.8e-5, 1e-6, 1.3e-2)
        Phi = lu.piwinski_angle(0.01, 8e-3, 1.2e-5, 0.0, 1.3e-2, 0.8e-5)
        ref = lu.lumi_head_on(1, 1, 1, 1.2e-5, 2e-6, 0.8e-5, 1e-6) / math.sqrt(1 + Phi ** 2)
        self.assertAlmostEqual(lu.overlap_numeric(b1, b2, 0.01) / ref, 1.0, delta=1e-11)
        # вертикальное пересечение ≡ горизонтальному с переставленными x и y
        bv = lu.Bunch(1, 1e-6, 1e-5, 1e-2)
        self.assertAlmostEqual(lu.overlap_numeric(bv, bv, 0.01, plane="y") / lu.overlap_numeric(b, b, 0.01), 1.0,
                               delta=1e-13)

    def test_crab_and_offsets(self):
        """Краб: Φ → σz(tg φ − tg θc)/σx, θc = φ — L = L0 точно; смещения exp(−d²/(2Σx²(1+Φ²)) − dy²/(2Σy²))."""
        from synchrotronsim import luminosity as lu
        L0 = lu.lumi0(1, 1, 1, 1e-5, 1e-6)
        full = lu.Bunch(1, 1e-5, 1e-6, 1e-2, crab=0.02)
        self.assertAlmostEqual(lu.overlap_gaussian(full, full, 0.02) / L0, 1.0, delta=1e-12)
        self.assertAlmostEqual(lu.overlap_numeric(full, full, 0.02) / L0, 1.0, delta=1e-11)
        half = lu.Bunch(1, 1e-5, 1e-6, 1e-2, crab=0.01)
        self.assertAlmostEqual(lu.overlap_numeric(half, half, 0.02) / L0,
                               lu.crossing_factor(0.02, 1e-2, 1e-5, crab=0.01), delta=1e-11)
        b1 = lu.Bunch(1, 1.2e-5, 2e-6, 8e-3, dx=3e-6, dy=1e-6, crab=0.004)
        b2 = lu.Bunch(1, 0.8e-5, 1e-6, 1.3e-2, dx=-2e-6, dy=-5e-7, crab=0.004)
        Phi = lu.piwinski_angle(0.01, 8e-3, 1.2e-5, 0.004, 1.3e-2, 0.8e-5)
        ref = (lu.lumi_head_on(1, 1, 1, 1.2e-5, 2e-6, 0.8e-5, 1e-6) / math.sqrt(1 + Phi ** 2)
               * lu.offset_factor(5e-6, 1.5e-6, 1.2e-5, 2e-6, 0.8e-5, 1e-6, Phi))
        self.assertAlmostEqual(lu.overlap_gaussian(b1, b2, 0.01) / ref, 1.0, delta=1e-12)
        self.assertAlmostEqual(lu.overlap_numeric(b1, b2, 0.01) / ref, 1.0, delta=1e-11)
        # лобовое смещение: exp(−d²/(4σ²)) у равных пучков
        bo1, bo2 = lu.Bunch(1, 1e-5, 1e-6, 1e-2, dx=5e-6), lu.Bunch(1, 1e-5, 1e-6, 1e-2, dx=-5e-6)
        self.assertAlmostEqual(lu.overlap_gaussian(bo1, bo2) / L0, math.exp(-1e-10 / 4e-10), delta=1e-13)
        # продольный сдвиг без угла светимость не меняет; с углом — сдвигает точку встречи по x
        bz = lu.Bunch(1, 1e-5, 1e-6, 1e-2, dz=5e-3)
        b0 = lu.Bunch(1, 1e-5, 1e-6, 1e-2)
        self.assertAlmostEqual(lu.overlap_numeric(bz, b0) / L0, 1.0, delta=1e-11)
        self.assertLess(lu.overlap_numeric(bz, b0, 0.002), lu.overlap_numeric(b0, b0, 0.002))

    def test_hourglass(self):
        """Песочные часы: erfc (βx = βy) и K0 (одна плоскость) ≡ численному; угол+часы+смещения — 1D ≡ 3D."""
        from synchrotronsim import luminosity as lu
        L0 = lu.lumi0(1, 1, 1, 1e-5, 1e-6)
        for t in (0.2, 1.0, 4.0):
            r = lu.overlap_numeric(lu.Bunch(1, 1e-5, 1e-6, 1e-2, t * 1e-2, t * 1e-2),
                                   lu.Bunch(1, 1e-5, 1e-6, 1e-2, t * 1e-2, t * 1e-2)) / L0
            self.assertAlmostEqual(r / lu.hourglass_round(t), 1.0, delta=1e-9)
            f = lu.overlap_numeric(lu.Bunch(1, 1e-5, 1e-6, 1e-2, 0.0, t * 1e-2),
                                   lu.Bunch(1, 1e-5, 1e-6, 1e-2, 0.0, t * 1e-2)) / L0
            self.assertAlmostEqual(f / lu.hourglass_flat(t), 1.0, delta=1e-9)
            self.assertAlmostEqual(lu.hourglass_factor(1e-2, t * 1e-2, t * 1e-2), lu.hourglass_round(t), delta=1e-15)
        # пределы: t → ∞ — 1; t → 0: R ≈ √π·t (круглый)
        self.assertAlmostEqual(lu.hourglass_round(1e3), 1.0, delta=1e-6)
        self.assertAlmostEqual(lu.hourglass_round(1e-4) / (math.sqrt(math.pi) * 1e-4), 1.0, delta=2e-4)
        # разные β по плоскостям: интеграл hourglass_factor ≡ численному
        r = lu.overlap_numeric(lu.Bunch(1, 1e-5, 1e-6, 1e-2, 0.03, 0.005), lu.Bunch(1, 1e-5, 1e-6, 1e-2, 0.03, 0.005))
        self.assertAlmostEqual(r / L0 / lu.hourglass_factor(1e-2, 0.03, 0.005), 1.0, delta=1e-9)
        bh1 = lu.Bunch(1.0, 1e-5, 1e-7, 1e-2, 0.05, 1e-3, dx=2e-6, dy=3e-8)
        bh2 = lu.Bunch(1.0, 1e-5, 1e-7, 1e-2, 0.05, 1e-3, dx=-2e-6, dy=-3e-8)
        L0y = lu.lumi0(1, 1, 1, 1e-5, 1e-7)
        for phi in (0.0, 0.005, 0.02):
            n = lu.overlap_numeric(bh1, bh2, phi) / L0y
            g = lu.geometric_factor(1e-5, 1e-7, 1e-2, phi, 0.05, 1e-3, dx=4e-6, dy=6e-8)
            self.assertAlmostEqual(n / g, 1.0, delta=1e-6)       # 1D: σ(l) в l = z·cos φ (x·sin φ ≪ β*)
        # сходимость сетки и α* ≠ 0 (талия вне точки встречи — меньше часов в обе стороны симметрично)
        ba = lu.Bunch(1, 1e-5, 1e-6, 1e-2, 0.02, 0.004, 0.3, -0.5)
        a, b = lu.overlap_numeric(ba, ba, 0.01), lu.overlap_numeric(ba, ba, 0.01, refine=2.0)
        self.assertAlmostEqual(a / b, 1.0, delta=1e-10)

    def test_crab_waist(self):
        """Crab waist (талия y в l = −x/tg 2φ) повышает L при часах по y; знак — проверка геометрии."""
        from synchrotronsim import luminosity as lu
        base = dict(n_particles=1.0, sigma_x=1e-5, sigma_y=5e-8, sigma_z=1e-2, beta_x=0.1, beta_y=3e-4)
        L = {cw: lu.overlap_numeric(lu.Bunch(**base, crab_waist=cw), lu.Bunch(**base, crab_waist=cw), 0.015)
             for cw in (-1.0, 0.0, 1.0)}
        self.assertGreater(L[1.0], 1.05 * L[0.0])
        self.assertLess(L[-1.0], L[0.0])
        Lg = lu.overlap_gaussian(lu.Bunch(1, 1e-5, 5e-8, 1e-2), lu.Bunch(1, 1e-5, 5e-8, 1e-2), 0.015)
        self.assertLess(L[1.0], Lg)                              # геометрический предел без часов не превышен
        # без часов по y crab waist ничего не меняет
        nb = dict(base, beta_y=0.0)
        self.assertAlmostEqual(lu.overlap_numeric(lu.Bunch(**nb, crab_waist=1.0), lu.Bunch(**nb, crab_waist=1.0), 0.015)
                               / lu.overlap_numeric(lu.Bunch(**nb), lu.Bunch(**nb), 0.015), 1.0, delta=1e-12)


class TestLumiParticles(unittest.TestCase):
    """Светимость по макрочастицам ≡ интегралу (статистика), Ричардсон снимает смещение оценки плотности."""

    def test_particles_vs_integral(self):
        from synchrotronsim import luminosity as lu
        sx, sy, sz, bx, by = 1e-5, 1e-6, 1e-2, 0.05, 5e-3
        ex, ey = sx * sx / bx, sy * sy / by
        for phi, ax, seed in ((0.0, 0.0, 1), (0.002, 0.5, 3)):
            b = lu.Bunch(1.0, sx, sy, sz, bx, by, ax, 0.0)
            Ln = lu.luminosity(b, b, 1.0, phi=phi)
            P1 = lu.gaussian_bunch(1500, ex, bx, ey, by, sz, alpha_x=ax, seed=seed)
            P2 = lu.gaussian_bunch(1500, ex, bx, ey, by, sz, alpha_x=ax, seed=seed + 1)
            r = lu.luminosity_from_particles(P1, P2, 1.0, 1.0, 1.0, phi=phi, kappa=0.2)
            self.assertLess(abs(r["L"] - Ln), 3.0 * r["err"], msg=f"φ={phi}")
            self.assertLess(r["err"] / Ln, 0.04)
            self.assertLess(r["L_h"], Ln)                        # без Ричардсона — занижено (σ² + h²)
        # координаты z/lag: одно и то же
        P1 = lu.gaussian_bunch(300, ex, bx, ey, by, sz, seed=7)
        P2 = lu.gaussian_bunch(300, ex, bx, ey, by, sz, seed=8)
        Q1, Q2 = P1.copy(), P2.copy()
        Q1[:, 4] *= -1; Q2[:, 4] *= -1
        a = lu.luminosity_from_particles(P1, P2, 1, 1, 1, phi=0.003)
        b = lu.luminosity_from_particles(Q1, Q2, 1, 1, 1, phi=0.003, lag=False)
        self.assertAlmostEqual(a["L"] / b["L"], 1.0, delta=1e-12)


class TestBeamBeamEffects(unittest.TestCase):
    """ξ (угол, разные частицы), связь L–ξ, точная линейная частота, бимштралунг (тождества и опубликованные числа)."""

    def test_xi(self):
        from synchrotronsim import luminosity as lu, lenses, particles as pt
        N, E = 1.7e11, 45600.0
        sx, sy, sz, bx, by, phi = 6.364e-6, 2.828e-8, 12.1e-3, 0.15, 0.8e-3, 0.015
        ex, ey = lu.xi(N, E, bx, by, sx, sy, sz, phi)
        g = pt.ELECTRON.gamma(E)
        Phi = sz * math.tan(phi) / sx
        sxe = sx * math.sqrt(1 + Phi ** 2)
        self.assertAlmostEqual(ey / (N * pt.R_E_M * by / (2 * math.pi * g * sy * (sxe + sy))), 1.0, delta=1e-8)
        self.assertAlmostEqual(ex / (N * pt.R_E_M * bx / (2 * math.pi * g * sxe * (sxe + sy))), 1.0, delta=1e-8)
        # вертикальное пересечение ≡ горизонтальному с переставленными плоскостями
        a = lu.xi(N, E, bx, by, sx, sy, sz, phi)
        b = lu.xi(N, E, by, bx, sy, sx, sz, phi, plane="y")
        self.assertAlmostEqual(a[0], b[1], delta=1e-15); self.assertAlmostEqual(a[1], b[0], delta=1e-15)
        # краб снимает угол
        self.assertEqual(lu.xi(N, E, bx, by, sx, sy, sz, phi, crab=phi), lu.xi(N, E, bx, by, sx, sy))
        # pp (LHC): ξ = −N·r_p/(4π·εn) у круглого пучка
        Ep, Np = 7e6, 1.15e11
        gp = pt.PROTON.gamma(Ep)
        eps = 3.75e-6 / math.sqrt(gp * gp - 1)
        s = math.sqrt(eps * 0.55)
        xp = lu.xi(Np, Ep, 0.55, 0.55, s, s, particle="proton", opposing_particle="proton")
        self.assertAlmostEqual(xp[0] / (-Np * pt.PROTON.classical_radius / (4 * math.pi * 3.75e-6)), 1.0, delta=1e-8)
        # p p̄ — фокусирует (античастица по умолчанию)
        self.assertGreater(lu.xi(Np, Ep, 0.55, 0.55, s, s, particle="proton")[0], 0.0)
        # связь L ↔ ξ: L по ξy ≡ L0·S (без часов)
        f, nb = 3066.8, 16640
        L = lu.lumi0(N, N, f, sx, sy, nb) / math.sqrt(1 + Phi ** 2)
        self.assertAlmostEqual(lu.lumi_from_xi(ey, by, N, f, E, nb, sy / sxe) / L, 1.0, delta=1e-10)

    def test_tune_from_xi(self):
        from synchrotronsim import luminosity as lu
        self.assertAlmostEqual(lu.tune_from_xi(0.25, 1e-6) / 1e-6, 1.0, delta=1e-5)   # первый порядок при sin μ = 1
        d = lu.tune_from_xi(0.9, 0.01)
        self.assertGreater(d, 0.0)
        mu = 2 * math.pi * (0.9 + d)
        self.assertAlmostEqual(math.cos(mu), math.cos(2 * math.pi * 0.9) - 2 * math.pi * 0.01 * math.sin(2 * math.pi * 0.9),
                               delta=1e-14)
        with self.assertRaises(ValueError):
            lu.tune_from_xi(0.49, 0.2)

    def test_beamstrahlung(self):
        """Тождества Yokoya–Chen (классические пределы) и ILC 500 ГэВ (TDR: Υ_av 0,062, D_y 24,6) — согласованность
        формул, а не точные цифры (TDR — симуляция с пинчем)."""
        from synchrotronsim import luminosity as lu, particles as pt
        E, N, sx, sy, sz = 250e3, 2e10, 474e-9, 5.9e-9, 300e-6
        bs = lu.beamstrahlung(N, E, sx, sy, sz)
        g = pt.ELECTRON.gamma(E)  # ƛ = ħc/m и α = 1/137,0359895 (как ядро) согласованы до 7e-8
        re, a = pt.R_E_M, pt.ALPHA_FS
        ups = 5 / 6 * N * re * re * g / (a * sz * (sx + sy))
        self.assertAlmostEqual(bs["upsilon"] / ups, 1.0, delta=1e-6)
        self.assertAlmostEqual(bs["n_gamma"] / (2.54 * 5 / 6 * a * re * N / (sx + sy) * lu.U0(ups)), 1.0, delta=1e-6)
        self.assertAlmostEqual(2.54 * 5 / 6, 2.12, delta=0.005)                   # «2,12·α·r_e·N/(σx+σy)»
        self.assertAlmostEqual(bs["delta_B"] / (1.24 * 25 / 36 * re ** 3 * N * N * g / (sz * (sx + sy) ** 2)
                                                * lu.U1(ups)), 1.0, delta=1e-6)
        self.assertAlmostEqual(1.24 * 25 / 36, 0.86, delta=0.005)                 # «0,86·r_e³N²γ/(σz(σx+σy)²)»
        self.assertAlmostEqual(bs["upsilon"] / 0.062, 1.0, delta=0.02)
        self.assertAlmostEqual(bs["D_y"] / 24.6, 1.0, delta=0.02)
        # D = 4π·ξ·σz/β (лоб): ξy с β = σz → D_y = 4π·ξy
        ex, ey = lu.xi(N, E, sz, sz, sx, sy)
        self.assertAlmostEqual(bs["D_y"] / (4 * math.pi * ey), 1.0, delta=1e-6)
        # угол: длина взаимодействия σz/√(1+Φ²), n_γ ∝ N/(σx√(1+Φ²)) в классическом пределе
        b2 = lu.beamstrahlung(1.7e11, 45600.0, 6.364e-6, 2.828e-8, 12.1e-3, 0.015)
        Phi = 12.1e-3 * math.tan(0.015) / 6.364e-6
        self.assertAlmostEqual(b2["l_int"], 12.1e-3 / math.sqrt(1 + Phi * Phi), delta=1e-15)
        cl = 2.54 * 5 / 6 * a * re * 1.7e11 / ((6.364e-6 + 2.828e-8) * math.sqrt(1 + Phi * Phi))
        self.assertAlmostEqual(b2["n_gamma"] / (cl * lu.U0(b2["upsilon"])), 1.0, delta=1e-6)
        # мюон: r и ƛ по массе — Υ ∝ (m_e/m)² при той же γ·…: проверка масштаба через частицу
        bm = lu.beamstrahlung(N, E * pt.M_MU_MEV / pt.M_E_MEV, sx, sy, sz, particle="mu-")
        self.assertAlmostEqual(bm["upsilon"] / bs["upsilon"], (pt.M_E_MEV / pt.M_MU_MEV) ** 2, delta=1e-6)


def _lumi_toy_ring(phi, n_slices, N, lid, tilt=0.0, rf=True, E=3000.0, sx=2e-4, sy=5e-5, sz=1e-2):
    import ring_cpp as rc
    from synchrotronsim import lattice as lt
    ang = 2 * math.pi / 16
    lat = lt.Lattice("lumi_toy", energy_mev=E, rf=(1.0, 20) if rf else None)
    for i in range(8):
        c = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.2), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
             lt.Quad("QD", 0.2, -2.2), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.5)]
        if i == 0:
            c = [lt.BeamBeam6D("IP", N, sx, sy, sz, energy_mev=E, phi=phi, n_slices=n_slices, tilt=tilt)] + c
        if i == 4 and rf:
            c = [lt.Drift(0.25), lt.Cavity("RF", volt_mv=1.0), lt.Drift(0.25)] + c[1:]
        lat.extend(c)
    return rc.CppRing(machine=lat.machine(lid), design_mev=E, nsl=8, apertures=None, backend="ext",
                      rf=dict(volt_mv=1.0, harmonic=20, phase_deg=180.0) if rf else None)


class TestLumiRing(unittest.TestCase):
    """Связь с ядром: параметры из BeamBeam6D, оптика ra.twiss; сдвиг частот трекингом ≡ точной линейной формуле
    (≤ 1 %) и ξ (первый порядок, ≤ 5 % при ξ ≤ 0,05), без и с углом Пивинского Φ = 1."""

    def test_from_ring_and_tracking(self):
        from synchrotronsim import luminosity as lu, lenses
        for k, (phi, ns, N) in enumerate(((0.0, 1, 1e9), (0.02, 61, 3e9))):
            r = _lumi_toy_ring(phi, ns, N, 7300 + k)
            self.addCleanup(r.close)
            K0 = r.element_params(0)["bb6_K"]
            res = lu.from_ring(r)
            p = res["params"]
            self.assertEqual(r.element_params(0)["bb6_K"], K0)                 # сила восстановлена
            self.assertAlmostEqual(p["strong"].n_particles / N, 1.0, delta=1e-12)
            self.assertAlmostEqual(res["Phi"], 1e-2 * math.tan(phi) / 2e-4 / math.sqrt(1.0), delta=1e-12)
            # L из параметров ≡ luminosity по тем же сгусткам; равные пучки без часов — L0·S
            self.assertAlmostEqual(res["L"] / (lu.lumi0(N, N, res["f_rev"], 2e-4, 5e-5) * res["S"]), 1.0, delta=1e-10)
            self.assertAlmostEqual(res["f_rev"] * r.circumference / 299792458.0, p["weak"].velocity, delta=1e-15)
            self.assertEqual(res["xi_lenses"], (res["xi_x"], res["xi_y"]))
            tr = lu.tune_shift_tracking(r, n_turns=1024)
            xs = (res["xi_x"], res["xi_y"])
            for i in (0, 1):
                lin = lu.tune_from_xi(tr["nu0"][i], xs[i])
                self.assertAlmostEqual(tr["dnu"][i] / lin, 1.0, delta=0.01, msg=f"φ={phi} {'xy'[i]}")
                self.assertAlmostEqual(tr["dnu"][i] / xs[i], 1.0, delta=0.05, msg=f"φ={phi} {'xy'[i]}")
                self.assertAlmostEqual(tr["dnu_matrix"][i] / lin, 1.0, delta=0.005)
            self.assertIn("beamstrahlung", res)

    def test_vertical_crossing_and_checks(self):
        """Крен π/2 — вертикальное пересечение: размеры в лаборатории переставлены, Φ — по σy; ошибки входа."""
        from synchrotronsim import luminosity as lu
        import warnings
        r = _lumi_toy_ring(0.005, 21, 1e9, 7310, tilt=math.pi / 2)
        self.addCleanup(r.close)
        p = lu.ip_params(r)
        self.assertEqual(p["plane"], "y")
        self.assertEqual((p["strong"].sigma_x, p["strong"].sigma_y), (5e-5, 2e-4))     # элемент: sx = 2e-4 вдоль y
        res = lu.from_ring(r)
        self.assertAlmostEqual(res["Phi"], 1e-2 * math.tan(0.005) / 2e-4, delta=1e-12)
        self.assertAlmostEqual(res["xi_x"], lu.xi(1e9, 3000.0, p["twiss"]["betax"], p["twiss"]["betay"], 5e-5, 2e-4,
                                                  1e-2, 0.005, plane="y")[0], delta=1e-15)
        with self.assertRaises(ValueError):
            lu.ip_params(r, element="NOPE")
        with self.assertRaises(ValueError):                    # pp-встречный против e− кольца — знак силы
            lu.ip_params(r, opposing_particle="electron")
        r2 = _lumi_toy_ring(0.02, 5, 1e9, 7311, rf=False)
        self.addCleanup(r2.close)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            lu.tune_shift_tracking(r2, n_turns=64)
        self.assertTrue(any("ВЧ" in str(x.message) for x in w))


# ─── Линейная аналитика на C++ (src/analytic_linear.h) против Python-эталона ring_matrix ───


def _anfodo(E=1000.0, particle=None, extras=True, rf=(1.0, 20)):
    """FODO конструктора: BPM, корректоры (толстый и тонкий), секступоли, изгибы с гранями/фринджем/градиентом;
    extras — скью-квадруполь, тонкий мультиполь (нормальный и скью 1–2), соленоид, матричный элемент с T, вещество."""
    from synchrotronsim import lattice as lt
    n = 8
    lat = lt.Lattice("F", energy_mev=E, rf=rf, particle=particle, line=False)
    for i in range(n):
        c = [lt.Quad("QF", 0.3, 1.2), lt.Drift(0.3), lt.Sext("SF", 0.1, 3.0), lt.Drift(0.2),
             lt.Bend("B", 1.0, 2 * math.pi / (2 * n), e1=0.05, e2=0.03, k1=-0.05, lf1=0.04, lf2=0.04), lt.Drift(0.4),
             lt.Quad("QD", 0.3, -1.2), lt.Drift(0.2), lt.Sext("SD", 0.1, -4.0), lt.Drift(0.2),
             lt.Bend("B", 1.0, 2 * math.pi / (2 * n)), lt.Drift(0.3), lt.Monitor("BPM"), lt.Kicker("HC", 0.1),
             lt.Drift(0.2)]
        if extras and i == 1:
            c += [lt.Quad("QS", 0.2, 0.0), lt.Multipole("MT", 0.0, knl={1: 0.02, 2: 0.5}, ksl={1: 0.01, 2: 0.2}),
                  lt.Solenoid("SOL", 0.5, 0.3), lt.Drift(0.1)]
        if extras and i == 2:
            T = np.zeros((6, 6, 6)); T[1, 0, 0] = 0.3; T[1, 0, 5] = -0.4; T[3, 2, 5] = 0.2; T[0, 1, 5] = 0.1
            R = np.eye(6); R[0, 1] = 0.2; R[2, 3] = 0.2
            c += [lt.Matrix("MX", 0.2, R=R, T=T), lt.Drift(0.1), lt.Kicker("HT", 0.0)]
        if extras and i == 3 and particle is None:
            c += [lt.Matter("FOIL", 0.05, "Al", thickness=1e-5, scatter=False), lt.Drift(0.1)]
        lat.extend(c)
    return lat


class _AnCmp:
    """Сверка C++ ↔ эталон на одном кольце."""

    def ring(self, lat, lid, **kw):
        import ring_cpp as rc
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = rc.CppRing(machine=lat.machine(lid), design_mev=float(lat.energy_mev), nsl=8, apertures=None,
                           backend=kw.pop("backend", "ext"),
                           rf=dict(volt_mv=lat.rf[0], harmonic=lat.rf[1]) if lat.rf else None, **kw)
        self.addCleanup(r.close)
        return r

    def check(self, r, rad=True, chroma=True, tol=1e-12):
        import ring_matrix as rm
        lc, lp = rm.line_matrices(r, engine="cpp"), rm.line_matrices(r, engine="py")
        self.assertEqual(type(lc).__name__, "_LM")                   # считало ядро, не эталон
        self.assertEqual(set(lc), set(lp))
        for k in ("C", "R", "one_turn_C", "one_turn_R", "s"):
            self.assertLess(np.max(np.abs(lc[k] - lp[k])), tol, k)
        tc, tp = rm.twiss(r, engine="cpp"), rm.twiss(r, lp)
        self.assertEqual(list(tc), list(tp))
        for k in ("betax", "betay"):
            self.assertLess(np.max(np.abs(tc[k] / tp[k] - 1)), tol, k)
        for k in ("alphax", "alphay", "psix", "psiy", "etax", "etaxp", "etay", "etayp", "closed_orbit"):
            self.assertLess(np.max(np.abs(np.asarray(tc[k]) - np.asarray(tp[k]))), 10 * tol, k)
        for k in ("nux", "nuy"):
            self.assertLess(abs(tc[k] / tp[k] - 1), tol, k)
        if np.isfinite(tp["alphac"]):
            self.assertLess(abs(tc["alphac"] / tp["alphac"] - 1), 1e-10)
        if chroma:
            cc, cp = rm.chromaticity(r, engine="cpp"), rm.chromaticity(r, engine="py")
            self.assertEqual(cc["tilt_coupled"], cp["tilt_coupled"])
            for k in ("xi_x", "xi_y"):
                if np.isfinite(cp[k]):
                    self.assertLess(abs(cc[k] - cp[k]), tol * max(1.0, abs(cp[k])), k)
                else:
                    self.assertTrue(math.isnan(cc[k]))
        if rad:
            rc_, rp = rm.radiation_integrals(r, engine="cpp"), rm.radiation_integrals(r, engine="py")
            self.assertEqual(list(rc_), list(rp))
            for k, v in rp.items():
                if isinstance(v, float) and math.isfinite(v) and v:
                    self.assertLess(abs(rc_[k] / v - 1), 1e-11, k)
                elif isinstance(v, float) and math.isnan(v):
                    self.assertTrue(math.isnan(rc_[k]), k)
                else:
                    self.assertEqual(rc_[k], v, k)
        return lc


class TestAnalyticCpp(_AnCmp, unittest.TestCase):
    """C++-аналитика ≡ Python-эталон (≤1e-12), ext ≡ pipe бит в бит, хроматизм ≡ точному ДА (ring_map)."""

    def test_siberia_cpp_equals_py_and_pipe(self):
        import ring_cpp as rc
        out = {}
        for be in ("ext", "pipe"):
            r = rc.CppRing(2, backend=be)
            self.addCleanup(r.close)
            out[be] = self.check(r)
        self.assertTrue(np.array_equal(out["ext"]["R"], out["pipe"]["R"]))
        self.assertTrue(np.array_equal(out["ext"]["C"], out["pipe"]["C"]))
        for k in ("betax", "psiy", "etax"):
            self.assertTrue(np.array_equal(out["ext"]._tw[k], out["pipe"]._tw[k]))

    def test_chromaticity_equals_exact_map(self):
        import ring_cpp as rc, ring_map as rmap, ring_matrix as rm
        r = rc.CppRing(2)
        self.addCleanup(r.close)
        c = rm.chromaticity(r)
        RM = rmap.RingMap(r, order=3)
        ch = RM.chromaticity(RM.one_turn())
        self.assertLess(abs(c["xi_x"] / ch["xi_x"][1] - 1), 1e-10)
        self.assertLess(abs(c["xi_y"] / ch["xi_y"][1] - 1), 1e-10)

    def test_builder_ring_all_elements(self):
        self.check(self.ring(_anfodo(), 3001))

    def test_perturbations_fse_edge_order2(self):
        for eo in (1, 2):
            r = self.ring(_anfodo(), 3002 + eo, edge_order=eo)
            names = list(r.names)
            j = lambda nm, k=0: [i for i, d in enumerate(names) if d == nm][k]
            r.apply_perturb(kicks=[(j("HC"), 2e-4), (j("QF", 2), 1e-4)], vkicks=[(j("HC", 3), -1e-4), (j("SF", 1), 5e-5)],
                            dsks=[(j("QS"), 0.05), (j("SD", 4), 0.03)], fses=[(j("B", 5), 1e-3)], dk2s=[(j("SF", 2), 0.5)])
            r._be.cmd("DMN2", j("QD", 1), 0.7); r._be.cmd("DMS2", j("QF", 4), 0.4); r._be.cmd("DMN1", j("B", 7), 0.01)
            r._py = None
            self.check(r)

    def test_fse_reference_matches_tracking(self):
        """Эталон теперь видит FSE (раньше молча нет): орбита по C ≈ трекинговой замкнутой (nsl = 60)."""
        import ring_analysis as ra, ring_cpp as rc, ring_matrix as rm
        lat = _anfodo(extras=False, rf=None)
        r = rc.CppRing(machine=lat.machine(3005), design_mev=1000.0, nsl=60, apertures=None, backend="ext")
        self.addCleanup(r.close)
        jb = [i for i, d in enumerate(r.names) if d == "B"][3]
        r.apply_perturb(fses=[(jb, 1e-3)]); r._py = None
        lm = rm.line_matrices(r, engine="py")
        co = rm.closed_orbit(lm["one_turn_C"], lm["one_turn_R"])
        orb = ra.closed_orbit(r)
        self.assertGreater(abs(orb[0]), 1e-4)
        self.assertLess(abs(co[0] / orb[0] - 1), 1e-3)
        self.assertLess(abs(rm.closed_orbit(*(lambda l: (l["one_turn_C"], l["one_turn_R"]))(
            rm.line_matrices(r, engine="cpp")))[0] - co[0]), 1e-15)

    def test_nonplanar(self):
        import test_synchrotronsim as T, ring_map as rmap, ring_matrix as rm
        for kind, lid in (("dogleg", 3010), ("vertical", 3011)):
            r = self.ring(T._ring3d(kind), lid)
            self.check(r)
            c = rm.chromaticity(r)
            RM = rmap.RingMap(r, order=3)
            ch = RM.chromaticity(RM.one_turn())
            self.assertLess(abs(c["xi_x"] - ch["xi_x"][1]), 1e-10, kind)
            self.assertLess(abs(c["xi_y"] - ch["xi_y"][1]), 1e-10, kind)
        r = self.ring(T._ring3d("tilt45"), 3012)
        self.check(r)
        c = rm.chromaticity(r)
        self.assertTrue(c["tilt_coupled"]); self.assertTrue(math.isnan(c["xi_x"]))
        self.assertTrue(rm.radiation_integrals(r)["coupled_bends"])

    def test_proton_below_transition(self):
        import ring_matrix as rm
        r = self.ring(_anfodo(particle="proton", rf=(0.05, 20)), 3020)
        self.check(r)
        ri = rm.radiation_integrals(r)
        self.assertEqual(ri["particle"], "proton")
        self.assertLess(ri["eta"], 0.0)                                  # ниже перехода
        self.assertLess(ri["phi_s"], 90.0)                               # острая синхронная фаза
        self.assertGreater(ri["Qs"], 0.0)

    def test_open_line(self):
        import ring_matrix as rm
        from synchrotronsim import lattice as lt
        els = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(1.0), lt.Bend("BV", 1.0, 0.1, tilt=math.pi / 2),
               lt.Drift(0.5), lt.Quad("QD", 0.2, -2.5), lt.Drift(1.0), lt.Bend("BT", 0.8, 0.12, tilt=0.3),
               lt.Drift(0.5), lt.Sext("S", 0.1, 2.0), lt.Drift(0.5)]
        lat = lt.Lattice("ln", els, energy_mev=3000.0, line=True)
        for t0 in (dict(beta_x=5.0, alpha_x=-0.5, beta_y=3.0, alpha_y=0.4, eta_x=0.01), None):
            r = self.ring(lat, 3030, twiss0=t0)
            self.assertNotEqual(r.end_tilt, 0.0)
            self.check(r, rad=False, chroma=False)
            tw = rm.twiss(r)
            self.assertEqual(tw["twiss0_source"], "задан" if t0 else "periodic")
            self.assertTrue(math.isnan(tw["alphac"]))
            with self.assertRaises(ValueError):
                rm.radiation_integrals(r)
            with self.assertRaises(ValueError):
                rm.chromaticity(r)
        r = self.ring(lat, 3031, twiss0=dict(beta_x=-1.0, alpha_x=0.0, beta_y=1.0, alpha_y=0.0))
        with self.assertRaises(ValueError):                              # ошибка — та же, что у эталона
            rm.twiss(r)

    def test_unstable_and_unsupported_fall_back(self):
        """Ошибки и неподдержанные элементы — через эталон: те же исключения и числа."""
        import ring_cpp as rc, ring_matrix as rm
        from synchrotronsim import lattice as lt
        r = rc.CppRing(3)                                                # SP1 в БД: кольцо, неустойчиво по x
        self.addCleanup(r.close)
        rm.line_matrices(r)
        with self.assertRaises(RuntimeError):
            rm.twiss(r)
        lat = _anfodo(extras=False)
        lat.elements.insert(3, lt.GaussLens("GL", 1e-4, 1e-3))
        r = self.ring(lat, 3040)
        lc = rm.line_matrices(r)
        self.assertNotEqual(type(lc).__name__, "_LM")                    # линза — эталон
        self.assertTrue(np.array_equal(lc["R"], rm.line_matrices(r, engine="py")["R"]))

    def test_engine_switch(self):
        import ring_cpp as rc, ring_matrix as rm
        r = rc.CppRing(2)
        self.addCleanup(r.close)
        self.assertEqual(type(rm.line_matrices(r)).__name__, "_LM")
        self.assertEqual(type(rm.line_matrices(r, engine="py")), dict)
        os.environ["SS_ANALYTIC"] = "py"
        try:
            self.assertEqual(type(rm.line_matrices(r)), dict)
        finally:
            del os.environ["SS_ANALYTIC"]
        with self.assertRaises(ValueError):
            rm.line_matrices(r, engine="fortran")

    def test_sila26_fast(self):
        """СИЛА-26 (4882 элемента): матрицы + Твисс и интегралы — единицы–десяток мс (эталон ~1–2 с)."""
        import time, ring_cpp as rc, ring_matrix as rm
        r = rc.CppRing(26)
        self.addCleanup(r.close)
        rm.twiss(r); rm.radiation_integrals(r)
        t = time.perf_counter(); tw = rm.twiss(r); t_tw = time.perf_counter() - t
        t = time.perf_counter(); ri = rm.radiation_integrals(r); t_ri = time.perf_counter() - t
        self.assertAlmostEqual(tw["nux"], 95.230, delta=0.01)
        self.assertAlmostEqual(ri["ex0"] * 1e12, 38.49, delta=0.05)
        self.assertLess(t_tw, 0.1); self.assertLess(t_ri, 0.1)          # с запасом на загруженную машину


# ─── Отображение оборота рядами на C++ (src/analytic_map.h) против Python-эталона ring_map ───

def _map_diff(da, Mc, Mp):
    """Сверка рядов с учётом масштаба: max по (выход, степень ≥ 1) |Δ| / max |коэф. блока эталона|; свободные
    члены — абсолютная разность (у кольца это шум округлений положений граней, ~1e-11 м у СИЛА-26)."""
    rel, const = 0.0, 0.0
    for i in range(6):
        for d in range(da.N + 1):
            sel = da.deg == d
            a, b = np.asarray(Mc[i])[sel], np.asarray(Mp[i])[sel]
            if d == 0:
                const = max(const, float(np.max(np.abs(a - b))))
                continue
            sc = float(np.max(np.abs(b)))
            rel = max(rel, float(np.max(np.abs(a - b))) / sc if sc else float(np.max(np.abs(a))))
    return rel, const


class _MapCmp:
    """C++ ≡ эталон на одном кольце (ряды оборота, хроматизм рядами, αc, нормальная форма)."""
    TOL = 1e-11

    def ring(self, lat, lid, **kw):
        import ring_cpp as rc
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = rc.CppRing(machine=lat.machine(lid), design_mev=float(lat.energy_mev), nsl=kw.pop("nsl", 8),
                           apertures=None, backend=kw.pop("backend", "ext"),
                           rf=dict(volt_mv=lat.rf[0], harmonic=lat.rf[1]) if lat.rf else None, **kw)
        self.addCleanup(r.close)
        return r

    def check(self, r, order=3, slices=(None, "ring", 3), tol=None):
        import ring_map as rmap
        tol = tol or self.TOL
        out = {}
        for sl in slices:
            Rc, Rp = rmap.RingMap(r, order, slices=sl, engine="cpp"), rmap.RingMap(r, order, slices=sl, engine="py")
            Mc = Rc._cpp_one_turn()
            self.assertIsNotNone(Mc, "C++-оборот не посчитан")
            Mp = Rp.one_turn()
            rel, const = _map_diff(Rc.da, Mc, Mp)
            self.assertLess(rel, tol, f"slices={sl}")
            self.assertLess(const, 1e-12, f"slices={sl}")
            out[sl] = Mc
        return out


class TestRingMapCpp(_MapCmp, unittest.TestCase):
    """ring_map.RingMap(engine="cpp") ≡ эталону: Сибирь, FODO конструктора со всеми элементами, возмущения, FSE,
    грань 2-го порядка, неплоские решётки, протон, открытая линия; ext ≡ pipe бит в бит; неподдержанное — эталоном."""

    def test_siberia_orders_slices_and_pipe(self):
        import ring_cpp as rc, ring_map as rmap
        res = {}
        for be in ("ext", "pipe"):
            r = rc.CppRing(2, backend=be)
            self.addCleanup(r.close)
            res[be] = self.check(r, order=3)
        for sl in res["ext"]:
            for a, b in zip(res["ext"][sl], res["pipe"][sl]):
                self.assertTrue(np.array_equal(a, b), f"ext ≠ pipe, slices={sl}")
        r = rc.CppRing(2, backend="ext"); self.addCleanup(r.close)
        self.check(r, order=4, slices=(None,))
        nc, npy = rmap.normal_form(r, 4, engine="cpp"), rmap.normal_form(r, 4, engine="py")
        for k in ("nux", "nuy", "dnux/dJx", "dnux/dJy", "dnuy/dJy"):
            self.assertLess(abs(nc[k] / npy[k] - 1), 1e-9, k)

    def test_builder_all_elements(self):
        import test_synchrotronsim as T
        r = self.ring(T._anfodo(), 3101)
        self.check(r, order=4, slices=(None,))
        self.check(r, order=3)

    def test_perturbations_fse_edge_order2(self):
        import test_synchrotronsim as T
        for eo in (1, 2):
            r = self.ring(T._anfodo(), 3102 + eo, edge_order=eo)
            names = list(r.names)
            j = lambda nm, k=0: [i for i, d in enumerate(names) if d == nm][k]
            r.apply_perturb(kicks=[(j("HC"), 2e-4), (j("QF", 2), 1e-4)], vkicks=[(j("HC", 3), -1e-4), (j("SF", 1), 5e-5)],
                            dsks=[(j("QS"), 0.05), (j("SD", 4), 0.03)], fses=[(j("B", 5), 1e-3)], dk2s=[(j("SF", 2), 0.5)])
            r._be.cmd("DMN2", j("QD", 1), 0.7); r._be.cmd("DMS2", j("QF", 4), 0.4); r._be.cmd("DMN1", j("B", 7), 0.01)
            r._py = None
            self.check(r, order=3)

    def test_fse_and_edge2_reference_matches_tracking(self):
        """Эталон теперь видит FSE и грань 2-го порядка (раньше FSE молча не было, грань — 1-го порядка): линейная
        и квадратичная части оборота (slices="ring") ≡ разностям трекинга ядра."""
        import test_synchrotronsim as T, ring_map as rmap
        for eo in (1, 2):
            lat = T._anfodo(extras=False, rf=None)
            r = self.ring(lat, 3110 + eo, edge_order=eo)
            jb = [i for i, d in enumerate(r.names) if d == "B"][3]
            r.apply_perturb(fses=[(jb, 2e-3)]); r._py = None
            M = rmap.RingMap(r, 3, slices="ring", engine="py").one_turn()
            da = rmap.DA(6, 3)
            h = 1e-5
            for v, pl in ((0, "x"), (2, "y")):
                Z = np.zeros((3, 6)); Z[1, v] = h; Z[2, v] = -h
                out = r.track(Z, 1)
                e = [0] * 6; e[v] = 2
                second = (out[1] + out[2] - 2 * out[0]) / (2 * h * h)        # ∂²/∂z_v² ÷ 2 трекинга
                for i in (0, 1, 2, 3):
                    c = da.coef(M[i], e)
                    self.assertLess(abs(second[i] - c), 1e-4 * max(1.0, abs(c)), (eo, pl, i))
                self.assertLess(abs(out[0][0] - M[0][0]), 1e-12)

    def test_nonplanar(self):
        import test_synchrotronsim as T, ring_map as rmap, ring_matrix as rm
        for kind, lid in (("dogleg", 3120), ("vertical", 3121), ("tilt45", 3122)):
            r = self.ring(T._ring3d(kind), lid)
            self.check(r, order=3, slices=(None, "ring"))
            if kind != "tilt45":
                c = rm.chromaticity(r, engine="cpp")
                RM = rmap.RingMap(r, order=3, engine="cpp")
                ch = RM.chromaticity(RM.one_turn())
                self.assertLess(abs(c["xi_x"] - ch["xi_x"][1]), 1e-10, kind)
                self.assertLess(abs(c["xi_y"] - ch["xi_y"][1]), 1e-10, kind)

    def test_proton_and_matter_dedx(self):
        import test_synchrotronsim as T, ring_map as rmap
        from synchrotronsim import lattice as lt
        lat = T._anfodo(particle="proton", rf=(0.05, 20))
        lat.extend([lt.Matter("FOILP", 0.05, "Al", thickness=1e-4, scatter=False, dedx=400.0), lt.Drift(0.1)])
        r = self.ring(lat, 3130)
        self.check(r, order=3)
        sc, sp = (rmap.RingMap(r, 3, engine=e).slip_factor() for e in ("cpp", "py"))
        self.assertEqual(sc["below_transition"], sp["below_transition"])
        self.assertLess(abs(sc["eta0"] / sp["eta0"] - 1), 1e-9)
        self.assertLess(abs(sc["alpha1"] / sp["alpha1"] - 1), 1e-9)

    def test_open_line(self):
        from synchrotronsim import lattice as lt
        line = lt.Lattice("t", [lt.Drift(0.5), lt.Quad("QF", 0.2, 1.0), lt.Drift(0.3), lt.Sext("SX", 0.1, 20.0),
                                lt.Bend("BT", 0.8, 0.12, tilt=0.3, e1=0.03), lt.Drift(0.5)], energy_mev=3000.0, line=True)
        r = self.ring(line, 3140, nsl=20)
        self.check(r, order=4)

    def test_unsupported_falls_back(self):
        """Линза-пучок ядром рядами не считается — RingMap молча берёт эталон (результат = engine="py")."""
        import test_synchrotronsim as T, ring_map as rmap
        from synchrotronsim import lattice as lt
        lat = T._anfodo(extras=False)
        lat.extend([lt.GaussLens("GL", 1e-4, 1e-3, 1.5e-3), lt.Drift(0.1)])
        r = self.ring(lat, 3150)
        R = rmap.RingMap(r, 2, engine="cpp")
        self.assertIsNone(R._cpp_one_turn())
        for a, b in zip(R.one_turn(), rmap.RingMap(r, 2, engine="py").one_turn()):
            self.assertTrue(np.array_equal(a, b))

    def test_tracking_unchanged(self):
        """Ядро трекинга не тронуто: оборот Сибири ext ≡ pipe и прежним числам ring_map-эталона по разностям."""
        import ring_cpp as rc
        Z = np.array([[1e-4, 0, 1e-4, 0, 0, 1e-4], [-2e-4, 1e-5, 0, 2e-5, 0, 0]])
        out = []
        for be in ("ext", "pipe"):
            r = rc.CppRing(2, backend=be); self.addCleanup(r.close)
            out.append(r.track(Z, 3))
        self.assertTrue(np.array_equal(out[0], out[1]))


@unittest.skipUnless(os.environ.get("SS_HEAVY"), "СИЛА-26: эталон порядка 4 — ~30 с (SS_HEAVY=1)")
class TestRingMapCppSila26(_MapCmp, unittest.TestCase):
    """СИЛА-26 (4882 элемента): ряды ≡ эталону с учётом масштаба; хроматизм и ADTS — до ~1e-12."""

    def test_sila26(self):
        import ring_cpp as rc, ring_map as rmap
        r = rc.CppRing(26, backend="ext"); self.addCleanup(r.close)
        self.check(r, order=3, slices=(None,), tol=1e-10)
        Rc, Rp = rmap.RingMap(r, 4, engine="cpp"), rmap.RingMap(r, 4, engine="py")
        Mc, Mp = Rc.one_turn(), Rp.one_turn()
        cc, cp = Rc.chromaticity(Mc), Rp.chromaticity(Mp)
        for k in ("xi_x", "xi_y"):
            np.testing.assert_allclose(cc[k], cp[k], rtol=1e-10)
        nc, npy = rmap.normal_form(r, 4, rmap=Rc), rmap.normal_form(r, 4, rmap=Rp)
        for k in ("dnux/dJx", "dnux/dJy", "dnuy/dJx", "dnuy/dJy"):
            self.assertLess(abs(nc[k] / npy[k] - 1), 1e-9, k)


class TestLatticeToLte(unittest.TestCase):
    """Lattice.to_lte — запись .lte elegant: from_lte(to_lte(lat)) — та же решётка (поля элементов бит в бит),
    одинаковые элементы — одно определение, разные с одним именем — имя_2; непредставимое — ValueError."""

    def _lat(self):
        from synchrotronsim import lattice as lt
        sup = [lt.Drift(1.0), lt.Monitor("BPM"), lt.Quad("QF", 0.3, 1.2), lt.Kicker("CH", 0.1, hkick=1e-4),
               lt.Drift(0.4), lt.Bend("B", 1.5, 2 * math.pi / 16, e1=0.01, e2=0.02, k1=-0.1, lf1=0.04, lf2=0.02),
               lt.Sext("SF", 0.1, 30.0, tilt=0.1), lt.Oct("OC", 0.1, -100.0, n_slices=4),
               lt.Multipole("MT", 0.2, knl={4: 50.0}), lt.Drift(0.5), lt.Quad("QD", 0.3, -1.2, hkick=2e-5),
               lt.Drift(0.4), lt.Bend("B", 1.5, 2 * math.pi / 16), lt.Drift(0.5)]
        return lt.Lattice("fodo", 8 * sup, energy_mev=1000.0)

    def test_roundtrip(self):
        import tempfile
        from synchrotronsim import lattice as lt
        lat = self._lat()
        with tempfile.TemporaryDirectory() as d:
            p = lat.to_lte(os.path.join(d, "x", "fodo.lte"))
            with open(p, encoding="utf-8") as fh:
                txt = fh.read()
            back = lt.from_lte(p, energy_mev=1000.0)
        self.assertEqual(len(back.elements), len(lat.elements))
        self.assertEqual(txt.count("\nB: CSBEND"), 1)
        self.assertEqual(txt.count("\nB_2: CSBEND"), 1)           # другой изгиб с тем же именем
        self.assertEqual(txt.count("\nD: DRIF"), 1)               # дрейфы без имени — D, D_2, D_3
        self.assertEqual(txt.count(": DRIF"), 3)
        for a, b in zip(lat.elements, back.elements):
            for f in ("kind", "L", "angle", "k1", "k2", "k3", "e1", "e2", "lf1", "lf2", "tilt", "hkick", "vkick",
                      "n_slices", "knl"):
                av, bv = getattr(a, f), getattr(b, f)
                if f == "knl":
                    self.assertEqual(set(av), set(bv))
                    for n in av:
                        self.assertAlmostEqual(av[n], bv[n], delta=1e-12 * abs(av[n]))
                else:
                    self.assertEqual(av, bv, (a.name, f))

    def test_unsupported(self):
        import tempfile
        from synchrotronsim import lattice as lt
        lat = lt.Lattice("c", [lt.Drift(1.0), lt.Cavity("RF", 0.0, volt_mv=1.0)], energy_mev=1000.0)
        with tempfile.TemporaryDirectory() as d, self.assertRaises(ValueError):
            lat.to_lte(os.path.join(d, "c.lte"))


class TestUndulatorPlacement(unittest.TestCase):
    """Ондуляторы отдельно от решётки: UndulatorType (файл устройства .lte с параметрами типа), Lattice.straights,
    with_undulators по манифесту (промежуток, сдвиг центра от входа, зазор), зазоры ручками ядра."""

    def tearDown(self):                                   # модель ондулятора общая на процесс — вернуть CPMU18 СИЛА
        from synchrotronsim import lattice as lt
        lt.undulator_model(reset=True)

    @staticmethod
    def _base():
        from synchrotronsim import lattice as lt
        sup = [lt.Drift(1.5, "DS"), lt.Monitor("BPM"), lt.Quad("QF", 0.3, 1.2), lt.Drift(0.4),
               lt.Bend("B", 1.5, 2 * math.pi / 16), lt.Drift(0.5), lt.Quad("QD", 0.3, -1.2), lt.Drift(0.4),
               lt.Bend("B", 1.5, 2 * math.pi / 16), lt.Drift(0.5), lt.Monitor("BPM"), lt.Drift(1.5, "DS")]
        return lt.Lattice("ring", 8 * sup, energy_mev=3000.0)

    def test_straights(self):
        st = self._base().straights()
        self.assertEqual(len(st), 8)                       # 7 внутренних по 3 м + 1 через начало кольца
        self.assertEqual([d["id"] for d in st[:2]], ["S01", "S02"])
        self.assertTrue(st[-1]["wrap"]); self.assertFalse(st[0]["wrap"])
        for d in st:
            self.assertAlmostEqual(d["length"], 3.0, places=12)

    def test_type_file_roundtrip(self):
        import tempfile
        from synchrotronsim import lattice as lt
        t = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
        with tempfile.TemporaryDirectory() as d:
            p = t.to_lte(os.path.join(d, "cpmu18.lte"), energy_mev=3000.0)
            t2 = lt.UndulatorType.from_lte(p)
            dev = lt.from_lte(p, energy_mev=3000.0)
        self.assertEqual((t2.name, t2.period, t2.n_periods, t2.B0_ref, t2.gap_ref, t2.energy_mev),
                         (t.name, t.period, t.n_periods, t.B0_ref, t.gap_ref, 3000.0))
        self.assertAlmostEqual(dev.length, t.length, places=12)
        self.assertEqual(sum(e.kind == "dipole" for e in dev.elements), 60)
        F = lambda e: (e.kind, e.L, e.angle, e.e1, e.e2, e.n_slices, e.dev if e.kind == "dipole" else "")
        for E in (3000.0, 6000.0):                        # решётка из файла ≡ модели, в т. ч. при другой энергии
            self.assertEqual([F(e) for e in t2.elements(E, "X")], [F(e) for e in t.elements(E, "X")])

    def test_explicit_poles(self):
        """Решётка ондулятора, заданная явно (свои имена): роли полюсов по порядку и знаку, вставляется как есть."""
        from synchrotronsim import lattice as lt
        from synchrotronsim.passport import ring_of
        import ring_matrix as rm
        gen = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
        src = gen.elements(3000.0)
        mine = [lt.Drift(e.L, "G") if e.kind == "drift" else
                lt.Bend(f"P{k}", e.L, e.angle, e1=e.e1, e2=e.e2, n_slices=1) for k, e in enumerate(src)]
        t = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0, poles=mine, energy_mev=3000.0)
        self.assertEqual([e.dev for e in t.elements(3000.0) if e.kind == "dipole"],
                         [e.dev for e in src if e.kind == "dipole"])
        pl = [dict(name="UA", type="CPMU18", straight="S03", offset=0.5, gap=7.0)]
        nus = []
        for tt in (gen, t):
            lat = self._base().with_undulators(pl, tt)
            r = ring_of(lat.machine()); lat.set_undulator_gaps(r)
            nus.append(rm.twiss(r)["nuy"])
        self.assertEqual(nus[0], nus[1])
        with self.assertRaises(ValueError):
            lt.UndulatorType("X", 0.018, 30, 1.1, poles=mine)              # нет энергии явной решётки
        with self.assertRaises(ValueError):
            lt.UndulatorType("X", 0.018, 30, 1.1, poles=mine + [lt.Quad("Q", 0.1, 1.0)], energy_mev=3000.0)

    def test_insert_offset_and_gaps(self):
        from synchrotronsim import lattice as lt
        from synchrotronsim.passport import ring_of
        import ring_matrix as rm
        base = self._base()
        t = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
        pl = [dict(name="UA", type="CPMU18", straight="S03", offset=0.5, gap=5.0),
              dict(name="UB", type="CPMU18", straight="S01", offset="center", gap=12.0),
              dict(name="UC", type="CPMU18", straight="S05", offset=1.0, gap=8.0, on=False)]
        lat = base.with_undulators(pl, t)
        self.assertEqual(len(base.elements), 8 * 12)           # исходная решётка не меняется
        self.assertAlmostEqual(lat.length, base.length, places=9)
        self.assertEqual([u["name"] for u in lat.undulators], ["UB", "UA"])     # порядок вдоль кольца
        self.assertEqual([u["id"] for u in lat.undulators], ["und_01", "und_02"])
        st = {d["id"]: d for d in base.straights()}
        s_in, s = {}, 0.0
        for e in lat.elements:                                 # центр UA: 0,5 м от входа S03
            if e.group == "UA" and "first" not in s_in:
                s_in["first"] = s
            if e.group == "UA":
                s_in["last"] = s + e.L
            s += e.L
        hdh = lat.elements[[k for k, e in enumerate(lat.elements) if e.group == "UA"][0] - 1].L
        self.assertAlmostEqual(0.5 * (s_in["first"] - hdh + s_in["last"] + hdh) - st["S03"]["s_start"], 0.5,
                               places=9)
        ring = ring_of(lat.machine())
        nu5 = rm.twiss(ring)["nuy"]
        got = lat.set_undulator_gaps(ring)                     # по манифесту: UB 12 мм, UA 5 мм
        self.assertEqual(got, {"und_01": 12.0, "und_02": 5.0})
        lat.set_undulator_gaps(ring, 40.0)                     # поле ×1e-3 — почти как без ондуляторов
        nu0 = rm.twiss(ring_of(base.machine()))["nuy"]
        self.assertAlmostEqual(rm.twiss(ring)["nuy"], nu0, delta=1e-7)
        lat.set_undulator_gaps(ring, {"UA": 5.0, "UB": 5.0})
        self.assertAlmostEqual(rm.twiss(ring)["nuy"], nu5, delta=1e-12)
        self.assertGreater(nu5 - nu0, 1e-5)                    # вертикальная фокусировка ондуляторов
        with self.assertRaises(ValueError):
            lat.set_undulator_gaps(ring, {"UZ": 5.0})

    def test_errors(self):
        from synchrotronsim import lattice as lt
        base, t = self._base(), lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
        bad = [[dict(name="U", type="CPMU18", straight="S02", offset=0.2, gap=5.0)],          # не помещается
               [dict(name="U", type="X", straight="S02", offset="center", gap=5.0)],          # нет типа
               [dict(name="U", type="CPMU18", straight="S99", offset="center", gap=5.0)],     # нет промежутка
               [dict(name="U", type="CPMU18", straight="S02", offset="center", gap=5.0),
                dict(name="V", type="CPMU18", straight="S02", offset="center", gap=5.0)],     # занят
               [dict(name="U", type="CPMU18", straight="S08", offset="center", gap=5.0)]]     # через s = 0
        for pl in bad:
            with self.assertRaises(ValueError):
                base.with_undulators(pl, t)
        ok = base.with_undulators([dict(name="U", type="CPMU18", straight="S08", offset=2.5, gap=5.0)], t)
        self.assertEqual(len(ok.undulators), 1)                # в начальной части промежутка через s = 0

    def test_manifest_file(self):
        import tempfile
        from synchrotronsim import lattice as lt
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "m.csv")
            with open(p, "w", encoding="utf-8") as fh:
                fh.write("name;type;straight;offset_m;gap_mm;on\n# комментарий\nU1;CPMU18;S02;1,25;7,5;1\n"
                         "U2;CPMU18;S04;center;;0\n")
            rows = lt.read_placements(p)
        self.assertEqual(rows[0], dict(name="U1", type="CPMU18", straight="S02", offset=1.25, gap=7.5, on=True))
        self.assertEqual(rows[1]["offset"], "center"); self.assertIsNone(rows[1]["gap"]); self.assertFalse(rows[1]["on"])
        with tempfile.TemporaryDirectory() as d:                   # запись ↔ чтение
            p = lt.write_placements(os.path.join(d, "x", "m.csv"), rows, header=["СИЛА-26, проба"])
            self.assertEqual(lt.read_placements(p), rows)
            with open(p, encoding="utf-8") as fh:
                txt = fh.read()
        self.assertTrue(txt.startswith("# СИЛА-26, проба\n"))
        self.assertIn("U1;CPMU18;S02;1,25;7,5;1", txt)


class TestScreenManifest(unittest.TestCase):
    """Манифест экранов: read_screens/write_screens (формат undulators/screens.csv), Lattice.add_screens, изгиб
    «ИМЯ[k]» (k-е вхождение), mode=global (центр явно, экран смотрит на середину ондулятора)."""

    def tearDown(self):                                   # модель ондулятора общая на процесс — вернуть CPMU18 СИЛА
        from synchrotronsim import lattice as lt
        lt.undulator_model(reset=True)

    def _lat(self):
        from synchrotronsim import lattice as lt
        base = TestUndulatorPlacement._base()
        t = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
        return base.with_undulators([dict(name="UA", type="CPMU18", straight="S03", offset="center", gap=5.0)], t)

    def test_roundtrip_and_rows(self):
        import tempfile
        import numpy as np
        from synchrotronsim import lattice as lt
        scr = [lt.Screen("S1", "UA", dist_m=20.0, width_mm=40, height_mm=20, tilt_v_mrad=5.0),
               lt.Screen("S2", "B", dist_m=10.0, mode="bend"),
               lt.Screen("S3", "B[3]", dist_m=10.0, mode="bend", extract_mrad=50.0),
               lt.Screen("S4", "UA", mode="global", gx=30.0, gy=-5.0, gz=0.1),
               lt.Screen("S5", "UA", dist_m=20.0)]
        with tempfile.TemporaryDirectory() as d:
            p = lt.write_screens(os.path.join(d, "s", "screens.csv"), scr, header=["проба"])
            self.assertEqual(lt.read_screens(p), scr)
            lat = self._lat().add_screens(p)
        t = lat.tables(900)["screens"]
        rows = {r[1]: dict(zip(t["header"], r)) for r in t["rows"]}
        self.assertEqual(rows["S1"]["source_kind"], "undulator")
        self.assertNotEqual(rows["S2"]["source_ref"], rows["S3"]["source_ref"])    # первый и третий изгиб B
        bends = [k for k, e in enumerate(lat.elements) if e.name == "B"]
        self.assertEqual(len(bends), 16)
        g = rows["S4"]
        C = np.array([float(g[k]) for k in ("cx", "cy", "cz")])
        self.assertTrue(np.allclose(C, [30.0, -5.0, 0.1]))
        n = np.array([float(g[k]) for k in ("nx", "ny", "nz")])
        s5 = rows["S5"]                                    # экран без наклона: нормаль = −ось ондулятора
        a = -np.array([float(s5[k]) for k in ("nx", "ny", "nz")])
        piv = np.array([float(s5[k]) for k in ("cx", "cy", "cz")]) - 20.0 * a    # середина ондулятора
        self.assertAlmostEqual(float(g["dist_m"]), float(np.linalg.norm(C - piv)), places=9)
        self.assertTrue(np.allclose(n, -(C - piv) / np.linalg.norm(C - piv)))     # смотрит на источник
        P = {p.name: p for p in lat.screen_positions()}                    # то же — объектами
        self.assertEqual([p.name for p in lat.screen_positions()], ["S1", "S2", "S3", "S4", "S5"])
        self.assertEqual((P["S3"].source, P["S3"].source_kind), ("B[3]", "bend"))
        self.assertEqual(P["S3"].source_ref, rows["S3"]["source_ref"])
        self.assertTrue(np.allclose(P["S4"].center, C)); self.assertTrue(np.allclose(P["S4"].normal, n))
        self.assertAlmostEqual(P["S4"].dist_m, float(g["dist_m"]), places=12)
        self.assertAlmostEqual(np.linalg.norm(n), 1.0, places=12)

    def test_errors(self):
        from synchrotronsim import lattice as lt
        with self.assertRaises(ValueError):
            lt.Screen("X", "UA", mode="global", gx=1.0)                      # нет gy, gz
        with self.assertRaises(ValueError):
            lt.Screen("X", "UA", dist_m=0.0)                                  # axis без расстояния
        for bad in (lt.Screen("X", "B[99]", dist_m=1.0, mode="bend"), lt.Screen("Y", "UZ", dist_m=1.0)):
            lat = self._lat().add_screens([bad])
            with self.assertRaises(ValueError):
                lat.tables(900)
        lat = self._lat().add_screens([lt.Screen("D", "UA", dist_m=1.0)])
        with self.assertRaises(ValueError):
            lat.add_screens([lt.Screen("D", "UA", dist_m=2.0)])               # повтор имени


class TestLatticeCells(unittest.TestCase):
    """lt.Cell — именованные супериоды: имена вхождений (SP01…, единственный — без номера, named()), адреса
    SP05.QF1A / SP05.BPM.3 / QF1A[k], find; группы вида cell в машине → имена селекторов и ручек ядра; сохранение
    при вставке ондуляторов, from_machine и документе .ssmachine."""

    @staticmethod
    def _cells():
        from synchrotronsim import lattice as lt
        b = lt.Bend("B", 1.5, 2 * math.pi / 16)
        body = [lt.Drift(1.5, "DS"), lt.Monitor("BPM"), lt.Quad("QF", 0.3, 1.2), lt.Drift(0.4), b, lt.Drift(0.5),
                lt.Monitor("BPM"), lt.Quad("QD", 0.3, -1.2), lt.Drift(0.4), b, lt.Drift(0.5), lt.Drift(1.5, "DS")]
        return lt.Cell("SP", body), lt.Cell("ARC", body)

    def test_names_and_addresses(self):
        from synchrotronsim import lattice as lt
        sp, arc = self._cells()
        lat = lt.Lattice("r", 3 * sp + arc + [sp.named("SPX")] + 3 * sp, energy_mev=3000.0)
        self.assertEqual([c["name"] for c in lat.cells()],
                         ["SP01", "SP02", "SP03", "ARC", "SPX", "SP04", "SP05", "SP06"])
        self.assertEqual(len(lat.elements), 8 * 12)
        A = lat.addresses()
        self.assertEqual(A[2], "SP01.QF"); self.assertEqual(A[1], "SP01.BPM.1"); self.assertEqual(A[6], "SP01.BPM.2")
        self.assertEqual(lat.find("SP05.QF"), [lat.cells()[6]["i_first"] + 2])
        self.assertEqual(len(lat.find("SP*.QF")), 7); self.assertEqual(len(lat.find("SP0?.QF")), 6)
        self.assertEqual(len(lat.find("QF")), 8)
        self.assertEqual(len(lat.find("ARC")), 12)
        plain = lt.Lattice("p", 2 * list(sp), energy_mev=3000.0)                  # без ячеек — QF[k]
        self.assertEqual(plain.addresses()[2], "QF[1]"); self.assertEqual(plain.find("QF[2]"), [14])
        with self.assertRaises(ValueError):
            lt.Lattice("d", 2 * sp + [sp.named("SP01")], energy_mev=3000.0).cells()   # имя совпало
        with self.assertRaises(ValueError):
            lat.find("SP99.QF")

    def test_kernel_names_and_roundtrips(self):
        import tempfile
        from synchrotronsim import lattice as lt
        from synchrotronsim.passport import ring_of
        from synchrotronsim.response import Index
        from synchrotronsim.documents import load_machine
        import ring_matrix as rm
        sp, _ = self._cells()
        lat = lt.Lattice("r", 8 * sp, energy_mev=3000.0)
        ring = ring_of(lat.machine())
        idx = Index(ring)
        j = idx.select("SP05.QF")[0]
        self.assertEqual(len(j), 1); self.assertEqual(idx.names[j[0]], "SP05.QF")
        self.assertEqual(len(idx.select("SP*.QF")[0]), 8)
        nu0 = rm.twiss(ring)["nux"]
        ring.knob("element.SP05.QF.k1").add(0.02)                            # одна линза — тюн сдвинулся
        self.assertNotAlmostEqual(rm.twiss(ring)["nux"], nu0, places=6)
        t = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
        li = lat.with_undulators([dict(name="UA", type="CPMU18", straight="S02", offset="center", gap=5.0)], t)
        self.assertEqual([c["name"] for c in li.cells()], [c["name"] for c in lat.cells()])
        self.assertEqual(li.address(li.find("SP05.QF")[0]), "SP05.QF")
        li.add_screens([lt.Screen("A", "SP03.B.2", dist_m=10.0, mode="bend"),
                        lt.Screen("B", "B[6]", dist_m=10.0, mode="bend")])
        rows = li.tables(900)["screens"]["rows"]
        self.assertEqual(rows[0][2:], rows[1][2:])                          # адрес ≡ сквозной номер
        back = lt.from_machine(li.machine())
        self.assertEqual([c["name"] for c in back.cells()], [c["name"] for c in lat.cells()])
        with tempfile.TemporaryDirectory() as d:
            M2 = load_machine(li.save(os.path.join(d, "x.ssmachine")))
        i2 = Index(ring_of(M2))
        self.assertEqual(i2.names[i2.select("SP05.QF")[0][0]], "SP05.QF")

    def tearDown(self):
        from synchrotronsim import lattice as lt
        lt.undulator_model(reset=True)


# ─── Типы ондуляторов: параметры из явной решётки, закон зазора у типа, несколько типов в машине ───
import tempfile                             # noqa: E402
from synchrotronsim import lattice as lt   # noqa: E402 — для помощников ниже

_UND_TABLE = ((6.0, 8.0, 10.0, 14.0, 20.0, 30.0), (1.30, 1.12, 0.95, 0.70, 0.45, 0.22))   # U30: B0(g), Т


def _und_base():
    sup = [lt.Drift(1.5, "DS"), lt.Monitor("BPM"), lt.Quad("QF", 0.3, 1.2), lt.Drift(0.4),
           lt.Bend("B", 1.5, 2 * math.pi / 16), lt.Drift(0.5), lt.Quad("QD", 0.3, -1.2), lt.Drift(0.4),
           lt.Bend("B", 1.5, 2 * math.pi / 16), lt.Drift(0.5), lt.Monitor("BPM"), lt.Drift(1.5, "DS")]
    return lt.Lattice("ring", 8 * sup, energy_mev=3000.0)


def _und_explicit(E=6000.0):
    """Явная решётка CPMU18 (свои имена) из модели «жёсткий край» при энергии E."""
    gen = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
    return [lt.Drift(e.L, "G") if e.kind == "drift" else
            lt.Bend(f"P{k}", e.L, e.angle, e1=e.e1, e2=e.e2, n_slices=1)
            for k, e in enumerate(gen.elements(E, set_model=False))]


def _und_two_types():
    t1 = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
    t2 = lt.UndulatorType.hard_edge("U30", 0.030, 15, gap_ref=10.0, gap_law=_UND_TABLE)
    pl = [dict(name="UA", type="CPMU18", straight="S03", offset="center", gap=5.0),
          dict(name="UB", type="U30", straight="S05", offset="center", gap=10.0)]
    lat = _und_base().with_undulators(pl, [t1, t2])
    return lat, t1, t2


class _UndReset(unittest.TestCase):
    def tearDown(self):
        lt.undulator_model(reset=True)


class TestTypeFromLattice(_UndReset):
    def test_params_from_poles(self):
        t = lt.UndulatorType("CPMU18", gap_ref=5.0, poles=_und_explicit(), energy_mev=6000.0)
        self.assertAlmostEqual(t.period / 0.018, 1.0, delta=1e-12)
        self.assertEqual(t.n_periods, 30)
        self.assertAlmostEqual(t.B0_ref / 1.1, 1.0, delta=1e-12)
        t3 = lt.UndulatorType("CPMU18", gap_ref=5.0, poles=_und_explicit(3000.0), energy_mev=3000.0)   # другая энергия
        self.assertAlmostEqual(t3.B0_ref / 1.1, 1.0, delta=1e-12)
        # прежние вызовы
        old = lt.UndulatorType("CPMU18", period=0.018, n_periods=30, B0_ref=1.1, gap_ref=5.0, poles=_und_explicit(),
                               energy_mev=6000)
        self.assertEqual((old.period, old.n_periods, old.B0_ref), (0.018, 30, 1.1))   # явные — как есть
        he = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
        self.assertEqual((he.period, he.n_periods, he.B0_ref, he.gap_ref), (0.018, 30, 1.1, 5.0))

    def test_mismatch(self):
        for kw in (dict(period=0.0181), dict(n_periods=29), dict(B0_ref=1.1 * (1 + 1e-6))):
            with self.assertRaises(ValueError, msg=str(kw)):
                lt.UndulatorType("X", gap_ref=5.0, poles=_und_explicit(), energy_mev=6000.0, **kw)
        odd = _und_explicit()[:-2]                                         # нечётное число полюсов
        with self.assertRaises(ValueError):
            lt.UndulatorType("X", gap_ref=5.0, poles=odd, energy_mev=6000.0)

    def test_uneven_pitch_warns(self):
        p = _und_explicit()
        k = next(i for i, e in enumerate(p) if e.kind == "drift" and i > 3)
        p[k] = lt.Drift(p[k].L * 1.01, "G")
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            t = lt.UndulatorType("X", gap_ref=5.0, poles=p, energy_mev=6000.0)
        self.assertTrue(any("шаг полюсов неравный" in str(x.message) for x in w))
        self.assertGreater(t.period, 0.018)                           # средний шаг

    def test_hard_edge(self):
        t = lt.UndulatorType.hard_edge("H", 0.018, 30, K=1.85, gap_ref=5.0)
        self.assertAlmostEqual(t.K_ref, 1.85, places=12)
        t2 = lt.UndulatorType.hard_edge("H", 0.018, 30, B0=1.1)
        ref = lt.UndulatorType("H", 0.018, 30, 1.1, 5.0)
        F = lambda e: (e.kind, e.L, e.angle, e.e1, e.e2)
        self.assertEqual([F(e) for e in t2.elements(3000.0, set_model=False)],
                         [F(e) for e in ref.elements(3000.0, set_model=False)])
        with self.assertRaises(ValueError):
            lt.UndulatorType.hard_edge("H", 0.018, 30, B0=1.1, K=1.85)
        with self.assertRaises(ValueError):
            lt.UndulatorType.hard_edge("H", 0.018, 30)                # ни поля, ни закона


class TestGapLaw(_UndReset):
    def test_exponential_default(self):
        import undulator_sr as sr
        t = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
        for g in (5.0, 7.3, 12.0):
            self.assertEqual(t.B0_of_gap(g), sr.B0_of_gap(g))         # ≡ undulator_sr бит в бит (CPMU18 СИЛА)
        self.assertEqual(t.scale(5.0), 1.0)
        self.assertAlmostEqual(t.gap_of_scale(t.scale(9.0)), 9.0, delta=1e-9)

    def test_table_law(self):
        t = lt.UndulatorType.hard_edge("U30", 0.030, 15, gap_ref=10.0, gap_law=_UND_TABLE)
        self.assertEqual(t.B0_ref, 0.95)
        for g, b in zip(*_UND_TABLE):
            self.assertAlmostEqual(t.B0_of_gap(g), b, places=14)
        b = [t.B0_of_gap(6.0 + 0.1 * k) for k in range(240)]
        self.assertTrue(all(y < x for x, y in zip(b, b[1:])))         # монотонно
        self.assertAlmostEqual(t.scale(14.0), 0.70 / 0.95, places=14)
        self.assertAlmostEqual(t.gap_of_scale(t.scale(17.0)), 17.0, delta=1e-9)
        with self.assertRaises(ValueError):
            t.B0_of_gap(40.0)                                          # вне таблицы — без экстраполяции
        with self.assertRaises(ValueError):                           # закон не проходит через опорную точку
            lt.UndulatorType.hard_edge("U30", 0.030, 15, B0=1.0, gap_ref=10.0, gap_law=_UND_TABLE)
        with self.assertRaises(ValueError):                           # немонотонная таблица
            lt.UndulatorType.hard_edge("U30", 0.030, 15, gap_ref=10.0, gap_law=((6, 8, 10), (1.0, 1.1, 0.9)))

    def test_table_file_roundtrip(self):
        t = lt.UndulatorType.hard_edge("U30", 0.030, 15, gap_ref=10.0, gap_law=_UND_TABLE)
        with tempfile.TemporaryDirectory() as d:
            p = t.to_lte(os.path.join(d, "u30.lte"), energy_mev=3000.0)
            with open(p, encoding="utf-8") as fh:
                self.assertIn("! UNDULATOR_GAP_LAW gap_mm=6.0,8.0", fh.read())
            t2 = lt.UndulatorType.from_lte(p)
        self.assertEqual(t2.gap_law, _UND_TABLE)
        self.assertEqual((t2.period, t2.n_periods, t2.B0_ref, t2.gap_ref), (0.030, 15, 0.95, 10.0))
        self.assertEqual(t2.scale(14.0), t.scale(14.0))

    def test_function_law(self):
        f = lambda g: 1.1 * math.exp(-math.pi * (g - 5.0) / 18.0)
        t = lt.UndulatorType.hard_edge("F", 0.018, 30, gap_ref=5.0, gap_law=f)
        self.assertAlmostEqual(t.B0_ref, 1.1, places=15)
        with tempfile.TemporaryDirectory() as d, self.assertRaises(ValueError):
            t.to_lte(os.path.join(d, "f.lte"))
        tab = t.tabulated([4.0, 6.0, 8.0, 12.0, 20.0])
        self.assertEqual(tab.gap_law[0], (4.0, 5.0, 6.0, 8.0, 12.0, 20.0))     # + опорный зазор
        self.assertEqual(tab.B0_of_gap(8.0), f(8.0))
        with self.assertRaises(ValueError):                           # в машину функция не пишется
            _und_base().with_undulators([dict(name="U", type="F", straight="S02", offset="center", gap=5.0)], t)


class TestTwoTypesMachine(_UndReset):
    def test_machine_knows_types(self):
        lat, t1, t2 = _und_two_types()
        m = lat.machine()
        self.assertEqual([(t.type_id, t.group_ids) for t in m.undulator_types],
                         [("CPMU18", ("und_01",)), ("U30", ("und_02",))])
        self.assertEqual(m.undulator_type("und_02").table, _UND_TABLE)
        self.assertEqual(m.undulator_params("und_02").lam_u, 0.030)
        self.assertEqual(m.undulator_params("und_01").lam_u, 0.018)
        self.assertIsNone(_und_base().machine().undulator_type("und_01"))
        self.assertNotIn("undulator_types", _und_base().tables())         # без ондуляторов — таблица прежняя

    def test_shared_model_untouched(self):
        import undulator_sr as sr
        lt.undulator_model(period=0.05, n_periods=10, B0=0.5, gap_mm=20.0)
        _und_two_types()                                                    # два типа: общая модель не выбирается
        self.assertEqual((sr.P.lam_u, sr.P.N, sr.P.B0_ref, sr.P.gap_ref), (0.05, 10, 0.5, 20.0))
        lt.undulator_model(reset=True)
        _und_base().with_undulators([dict(name="UB", type="U30", straight="S05", offset="center", gap=10.0)],
                               lt.UndulatorType.hard_edge("U30", 0.030, 15, gap_ref=10.0, gap_law=_UND_TABLE))
        self.assertEqual((sr.P.lam_u, sr.P.gap_ref), (0.030, 10.0))  # один тип — как прежде, с его законом
        self.assertAlmostEqual(sr.B0_of_gap(14.0), 0.70, places=14)
        lt.undulator_model(reset=True)
        self.assertFalse(hasattr(sr.P, "gap_law"))

    def test_gap_knobs_per_type(self):
        from synchrotronsim.passport import ring_of
        from synchrotronsim.knobs import knob
        from synchrotronsim.response import Index, expand_knobs
        lat, t1, t2 = _und_two_types()
        ring = ring_of(lat.machine())
        und = dict(Index(ring).undulators())
        bs = lambda gid: ring.set_values().get(("BSCALE", und[gid][0]), 1.0)
        knob(ring, "undulator.und_01.gap").set(8.0)
        knob(ring, "undulator.und_02.gap").set(12.0)
        self.assertAlmostEqual(bs("und_01"), t1.scale(8.0), delta=1e-15)
        self.assertAlmostEqual(bs("und_02"), t2.scale(12.0), delta=1e-15)
        self.assertNotAlmostEqual(t1.scale(12.0), t2.scale(12.0), places=3)
        got = lat.set_undulator_gaps(ring, {"UA": 7.0, "UB": 14.0})   # по именам манифеста
        self.assertEqual(got, {"und_01": 7.0, "und_02": 14.0})
        self.assertAlmostEqual(bs("und_02"), 0.70 / 0.95, delta=1e-14)
        # обратный пересчёт масштаб → зазор (чтение ручки) — по закону своего типа
        self.assertAlmostEqual(float(knob(ring, "undulator.und_01.gap").get()[0]), 7.0, delta=1e-9)
        self.assertAlmostEqual(float(knob(ring, "undulator.und_02.gap").get()[0]), 14.0, delta=1e-9)
        k2 = expand_knobs(ring, ["undulator.und_02.gap"])[0]          # ручка отклика: около текущего зазора
        k2.apply(ring, 2.0)
        self.assertAlmostEqual(bs("und_02"), t2.scale(16.0), delta=1e-14)

    def test_document_and_from_machine(self):
        from synchrotronsim.documents import save_machine, load_machine
        lat, t1, t2 = _und_two_types()
        m = lat.machine()
        with tempfile.TemporaryDirectory() as d:
            m2 = load_machine(save_machine(m, os.path.join(d, "two.ssmachine")))
        self.assertEqual(m2.fingerprint, m.fingerprint)
        self.assertEqual(m2.undulator_types, m.undulator_types)
        lat3 = lt.from_machine(m2)
        self.assertEqual(lat3.machine().undulator_types, m.undulator_types)   # типы и закон — сохраняются
        self.assertEqual(lat3.undulator_types["U30"].gap_law, _UND_TABLE)

    def test_screen_uses_source_type(self):
        """Экран за ондулятором второго типа: спектр/E₁ и карта мощности — по его λ_u, N, закону зазора."""
        import undulator_sr as sr
        import screen_analysis as sa
        from control.recorders import ScreenRecorder
        lat, t1, t2 = _und_two_types()
        lat.screen("SCR_B", "UB", dist_m=20.0)
        m = lat.machine()
        rec = ScreenRecorder(params="SCR_B", machine=m)
        p = rec._und_p()
        self.assertEqual((p.lam_u, p.N, p.gap_ref, p.E), (0.030, 15, 10.0, 3.0))
        K = sr.K_of_B0(t2.B0_of_gap(14.0), p)
        self.assertAlmostEqual(K, 0.0934 * 0.70 * 30.0, places=12)
        e1 = float(sr.harmonic_energy_keV(1, K, 0.0, p))
        e1_shared = float(sr.harmonic_energy_keV(1, sr.K_of_B0(sr.B0_of_gap(14.0)), 0.0))
        self.assertGreater(abs(e1 / e1_shared - 1.0), 0.1)            # общая модель дала бы другое
        sp = rec.point_spectrum(14.0)
        self.assertAlmostEqual(sp["E1_keV"], e1, places=9)
        Bp, Kp, Ptot, _, _ = sa.power_params(14.0, sa.und_params(m, "und_02"))
        self.assertAlmostEqual(Ptot, 0.633 * 3.0 ** 2 * 0.70 ** 2 * (0.030 * 15) * p.I * 1e3, places=6)
        fp = sa.live_power_map(m, "SCR_B", {"und_02": 14.0, "und_01": 5.0}, mesh=21, bends=False)
        self.assertGreater(fp["und_W"], 0.0)


# ─── Резонаторы как устройства: тип, манифест, места, общее размещение with_devices ───

_CAV_C = 299792458.0


def _cav_base(first_drift=True):
    """8 ячеек lt.Cell «SP», 3 ГэВ, C = 67,2 м; промежутки DS+DS по 3 м (S01…S07, S08 — через s = 0)."""
    th = 2 * math.pi / 16
    els = [lt.Drift(1.5, "DS"), lt.Monitor("BPM"), lt.Quad("QF", 0.3, 1.2), lt.Drift(0.4, "D1"),
           lt.Bend("B", 1.5, th), lt.Drift(0.5, "D2"), lt.Quad("QD", 0.3, -1.2), lt.Drift(0.4, "D1"),
           lt.Bend("B", 1.5, th), lt.Drift(0.5, "D2"), lt.Monitor("BPM"), lt.Drift(1.5, "DS")]
    if not first_drift:
        els = els[1:] + els[:1]
    return lt.Lattice("ring", [lt.Cell("SP", els)] * 8, energy_mev=3000.0)


def _cav_s_of(lat, pred):
    s, out = 0.0, []
    for e in lat.elements:
        if pred(e):
            out.append((s, s + e.L, e))
        s += e.L
    return out


RF500 = lt.CavityType("RF500", 0.5, freq_mhz=499.654, volt_mv=2.0)


class TestCavityType(unittest.TestCase):
    def test_freq_harmonic(self):
        C = _cav_base().length
        self.assertAlmostEqual(C, 67.2, places=12)
        self.assertEqual(RF500.harmonic_in(C, 3000.0), 112.0)              # round(f·C/c) = round(112.0003)
        self.assertEqual(lt.CavityType("H", 0.2, harmonic=336).harmonic_in(C, 3000.0), 336.0)
        self.assertEqual(lt.CavityType("H3", 0.2, order=3).harmonic_in(C, 3000.0, h_main=112), 336.0)
        self.assertIsNone(lt.CavityType("X", 0.2).harmonic_in(C, 3000.0))
        hp = lt.CavityType("P", 0.2, freq_mhz=499.654).harmonic_in(C, 3000.0, particle="proton")
        b0 = 3000.0 / math.hypot(3000.0, 938.27208816)
        self.assertEqual(hp, float(round(499.654e6 * C / b0 / _CAV_C)))     # у протона — C/β0
        with self.assertRaises(ValueError):
            lt.CavityType("Y", 0.2, harmonic=112, freq_mhz=500.0)
        with self.assertRaises(ValueError):
            lt.CavityType("Y", -0.1)

    def test_file_roundtrip(self):
        with tempfile.TemporaryDirectory() as d:
            for t in (RF500, lt.CavityType("HC", 0.3, harmonic=336.0), lt.CavityType("O3", 0.0, order=3),
                      lt.CavityType("ANY", 0.4)):
                p = t.to_lte(os.path.join(d, t.name + ".lte"), energy_mev=3000.0, length=67.2)
                self.assertEqual(lt.CavityType.from_lte(p), t)
                dev = lt.from_lte(p, energy_mev=3000.0)                      # годится и как .lte elegant
                self.assertEqual([e.kind for e in dev.elements], ["cavity"])
                self.assertAlmostEqual(dev.length, t.L, places=15)
            txt = open(os.path.join(d, "HC.lte"), encoding="utf-8").read()
            f = float(txt.split("FREQ=")[1].split()[0].rstrip(","))
            self.assertAlmostEqual(f, 336 * _CAV_C / 67.2, delta=1e-6)       # кратность → частота по длине
            p = os.path.join(d, "plain.lte")                                   # RFCA без строки типа
            with open(p, "w") as fh:
                fh.write("RFX: RFCA, L=0.4, VOLT=1.5e6, FREQ=499.654e6, PHASE=160\nL: LINE=(RFX)\n")
            t = lt.CavityType.from_lte(p)
            self.assertEqual((t.name, t.L, t.freq_mhz, t.volt_mv), ("RFX", 0.4, 499.654, 1.5))


class TestCavityManifest(unittest.TestCase):
    def test_file_column_names_in_dicts(self):
        """Словари манифестов принимают и имена колонок файла (volt_mv, phase_deg, offset_m, gap_mm); неизвестный
        ключ — ошибка, а не молчаливый пропуск."""
        with tempfile.TemporaryDirectory() as d:
            p = lt.write_cavity_placements(os.path.join(d, "c.csv"), [
                dict(name="R1", type="T", at="start", volt_mv=2.5, phase_deg=160.0),
                dict(name="R2", type="T", at="S03", offset_m=1.0, volt=1.5)])
            rows = lt.read_cavity_placements(p)
            q = lt.write_placements(os.path.join(d, "u.csv"), [dict(name="U", type="X", straight="S01",
                                                                     offset_m=1.2, gap_mm=7.0)])
            urows = lt.read_placements(q)
        self.assertEqual((rows[0]["volt"], rows[0]["phase"]), (2.5, 160.0))
        self.assertEqual((rows[1]["offset"], rows[1]["volt"]), (1.0, 1.5))
        self.assertEqual((urows[0]["offset"], urows[0]["gap"]), (1.2, 7.0))
        with tempfile.TemporaryDirectory() as d, self.assertRaises(ValueError):
            lt.write_cavity_placements(os.path.join(d, "c.csv"), [dict(name="R", type="T", voltage=2.0)])
        t = lt.CavityType("T", L=0.3, harmonic=112, volt_mv=1.0)
        lat = _cav_base().with_devices(cavities=[dict(name="R", type="T", at="S03", volt_mv=3.0)], types=t)
        self.assertEqual(lat.cavities[0]["volt"], 3.0)                # volt_mv из словаря — не потерян
        with self.assertRaises(ValueError):
            _cav_base().with_devices(cavities=[dict(name="R", type="T", at="S03", volts=3.0)], types=t)

    def test_read_write(self):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "c.csv")
            with open(p, "w", encoding="utf-8") as fh:
                fh.write("# резонаторы\nname;type;at;offset_m;volt_mv;phase_deg;on\nRFA;RF500;;;2,5;;1\n"
                         "RFB;RF500;S05;center;;;1\nHC1;HC;SP03.D2.2;0,25;0,4;10,5;0\n")
            rows = lt.read_cavity_placements(p)
            self.assertEqual(rows[0], dict(name="RFA", type="RF500", at="start", offset=None, volt=2.5, phase=None,
                                           on=True))
            self.assertEqual(rows[1]["offset"], "center"); self.assertIsNone(rows[1]["volt"])
            self.assertEqual(rows[2], dict(name="HC1", type="HC", at="SP03.D2.2", offset=0.25, volt=0.4, phase=10.5,
                                           on=False))
            q = lt.write_cavity_placements(os.path.join(d, "x", "c2.csv"), rows, header=["проба"])
            self.assertEqual(lt.read_cavity_placements(q), rows)
            self.assertIn("HC1;HC;SP03.D2.2;0,25;0,4;10,5;0", open(q, encoding="utf-8").read())


class TestCavityPlacement(unittest.TestCase):
    def tearDown(self):
        lt.undulator_model(reset=True)

    def test_start(self):
        b = _cav_base()
        lat = b.with_devices(cavities=[dict(name="RFA", type="RF500", at="start")], types=RF500)
        self.assertEqual(lat.elements[0].kind, "cavity")                      # вход ровно в s = 0
        self.assertEqual(lat.elements[0].L, 0.5)
        self.assertEqual(lat.length, b.length)
        self.assertEqual(lat.rf, (2.0, 112))
        self.assertEqual(lat.cavities[0]["at"], "start"); self.assertEqual(lat.cavities[0]["s"], 0.25)
        self.assertEqual([c.cavity_id for c in lat.machine(1950).cavities], ["RFA"])
        self.assertEqual(len(b.elements), 96)                                  # исходная не меняется
        with self.assertRaises(ValueError):                                    # решётка начинается не с дрейфа
            _cav_base(first_drift=False).with_devices(cavities=[dict(name="RFA", type="RF500", at="start")], types=RF500)
        with self.assertRaises(ValueError):                                    # длиннее первого дрейфа
            b.with_devices(cavities=[dict(name="R", type="LONG", at="start")], types=lt.CavityType("LONG", 1.6,
                                                                                                    volt_mv=1.0))

    def test_drift_address_and_offset(self):
        b = _cav_base()
        k = b.find("SP03.D2.2")[0]
        s0 = sum(e.L for e in b.elements[:k])
        hc = lt.CavityType("HC", 0.2, order=3)
        lat = b.with_devices(cavities=[dict(name="RFA", type="RF500", at="start"),
                                       dict(name="HC1", type="HC", at="SP03.D2.2", offset=0.3, volt=0.4,
                                            phase=10.0)], types=[RF500, hc])
        (a, e_, e), = _cav_s_of(lat, lambda e: e.kind == "cavity" and e.name == "HC1")
        self.assertAlmostEqual(0.5 * (a + e_), s0 + 0.3, places=12)
        self.assertTrue(e.cav_own); self.assertEqual(e.harmonic, 336.0); self.assertEqual(e.phase_deg, 10.0)
        self.assertAlmostEqual(lat.length, b.length, places=12)
        self.assertEqual(lat.rf, (2.0, 112))                                   # своё — не в общий ВЧ
        with self.assertRaises(ValueError):                                    # адрес не дрейфа
            b.with_devices(cavities=[dict(name="X", type="HC", at="SP03.QF", phase=0.0, volt=0.1)], types=hc)
        with self.assertRaises(ValueError):                                    # не один элемент
            b.with_devices(cavities=[dict(name="X", type="HC", at="D2", phase=0.0, volt=0.1)], types=hc)

    def test_straight_fit_overlap(self):
        b = _cav_base()
        st = {d["id"]: d for d in b.straights()}
        lat = b.with_devices(cavities=[dict(name="RFB", type="RF500", at="S05", offset="center", volt=1.0)],
                             types=RF500)
        (a, e_, _), = _cav_s_of(lat, lambda e: e.kind == "cavity")
        self.assertAlmostEqual(0.5 * (a + e_), st["S05"]["s_start"] + 1.5, places=12)
        self.assertEqual(lat.rf, (1.0, 112))
        bad = [[dict(name="R", type="RF500", at="S05", offset=0.2)],            # не помещается (центр < L/2)
               [dict(name="R", type="RF500", at="S05", offset=1.0),
                dict(name="Q", type="RF500", at="S05", offset=1.3)],             # перекрытие
               [dict(name="R", type="RF500", at="S99")],                         # нет места
               [dict(name="R", type="RF500", at="S08", offset="center")]]        # через s = 0
        for pl in bad:
            with self.assertRaises(ValueError) as cm:
                b.with_devices(cavities=pl, types=RF500)
            if len(pl) == 2:
                self.assertIn("R и Q", str(cm.exception))
        two = b.with_devices(cavities=[dict(name="R", type="RF500", at="S05", offset=1.0),
                                       dict(name="Q", type="RF500", at="S05", offset=2.0)], types=RF500)
        self.assertEqual(two.rf, (4.0, 112))
        self.assertEqual([c["name"] for c in two.cavities], ["R", "Q"])
        with self.assertRaises(ValueError):                                    # доли на разных кратностях
            b.with_devices(cavities=[dict(name="R", type="RF500", at="S05"),
                                     dict(name="Q", type="H", at="S04", volt=1.0)],
                           types=[RF500, lt.CavityType("H", 0.2, harmonic=336)])

    def test_cavity_and_undulator_same_straight(self):
        b = _cav_base()
        ut = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
        und = [dict(name="UA", type="CPMU18", straight="S03", offset=1.0, gap=7.0),
               dict(name="UB", type="CPMU18", straight="S06", offset="center", gap=5.0)]
        cav = [dict(name="RFA", type="RF500", at="S03", offset=2.5), dict(name="RFB", type="RF500", at="start")]
        only = b.with_undulators(und, ut)
        both = b.with_devices(undulators=und, cavities=cav, types=[ut, RF500])
        self.assertEqual(only.undulators, both.undulators)                    # id промежутков, номера und_NN
        self.assertAlmostEqual(both.length, b.length, places=12)
        pu = lambda L, g: [(round(a, 12), e.dev) for a, _, e in _cav_s_of(L, lambda e: e.group == g)]
        for g in ("UA", "UB"):
            self.assertEqual(pu(only, g), pu(both, g))                         # ондулятор там же
        self.assertEqual([c["name"] for c in both.cavities], ["RFB", "RFA"])
        st = {d["id"]: d for d in b.straights()}
        self.assertAlmostEqual(both.cavities[1]["s"], st["S03"]["s_start"] + 2.5, places=12)
        self.assertEqual(both.rf, (4.0, 112))
        with self.assertRaises(ValueError):                                    # резонатор на ондуляторе
            b.with_devices(undulators=und, cavities=[dict(name="X", type="RF500", at="S03", offset=1.2)],
                           types=[ut, RF500])
        # резонатор в дрейфе ВНУТРИ промежутка (адрес) + ондулятор в этом промежутке — слитая область
        k = [i for i, a in enumerate(b.addresses()) if a == "SP03.DS.2"][0]
        s_ds = sum(e.L for e in b.elements[:k])
        mix = b.with_devices(undulators=und[:1], cavities=[dict(name="X", type="RF500", at="SP03.DS.2", offset=0.3)],
                             types=[ut, RF500])
        (a, e_, _), = _cav_s_of(mix, lambda e: e.kind == "cavity")
        self.assertAlmostEqual(0.5 * (a + e_), s_ds + 0.3, places=12)
        self.assertEqual(pu(only, "UA"), pu(mix, "UA"))


class TestCavityRfPhysics(unittest.TestCase):
    def test_rf_compensates_u0_and_knob(self):
        import ring_analysis as ra
        import ring_matrix as rm
        from synchrotronsim import response as rs
        from synchrotronsim.passport import ring_of
        cav = [dict(name="RFA", type="RF500", at="start"), dict(name="RFB", type="RF500", at="S05")]
        lat = _cav_base().with_devices(cavities=cav, types=RF500)
        V, h = lat.rf
        m = lat.machine(1951)
        r0 = ring_of(m, nsl=8)
        U0 = rm.radiation_integrals(r0)["U0"]
        r0.close()
        ph = 180.0 - math.degrees(math.asin(U0 / V))
        rq = rs.make_ring(m, nsl=8, radiation="mean", rf=dict(volt_mv=V, harmonic=h, phase_deg=ph))
        self.addCleanup(rq.close)
        self.assertEqual({c["id"]: round(c["volt_mv"], 12) for c in rq.cavities()}, {"RFA": 2.0, "RFB": 2.0})
        o6 = ra.closed_orbit(rq, dims=6)
        self.assertTrue(np.all(np.isfinite(o6)))
        self.assertLess(abs(float(o6[5])), 0.5 * U0 / 3000.0)                 # δ орбиты ≈ 0 (по сравнению с U0/E)
        _, M = ra.one_turn_matrix(rq, orbit=o6)
        d = ra.damping_from_matrix(M, lat.length)
        qs0 = d["s"]["tune"]
        self.assertGreater(qs0, 0.0); self.assertLess(d["s"]["tau_turns"], 1e6)   # затухание есть
        rq.knob("rf.RFA.volt").set(6.0)                                      # 2 → 6 МВ на одном резонаторе
        o6b = ra.closed_orbit(rq, dims=6)
        _, M2 = ra.one_turn_matrix(rq, orbit=o6b)
        qs1 = ra.damping_from_matrix(M2, lat.length)["s"]["tune"]
        self.assertGreater(qs1, 1.3 * qs0)
        self.result = (U0, ph, float(o6[5]), qs0, qs1)
        print(f"\nU0 = {U0:.6f} МэВ, φs = {ph:.4f}°, δ_co = {float(o6[5]):.3e}, Qs: {qs0:.6f} → {qs1:.6f}")


class TestCavitySaving(unittest.TestCase):
    def test_ssmachine_from_machine(self):
        from synchrotronsim.documents import load_machine
        hc = lt.CavityType("HC", 0.2, order=3)
        lat = _cav_base().with_devices(cavities=[dict(name="RFA", type="RF500", at="start"),
                                            dict(name="HC1", type="HC", at="S04", offset=1.0, volt=0.4,
                                                 phase=10.0)], types=[RF500, hc])
        with tempfile.TemporaryDirectory() as d:
            p = lat.save(os.path.join(d, "m.ssmachine"), lattice_id=1952)
            m = load_machine(p)
        cs = {c.cavity_id: c for c in m.cavities}
        self.assertEqual(set(cs), {"RFA", "HC1"})
        self.assertEqual((cs["HC1"].volt_mv, cs["HC1"].phase_deg, cs["HC1"].harmonic), (0.4, 10.0, 336.0))
        self.assertEqual(cs["RFA"].volt_share, 1.0); self.assertEqual(cs["RFA"].note, "type=RF500;L=0.5")
        self.assertEqual(m.meta.rf_volt_mv if hasattr(m.meta, "rf_volt_mv") else lat.rf[0], 2.0)
        back = lt.from_machine(m)
        self.assertEqual([c["name"] for c in back.cavities], ["RFA", "HC1"])
        self.assertEqual([c["type"] for c in back.cavities], ["RF500", "HC"])
        self.assertEqual(back.cavity_types["RF500"].L, 0.5)
        ce = {e.name: e for e in back.elements if e.kind == "cavity"}
        self.assertEqual(ce["RFA"].L, 0.5); self.assertEqual(ce["HC1"].L, 0.2)
        self.assertAlmostEqual(back.length, lat.length, places=9)
        self.assertEqual(back.rf, (2.0, 112))
        m2 = back.machine(1953)                                                # круг: те же резонаторы
        a = sorted((c.cavity_id, c.volt_share, c.volt_mv, c.phase_deg, c.harmonic, c.note) for c in m.cavities)
        b = sorted((c.cavity_id, c.volt_share, c.volt_mv, c.phase_deg, c.harmonic, c.note) for c in m2.cavities)
        self.assertEqual(a, b)
        for c1, c2 in zip(sorted(m.cavities, key=lambda c: c.cavity_id), sorted(m2.cavities, key=lambda c: c.cavity_id)):
            np.testing.assert_allclose(c1.point, c2.point, atol=1e-9)


# ─── Объекты установки: Facility, UndulatorSet, CavitySet, ScreenSet, Errors, паспорт ───
from synchrotronsim.variant import MachineVariant   # noqa: E402

_FAC_TH = 2 * math.pi / 16
_FAC_CPMU = lt.UndulatorType("CPMU18", 0.018, 30, 1.1, 5.0)
U30 = lt.UndulatorType.hard_edge("U30", 0.030, 15, gap_ref=10.0,
                                 gap_law=((6.0, 8.0, 10.0, 14.0, 20.0, 30.0), (1.30, 1.12, 0.95, 0.70, 0.45, 0.22)))
_FAC_RF500 = lt.CavityType("RF500", 0.5, freq_mhz=499.654, volt_mv=4.0)


def _fac_base():
    """8 ячеек «SP», 3 ГэВ, C = 67,2 м; промежутки DS+DS по 3 м (S01…S07, S08 — через s = 0)."""
    els = [lt.Drift(1.5, "DS"), lt.Monitor("BPM"), lt.Quad("QF", 0.3, 1.2), lt.Drift(0.4, "D1"),
           lt.Bend("B", 1.5, _FAC_TH), lt.Drift(0.5, "D2"), lt.Quad("QD", 0.3, -1.2), lt.Drift(0.4, "D1"),
           lt.Bend("B", 1.5, _FAC_TH), lt.Drift(0.5, "D2"), lt.Monitor("BPM"), lt.Drift(1.5, "DS")]
    return lt.Lattice("ring", [lt.Cell("SP", els)] * 8, energy_mev=3000.0)


def _fac_und_set(where=("S02", "S04", "S06")):
    rows = [dict(name=f"U{k + 1}", type="CPMU18", straight=s, offset="center", gap=5.0) for k, s in enumerate(where)]
    return lt.UndulatorSet([_FAC_CPMU, U30], rows)


def _fac_cav_set():
    return lt.CavitySet(_FAC_RF500, [dict(name="RFA", type="RF500", at="start")])


def _fac_scr_set():
    return lt.ScreenSet([lt.Screen("SC1", "U1", 10.0), lt.Screen("SC2", "B[5]", 5.0, mode="bend")])


def fac(**kw):
    d = dict(undulators=_fac_und_set(), cavities=_fac_cav_set(), screens=_fac_scr_set())
    d.update(kw)
    return lt.Facility(_fac_base(), **d)


class _FacReset(unittest.TestCase):
    def tearDown(self):
        lt.undulator_model(reset=True)


class TestFacilityParts(_FacReset):
    def test_undulator_set_roundtrip_and_edit(self):
        s = lt.UndulatorSet([_FAC_CPMU, U30], [dict(name="UA", type="CPMU18", straight="S02", offset_m=0.0, gap_mm=7.0),
                                          dict(name="UB", type="U30", straight="S05", offset="center")])
        self.assertEqual(s.placements[0]["offset"], 0.0)                     # 0 не превращается в center
        self.assertIsNone(s.placements[1]["gap"])
        with tempfile.TemporaryDirectory() as d:
            ps = s.save(os.path.join(d, "u", "placements.csv"))
            self.assertEqual(len(ps), 3)                                    # манифест + 2 типа
            s2 = lt.UndulatorSet.load(ps[0], ps[1:])
        self.assertEqual(s2.placements, s.placements)
        for n in ("CPMU18", "U30"):
            a, b = s.types[n], s2.types[n]
            self.assertEqual((a.period, a.n_periods, a.B0_ref, a.gap_ref, a.table), (b.period, b.n_periods, b.B0_ref,
                                                                                      b.gap_ref, b.table))
        s3 = s.edit("UA", gap_mm=9.0, on=False)
        self.assertEqual(s.placements[0]["gap"], 7.0)                       # исходный не меняется
        self.assertEqual((s3.placements[0]["gap"], s3.placements[0]["on"], len(s3), len(s)), (9.0, False, 1, 2))
        with self.assertRaises(ValueError):
            lt.UndulatorSet(_FAC_CPMU, [dict(name="X", type="NOPE", straight="S01")])
        with self.assertRaises(ValueError):
            lt.UndulatorSet(_FAC_CPMU, [dict(name="X", type="CPMU18", straight="S01", gapp=1.0)])   # опечатка ключа
        with self.assertRaises(ValueError):
            s.edit("NOPE", gap=1.0)
        self.assertIn("CPMU18 ×1", repr(s))

    def test_cavity_and_screen_sets(self):
        hc = lt.CavityType("HC", 0.2, order=3)
        c = lt.CavitySet([_FAC_RF500, hc], [dict(name="RFA", type="RF500", at="start"),
                                       dict(name="HC1", type="HC", at="S04", offset=1.0, volt=0.4, phase=10.0)])
        sc = _fac_scr_set()
        with tempfile.TemporaryDirectory() as d:
            ps = c.save(os.path.join(d, "c", "cavities.csv"))
            c2 = lt.CavitySet.load(ps[0], ps[1:])
            p = sc.save(os.path.join(d, "screens.csv"))
            sc2 = lt.ScreenSet.load(p)
        self.assertEqual(c2.placements, c.placements)
        self.assertEqual(repr(c2.types["HC"]), repr(hc)); self.assertEqual(repr(c2.types["RF500"]), repr(_FAC_RF500))
        self.assertEqual([repr(s) for s in sc2], [repr(s) for s in sc])
        with self.assertRaises(ValueError):
            lt.ScreenSet([lt.Screen("A", "U1", 1.0), lt.Screen("A", "U2", 1.0)])

    def test_lattice_load(self):
        lat = _fac_base()
        with tempfile.TemporaryDirectory() as d:
            p = lat.save(os.path.join(d, "r.ssmachine"))
            a = lt.Lattice.load(p)
            self.assertEqual(len(a.cells()), 8)                             # ячейки из документа
            with self.assertRaises(ValueError):
                lt.Lattice.load(p, energy_mev=6000.0)                       # расходится с документом
            self.assertEqual(lt.Lattice.load(p, energy_mev=3000.0).energy_mev, 3000.0)
            q = lt.Lattice("line", [lt.Drift(1.0), lt.Quad("Q", 0.2, 1.0), lt.Drift(1.0)], energy_mev=1000.0,
                           line=True).to_lte(os.path.join(d, "l.lte"))
            with self.assertRaises(ValueError):
                lt.Lattice.load(q)                                         # .lte без энергии
            b = lt.Lattice.load(q, energy_mev=1000.0)
            self.assertEqual(b.energy_mev, 1000.0)
            with self.assertRaises(ValueError):
                lt.Lattice.load(os.path.join(d, "x.txt"))


class TestFacilityBuild(_FacReset):
    def test_build_equals_with_devices(self):
        f = fac()
        old = _fac_base().with_devices(undulators=_fac_und_set().active(), cavities=_fac_cav_set().active(), types=[_FAC_CPMU, U30, _FAC_RF500])
        old.add_screens(list(_fac_scr_set()))
        self.assertEqual(f.machine().fingerprint, old.machine().fingerprint)
        self.assertEqual(f.build().tables(), old.tables())                  # таблицы бит в бит
        self.assertEqual(len(f.build().undulators), 3); self.assertEqual(f.build().rf, (4.0, 112))
        self.assertIs(f.build(), f.build())                                 # кэш

    def test_order_independence_and_replace(self):
        lat = _fac_base()
        sig = lat._signature()
        U, C, S = _fac_und_set(), _fac_cav_set(), _fac_scr_set()
        f1 = lt.Facility(lat, undulators=U, cavities=C, screens=S)
        f2 = lt.Facility(lat, screens=S, cavities=C, undulators=U)
        f3 = lt.Facility(lat).replace(cavities=C).replace(screens=S).replace(undulators=U)
        f4 = lt.Facility(lat).replace(undulators=U).replace(screens=S).replace(cavities=C)
        fps = {f.machine().fingerprint for f in (f1, f2, f3, f4)}
        self.assertEqual(len(fps), 1)
        # другая расстановка: решётка та же, прежняя установка не изменилась
        g = f1.replace(undulators=_fac_und_set(("S01", "S03")))
        self.assertNotEqual(g.machine().fingerprint, f1.machine().fingerprint)
        self.assertEqual(lat._signature(), sig)
        self.assertEqual([u["straight"] for u in g.build().undulators], ["S01", "S03"])
        self.assertEqual([u["straight"] for u in f1.build().undulators], ["S02", "S04", "S06"])
        self.assertEqual(len(f1.replace(undulators=U.edit("U2", on=False)).build().undulators), 2)
        with self.assertRaises(TypeError):
            f1.replace(undulator=U)
        with self.assertRaises(TypeError):
            lt.Facility(lat, undulators="placements.csv")                  # один способ — объекты


class TestFacilityRing(_FacReset):
    def test_rf_sync_phase_and_closed_orbit(self):
        import ring_analysis as ra
        import ring_matrix as rm
        from synchrotronsim.passport import ring_of
        f = fac()
        st = f.rf_settings(nsl=8)
        self.assertEqual((st["volt_mv"], st["harmonic"]), (4.0, 112.0))
        # та же фаза, что паспорт ring_matrix (по знаку η) на кольце с этим ВЧ
        r = ring_of(f.machine(), nsl=8, rf=dict(volt_mv=4.0, harmonic=112, phase_deg=0.0))
        f.build().set_undulator_gaps(r)
        rad = rm.radiation_integrals(r)
        r.close()
        self.assertAlmostEqual(st["phase_deg"], rad["phi_s"], places=10)
        self.assertGreater(st["eta"], 0.0); self.assertGreater(st["phase_deg"], 90.0)
        self.assertAlmostEqual(st["phase_deg"], 180.0 - math.degrees(math.asin(st["U0"] / 4.0)), places=12)
        rq = f.ring(nsl=8, radiation="mean")
        self.addCleanup(rq.close)
        self.assertEqual(rq.rf["phase_deg"], st["phase_deg"])
        o6 = ra.closed_orbit(rq, dims=6)
        self.assertTrue(np.all(np.isfinite(o6)))
        self.assertLess(abs(float(o6[5])), 0.6 * st["U0"] / 3000.0)         # ВЧ возвращает U0: δ — пила ±U0/2E
        r0 = f.ring(nsl=8, rf=False)
        self.addCleanup(r0.close)
        self.assertIsNone(r0.rf)
        rd = f.ring(nsl=8, rf=dict(volt_mv=6.0, harmonic=112))             # фаза — синхронная при этом V
        self.addCleanup(rd.close)
        self.assertAlmostEqual(rd.rf["phase_deg"], 180.0 - math.degrees(math.asin(st["U0"] / 6.0)), places=10)
        self.assertEqual(f.build().rf, (4.0, 112))                          # временная подмена ВЧ не осталась
        with self.assertRaises(ValueError):
            fac(cavities=None).ring(nsl=8, rf=True)                         # ВЧ нет
        with self.assertRaises(ValueError):                                 # напряжения не хватает
            fac(cavities=lt.CavitySet(_FAC_RF500, [dict(name="RFA", type="RF500", at="start", volt=0.1)])).rf_settings(8)
        self.result = st

    def test_gaps_enter_ring_and_u0(self):
        import ring_matrix as rm
        f = fac()
        g = f.replace(undulators=f.undulators.edit("U1", gap=12.0).edit("U2", gap=12.0).edit("U3", gap=12.0))
        a, b = f.rf_settings(nsl=8), g.rf_settings(nsl=8)
        self.assertLess(b["U0"], a["U0"])                                   # шире зазор — слабее поле — меньше СИ
        ra_, rb = f.ring(nsl=8, rf=False), g.ring(nsl=8, rf=False)
        self.addCleanup(ra_.close); self.addCleanup(rb.close)
        self.assertNotEqual(rm.twiss(ra_)["nuy"], rm.twiss(rb)["nuy"])     # зазоры манифеста поставлены
        self.result = (a["U0"], b["U0"])


class TestFacilityErrors(_FacReset):
    def _rows(self, v):
        out = {}
        for a, p, f in zip(v.addresses, v.pose, v.field):
            out.setdefault(a, (tuple(p), f))
        return out

    def test_levels_exact_and_poles(self):
        f = fac()
        e = lt.Errors({"*": {"dx": 1e-5}, "quad": {"dy": 2e-5}, "Q*": {"droll": 1e-4}, "QD": {"field": 1e-3},
                       "SP05.QF": {"dx": 50e-6, "exact": True}, "SP03.BPM.2": {"dy": 7e-6, "exact": True},
                       "U2": {"dx": 30e-6, "dyaw": 20e-6, "exact": True}}, seed=7)
        v = e.realize(f.build())
        R = self._rows(v)
        self.assertEqual(R["SP05.QF"], ((50e-6, 0, 0, 0, 0, 0), 0.0))     # адрес: точно и целиком
        self.assertEqual(R["SP03.BPM.2"][0][1], 7e-6)                      # датчик — только адресом
        self.assertNotIn("SP01.BPM.1", R)                                  # «*» не трогает датчики
        q = R["SP02.QF"]                                                   # шаблон Q* перекрыл вид quad
        self.assertEqual((q[0][0], q[0][1], q[1]), (0.0, 0.0, 0.0)); self.assertNotEqual(q[0][5], 0.0)
        qd = R["SP02.QD"]                                                  # тип QD перекрыл шаблон
        self.assertEqual(qd[0], (0.0,) * 6); self.assertNotEqual(qd[1], 0.0)
        b = R["SP02.B.1"]                                                  # изгиб — «*»
        self.assertNotEqual(b[0][0], 0.0); self.assertEqual(b[0][1:], (0.0,) * 5)
        # полюса: своих ошибок нет; U2 сдвинут как целое (dx у всех полюсов ≈ 30 мкм ± поворот вокруг центра)
        lat = f.build()
        amap = lat.instance_addresses()
        ks = [k for k, el in enumerate(lat.elements) if el.kind not in lt.NOT_MAGNETS]
        grp = {amap[str(i)]: lat.elements[k].group for i, k in enumerate(ks, 1)}
        self.assertEqual({grp[a] for a in v.addresses if grp.get(a)}, {"U1", "U2", "U3"})   # U1/U3 — по «*»
        und_rows = [(a, p) for a, p in zip(v.addresses, v.pose) if grp.get(a) == "U2"]
        dx = np.array([p[0] for _, p in und_rows])
        self.assertAlmostEqual(float(dx.mean()), 30e-6, delta=1e-9)        # центр — на 30 мкм
        self.assertGreater(float(dx.max() - dx.min()), 1e-6)               # рыскание 20 мкрад × ±0,27 м
        self.assertTrue(np.allclose([p[3] for _, p in und_rows], 20e-6, atol=1e-6))
        tb = e.table(lat)
        self.assertEqual(tb["U2"], {"dx": 30e-6, "dyaw": 20e-6})
        self.assertFalse(any(grp.get(a) for a in tb))                      # в таблице — устройство, не полюса

    def test_star_moves_undulators_as_devices(self):
        f = fac()
        v = lt.Errors({"*": {"dx": 1e-5}}, seed=3).realize(f.build())
        lat = f.build()
        amap = lat.instance_addresses()
        ks = [k for k, el in enumerate(lat.elements) if el.kind not in lt.NOT_MAGNETS]
        grp = {amap[str(i)]: lat.elements[k].group for i, k in enumerate(ks, 1)}
        for u in ("U1", "U2", "U3"):
            dxs = np.array([p[0] for a, p in zip(v.addresses, v.pose) if grp.get(a) == u])
            self.assertEqual(len(dxs), 60)                                 # жёсткий сдвиг: у всех полюсов один
            np.testing.assert_allclose(dxs, dxs[0], rtol=1e-7)             # (рамки полюсов повёрнуты на ~1e-4)

    def test_survives_replace_and_typos(self):
        e = lt.Errors({"quad": {"dx": 1e-5, "field": 1e-3}, "dipole": {"dy": 1e-5}}, seed=11)
        f = fac(errors=e)
        g = f.replace(undulators=_fac_und_set(("S01", "S05")))
        h = f.replace(undulators=None, cavities=None, screens=None)
        a, b, c = (self._rows(x.variant()) for x in (f, g, h))
        mags = {k: v for k, v in c.items()}
        self.assertTrue(mags)
        for k, val in mags.items():                                        # ошибки магнитов — по адресам, те же
            self.assertEqual(a[k], val); self.assertEqual(b[k], val)
        self.assertNotEqual(lt.Errors(e.tolerances, seed=12).realize(h.build()).pose.tolist(),
                            h.variant().pose.tolist())
        with self.assertRaises(ValueError):
            lt.Errors({"SP05.QFF": {"dx": 1e-5}}, seed=1).realize(f.build())   # адрес-опечатка
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            lt.Errors({"sextupole": {"dx": 1e-5}}, seed=1).realize(f.build())
        self.assertTrue(any("не задел" in str(x.message) for x in w))
        with self.assertRaises(ValueError):
            lt.Errors({"quad": {"dx": 1e-5}})                              # СКО без зерна
        with self.assertRaises(ValueError):
            lt.Errors({"quad": {"dxx": 1e-5}}, seed=1)
        lt.Errors({"SP05.QF": {"dx": 1e-5, "exact": True}})               # точные — зерно не нужно

    def test_girders_as_machine_variant(self):
        lat = _fac_base().girders_by_gap(0.3)
        tol = {"girder": {"dx": 1e-5, "dy": 1e-5}, "quad": {"dx": 1e-5}}
        v = lt.Errors(tol, seed=4).realize(lat)                        # без устройств: опоры — тот же розыгрыш
        ref = MachineVariant.random(lat.machine(), {"girder": tol["girder"]}, seed=4)
        A = self._rows(v)
        amap = lat.instance_addresses()
        for iid, p in zip(ref.instance_ids, ref.pose):
            a = amap[iid]
            if not a.split(".")[-1].startswith("Q"):                    # у квадруполей — ещё и своя ошибка
                np.testing.assert_allclose(A[a][0], p, rtol=0, atol=1e-18)
        self.assertTrue(any(abs(A[a][0][0]) > 0 for a in A if ".Q" in a))

    def test_errors_on_ring(self):
        import ring_analysis as ra
        e = lt.Errors({"quad": {"dx": 20e-6, "dy": 20e-6}}, seed=5)
        f0, f1 = fac(), fac(errors=e)
        r0, r1 = f0.ring(nsl=8, rf=False), f1.ring(nsl=8, rf=False)
        self.addCleanup(r0.close); self.addCleanup(r1.close)
        o0, o1 = ra.closed_orbit(r0, dims=4), ra.closed_orbit(r1, dims=4)
        self.assertGreater(float(np.max(np.abs(o1[:4] - o0[:4]))), 1e-6)   # орбиту сдвинули ошибки
        # ≡ тот же вариант руками на кольце без ошибок
        r2 = f0.ring(nsl=8, rf=False)
        self.addCleanup(r2.close)
        f1.variant().apply(r2)
        np.testing.assert_array_equal(ra.closed_orbit(r2, dims=4), o1)

    def test_variant_addresses_file(self):
        v = fac(errors=lt.Errors({"quad": {"dx": 1e-5}}, seed=2)).variant()
        d = v.to_dict()
        self.assertEqual(len(d["addresses"]), len(d["instance_ids"]))
        v2 = MachineVariant.from_dict(d)
        self.assertEqual(v2.addresses, v.addresses)
        d.pop("addresses")                                                 # прежний файл — без адресов
        self.assertIsNone(MachineVariant.from_dict(d).addresses)
        with tempfile.TemporaryDirectory() as dd:
            e = lt.Errors({"quad": {"dx": 1e-5}, "SP01.QF": {"dx": 1e-6, "exact": True}}, seed=2)
            p = e.save(os.path.join(dd, "e.json"), lattice=fac().build())
            e2 = lt.Errors.load(p)
            import json
            with open(p, encoding="utf-8") as fh:
                self.assertEqual(json.load(fh)["realized"]["SP01.QF"], {"dx": 1e-6})
        self.assertEqual(e2._key(), e._key())


class TestFacilityPassport(_FacReset):
    def _check(self, f, g, exact=True):
        import ring_matrix as rm
        if exact:
            self.assertEqual(g.machine().fingerprint, f.machine().fingerprint)
        rf, rg = f.ring(nsl=8, rf=False), g.ring(nsl=8, rf=False)
        self.addCleanup(rf.close); self.addCleanup(rg.close)
        tf, tg = rm.twiss(rf), rm.twiss(rg)
        sf, sg = f.rf_settings(8), g.rf_settings(8)
        tol = 0.0 if exact else 1e-9
        for k in ("nux", "nuy"):
            self.assertLessEqual(abs(tf[k] - tg[k]), tol * abs(tf[k]))
        self.assertLessEqual(abs(sf["U0"] - sg["U0"]), tol * sf["U0"])
        self.assertEqual(sf["phase_deg"] if exact else round(sf["phase_deg"], 6),
                         sg["phase_deg"] if exact else round(sg["phase_deg"], 6))
        bf, bg = f.build(), g.build()
        self.assertEqual((len(bf.undulators), len(bf.cavities), [s.name for s in bf.screens]),
                         (len(bg.undulators), len(bg.cavities), [s.name for s in bg.screens]))
        self.assertEqual(f.errors._key(), g.errors._key())
        vf, vg = f.variant(), g.variant()
        self.assertEqual(vf.addresses, vg.addresses)
        if exact:
            np.testing.assert_array_equal(vf.pose, vg.pose); np.testing.assert_array_equal(vf.field, vg.field)
        return tf, sf

    def test_roundtrip_loaded_lattice_bitwise(self):
        e = lt.Errors({"quad": {"dx": 1e-5, "field": 1e-3}, "U1": {"dy": 2e-5, "exact": True}}, seed=9)
        with tempfile.TemporaryDirectory() as d:
            lat = lt.Lattice.load(_fac_base().save(os.path.join(d, "clean.ssmachine")))
            # типы — из файлов устройств (как у пользователя); тип «жёсткий край» после файла — явная решётка
            # полюсов (элементы те же, в таблице типа появляется энергия файла) — см. test_hard_edge_type_file
            tps = [lt.UndulatorType.from_lte(t.to_lte(os.path.join(d, t.name + ".lte"), energy_mev=3000.0))
                   for t in (_FAC_CPMU, U30)]
            U = lt.UndulatorSet(tps, _fac_und_set().placements)
            f = lt.Facility(lat, undulators=U, cavities=_fac_cav_set(), screens=_fac_scr_set(), errors=e, name="Проба")
            p = f.save(os.path.join(d, "pass"))
            self.assertTrue(p.endswith("facility.json"))
            g = lt.Facility.load(os.path.join(d, "pass"))
            g2 = lt.Facility.load(g.save(os.path.join(d, "pass2")))      # и второй круг
            names = sorted(os.listdir(os.path.join(d, "pass")))
            self.assertEqual(names, ["cavities", "errors.json", "facility.json", "lattice.ssmachine", "screens.csv",
                                     "undulators"])
        self.assertEqual(g.name, "Проба")
        tw, st = self._check(f, g)
        self._check(f, g2)
        self.result = (tw["nux"], tw["nuy"], st["U0"])

    def test_hard_edge_type_file(self):
        with tempfile.TemporaryDirectory() as d:
            f = fac().replace(lattice=lt.Lattice.load(_fac_base().save(os.path.join(d, "clean.ssmachine"))))
            g = lt.Facility.load(f.save(os.path.join(d, "p")))
        self.assertIsNone(f.undulators.types["CPMU18"].poles); self.assertIsNotNone(g.undulators.types["CPMU18"].poles)
        ta, tb = f.build().tables(), g.build().tables()
        for k in ta:                                                       # всё бит в бит, кроме энергии типа
            if k != "undulator_types":
                self.assertEqual(ta[k], tb[k], k)

    def test_roundtrip_constructed_lattice(self):
        f = fac(errors=lt.Errors({"quad": {"dx": 1e-5}}, seed=9))           # решётка набрана в коде (не документ)
        with tempfile.TemporaryDirectory() as d:
            g = lt.Facility.load(f.save(d))
        self._check(f, g, exact=False)                                     # длины дрейфов через таблицы — 1e-13


# ─── Неточности в системе зала и таблица геодезии ───
import io                                                   # noqa: E402
from synchrotronsim.facility import _global_to_local       # noqa: E402

def _err_R(w):
    """Матрица поворота на вектор w (ось w/|w|, угол |w|, правый винт) — Родригес, независимо от errors._rotate."""
    w = np.asarray(w, float)
    t = float(np.linalg.norm(w))
    if t == 0.0:
        return np.eye(3)
    k = w / t
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(t) * K + (1 - math.cos(t)) * K @ K


def _err_desc(f, **kw):
    """(кольцо, описание ядра) установки f без ВЧ."""
    r = f.ring(nsl=8, rf=False, **kw)
    return r, r.describe()


def _err_mag_j(lat, M):
    """{адрес: элемент ядра j} (первая обмотка) собранной решётки lat и её машины M."""
    amap = lat.instance_addresses()
    E = M.elements
    out = {}
    for j in range(len(E)):
        out.setdefault(amap[str(M.instances.instance_id[E.members(j)][0])], j)
    return out


class TestErrorsGlobalFrame(_FacReset):
    def test_validation_and_file(self):
        with self.assertRaises(ValueError):                                 # смешивать в одной записи нельзя
            lt.Errors({"quad": {"frame": "global", "dX": 1e-5, "dx": 1e-5}}, seed=1)
        with self.assertRaises(ValueError):                                 # глобальные ключи без frame global
            lt.Errors({"quad": {"dX": 1e-5}}, seed=1)
        with self.assertRaises(ValueError):
            lt.Errors({"quad": {"frame": "global", "dyaw": 1e-5}}, seed=1)
        with self.assertRaises(ValueError):
            lt.Errors({"quad": {"frame": "zal", "dX": 1e-5}}, seed=1)
        with self.assertRaises(ValueError):
            lt.Errors({"girder": {"frame": "global", "dx": 1e-5}}, seed=1)
        with self.assertRaises(ValueError):                                 # СКО global — тоже нужно зерно
            lt.Errors({"quad": {"frame": "global", "dX": 1e-5}})
        lt.Errors({"SP01.QF": {"frame": "global", "dX": 1e-5, "exact": True}})   # точные — без зерна
        # разные записи — можно; local по умолчанию и явный local — одно и то же (без ключа frame)
        e = lt.Errors({"quad": {"frame": "global", "dX": 1e-5, "rZ": 1e-4, "field": 1e-3},
                       "dipole": {"frame": "local", "dx": 1e-5}}, seed=3)
        self.assertEqual(e.tolerances["dipole"], {"dx": 1e-5})
        self.assertEqual(e.tolerances["quad"]["frame"], "global")
        self.assertEqual(e._key(), lt.Errors({"quad": dict(e.tolerances["quad"]), "dipole": {"dx": 1e-5}}, seed=3)._key())
        with tempfile.TemporaryDirectory() as d:
            p = e.save(os.path.join(d, "e.json"), lattice=fac().build())
            e2 = lt.Errors.load(p)
        self.assertEqual(e2._key(), e._key())
        self.assertEqual(e2.realize(fac().build()).pose.tolist(), e.realize(fac().build()).pose.tolist())

    def test_conversion_formulas_small_angles(self):
        """Перевод в рамку элемента: сдвиг — проекции; поворот — dyaw = ω·v, dpitch = ω·u, droll = ω·a (точно для
        поворота вокруг одной оси рамки, в первом порядке — для любого)."""
        import matrix_tracker as mt
        rng = np.random.default_rng(5)
        for _ in range(20):
            yaw, pitch, roll = rng.uniform(-math.pi, math.pi), rng.uniform(-1.2, 1.2), rng.uniform(-math.pi, math.pi)
            a, u, v = (np.asarray(x) for x in mt.frame(yaw, pitch, roll))
            D, w = rng.normal(size=3) * 1e-4, rng.normal(size=3) * 1e-6
            p = _global_to_local(list(D) + list(w), a, u, v)
            np.testing.assert_allclose(p[:3], [D @ u, D @ v, D @ a], rtol=0, atol=1e-19)
            np.testing.assert_allclose(p[3:], [w @ v, w @ u, w @ a], rtol=0, atol=1e-11)   # 2-й порядок ~|ω|²
            for ax, k in ((v, 3), (u, 4), (a, 5)):                          # вокруг одной оси рамки — точно
                q = _global_to_local([0, 0, 0] + list(0.3 * ax), a, u, v)
                self.assertAlmostEqual(q[k], 0.3, places=13)
                self.assertAlmostEqual(sum(abs(x) for i, x in enumerate(q) if i != k), 0.0, places=13)

    def test_shift_and_rotation_planar_kernel_geometry(self):
        """Плоское кольцо: каждому магниту свой глобальный сдвиг и поворот (точно) — ядро ставит центр ровно в
        c0 + D, рамку — R(ω)·рамка0. rZ у элемента с осью под углом ψ ≡ dyaw; rX у элемента вдоль X ≡ droll."""
        f0 = fac(undulators=None, cavities=None, screens=None)
        lat = f0.build()
        M = f0.machine()
        J = _err_mag_j(lat, M)
        rng = np.random.default_rng(11)
        spec, want = {}, {}
        for a in J:
            if ".BPM" in a:
                continue
            D, w = rng.normal(size=3) * 3e-5, rng.normal(size=3) * 2e-4
            spec[a] = {"frame": "global", "dX": D[0], "dY": D[1], "dZ": D[2], "rX": w[0], "rY": w[1], "rZ": w[2],
                       "exact": True}
            want[J[a]] = (D, w)
        r0, d0 = _err_desc(f0)
        r1, d1 = _err_desc(f0.replace(errors=lt.Errors(spec)))
        self.addCleanup(r0.close); self.addCleanup(r1.close)
        self.assertEqual(len(want), 32)                                   # 8 ячеек × (2 квадруполя + 2 изгиба)
        for j, (D, w) in want.items():
            np.testing.assert_allclose(d1["center"][j] - d0["center"][j], D, rtol=0, atol=2e-14)
            R = _err_R(w)
            for c in ("axis", "uhat", "vhat"):
                np.testing.assert_allclose(d1[c][j], R @ d0[c][j], rtol=0, atol=1e-14)
        # rZ у элемента с осью под углом ψ ≡ dyaw ядра; rX/rY у элемента вдоль X ≡ droll/dpitch
        qf3 = J["SP03.QF"]
        psi = math.atan2(d0["axis"][qf3][1], d0["axis"][qf3][0])
        self.assertGreater(abs(psi), 0.5)
        v = lt.Errors({"SP03.QF": {"frame": "global", "rZ": 1e-4, "exact": True},
                       "SP01.QF": {"frame": "global", "rX": 2e-4, "exact": True},
                       "SP01.BPM.1": {"frame": "global", "rY": 3e-4, "exact": True}}).realize(lat)
        P = {a: p for a, p in zip(v.addresses, v.pose)}
        self.assertTrue(np.allclose(d0["axis"][J["SP01.QF"]], [1, 0, 0], atol=1e-15))   # SP01 — вдоль X
        np.testing.assert_allclose(P["SP03.QF"], [0, 0, 0, 1e-4, 0, 0], rtol=0, atol=1e-18)
        np.testing.assert_allclose(P["SP01.QF"], [0, 0, 0, 0, 0, 2e-4], rtol=0, atol=1e-18)
        np.testing.assert_allclose(P["SP01.BPM.1"], [0, 0, 0, 0, 3e-4, 0], rtol=0, atol=1e-18)
        # глобальный (dX, 0, 0) у SP03.QF: dx = cos(ψ − 90°)…, т. е. проекции на U и A
        v2 = lt.Errors({"SP03.QF": {"frame": "global", "dX": 1e-4, "exact": True}}).realize(lat)
        u = d0["uhat"][qf3]; ax = d0["axis"][qf3]
        np.testing.assert_allclose(v2.pose[0], [1e-4 * u[0], 0.0, 1e-4 * ax[0], 0, 0, 0], rtol=0, atol=1e-19)

    def test_nonplanar_rigid_hall_motion(self):
        """Неплоские кольца (дог-леги; плоскость изгибов под 45°): один и тот же глобальный сдвиг (dX, 0, 0) и поворот
        всем магнитам — в ядре каждый центр сдвинут ровно на (dX, 0, 0), каждая рамка повёрнута на R(ω), хотя
        рамки элементов наклонены (pitch, roll ≠ 0). Для сравнения тот же сдвиг в local даёт другое."""
        for kind in ("dogleg", "tilt45"):
            lat = _ring3d(kind)
            f0 = lt.Facility(lat)
            M = f0.machine()
            self.assertGreater(np.max(np.abs(M.elements.pitch)) + np.max(np.abs(M.elements.roll)), 0.03)
            w = np.array([1e-4, -2e-4, 3e-4])
            e = lt.Errors({"*": {"frame": "global", "dX": 4e-5, "rX": w[0], "rY": w[1], "rZ": w[2], "exact": True}})
            r0, d0 = _err_desc(f0)
            r1, d1 = _err_desc(f0.replace(errors=e))
            self.addCleanup(r0.close); self.addCleanup(r1.close)
            js = [j for j in range(len(M.elements)) if str(M.elements.kind[j]) not in ("monitor", "marker")]
            self.assertGreater(len(js), 30)
            R = _err_R(w)
            for j in js:
                np.testing.assert_allclose(d1["center"][j] - d0["center"][j], [4e-5, 0, 0], rtol=0, atol=2e-14)
                for c in ("axis", "uhat", "vhat"):
                    np.testing.assert_allclose(d1[c][j], R @ d0[c][j], rtol=0, atol=1e-14)
            r2, d2 = _err_desc(f0.replace(errors=lt.Errors({"*": {"dx": 4e-5, "exact": True}})))
            self.addCleanup(r2.close)
            dc = d2["center"][js] - d0["center"][js]
            self.assertGreater(np.max(np.abs(dc - [4e-5, 0, 0])), 1e-5)      # local dx — вдоль U, не вдоль X

    def test_orbit_kick_points_to_shifted_quad(self):
        """Орбита: фокусирующий по x квадруполь, сдвинутый в зале на (dX, 0, 0), отклоняет частицу на оси К СВОЕМУ
        новому центру: кик в зале = √k·sin(√k·L)·(поперечная горизонтальная часть D); дефокусирующий по x (QD),
        поднятый на dZ, — вверх. Направления осей ядра (+x, +y) — его же uhat/vhat; uhat смотрит наружу кольца."""
        f0 = fac(undulators=None, cavities=None, screens=None)
        lat = f0.build()
        J = _err_mag_j(lat, f0.machine())
        jf, jd = J["SP03.QF"], J["SP03.QD"]
        d = 1e-4
        e = lt.Errors({"SP03.QF": {"frame": "global", "dX": d, "exact": True},
                       "SP03.QD": {"frame": "global", "dZ": d, "exact": True}})
        r, D = _err_desc(f0.replace(errors=e))
        self.addCleanup(r.close)
        r0, D0 = _err_desc(f0)
        self.addCleanup(r0.close)
        Z = r.track_elements(np.zeros((1, 6)))[0] - r0.track_elements(np.zeros((1, 6)))[0]   # вклад ошибок (линейно;
        #                                       строка j — выход элемента j; частица на оси при nsl=8 — не на орбите)
        # наружу кольца: от центра масс центров магнитов
        cm = D0["center"].mean(0)
        u = D0["uhat"][jf]
        self.assertGreater(float(u @ (D0["center"][jf] - cm)), 0.0)        # +x ядра = наружу
        k, L = float(D0["k1"][jf]), float(D0["Leff"][jf])
        self.assertGreater(k, 0.0)
        Dg = np.array([d, 0.0, 0.0])
        Dperp = Dg - (Dg @ D0["axis"][jf]) * D0["axis"][jf]
        kick_hall = Z[jf, 1] * D0["uhat"][jf] + Z[jf, 3] * D0["vhat"][jf]  # кик в зале по осям ядра
        expect = math.sqrt(k) * math.sin(math.sqrt(k) * L) * Dperp
        self.assertGreater(float(kick_hall @ Dperp), 0.0)                   # к новому центру
        np.testing.assert_allclose(kick_hall, expect, rtol=0, atol=1e-6 * np.abs(expect).max())
        # QD (k1 < 0 — фокусирует по y), поднятый на dZ: частица перед ним уже отклонена QF — сравниваем с кольцом
        # только с QF (разность — вклад QD), кик вверх
        rq, _ = _err_desc(f0.replace(errors=lt.Errors({"SP03.QF": {"frame": "global", "dX": d, "exact": True}})))
        self.addCleanup(rq.close)
        Zq = rq.track_elements(np.zeros((1, 6)))[0]
        kd, Ld = float(D0["k1"][jd]), float(D0["Leff"][jd])
        self.assertLess(kd, 0.0)
        self.assertTrue(np.allclose(D0["vhat"][jd], [0, 0, 1], atol=1e-15))
        dyp = Z[jd, 3] - Zq[jd, 3]
        self.assertGreater(dyp, 0.0)
        self.assertAlmostEqual(dyp, math.sqrt(-kd) * math.sin(math.sqrt(-kd) * Ld) * d, delta=1e-6 * abs(dyp))

    def test_sigma_drawn_in_hall_then_converted(self):
        """СКО global: разыгрываются в зале тем же генератором (адрес, зерно), затем переводятся — в ядре сдвиг центра
        каждого квадруполя равен разыгранному вектору зала."""
        f0 = fac(undulators=None, cavities=None, screens=None)
        lat = f0.build()
        J = _err_mag_j(lat, f0.machine())
        e = lt.Errors({"quad": {"frame": "global", "dX": 1e-5, "dY": 2e-5, "dZ": 3e-5, "rZ": 1e-4}}, seed=9)
        r0, d0 = _err_desc(f0)
        r1, d1 = _err_desc(f0.replace(errors=e))
        self.addCleanup(r0.close); self.addCleanup(r1.close)
        qs = [a for a in J if a.split(".")[-1] in ("QF", "QD")]
        self.assertEqual(len(qs), 16)
        sp = e.tolerances["quad"]
        drawn = np.array([e._value(sp, a)[:6] for a in qs])
        self.assertTrue(np.all(np.abs(drawn[:, :3]) <= 2.5 * np.array([1e-5, 2e-5, 3e-5])))
        for a, g in zip(qs, drawn):
            j = J[a]
            np.testing.assert_allclose(d1["center"][j] - d0["center"][j], g[:3], rtol=0, atol=2e-14)
            np.testing.assert_allclose(d1["axis"][j], _err_R(g[3:]) @ d0["axis"][j], rtol=0, atol=1e-14)
        # тот же розыгрыш, что у local с теми же σ (поток генератора один — меняется только система)
        el = lt.Errors({"quad": {"dx": 1e-5, "dy": 2e-5, "dz": 3e-5, "droll": 1e-4}}, seed=9)
        np.testing.assert_array_equal([el._value(el.tolerances["quad"], a)[:6] for a in qs], drawn)

    def test_undulator_as_device_in_hall(self):
        """Ондулятор как целое: глобальный сдвиг и поворот вокруг его центра. ≡ той же позе устройства в его рамке;
        в ядре полюса — жёсткое тело: центр устройства (середина входа первого и выхода последнего) сдвинут на D,
        все рамки повёрнуты на R(ω)."""
        f = fac()
        lat = f.build()
        M = f.machine()
        D, w = np.array([2e-5, -1e-5, 3e-5]), np.array([0.0, 0.0, 2e-5])
        eg = lt.Errors({"U2": {"frame": "global", "dX": D[0], "dY": D[1], "dZ": D[2], "rZ": w[2], "exact": True}})
        vg = eg.realize(lat)
        tb = eg.table(lat)["U2"]
        self.assertAlmostEqual(tb["dy"], D[2], delta=1e-18)                 # V устройства = Z зала
        self.assertAlmostEqual(tb["dyaw"], w[2], delta=1e-15)
        el = lt.Errors({"U2": dict(tb, exact=True)})                        # та же поза в рамке устройства
        np.testing.assert_allclose(el.realize(lat).pose, vg.pose, rtol=0, atol=1e-18)
        r0, d0 = _err_desc(f)
        r1, d1 = _err_desc(f.replace(errors=eg))
        self.addCleanup(r0.close); self.addCleanup(r1.close)
        amap = lat.instance_addresses()
        ks = [k for k, x in enumerate(lat.elements) if x.kind not in lt.NOT_MAGNETS]
        grp = {amap[str(i)]: lat.elements[k].group for i, k in enumerate(ks, 1)}
        js = sorted(j for a, j in _err_mag_j(lat, M).items() if grp.get(a) == "U2")
        self.assertEqual(len(js), 60)
        R = _err_R(w)
        h = lambda d, j, s: d["center"][j] + s * 0.5 * float(d["Leff"][j]) * d["axis"][j]
        C0 = 0.5 * (h(d0, js[0], -1) + h(d0, js[-1], +1))
        C1 = 0.5 * (h(d1, js[0], -1) + h(d1, js[-1], +1))
        np.testing.assert_allclose(C1 - C0, D, rtol=0, atol=2e-14)
        for j in js:
            np.testing.assert_allclose(d1["center"][j], C0 + D + R @ (d0["center"][j] - C0), rtol=0, atol=2e-14)
            np.testing.assert_allclose(d1["axis"][j], R @ d0["axis"][j], rtol=0, atol=1e-14)


class TestErrorsSurveyTable(_FacReset):
    def test_survey_with_sigma_roundtrip(self):
        f0 = fac(undulators=None, cavities=None, screens=None)
        lat = f0.build()
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "geo.csv")
            with io.open(p, "w", encoding="utf-8") as fh:              # руками, как от геодезистов: запятая, пустые
                fh.write("# измерения 2026-12\naddress;dX;dY;dZ;rX;rY;rZ;field\n"
                         "SP05.QF;5,0e-5;-1.2e-5;;0;0;1,5e-4;\nSP02.B.1;0;0;2e-5;1e-4;;;1e-3\n")
            e = lt.Errors.load_survey(p, tolerances={"quad": {"dx": 1e-5}}, seed=7)
            self.assertEqual(e.tolerances["SP05.QF"], {"dX": 5e-5, "dY": -1.2e-5, "rZ": 1.5e-4, "exact": True,
                                                       "frame": "global"})
            self.assertEqual(e.tolerances["SP02.B.1"], {"dZ": 2e-5, "rX": 1e-4, "field": 1e-3, "exact": True,
                                                        "frame": "global"})
            self.assertEqual(e.tolerances["quad"], {"dx": 1e-5})
            T = e.table(lat)
            self.assertAlmostEqual(T["SP02.B.1"]["dy"], 2e-5, delta=1e-20)   # dZ → dy (V = вверх)
            self.assertNotEqual(T["SP01.QF"].get("dx", 0.0), 0.0)            # остальные квадруполи — СКО
            # туда-обратно: точные записи → таблица → те же точные записи
            q = e.save_survey(os.path.join(d, "geo2.csv"))
            with io.open(q, encoding="utf-8") as fh:
                txt = fh.read()
            self.assertIn("address;dX;dY;dZ;rX;rY;rZ;field", txt); self.assertIn("5e-05", txt)
            self.assertNotIn("quad", txt)                                   # СКО в таблицу не входят
            e2 = lt.Errors.load_survey(q, tolerances={"quad": {"dx": 1e-5}}, seed=7, frame="global")
            self.assertEqual(e2._key(), e._key())
            self.assertEqual(e2.realize(lat).pose.tolist(), e.realize(lat).pose.tolist())
            # local-таблица
            el = lt.Errors({"SP01.QD": {"dx": 1e-5, "droll": -2e-4, "exact": True}})
            pl = el.save_survey(os.path.join(d, "loc.csv"))
            self.assertEqual(lt.Errors.load_survey(pl)._key(), el._key())
            with self.assertRaises(ValueError):
                lt.Errors.load_survey(pl, frame="global")                   # заголовок — другой системы
            with self.assertRaises(ValueError):                             # адрес и в таблице, и в допусках
                lt.Errors.load_survey(p, tolerances={"SP05.QF": {"dx": 1e-6, "exact": True}})
            with self.assertRaises(ValueError):                             # две системы — нужна явная
                lt.Errors({"SP01.QD": {"dx": 1e-5, "exact": True},
                           "SP01.QF": {"frame": "global", "dX": 1e-5, "exact": True}}).save_survey(os.path.join(d, "x"))
            bad = os.path.join(d, "bad.csv")
            for body in ("address;dX;dY;dZ;rX;rY\nA;0;0;0;0;0\n", "address;dX;dY;dZ;rX;rY;rZ;dx\nA;0;0;0;0;0;0;0\n",
                         "address;dX;dY;dZ;rX;rY;rZ\nSP01.QF;1;0;0;0;0;0\nSP01.QF;2;0;0;0;0;0\n"):
                with io.open(bad, "w", encoding="utf-8") as fh:
                    fh.write(body)
                with self.assertRaises(ValueError):
                    lt.Errors.load_survey(bad)
            with io.open(bad, "w", encoding="utf-8") as fh:
                fh.write("address;dX;dY;dZ;rX;rY;rZ\nSP09.QF;1e-5;0;0;0;0;0\n")
            with self.assertRaises(ValueError):                             # адрес-опечатка — при розыгрыше
                lt.Errors.load_survey(bad).realize(lat)

    def test_facility_passport_keeps_global(self):
        e = lt.Errors({"quad": {"frame": "global", "dX": 1e-5, "dY": 1e-5}, "SP05.QF": {"frame": "global",
                       "rZ": 1e-4, "exact": True}}, seed=4)
        f = fac(errors=e)
        with tempfile.TemporaryDirectory() as d:
            g = lt.Facility.load(f.save(d))
        self.assertEqual(g.errors._key(), e._key())
        np.testing.assert_array_equal(g.variant().pose, f.variant().pose)


if __name__ == "__main__":
    unittest.main(verbosity=2, warnings="ignore")
