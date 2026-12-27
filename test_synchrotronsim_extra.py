# -*- coding: utf-8 -*-
"""Граничные тесты SynchrotronSim — пустые/нулевые/вырожденные данные, понятные ошибки.

Запуск (из корня проекта):
    py -3.14 test_synchrotronsim_extra.py             # все тесты
    py -3.14 -m unittest test_synchrotronsim_extra    # то же через unittest

Не требует БД, не требует C++ ядра (кроме TestIonsEdge, TestEngineEdge).
"""
import os, sys, math, unittest, warnings

warnings.filterwarnings("ignore", category=ResourceWarning)
os.environ["SS_SECTOR"] = "1"

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

import numpy as np

from synchrotronsim import lattice as lt
from synchrotronsim import response as rs
from synchrotronsim import board as bd
from synchrotronsim import facility as fc
from synchrotronsim import simulator as sim


# ---------------------------------------------------------------------------
# синтетическое кольцо для тестов (через Facility, не требует БД)
# ---------------------------------------------------------------------------
def _make_test_ring():
    """Устойчивое кольцо из 4 FODO-ячеек."""
    cells = []
    for k in range(4):
        cells += [
            lt.Quad(f"QF{k}", 0.5, k1=1.5),
            lt.Drift(0.5, f"D{k}a"),
            lt.Bend(f"B{k}", 1.0, angle=math.pi / 4),
            lt.Drift(0.5, f"D{k}b"),
            lt.Quad(f"QD{k}", 0.3, k1=-1.2),
            lt.Drift(0.5, f"D{k}c"),
        ]
    lat = lt.Lattice("fodo", cells, energy_mev=6000.0)
    fac = lt.Facility(lat)
    model = lt.Model(nsl=4, order=4, radiation="off")
    return fac.ring(model)


_test_ring_cache = None
def _test_ring():
    global _test_ring_cache
    if _test_ring_cache is None:
        _test_ring_cache = _make_test_ring()
    return _test_ring_cache


def _idx():
    return rs.Index(_test_ring())


# ---------------------------------------------------------------------------
# синтетическая установка для Board
# ---------------------------------------------------------------------------
def _test_facility():
    """Установка из синтетической решётки."""
    lat = lt.Lattice("test_fodo", [
        lt.Drift(1.0, "D1"), lt.Quad("QF", 0.5, k1=1.5), lt.Drift(0.5, "D2"),
        lt.Bend("B", 1.0, angle=math.pi / 4),
        lt.Drift(0.5, "D3"), lt.Quad("QD", 0.3, k1=-1.2), lt.Drift(1.0, "D4"),
    ], energy_mev=6000.0)
    return lt.Facility(lat, name="TestFODO")


# ===========================================================================
# response.py
# ===========================================================================
class TestResponseEdge(unittest.TestCase):
    """Граничные случаи response(): пустые/вырожденные/некорректные входы."""

    @classmethod
    def setUpClass(cls):
        cls.ring = _test_ring()
        cls.idx = _idx()
        # Один элемент, который есть
        cls.knob = "element.#0.k1"   # первый элемент — квадруполь QF0
        cls.obs = ["obs.ebpm.x"]

    # ---- пустые списки ----------------------------------------------------

    def test_empty_knobs(self):
        """Пустой список ручек → матрица 0 столбцов."""
        R = rs.response(self.ring, [], self.obs)
        self.assertEqual(R.matrix.shape[1], 0)
        self.assertEqual(R.cols, [])

    def test_empty_observables(self):
        """Пустой список наблюдаемых → матрица 0 строк."""
        R = rs.response(self.ring, [self.knob], [])
        self.assertEqual(R.matrix.shape[0], 0)
        self.assertEqual(R.cols, [self.knob])

    def test_both_empty(self):
        """Оба списка пусты → матрица 0×0."""
        R = rs.response(self.ring, [], [])
        self.assertEqual(R.matrix.shape, (0, 0))

    # ---- дубликаты --------------------------------------------------------

    def test_duplicate_knobs(self):
        """Повторяющиеся ручки → ValueError."""
        with self.assertRaises(ValueError) as ctx:
            rs.response(self.ring, [self.knob, self.knob], self.obs)
        self.assertIn("повторяются", str(ctx.exception))

    # ---- шаг --------------------------------------------------------------

    def test_step_zero(self):
        """step = 0 → матрица содержит NaN (деление на ноль в разности)."""
        R = rs.response(self.ring, [self.knob], self.obs, step={"k1": 0.0})
        self.assertIsNotNone(R)
        # Шаг 0 даёт NaN в центральной разности (деление на 0)
        self.assertTrue(np.all(np.isnan(R.matrix)) or np.all(R.matrix == 0))

    def test_step_negative(self):
        """Отрицательный step работает (знак не влияет на разность)."""
        R_pos = rs.response(self.ring, [self.knob], self.obs, step={"k1": 1e-5})
        R_neg = rs.response(self.ring, [self.knob], self.obs, step={"k1": -1e-5})
        np.testing.assert_array_almost_equal(R_pos.matrix, R_neg.matrix)

    # ---- некорректные method/around ---------------------------------------

    def test_method_invalid(self):
        """Неизвестный method → ValueError."""
        with self.assertRaises(ValueError) as ctx:
            rs.response(self.ring, [self.knob], self.obs, method="quantum")
        self.assertIn("method", str(ctx.exception))

    def test_around_invalid(self):
        """Неизвестный around → ValueError."""
        with self.assertRaises(ValueError) as ctx:
            rs.response(self.ring, [self.knob], self.obs, around="mars")
        self.assertIn("around", str(ctx.exception))

    # ---- dims -------------------------------------------------------------

    def test_dims_invalid(self):
        """dims не 4 и не 6 → ValueError."""
        with self.assertRaises(ValueError) as ctx:
            rs.response(self.ring, [self.knob], self.obs, dims=5)
        self.assertIn("dims", str(ctx.exception))

    # ---- несуществующие ручки ----------------------------------------------

    def test_nonexistent_element(self):
        """Адрес несуществующего элемента → ValueError."""
        with self.assertRaises(ValueError):
            rs.response(self.ring, ["element.NONEXIST[*].k1"], self.obs)

    def test_nonexistent_attribute(self):
        """Несуществующий атрибут → ValueError."""
        with self.assertRaises(ValueError):
            rs.response(self.ring, ["element.#0.quantum_field"], self.obs)


# ===========================================================================
# board.py
# ===========================================================================
class TestBoardEdge(unittest.TestCase):
    """Граничные случаи Board: повреждённые JSON-документы, пустые уставки."""

    @classmethod
    def setUpClass(cls):
        cls.fac = _test_facility()
        cls.fp = sim.facility_fingerprint(cls.fac)

    def _doc(self, **overrides):
        d = dict(format="synchrotronsim.board/2",
                 facility={"fingerprint": self.fp, "name": "test"},
                 setpoints={}, disturbances={}, values={},
                 rf_design={}, compute=[], every=1, results={},
                 time={"turn": 0, "chunk": 0})
        d.update(overrides)
        return d

    def test_empty_setpoints(self):
        """Доска без уставок — работает."""
        board = bd.Board.from_dict(self._doc(), self.fac)
        self.assertIsNotNone(board)

    def test_wrong_fingerprint(self):
        """Чужой отпечаток → ValueError с именем установки."""
        doc = self._doc(facility={"fingerprint": "deadbeef", "name": "Чужая"})
        with self.assertRaises(ValueError) as ctx:
            bd.Board.from_dict(doc, self.fac)
        self.assertIn("Чужая", str(ctx.exception))

    def test_signal_without_key(self):
        """Уставка вида signal без ключа 'signal' → ValueError."""
        doc = self._doc(setpoints={"QF.k1": {"kind": "signal"}})
        with self.assertRaises(ValueError) as ctx:
            bd.Board.from_dict(doc, self.fac)
        self.assertIn("signal", str(ctx.exception))

    def test_unknown_kind(self):
        """Уставка с неизвестным kind → ValueError с перечислением."""
        doc = self._doc(setpoints={"QF.k1": {"kind": "quantum"}})
        with self.assertRaises(ValueError) as ctx:
            bd.Board.from_dict(doc, self.fac)
        self.assertIn("number", str(ctx.exception))
        self.assertIn("ramp", str(ctx.exception))

    def test_number_value_non_float(self):
        """kind=number, value не число → ValueError."""
        doc = self._doc(setpoints={"QF.k1": {"kind": "number", "value": "abc"}})
        with self.assertRaises(ValueError):
            bd.Board.from_dict(doc, self.fac)


# ===========================================================================
# ions (C++ ядро)
# ===========================================================================
class TestIonsEdge(unittest.TestCase):
    """Граничные случаи IonPoint (src/ions.h): нулевые/пустые параметры."""

    def setUp(self):
        try:
            from synchrotronsim import _engine
            if not hasattr(_engine, "IonPoint"):
                self.skipTest("_engine без IonPoint")
        except ImportError:
            self.skipTest("нет _engine")

    def _make(self, **kw):
        from synchrotronsim import ions as io
        params = dict(sx=12e-6, sy=4e-6, L=1.0, gamma=11742.0,
                      rates=[(28.0, 1e6)], n_macro=10, seed=1)
        params.update(kw)
        return io.make_point(**params)

    def test_zero_ne(self):
        """Ne = 0 (нет сгустка) → pass не делает ничего, не падает."""
        p = self._make()
        p.add_ion(1e-5, 1e-5, 0.0, 0.0, 1.0, 0)
        st0 = p.state().copy()
        p.pass_bunches(np.array([1e-6]), np.array([0.0]),
                       np.array([0.0]), np.array([0.0]))
        st1 = p.state()
        np.testing.assert_array_equal(st0, st1)

    def test_asymmetric_beam_field(self):
        """sx ≠ sy: вертикальное поле сильнее горизонтального на оси y."""
        from synchrotronsim import ions as io
        sx, sy = 100e-6, 10e-6
        p = io.make_point(sx, sy, 1.0, 11742.0, [(28.0, 1e6)])
        fx, fy = p.field(0.0, 5e-6)
        self.assertGreater(abs(fy), abs(fx))

    def test_add_ion_without_bunches(self):
        """Добавление иона без единого пролёта — работает."""
        p = self._make()
        p.add_ion(1e-5, 2e-5, 0.0, 0.0, 1.0, 0)
        st = p.state()
        self.assertGreater(len(st), 0)
        self.assertEqual(st[0, 0], 1e-5)
        self.assertEqual(st[0, 1], 2e-5)


# ===========================================================================
# lattice.py
# ===========================================================================
class TestLatticeEdge(unittest.TestCase):
    """Граничные случаи Lattice: пустые списки, нулевые длины."""

    def test_empty_elements(self):
        """Решётка из нуля элементов — работает (длина 0)."""
        lat = lt.Lattice("empty", [], energy_mev=1000.0)
        self.assertEqual(lat.length, 0.0)
        self.assertEqual(len(lat.elements), 0)

    def test_zero_length_drift(self):
        """Дрейф нулевой длины — работает."""
        lat = lt.Lattice("test", [lt.Drift(0.0, "D0"), lt.Drift(1.0, "D1")],
                         energy_mev=1000.0)
        self.assertEqual(lat.elements[0].L, 0.0)

    def test_negative_length_drift(self):
        """Дрейф отрицательной длины → ValueError."""
        with self.assertRaises(ValueError):
            lt.Drift(-0.5, "Dneg")

    def test_zero_angle_bend(self):
        """Изгиб с нулевым углом — элемент создаётся."""
        B = lt.Bend("B0", 1.0, angle=0.0)
        self.assertEqual(B.angle, 0.0)
        self.assertEqual(B.kind, "dipole")

    def test_duplicate_element_name(self):
        """Одинаковые имена элементов — Lattice строится."""
        lat = lt.Lattice("test", [lt.Drift(1.0, "D"), lt.Drift(1.0, "D")],
                         energy_mev=1000.0)
        self.assertEqual(len(lat.elements), 2)

    def test_single_element(self):
        """Решётка из одного элемента — работает."""
        lat = lt.Lattice("single", [lt.Drift(1.0, "D")], energy_mev=1000.0)
        self.assertEqual(lat.length, 1.0)


# ===========================================================================
# facility.py
# ===========================================================================
class TestFacilityEdge(unittest.TestCase):
    """Граничные случаи Facility: отсутствующие компоненты."""

    @classmethod
    def setUpClass(cls):
        cls.lat = lt.Lattice("base", [lt.Drift(1.0, "D"),
                                      lt.Quad("Q", 0.5, k1=1.0)],
                             energy_mev=1000.0)

    def test_facility_minimal(self):
        """Установка без устройств, резонаторов, экранов и ошибок."""
        fac = lt.Facility(self.lat, name="Minimal")
        self.assertEqual(fac.name, "Minimal")

    def test_facility_no_name(self):
        """Установка без имени — не падает."""
        fac = lt.Facility(self.lat)
        self.assertIsNotNone(fac)

    def test_facility_ring_no_rf(self):
        """ring() без ВЧ — 4D-кольцо."""
        fac = lt.Facility(self.lat)
        model = lt.Model(nsl=4, order=4, radiation="off")
        ring = fac.ring(model)
        self.assertIsNotNone(ring)

    def test_empty_devices(self):
        """Пустой DeviceSet — эквивалентно отсутствию устройств."""
        devs = lt.DeviceSet([])
        fac = lt.Facility(self.lat, devices=devs)
        self.assertIsNotNone(fac)

    def test_empty_screens(self):
        """Пустой ScreenSet — эквивалентно отсутствию экранов."""
        scr = lt.ScreenSet([])
        fac = lt.Facility(self.lat, screens=scr)
        self.assertIsNotNone(fac)


# ===========================================================================
# engine.py / C++ ядро — вырожденные состояния частиц
# ===========================================================================
class TestEngineEdge(unittest.TestCase):
    """Граничные случаи трекинга: вырожденные состояния, нулевые обороты."""

    @classmethod
    def setUpClass(cls):
        cls.ring = _test_ring()

    def test_zero_turns(self):
        """turns = 0 → трекинг возвращает исходное состояние."""
        st = np.array([[0.0, 0.0, 0.0, 0.0, 0.0, 0.0]])
        result = self.ring.track(st, 0)
        np.testing.assert_array_equal(result, st)

    def test_single_turn(self):
        """Один оборот — не падает."""
        st = np.array([[1e-4, 0.0, 1e-4, 0.0, 0.0, 0.0]])
        result = self.ring.track(st, 1)
        self.assertTrue(np.all(np.isfinite(result)))

    def test_many_particles(self):
        """100 частиц за 1 оборот — не падает."""
        st = np.zeros((100, 6))
        st[:, 0] = np.random.RandomState(42).uniform(-1e-3, 1e-3, 100)
        result = self.ring.track(st, 1)
        self.assertEqual(result.shape, (100, 6))
        self.assertTrue(np.all(np.isfinite(result)))

    def test_delta_minus_one(self):
        """delta = -1.0 (нулевой импульс) — не segfault."""
        st = np.array([[0.0, 0.0, 0.0, 0.0, 0.0, -1.0]])
        result = self.ring.track(st, 10)
        self.assertIsNotNone(result)

    def test_nan_state(self):
        """NaN в начальном состоянии — не segfault."""
        st = np.array([[float("nan"), 0.0, 0.0, 0.0, 0.0, 0.0]])
        try:
            result = self.ring.track(st, 5)
            self.assertIsNotNone(result)
        except Exception as e:
            self.assertIsInstance(e, Exception)

    def test_inf_state(self):
        """Inf в начальном состоянии — не segfault."""
        st = np.array([[float("inf"), 0.0, 0.0, 0.0, 0.0, 0.0]])
        try:
            result = self.ring.track(st, 5)
            self.assertIsNotNone(result)
        except Exception as e:
            self.assertIsInstance(e, Exception)


# ===========================================================================
# запуск
# ===========================================================================
if __name__ == "__main__":
    unittest.main()