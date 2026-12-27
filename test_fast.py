# -*- coding: utf-8 -*-
"""Быстрый smoke-прогон SynchrotronSim — < 60 с, без БД, без C++ ядра (где возможно).

Запуск:
    py -3.14 test_fast.py           # быстрый прогон, подробно
    py -3.14 test_fast.py -q        # кратко (только ошибки)
"""
import os, sys, unittest

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, ROOT)

# ---------------------------------------------------------------------------
# Список быстрых тестов из test_synchrotronsim.py
# ---------------------------------------------------------------------------
FAST_CLASSES = [
    # matrix_tracker — базовая физика
    "TestImportsSmoke",
    "TestDrift",
    "TestSymplecticity",
    # Оптика и матрицы переноса
    "TestConventions",
    "TestRadiation",
    "TestFieldYoshida",
    # Решётка и facility
    "TestFacilityParts",
    "TestFacilityBuild",
    "TestFacilityRing",
    # Пучок
    "TestReference",
    # Быстрые тесты отклика (без C++ параллелизма)
    "TestResponseEdge",              # из test_synchrotronsim_extra
    "TestBoardEdge",                 # из test_synchrotronsim_extra
    "TestLatticeEdge",               # из test_synchrotronsim_extra
    "TestFacilityEdge",              # из test_synchrotronsim_extra
    "TestAddressEdge",               # из test_synchrotronsim_extra
    "TestLocoAnalytic",              # быстрый аналитический LOCO
]

# ---------------------------------------------------------------------------
# Сборка suite
# ---------------------------------------------------------------------------
def load_tests(loader, standard_tests, pattern):
    suite = unittest.TestSuite()
    # Из основного файла — только быстрые классы
    main_module = __import__("test_synchrotronsim", fromlist=FAST_CLASSES)
    for name in FAST_CLASSES:
        if hasattr(main_module, name):
            suite.addTests(loader.loadTestsFromTestCase(getattr(main_module, name)))
    # Из extra-файла — все
    extra_module = __import__("test_synchrotronsim_extra", fromlist=[
        "TestResponseEdge", "TestBoardEdge", "TestLatticeEdge",
        "TestFacilityEdge", "TestAddressEdge",
    ])
    for name in ["TestResponseEdge", "TestBoardEdge", "TestLatticeEdge",
                 "TestFacilityEdge", "TestAddressEdge"]:
        if hasattr(extra_module, name):
            suite.addTests(loader.loadTestsFromTestCase(getattr(extra_module, name)))
    return suite


if __name__ == "__main__":
    loader = unittest.TestLoader()
    suite = load_tests(loader, None, None)
    runner = unittest.TextTestRunner(verbosity=2 if "-q" not in sys.argv else 1)
    result = runner.run(suite)
    sys.exit(0 if result.wasSuccessful() else 1)