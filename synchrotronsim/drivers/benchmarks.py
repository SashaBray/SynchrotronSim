# -*- coding: utf-8 -*-
"""Эталонные задачи с известным ответом — проверка драйверов (и функций уровня модуля для пула процессов).

zdt1 — фронт Парето f2 = 1 − √f1 при x1 ∈ [0, 1], остальных x = 0 (Zitzler, Deb, Thiele 2000).
ishigami — индексы Соболя известны аналитически (a = 7, b = 0,1; x ∈ [−π, π]³):
    S1 = (0,3139; 0,4424; 0), ST = (0,5576; 0,4424; 0,2437), среднее 3,5, дисперсия 13,845.
branin — минимум 0,397887 в (−π; 12,275), (π; 2,275), (9,42478; 2,475); x ∈ [−5, 10], y ∈ [0, 15].
"""
import math

import numpy as np

ISHIGAMI_S1 = (0.3139, 0.4424, 0.0)
ISHIGAMI_ST = (0.5576, 0.4424, 0.2437)
BRANIN_MIN = 0.397887


def zdt1(d):
    x = np.array([d[k] for k in sorted(d) if k.startswith("x")], float)
    f1 = float(x[0])
    g = 1.0 + 9.0 * float(np.mean(x[1:]))
    return dict(f1=f1, f2=g * (1.0 - math.sqrt(f1 / g)))


def ishigami(d, a=7.0, b=0.1):
    x1, x2, x3 = d["x1"], d["x2"], d["x3"]
    return dict(y=math.sin(x1) + a * math.sin(x2) ** 2 + b * x3 ** 4 * math.sin(x1))


def branin(d):
    x, y = d["x"], d["y"]
    b, c, t = 5.1 / (4 * math.pi ** 2), 5 / math.pi, 1 / (8 * math.pi)
    return dict(f=(y - b * x * x + c * x - 6) ** 2 + 10 * (1 - t) * math.cos(x) + 10, g=x + y)


def failing(d):
    """Для проверки ошибок как данных: x > 0,5 — исключение."""
    if d["x"] > 0.5:
        raise ValueError("пучок потерян")
    return dict(y=d["x"] ** 2)


def with_ctx(d, ctx):
    """Для проверки setup: ctx — словарь, построенный один раз в процессе."""
    return dict(y=ctx["scale"] * d["x"], pid_ctx=ctx["pid"])


def make_ctx(scale):
    import os
    return dict(scale=scale, pid=os.getpid())
