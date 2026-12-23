# -*- coding: utf-8 -*-
"""Вспомогательные средства для контуров обратной связи.

Здесь собраны загрузка контуров из словаря LOOPS и проверка достижимости
желаемых частот контуров на сетке серий симуляции.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field


@dataclass
class LoopCheck:
    """Проверка частоты одного контура."""

    name: str
    requested_hz: float | None
    actual_hz: float
    max_hz: float
    every: int
    warning: str | None = None


@dataclass
class LoopVerdict:
    """Результат проверки списка контуров."""

    ok: bool
    warnings: list[str] = field(default_factory=list)
    checks: list[LoopCheck] = field(default_factory=list)

    def __bool__(self) -> bool:
        """Позволяет использовать результат проверки как условие."""
        return self.ok


def _ring_period(ring) -> float:
    """Период оборота кольца в секундах."""
    if hasattr(ring, "T0"):
        return float(ring.T0)
    if hasattr(ring, "rev_length"):
        return float(ring.rev_length()) / 299792458.0
    if hasattr(ring, "circumference"):
        return float(ring.circumference) / 299792458.0
    raise TypeError("check_loop_rates: у кольца нет T0, rev_length() или circumference")


def check_loop_rates(loops, ring, turns, tolerance: float = 0.1) -> LoopVerdict:
    """Проверяет достижимость желаемых частот контуров на сетке серий."""
    if int(turns) != turns or int(turns) < 1:
        raise ValueError(f"turns должен быть целым >= 1, а не {turns!r}")
    if tolerance < 0.0:
        raise ValueError(f"tolerance должен быть >= 0, а не {tolerance!r}")

    t0 = _ring_period(ring)
    series_s = int(turns) * t0
    max_hz = 1.0 / series_s
    checks, warnings = [], []

    for loop in loops:
        every = int(loop.every)
        requested = None if loop.rate_hz is None else float(loop.rate_hz)
        if requested is None:
            actual = 1.0 / (every * series_s)
        else:
            period = 1.0 / requested
            n_series = max(1, int(math.ceil(period / series_s - 1e-12)))
            actual = 1.0 / (n_series * series_s)

        warning = None
        if requested is not None:
            if requested > max_hz:
                warning = (f"заданная частота {requested:.3g} Гц выше максимальной {max_hz:.3g} Гц "
                           f"при серии {series_s:.3g} с; фактически {actual:.3g} Гц")
            else:
                rel = abs(actual - requested) / requested
                if rel > tolerance:
                    warning = (f"заданная частота {requested:.3g} Гц, фактическая {actual:.3g} Гц "
                               f"(расхождение {rel * 100:.1f}%); шаг сетки серий {max_hz:.3g} Гц")

        checks.append(LoopCheck(loop.name, requested, actual, max_hz, every, warning))
        if warning is not None:
            warnings.append(f"{loop.name}: {warning}")

    return LoopVerdict(not warnings, warnings, checks)


def build_loops(config, resources=None):
    """Собирает контуры из словаря LOOPS: {имя: {file, class, params, ...}}.

    resources — словарь вида {имя контура: {имя ресурса: объект}}; каждый
    контур получает только свой вложенный словарь.
    """
    import importlib

    by_loop = dict(resources or {})
    loops = []
    for name, spec in config.items():
        module = importlib.import_module(spec["file"])
        cls = getattr(module, spec["class"])
        loop_resources = by_loop.get(name, {})
        if not isinstance(loop_resources, dict):
            raise TypeError(f"resources[{name!r}] должен быть словарём")
        loop = cls(
            name=name,
            params=spec.get("params", {}),
            resources=loop_resources,
            enabled=spec.get("enabled", True),
            every=spec.get("every", 1),
            rate_hz=spec.get("rate_hz"),
        )
        loops.append(loop)
    return loops
