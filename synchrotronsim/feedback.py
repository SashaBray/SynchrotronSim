# -*- coding: utf-8 -*-
"""Шаблоны слоёв обратной связи для Simulator.step.

Цепочка такта:

    Observer → FeedbackLoop → Arbiter → Limits → Board

Observer собирает именованные измерения и общий анализ кольца, FeedbackLoop
вызывает пользовательский закон compute(board, params), Arbiter складывает
команды контуров, Limits ограничивает итоговые приращения, а ControlSystem
связывает слои и записывает команду на доску.

Пользовательский контур наследуется от FeedbackLoop и переопределяет compute;
пользовательский Observer может переопределить analyse или передать analysis
в конструктор.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np


class Observer:
    """Слой измерений: именованные наблюдаемые и общий анализ кольца."""

    def __init__(self, measurements=None, analysis=None, ring=None) -> None:
        """Создаёт наблюдатель.

        Args:
            measurements: словарь «имя → функция(board)» для обычных измерений.
            analysis: callable(ring, board) -> dict с общим анализом кольца.
            ring: кольцо, передаваемое в analysis.
        """
        self.measurements = dict(measurements or {})  # имя → функция(board), возвращающая вектор или None
        self.analysis = analysis                      # пользовательский анализ кольца: (ring, board) → dict
        self.ring = ring                              # кольцо для анализа
        self.cache = {}                               # значения, посчитанные последним read
        self.data = {}                                # данные анализа кольца за последний такт

    def register(self, name, function) -> "Observer":
        """Добавляет наблюдаемую с именем name, которую считает function(board)."""
        self.measurements[str(name)] = function
        return self

    def analyse(self, ring, board):
        """Пользовательский анализ кольца; переопределяется в наследнике."""
        if self.analysis is not None:
            return self.analysis(ring, board)
        return None

    def read(self, board) -> dict:
        """Считает наблюдаемые и анализ кольца один раз за такт."""
        self.cache = {}
        for name, function in self.measurements.items():
            value = function(board)
            self.cache[name] = None if value is None else np.asarray(value, float)
        self.data = {}
        result = self.analyse(self.ring, board)
        if result is not None:
            if not isinstance(result, dict):
                raise TypeError("Observer.analyse должен возвращать dict или None")
            self.data = dict(result)
        return self.cache

    def get(self, name) -> np.ndarray | None:
        """Возвращает значение наблюдаемой name, посчитанное последним read."""
        if name not in self.cache:
            raise KeyError(f"измерение {name!r} не посчитано")
        return self.cache[name]


class FeedbackLoop:
    """Шаблон контура обратной связи с пользовательской функцией compute.

    Пользовательский класс наследуется от FeedbackLoop и переопределяет
    compute(board) -> dict «адрес ручки → поправка». Общие поля name, params,
    enabled, every и rate_hz уже реализованы здесь.
    """

    def __init__(self, name, params=None, enabled=True, every=1, rate_hz=None) -> None:
        """Создаёт контур."""
        self.name = str(name)
        self.params = dict(params or {})
        self.enabled = bool(enabled)
        self.every = int(every)
        self.rate_hz = None if rate_hz is None else float(rate_hz)
        self.next_due = 0.0
        self.calls = 0
        self.last_command = None

        if self.every < 1:
            raise ValueError("every должен быть >= 1")
        if self.rate_hz is not None and self.rate_hz <= 0.0:
            raise ValueError("rate_hz должен быть > 0")

    def compute(self, board) -> dict:
        """Пользовательский закон контура; переопределяется в наследнике."""
        raise NotImplementedError("FeedbackLoop.compute должен быть переопределён")


class Arbiter:
    """Собирает команды контуров в одну команду по адресам ручек."""

    def __init__(self) -> None:
        self.last = {}

    def combine(self, commands) -> dict:
        """Суммирует команды контуров; общие ручки складываются."""
        result = {}
        for command in commands:
            for address, value in command.items():
                result[address] = result.get(address, 0.0) + float(value)
        self.last = result
        return result


class Limits:
    """Ограничивает итоговую команду приводов по адресам."""

    def __init__(self, max_step=None) -> None:
        """max_step — скаляр или словарь «адрес → лимит»; None — без ограничений."""
        if isinstance(max_step, dict):
            self.max_step = {str(k): float(v) for k, v in max_step.items()}
        elif max_step is None:
            self.max_step = None
        else:
            self.max_step = float(max_step)

    def limit_for(self, address) -> float:
        if self.max_step is None:
            return np.inf
        if isinstance(self.max_step, dict):
            return float(self.max_step.get(address, np.inf))
        return self.max_step

    def apply(self, command) -> dict:
        result = {}
        for address, value in command.items():
            limit = self.limit_for(address)
            result[address] = float(np.clip(value, -limit, limit))
        return result


class ControlSystem:
    """Система управления: вызывает Observer, контуры, Arbiter и Limits."""

    def __init__(self, observer, loops, arbiter=None, limits=None) -> None:
        self.observer = observer
        self.loops = list(loops)
        self.arbiter = arbiter if arbiter is not None else Arbiter()
        self.limits = limits if limits is not None else Limits()
        self.cycle = 0
        self.last_commands = {}

    def update(self, board) -> dict:
        """Выполняет один такт обратной связи по доске после серии."""
        measurements = self.observer.read(board)
        commands = []
        for loop in self.loops:
            if not loop.enabled:
                continue
            if loop.rate_hz is not None:
                if board.t + 1e-12 < loop.next_due:
                    continue
            elif self.cycle % loop.every != 0:
                continue

            loop.params.update(measurements)
            loop.params.update(self.observer.data)
            command = loop.compute(board)
            if not isinstance(command, dict):
                raise TypeError(f"контур {loop.name}: compute должен вернуть dict")
            loop.last_command = command
            loop.calls += 1
            if loop.rate_hz is not None:
                loop.next_due = board.t + 1.0 / loop.rate_hz
            if command:
                commands.append(command)

        combined = self.arbiter.combine(commands)
        limited = self.limits.apply(combined)
        if limited:
            addresses = list(limited.keys())
            deltas = [limited[a] for a in addresses]
            board.request(addresses, delta=deltas)

        self.last_commands = limited
        self.cycle += 1
        return limited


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
