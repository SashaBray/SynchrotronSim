# -*- coding: utf-8 -*-
"""Шаблоны контура и орбитера для систем обратной связи.

Пользователь наследует FeedbackLoop и Orbiter, переопределяя только нужные
методы: observe и compute у контура, analyze и postprocess у орбитера.
"""
from __future__ import annotations

from .limits import Limits


class FeedbackLoop:
    """Базовый контур: пользователь наследует его и переопределяет compute."""

    def __init__(
        self,
        name,
        *,
        params=None,
        resources=None,
        enabled=True,
        every=1,
        rate_hz=None,
    ) -> None:
        self.name = str(name)
        self.params = dict(params or {})          # простые сохраняемые настройки
        self.resources = dict(resources or {})    # готовые объекты: матрицы, PID и т. п.
        self.enabled = bool(enabled)
        self.every = int(every)
        self.rate_hz = None if rate_hz is None else float(rate_hz)
        self.next_due = 0.0
        self.calls = 0
        self.last_command = {}

        if self.every < 1:
            raise ValueError("every должен быть >= 1")
        if self.rate_hz is not None and self.rate_hz <= 0.0:
            raise ValueError("rate_hz должен быть > 0")

        self.initialize()                          # пользовательская инициализация объектов контура

    def initialize(self):
        """Пользовательская процедура инициализации ресурсов контура.

        Вызывается один раз из __init__ после заполнения params/resources.
        По умолчанию ничего не делает.
        """
        pass

    def observe(self, board, analysis) -> None:
        """Вызывается каждый такт и позволяет контуру накапливать измерения.

        Метод вызывается до проверки расписания, поэтому контур получает данные
        даже тогда, когда до его очередного compute() ещё далеко. Контур сам решает,
        что накапливать и нужно ли это делать, пока он выключен. По умолчанию метод
        ничего не делает.
        """
        pass

    def compute(self, board, analysis):
        """По умолчанию контур ничего не делает."""
        return {}


class Orbiter:
    """Орбитер: анализ, опрос контуров, обработка, сумма и запись."""

    def __init__(self, loops, limits=None) -> None:
        self.loops = list(loops)
        self.limits = limits if limits is not None else Limits()
        self.analysis = {}
        self.cycle = 0
        self.last_commands = {}

    def analyze(self, board):
        """Пользовательская процедура общего анализа.

        Ничего не возвращает; результат при необходимости записывается в
        self.analysis как JSON-совместимый dict.
        """
        pass

    def postprocess(self, board, commands, analysis):
        """Пользовательская обработка списка команд до суммирования."""
        return commands

    def _is_due(self, loop, board) -> bool:
        """Скрытая машинерия: пора ли запускать этот контур."""
        if not loop.enabled:
            return False
        if loop.rate_hz is not None:
            return board.t + 1e-12 >= loop.next_due
        return self.cycle % loop.every == 0

    def update(self, board):
        """Выполняет один такт и возвращает ту же доску."""
        self.analysis = {}                          # результат общего анализа на этот такт
        self.analyze(board)                         # процедура заполняет self.analysis
        if not isinstance(self.analysis, dict):
            raise TypeError("analyze должен записать в self.analysis словарь")

        for loop in self.loops:
            loop.observe(board, self.analysis)      # каждый такт: контур успевает накопить измерения между срабатываниями

        commands = []
        for loop in self.loops:
            if not self._is_due(loop, board):
                continue

            command = loop.compute(board, self.analysis)
            if not isinstance(command, dict):
                raise TypeError(f"{loop.name}: compute должен возвращать dict")
            loop.calls += 1
            loop.last_command = command
            if command:
                commands.append(command)

            if loop.rate_hz is not None:
                loop.next_due = board.t + 1.0 / loop.rate_hz

        processed = self.postprocess(board, commands, self.analysis)
        if not isinstance(processed, (list, tuple)):
            raise TypeError("postprocess должен возвращать список или кортеж словарей")

        combined = {}
        for command in processed:
            for address, value in command.items():
                combined[address] = combined.get(address, 0.0) + float(value)

        limited = self.limits.apply(combined)

        if limited:
            addresses = list(limited.keys())
            deltas = [limited[a] for a in addresses]
            board.request(addresses, delta=deltas)

        self.last_commands = limited
        self.cycle += 1
        return board
