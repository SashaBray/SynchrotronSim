# -*- coding: utf-8 -*-
"""Ограничение команд по адресам параметров.

Limits хранит один общий предел или словарь пределов по адресам и умеет
обрезать готовую команду «адрес → приращение».
"""
from __future__ import annotations

import numpy as np


class Limits:
    """Ограничивает итоговую команду приводов по адресам."""

    def __init__(self, max_step=None) -> None:
        """max_step — скаляр или словарь «адрес → лимит»; None — без ограничений."""
        if isinstance(max_step, dict):                        # лимиты заданы по адресам
            self.max_step = {str(k): float(v) for k, v in max_step.items()}  # ключи и значения приводим к нужным типам
        elif max_step is None:                                # ограничений нет
            self.max_step = None
        else:                                                 # один общий лимит для всех адресов
            self.max_step = float(max_step)

    def limit_for(self, address) -> float:
        """Возвращает лимит для одного адреса."""
        if self.max_step is None:                             # ограничений нет — лимит бесконечный
            return np.inf                                     # бесконечный предел не ограничивает
        if isinstance(self.max_step, dict):                   # лимиты заданы словарём
            return float(self.max_step.get(address, np.inf))  # нет адреса — без ограничения
        return self.max_step                                  # общий лимит для всех адресов

    def apply(self, command) -> dict:
        """Ограничивает каждое приращение команды по его лимиту."""
        result = {}                                           # новая ограниченная команда
        for address, value in command.items():                # обходим адреса команды
            limit = self.limit_for(address)                   # предел для этого адреса
            result[address] = float(np.clip(value, -limit, limit))  # обрезаем значение с двух сторон
        return result                                         # возвращаем ограниченную команду
