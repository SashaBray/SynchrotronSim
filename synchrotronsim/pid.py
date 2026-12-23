# -*- coding: utf-8 -*-
"""Векторный PID-регулятор с физическим временем."""
from __future__ import annotations

import numpy as np


class PID:
    """Векторный PID; t — модельное время, dt считается внутри."""

    def __init__(self, kp=0.0, ki=0.0, kd=0.0) -> None:
        self.kp = np.asarray(kp, float)
        self.ki = np.asarray(ki, float)
        self.kd = np.asarray(kd, float)
        self.integral = None
        self.previous = None
        self.last_t = None

    def reset(self) -> None:
        """Сбрасывает накопленное состояние."""
        self.integral = None
        self.previous = None
        self.last_t = None

    def update(self, error, t):
        """Возвращает вектор управления по текущей ошибке и времени t."""
        e = np.asarray(error, float)

        if self.last_t is None:
            if self.integral is None:
                self.integral = np.zeros_like(e)
            self.previous = e.copy()
            self.last_t = float(t)
            return self.kp * e

        if self.integral.shape != e.shape:
            raise ValueError(
                f"PID: размер ошибки {e.shape} не совпадает с накопленным {self.integral.shape}"
            )

        dt = float(t) - self.last_t
        if dt < 0.0:
            raise ValueError(f"PID: время уменьшилось: {t!r} < {self.last_t!r}")
        if dt == 0.0:
            return self.kp * e

        self.integral += e * dt
        derivative = (e - self.previous) / dt
        self.previous = e.copy()
        self.last_t = float(t)

        return self.kp * e + self.ki * self.integral + self.kd * derivative
