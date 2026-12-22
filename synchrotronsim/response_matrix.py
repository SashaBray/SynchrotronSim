# -*- coding: utf-8 -*-
"""Компактная матрица отклика с подписями строк и столбцов.

    from synchrotronsim import ResponseMatrix
    R = ResponseMatrix.from_csv("d06_sensor_response_h.csv")
    R.matrix, R.rows, R.cols
    R.pinv(rcond=1e-3)
"""
from __future__ import annotations

import csv
import os
from dataclasses import dataclass
from typing import List

import numpy as np


@dataclass
class ResponseMatrix:
    """Матрица отклика: matrix[i, j] = ∂(строка i)/∂(ручка j).

    Хранит только саму матрицу и подписи строк/столбцов — этого достаточно,
    чтобы загрузить CSV, проверить порядок элементов и передать матрицу в
    регулятор. Для полного результата rs.response с единицами и методами
    используется класс Response.
    """

    matrix: np.ndarray
    rows: List[str]
    cols: List[str]

    def __post_init__(self) -> None:
        self.matrix = np.asarray(self.matrix, float)          # приводим матрицу к numpy-массиву
        self.rows = list(self.rows)                            # имена строк в порядке строк матрицы
        self.cols = list(self.cols)                            # имена столбцов в порядке столбцов матрицы
        if self.matrix.ndim != 2:                              # матрица должна быть двумерной
            raise ValueError("ResponseMatrix: matrix должен быть двумерным массивом")
        if self.matrix.shape != (len(self.rows), len(self.cols)):  # размеры должны совпадать с подписями
            raise ValueError(
                f"ResponseMatrix: matrix {self.matrix.shape} не совпадает с rows/cols "
                f"({len(self.rows)}, {len(self.cols)})"
            )

    @property
    def shape(self):
        """Форма матрицы (число строк, число столбцов)."""
        return self.matrix.shape

    def pinv(self, rcond: float = 1e-3) -> np.ndarray:
        """Псевдообратная матрица с отсечкой сингулярных чисел rcond."""
        return np.linalg.pinv(self.matrix, rcond=rcond)

    def solve(self, target, rcond: float = 1e-3) -> np.ndarray:
        """Наименьшие квадраты: ручки, дающие отклик, ближайший к target."""
        return self.pinv(rcond) @ np.asarray(target, float)

    def command_dict(self, values) -> dict:
        """Вектор поправок по столбцам → словарь «адрес ручки → поправка»."""
        values = np.asarray(values, float)
        if values.shape != (len(self.cols),):
            raise ValueError(f"ResponseMatrix.command_dict: вектор {values.shape}, ожидалось ({len(self.cols)},)")
        return {address: float(value) for address, value in zip(self.cols, values)}

    @classmethod
    def from_csv(cls, path: str, delimiter: str = ";", encoding: str = "utf-8-sig") -> "ResponseMatrix":
        """Загружает матрицу из CSV с подписями.

        Ожидает формат демо: первая строка — имена столбцов (первая ячейка
        пустая), первый столбец — имена строк, разделитель по умолчанию «;».
        Десятичная запятая в числах тоже понимается.
        """
        with open(path, encoding=encoding, newline="") as fh:  # utf-8-sig снимает BOM из Excel
            reader = csv.reader(fh, delimiter=delimiter)
            header = next(reader)                              # первая строка: пустая ячейка + столбцы
            cols = header[1:]                                  # имена столбцов без служебной ячейки
            rows, data = [], []                                # имена строк и числа
            for line in reader:                                # каждая следующая строка — строка матрицы
                if not line:                                   # пустые строки пропускаем
                    continue
                rows.append(line[0])                           # имя строки
                data.append([float(v.replace(",", ".")) for v in line[1:]])  # числа, в т.ч. с десятичной запятой
        return cls(np.asarray(data, float), rows, cols)        # собираем объект с проверкой размеров

    def to_csv(self, path: str, delimiter: str = ";", encoding: str = "utf-8-sig",
               fmt: str = "%.10e") -> str:
        """Сохраняет матрицу в CSV в том же формате: подписи строк и столбцов."""
        with open(path, "w", encoding=encoding, newline="") as fh:  # BOM — для русского Excel
            writer = csv.writer(fh, delimiter=delimiter)
            writer.writerow([""] + self.cols)                  # первая строка — имена столбцов
            for row, values in zip(self.rows, self.matrix):    # каждая строка матрицы
                writer.writerow([row] + [fmt % float(v) for v in values])
        return os.fspath(path)                                 # путь сохранённого файла

    def __repr__(self) -> str:
        return f"ResponseMatrix({self.matrix.shape[0]}×{self.matrix.shape[1]}, rows={len(self.rows)}, cols={len(self.cols)})"
