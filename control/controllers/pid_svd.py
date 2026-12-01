# -*- coding: utf-8 -*-
"""ПИД-регулятор по SVD матрицы отклика (вид контура «pid_svd», synchrotronsim.experiment.LoopSpec).

Ошибка в пространстве актуаторов: e_k = R⁺·(m_k − r) (R⁺ — псевдообратная отклика датчика на актуаторы, отсечка
rcond; r — уставка ref или ноль). Дискретный закон на каждом срабатывании контура (темп — rate контура):

    I_k = I_{k−1} + e_k,      D_k = a·D_{k−1} + (1 − a)·(e_k − e_{k−1}),      u_k = −(kp·e_k + ki·I_k + kd·D_k)

kp, ki, kd — безразмерные коэффициенты НА ШАГ контура (как gain у integral_svd: при kp = kd = 0, ki = gain закон
совпадает с integral_svd до округления); a = d_filter ∈ [0, 1) — сглаживание производной (0 — без фильтра). Чтобы
перейти к непрерывным Kp, Ti, Td при темпе f: kp = Kp, ki = Kp/(Ti·f), kd = Kp·Td·f.
Ограничения хода/скорости актуаторов — профиль приводов опыта (drive_profile); интегратор их не видит (насыщение
привода при большом ki даёт перерегулирование — это поведение реального ПИД без защиты от насыщения).
"""
import numpy as np

from control.controller import Controller


class PidSVD(Controller):
    reads = ["bpm"]

    def __init__(self, name="pid", sensor="bpm", actuator_key="corr.", gain=None, rcond=1e-2, ref=None,
                 kp=0.0, ki=None, kd=0.0, d_filter=0.0):
        ki = float(gain if ki is None and gain is not None else (0.5 if ki is None else ki))
        if not (0.0 <= float(d_filter) < 1.0):
            raise ValueError("pid_svd: d_filter — доля сглаживания производной в [0, 1)")
        super().__init__(name, gain=ki, rcond=rcond, kp=float(kp), ki=ki, kd=float(kd), d_filter=float(d_filter))
        self.sensor = sensor
        self.actuator_key = actuator_key
        self.ref = ref

    def setup(self, resources, schema):
        self.act = [p for p in schema.ids if self.actuator_key in p]
        self.writes = self.act
        rm = resources.response(self.act, [self.sensor])
        self.P = rm.pinv(self.params["rcond"])
        self.reset()

    def update(self, t, view):
        m = view.read(self.sensor)
        if m is None:
            return {}
        if self.ref is not None:
            r = view.ref(self.ref)
            if r is not None:
                m = m - r
        p = self.params
        ki = float(p.get("gain", p["ki"]))                 # gain — ручка оператора (loop.<имя>.gain) = ki
        e = self.P @ np.asarray(m, float)
        self.I = self.I + e
        de = np.zeros_like(e) if self.e_prev is None else e - self.e_prev
        a = p["d_filter"]
        self.D = a * self.D + (1.0 - a) * de
        self.e_prev = e
        self.u = -(p["kp"] * e + ki * self.I + p["kd"] * self.D)
        return {pid: float(self.u[i]) for i, pid in enumerate(self.act)}

    def reset(self):
        n = len(getattr(self, "act", []))
        self.I = np.zeros(n); self.D = np.zeros(n); self.u = np.zeros(n)
        self.e_prev = None

    def track(self, contribution):
        """Безударное включение: интегратор так, чтобы u совпал с текущим вкладом (П и Д начинают с нуля)."""
        if hasattr(self, "act"):
            u = np.array([float(contribution.get(pid, 0.0)) for pid in self.act])
            ki = float(self.params.get("gain", self.params["ki"]))
            self.I = -u / ki if ki else np.zeros_like(u)
            self.D = np.zeros_like(u); self.e_prev = None; self.u = u
