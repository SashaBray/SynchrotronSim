# -*- coding: utf-8 -*-
"""Кик-карты вставных устройств (ИД) — модель Эллома (EPAC 1992, «A new approach to the electron beam dynamics
in undulators and wigglers»): ИД заменяется дрейфом длины L с тонким ударом в середине (или N ударами по N
срезам), удар задан таблицей по (x, y) (инструмент 10 обзора).

ФОРМАТ RADIA (текст; его читают pyAT InsertionDeviceKickMap и, через преобразование, elegant UKICKMAP):
  # комментарии, затем: длина ИД [м]; число точек по x; число точек по y; блок START горизонтального удара
  второго порядка [Т²·м²] (строка осей x, затем строки «y  значения»), блок START вертикального; необязательно
  ещё два блока первого порядка [Т·м].

НОРМИРОВКА — как pyAT IdTablePass (сверено опытом): в канонических импульсах ядра
  Δpx = Kx/((Bρ)²·(1+δ)) + Kx1/Bρ,  Δpy — так же;  Bρ — опорная (design_mev).
Удар второго порядка Эллома: K = −½·∇Φ, Φ(x, y) = ∫ [(∫ᶻ Bx dz′)² + (∫ᶻ By dz′)²] dz (интегралы вдоль прямой).

АНАЛИТИЧЕСКИЙ ПЛОСКИЙ ОНДУЛЯТОР со спадом поля поперёк (kx), удовлетворяющий уравнениям Максвелла:
  By = B0·cos(kx·x)·ch(ky·y)·cos(k·z),  Bx = −B0·(kx/ky)·sin(kx·x)·sh(ky·y)·cos(k·z),
  Bz = −B0·(k/ky)·cos(kx·x)·sh(ky·y)·sin(k·z),  k = 2π/λ,  ky² = k² + kx².
Тогда Φ = (L/2)(B0/k)²·[cos²(kx·x)·ch²(ky·y) + (kx/ky)²·sin²(kx·x)·sh²(ky·y)] и
  Kx = −(L/2)(B0/k)²·kx·sin cos·[(kx/ky)²·sh² − ch²],  Ky = −(L/2)(B0/k)²·ky·ch sh·[cos² + (kx/ky)²·sin²].
Предел малых y и kx = 0: Δy′ = −L·B0²/(2(Bρ)²)·y — естественная вертикальная фокусировка (∫B²dz/(Bρ)²);
спад по x (kx > 0) добавляет горизонтальную ДЕфокусировку и нелинейность (ch, sin ⇒ члены y³, x²y …).
"""
import math

import numpy as np

C_LIGHT = 299792458.0
ME_MEV = 0.51099895069


def brho(energy_mev):
    """Bρ, Т·м; energy_mev — опорная энергия в смысле ядра, p0c (synchrotronsim.energy)."""
    return float(energy_mev) * 1e6 / C_LIGHT


class KickMap:
    """Таблица ударов: x (nx), y (ny) [м]; kx, ky (ny, nx) [Т²·м²] второго порядка; kx1, ky1 [Т·м] первого
    (или None); L — длина ИД [м]."""

    def __init__(self, x, y, kx, ky, L, kx1=None, ky1=None):
        self.x = np.asarray(x, float); self.y = np.asarray(y, float)
        self.kx = np.asarray(kx, float); self.ky = np.asarray(ky, float)
        self.kx1 = None if kx1 is None else np.asarray(kx1, float)
        self.ky1 = None if ky1 is None else np.asarray(ky1, float)
        self.L = float(L)
        if self.kx.shape != (len(self.y), len(self.x)) or self.ky.shape != self.kx.shape:
            raise ValueError("кик-карта: таблицы должны быть (ny, nx)")
        if (self.kx1 is None) != (self.ky1 is None):
            raise ValueError("кик-карта: таблицы первого порядка kx1, ky1 задаются обе или ни одной")
        if self.kx1 is not None and (self.kx1.shape != self.kx.shape or self.ky1.shape != self.kx.shape):
            raise ValueError("кик-карта: таблицы первого порядка kx1, ky1 должны быть (ny, nx)")
        if np.any(np.diff(self.x) <= 0) or np.any(np.diff(self.y) <= 0):
            raise ValueError("кик-карта: оси должны возрастать")

    # ---- интерполяция (билинейная, как pyAT IdTablePass)
    def _bilinear(self, T, x, y):
        x = np.asarray(x, float); y = np.asarray(y, float)
        inside = (x >= self.x[0]) & (x <= self.x[-1]) & (y >= self.y[0]) & (y <= self.y[-1])
        i = np.clip(np.searchsorted(self.x, x) - 1, 0, len(self.x) - 2)
        j = np.clip(np.searchsorted(self.y, y) - 1, 0, len(self.y) - 2)
        tx = (x - self.x[i]) / (self.x[i + 1] - self.x[i])
        ty = (y - self.y[j]) / (self.y[j + 1] - self.y[j])
        v = ((1 - tx) * (1 - ty) * T[j, i] + tx * (1 - ty) * T[j, i + 1]
             + (1 - tx) * ty * T[j + 1, i] + tx * ty * T[j + 1, i + 1])
        return np.where(inside, v, np.nan)

    def kick(self, x, y):
        """(Kx, Ky) [Т²·м²] в точках (x, y); вне таблицы — NaN (частица потеряна)."""
        return self._bilinear(self.kx, x, y), self._bilinear(self.ky, x, y)

    def kick1(self, x, y):
        if self.kx1 is None:
            z = np.zeros_like(np.asarray(x, float))
            return z, z
        return self._bilinear(self.kx1, x, y), self._bilinear(self.ky1, x, y)

    # ---- RADIA
    def write_radia(self, path, comment="SynchrotronSim kick map"):
        def block(T):
            out = ["START", "          " + " ".join(f"{v:.10e}" for v in self.x)]
            for j, yy in enumerate(self.y):
                out.append(f"{yy:.10e} " + " ".join(f"{v:.10e}" for v in T[j]))
            return out
        lines = [f"# {comment}", "# Undulator Length [m]", f"{self.L!r}", "# Number of Horizontal Points",
                 str(len(self.x)), "# Number of Vertical Points", str(len(self.y)),
                 "# Total Horizontal 2nd Order Kick [T2m2]"] + block(self.kx) + \
                ["# Total Vertical 2nd Order Kick [T2m2]"] + block(self.ky)
        if self.kx1 is not None:
            lines += ["# Total Horizontal 1st Order Kick [Tm]"] + block(self.kx1) + \
                     ["# Total Vertical 1st Order Kick [Tm]"] + block(self.ky1)
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")
        return path

    @classmethod
    def read_radia(cls, path):
        with open(path, encoding="utf-8") as f:
            rows = [ln.split() for ln in f if ln.strip()]
        data = [r for r in rows if not r[0].startswith("#")]
        L = float(data[0][0]); nx = int(data[1][0]); ny = int(data[2][0])
        blocks = []
        k = 3
        while k < len(data):
            if data[k][0].upper() != "START":
                raise ValueError(f"RADIA: ожидался START, а не {data[k][0]!r}")
            xs = np.array(data[k + 1], float)
            ys = np.array([float(r[0]) for r in data[k + 2: k + 2 + ny]])
            T = np.array([[float(v) for v in r[1:]] for r in data[k + 2: k + 2 + ny]])
            if T.shape != (ny, nx) or len(xs) != nx:
                raise ValueError("RADIA: размер блока не совпадает с заголовком")
            o = np.argsort(xs); p = np.argsort(ys)
            blocks.append((xs[o], ys[p], T[np.ix_(p, o)]))
            k += 2 + ny
        if len(blocks) not in (2, 4):
            raise ValueError("RADIA: нужно 2 (второй порядок) или 4 блока")
        x, y = blocks[0][0], blocks[0][1]
        kx1 = ky1 = None
        if len(blocks) == 4:
            kx1, ky1 = blocks[2][2], blocks[3][2]
        return cls(x, y, blocks[0][2], blocks[1][2], L, kx1, ky1)

    def scaled(self, energy_mev, particle=None):
        """Таблицы в радианах при опорной энергии (как держит ядро): (kx/(Bρ)², ky/(Bρ)², kx1/Bρ, ky1/Bρ);
        particle — частица пучка (Bρ = p/|q|e; таблицы первого порядка — для неё же)."""
        b = brho(energy_mev)
        if particle is not None:
            from .particles import get as _get
            q = abs(_get(particle).charge)
            if q != 1.0:
                b = b / q
        k1x = None if self.kx1 is None else self.kx1 / b
        k1y = None if self.ky1 is None else self.ky1 / b
        return self.kx / b ** 2, self.ky / b ** 2, k1x, k1y


# ---------------------------------------------------------------- источники карт
def planar_undulator(B0, lam, L, x, y, kx=0.0):
    """Аналитическая кик-карта плоского ондулятора (поле — заголовок модуля), Т²·м²."""
    k = 2 * math.pi / lam
    ky = math.sqrt(k * k + kx * kx)
    X, Y = np.meshgrid(np.asarray(x, float), np.asarray(y, float))
    C, S = np.cos(kx * X), np.sin(kx * X)
    Ch, Sh = np.cosh(ky * Y), np.sinh(ky * Y)
    a = 0.5 * L * (B0 / k) ** 2
    r2 = (kx / ky) ** 2
    Kx = -a * kx * S * C * (r2 * Sh * Sh - Ch * Ch)
    Ky = -a * ky * Ch * Sh * (C * C + r2 * S * S)
    return KickMap(x, y, Kx, Ky, L)


def elliptical_undulator(Bx0, By0, lam, L, x, y, kx=0.0, ky=0.0, phase=0.0):
    """Кик-карта эллиптического (APPLE-II, спирального) ондулятора: By-часть (амплитуда By0, спад по x — kx) +
    Bx-часть (Bx0, спад по y — ky; плоский ондулятор, повёрнутый на 90°) со сдвигом фазы phase по z. С первыми
    интегралами I = (X1·sin kz + X2·sin(kz+φ), Y1·sin kz + Y2·sin(kz+φ))/k:
      Φ = (L/2k²)·[X1² + Y1² + X2² + Y2² + 2·cos φ·(X1·X2 + Y1·Y2)],
      X1 = −By0·(kx/k1)·sin(kx·x)·sh(k1·y), Y1 = By0·cos(kx·x)·ch(k1·y), k1² = k² + kx²,
      X2 = Bx0·cos(ky·y)·ch(k2·x), Y2 = −Bx0·(ky/k2)·sin(ky·y)·sh(k2·x), k2² = k² + ky².
    Без спада (kx = ky = 0) перекрёстный член — ноль: удар — сумма двух плоских, от фазы не зависит (By-часть
    фокусирует по y, Bx-часть — по x). Со спадом он ∝ cos φ и связывает плоскости (косой квадруполь у оси ∝ x·y) —
    зависимость фокусировки APPLE-II от фазы."""
    k = 2 * math.pi / lam
    k1, k2 = math.sqrt(k * k + kx * kx), math.sqrt(k * k + ky * ky)
    X, Y = np.meshgrid(np.asarray(x, float), np.asarray(y, float))
    sa, ca, sh1, ch1 = np.sin(kx * X), np.cos(kx * X), np.sinh(k1 * Y), np.cosh(k1 * Y)
    sb, cb, sh2, ch2 = np.sin(ky * Y), np.cos(ky * Y), np.sinh(k2 * X), np.cosh(k2 * X)
    B1, B2 = float(By0), float(Bx0)
    X1, Y1 = -B1 * (kx / k1) * sa * sh1, B1 * ca * ch1
    X2, Y2 = B2 * cb * ch2, -B2 * (ky / k2) * sb * sh2
    X1x, X1y = -B1 * (kx * kx / k1) * ca * sh1, -B1 * kx * sa * ch1
    Y1x, Y1y = -B1 * kx * sa * ch1, B1 * k1 * ca * sh1
    X2x, X2y = B2 * k2 * cb * sh2, -B2 * ky * sb * ch2
    Y2x, Y2y = -B2 * ky * sb * ch2, -B2 * (ky * ky / k2) * cb * sh2
    c = math.cos(phase)
    a = L / (2 * k * k)                                     # K = −½∇Φ
    Kx = -a * (X1 * X1x + Y1 * Y1x + X2 * X2x + Y2 * Y2x + c * (X1x * X2 + X1 * X2x + Y1x * Y2 + Y1 * Y2x))
    Ky = -a * (X1 * X1y + Y1 * Y1y + X2 * X2y + Y2 * Y2y + c * (X1y * X2 + X1 * X2y + Y1y * Y2 + Y1 * Y2y))
    return KickMap(x, y, Kx, Ky, L)


def elliptical_field(Bx0, By0, lam, phase=0.0, kx=0.0, ky=0.0):
    """Поле (x, y, z) → (Bx, By, Bz) эллиптического ондулятора: сумма плоского (By0, kx) и повёрнутого на 90°
    (Bx0, ky) со сдвигом фазы phase (рад) по z."""
    f1 = planar_field(By0, lam, kx)
    f2 = planar_field(Bx0, lam, ky)
    k = 2 * math.pi / lam

    def field(x, y, z):
        bx1, by1, bz1 = f1(x, y, z)
        by2, bx2, bz2 = f2(y, x, z + phase / k)              # повёрнутое: «главная» компонента — Bx
        return bx1 + bx2, by1 + by2, bz1 + bz2
    return field


def planar_field(B0, lam, kx=0.0):
    """Функция поля (x, y, z) → (Bx, By, Bz) [Тл] плоского ондулятора со спадом (z от входа, sin-старт)."""
    k = 2 * math.pi / lam
    ky = math.sqrt(k * k + kx * kx)

    def field(x, y, z):
        cx, sx = np.cos(kx * x), np.sin(kx * x)
        ch, sh = np.cosh(ky * y), np.sinh(ky * y)
        By = B0 * cx * ch * np.cos(k * z)
        Bx = -B0 * (kx / ky) * sx * sh * np.cos(k * z) if kx else 0.0 * By
        Bz = -B0 * (k / ky) * cx * sh * np.sin(k * z)
        return Bx, By, Bz
    return field


def from_field(field, L, x, y, nz=4000, h=1e-6):
    """Кик-карта Эллома численно: Φ(x, y) = ∫[(∫Bx)² + (∫By)²]dz по прямой (трапеции по nz шагам), K = −½∇Φ
    центральными разностями с шагом h. Т²·м²."""
    z = np.linspace(0.0, L, int(nz) + 1)
    dz = z[1] - z[0]

    def Phi(xx, yy):
        Bx, By, _ = field(np.full_like(z, xx), np.full_like(z, yy), z)
        Ix = np.concatenate([[0.0], np.cumsum(0.5 * (Bx[1:] + Bx[:-1]) * dz)])
        Iy = np.concatenate([[0.0], np.cumsum(0.5 * (By[1:] + By[:-1]) * dz)])
        f = Ix * Ix + Iy * Iy
        return float(np.sum(0.5 * (f[1:] + f[:-1]) * dz))
    x = np.asarray(x, float); y = np.asarray(y, float)
    Kx = np.empty((len(y), len(x))); Ky = np.empty_like(Kx)
    for j, yy in enumerate(y):
        for i, xx in enumerate(x):
            Kx[j, i] = -0.5 * (Phi(xx + h, yy) - Phi(xx - h, yy)) / (2 * h)
            Ky[j, i] = -0.5 * (Phi(xx, yy + h) - Phi(xx, yy - h)) / (2 * h)
    return KickMap(x, y, Kx, Ky, L)


def track_field(field, L, x0, y0, energy_mev, nz=20000, charge_sign=-1.0):
    """Прямой трекинг через 3D-поле (z — независимая, RK4, точные уравнения Лоренца для наклонов) из (x0, y0) с
    нулевыми углами. Возврат (x, x′, y, y′) на выходе. Удар второго порядка от знака заряда не зависит."""
    q = charge_sign / brho(energy_mev)

    def rhs(z, s):
        x, xp, y, yp = s
        Bx, By, Bz = field(np.array(x), np.array(y), np.array(z))
        r = math.sqrt(1 + xp * xp + yp * yp)
        ax = q * r * (xp * yp * float(Bx) - (1 + xp * xp) * float(By) + yp * float(Bz))
        ay = q * r * ((1 + yp * yp) * float(Bx) - xp * yp * float(By) - xp * float(Bz))
        return np.array([xp, ax, yp, ay])
    s = np.array([x0, 0.0, y0, 0.0])
    dz = L / nz
    z = 0.0
    for _ in range(int(nz)):
        k1 = rhs(z, s); k2 = rhs(z + dz / 2, s + dz / 2 * k1)
        k3 = rhs(z + dz / 2, s + dz / 2 * k2); k4 = rhs(z + dz, s + dz * k3)
        s = s + dz / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        z += dz
    return s


# ---------------------------------------------------------------- эталон прохода (= элемент ядра)
def _drift(st, L):
    """Точный дрейф ядра (канонические px, py; t — запаздывание пути)."""
    x, px, y, py, t, d = st
    pz = np.sqrt((1 + d) ** 2 - px * px - py * py)
    return x + L * px / pz, px, y + L * py / pz, py, t + L * (1 + d) / pz, d


def apply(states, km, energy_mev, length=None, nslice=1):
    """Проход элемента кик-карты: nslice раз [дрейф ℓ/2 → удар/n → дрейф ℓ/2], ℓ = length/nslice (length — длина
    элемента ядра, по умолчанию km.L). Удар: Δpx = Kx/((Bρ)²(1+δ))/n + Kx1/Bρ/n. states — (n, 6)."""
    st = np.array(states, float, copy=True)
    Lx = float(km.L if length is None else length)
    sx, sy, s1x, s1y = km.scaled(energy_mev)
    sk = KickMap(km.x, km.y, sx, sy, km.L, s1x, s1y)
    n = int(nslice)
    cols = [st[:, i] for i in range(6)]
    for _ in range(n):
        cols = list(_drift(cols, Lx / n / 2.0))
        kx, ky = sk.kick(cols[0], cols[2])
        k1x, k1y = sk.kick1(cols[0], cols[2])
        cols[1] = cols[1] + (kx / (1 + cols[5]) + k1x) / n
        cols[3] = cols[3] + (ky / (1 + cols[5]) + k1y) / n
        cols = list(_drift(cols, Lx / n / 2.0))
    return np.column_stack(cols)
