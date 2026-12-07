# -*- coding: utf-8 -*-
"""Частица пучка SynchrotronSim: масса m (МэВ), заряд q (в e, со знаком), аномальный магнитный момент a (G).

Ядро трекает любую частицу: β(δ) часов и ВЧ, удар ВЧ |q|·V, коэффициенты синхротронного излучения (классический
радиус r = q²·r_e·m_e/m, приведённая комптоновская длина ƛ = ħc/m), рассеяние в веществе (|q|), сепаратор (q).
Нормированные силы магнитов k = qB/p задаются уже для своей частицы (как в MAD-X/elegant). Опорная энергия
design_mev — импульс p0c (synchrotronsim.energy).

    from synchrotronsim import particles as pt
    pt.PROTON, pt.ELECTRON, pt.get("proton"), pt.ion(A=208, Z=82, q=54)   # иона: масса из A·u (если не задана)
    ring = CppRing(machine=M, particle="proton")                         # или Lattice(..., particle="proton")

Электрон — по умолчанию везде; его арифметика бит в бит прежняя."""
from __future__ import annotations

import dataclasses
import math

M_E_MEV = 0.51099895069            # электрон, CODATA 2018
M_P_MEV = 938.27208816             # протон
M_MU_MEV = 105.6583755             # мюон
M_D_MEV = 1875.61294257            # дейтрон
M_H3_MEV = 2808.39160743           # гелион (ядро ³He)
M_ALPHA_MEV = 3727.3794066         # α
AMU_MEV = 931.49410242             # атомная единица массы
R_E_M = 2.8179403262e-15           # классический радиус электрона, м
HBARC_MEV_M = 197.3269804e-15      # ħc, МэВ·м
ALPHA_FS = 1.0 / 137.0359895       # постоянная тонкой структуры (как ядро: ISR_K)


@dataclasses.dataclass(frozen=True)
class Particle:
    """name — имя; mass_mev — масса покоя, МэВ; charge — заряд в e со знаком; anomaly — аномалия магнитного момента
    a = (g − 2)/2 (у протона G = 1,7928…); spin — спин (½ для e, p, μ; 1 у дейтрона; 0 у α)."""
    name: str
    mass_mev: float
    charge: float
    anomaly: float = 0.0
    spin: float = 0.5

    def __post_init__(self):
        if not (self.mass_mev > 0.0) or not math.isfinite(self.mass_mev):
            raise ValueError(f"частица {self.name}: масса > 0, МэВ")
        if self.charge == 0.0 or not math.isfinite(self.charge):
            raise ValueError(f"частица {self.name}: заряд ≠ 0 (нейтральные пучки магнитами не ведутся)")

    @property
    def is_electron(self) -> bool:
        """Масса и |заряд| электрона (e⁻ или e⁺): тормозное излучение в веществе, формулы СИ без масштаба."""
        return self.mass_mev == M_E_MEV and abs(self.charge) == 1.0

    @property
    def classical_radius(self) -> float:
        """r = q²·e²/(4πε0·mc²) = q²·r_e·m_e/m, м."""
        return self.charge * self.charge * R_E_M * (M_E_MEV / self.mass_mev)

    @property
    def compton(self) -> float:
        """Приведённая комптоновская длина ƛ = ħ/(mc), м."""
        return HBARC_MEV_M / self.mass_mev

    @property
    def rad_scale(self) -> float:
        """Множитель классического коэффициента СИ ядра относительно электрона: q²·m_e/m."""
        return self.charge * self.charge * (M_E_MEV / self.mass_mev)

    @property
    def isr_scale(self) -> float:
        """Множитель квантового коэффициента (√(r·ƛ)) относительно электрона: |q|·m_e/m."""
        return abs(self.charge) * (M_E_MEV / self.mass_mev)

    def gamma(self, pc_mev):
        """γ = √(p0c² + m²)/m."""
        return math.sqrt(float(pc_mev) ** 2 + self.mass_mev ** 2) / self.mass_mev

    def brho(self, pc_mev) -> float:
        """Магнитная жёсткость Bρ = p/(|q|e), Т·м."""
        return float(pc_mev) * 1e6 / (299792458.0 * abs(self.charge))

    def as_dict(self) -> dict:
        return dataclasses.asdict(self)

    def __str__(self):
        return self.name


ELECTRON = Particle("electron", M_E_MEV, -1.0, 0.00115965218128)
POSITRON = Particle("positron", M_E_MEV, +1.0, 0.00115965218128)
PROTON = Particle("proton", M_P_MEV, +1.0, 1.79284734463)
ANTIPROTON = Particle("antiproton", M_P_MEV, -1.0, 1.79284734463)
MUON = Particle("muon", M_MU_MEV, -1.0, 0.00116592061)          # μ⁻
ANTIMUON = Particle("antimuon", M_MU_MEV, +1.0, 0.00116592061)  # μ⁺
DEUTERON = Particle("deuteron", M_D_MEV, +1.0, -0.1429875, spin=1.0)
HELION = Particle("helion", M_H3_MEV, +2.0, -4.184153686)
ALPHA = Particle("alpha", M_ALPHA_MEV, +2.0, 0.0, spin=0.0)

_BY_NAME = {p.name: p for p in (ELECTRON, POSITRON, PROTON, ANTIPROTON, MUON, ANTIMUON, DEUTERON, HELION, ALPHA)}
_ALIASES = {"e-": "electron", "e": "electron", "e+": "positron", "p": "proton", "p+": "proton", "pbar": "antiproton",
            "mu-": "muon", "mu+": "antimuon", "μ-": "muon", "μ+": "antimuon", "d": "deuteron", "he3": "helion",
            "alpha": "alpha", "α": "alpha"}


def ion(A: int, Z: int, q: float = None, mass_mev: float = None, anomaly: float = 0.0, name: str = None) -> Particle:
    """Ион: массовое число A, атомный номер Z, заряд q (по умолчанию Z — полностью ободранный). Масса — mass_mev, иначе
    A·u − (Z − q)·m_e (без энергии связи, точность ~1e-3; для точных расчётов задайте массу явно)."""
    q = float(Z if q is None else q)
    if mass_mev is None:
        mass_mev = A * AMU_MEV - (Z - q) * M_E_MEV
    return Particle(name or f"ion A={A} Z={Z} q={q:g}", float(mass_mev), q, float(anomaly), spin=0.0)


def get(p=None) -> Particle:
    """Particle по имени («proton», «e+», …), по Particle, по словарю {name, mass_mev, charge, anomaly}; None —
    электрон."""
    if p is None:
        return ELECTRON
    if isinstance(p, Particle):
        return p
    if isinstance(p, dict):
        d = dict(p)
        return Particle(str(d.get("name", "custom")), float(d["mass_mev"]), float(d["charge"]),
                        float(d.get("anomaly", 0.0)), float(d.get("spin", 0.5)))
    s = str(p).strip()
    key = _ALIASES.get(s.lower(), s.lower())
    if key in _BY_NAME:
        return _BY_NAME[key]
    raise ValueError(f"частица «{p}» неизвестна: {sorted(_BY_NAME)} или particles.ion(A, Z, q), Particle(...)")


REFERENCE_FORMAT = "synchrotronsim.reference/1"


@dataclasses.dataclass(frozen=True)
class Reference:
    """Опорная частица установки: вид частицы и опорный импульс p0c, МэВ/c — то, что в SynchrotronSim называют
    энергией установки (design_mev = p0c, synchrotronsim.energy). particle — Particle, имя пресета («electron»,
    «proton», «e+»…), словарь {name, mass_mev, charge, anomaly, spin} или None (электрон): своя частица — Particle(…)
    или ion(A, Z, …). Хранится одним файлом JSON: ref.save(путь) / Reference.load(путь) — частица целиком (имя,
    масса, заряд, аномалия, спин), поэтому своя частица читается без пресета. Объекты на основе: ref.particle —
    Particle, ref.p0c_mev — для Lattice(…, energy_mev=ref.p0c_mev, particle=ref.particle);
    производные — total_energy_mev, kinetic_energy_mev, gamma, beta, brho (Т·м).

        ref = pt.Reference(pt.ELECTRON, 6000.0)
        ref.save("workspace/lte/reference.json")
        ref = pt.Reference.load("workspace/lte/reference.json")
        lat = lt.Lattice("sila26", lt.Lattice.read_lte("sila26.lte"), energy_mev=ref.p0c_mev, particle=ref.particle)"""
    particle: Particle
    p0c_mev: float

    def __post_init__(self):
        object.__setattr__(self, "particle", get(self.particle))
        p = self.p0c_mev
        if isinstance(p, bool) or not (math.isfinite(float(p)) and float(p) > 0.0):
            raise ValueError(f"Reference: p0c_mev — опорный импульс > 0, МэВ/c, а не {p!r}")
        object.__setattr__(self, "p0c_mev", float(p))

    @property
    def total_energy_mev(self) -> float:
        """Полная энергия E = √(p0c² + m²), МэВ."""
        from . import energy as _en
        return _en.total_energy(self.p0c_mev, self.particle)

    @property
    def kinetic_energy_mev(self) -> float:
        """Кинетическая энергия E − m, МэВ."""
        return self.total_energy_mev - self.particle.mass_mev

    @property
    def gamma(self) -> float:
        from . import energy as _en
        return _en.gamma(self.p0c_mev, self.particle)

    @property
    def beta(self) -> float:
        from . import energy as _en
        return _en.beta(self.p0c_mev, self.particle)

    @property
    def brho(self) -> float:
        """Магнитная жёсткость Bρ = p0/(|q|·e), Т·м."""
        from . import energy as _en
        return _en.brho(self.p0c_mev, self.particle)

    def save(self, path: str) -> str:
        """JSON (format synchrotronsim.reference/1): частица целиком и p0c; E, Eк, γ, β, Bρ — справочно (при чтении
        не используются). Возврат пути."""
        import datetime
        import io
        import json
        import os
        d = {"format": REFERENCE_FORMAT, "particle": self.particle.as_dict(), "p0c_mev": self.p0c_mev,
             "for_reference": {"note": "справочно — при чтении не используется",
                               "total_energy_mev": self.total_energy_mev,
                               "kinetic_energy_mev": self.kinetic_energy_mev,
                               "gamma": self.gamma, "beta": self.beta, "brho_Tm": self.brho},
             "written": datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %z")}
        path = os.fspath(path)
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(d, fh, ensure_ascii=False, indent=1)
            fh.write("\n")
        return path

    @classmethod
    def load(cls, path: str) -> "Reference":
        import io
        import json
        import os
        with io.open(os.fspath(path), encoding="utf-8") as fh:
            d = json.load(fh)
        if not str(d.get("format", "")).startswith("synchrotronsim.reference/"):
            raise ValueError(f"{path}: не опорная частица SynchrotronSim (format {REFERENCE_FORMAT})")
        return cls(d["particle"], d["p0c_mev"])

    def __str__(self):
        return (f"{self.particle.name}: p0c = {self.p0c_mev:.9g} МэВ/c, E = {self.total_energy_mev:.9g} МэВ, "
                f"γ = {self.gamma:.9g}, Bρ = {self.brho:.9g} Т·м")


def names():
    return sorted(_BY_NAME)


def of_ring(ring) -> Particle:
    """Частица кольца (CppRing/ExtRing/ra.Ring: атрибут particle), иначе электрон."""
    return get(getattr(ring, "particle", None))
