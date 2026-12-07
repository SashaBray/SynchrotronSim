# -*- coding: utf-8 -*-
"""Многочастичные пучки для трекинга (инструмент 2 обзора «потери и время жизни», 2026-11-27).

  matched_gaussian(M, n, emittances, orbit, seed) — согласованный с кольцом гауссов пучок по собственным модам
      матрицы оборота M (6×6 или 4×4): связь плоскостей учтена, моды — по симплектическому весу (как
      ring_analysis.eigen_tunes). Состояние частицы z = orbit + Re Σ_k 2·√J_k·e^{iφ_k}·v_k, J_k ~ Exp(ε_k),
      φ_k ~ U[0, 2π), v_k — собственный вектор с нормировкой Im(v̄ᵀ·J·v) = 1. Тогда J_k = |v̄_kᵀ·J·z|² — обычное
      действие (x = √(2Jβ)·cos φ), и ε_k = ⟨J_k⟩ — rms-эмиттанс моды (|Im λ(Σ·J)| матрицы вторых моментов).
      До 2026-11-30 амплитуда была √(2J): пучок выходил с rms-эмиттансом ε/2 (σ меньше в √2).
  twiss_gaussian(n, twiss, emit_x, emit_y, sigma_delta, sigma_t, center, seed) — пучок по параметрам Твисса в
      плоскости (без связи): инжектируемый пучок из бустера/канала, не согласованный с кольцом.
  from_sdds(path) — частицы из файла elegant (x xp y yp t p) → канонические состояния ядра (нужен elegant).

Состояние ядра — (x, px, y, py, t, δ): px, py — канонические (поперечный импульс / p0), t — путь c·t, м.

Beam — неизменяемое ОПИСАНИЕ пучка установки (вид, размеры, центр, зерно) → частицы по запросу; Beam.equilibrium —
равновесный пучок в плоскости старта установки (docs/SIMULATOR_ARCHITECTURE.md, этап А). Розыгрыш — from_spec."""
import math
import os
from typing import Optional

import numpy as np

C_LIGHT = 299792458.0


def _J(n):
    J = np.zeros((n, n))
    for i in range(0, n, 2):
        J[i, i + 1], J[i + 1, i] = 1.0, -1.0
    return J


def symplectic_form(M):
    """Форма J, которую сохраняет матрица оборота (MᵀJM ≈ J): блоки (x, px), (y, py), (t, δ) со знаком +, у 6×6 —
    и вариант с −J₂ в продольном блоке (t ядра — путь с запаздыванием; знак пары зависит от определения t).
    Берётся та, у которой невязка меньше."""
    M = np.asarray(M, float)
    n = M.shape[0]
    J = _J(n)
    if n == 6:
        Jm = J.copy(); Jm[4:, 4:] *= -1.0
        if np.linalg.norm(M.T @ Jm @ M - Jm) < np.linalg.norm(M.T @ J @ M - J):
            J = Jm
    return J


def eigenmodes(M):
    """Собственные моды матрицы оборота: [(λ, v)] — по моде на плоскость в порядке x, y[, z]; v нормирован так,
    что Im(v̄ᵀ·J·v) = 1 (знак Крейна положительный; J — symplectic_form(M)). Тогда у частицы z (от орбиты)
    действие моды J_k = |v̄_kᵀ·J·z|² (x = √(2Jβ)·cos φ). Плоскость моды — по симплектическому весу пары координат."""
    M = np.asarray(M, float)
    n = M.shape[0]
    if n not in (4, 6) or M.shape != (n, n):
        raise ValueError("матрица оборота 4×4 или 6×6")
    if not np.all(np.isfinite(M)):                         # частица потеряна за оборот — матрицы нет
        raise ValueError("one-turn matrix contains NaN/inf: a particle is lost within one turn (the ring is unstable "
                         "with this model, e.g. too few slices per magnet, or the orbit hits the apertures) — "
                         "no matched beam")
    J = symplectic_form(M)
    lam, vec = np.linalg.eig(M)
    up = [k for k in range(n) if lam[k].imag > 0]
    if len(up) != n // 2:
        raise ValueError("неустойчивая мода (вещественные собственные значения) — согласованного пучка нет")
    modes = []
    for k in up:
        v = vec[:, k]
        w = (np.conj(v) @ J @ v).imag
        if w < 0:                                          # знак Крейна: берём сопряжённую пару
            v, lam_k, w = np.conj(v), np.conj(lam[k]), -w
        else:
            lam_k = lam[k]
        v = v / np.sqrt(w)
        weights = [abs((np.conj(v[i:i + 2]) @ J[:2, :2] @ v[i:i + 2]).imag) for i in range(0, n, 2)]
        modes.append((int(np.argmax(weights)), lam_k, v))
    planes = [p for p, _, _ in modes]
    if sorted(planes) != list(range(n // 2)):
        raise ValueError("моды не разделяются по плоскостям (сильная связь) — задайте эмиттансы мод явно")
    modes.sort(key=lambda t: t[0])
    return [(lam_k, v) for _, lam_k, v in modes]


def matched_gaussian(M, n, emittances, orbit=None, seed=0):
    """Согласованный гауссов пучок: emittances — (εx, εy) или (εx, εy, εz) rms-эмиттансы мод (м·рад; εz = σδ·σt по
    продольной моде, м). orbit — центр (замкнутая орбита, 6 чисел; None — нули). Для 4×4 δ и t = орбите."""
    modes = eigenmodes(M)
    k = len(modes)
    eps = np.asarray(emittances, float)
    if eps.shape != (k,):
        raise ValueError(f"нужно {k} эмиттанса(ов) по модам матрицы {2 * k}×{2 * k}")
    g = np.random.default_rng(seed)
    z = np.zeros((int(n), 2 * k))
    for (lam_k, v), e in zip(modes, eps):
        J = g.exponential(e, size=int(n)) if e > 0 else np.zeros(int(n))
        phi = g.uniform(0.0, 2.0 * np.pi, size=int(n))
        z += np.real(2.0 * np.sqrt(J)[:, None] * np.exp(1j * phi)[:, None] * v[None, :])
    out = np.zeros((int(n), 6))
    if orbit is not None:
        out[:] = np.asarray(orbit, float)[:6]
    out[:, :2 * k] += z
    return out


def twiss_gaussian(n, twiss, emit_x, emit_y, sigma_delta=0.0, sigma_t=0.0, center=None, seed=0):
    """Гауссов пучок по Твиссу в плоскости (плоскости не связаны): twiss — dict(betax, alphax, betay, alphay[,
    etax, etapx, etay, etapy]); emit — геометрические эмиттансы (м·рад), σδ, σt (путь c·t, м). Дисперсия
    добавляет η·δ к x и η'·δ к px. center — смещение центра пучка (6 чисел)."""
    g = np.random.default_rng(seed)
    n = int(n)
    out = np.zeros((n, 6))
    for (b, a, e), (i, ip) in (((twiss["betax"], twiss.get("alphax", 0.0), emit_x), (0, 1)),
                               ((twiss["betay"], twiss.get("alphay", 0.0), emit_y), (2, 3))):
        u = g.standard_normal(n) * np.sqrt(e * b)
        up = (g.standard_normal(n) * np.sqrt(e / b)) - a / b * u
        out[:, i], out[:, ip] = u, up
    d = g.standard_normal(n) * sigma_delta
    out[:, 5] = d
    out[:, 4] = g.standard_normal(n) * sigma_t
    out[:, 0] += twiss.get("etax", 0.0) * d; out[:, 1] += twiss.get("etapx", 0.0) * d
    out[:, 2] += twiss.get("etay", 0.0) * d; out[:, 3] += twiss.get("etapy", 0.0) * d
    if center is not None:
        out += np.asarray(center, float)[:6]
    return out


BEAM_KINDS = ("gaussian", "twiss", "matched", "particles")


def from_spec(spec: dict, ring=None, orbit=None, seed: int = 0):
    """Пучок опыта по описанию (Experiment.beam) → состояния ядра (n, 6) у плоскости старта:
      {"kind": "gaussian", "n": N, "sigma": [σx, σpx, σy, σpy, σt, σδ]}            — независимые гауссы вокруг орбиты
      {"kind": "twiss", "n": N, "emit_x": εx, "emit_y": εy, "sigma_delta": σδ, "sigma_t": σt[, "twiss": {…}]}
                                     — по Твиссу (не задан — Твисс кольца у старта; у линии — её twiss0/периодический)
      {"kind": "matched", "n": N, "emittances": [εx, εy(, εz)]}                     — согласованный по модам оборота
      {"kind": "particles", "states": [[x, px, y, py, t, δ], …]}                     — явные частицы (смещения от орбиты)
      {"kind": "file", "path": "beam.h5"}                                            — openPMD (exchange.read_openpmd)
    orbit — центр (замкнутая орбита/вход линии; None — нули); "offset" (6 чисел) — сдвиг центра пучка (инжекция)."""
    s = dict(spec)
    kind = s.get("kind", "gaussian")
    if kind not in BEAM_KINDS:
        raise ValueError(f"пучок: kind {kind!r}; допустимы {BEAM_KINDS}")
    c = np.zeros(6) if orbit is None else np.asarray(orbit, float).reshape(6).copy()
    if s.get("offset") is not None:
        c = c + np.asarray(s["offset"], float).reshape(6)
    seed = int(s.get("seed", seed))
    if kind == "gaussian":
        sig = np.asarray(s.get("sigma", [0.0] * 6), float).reshape(6)
        return c + np.random.default_rng(seed).standard_normal((int(s["n"]), 6)) * sig
    if kind == "twiss":
        tw = s.get("twiss")
        if tw is None:
            if ring is None:
                raise ValueError("пучок twiss: задайте twiss или кольцо")
            import ring_analysis as ra
            t = ra.twiss(ring)
            if ra.is_line(ring):                           # линия: пучок — у СТАРТА (её twiss0); строка [-1] — финиш
                t0 = t["twiss0"]
                tw = dict(betax=float(t0["beta_x"]), alphax=float(t0["alpha_x"]), betay=float(t0["beta_y"]),
                          alphay=float(t0["alpha_y"]), etax=float(t0.get("eta_x", 0.0)),
                          etapx=float(t0.get("eta_xp", 0.0)), etay=float(t0.get("eta_y", 0.0)),
                          etapy=float(t0.get("eta_yp", 0.0)))
            else:                                          # кольцо: плоскость конца оборота = старт
                tw = dict(betax=float(t["betax"][-1]), alphax=float(t["alphax"][-1]), betay=float(t["betay"][-1]),
                          alphay=float(t["alphay"][-1]), etax=float(t["etax"][-1]), etapx=float(t["etaxp"][-1]),
                          etay=float(t["etay"][-1]), etapy=float(t["etayp"][-1]))
        return twiss_gaussian(int(s["n"]), tw, float(s["emit_x"]), float(s["emit_y"]), float(s.get("sigma_delta", 0)),
                              float(s.get("sigma_t", 0)), center=c, seed=seed)
    if kind == "matched":
        if ring is None:
            raise ValueError("пучок matched: нужно кольцо (матрица оборота)")
        import ring_analysis as ra
        em = list(s["emittances"])
        dims = 6 if len(em) == 3 else 4
        co = ra.closed_orbit(ring, dims=dims) if orbit is None else c
        _, M = ra.one_turn_matrix(ring, orbit=co)
        M = M if dims == 6 else M[:4, :4]
        return matched_gaussian(M, int(s["n"]), em, orbit=c, seed=seed)
    if kind == "particles":
        Z = np.asarray(s["states"], float).reshape(-1, 6)
        return c + Z
    from .exchange import read_openpmd
    Z, meta = read_openpmd(s["path"], energy_mev=s.get("energy_mev"))
    if ring is not None and meta.get("particle") is not None:     # частица файла ≠ частица кольца — предупредить
        from .particles import of_ring
        pf, pr = meta["particle"], of_ring(ring)
        if (pf.mass_mev, pf.charge) != (pr.mass_mev, pr.charge):
            import warnings
            warnings.warn(f"пучок {s['path']}: частица файла {pf.name} (m = {pf.mass_mev} МэВ, q = {pf.charge:g}), а "
                          f"кольца — {pr.name}; состояния взяты как есть", stacklevel=2)
    return np.asarray(Z, float) + (c if s.get("relative") else 0.0)


# ================================================================================================ описание пучка
BEAM_FORMAT = "synchrotronsim.beam/1"
_BEAM_FIELDS = ("kind", "n", "emit_x", "emit_y", "sigma_delta", "sigma_z", "twiss", "sigma", "states",
                "center", "offset", "seed", "note")
_TWISS_KEYS = ("betax", "alphax", "betay", "alphay", "etax", "etapx", "etay", "etapy")


def _six(v, who):
    a = np.asarray(v, float).reshape(-1)
    if a.shape != (6,) or not np.all(np.isfinite(a)):
        raise ValueError(f"Beam: {who} — 6 конечных чисел (x, px, y, py, t, δ), а не {v!r}")
    return [float(x) for x in a]


class Beam:
    """Описание пучка (неизменяемое; «что за пучок», частицы — по запросу). Виды kind:
      "twiss"     — гаусс по функциям Твисса в плоскости старта (плоскости не связаны; дисперсия — η·δ к x):
                    n, emit_x, emit_y (геометрические, м·рад), sigma_delta, sigma_z (м — путь c·t), twiss (dict
                    betax, alphax, betay, alphay[, etax, etapx, etay, etapy]; None — Твисс кольца у старта);
      "matched"   — согласованный с матрицей оборота по собственным модам (связь учтена): n, emit_x, emit_y моды;
                    sigma_delta и sigma_z — продольная мода с εz = σδ·σz (оба 0 — 4D: δ и t как у центра);
      "gaussian"  — независимые гауссы: n, sigma (6 СКО: σx, σpx, σy, σpy, σt, σδ);
      "particles" — явные частицы states ((m, 6) — смещения от центра; из файла — Beam.read_particles(путь),
                    абсолютные состояния: center="zero").
    center — центр: "orbit" (по умолчанию: замкнутая орбита кольца модели в плоскости старта), "zero" или 6 чисел;
    offset — сдвиг центра (инжекция), 6 чисел; seed — зерно розыгрыша; note — пояснение.
    Beam.equilibrium(установка, модель, n) — равновесный пучок у старта; .particles(установка, модель) — (n, 6)
    состояния ядра (кэш); save/load — JSON описания; save_particles — частицы openPMD, read_particles — обратно
    (массив состояний; пучок из них — Beam("particles", states=…, center="zero")). Розыгрыш —
    низкоуровневый beam.from_spec (один способ)."""
    __slots__ = _BEAM_FIELDS + ("_cache",)

    def __init__(self, kind: str = "twiss", n=None, emit_x: float = 0.0, emit_y: float = 0.0,
                 sigma_delta: float = 0.0, sigma_z: float = 0.0, twiss=None, sigma=None, states=None,
                 center="orbit", offset=None, seed: int = 0, note: str = ""):
        kind = str(kind).strip().lower()
        if kind == "file":
            raise ValueError("Beam: вид 'file' убран — частицы из файла читаются отдельно: states = "
                             "Beam.read_particles(путь); пучок — Beam('particles', states=states, center='zero')")
        if kind not in BEAM_KINDS:
            raise ValueError(f"Beam: kind {kind!r}; допустимы {BEAM_KINDS}")
        put = lambda k, v: object.__setattr__(self, k, v)
        nn = None
        if kind in ("twiss", "matched", "gaussian"):
            if n is None or isinstance(n, bool) or int(n) != n or int(n) < 1:
                raise ValueError(f"Beam {kind}: n — целое ≥ 1, а не {n!r}")
            nn = int(n)
        for k, v in (("emit_x", emit_x), ("emit_y", emit_y), ("sigma_delta", sigma_delta), ("sigma_z", sigma_z)):
            if isinstance(v, bool) or not (math.isfinite(float(v)) and float(v) >= 0.0):
                raise ValueError(f"Beam: {k} — конечное ≥ 0, а не {v!r}")
        if kind == "matched" and (float(sigma_delta) > 0) != (float(sigma_z) > 0):
            raise ValueError("Beam matched: продольная мода — и sigma_delta, и sigma_z (εz = σδ·σz), или ни одного (4D)")
        tw = None
        if twiss is not None:
            if kind != "twiss":
                raise ValueError("Beam: twiss — только у kind='twiss'")
            bad = sorted(set(twiss) - set(_TWISS_KEYS))
            if bad:
                raise ValueError(f"Beam: в twiss лишние ключи {bad}; есть {list(_TWISS_KEYS)}")
            tw = {k: float(twiss[k]) for k in _TWISS_KEYS if k in twiss}
            if not (tw.get("betax", 0) > 0 and tw.get("betay", 0) > 0):
                raise ValueError("Beam: twiss — betax > 0 и betay > 0")
        sg = None
        if kind == "gaussian":
            sg = _six([0.0] * 6 if sigma is None else sigma, "sigma")
            if any(x < 0 for x in sg):
                raise ValueError("Beam gaussian: sigma ≥ 0")
        elif sigma is not None:
            raise ValueError("Beam: sigma — только у kind='gaussian'")
        stt = None
        if kind == "particles":
            if states is None:
                raise ValueError("Beam particles: нужны states (m, 6)")
            Z = np.asarray(states, float).reshape(-1, 6)
            stt = [[float(x) for x in row] for row in Z]
            nn = len(stt)
        elif states is not None:
            raise ValueError("Beam: states — только у kind='particles'")
        if isinstance(center, str):
            c = center.strip().lower()
            if c not in ("orbit", "zero"):
                raise ValueError(f"Beam: center — 'orbit' | 'zero' | 6 чисел, а не {center!r}")
            cen = c
        else:
            cen = _six(center, "center")
        put("kind", kind)
        put("n", nn)
        put("emit_x", float(emit_x)); put("emit_y", float(emit_y))
        put("sigma_delta", float(sigma_delta)); put("sigma_z", float(sigma_z))
        put("twiss", tw); put("sigma", sg); put("states", stt)
        put("center", cen)
        put("offset", None if offset is None else _six(offset, "offset"))
        put("seed", int(seed))
        put("note", str(note))
        put("_cache", {})

    def __setattr__(self, k, v):
        raise AttributeError("Beam неизменяем — Beam.replace(**поля)")

    def __getattribute__(self, k):
        v = object.__getattribute__(self, k)
        if k in ("twiss",) and v is not None:
            return dict(v)
        if k in ("center", "offset", "sigma", "states") and isinstance(v, list):
            return [list(x) if isinstance(x, list) else x for x in v]
        return v

    def to_dict(self) -> dict:
        return {k: getattr(self, k) for k in _BEAM_FIELDS}

    def replace(self, **fields) -> "Beam":
        """Новое описание с заменёнными полями."""
        bad = sorted(set(fields) - set(_BEAM_FIELDS))
        if bad:
            raise TypeError(f"Beam.replace: нет полей {bad}; есть {list(_BEAM_FIELDS)}")
        d = self.to_dict()
        d.update(fields)
        return Beam(**d)

    def __eq__(self, other):
        return isinstance(other, Beam) and self.to_dict() == other.to_dict()

    def __hash__(self):
        return hash(repr(self.to_dict()))

    def __reduce__(self):
        return (_beam_from_dict, (self.to_dict(),))

    def __repr__(self):
        bits = [f"{self.kind!r}"]
        if self.n is not None:
            bits.append(f"n={self.n}")
        if self.kind in ("twiss", "matched"):
            bits.append(f"εx={self.emit_x:.4g}, εy={self.emit_y:.4g}, σδ={self.sigma_delta:.4g}, σz={self.sigma_z:.4g}")
        bits.append(f"center={'орбита' if self.center == 'orbit' else self.center}")
        if self.offset is not None:
            bits.append(f"offset={self.offset}")
        bits.append(f"seed={self.seed}")
        return "Beam(" + ", ".join(bits) + ")"

    # ---- файл описания
    def save(self, path: str) -> str:
        """JSON описания (format synchrotronsim.beam/1). Возврат пути."""
        import io
        import json
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with io.open(path, "w", encoding="utf-8") as f:
            json.dump({"format": BEAM_FORMAT, **self.to_dict()}, f, ensure_ascii=False, indent=1)
        return path

    @classmethod
    def load(cls, path: str) -> "Beam":
        import io
        import json
        with io.open(os.fspath(path), encoding="utf-8") as f:
            d = json.load(f)
        if not str(d.pop("format", "")).startswith("synchrotronsim.beam/"):
            raise ValueError(f"{path}: не описание пучка SynchrotronSim (format synchrotronsim.beam/…)")
        if d.get("kind") == "file":
            raise ValueError(f"{path}: пучок вида 'file' (путь к частицам) больше не поддержан — прочитайте частицы "
                             f"Beam.read_particles({d.get('path')!r}) и соберите Beam('particles', states=…, "
                             f"center='zero')")
        bad = sorted(set(d) - set(_BEAM_FIELDS))
        if bad:
            raise ValueError(f"{path}: неизвестные поля пучка {bad}")
        return cls(**d)

    # ---- частицы
    def _needs_ring(self) -> bool:
        return self.center == "orbit" or self.kind == "matched" or \
            (self.kind == "twiss" and self.twiss is None)

    @staticmethod
    def _optics_model(model):
        """Модель для орбиты, Твисса и матрицы: квантовый шум выключен (radiation quantum → mean)."""
        return model.replace(radiation="mean") if model.radiation == "quantum" else model

    def particles(self, facility=None, model=None) -> np.ndarray:
        """Частицы (n, 6) — состояния ядра в плоскости старта установки. Кольцо нужно, если центр — орбита, вид
        matched или Твисс не задан: facility.ring(model) с излучением без квантового шума (mean вместо quantum);
        орбита — 6D при настоящих резонаторах, иначе 4D (при delta идеальных). Кэш по (установка с неточностями, модель);
        возвращается копия."""
        from .facility import Facility, Model
        need = self._needs_ring()
        key = None
        if need:
            if not isinstance(facility, Facility) or not isinstance(model, Model):
                raise ValueError(f"Beam {self.kind}: нужны установка и модель (particles(facility, model)) — центр "
                                 f"по орбите, Твисс кольца или матрица оборота")
            key = (repr(facility._key()), repr(facility.errors._key()) if facility.errors is not None else None,
                   model)
        else:
            key = ("free",)
        if key in self._cache:
            return self._cache[key].copy()
        spec = dict(kind=self.kind, n=self.n, seed=self.seed)
        if self.kind == "twiss":
            spec.update(emit_x=self.emit_x, emit_y=self.emit_y, sigma_delta=self.sigma_delta, sigma_t=self.sigma_z,
                        twiss=self.twiss)
        elif self.kind == "matched":
            em = [self.emit_x, self.emit_y] + ([self.sigma_delta * self.sigma_z] if self.sigma_delta > 0 else [])
            spec.update(emittances=em)
        elif self.kind == "gaussian":
            spec.update(sigma=self.sigma)
        elif self.kind == "particles":
            spec.update(states=self.states)
        if self.offset is not None:
            spec["offset"] = self.offset
        ring = None
        try:
            orbit = None
            if need:
                import ring_analysis as ra
                m = self._optics_model(model)
                ring = facility.ring(m)
                if self.center == "orbit":
                    mode = facility.rf_mode
                    six = mode["kind"] == "sine" and bool(ring.rf)
                    d0 = mode["delta"] if mode["kind"] == "ideal" else 0.0
                    orbit = np.asarray(ra.closed_orbit(ring, delta=d0, dims=6 if six else 4), float).reshape(6)
            if self.center == "zero":
                orbit = np.zeros(6)
            elif self.center != "orbit":
                orbit = np.asarray(self.center, float)
            Z = np.asarray(from_spec(spec, ring=ring, orbit=orbit, seed=self.seed), float)
        finally:
            if ring is not None:
                ring.close()
        self._cache[key] = Z
        return Z.copy()

    def save_particles(self, path: str, facility, model=None, charge_c=None) -> str:
        """Частицы (particles(facility, model)) в openPMD (exchange.write_openpmd): опорный импульс и частица — у
        установки. Возврат пути."""
        from .exchange import write_openpmd
        Z = self.particles(facility, model)
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        return write_openpmd(path, Z, energy_mev=facility.lattice.energy_mev, charge_c=charge_c,
                             particle=facility.lattice._particle)

    @staticmethod
    def read_particles(path: str, energy_mev: Optional[float] = None) -> np.ndarray:
        """Частицы из файла openPMD (save_particles или чужой код) → состояния ядра (n, 6), абсолютные. energy_mev —
        опорный импульс p0c, МэВ/c, к которому приводятся импульсы (по умолчанию — из файла). Пучок из них —
        Beam("particles", states=states, center="zero")."""
        from .exchange import read_openpmd
        Z, _ = read_openpmd(os.fspath(path), energy_mev=energy_mev)
        return np.asarray(Z, float)

    # ---- равновесный пучок
    @classmethod
    def equilibrium(cls, facility, model, n: int, coupling: float = 0.1, seed=None, kind: str = "twiss",
                    offset=None) -> "Beam":
        """Равновесный пучок в плоскости старта установки (то, что раньше собирали вручную):
          - кольцо facility.ring(модель с radiation="mean") — ВЧ модели "sine" (резонаторы установки, синхронная
            фаза по U0), неточности установки; центр — замкнутая 6D-орбита у старта, Твисс — там же (на орбите);
          - εx, σδ — интегралы излучения (rf_settings: ex0, Sdelta0 — проектное кольцо модели с зазорами); связь
            coupling = κ = εy/εx при сохранении суммы: εx = ε0/(1 + κ), εy = κ·ε0/(1 + κ);
          - σz — по продольной собственной моде матрицы оборота на орбите: σz/σδ = |v_t|/|v_δ| (≈ C·|η|/(2π·Qs·β0)
            при малом Qs — прежняя формула C·αc·σδ/(2π·Qs) у электронов).
        kind — "twiss" (гаусс по Твиссу) или "matched" (по модам матрицы оборота, связь учтена). Возврат —
        неизменяемое описание с готовыми числами (Твисс, центр): частицы — particles() без пересчёта кольца. seed —
        зерно розыгрыша (None — зерно модели, нет его — 0). Без настоящих резонаторов равновесной длины нет — ValueError."""
        import ring_analysis as ra
        from .facility import Facility, Model
        from . import energy as en
        if not isinstance(facility, Facility) or not isinstance(model, Model):
            raise TypeError("Beam.equilibrium(facility, model, n): установка lt.Facility и модель lt.Model")
        if facility.rf_mode["kind"] != "sine":
            raise ValueError(f"Beam.equilibrium: у установки нет настоящих резонаторов (CavityType kind='sine'; сейчас "
                             f"{facility.rf_mode['kind'] or 'резонаторов нет'}) — равновесной длины сгустка нет "
                             f"(синхротронных колебаний нет); задайте Beam(kind='twiss', sigma_z=…)")
        k = float(coupling)
        if not (math.isfinite(k) and k >= 0.0):
            raise ValueError(f"Beam.equilibrium: coupling — εy/εx ≥ 0, а не {coupling!r}")
        if kind not in ("twiss", "matched"):
            raise ValueError(f"Beam.equilibrium: kind — 'twiss' | 'matched', а не {kind!r}")
        mm = model.replace(radiation="mean")
        st = facility.rf_settings(mm)
        rad = st["rad"]
        ring = facility.ring(mm)
        try:
            co = np.asarray(ra.closed_orbit(ring, dims=6), float).reshape(6)
            if not np.all(np.isfinite(co)):                 # поиск орбиты вернул NaN — частица теряется за оборот
                raise ValueError(
                    f"Beam.equilibrium: no stable closed orbit — with this model (nsl={model.nsl}, "
                    f"order={model.order}) a particle is lost within one turn. Most often the cause is too few "
                    f"slices per magnet: strong lenses are integrated too coarsely and the optics becomes unstable "
                    f"(a strong-focusing lattice can be unstable at nsl=1–3). Increase nsl (or slices of the "
                    f"strongest lenses), use order=4 and check convergence against a larger nsl. Other causes: "
                    f"errors too large, or the closed orbit outside the apertures.")
            M = np.asarray(ra.one_turn_matrix(ring, orbit=co)[1], float)
            tw = ra.twiss(ring, orbit=co)
            C = float(ring.circumference)
        finally:
            ring.close()
        lam_z, v_z = eigenmodes(M)[2]
        Qs = abs(float(np.angle(lam_z))) / (2.0 * math.pi)
        e0, sd = float(rad["ex0"]), float(rad["Sdelta0"])
        sz = sd * abs(complex(v_z[4])) / abs(complex(v_z[5]))
        lat = facility.build()
        beta0 = float(en.beta(lat.energy_mev, lat.particle))
        sz_formula = C * abs(float(st["eta"])) * sd / (2.0 * math.pi * Qs * beta0)
        twd = None
        if kind == "twiss":
            twd = {"betax": tw["betax"][-1], "alphax": tw["alphax"][-1], "betay": tw["betay"][-1],
                   "alphay": tw["alphay"][-1], "etax": tw["etax"][-1], "etapx": tw["etaxp"][-1],
                   "etay": tw["etay"][-1], "etapy": tw["etayp"][-1]}
        if seed is None:
            seed = model.seed if model.seed is not None else 0
        note = (f"равновесный у старта: ε0 = {e0:.6g} м·рад, κ = {k:g}, σδ = {sd:.6g}, Qs = {Qs:.6g}, "
                f"σz = {sz:.6g} м (C·|η|·σδ/(2π·Qs·β0) = {sz_formula:.6g} м), "
                + (f"ВЧ {st['volt_mv']:g} МВ, h = {st['harmonic']:g}, φs = {st['phase_deg']:.4f}°"
                   if st["harmonic"] is not None else "резонаторы со своими V, φ"))
        return cls(kind=kind, n=n, emit_x=e0 / (1.0 + k), emit_y=k * e0 / (1.0 + k), sigma_delta=sd, sigma_z=sz,
                   twiss=twd, center=[float(x) for x in co], offset=offset, seed=int(seed), note=note)


def _beam_from_dict(d):
    return Beam(**d)


def from_sdds(path, p_central_mev=None, particle=None):
    """Частицы elegant (столбцы x, xp, y, yp, t, p; p — βγ) → состояния ядра. δ = p/p0 − 1, p0 — параметр pCentral
    файла (или p_central_mev); px = xp·(1+δ)/√(1+xp²+yp²) (канонический импульс при наклоне xp = dx/ds);
    t → путь c·(t − ⟨t⟩), м. particle — частица (synchrotronsim.particles; None — электрон): βγ elegant — в единицах
    её массы (p_central_mev → βγ = p0c/m). Нужен elegant (sdds2stream)."""
    import elegant_diag as ed
    cols = ed.columns(os.path.abspath(path), ["x", "xp", "y", "yp", "t", "p"])
    x, xp, y, yp, t, p = (np.asarray(cols[k], float) for k in ("x", "xp", "y", "yp", "t", "p"))
    if p_central_mev is not None:
        if particle is None:
            p0 = float(p_central_mev) / 0.51099895069
        else:
            from .particles import get as _get
            p0 = float(p_central_mev) / _get(particle).mass_mev
    else:
        p0 = float(ed.parameters(os.path.abspath(path), ["pCentral"])["pCentral"])
    d = p / p0 - 1.0
    s = np.sqrt(1.0 + xp * xp + yp * yp)
    return np.column_stack([x, xp * (1 + d) / s, y, yp * (1 + d) / s, C_LIGHT * (t - t.mean()), d])
