# -*- coding: utf-8 -*-
"""Профиль поля источника ондулятора (FieldProfile): форма поля вдоль оси устройства.

Поле источника — это ФОРМА продольного профиля f(s) (s — вдоль оси от центра устройства), а не абсолютная
амплитуда: амплитуда, знак и масштаб по зазору/полю остаются у типа устройства (UndulatorType / DeviceType).
Три вида:
  hard_edge — поле кусками постоянно в полюсе и ноль в зазоре (текущая модель полюсов-диполей);
  sine      — аналитическое описание: в каждом полюсе f(s) = cos(π(s−s_j)/(λ_u/2)), концевые полюса слабее
              автоматически — угол полюса берётся из решётки типа;
  table     — таблица (CSV/JSON): s (м, от центра устройства) и f(s) (нормированная форма; при чтении
              абсолютного поля By оно нормируется на max|By|).

JSON — описание профиля (метаданные, единицы, ссылка на CSV, опорная энергия/зазор), CSV — сама таблица.
Файлы профиля кладутся рядом с типом (.lte) и упоминаются в его заголовке; в машине/паспорте — как ссылка.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os

import numpy as np

FORMAT = "synchrotronsim.field_profile/1"
KINDS = ("hard_edge", "sine", "table")


def _read_table(path, s_col="s_m", b_col=None, delimiter=None):
    """CSV с заголовком: колонки s_col и b_col (или f). Разделитель ; или , — определяется по заголовку."""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        first = fh.readline()
        fh.seek(0)
        delim = delimiter or (";" if ";" in first else ",")
        rd = csv.DictReader(fh, delimiter=delim)
        cols = rd.fieldnames or []
        if s_col not in cols:
            raise ValueError(f"{path}: нет колонки {s_col!r} (есть: {', '.join(cols)})")
        if b_col is None:
            b_col = next((c for c in ("f", "By_over_B0", "By_T", "By", "B") if c in cols), None)
        if b_col is None or b_col not in cols:
            raise ValueError(f"{path}: нет колонки поля (нужна f или By/By_T; есть: {', '.join(cols)})")
        s, b = [], []
        for row in rd:
            if not row or not row.get(s_col, "").strip():
                continue
            try:
                s.append(float(row[s_col].replace(",", ".")))
                b.append(float(row[b_col].replace(",", ".")))
            except ValueError:
                raise ValueError(f"{path}: нечисловая строка {row!r}") from None
    s, b = np.asarray(s, float), np.asarray(b, float)
    if len(s) < 2 or len(s) != len(b):
        raise ValueError(f"{path}: нужно минимум 2 точки s и B одинаковой длины (s {len(s)}, B {len(b)})")
    return s, b, b_col


class FieldProfile:
    """Продольный профиль поля источника (см. шапку модуля). Неизменяемый по смыслу объект."""

    def __init__(self, kind="hard_edge", s=None, f=None, meta=None):
        self.kind = str(kind).strip().lower()
        if self.kind not in KINDS:
            raise ValueError(f"FieldProfile: вид {kind!r} — допустимы {', '.join(KINDS)}")
        self.s = None
        self.f = None
        self.meta = dict(meta or {})
        if self.kind == "table":
            if s is None or f is None:
                raise ValueError("FieldProfile table: нужны массивы s и f (s — м от центра устройства)")
            s = np.asarray(s, float).ravel()
            f = np.asarray(f, float).ravel()
            if s.ndim != 1 or len(s) != len(f) or len(s) < 2:
                raise ValueError("FieldProfile table: s и f — одномерные массивы одинаковой длины ≥ 2")
            if not np.all(np.isfinite(s)) or not np.all(np.isfinite(f)):
                raise ValueError("FieldProfile table: s и f должны быть конечными числами")
            if np.any(np.diff(s) <= 0.0):
                raise ValueError("FieldProfile table: s должен строго возрастать")
            peak = float(np.max(np.abs(f)))
            if not peak > 0.0:
                raise ValueError("FieldProfile table: поле f(s) нулевое")
            self.s = s.copy()
            self.f = (f / peak).copy()                    # форма: max|f| = 1
            self.meta.setdefault("peak", peak)
        else:
            if meta is not None:
                self.meta = dict(meta)

    # ---- конструкторы
    @classmethod
    def hard_edge(cls):
        return cls("hard_edge")

    @classmethod
    def sine(cls):
        """Аналитическая синусоида: в каждом полюсе cos(π(s−s_j)/(λ_u/2)); амплитуды полюсов — из решётки типа."""
        return cls("sine")

    @classmethod
    def from_table(cls, s, f, meta=None):
        return cls("table", s, f, meta)

    @classmethod
    def from_csv(cls, path, s_col="s_m", b_col=None, s_unit="m", normalize=True, meta=None):
        """Таблица из CSV. b_col — имя колонки поля; если это By (не f) и normalize=True — нормируется max|B|."""
        s, b, col = _read_table(os.fspath(path), s_col=s_col, b_col=b_col)
        if s_unit not in ("m", "mm"):
            raise ValueError(f"FieldProfile.from_csv: s_unit — m или mm, а не {s_unit!r}")
        if s_unit == "mm":
            s = s * 1e-3
        is_norm = col in ("f", "By_over_B0")
        if is_norm or not normalize:
            if not normalize and not is_norm:
                peak = 1.0
            else:
                peak = float(np.max(np.abs(b))) or 1.0
            f = b / peak if is_norm else b.copy()
            prof = cls("table", s, f, meta=dict(meta or {}, source=os.path.abspath(os.fspath(path)),
                                                 file=os.path.basename(os.fspath(path)), column=col))
            if is_norm:
                prof.meta.setdefault("peak", 1.0)
        else:
            prof = cls("table", s, b, meta=dict(meta or {}, source=os.path.abspath(os.fspath(path)),
                                                file=os.path.basename(os.fspath(path)), column=col))
        return prof

    @classmethod
    def from_poles_sine(cls, poles, n=1441, energy_mev=None, particle=None, period_m=None):
        """Таблица синус-профиля по явной решётке полюсов (веса — из углов полюсов; концевые слабее).
        s — м от центра устройства; f — нормированная форма (max|f| = 1)."""
        cen, ang = [], []
        spos = 0.0
        for e in poles:
            if getattr(e, "kind", None) == "dipole":
                cen.append(spos + 0.5 * float(e.L))
                ang.append(float(e.angle))
            spos += float(e.L)
        if len(cen) < 4:
            raise ValueError("FieldProfile.from_poles_sine: нужно хотя бы 4 полюса")
        cen = np.asarray(cen, float)
        ang = np.asarray(ang, float)
        M = len(cen)
        lam = 2.0 * float(cen[-1] - cen[0]) / (M - 1)
        if period_m is not None and abs(lam - float(period_m)) > 1e-9 * max(lam, float(period_m)):
            lam = float(period_m)
        Ltot = float(sum(float(e.L) for e in poles))
        sc = cen - 0.5 * Ltot
        thmax = float(np.max(np.abs(ang)))
        if not thmax > 0.0:
            raise ValueError("FieldProfile.from_poles_sine: нулевые углы полюсов")
        s = np.linspace(-0.5 * Ltot, 0.5 * Ltot, int(n))
        f = np.zeros_like(s)
        half = 0.25 * lam
        for sj, a in zip(sc, ang):
            m = np.abs(s - sj) <= half
            if np.any(m):
                f[m] += (a / thmax) * np.cos(np.pi * (s[m] - sj) / (2.0 * half))
        f = f / (float(np.max(np.abs(f))) or 1.0)
        meta = {"energy_mev": None if energy_mev is None else float(energy_mev),
                "particle": particle, "period_m": lam, "n_periods": M // 2, "origin": "center",
                "units": {"s": "m", "f": "1"}, "source": "sine_poles"}
        return cls("table", s, f, meta=meta)

    @classmethod
    def from_json(cls, path):
        """Профиль из JSON (метаданные + для table — ссылка на CSV рядом; s переводится в метры)."""
        p = os.fspath(path)
        with open(p, encoding="utf-8") as fh:
            d = json.load(fh)
        if not isinstance(d, dict):
            raise ValueError(f"{p}: ожидался объект JSON")
        fmt = str(d.get("format", FORMAT))
        if not fmt.startswith("synchrotronsim.field_profile/"):
            raise ValueError(f"{p}: не описание профиля поля (format {fmt!r})")
        kind = str(d.get("kind", "hard_edge")).strip().lower()
        meta = dict(d)
        meta["json"] = os.path.abspath(p)
        if kind == "table":
            dd = d.get("data") or {}
            fn = dd.get("file")
            if not fn:
                raise ValueError(f"{p}: у table нет data.file (CSV с s и f/By)")
            cpath = fn if os.path.isabs(fn) else os.path.join(os.path.dirname(os.path.abspath(p)), fn)
            cols = dd.get("columns") or []
            units = d.get("units") or {}
            su = str(units.get("s", "m")).lower()
            if len(cols) >= 2:
                prof = cls.from_csv(cpath, s_col=cols[0], b_col=cols[1], s_unit=su, meta=meta)
            else:
                prof = cls.from_csv(cpath, s_unit=su, meta=meta)
            prof.meta.update({k: v for k, v in d.items() if k not in ("format", "kind", "data")})
            return prof
        return cls(kind, meta=meta)

    # ---- сохранение
    def spec(self):
        """JSON-описание (без массивов таблицы; для table — ссылка на CSV)."""
        if self.kind == "table":
            fn = self.meta.get("file", "profile.csv")
            return {"format": FORMAT, "kind": "table", "units": {"s": "m", "f": "1"},
                    "data": {"file": fn, "columns": ["s_m", "f"]},
                    **{k: v for k, v in self.meta.items() if k not in ("format",) and k != "file"}}
        out = {"format": FORMAT, "kind": self.kind}
        out.update({k: v for k, v in self.meta.items() if k != "format"})
        return out

    def to_json(self, path):
        """Сохранить профиль: JSON; для table рядом пишется CSV (то же имя .csv) и ссылка в data.file."""
        p = os.fspath(path)
        os.makedirs(os.path.dirname(os.path.abspath(p)), exist_ok=True)
        if self.kind == "table":
            cpath = os.path.splitext(p)[0] + ".csv"
            with open(cpath, "w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh, delimiter=";")
                w.writerow(["s_m", "f"])
                for sv, fv in zip(self.s, self.f):
                    w.writerow([repr(float(sv)), repr(float(fv))])
            d = self.spec()
            d["data"] = {"file": os.path.basename(cpath), "columns": ["s_m", "f"]}
            d.pop("file", None)
            with open(p, "w", encoding="utf-8") as fh:
                json.dump(d, fh, ensure_ascii=False, indent=1)
            self.meta["file"] = os.path.basename(cpath)
            self.meta["json"] = os.path.abspath(p)
        else:
            with open(p, "w", encoding="utf-8") as fh:
                json.dump(self.spec(), fh, ensure_ascii=False, indent=1)
        return p

    save = to_json

    # ---- чтение/идентификация
    @classmethod
    def coerce(cls, obj):
        """None / FieldProfile / dict / путь .json / .csv / строка-вид ('sine', 'hard_edge')."""
        if obj is None or isinstance(obj, cls):
            return obj
        if isinstance(obj, dict):
            kind = str(obj.get("kind", "hard_edge")).strip().lower()
            if kind == "table":
                s, f = obj.get("s"), obj.get("f")
                if s is None or f is None:
                    raise ValueError("FieldProfile: dict table должен нести s и f (или путь в from_json)")
                return cls("table", s, f, meta=obj)
            return cls(kind, meta=obj)
        p = os.fspath(obj) if isinstance(obj, (str, os.PathLike)) else None
        if p is not None:
            low = p.lower()
            if p in KINDS:
                return cls(p)
            if low.endswith(".json"):
                return cls.from_json(p)
            if low.endswith(".csv"):
                return cls.from_csv(p)
            raise ValueError(f"FieldProfile: не понимаю {obj!r} (нужен вид, .json, .csv или FieldProfile)")
        raise TypeError(f"FieldProfile: нужен {cls.__name__}, dict, путь .json/.csv или вид, а не {type(obj).__name__}")

    def key(self):
        """Стабильный отпечаток содержимого (кэш/паспорт): вид и (для table) массивы формы поля.
        Метаданные (ссылки, происхождение) в отпечаток не входят — они не меняют физику формы."""
        h = hashlib.sha256()
        h.update(self.kind.encode())
        if self.kind == "table":
            h.update(np.ascontiguousarray(self.s).tobytes())
            h.update(np.ascontiguousarray(self.f).tobytes())
        return h.hexdigest()[:16]

    def __repr__(self):
        if self.kind == "table":
            return f"FieldProfile(table, {len(self.s)} точек, s {self.s[0]:.4g}…{self.s[-1]:.4g} м, key {self.key()})"
        return f"FieldProfile({self.kind})"

    # ---- использование в излучении
    def module_profiles(self, mods, lam_u, center=None, axis=None):
        """Профили для chain_trace (по одному на модуль-полюс): список dict(x, f, cum, half, integral).

        hard_edge → None (chain_trace с fringe=False); sine → косинус-лепесток λ_u/2 на каждый полюс; table →
        из таблицы берётся форма вокруг центра каждого полюса (s_j — центр полюса вдоль оси устройства)."""
        if self.kind == "hard_edge":
            return None
        half = 0.25 * float(lam_u)

        def _mk(x, f):
            cum = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(x))])
            return dict(x=x, f=f, cum=cum, half=float(half), integral=float(cum[-1]), path=self.kind)

        if self.kind == "sine":
            x = np.linspace(-half, half, 81)
            return [_mk(x, np.cos(np.pi * x / (2.0 * half))) for _ in mods]
        # table: s — от центра устройства; mods — список модулей с C, L
        if center is None or axis is None:
            raise ValueError("FieldProfile table: нужны center и axis устройства (для привязки s таблицы)")
        center = np.asarray(center, float)
        axis = np.asarray(axis, float)
        x = np.linspace(-half, half, 81)
        out = []
        for m in mods:
            sj = float(np.dot(np.asarray(m["C"], float) - center, axis))
            f = np.interp(sj + x, self.s, self.f, left=0.0, right=0.0)
            out.append(_mk(x, f))
        return out
