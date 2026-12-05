# -*- coding: utf-8 -*-
"""Вариант машины как дельта (docs/LIBRARY_ARCHITECTURE.md, §3.3): ошибки установки одной случайной машины — не
копия таблиц во временной папке (`errors.perturbed_workspace` + пересборка кольца), а разреженная дельта на элемент:
сдвиг и поворот в НОМИНАЛЬНОЙ рамке элемента и относительная ошибка поля. На кольцо она ложится живыми командами
ядра — базовыми возмущениями (переживают `apply_perturb`, как настоящие ошибки машины):

    from synchrotronsim.variant import MachineVariant
    v = MachineVariant.sample(26, seed=7, girders=errors.girders_by_gap(26), bodies=errors.magnet_bodies(26))
    v.apply(ring)                     # поза — DX…DROLL; поле — FSE у секторных изгибов, DK/DKV/DK2/DK3 у мультиполей
    r7 = v.on(base_ring)              # копия кольца с этой машиной (ансамбль — параллельно на копиях)
    v.save("seed7.json"); MachineVariant.load("seed7.json")

Розыгрыш — тот же `errors.perturbed_rows` (опоры, многомодульные тела, порядок RNG), поэтому seed даёт ту же машину,
что и рабочая папка; дельта позы восстанавливается из строк с ошибками (опора + собственная ошибка магнита).
Поза ≡ пересобранному кольцу до округления (тест). Ошибка поля секторного изгиба — FSE (поле ×(1+δ) при неподвижной
геометрии, как CSBEND у elegant); рабочая папка вместо этого масштабирует mat_B и пересобирает опорную дугу — отличие
второго порядка (оценка в тесте и мануале). У прямых мультиполей ΔK = δ·K — как пересборка.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from typing import List, Optional, Sequence

import numpy as np

POSE = ("dx", "dy", "dz", "dyaw", "dpitch", "droll")
POSE_CMD = ("DX", "DY", "DZ", "DYAW", "DPITCH", "DROLL")


def _pose_delta(row0, row1, ci):
    """Сдвиг и поворот строки row1 относительно row0 в номинальной рамке row0: (dx, dy, dz, ψ, θ, φ) — рыскание
    вокруг v, тангаж вокруг u, крен вокруг оси (порядок команд ядра DX…DROLL и errors.py)."""
    import matrix_tracker as mt
    import errors
    f = lambda r, c: float(r[ci[c]] or 0)
    c0 = np.array([f(row0, a) for a in ("x", "y", "z")]); c1 = np.array([f(row1, a) for a in ("x", "y", "z")])
    a0, u0, v0 = (np.asarray(x, float) for x in mt.frame(f(row0, "yaw"), f(row0, "pitch"), f(row0, "roll")))
    a1, u1, v1 = (np.asarray(x, float) for x in mt.frame(f(row1, "yaw"), f(row1, "pitch"), f(row1, "roll")))
    d = c1 - c0
    B = np.vstack([a0, u0, v0])                            # координаты в номинальной тройке (ось, u, v)
    yaw, pitch, roll = errors._angles_from_frame(B @ a1, B @ u1)
    return np.array([d @ u0, d @ v0, d @ a0, yaw, pitch, roll], float)


@dataclass
class MachineVariant:
    """Ошибки одной машины: элементы (instance_id первой обмотки), поза (n, 6) и ошибка поля (n,).
    addresses — необязательные адреса тех же строк в решётке конструктора (SP05.QF1A; Lattice.instance_addresses) —
    для чтения человеком; их пишет розыгрыш установки (synchrotronsim.facility.Errors.realize).
    cavities — неточности резонаторов {cavity_id: [dx, dy, dz, dyaw, dpitch, droll, field]} в рамке резонатора (точка
    и нормаль rf_cavities; Errors.realize): в ядро идут dz, dyaw, dpitch, field (CppRing.set_cavity_error); dx, dy,
    droll хранятся, но у тонкого резонатора не действуют."""
    lattice_id: int
    seed: Optional[int]
    instance_ids: List[str]
    pose: np.ndarray
    field: np.ndarray
    note: str = ""
    meta: dict = field(default_factory=dict)
    addresses: Optional[List[str]] = None
    cavities: Optional[dict] = None

    # ---- розыгрыш ------------------------------------------------------------------------------------
    @classmethod
    def random(cls, machine, tolerances: dict, seed: int, cutoff: float = 2.5, note: str = "",
               girders=None) -> "MachineVariant":
        """Ошибки ЛЮБОЙ машины (конструктор, документ, БД) без таблиц допусков: tolerances — {селектор: {σ}}, σ —
        dx, dy, dz (м), dyaw, dpitch, droll (рад), field (отн.). Селектор: тип устройства (QF), шаблон (Q*), вид
        (quad, dipole, sext, …) или «*» (все, кроме датчиков и меток); у элемента берётся самый точный (тип →
        шаблон → вид → «*»). Гаусс, обрезанный на ±cutoff·σ (перерозыгрыш). Обмотки одного магнита — одна поза.
        Опоры: строка tolerances["girder"] = {"dx": σ, "dy": σ} — концы каждой опоры смещаются, элементы на ней —
        по прямой между концами с наклоном оси (ровно errors._apply_girders, тот же генератор [seed, 0x6172]);
        собственная ошибка ложится в сдвинутой рамке (как рабочая папка). girders — [[instance_id, …]]; None —
        опоры машины (element_groups вида girder)."""
        import fnmatch
        E = machine.elements
        rng = np.random.default_rng(int(seed))
        keys = ("dx", "dy", "dz", "dyaw", "dpitch", "droll", "field")
        for sel, sig in tolerances.items():
            bad = set(sig) - set(keys)
            if bad:
                raise ValueError(f"допуски {sel}: неизвестные {sorted(bad)}; есть {keys}")

        gsig = tolerances.get("girder")
        tolerances = {k: v for k, v in tolerances.items() if k != "girder"}
        gmove = {}
        if gsig:
            from .machines import girders_of
            gl = girders if girders is not None else girders_of(machine)
            gmove = cls._girder_moves(machine, gl, gsig, np.random.default_rng([int(seed), 0x6172]), cutoff)

        def spec(dev, kind):
            if dev in tolerances:
                return tolerances[dev]
            pats = [p for p in tolerances if any(ch in p for ch in "*?[") and p != "*" and fnmatch.fnmatchcase(dev, p)]
            if pats:
                return tolerances[sorted(pats, key=len)[-1]]
            if kind in tolerances:
                return tolerances[kind]
            if kind not in ("monitor", "marker") and "*" in tolerances:
                return tolerances["*"]
            return None

        def tg(sigma):
            if not sigma:
                return 0.0
            while True:
                x = rng.standard_normal()
                if abs(x) <= cutoff:
                    return float(x * sigma)

        ids, pose, fld = [], [], []
        for j in range(len(E)):
            sp = spec(str(E.device_type[j]), str(E.kind[j]))
            if not sp and j not in gmove:
                continue
            p = [tg(sp.get(k, 0.0)) for k in POSE] if sp else [0.0] * 6
            f = tg(sp.get("field", 0.0)) if sp else 0.0
            if j in gmove:                                  # опора + своя ошибка в сдвинутой рамке
                p = cls._compose(E, j, gmove[j], p)
            if not any(p) and not f:
                continue
            for iid in machine.instances.instance_id[E.members(j)]:
                ids.append(str(iid)); pose.append(p); fld.append(f)
        meta = {"tolerances": dict(tolerances, **({"girder": gsig} if gsig else {})), "cutoff": float(cutoff)}
        if gsig:
            meta["girders"] = len(girders) if girders is not None else "machine"
        return cls(int(machine.lattice_id), int(seed), ids, np.asarray(pose, float).reshape(-1, 6),
                   np.asarray(fld, float), note=note, meta=meta)

    @staticmethod
    def _girder_moves(machine, girders, sig, rng, cutoff):
        """{элемент j: (dx, dy, θx, θy)} — сдвиг центра в номинальной рамке и наклон оси опоры; розыгрыш концов
        ровно errors._apply_girders (центры по хорде вдоль опоры, L_опоры = s_последнего + L/2)."""
        import errors
        E = machine.elements
        j_of = {}
        for j in range(len(E)):
            for iid in machine.instances.instance_id[E.members(j)]:
                j_of[str(iid)] = j
        out = {}
        for members in girders:
            js = []
            for i in members:                               # строки опоры (обмотки — повтор центра, как у таблицы)
                j = j_of.get(str(i))
                if j is not None:
                    js.append(j)
            if not js:
                continue
            P = np.array([[float(E.x[j]), float(E.y[j]), float(E.z[j])] for j in js])
            L = np.array([float(E.eff_length[j]) for j in js])
            sc = 0.5 * L[0] + np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
            Lg = float(sc[-1] + 0.5 * L[-1])
            dxu, dyu, dxd, dyd = (errors._trunc_normal(rng, sig.get(c, 0), cutoff) for c in ("dx", "dy", "dx", "dy"))
            if Lg <= 0:
                continue
            thx, thy = (dxd - dxu) / Lg, (dyd - dyu) / Lg
            for j, s in zip(js, sc):
                t = s / Lg
                out[j] = (dxu + (dxd - dxu) * t, dyu + (dyd - dyu) * t, thx, thy)
        return out

    @staticmethod
    def _compose(E, j, g, own):
        """Поза элемента j (номинальная рамка): опора g = (dx, dy, θx, θy), затем своя ошибка own (dx, dy, dz, ψ, θ,
        φ) в сдвинутой рамке — та же арифметика, что errors._apply_girders + _perturb_rows + _pose_delta."""
        import errors
        import matrix_tracker as mt
        yaw, pitch, roll = float(E.yaw[j]), float(E.pitch[j]), float(E.roll[j])
        a0, u0, v0 = (np.asarray(x, float) for x in mt.frame(yaw, pitch, roll))
        c0 = np.array([float(E.x[j]), float(E.y[j]), float(E.z[j])])
        dx, dy, thx, thy = g
        c1 = c0 + dx * u0 + dy * v0
        a2 = a0 + thx * u0 + thy * v0; a2 /= np.linalg.norm(a2)
        u2 = u0 - float(np.dot(u0, a2)) * a2; u2 /= np.linalg.norm(u2)
        a1, u1, v1 = (np.asarray(x, float) for x in mt.frame(*errors._angles_from_frame(a2, u2)))
        ox, oy, oz, dyaw, dpitch, droll = own
        c2 = c1 + ox * u1 + oy * v1 + oz * a1
        ax, uu, vv = a1, u1, v1
        if dyaw or dpitch or droll:
            if dyaw:
                ax, uu = errors._rotate(ax, vv, dyaw), errors._rotate(uu, vv, dyaw)
            if dpitch:
                ax, vv = errors._rotate(ax, uu, dpitch), errors._rotate(vv, uu, dpitch)
            if droll:
                uu, vv = errors._rotate(uu, ax, droll), errors._rotate(vv, ax, droll)
            ax, uu, vv = (np.asarray(x, float) for x in mt.frame(*errors._angles_from_frame(ax, uu)))
        d = c2 - c0
        B = np.vstack([a0, u0, v0])
        ry, rp, rr = errors._angles_from_frame(B @ ax, B @ uu)
        return [float(d @ u0), float(d @ v0), float(d @ a0), float(ry), float(rp), float(rr)]

    @classmethod
    def sample(cls, lattice: int, seed: int, tol=None, cutoff: float = 2.5, girders=None, bodies=None,
               skip: Sequence[str] = (), rows=None, note: str = "") -> "MachineVariant":
        """Машина seed тем же розыгрышем, что errors.perturbed_workspace (tol — errors.load_tolerances)."""
        import errors
        tol = tol if tol is not None else errors.load_tolerances()
        rows0 = rows if rows is not None else errors._read_rows()
        rows1, truth, gtruth = errors.perturbed_rows(lattice, seed, tol, cutoff, girders, bodies, skip, rows=rows0)
        ci = {c: i for i, c in enumerate(rows0[0])}
        idx = errors._ring_rows(rows0, ci, lattice)
        if len(idx) != len(truth):
            raise RuntimeError("розыгрыш: строк решётки и истины по магнитам — разное число")
        ids, pose, fld = [], [], []
        for n, k in enumerate(idx):
            p = _pose_delta(rows0[k], rows1[k], ci)
            fd = float(truth[n]["field"])
            if np.any(p != 0.0) or fd != 0.0:
                ids.append(str(rows0[k][ci["instance_id"]])); pose.append(p); fld.append(fd)
        return cls(int(lattice), int(seed), ids, np.array(pose, float).reshape(-1, 6), np.array(fld, float),
                   note=note, meta={"cutoff": cutoff, "girders": len(girders or ()), "bodies": len(bodies or ()),
                                    "n_girders_truth": len(gtruth or ())})

    # ---- наложение на кольцо -------------------------------------------------------------------------
    def commands(self, ring) -> list:
        """Команды ядра [(cmd, j, v)]: поза — DX…DROLL (значение); поле — FSE δ у секторного изгиба, у прочих —
        DK δ·k1, DKV δ·(k1v − k1), DK2 δ·k2, DK3 δ·k3 от проектных сил машины (k = QP·поле, как сборка ядра),
        DMN<n>/DMS<n> δ·Kₙ/δ·Jₙ мультиполей сверх mat_* (тонкие элементы, скью, высшие порядки) и DMN0 −δ·θ0/L —
        статический кик прямого элемента."""
        from synchrotronsim.edits import strengths
        m = ring.machine
        if int(m.lattice_id) != self.lattice_id:
            raise ValueError(f"вариант решётки {self.lattice_id}, а кольцо — {m.lattice_id}")
        E = m.elements
        j_of = {}
        for j in range(len(E)):
            for iid in m.instances.instance_id[E.members(j)]:
                j_of[str(iid)] = j
        D = ring.describe()
        import matrix_tracker as mt
        qp = float(mt.QP)
        ptr, mpn, mps = m.element_multipoles()
        sector = np.asarray(D["sector"], float) != 0.0
        theta0 = np.asarray(D["theta0_0"], float)
        out = []
        seen = {}
        for iid, p, fd in zip(self.instance_ids, self.pose, self.field):
            j = j_of.get(str(iid))
            if j is None:
                raise ValueError(f"вариант: нет элемента с instance_id={iid} в машине {m.lattice_id}")
            if j in seen:                                    # обмотки одного магнита — одна поза
                if not np.allclose(seen[j], np.r_[p, fd], rtol=0, atol=1e-15):
                    raise ValueError(f"вариант: у обмоток элемента #{j} разные ошибки")
                continue
            seen[j] = np.r_[p, fd]
            out += [(c, j, float(v)) for c, v in zip(POSE_CMD, p) if v != 0.0]
            if fd:
                if sector[j]:
                    out.append(("FSE", j, float(fd)))
                else:
                    th = float(theta0[j])
                    if th != 0.0 and str(E.kind[j]) in ("dipole", "dq"):
                        raise ValueError(f"вариант: ошибка поля у несекторного изгиба #{j} не поддержана")
                    k1, k1v, k2, k3 = strengths(m, j)
                    for cmd, k in (("DK", k1), ("DKV", k1v - k1), ("DK2", k2), ("DK3", k3)):
                        if k:
                            out.append((cmd, j, float(fd) * float(k)))
                    if th != 0.0:                            # статический кик прямого элемента (Kicker, HKICK
                        out.append(("DMN0", j, -float(fd) * th / float(D["Leff"][j])))   # квадруполя): K₀ = −θ0/L
                    if ptr is not None:                      # мультиполи сверх mat_* (тонкие, скью, высшие
                        for n in range(int(ptr[j + 1] - ptr[j])):   # порядки): δ·Kₙ, δ·Jₙ — как сборка ядра
                            a, b = float(mpn[ptr[j] + n]), float(mps[ptr[j] + n])
                            if a:
                                out.append((f"DMN{n}", j, float(fd) * (-qp * a if n == 0 else qp * a)))
                            if b:
                                out.append((f"DMS{n}", j, float(fd) * qp * b))
        return out

    def apply(self, ring) -> "MachineVariant":
        """Наложить на кольцо базовыми возмущениями (к уже имеющимся; переживают apply_perturb и RESET). Неточности
        резонаторов — CppRing.set_cavity_error («задать»: dz, dyaw, dpitch, field; переживают RESET и копии)."""
        for cmd, j, v in self.commands(ring):
            ring.add_base(cmd, j, v)
        for cid, v in (self.cavities or {}).items():
            ring.set_cavity_error(cid, dz=float(v[2]), dyaw=float(v[3]), dpitch=float(v[4]), field=float(v[6]))
        return self

    def on(self, ring):
        """Копия кольца (CppRing.clone) с этой машиной — для ансамбля на копиях."""
        r = ring.clone()
        self.apply(r)
        return r

    # ---- сводка и файл ---------------------------------------------------------------------------------
    def summary(self) -> dict:
        """СКО позы (м, рад) и поля по элементам с ошибками."""
        rms = lambda a: float(np.sqrt(np.mean(np.square(a)))) if len(a) else 0.0
        return {"n": len(self.instance_ids), **{k: rms(self.pose[:, i]) for i, k in enumerate(POSE)},
                "field": rms(self.field)}

    def to_dict(self) -> dict:
        d = {"format": "synchrotronsim.variant/1", "lattice_id": self.lattice_id, "seed": self.seed,
             "instance_ids": list(self.instance_ids), "pose": self.pose.tolist(), "field": self.field.tolist(),
             "note": self.note, "meta": dict(self.meta)}
        if self.addresses is not None:                     # необязательный ключ: прежние файлы читаются как были
            d["addresses"] = list(self.addresses)
        if self.cavities:                                  # необязательный ключ: неточности резонаторов
            d["cavities"] = {str(k): [float(x) for x in v] for k, v in self.cavities.items()}
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "MachineVariant":
        if not str(d.get("format", "")).startswith("synchrotronsim.variant/"):
            raise ValueError("не вариант машины SynchrotronSim")
        a = d.get("addresses")
        if a is not None and len(a) != len(d["instance_ids"]):
            raise ValueError("вариант: адресов и instance_id — разное число")
        cav = d.get("cavities")
        if cav is not None and any(len(v) != 7 for v in cav.values()):
            raise ValueError("вариант: неточности резонатора — 7 чисел (dx, dy, dz, dyaw, dpitch, droll, field)")
        return cls(int(d["lattice_id"]), d.get("seed"), list(d["instance_ids"]),
                   np.asarray(d["pose"], float).reshape(-1, 6), np.asarray(d["field"], float),
                   d.get("note", ""), dict(d.get("meta") or {}), None if a is None else [str(x) for x in a],
                   None if not cav else {str(k): [float(x) for x in v] for k, v in cav.items()})

    def save(self, path: str) -> str:
        with open(path, "w", encoding="utf-8") as f:
            json.dump(self.to_dict(), f, ensure_ascii=False)
        return path

    @classmethod
    def load(cls, path: str) -> "MachineVariant":
        with open(path, encoding="utf-8") as f:
            return cls.from_dict(json.load(f))
