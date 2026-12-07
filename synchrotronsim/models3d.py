# -*- coding: utf-8 -*-
"""3D-модели элементов для визуализации: назначение руками (работа без БД) или из справочника устройств БД.

    from synchrotronsim import models3d as m3, viz
    ms = m3.ModelSet()
    quad = m3.Model3D(file="cad/quad.stl", length=0.30)          # модель из файла сетки: изображает квадруполь 0,30 м
    ms.assign("kind:quad", quad)                                 # всем квадруполям — у каждого растянется до своей L
    ms.assign("QF", m3.Model3D(file="cad/qf.obj", beam="+z", up="+y", units="m"))   # типу; оси: пучок по z, верх по y
    ms.assign("SP03.QF.2", m3.Model3D(file="cad/qf_special.stl"))   # одному элементу (имя как в адресах SP<nn>.<тип>)
    ms.assign("B*", m3.box(0.35, 0.25), color="#cc3333")         # шаблон по типу; примитив вместо файла
    ms.assign("kind:monitor", None)                              # не рисовать
    print(ms.table(ring))                                        # кто какую модель получил
    ms.save("models.toml")                                       # пути к файлам — относительно models.toml
    viz.Scene(ring, models=ms).show()                            # набор из файла — m3.ModelSet.load("models.toml")

Селекторы — как у ручек и наблюдаемых (`synchrotronsim.response`): `#12`, имя `SP01.QF`, `inst:<id>`, тип устройства
`QF`, `fam:`, шаблон `Q*`, `group:<id>`, `kind:quad` (вид можно и без `kind:`, если такого типа устройства нет),
`*`/`all`, список через запятую. Элемент получает модель САМОГО ТОЧНОГО селектора: элемент (#, имя, inst:) → тип →
группа/семейство/шаблон → вид → все; при равной точности — назначенная позже. Селектор без элементов в этой машине
не ошибка (набор моделей переносим между машинами) — он попадёт в `unmatched`.

Рамка модели → рамка элемента. Рамка элемента (как у ядра и у справочника БД): X — вдоль пучка, Y — поперёк
(горизонталь), Z — вверх; начало — центр ящика элемента (`describe()["center"]`, у изгиба — середина хорды).
Преобразование точки модели p (по порядку):
  1) ×units — единицы файла в метры ("mm" по умолчанию, как CAD и STL справочника; "cm", "m" или число);
  2) оси: `beam` — какая ось модели идёт вдоль пучка, `up` — какая вверх ("+x", "-z", …); поперечная = up × beam;
  3) rot_deg = (rx, ry, rz) — доворот R = Rz·Ry·Rx в рамке элемента (тот же порядок, что поворот карт поля
     rot_*_deg справочника);
  4) origin: "model" — начало модели в центре элемента (CAD справочника), "center" — центр габаритного ящика
     модели в центре элемента, "entry" — передняя (по пучку) грань ящика на входе элемента;
  5) length — длина элемента, которую ИЗОБРАЖАЕТ модель (м): модель растягивается вдоль пучка в L/length раз
     (L — длина элемента в ядре, Leff), поперёк не меняется; "bbox" — длина габарита модели; не задана — без
     растяжения (модель как есть);
  6) offset = (вдоль, поперёк, вверх) — сдвиг, м.
Справочник БД (`from_machine`): `hardware_library.stl_path` (папка workspace/geometry), мм, rot_*_deg, origin
"model", без растяжения — ровно как кокпит. Свои модели поверх: `ModelSet.from_machine(m).assign(...)`.

Форматы файлов: всё, что читает pyvista (STL, OBJ, PLY, VTK/VTP, glTF/GLB, …); без pyvista — STL и OBJ встроенным
чтением.
"""
from __future__ import annotations

import fnmatch
import json
import os
import shutil
from dataclasses import asdict, dataclass, fields, replace
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

UNITS = {"mm": 1e-3, "cm": 1e-2, "m": 1.0, "um": 1e-6, "in": 0.0254}
ORIGINS = ("model", "center", "entry")
SHAPES = ("box", "cylinder")
_AX = {"x": 0, "y": 1, "z": 2}


def _axis_vec(spec: str) -> np.ndarray:
    s = str(spec).strip().lower()
    sign = -1.0 if s.startswith("-") else 1.0
    a = s.lstrip("+-")
    if a not in _AX:
        raise ValueError(f"ось модели {spec!r}: +x, -x, +y, -y, +z, -z")
    v = np.zeros(3)
    v[_AX[a]] = sign
    return v


def _rot_zyx(rx, ry, rz) -> np.ndarray:
    """R = Rz·Ry·Rx (радианы) — как visualize.rotation_matrix_zyx и поворот карт поля C++ FieldMap."""
    cx, sx, cy, sy, cz, sz = np.cos(rx), np.sin(rx), np.cos(ry), np.sin(ry), np.cos(rz), np.sin(rz)
    Rx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    Ry = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    Rz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    return Rz @ Ry @ Rx


# ---------------------------------------------------------------------------------------------------- модель
@dataclass(frozen=True)
class Model3D:
    """Модель одного элемента: файл сетки или примитив + как её положить в рамку элемента (см. шапку модуля)."""
    file: str = ""                                   # путь к сетке (абсолютный в памяти; в файле набора — относительный)
    shape: str = ""                                  # box | cylinder — примитив вдоль элемента
    size: Tuple[float, ...] = ()                     # box: (ширина, высота) м; cylinder: (радиус,) м
    units: Union[str, float] = "mm"
    beam: str = "+x"                                 # ось модели вдоль пучка
    up: str = "+z"                                   # ось модели вверх
    rot_deg: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    origin: str = "model"
    length: Union[None, float, str] = None           # длина, которую изображает модель (м) | "bbox" | None
    offset: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    color: str = ""                                  # "" — цвет вида
    opacity: Optional[float] = None                  # None — как у сцены
    hidden: bool = False                             # не рисовать (assign(сел, None))

    def __post_init__(self):
        object.__setattr__(self, "size", tuple(float(x) for x in self.size))
        object.__setattr__(self, "rot_deg", tuple(float(x) for x in self.rot_deg))
        object.__setattr__(self, "offset", tuple(float(x) for x in self.offset))
        if len(self.rot_deg) != 3 or len(self.offset) != 3:
            raise ValueError("rot_deg и offset — по три числа")
        if self.hidden:
            return
        if bool(self.file) == bool(self.shape):
            raise ValueError("модель: либо file (сетка), либо shape (box | cylinder)")
        if self.shape and self.shape not in SHAPES:
            raise ValueError(f"shape {self.shape!r}: {', '.join(SHAPES)}")
        if self.shape == "box" and len(self.size) not in (0, 2):
            raise ValueError("box: size = (ширина, высота), м")
        if self.shape == "cylinder" and len(self.size) not in (0, 1):
            raise ValueError("cylinder: size = (радиус,), м")
        if self.origin not in ORIGINS:
            raise ValueError(f"origin {self.origin!r}: {', '.join(ORIGINS)}")
        if self.units not in UNITS and not isinstance(self.units, (int, float)):
            raise ValueError(f"units {self.units!r}: {', '.join(UNITS)} или число (метров в единице файла)")
        b, u = _axis_vec(self.beam), _axis_vec(self.up)
        if abs(float(b @ u)) > 0.5:
            raise ValueError(f"оси модели: beam={self.beam} и up={self.up} должны быть разными осями")
        if self.length is not None and self.length != "bbox":
            L = float(self.length)
            if not L > 0:
                raise ValueError("length — длина элемента, которую изображает модель, м (> 0), или 'bbox'")
            object.__setattr__(self, "length", L)
        if self.opacity is not None and not 0.0 <= float(self.opacity) <= 1.0:
            raise ValueError("opacity — от 0 до 1")

    @property
    def scale(self) -> float:
        return UNITS[self.units] if isinstance(self.units, str) else float(self.units)

    def key(self) -> tuple:
        """Модели с одним ключом рисуются одним мешем (инстансинг)."""
        return tuple(sorted(asdict(self).items()))

    def to_dict(self, base: str = "") -> Dict[str, Any]:
        """Только отличия от умолчаний; file — относительно base (папки файла набора)."""
        d = {}
        for k, v in asdict(self).items():
            if v != _DEFAULTS[k]:
                d[k] = list(v) if isinstance(v, tuple) else v
        if self.file and base:
            try:
                d["file"] = os.path.relpath(self.file, base).replace(os.sep, "/")
            except ValueError:                                   # другой диск — абсолютный
                d["file"] = self.file
        return d

    @classmethod
    def from_dict(cls, d: Dict[str, Any], base: str = "") -> "Model3D":
        d = dict(d)
        bad = set(d) - set(_DEFAULTS)
        if bad:
            raise ValueError(f"модель: неизвестные поля {sorted(bad)}")
        if d.get("file") and base and not os.path.isabs(d["file"]):
            d["file"] = os.path.normpath(os.path.join(base, d["file"]))
        for k in ("size", "rot_deg", "offset"):
            if k in d:
                d[k] = tuple(d[k])
        return cls(**d)

    # ---- сетка в рамке элемента ----
    def local(self, L: float, min_len: float = 0.02, kind_size: float = 0.18,
              mesh: Optional[Tuple[np.ndarray, np.ndarray]] = None) -> Tuple[np.ndarray, np.ndarray]:
        """Сетка в рамке элемента длиной L (м): (вершины (n, 3) — вдоль пучка, поперёк, вверх; треугольники (m, 3)).
        mesh — готовая сетка файла (например, прореженная) вместо чтения file."""
        if self.hidden:
            return np.zeros((0, 3)), np.zeros((0, 3), int)
        if self.shape:
            V, F = _primitive(self.shape, self.size, max(float(L), min_len), kind_size)
            return V + np.asarray(self.offset), F
        V, F = mesh if mesh is not None else read_mesh(self.file)
        V = np.asarray(V, float) * self.scale
        b, u = _axis_vec(self.beam), _axis_vec(self.up)
        A = np.vstack([b, np.cross(u, b), u])                    # строки: оси модели → (вдоль, поперёк, вверх)
        V = V @ A.T
        if any(self.rot_deg):
            V = V @ _rot_zyx(*np.radians(self.rot_deg)).T
        lo, hi = V.min(0), V.max(0)
        c = 0.5 * (lo + hi)
        if self.origin == "center":
            V = V - c
        elif self.origin == "entry":
            V = V - np.array([lo[0], c[1], c[2]])
        if self.length is not None:                               # растяжение от опорной точки origin
            Lm = float(hi[0] - lo[0]) if self.length == "bbox" else float(self.length)
            if Lm > 0 and L > 0:
                V = V * np.array([float(L) / Lm, 1.0, 1.0])
        if self.origin == "entry":
            V = V - np.array([0.5 * float(L), 0.0, 0.0])          # передняя грань — на входе элемента
        return V + np.asarray(self.offset), F


_DEFAULTS = {f.name: f.default for f in fields(Model3D)}


def box(width: float = 0.0, height: float = 0.0, **kw) -> Model3D:
    """Брусок вдоль элемента сечением ширина × высота (м); 0 — размер вида по умолчанию."""
    return Model3D(shape="box", size=(width, height) if width and height else (), **kw)


def cylinder(radius: float = 0.0, **kw) -> Model3D:
    """Цилиндр вдоль элемента радиусом radius (м); 0 — размер вида по умолчанию."""
    return Model3D(shape="cylinder", size=(radius,) if radius else (), **kw)


def _primitive(shape, size, L, kind_size, n_seg: int = 16):
    if shape == "box":
        w, h = size if size else (kind_size, kind_size)
        x, y, z = 0.5 * L, 0.5 * w, 0.5 * h
        V = np.array([[-x, -y, -z], [-x, y, -z], [-x, y, z], [-x, -y, z],
                      [x, -y, -z], [x, y, -z], [x, y, z], [x, -y, z]], float)
        Q = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))
        F = np.array([t for a, b, c, d in Q for t in ((a, b, c), (a, c, d))], int)
        return V, F
    r = size[0] if size else 0.5 * kind_size
    ph = np.linspace(0, 2 * np.pi, n_seg, endpoint=False)
    ring_ = np.stack([np.cos(ph) * r, np.sin(ph) * r], 1)
    V = np.vstack([np.column_stack([np.full(n_seg, -0.5 * L), ring_]), np.column_stack([np.full(n_seg, 0.5 * L), ring_]),
                   [[-0.5 * L, 0, 0], [0.5 * L, 0, 0]]])
    F = []
    for i in range(n_seg):
        j = (i + 1) % n_seg
        F += [(i, j, n_seg + j), (i, n_seg + j, n_seg + i), (2 * n_seg, j, i), (2 * n_seg + 1, n_seg + i, n_seg + j)]
    return V, np.asarray(F, int)


# ---------------------------------------------------------------------------------------------- чтение сеток
_MESH_CACHE: Dict[tuple, Tuple[np.ndarray, np.ndarray]] = {}


def read_mesh(path: str) -> Tuple[np.ndarray, np.ndarray]:
    """Сетка файла → (вершины (n, 3) в единицах файла, треугольники (m, 3)). Кэш по пути и времени изменения."""
    p = os.path.abspath(path)
    if not os.path.exists(p):
        raise FileNotFoundError(f"3D-модель: нет файла {p}")
    key = (p, os.path.getmtime(p), os.path.getsize(p))
    if key in _MESH_CACHE:
        return _MESH_CACHE[key]
    try:
        import pyvista as pv
        m = pv.read(p)
        if not isinstance(m, pv.PolyData):
            m = m.combine().extract_surface() if hasattr(m, "combine") else m.extract_surface()
        m = m.triangulate()
        V = np.asarray(m.points, float)
        F = np.asarray(m.faces).reshape(-1, 4)[:, 1:].astype(int) if m.n_cells else np.zeros((0, 3), int)
    except ImportError:
        V, F = _read_builtin(p)
    _MESH_CACHE[key] = (V, F)
    return V, F


def _read_builtin(p):
    low = p.lower()
    if low.endswith(".obj"):
        V, F = [], []
        with open(p, encoding="utf-8", errors="replace") as f:
            for line in f:
                t = line.split()
                if not t:
                    continue
                if t[0] == "v":
                    V.append([float(x) for x in t[1:4]])
                elif t[0] == "f":
                    ids = [int(x.split("/")[0]) for x in t[1:]]
                    ids = [i - 1 if i > 0 else len(V) + i for i in ids]
                    F += [(ids[0], ids[k], ids[k + 1]) for k in range(1, len(ids) - 1)]
        return np.asarray(V, float), np.asarray(F, int)
    if low.endswith(".stl"):
        with open(p, "rb") as f:
            data = f.read()
        n = int.from_bytes(data[80:84], "little") if len(data) >= 84 else -1
        if len(data) == 84 + 50 * n:                              # двоичный STL
            rec = np.frombuffer(data[84:], dtype=np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
            V = rec["v"].reshape(-1, 3).astype(float)
        else:                                                    # текстовый STL
            V = np.array([[float(x) for x in l.split()[1:4]] for l in data.decode("ascii", "replace").splitlines()
                          if l.strip().startswith("vertex")], float)
        return V, np.arange(len(V)).reshape(-1, 3)
    raise ImportError(f"{p}: без pyvista читаются только STL и OBJ")


# ------------------------------------------------------------------------------------------------ набор
def _specificity(sel: str, ix) -> int:
    """Точность селектора: элемент 4 > тип 3 > группа/семейство/шаблон 2 > вид 1 > все 0."""
    s = sel.strip()
    if s.startswith(("#", "inst:")) or s in ix._name_map():
        return 4
    if s.startswith("kind:"):
        return 1
    if s in ("*", "all"):
        return 0
    if s.startswith(("group:", "fam:")) or any(ch in s for ch in "*?["):
        return 2
    return 3 if s in set(ix.devs) else 1                          # голый вид (нет такого типа) — как kind:


class ModelSet:
    """Назначения моделей: [(селектор, Model3D)] по порядку. Переносим между машинами; см. шапку модуля."""

    def __init__(self, rules: Optional[Sequence[Tuple[str, Model3D]]] = None, source: str = ""):
        self.rules: List[Tuple[str, Model3D]] = list(rules or [])
        self.source = source                                     # откуда прочитан (файл), для сообщений
        self.missing: List[str] = []                             # from_machine: файлы справочника, которых нет

    def __len__(self):
        return len(self.rules)

    def __repr__(self):
        return f"ModelSet({len(self.rules)} назначений{', ' + self.source if self.source else ''})"

    def assign(self, selector: str, model: Optional[Model3D] = "", **kw) -> "ModelSet":
        """Назначить модель элементам селектора (см. шапку): готовую Model3D (из файла сетки — Model3D(file=путь, …),
        примитив — box/cylinder…; параметры kw — поверх: units, beam, up, rot_deg, origin, length, offset, color,
        opacity) или None — не рисовать. Список через запятую — каждому селектору отдельно. Возврат self (цепочкой)."""
        if model is None:
            m = Model3D(hidden=True)
        elif isinstance(model, Model3D):
            m = replace(model, **kw) if kw else model
        elif isinstance(model, (str, os.PathLike)) and str(model):
            raise TypeError(f"assign: модель — объект Model3D, а не путь (файл сетки: Model3D(file={str(model)!r}, …))")
        elif kw.get("shape"):
            m = Model3D(**kw)
        else:
            raise ValueError("assign(селектор, Model3D | None, ...)")
        for part in str(selector).split(","):
            if part.strip():
                self.rules.append((part.strip(), m))
        return self

    def remove(self, selector: str) -> "ModelSet":
        """Снять все назначения этого селектора (в точности той же строкой)."""
        self.rules = [(s, m) for s, m in self.rules if s != selector.strip()]
        return self

    def extend(self, other: "ModelSet") -> "ModelSet":
        """Добавить назначения другого набора (после своих — при равной точности его побеждают)."""
        self.rules.extend(other.rules)
        return self

    # ---- разрешение по машине ----
    def resolve(self, ring) -> Tuple[List[Optional[Model3D]], List[Optional[str]], List[str]]:
        """По элементам кольца: (модель | None — своей нет, селектор-победитель | None, селекторы без элементов)."""
        from .response import Index
        ix = ring if hasattr(ring, "select") else Index(ring)
        n = ix.n
        best: List[Optional[Tuple[int, int]]] = [None] * n
        unmatched = []
        kinds = set(ix.kinds)
        for r, (sel, _) in enumerate(self.rules):
            s = sel.strip()
            try:
                if s in ("*", "all"):
                    idx = list(range(n))
                else:
                    idx = ix.select(s)[0]
            except ValueError:
                idx = [j for j, k in enumerate(ix.kinds) if k == s] if s in kinds else []
            if not idx:
                unmatched.append(sel)
                continue
            sp = _specificity(s, ix)
            for j in idx:
                if 0 <= j < n and (best[j] is None or sp >= best[j][0]):
                    best[j] = (sp, r)
        models = [None if b is None else self.rules[b[1]][1] for b in best]
        sels = [None if b is None else self.rules[b[1]][0] for b in best]
        return models, sels, unmatched

    def table(self, ring) -> List[Dict[str, Any]]:
        """Кто что получил: [{index, name, device, kind, selector, model}] по элементам (для проверки назначений)."""
        from .response import Index
        ix = Index(ring)
        models, sels, _ = self.resolve(ix)
        out = []
        for j in range(ix.n):
            m = models[j]
            what = "—" if m is None else ("скрыт" if m.hidden else (os.path.basename(m.file) if m.file else m.shape))
            out.append(dict(index=j, name=ix.names[j], device=ix.devs[j], kind=ix.kinds[j], selector=sels[j] or "",
                            model=what))
        return out

    # ---- файлы ----
    def to_dict(self, base: str = "") -> Dict[str, Any]:
        return {"models": [dict(selector=s, **m.to_dict(base)) for s, m in self.rules]}

    @classmethod
    def from_dict(cls, d: Dict[str, Any], base: str = "", source: str = "") -> "ModelSet":
        rules = []
        for r in d.get("models") or []:
            r = dict(r)
            sel = r.pop("selector")
            rules.append((str(sel), Model3D.from_dict(r, base)))
        return cls(rules, source=source)

    def save(self, path: str) -> str:
        """Набор файлом: .toml (по умолчанию) или .json; пути сеток — относительно папки файла."""
        base = os.path.dirname(os.path.abspath(path))
        os.makedirs(base, exist_ok=True)
        d = self.to_dict(base)
        if path.lower().endswith(".json"):
            with open(path, "w", encoding="utf-8") as f:
                json.dump(d, f, ensure_ascii=False, indent=1)
        else:
            from .textform import dumps
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                f.write(dumps(d, header="3D-модели элементов SynchrotronSim (synchrotronsim.models3d.ModelSet): "
                                        "[[models]] — selector + файл/примитив и как положить в рамку элемента."))
        return path

    @classmethod
    def load(cls, path: str) -> "ModelSet":
        base = os.path.dirname(os.path.abspath(path))
        if path.lower().endswith(".json"):
            with open(path, encoding="utf-8") as f:
                d = json.load(f)
        else:
            from .textform import loads
            with open(path, encoding="utf-8") as f:
                d = loads(f.read())
        return cls.from_dict(d, base, source=path)

    def pack(self, folder: str, sub: str = "models") -> "ModelSet":
        """Копия набора с сетками, СКОПИРОВАННЫМИ в folder/sub (папка опыта самодостаточна): одинаковые имена
        файлов из разных мест получают суффикс. Возврат нового набора (пути — в folder/sub)."""
        dst = os.path.join(folder, sub)
        taken: Dict[str, str] = {}
        rules = []
        for s, m in self.rules:
            if m.file:
                src = os.path.abspath(m.file)
                if src not in taken:
                    os.makedirs(dst, exist_ok=True)
                    name, ext = os.path.splitext(os.path.basename(src))
                    cand, k = name + ext, 1
                    while cand.lower() in {os.path.basename(v).lower() for v in taken.values()}:
                        k += 1
                        cand = f"{name}_{k}{ext}"
                    taken[src] = os.path.join(dst, cand)
                    if os.path.abspath(taken[src]) != src:
                        shutil.copyfile(src, taken[src])
                m = replace(m, file=taken[src])
            rules.append((s, m))
        return ModelSet(rules, source=self.source)

    @property
    def files(self) -> List[str]:
        return sorted({m.file for _, m in self.rules if m.file})

    # ---- справочник БД ----
    @classmethod
    def from_machine(cls, machine, geometry_dir: Optional[str] = None) -> "ModelSet":
        """Модели из справочника устройств машины (`hardware_library.stl_path`, rot_*_deg): по типу устройства,
        мм, origin "model", без растяжения — как кокпит. Папка — geometry_dir | <папка таблиц>/../geometry |
        workspace/geometry проекта. Файлы, которых нет, — в `missing` (элемент нарисуется блоком)."""
        dirs = [geometry_dir] if geometry_dir else []
        src = str(getattr(machine, "source", "") or "")
        if src and os.path.isdir(src):
            dirs.append(os.path.join(os.path.dirname(os.path.abspath(src)), "geometry"))
        try:
            from .db import Repository
            dirs.append(os.path.join(Repository().workspace, "geometry"))
        except Exception:
            pass
        ms = cls(source=f"справочник машины {getattr(machine, 'lattice_id', '')}")
        for dev in sorted(getattr(machine, "devices", {}) or {}):
            d = machine.devices[dev]
            stl = str(getattr(d, "stl_path", "") or "").strip()
            if stl in ("", "-", "nan"):
                continue
            p = next((os.path.join(g, stl) for g in dirs if g and os.path.exists(os.path.join(g, stl))), None)
            if p is None:
                ms.missing.append(stl)
                continue
            rot = tuple(float(np.degrees(getattr(d, a, 0.0) or 0.0)) for a in ("rot_x", "rot_y", "rot_z"))
            ms.rules.append((dev, Model3D(file=os.path.abspath(p), units="mm", rot_deg=rot)))
        return ms


def as_model_set(models, ring=None, base: str = "") -> Optional[ModelSet]:
    """Набор из ModelSet | пути к файлу набора | dict | "auto" (справочник машины кольца) | None/False (нет)."""
    if models is None or models is False:
        return None
    if isinstance(models, ModelSet):
        return models
    if isinstance(models, dict):
        return ModelSet.from_dict(models, base)
    if isinstance(models, str) and models == "auto":
        m = getattr(ring, "machine", None) if ring is not None else None
        if m is None:
            return None
        ms = ModelSet.from_machine(m)
        return ms if len(ms) else None
    if isinstance(models, str):
        p = models if os.path.isabs(models) or not base else os.path.join(base, models)
        return ModelSet.load(p)
    raise TypeError(f"models: ModelSet, путь, dict, 'auto' или None — не {type(models).__name__}")
