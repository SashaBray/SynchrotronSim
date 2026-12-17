# -*- coding: utf-8 -*-
"""Визуализация установки (Facility) на PyVista — принципиальная схема для разработчика.

    from synchrotronsim import lattice as lt
    from synchrotronsim.facility_viz import FacilityScene

    facility = lt.Facility(lattice, undulators=undulators, cavities=cavities, devices=devices,
                           screens=screens, errors=errors, name="СИЛА-26")
    scene = FacilityScene(facility)
    scene.show()                              # интерактивное окно: наведение → параметры элемента
    scene.screenshot("facility.png")          # офф-скрин кадр
    scene.to_html("facility.html")            # веб-версия (plotly, hover вместо picking)
    scene.attach_errors()                     # показать неточности в свойствах элементов (не рисуются)

ЧТО РИСУЕТСЯ. Геометрия — из `Lattice.survey()` собранной решётки установки (Facility.build()): позы ВСЕХ
элементов, включая дрейфы и резонаторы. Устройства (ондуляторы, вставки) уже разложены в элементы решётки, поэтому
рисуются каждый полюс-диполь (дугой), линзы и дрейфы — как они и лежат вдоль пучка; дрейфы, рассечённые вставками,
видны как обрезанные куски по обе стороны устройства. Виды примитивов:
  — магнит (диполь, квадруполь, секступоль, …): брусок по сечению вида, изгиб — дугой;
  — датчик положения пучка (monitor): плоскость при нулевой длине, брусок — при ненулевой;
  — резонатор (cavity): так же (плоскость / брусок по длине);
  — фотонный экран (Screen): плоскость (поза из спеки экрана и поз survey — та же схема, что у Machine.screens);
  — опорная орбита: точная ломаная по входу/выходу элементов и дугам изгибов (в изгибе — не меньше
    `orbit_min_segments` сегментов, дальше пропорционально углу поворота; замкнута для кольца);
  — луч «элемент → экран»: отрезок от источника экрана до его центра.
Плоскости кромок диполей (e1/e2) — наклонённые плоскости на входе/выходе, на 10% крупнее диполя (иначе сливаются
с телом). Оформление сцены —
как у живой сцены клиента (`client/scene3d.py`): белый фон, FXAA, мягкий свет (lightkit), рёбра на телах
(show_edges — форма читается объёмно), сетка по границам (`show_bounds(grid="back")`) и оси (`add_axes`).

ИНТЕРАКТИВ (окно `show()`): **HOVER** — жёлтая wireframe-рамка элемента под курсором; **ЛКМ-клик по элементу** —
**наведение камеры** на него (направление и дистанция сохраняются) и его **ПОЛНАЯ подпись** над ним; справочных окон
нет — всё уходит в подпись. ЛКМ-перетаскивание — вращение (VTK), не клик. **Подписи имён висят над элементами
постоянно**: `labels=True | "magnets" | "non-drift" | "QF*" | callable` (`label_max` — предел числа, `label_attr=
"name"|"address"`, `label_full=True` — в подписи всё сведение). Неточности (Errors) — в тексте подписи после
`attach_errors()` (в сцене не рисуются).
"""
from __future__ import annotations

import math
from typing import TYPE_CHECKING, Dict, List, Optional, Tuple

import numpy as np

if TYPE_CHECKING:
    from .facility import Facility, Model

# -------------------------------------------------------------------------------------------------- цвета и размеры
KIND_COLORS = {
    "quad": "#4e79a7", "dipole": "#e15759", "dq": "#f28e2b", "sext": "#59a14f", "oct": "#b07aa1",
    "multipole": "#76b7b2", "kicker": "#9c755f", "corrector": "#9c755f", "monitor": "#1f9e89",
    "marker": "#d0d0d0", "solenoid": "#edc948", "cavity": "#ff9da7", "undulator": "#2ca02c",
    "device": "#8c564b", "screen": "#ffdd57", "drift": "#e8e8e8", "srot": "#8c8c8c",
}
# Поперечные размеры (ширина, высота) примитивов, м — утрированы, чтобы объём читался на масштабе кольца.
KIND_SIZES = {
    "quad": (0.30, 0.30), "dipole": (0.30, 0.30), "dq": (0.30, 0.30), "sext": (0.26, 0.26),
    "oct": (0.22, 0.22), "multipole": (0.22, 0.22), "kicker": (0.18, 0.18), "corrector": (0.18, 0.18),
    "monitor": (0.16, 0.16), "marker": (0.10, 0.10), "solenoid": (0.34, 0.34), "cavity": (0.34, 0.34),
    "undulator": (0.30, 0.10), "device": (0.28, 0.28), "screen": (0.60, 0.60), "drift": (0.12, 0.12),
    "srot": (0.80, 0.80),
}
EDGE_COLOR = "#3a3a3a"          # цвет рёбер (show_edges) — форма читается объёмно, а не «плоским пятном»
EDGE_PLANE_COLOR = "#cc4444"
EDGE_PLANE_OPACITY = 0.30
SCREEN_COLOR = "#17c3d6"
SCREEN_OPACITY = 0.55
SCREEN_MIN_SIZE = 0.60          # видимый размер экрана, м (реальный ~50 мм — увеличен для глаза, как в клиенте)
ORBIT_COLOR = "#1a5fb4"
BEAM_LINE_COLOR = "#ff8c00"
DEFAULT_OPACITY = 0.55
DRIFT_OPACITY = 0.35
ORBIT_MIN_SEGMENTS = 6          # минимум сегментов опорной орбиты на один изгиб (точек n+1)
ORBIT_STEP_DEG = 0.5            # шаг по углу поворота для орбиты: n ∝ |θ|, но не меньше ORBIT_MIN_SEGMENTS
PICK_PIXELS = 30                # наведение/клик: элемент берём, если его ЦЕНТР ближе курса, чем на столько пикселей
MIN_ELEMENT_LENGTH = 0.002      # короче — элемент плоский: рисуем ПЛОСКОСТЬЮ (экран/датчик/резонатор); иначе —
#                                 брусок В НАТУРАЛЬНУЮ длину (так виден состав LTE: полюса ондулятора и дрейфы между ними)


# -------------------------------------------------------------------------------------------------- геометрия
def _rotv(vec, axis, ang):
    """Поворот вектора вокруг оси на угол (Родриг)."""
    v, a = np.asarray(vec, float), np.asarray(axis, float)
    c, s = math.cos(ang), math.sin(ang)
    return v * c + np.cross(a, v) * s + a * float(np.dot(a, v)) * (1.0 - c)


def _unit(v):
    n = float(np.linalg.norm(v))
    return np.asarray(v, float) / n if n else np.asarray(v, float)


_QUADS = ((0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0))


def _box_vertices(p0, p1, u, v, w, h):
    """8 вершин бруска от p0 до p1 сечением w×h (u — ширина, v — высота)."""
    du, dv = 0.5 * w * np.asarray(u, float), 0.5 * h * np.asarray(v, float)
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    return np.array([p0 - du - dv, p0 + du - dv, p0 + du + dv, p0 - du + dv,
                     p1 - du - dv, p1 + du - dv, p1 + du + dv, p1 - du + dv])


def _quad_vertices(center, u, v, w, h):
    """4 вершины ПЛОСКОГО прямоугольника (нулевая толщина) с центром center, осями u/v (ширина w, высота h).
    Плоские сущности — экран, кромки диполя (e1/e2), датчик, резонатор — рисуются именно плоскостями."""
    du, dv = 0.5 * w * np.asarray(u, float), 0.5 * h * np.asarray(v, float)
    c = np.asarray(center, float)
    return np.array([c - du - dv, c + du - dv, c + du + dv, c - du + dv])


def _element_ends(pose):
    """(Pin, ae, ue, v) и (Pout, ao, uo, v) — точки и рамки входа/выхода элемента из его позы (survey).

    Для изгиба (angle ≠ 0) рамка входа повёрнута на +θ/2 вокруг v от средней, выход — на −θ/2; для прямого
    всё совпадает с средней рамкой. Рамки — в системе ящика (крен tilt учтён)."""
    C = np.asarray(pose.center, float)
    a = np.asarray(pose.axis, float)
    u = np.asarray(pose.uhat, float)
    v = np.asarray(pose.vhat, float)
    L, th = float(pose.element.L), float(pose.element.angle)
    if abs(th) < 1e-12 or L <= 0:
        Pin = C - 0.5 * L * a
        Pout = C + 0.5 * L * a
        return (Pin, a, u, v), (Pout, a, u, v)
    rho = L / th
    ae, ue = _rotv(a, v, 0.5 * th), _rotv(u, v, 0.5 * th)
    ao, uo = _rotv(a, v, -0.5 * th), _rotv(u, v, -0.5 * th)
    Pin = C - rho * (math.sin(0.5 * th) * ae - (1.0 - math.cos(0.5 * th)) * ue)
    Pout = Pin + rho * (math.sin(th) * ae - (1.0 - math.cos(th)) * ue)
    return (Pin, ae, ue, v), (Pout, ao, uo, v)


def _box_solid(p0, p1, u, v, w, h):
    """Брусок: (8 вершин, 6 четырёхугольников)."""
    return _box_vertices(p0, p1, u, v, w, h), np.array(_QUADS, int)


def _element_solid(pose, w, h, arc_segments=6, min_len=MIN_ELEMENT_LENGTH):
    """Одно ЦЕЛЬНОЕ тело элемента: (вершины (n,3), грани (m,4)). Прямой — брусок; изгиб — НЕПРЕРЫВНАЯ заметаемая
    призма вдоль дуги (внутренних стыков нет — секционные рёбра иначе видно как «срезы»). Элемент короче min_len —
    тонкая пластина по центру."""
    L, th = float(pose.element.L), float(pose.element.angle)
    C = np.asarray(pose.center, float)
    a = np.asarray(pose.axis, float)
    u = np.asarray(pose.uhat, float)
    v = np.asarray(pose.vhat, float)
    if L < min_len:                                          # короткий — пластина длиной min_len по центру
        return _box_solid(C - 0.5 * min_len * a, C + 0.5 * min_len * a, u, v, w, h)
    (Pin, ae, ue, v), (Pout, _, _, _) = _element_ends(pose)
    rho = None if (abs(th) < 1e-12 or L <= 0) else (L / th)
    if rho is None or abs(rho) * (1.0 - math.cos(0.5 * th)) < 1e-4:
        return _box_solid(Pin, Pout, ue, v, w, h)            # прямой (или прогиб невидим)
    n = max(1, int(arc_segments))
    rings = []
    for q in range(n + 1):
        t = th * q / n
        p = Pin + rho * (math.sin(t) * ae - (1.0 - math.cos(t)) * ue)
        uu = _rotv(ue, v, -t)
        du, dv = 0.5 * w * uu, 0.5 * h * v
        rings.append([p + du + dv, p - du + dv, p - du - dv, p + du - dv])
    verts = [pt for ring in rings for pt in ring]
    quads = []
    for q in range(n):                                       # боковые грани (порядок как у бруска)
        b0, b1 = 4 * q, 4 * (q + 1)
        for i in range(4):
            j = (i + 1) % 4
            quads.append([b0 + i, b1 + i, b1 + j, b0 + j])
    quads.append([0, 1, 2, 3])                               # вход (торец)
    b = 4 * n
    quads.append([b + 3, b + 2, b + 1, b + 0])               # выход (торец, обратный порядок)
    return np.array(verts, float), np.array(quads, int)


def _edge_plane_vertices(point, axis, u, v, edge_angle, w, h):
    """4 вершины ПЛОСКОСТИ кромки: нормаль повёрнута на edge_angle вокруг v от оси элемента."""
    c, s = math.cos(edge_angle), math.sin(edge_angle)
    normal = _unit(c * np.asarray(axis, float) + s * np.asarray(u, float))
    u_pl = _unit(np.cross(np.asarray(v, float), normal))
    return _quad_vertices(point, u_pl, v, w, h)


# -------------------------------------------------------------------------------------------------- данные элемента
class ElementInfo:
    """Информация об элементе для picking/подсказки."""
    __slots__ = ("index", "name", "address", "kind", "group", "device", "params", "center", "angles",
                 "s_in", "s_out", "L", "error")

    def __init__(self, index, name, address, kind, group, device, params, center, angles, s_in, s_out, L):
        self.index = index
        self.name = name
        self.address = address
        self.kind = kind
        self.group = group
        self.device = device
        self.params = params            # dict: имя параметра → значение
        self.center = center            # (3,) м
        self.angles = angles            # (yaw, pitch, roll) рад — соглашение ядра
        self.s_in = s_in
        self.s_out = s_out
        self.L = L
        self.error = None               # (dx, dy, dz, dyaw, dpitch, droll, field) или None (attach_errors)

    def kind_label(self) -> str:
        """Читаемое имя вида с уточнением (ондулятор/вставка/резонатор)."""
        if self.group:
            return f"{self.kind} (ондулятор {self.group})"
        if self.device:
            return f"{self.kind} (вставка {self.device})"
        if self.kind == "cavity":
            return "резонатор"
        if self.kind == "srot":
            return "поворот плоскости"
        return self.kind

    def text(self) -> str:
        """Текст подсказки."""
        lines = [
            f"{self.address}",
            f"имя: {self.name}    вид: {self.kind_label()}",
            f"s = {self.s_in:.4f} — {self.s_out:.4f} м   (L = {self.L:.4f} м)",
            f"центр: ({self.center[0]:.4f}, {self.center[1]:.4f}, {self.center[2]:.4f}) м",
            f"ориентация yaw/pitch/roll: {math.degrees(self.angles[0]):+.3f}°  "
            f"{math.degrees(self.angles[1]):+.3f}°  {math.degrees(self.angles[2]):+.3f}°",
        ]
        if self.params:
            lines.append("параметры:")
            for k, val in self.params.items():
                lines.append(f"  {k} = {val:.6g}")
        if self.error is not None:
            dx, dy, dz, dyaw, dpitch, droll, field = self.error
            lines.append("неточности (розыгрыш):")
            lines.append(f"  dX/dY/dZ = {dx:+.3e} {dy:+.3e} {dz:+.3e} м")
            lines.append(f"  dYaw/dPitch/dRoll = {math.degrees(dyaw):+.3e}° {math.degrees(dpitch):+.3e}° "
                         f"{math.degrees(droll):+.3e}°")
            lines.append(f"  field = {field:+.3e}")
        return "\n".join(lines)


def _element_params(e) -> Dict[str, float]:
    """Словарь значимых параметров элемента (для подсказки)."""
    p: Dict[str, float] = {}
    for k in ("angle", "k1", "k2", "k3", "e1", "e2", "lf1", "lf2", "tilt", "hkick", "vkick",
              "sol_ks", "volt_mv"):
        val = getattr(e, k, 0.0)
        if val:
            p[k] = float(val)
    if e.phase_deg is not None:
        p["phase_deg"] = float(e.phase_deg)
    if e.harmonic is not None:
        p["harmonic"] = float(e.harmonic)
    if e.kind == "srot" and "tilt" in p:               # у Rotate угол хранится в tilt — показываем как angle
        p["angle"] = p.pop("tilt")
    for n, v in sorted(e.knl.items()):
        p[f"knl[{n}]"] = float(v)
    for n, v in sorted(e.ksl.items()):
        p[f"ksl[{n}]"] = float(v)
    return p


# -------------------------------------------------------------------------------------------------- сцена
class FacilityScene:
    """Визуализация Facility на PyVista (геометрия и опорная орбита — Lattice.survey() собранной решётки)."""

    def __init__(self, facility: "Facility", model: Optional["Model"] = None, lattice_id: int = 900,
                 opacity: float = DEFAULT_OPACITY, show_drifts: bool = True, arc_segments: int = 6,
                 show_edges: bool = True, show_orbit: bool = True, show_screen_beams: bool = True,
                 show_screens: bool = True, show_edge_planes: bool = True,
                 labels=True, label_height: float = 0.1, label_size: int = 16, label_max: int = 20000,
                 label_attr: str = "name", label_full: bool = False, label_coverage: float = 1.0,
                 orbit_min_segments: int = ORBIT_MIN_SEGMENTS, orbit_step_deg: float = ORBIT_STEP_DEG,
                 show_start_finish: bool = True, start_finish_label_size: int = 12):
        """
        facility — установка (Facility).
        model — зарезервировано (совместимость; геометрия от модели не зависит).
        lattice_id — id машины (для неточностей/экранов).
        opacity — прозрачность магнитов (0–1).
        show_drifts — рисовать дрейфы (светлые, показывают рассечение вставками).
        arc_segments — сегментов на дугу изгиба.
        show_edges — показывать рёбра брусков.
        show_orbit — рисовать опорную орбиту.
        show_screen_beams — рисовать лучи «источник → экран».
        show_screens — рисовать фотонные экраны (позы из спецификации экранов).
        labels — подписи над элементами (висят постоянно): True (все, по умолчанию) | False |
            "magnets" | "non-drift" | шаблон имени/адреса | callable(ElementInfo); экраны подписываются всегда.
        label_height — на сколько поднять подпись над элементом (м).
        label_size — размер шрифта подписей (по умолчанию 16).
        label_max — предел числа подписей (иначе предупреждение и пропуск).
        label_attr — что писать в подписи: "name" (по умолчанию) или "address".
        label_full — True: в подписи каждого элемента всё сведение (многострочно).
        label_coverage — доля экрана, которую VTK разрешает подписям занять (0…1). **VTK по умолчанию 0.05
            (5%) — остальные подписи СПРЯТАНЫ**; по умолчанию здесь 1.0 (весь экран, прячутся только реально
            пересекающиеся текст-блоки). Меньше — показывать меньше подписей.
        orbit_min_segments, orbit_step_deg — число сегментов опорной орбиты на изгиб:
            n = max(orbit_min_segments, ceil(|θ| / radians(orbit_step_deg))), точек n+1. Так орбита внутри
            диполя идёт по дуге (пропорционально углу, но не грубее минимума), а не по центрам элементов.
            orbit_step_deg должна быть > 0.
        show_start_finish — по умолчанию рисовать красные плоскости старта/финиша, которые движок
            определяет по решётке (s=0 и s=C); у кольца они совпадают, у линии между ними портал.
        start_finish_label_size — размер подписи START/FINISH (по умолчанию 12, без жирного шрифта).
        """
        self.facility = facility
        self.model = model
        self.lattice_id = int(lattice_id)
        self.opacity = float(opacity)
        self.show_drifts = bool(show_drifts)
        self.arc_segments = int(arc_segments)
        self._show_edges = bool(show_edges)
        self.show_orbit = bool(show_orbit)
        self.orbit_min_segments = max(1, int(orbit_min_segments))
        self.orbit_step_deg = float(orbit_step_deg)
        if not (self.orbit_step_deg > 0.0):
            raise ValueError("FacilityScene: orbit_step_deg должна быть > 0")
        self.show_screen_beams = bool(show_screen_beams)
        self.show_screens = bool(show_screens)
        self.show_edge_planes = bool(show_edge_planes)
        self.show_start_finish = bool(show_start_finish)
        self._start_finish_label_size = int(start_finish_label_size)
        self._start_finish = None
        self._labels = labels                       # False | True | "magnets" | шаблон | callable
        self._label_height = float(label_height)
        self._label_size = int(label_size)
        self._label_max = int(label_max)
        self._label_attr = str(label_attr)
        self._label_full = bool(label_full)         # True — в подписи всё сведение (несколько строк)
        self._label_coverage = float(label_coverage)  # доля экрана под подписи (VTK по умолчанию 0.05 — прячет) 
        self._picked = None                         # выбранный (ЛКМ) элемент — его подпись = полное сведение
        self._hover_actor = None                    # жёлтая рамка под курсором (см. _set_hover)
        self._centers = None                        # (N,3) центры элементов — для запасного наведения по центру
        self._screen_centers = None                 # (M,3) центры экранов — то же
        self._picker = None                         # vtkCellPicker (лениво в _pick_nearest)

        self._lat = None
        self._elements: List[ElementInfo] = []
        self._meshes: List[dict] = []           # {vertices, faces, color, opacity, kind, element_indices}
        self._planes: List[dict] = []           # {vertices, faces, color, opacity, element_index}
        self._edge_planes: List[dict] = []
        self._extra_planes: List[dict] = []         # поясняющие плоскости (add_plane: старт/финиш и т. п.)
        self._extra_labels: List[Tuple[np.ndarray, str]] = []
        self._screens: List[dict] = []          # {name, center, u, v, w, h, source_point}
        self._orbit: Optional[np.ndarray] = None
        self._closed = False
        self._build()
        if self.show_start_finish:
            self.add_start_finish_planes()

    # ---------------------------------------------------------------------------------------------- построение
    def _build(self):
        """Собрать геометрию из Facility.build() (Lattice.survey)."""
        lat = self.facility.build()
        self._lat = lat
        poses = lat.survey()
        addresses = lat.addresses()
        elems = lat.elements

        # s-координаты вдоль решётки
        s_edges = [0.0]
        for e in elems:
            s_edges.append(s_edges[-1] + float(e.L))

        for k, (e, p) in enumerate(zip(elems, poses)):
            a = np.asarray(p.axis, float)
            u = np.asarray(p.uhat, float)
            v = np.asarray(p.vhat, float)
            angles = (float(p.yaw), float(p.pitch), float(p.roll))
            info = ElementInfo(k, str(e.name), str(addresses[k]), str(e.kind),
                               str(e.group or ""), str(getattr(e, "_device", None) or ""),
                               _element_params(e), np.asarray(p.center, float), angles,
                               s_edges[k], s_edges[k + 1], float(e.L))
            self._elements.append(info)
        self._centers = (np.array([e.center for e in self._elements], float) if self._elements else None)
        # углы ОРИЕНТИРОВАННЫХ боксов элементов (в системе элемента) — наведение по проекции бокса:
        # учитывает ориентацию камеры и то, что реально занимает элемент (а не только его центр)
        corners = []
        for e, p in zip(elems, poses):
            w, h = KIND_SIZES.get(self._display_kind(e), (0.18, 0.18))
            hl = max(0.5 * float(e.L), 0.5 * MIN_ELEMENT_LENGTH)
            a = np.asarray(p.axis, float)
            u = np.asarray(p.uhat, float)
            v = np.asarray(p.vhat, float)
            c = np.asarray(p.center, float)
            da, du, dv = hl * a, 0.5 * w * u, 0.5 * h * v
            corners.append([c + sa * da + su * du + sv * dv
                            for sa in (-1, 1) for su in (-1, 1) for sv in (-1, 1)])
        self._corners = (np.array(corners, float) if corners else None)

        # индексы для поиска источника экрана (по группе/вставке/имени/адресу) — один раз, а не на каждый экран
        self._by_group, self._by_device, self._by_name, self._by_addr = {}, {}, {}, {}
        for info in self._elements:
            if info.group and info.group not in self._by_group:
                self._by_group[info.group] = info.center
            if info.device and info.device not in self._by_device:
                self._by_device[info.device] = info.center
            self._by_name.setdefault(info.name, info.center)
            self._by_addr.setdefault(info.address, info.center)
            if "." in info.address:
                self._by_addr.setdefault(info.address.split(".")[0], info.center)

        self._closed = bool(lat.closure().get("closed"))
        self._build_meshes(poses)
        if self.show_edge_planes:
            self._build_edge_planes(poses)
        self._build_orbit(poses)
        if self.show_screens:
            self._build_screens(poses)

    def _display_kind(self, e) -> str:
        """Вид для цвета. Полюса ондулятора — обычные диполи (как в решётке), элемент вставки — свой цвет."""
        if getattr(e, "_device", None) is not None:
            return "device"
        return str(e.kind or "multipole")

    def _build_meshes(self, poses):
        """Бруски и плоскости по видам (группировка)."""
        groups: Dict[str, List[Tuple[int, str]]] = {}   # вид → [(индекс, "box"|"plane")]
        for k, e in enumerate(self._lat.elements):
            kind = e.kind
            if kind == "drift":
                if not self.show_drifts:
                    continue
                form = "plane" if self._lat.elements[k].L < MIN_ELEMENT_LENGTH else "box"
            elif kind in ("monitor", "cavity", "marker", "srot"):
                form = "plane" if float(e.L) < MIN_ELEMENT_LENGTH else "box"
            else:
                form = "box"
            groups.setdefault(self._display_kind(e), []).append((k, form))

        for dkind, items in groups.items():
            color = KIND_COLORS.get(dkind, "#999999")
            w, h = KIND_SIZES.get(dkind, (0.18, 0.18))
            box_data = self._emit(dkind, items, "box", color, w, h, poses)
            if box_data is not None:
                self._meshes.append(box_data)
            plane_items = [k for k, form in items if form == "plane"]
            if plane_items:
                pd = self._emit_planes(dkind, plane_items, color, w, h, poses)
                if pd is not None:
                    self._planes.append(pd)

    def _emit(self, dkind, items, form, color, w, h, poses):
        """Меш брусков для набора элементов (form='box')."""
        box_items = [(k, f) for k, f in items if f == "box"]
        if not box_items:
            return None
        vertices_all, faces_all, face_elem = [], [], []
        base = 0
        for k, _ in box_items:
            V, F = _element_solid(poses[k], w, h, self.arc_segments)     # одно цельное тело элемента
            vertices_all.append(V)
            for face in F:
                faces_all.append([base + i for i in face])
                face_elem.append(k)
            base += len(V)
        if not vertices_all:
            return None
        return dict(vertices=np.vstack(vertices_all), faces=np.array(faces_all, int), color=color,
                    opacity=self.opacity, kind=dkind, element_indices=face_elem)

    def _emit_planes(self, dkind, ks, color, w, h, poses):
        """Плоские прямоугольники для элементов нулевой длины (датчик BPM / резонатор / метка)."""
        vertices_all, faces_all, face_elem = [], [], []
        base = 0
        for k in ks:
            p = poses[k]
            verts = _quad_vertices(p.center, p.uhat, p.vhat, w, h)
            vertices_all.append(verts)
            faces_all.append([base + 0, base + 1, base + 2, base + 3])
            face_elem.append(k)
            base += 4
        if not vertices_all:
            return None
        opacity = DRIFT_OPACITY if dkind == "drift" else self.opacity
        return dict(vertices=np.vstack(vertices_all), faces=np.array(faces_all, int), color=color,
                    opacity=opacity, kind=dkind, element_indices=face_elem)

    def _build_edge_planes(self, poses, min_angle=1e-6):
        """Плоскости кромок диполей решётки с углами e1/e2 (полюса ондуляторов/вставок пропускаются — у них
        кромки микроскопические и их тысячи). Все плашки склеиваются в ОДИН меш (иначе тысячи add_mesh)."""
        verts_all, faces_all, face_elem = [], [], []
        base = 0
        for k, e in enumerate(self._lat.elements):
            if e.kind not in ("dipole", "dq") or e.group or getattr(e, "_device", None) is not None:
                continue
            e1, e2 = float(e.e1), float(e.e2)
            if abs(e1) < min_angle and abs(e2) < min_angle:
                continue
            w, h = KIND_SIZES.get("dipole", (0.34, 0.24))
            pw, ph = w * 1.1, h * 1.1                       # кромки на 10% крупнее диполя — иначе сливаются с телом
            (Pin, ae, ue, v), (Pout, ao, uo, _) = _element_ends(poses[k])
            for point, ax, uu, ang in ((Pin, ae, ue, -e1), (Pout, ao, uo, e2)):
                if abs(ang) < min_angle:
                    continue
                verts_all.append(_edge_plane_vertices(point, ax, uu, v, ang, pw, ph))
                faces_all.append([base + 0, base + 1, base + 2, base + 3])
                face_elem.append(k)
                base += 4
        if verts_all:
            self._edge_planes.append(dict(vertices=np.vstack(verts_all), faces=np.array(faces_all, int),
                                          color=EDGE_PLANE_COLOR, opacity=EDGE_PLANE_OPACITY,
                                          kind="edge", element_indices=face_elem))

    def _source_point(self, src, ref, center, normal, dist) -> Optional[np.ndarray]:
        """Точка источника экрана: центр элемента-источника (по группе/вставке/имени/адресу), иначе
        центр + dist·нормаль (нормаль смотрит на источник)."""
        for key, table in ((src, self._by_group), (src, self._by_device), (src, self._by_addr),
                           (src, self._by_name), (ref, self._by_group)):
            pt = table.get(key) if key else None
            if pt is not None:
                return np.asarray(pt, float)
        return np.asarray(center, float) + float(dist) * np.asarray(normal, float)

    def _build_screens(self, poses):
        """Разложить экраны из спецификаций Lattice.screens по позам survey() — без дорогих tables()/Machine.

        Для режима «axis» (ондулятор) поза совпадает с Machine.screens: центр = середина ондулятора + dist по его
        оси; орбитальные/изгибные экраны — от рамки выхода элемента-источника. Поза — схематичная (для схемы)."""
        scs = list(getattr(self._lat, "screens", ()) or ())
        if not scs:
            return
        up = np.array([0.0, 0.0, 1.0])
        # опорные рамки групп (ондуляторов): середина по центрам полюсов и ось среднего полюса
        gframes: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
        gks: Dict[str, List[int]] = {}
        for k, e in enumerate(self._lat.elements):
            if getattr(e, "group", None):
                gks.setdefault(e.group, []).append(k)
        for g, ks in gks.items():
            pivot = np.mean([np.asarray(poses[k].center, float) for k in ks], axis=0)
            axis = _unit(np.asarray(poses[ks[len(ks) // 2]].axis, float))
            gframes[g] = (pivot, axis)

        for sc in scs:
            src = str(sc.source)
            pivot, axis = None, None
            if src in gframes:
                pivot, axis = gframes[src]
            elif src in self._by_device:                 # вставка (DeviceType): центр — по её элементам, ось — среднего
                ks_dev = [k for k, e in enumerate(self._lat.elements)
                          if str(getattr(e, "_device", "")) == src]
                if ks_dev:
                    pivot = np.mean([np.asarray(poses[k].center, float) for k in ks_dev], axis=0)
                    axis = _unit(np.asarray(poses[ks_dev[len(ks_dev) // 2]].axis, float))
            elif any(str(getattr(e, "parent", "") or "") == src for e in self._lat.elements):
                # исходный дрейф, разрезанный устройством (куски с parent = адрес дрейфа): центр и ось —
                # по первому куску (как в Lattice._screen_anchor): начало куска = его центр минус
                # (смещение куска в дрейфе + полдлины куска), середина дрейфа — начало + полдлины дрейфа
                ks_pc = [k for k, e in enumerate(self._lat.elements)
                         if str(getattr(e, "parent", "") or "") == src]
                k0 = ks_pc[0]
                e0 = self._lat.elements[k0]
                p0 = poses[k0]
                ax = _unit(np.asarray(p0.axis, float))
                L_par = float(getattr(e0, "_parent_len", 0.0) or 0.0)
                if L_par > 0.0:
                    off = float(getattr(e0, "_parent_off", 0.0) or 0.0)
                    start = np.asarray(p0.center, float) - (off + 0.5 * float(e0.L)) * ax
                    pivot = start + 0.5 * L_par * ax
                    axis = ax
            else:                                        # элемент по имени/адресу
                for key in (src, self._by_addr.get(src)):
                    if not key:
                        continue
                    for k, e in enumerate(self._lat.elements):
                        if str(e.name) == str(key) or str(self._elements[k].address) == str(key):
                            p = poses[k]
                            pivot, axis = np.asarray(p.center, float), _unit(np.asarray(p.axis, float))
                            break
                    if axis is not None:
                        break
            if axis is None:
                continue
            uhat = np.cross(up, axis)
            uhat = _unit(uhat) if np.linalg.norm(uhat) > 1e-9 else np.array([1.0, 0.0, 0.0])
            vup = up if abs(axis[2]) < 0.9 else np.cross(axis, uhat)
            d = _rotv(_rotv(axis, vup, float(sc.los_h_mrad) * 1e-3), uhat, float(sc.los_v_mrad) * 1e-3)
            dist = float(sc.dist_m)
            if sc.mode == "global" and None not in (sc.gx, sc.gy, sc.gz):
                center = np.array([float(sc.gx), float(sc.gy), float(sc.gz)])
                d = _unit(center - pivot)
                dist = float(np.linalg.norm(center - pivot))
            else:
                center = pivot + dist * d
            w = max(SCREEN_MIN_SIZE, float(sc.width_mm) / 1000.0)
            h = max(SCREEN_MIN_SIZE, float(sc.height_mm) / 1000.0)
            self._screens.append(dict(name=str(sc.name), center=center, u=uhat, v=vup, normal=-d, w=w, h=h,
                                      dist_m=dist, source=src, source_kind="", source_point=pivot))
        self._screen_centers = (np.array([s["center"] for s in self._screens], float) if self._screens else None)
        corn = []
        for s in self._screens:                                  # углы бокса экрана (для наведения по проекции)
            c = np.asarray(s["center"], float)
            u = np.asarray(s["u"], float)
            v = np.asarray(s["v"], float)
            nrm = np.asarray(s["normal"], float)
            du, dv, dn = 0.5 * s["w"] * u, 0.5 * s["h"] * v, 0.05 * nrm
            corn.append([c + su * du + sv * dv + sn * dn
                         for su in (-1, 1) for sv in (-1, 1) for sn in (-1, 1)])
        self._scr_corners = (np.array(corn, float) if corn else None)

    def _build_orbit(self, poses):
        """Опорная орбита — точная ломаная по входу/выходу элементов и дугам изгибов (замкнута для кольца).
        В изгибе число сегментов n = max(orbit_min_segments, ceil(|θ| / radians(orbit_step_deg))): орбита
        следует дуге и не выглядит «пилой» из центров диполей."""
        pts = []

        def add(p):
            p = np.asarray(p, float)
            if not pts or float(np.linalg.norm(p - pts[-1])) > 1e-10 * max(1.0, float(np.max(np.abs(p)))):
                pts.append(p)

        for pose in poses:
            e = pose.element
            L, th = float(e.L), float(e.angle)
            if L <= 0.0:                                      # датчик/маркер нулевой длины
                add(pose.center)
                continue
            (Pin, ae, ue, v), (Pout, _, _, _) = _element_ends(pose)
            if abs(th) < 1e-12:                               # прямой элемент — отрезок по оси
                add(Pin)
                add(Pout)
                continue
            n = max(self.orbit_min_segments,
                    int(math.ceil(abs(th) / math.radians(self.orbit_step_deg))))
            rho = L / th
            for q in range(n + 1):
                t = th * q / n
                add(Pin + rho * (math.sin(t) * ae - (1.0 - math.cos(t)) * ue))
        if not pts:
            self._orbit = None
            return
        arr = np.array(pts, float)
        if self._closed and len(arr) > 1 and float(np.linalg.norm(arr[-1] - arr[0])) > 1e-10 * max(
                1.0, float(np.max(np.abs(arr[0])))):
            arr = np.vstack([arr, arr[:1]])
        self._orbit = arr

    # ---------------------------------------------------------------------------------------------- неточности
    def attach_errors(self, lattice_id: Optional[int] = None):
        """Добавить неточности (Errors) в свойства элементов: Facility.variant() → позы/поле по адресам.
        Не рисуются — только текст подсказки. Возврат self."""
        lid = self.lattice_id if lattice_id is None else int(lattice_id)
        v = self.facility.variant(lid)
        if v is None:
            return self
        by_addr: Dict[str, Tuple] = {}
        addresses = getattr(v, "addresses", None)
        for i, iid in enumerate(v.instance_ids):
            pose = v.pose[i]
            field = float(v.field[i]) if v.field is not None else 0.0
            addr = addresses[i] if addresses is not None else None
            if addr is not None:
                by_addr[str(addr)] = (tuple(float(x) for x in pose), field)
        for info in self._elements:
            rec = by_addr.get(info.address)
            if rec is not None:
                info.error = tuple(rec[0]) + (rec[1],)
        return self

    # ---------------------------------------------------------------------------------------------- PyVista
    def _polydata(self, m):
        """PolyData из меша (vertices/faces) + cell_data['elem'] — индекс элемента на грань (для picking)."""
        import pyvista as pv
        V, F = m["vertices"], m["faces"]
        faces_pv = np.hstack([np.full((len(F), 1), 4), F]).ravel()
        poly = pv.PolyData(V, faces_pv)
        poly.cell_data["elem"] = np.asarray(m["element_indices"], int)
        return poly

    def add_plane(self, label: str, center, u, v, width: float = 1.5, height: float = 1.5,
                  color: str = "#2ca02c", opacity: float = 0.35, label_offset=None) -> None:
        """Добавить на сцену поясняющую плоскость (например, старт/финиш кольца).

        center — центр плоскости, u/v — поперечные оси в плоскости (единичные векторы), width/height — размеры (м).
        Подпись label показывается всегда (даже при labels=False) и попадает в легенду и HTML; label_offset —
        куда сдвинуть подпись от центра (если None — центр плоскости поднимается на label_height)."""
        c = np.asarray(center, float)
        uu = np.asarray(u, float)
        vv = np.asarray(v, float)
        nu, nv = float(np.linalg.norm(uu)), float(np.linalg.norm(vv))
        if nu > 0.0:
            uu = uu / nu
        if nv > 0.0:
            vv = vv / nv
        verts = _quad_vertices(c, uu, vv, float(width), float(height))
        name = str(label)
        self._extra_planes.append(dict(vertices=verts, faces=np.array([[0, 1, 2, 3]], int),
                                       color=str(color), opacity=float(opacity), label=name))
        if name:
            off = np.array([0.0, 0.0, self._label_height]) if label_offset is None else np.asarray(label_offset, float)
            self._extra_labels.append((c + off, name))

    def add_start_finish_planes(self, width: float = 1.25, height: float = 0.9,
                                start_label: str = "START", finish_label: str = "FINISH",
                                start_color: str = "#d62728", finish_color: str = "#d62728",
                                opacity: float = 0.35, label_offsets=None) -> dict:
        """Добавить заполненные красные плоскости старта и финиша, определённые движком (s = 0 и s = C).

        Маркеры в решётку добавлять не нужно. У замкнутого кольца плоскости старта и финиша совпадают,
        поэтому подписи по умолчанию разведены в стороны; у открытой линии между ними — портал движка.
        Возврат: {"start": центр старта, "finish": центр финиша, "line": линия ли это}."""
        n = len(self._lat.elements)
        marks = self._lat._walk(marks={0, n})
        p0, (_, u0, v0) = marks[0]
        p1, (_, u1, v1) = marks[n]
        is_line = bool(self._lat.is_line())
        if label_offsets is None:
            if self._closed and not is_line:
                label_offsets = (1.0 * np.asarray(u0, float) + 0.45 * np.asarray(v0, float),
                                 -1.0 * np.asarray(u1, float) - 0.45 * np.asarray(v1, float))
            else:
                label_offsets = (None, None)
        self.add_plane(start_label, p0, u0, v0, width=width, height=height,
                       color=start_color, opacity=opacity, label_offset=label_offsets[0])
        self.add_plane(finish_label, p1, u1, v1, width=width, height=height,
                       color=finish_color, opacity=opacity, label_offset=label_offsets[1])
        self._start_finish = dict(start=np.asarray(p0, float), finish=np.asarray(p1, float), line=is_line)
        return self._start_finish

    def plotter(self, off_screen: bool = False, window_size: Tuple[int, int] = (1400, 900),
                background: str = "white", show_axes: bool = True, grid: bool = True,
                legend: bool = True, labels=None):
        """pyvista.Plotter: ОБЪЁМНЫЕ примитивы (рёбра + мягкий свет), сетка по границам и оси, экраны, орбита;
        ЛКМ-клик по элементу — панель с параметрами и наведение камеры на него. Оформление — как у сцены клиента
        (client/scene3d.py: белый фон, FXAA, lightkit, show_edges, show_bounds+add_axes, клик→фокус)."""
        import pyvista as pv

        pl = pv.Plotter(off_screen=off_screen, window_size=list(window_size))
        pl.set_background(background)
        try:
            pl.enable_anti_aliasing("fxaa")
        except Exception:
            pass
        try:
            pl.enable_lightkit()                                    # мягкий свет — формы читаются объёмно
        except Exception:
            pass

        # тела элементов: ОБЪЁМНЫЕ бруски; рёбра — только «резкие» (extract_feature_edges), чтобы не было
        # видно внутренних стыков-сечений у изогнутых элементов
        for mesh in self._meshes:
            poly = self._polydata(mesh)
            pl.add_mesh(poly, color=mesh["color"], opacity=mesh["opacity"], show_edges=False,
                        smooth_shading=False, name=f"body_{mesh['kind']}")
            if self._show_edges:
                try:
                    edges = poly.extract_feature_edges(feature_angle=25.0, boundary_edges=True,
                                                       feature_edges=True, non_manifold_edges=False,
                                                       manifold_edges=False)
                    if edges.n_cells:
                        pl.add_mesh(edges, color=EDGE_COLOR, line_width=1, name=f"edge_{mesh['kind']}")
                except Exception:
                    pass
        # тонкие элементы нулевой длины (BPM/резонатор/метка) — плоскостями
        for pd in self._planes:
            pl.add_mesh(self._polydata(pd), color=pd["color"], opacity=pd["opacity"], show_edges=True,
                        edge_color=EDGE_COLOR, line_width=1, lighting=False, name=f"plane_{pd['kind']}")
        # поясняющие плоскости (add_plane): старт/финиш и т. п.
        for i, ep in enumerate(self._extra_planes):
            faces_pv = np.hstack([np.full((len(ep["faces"]), 1), 4), ep["faces"]]).ravel()
            epoly = pv.PolyData(ep["vertices"], faces_pv)
            pl.add_mesh(epoly, color=ep["color"], opacity=ep["opacity"], show_edges=True,
                        edge_color=EDGE_COLOR, line_width=2, lighting=False,
                        name=f"extra_plane_{i}", pickable=False)
        # плоскости кромок диполей (e1/e2) — по сечению диполя
        for ep in self._edge_planes:
            pl.add_mesh(self._polydata(ep), color=ep["color"], opacity=ep["opacity"], show_edges=True,
                        edge_color="#7a2222", line_width=1, lighting=False, name="edges")

        # экраны (один меш) и лучи «источник → экран»
        if self._screens:
            sv, sf, sface = [], [], []
            base = 0
            for i, s in enumerate(self._screens):
                sv.append(_quad_vertices(s["center"], s["u"], s["v"], s["w"], s["h"]))
                sf.append([base, base + 1, base + 2, base + 3]); sface.append(i); base += 4
            verts = np.vstack(sv)
            faces_pv = np.hstack([np.full((len(sf), 1), 4), np.array(sf, int)]).ravel()
            spoly = pv.PolyData(verts, faces_pv)
            spoly.cell_data["screen"] = np.asarray(sface, int)
            pl.add_mesh(spoly, color=SCREEN_COLOR, opacity=SCREEN_OPACITY, show_edges=True,
                        edge_color="#0b6e79", line_width=1, lighting=False, name="screens")
        if self.show_screen_beams and self._screens:
            pts, conn = [], []
            for s in self._screens:
                if s["source_point"] is None:
                    continue
                i0 = len(pts); pts.append(np.asarray(s["source_point"], float))
                i1 = len(pts); pts.append(np.asarray(s["center"], float))
                conn += [2, i0, i1]
            if conn:
                pl.add_mesh(pv.PolyData(np.array(pts), lines=np.array(conn, int)), color=BEAM_LINE_COLOR,
                            line_width=2, name="beams", pickable=False)

        # опорная орбита
        if self.show_orbit and self._orbit is not None and len(self._orbit) >= 2:
            pl.add_mesh(pv.lines_from_points(self._orbit), color=ORBIT_COLOR, line_width=2, name="orbit",
                        pickable=False)

        # сетка по границам сцены + оси (как в visualize.py / client/scene3d.py)
        if grid:
            try:
                pl.show_bounds(grid="back", location="outer", all_edges=False,
                               xtitle="X, м", ytitle="Y, м", ztitle="Z, м", font_size=10, color="black")
            except Exception:
                pass
        if show_axes:
            try:
                pl.add_axes()
            except Exception:
                pass
        if legend:
            entries = self._legend_entries()
            if entries:
                try:
                    pl.add_legend(labels=entries, bcolor="white", size=(0.10, 0.16), loc="upper_right")
                except Exception:
                    pass
        # подписи над элементами (labels: True | "magnets" | "non-drift" | шаблон | callable); у выбранного —
        # полное сведение, у остальных — имя
        self._active_labels = self._labels if labels is None else labels
        self._refresh_labels(pl)
        if not off_screen:
            self._setup_picking(pl)
        return pl

    def _refresh_labels(self, pl):
        """(Пере)рисовать подписи над элементами: набор — self._active_labels; у выбранного (self._picked) —
        полное сведение, иначе имя/адрес. Экраны подписываются всегда (когда подписи включены). Подписи
        поясняющих плоскостей (START/FINISH) рисуются отдельным маленьким не-жирным шрифтом."""
        for actor_name in ("labels", "extra_labels"):
            try:
                pl.remove_actor(actor_name)
            except Exception:
                pass
        lp, ln = self._label_data(getattr(self, "_active_labels", None))
        if getattr(self, "_active_labels", None) and self.show_screens and self._screens:
            for s in self._screens:                              # экраны — подписываем тоже
                lp.append(np.asarray(s["center"], float) + np.array([0.0, 0.0, self._label_height]))
                ln.append(str(s["name"]))
        if lp:
            try:
                actor = pl.add_point_labels(np.array(lp), ln, font_size=self._label_size, text_color="black",
                                            shape=None, show_points=False, always_visible=True, name="labels")
                # VTK по умолчанию разрешает подписям занять лишь 5% экрана и остальные ПРЯЧЕТ (label placement).
                # Раздвигаем долю до label_coverage (по умолчанию весь экран) — видно максимум подписей,
                # скрываются только реально пересекающиеся текст-блоки.
                try:
                    mapper = actor.GetMapper()
                    mapper.SetMaximumLabelFraction(float(np.clip(self._label_coverage, 0.0, 1.0)))
                    mapper.SetUseDepthBuffer(False)          # подписи не прячутся за геометрией
                except Exception:
                    pass
            except Exception:
                pass
        if self._extra_labels:                                  # START/FINISH — маленькие, не жирные
            try:
                pts = [np.asarray(pt, float) for pt, _ in self._extra_labels]
                txt = [str(text) for _, text in self._extra_labels]
                actor = pl.add_point_labels(np.array(pts), txt, font_size=self._start_finish_label_size,
                                            bold=False, italic=False, text_color="black", shape=None,
                                            show_points=False, always_visible=True, name="extra_labels")
                try:
                    actor.GetMapper().SetUseDepthBuffer(False)
                except Exception:
                    pass
            except Exception:
                pass

    def _label_data(self, labels=None):
        """(точки, подписи) для подписей над элементами; набор — labels (по умолчанию self._labels)."""
        lab = self._labels if labels is None else labels
        if not lab:
            return [], []
        if lab is True:
            sel = list(self._elements)
        elif isinstance(lab, str):
            if lab.strip().lower() in ("magnets", "магниты"):
                sel = [e for e in self._elements
                       if e.kind not in ("drift", "marker", "srot") and not e.group]
            elif lab.strip().lower() in ("non-drift", "бездрейфовые"):
                sel = [e for e in self._elements if e.kind != "drift"]
            else:
                import fnmatch
                sel = [e for e in self._elements
                       if fnmatch.fnmatch(e.name, lab) or fnmatch.fnmatch(e.address, lab)]
        elif callable(lab):
            sel = [e for e in self._elements if lab(e)]
        else:
            sel = [self._elements[int(i)] for i in lab]
        if len(sel) > self._label_max:
            import warnings
            warnings.warn(f"FacilityScene: подписей {len(sel)} > label_max={self._label_max} — пропускаю; "
                          f"сузьте набор (labels=…, label_max=…)", stacklevel=2)
            return [], []
        pts = [np.asarray(e.center, float) + np.array([0.0, 0.0, self._label_height]) for e in sel]
        if self._label_full:
            text = [e.text() for e in sel]                      # всё сведение в подписи (многострочно)
        else:
            text = [e.address if self._label_attr == "address" else e.name for e in sel]
        if self._picked is not None:                            # выбранный (ЛКМ) — полное сведение
            for i, e in enumerate(sel):
                if e is self._picked:
                    text[i] = e.text()
                    break
        return pts, text

    def _legend_entries(self):
        """Короткая легенда: по одной записи на вид (цвет — из тел/плоскостей/экранов)."""
        seen, out = set(), []
        for items in (self._meshes, self._planes):
            for m in items:
                k = m["kind"]
                if k not in seen:
                    seen.add(k)
                    out.append((k, m["color"]))
        if self._screens:
            out.append(("screen", SCREEN_COLOR))
        for ep in self._extra_planes:
            if ep.get("label"):
                out.append((ep["label"], ep["color"]))
        return out

    # ---- picking: HOVER (жёлтая рамка) и ЛКМ-клик (камера на элемент), как в клиенте
    def _project_centers(self, pl, pts):
        """(N,3) мировые точки → (N,2) экранные пиксели и (N,) глубина (w>0 — перед камерой). Векторно.
        Матрица — ТА ЖЕ, что у VTK в WorldToDisplay: `GetCompositeProjectionTransformMatrix(renderer)`
        (мир → clip), затем деление на w (NDC) и перевод через вьюпорт рендерера (не window_size)."""
        ren = pl.renderer
        cam = ren.GetActiveCamera()
        W, Hh = ren.GetSize()
        nearz, farz = cam.GetClippingRange()
        M = cam.GetCompositeProjectionTransformMatrix(W / max(Hh, 1), nearz, farz)
        A = np.array([M.GetElement(i, j) for i in range(4) for j in range(4)], float).reshape(4, 4)
        H = np.hstack([np.asarray(pts, float), np.ones((len(pts), 1))]) @ A.T
        w = H[:, 3]
        ndc = H[:, :2] / np.where(np.abs(w) < 1e-9, 1e-9, w)[:, None]
        vx0, vy0, vx1, vy1 = ren.GetViewport()
        x = vx0 * W + (ndc[:, 0] * 0.5 + 0.5) * (vx1 - vx0) * W
        y = vy0 * Hh + (ndc[:, 1] * 0.5 + 0.5) * (vy1 - vy0) * Hh
        return np.column_stack([x, y]), w

    def _pick_projections(self, pl):
        """Проекции боксов и центров (элементы/экраны) с КЭШЕМ по состоянию камеры и рендерера: мышь ходит без
        движения камеры — проекция (дорогая часть) переиспользуется, остаётся только лёгкий поиск по курсору."""
        ren = pl.renderer
        cam = ren.GetActiveCamera()
        key = (cam.GetMTime(), ren.GetMTime(), tuple(ren.GetSize()), tuple(ren.GetViewport()))
        if getattr(self, "_proj_cache_key", None) == key:
            return self._proj_cache
        data = {}
        for name, corners, centers in (("elem", self._corners, self._centers),
                                       ("screen", getattr(self, "_scr_corners", None), self._screen_centers)):
            if corners is None or centers is None or len(centers) == 0:
                data[name] = None
                continue
            xy8, w8 = self._project_centers(pl, np.asarray(corners, float).reshape(-1, 3))
            cxy, cw = self._project_centers(pl, np.asarray(centers, float))
            data[name] = (xy8.reshape(-1, 8, 2), w8.reshape(-1, 8), cxy, cw)
        self._proj_cache_key, self._proj_cache = key, data
        return data

    def _pick_nearest(self, pl, pos, max_px=PICK_PIXELS):
        """Что под курсором: ("elem", ElementInfo) | ("screen", dict) | None.

        Наведение по ПРОЕКЦИИ ориентированного бокса элемента (учитывает ориентацию камеры). Кандидаты — те,
        чей бокс накрывает курсор; среди них берём элемент, чей ЦЕНТР ближе к курсору (при близких центрах —
        передний по глубине). Так короткий элемент между длинными выбирается даже если соседний бокс его
        перекрывает (в отличие от пика по поверхности, где длинный сосед «затеняет» короткий)."""
        proj = self._pick_projections(pl)
        e = self._pick_from(proj.get("elem"), pos, self._elements, max_px)
        if e is not None:
            return ("elem", e)
        s = self._pick_from(proj.get("screen"), pos, self._screens, max_px)
        return None if s is None else ("screen", s)

    @staticmethod
    def _pick_from(pr, pos, items, max_px):
        """Выбор по готовым проекциям: (xy8, w8, cxy, cw). Бокс накрывает курсор → ближайший ЦЕНТР (при близких —
        передний). Иначе — ближайший бокс в пределах max_px."""
        if pr is None or len(items) == 0:
            return None
        xy8, w8, cxy, cw = pr
        n = len(items)
        mx, my = float(pos[0]), float(pos[1])
        x0, x1 = xy8[..., 0].min(1), xy8[..., 0].max(1)
        y0, y1 = xy8[..., 1].min(1), xy8[..., 1].max(1)
        vis = (w8 > 0).all(1)                                   # элемент целиком перед камерой
        d = np.hypot(cxy[:, 0] - mx, cxy[:, 1] - my)            # расстояние курсора до ЦЕНТРА (в пикселях)
        inside = (mx >= x0) & (mx <= x1) & (my >= y0) & (my <= y1) & vis
        if inside.any():
            idx = np.where(inside)[0]
        else:                                                   # курсор рядом, но не внутри боксов — берём близкие
            dbox = np.maximum.reduce([x0 - mx, mx - x1, y0 - my, my - y1, np.zeros(n)])
            m = vis & (dbox <= max_px)
            if not m.any():
                return None
            idx = np.where(m)[0]
        dd = d[idx]
        near = idx[dd <= dd.min() + 6.0]                        # центры, близкие к лучшему (в пределах 6 px)
        return items[int(near[int(np.argmin(cw[near]))])]       # среди них — передний (меньшая глубина)

    def _setup_picking(self, pl):
        """Наблюдатели мыши (как client/scene3d.py): HOVER — жёлтая wireframe-рамка ближайшего ПО ЦЕНТРУ
        элемента; ЛКМ-КЛИК (без перетаскивания) — наведение камеры на элемент и полная подпись; ЛКМ-drag —
        вращение; при зажатой кнопке hover не пикает."""
        self._hover_actor = None
        self._hover_name = None
        self._press = None
        self._drag = False

        def evpos(interactor=None):
            """Позиция события: у release первым аргументом приходит style, не интерактор — берём у pl.iren."""
            try:
                return pl.iren.get_event_position()
            except Exception:
                try:
                    return interactor.GetEventPosition()
                except Exception:
                    return None

        def on_press(interactor=None, event=None):
            self._press = evpos(interactor)
            self._drag = True

        def on_move(interactor=None, event=None):
            if self._drag:
                return                                          # идёт вращение — не пикаем
            pos = evpos(interactor)
            if pos is None:
                return
            hit = self._pick_nearest(pl, pos)
            name = hit[1].name if hit and hit[0] == "elem" else (hit[1]["name"] if hit else None)
            if name == self._hover_name:
                return
            self._hover_name = name
            self._set_hover(pl, hit)

        def on_up(interactor=None, event=None):
            p0, self._press = self._press, None
            self._drag = False
            p1 = evpos(interactor)
            if p0 is None or p1 is None or abs(p1[0] - p0[0]) > 4 or abs(p1[1] - p0[1]) > 4:
                return                                          # перетаскивание (вращение), не клик
            hit = self._pick_nearest(pl, p1)
            if hit is not None:
                self._activate(pl, hit)

        for ev, cb in (("LeftButtonPressEvent", on_press), ("LeftButtonReleaseEvent", on_up),
                       ("MouseMoveEvent", on_move)):
            try:
                pl.iren.add_observer(ev, cb)
            except Exception:
                try:
                    pl.iren.interactor.AddObserver(ev, cb)
                except Exception:
                    pass

    def _set_hover(self, pl, hit):
        """Жёлтая wireframe-рамка вокруг элемента/экрана под курсором (как client/scene3d._set_hover)."""
        if self._hover_actor is not None:
            try:
                pl.remove_actor(self._hover_actor, render=False)
            except Exception:
                pass
            self._hover_actor = None
        if hit is not None:
            try:
                import pyvista as pv
                if hit[0] == "elem":
                    info = hit[1]
                    size = max(KIND_SIZES.get(info.kind, (0.3, 0.3))[0], info.L, 0.3) + 0.15
                    c = (float(info.center[0]), float(info.center[1]), float(info.center[2]))
                else:
                    s = hit[1]
                    size = s["w"] + 0.15
                    c = (float(s["center"][0]), float(s["center"][1]), float(s["center"][2]))
                box = pv.Cube(center=c, x_length=size, y_length=size, z_length=size * 0.6)
                self._hover_actor = pl.add_mesh(box, color="#ffd400", style="wireframe", line_width=3,
                                                name="_hover", pickable=False)
            except Exception:
                self._hover_actor = None
        try:
            pl.render()
        except Exception:
            pass

    def _activate(self, pl, hit):
        """ЛКМ-клик: наведение камеры на элемент; его подпись разворачивается в ПОЛНОЕ сведение (без окон)."""
        if hit[0] == "screen":
            self._focus_on(pl, hit[1]["center"])
            return
        info = hit[1]
        self._picked = info                                  # подпись выбранного — полное сведение
        self._refresh_labels(pl)
        self._focus_on(pl, info.center)

    def _focus_on(self, pl, center):
        """Навести камеру на точку, сохранив направление взгляда и дистанцию (как клик в клиенте)."""
        try:
            cam = pl.camera
            f0 = np.array(cam.focal_point, float)
            off = np.array(cam.position, float) - f0
            c = np.asarray(center, float)
            cam.focal_point = tuple(float(v) for v in c)
            cam.position = tuple(float(v) for v in (c + off))
            try:
                pl.reset_camera_clipping_range()          # иначе вблизи элемент отсекается устаревшим клиппингом
            except Exception:
                pass
            pl.render()
        except Exception:
            pass

    def show(self, view: str = "iso", **kw):
        """Показать интерактивное окно. view: iso (по умолчанию) | xy (сверху) | xz | yz. ЛКМ-клик по элементу —
        наведение камеры на него и его полная подпись; подписи имён висят постоянно (см. labels)."""
        pl = self.plotter(**kw)
        pl.reset_camera()
        {"xy": pl.view_xy, "xz": pl.view_xz, "yz": pl.view_yz}.get(view, pl.view_isometric)()
        pl.show()

    def screenshot(self, path: str, view: str = "iso", zoom: float = 1.0, **kw) -> str:
        """Сохранить кадр без окна. view: iso | xy (сверху) | xz | yz."""
        pl = self.plotter(off_screen=True, **kw)
        {"xy": pl.view_xy, "xz": pl.view_xz, "yz": pl.view_yz}.get(view, pl.view_isometric)()
        pl.camera.zoom(zoom)
        pl.screenshot(path)
        pl.close()
        return path

    # ---------------------------------------------------------------------------------------------- HTML (plotly)
    def to_html(self, path: str, opacity: float = 0.5) -> str:
        """Экспорт в HTML (plotly) с hover-подсказками (имя, вид, параметры)."""
        import plotly.graph_objects as go

        traces = []

        def add_mesh_trace(V, F, color, op, name, hover_per_vertex, showlegend=True):
            traces.append(go.Mesh3d(x=V[:, 0], y=V[:, 1], z=V[:, 2], i=F[:, 0], j=F[:, 1], k=F[:, 2],
                                    color=color, opacity=op, name=name, hoverinfo="text", hovertext=hover_per_vertex,
                                    showlegend=showlegend))
            traces.append(go.Mesh3d(x=V[:, 0], y=V[:, 1], z=V[:, 2], i=F[:, 0], j=F[:, 2], k=F[:, 3],
                                    color=color, opacity=op, name=name, hoverinfo="skip", showlegend=False))

        for mesh in self._meshes:
            V, F = mesh["vertices"], mesh["faces"]
            velem: Dict[int, int] = {}
            for fi, face in enumerate(F):
                for vi in face:
                    velem[vi] = mesh["element_indices"][fi]
            hover = [self._hover_text(velem.get(vi)) for vi in range(len(V))]
            add_mesh_trace(V, F, mesh["color"], opacity, mesh["kind"], hover)

        for pl_data in (self._planes + self._edge_planes):
            V, F = pl_data["vertices"], pl_data["faces"]
            velem: Dict[int, int] = {}
            for fi, face in enumerate(F):
                for vi in face:
                    velem[vi] = pl_data["element_indices"][fi]
            hover = [self._hover_text(velem.get(vi)) for vi in range(len(V))]
            add_mesh_trace(V, F, pl_data["color"], opacity, pl_data.get("kind", "plane"), hover, showlegend=False)

        for ep in self._extra_planes:
            V, F = ep["vertices"], ep["faces"]
            label = ep.get("label", "")
            traces.append(go.Mesh3d(x=V[:, 0], y=V[:, 1], z=V[:, 2], i=F[:, 0], j=F[:, 1], k=F[:, 2],
                                    color=ep["color"], opacity=ep["opacity"], name=label,
                                    hoverinfo="text", hovertext=[label] * len(V)))
            traces.append(go.Mesh3d(x=V[:, 0], y=V[:, 1], z=V[:, 2], i=F[:, 0], j=F[:, 2], k=F[:, 3],
                                    color=ep["color"], opacity=ep["opacity"], name=label, hoverinfo="skip",
                                    showlegend=False))
        for pt, text in self._extra_labels:
            traces.append(go.Scatter3d(x=[float(pt[0])], y=[float(pt[1])], z=[float(pt[2])],
                                       mode="text", text=[text], textfont=dict(size=14, color="black"),
                                       hoverinfo="skip", showlegend=False))

        for s in self._screens:
            vb = _quad_vertices(s["center"], s["u"], s["v"], s["w"], s["h"])
            hover = f"экран {s['name']}<br>источник: {s['source']}<br>dist = {s['dist_m']:.2f} м"
            traces.append(go.Mesh3d(x=vb[:, 0], y=vb[:, 1], z=vb[:, 2], i=[0, 0], j=[1, 2], k=[2, 3],
                                    color=SCREEN_COLOR, opacity=SCREEN_OPACITY, name="экран", hoverinfo="text",
                                    hovertext=[hover] * 4, showlegend=True))
            if self.show_screen_beams and s["source_point"] is not None:
                L = np.vstack([s["source_point"], s["center"]])
                traces.append(go.Scatter3d(x=L[:, 0], y=L[:, 1], z=L[:, 2], mode="lines",
                                           line=dict(color=BEAM_LINE_COLOR, width=3), hoverinfo="skip",
                                           showlegend=False))

        if self.show_orbit and self._orbit is not None and len(self._orbit) >= 2:
            traces.append(go.Scatter3d(x=self._orbit[:, 0], y=self._orbit[:, 1], z=self._orbit[:, 2],
                                       mode="lines", line=dict(color=ORBIT_COLOR, width=2), name="опорная орбита",
                                       hoverinfo="skip"))

        fig = go.Figure(data=traces)
        fig.update_layout(scene=dict(xaxis_title="X, м", yaxis_title="Y, м", zaxis_title="Z, м", aspectmode="data"),
                          title=f"Установка: {self.facility.name}",
                          legend=dict(yanchor="top", y=0.99, xanchor="left", x=0.01))
        fig.write_html(path)
        return path

    def _hover_text(self, k: Optional[int]) -> str:
        if k is None:
            return ""
        info = self._elements[k]
        params = ", ".join(f"{kk}={vv:.4g}" for kk, vv in info.params.items())
        return (f"{info.address}<br>{info.kind_label()}<br>"
                f"s = {info.s_in:.2f} — {info.s_out:.2f} м<br>{params}")

    # ---------------------------------------------------------------------------------------------- доступ
    @property
    def elements(self) -> List[ElementInfo]:
        """Информация по всем элементам решётки установки."""
        return self._elements

    @property
    def lattice(self):
        """Собранная решётка установки (Facility.build())."""
        return self._lat

    def element_at(self, s: float) -> Optional[ElementInfo]:
        """Элемент, содержащий координату s (м) вдоль решётки."""
        for info in self._elements:
            if info.s_in <= s < info.s_out or (info.L == 0 and info.s_in == s):
                return info
        return None

    def find_elements(self, pattern: str) -> List[ElementInfo]:
        """Найти элементы по шаблону имени/адреса/вида (fnmatch)."""
        import fnmatch
        return [e for e in self._elements if fnmatch.fnmatch(e.name, pattern) or fnmatch.fnmatch(e.address, pattern)
                or fnmatch.fnmatch(e.kind, pattern) or (e.group and fnmatch.fnmatch(e.group, pattern))]

    def nearest(self, x: float, y: float, z: float, max_dist: Optional[float] = None) -> Optional[ElementInfo]:
        """Ближайший элемент к точке (x, y, z). max_dist — предел (м); None — без предела."""
        if not self._elements:
            return None
        P = np.array([x, y, z], float)
        d = np.array([np.linalg.norm(P - e.center) for e in self._elements])
        j = int(np.argmin(d))
        if max_dist is not None and d[j] > max_dist:
            return None
        return self._elements[j]

    def close(self):
        """Освободить ресурсы (геометрия — из решётки, кольцо не открывалось; метод — для единообразия)."""
        self._lat = None
