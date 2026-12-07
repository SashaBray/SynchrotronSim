# -*- coding: utf-8 -*-
"""Визуализация машины и пучка по ЯДРУ — для любой машины (БД, конструктор решётки, документ), без STL-моделей
и строк experiments.csv (прежние visualize.py / viz_html.py рисуют установки БД по опыту трекера).

    from synchrotronsim import viz
    sc = viz.Scene(ring)                       # кольцо ring_cpp.CppRing, Machine или lattice.Lattice
    sc.track(states, turns=3)                  # траектории частиц (N, 6) за 3 оборота (у линии — 3 прохода порталов)
    sc.show()                                  # окно pyvista (как прежний модуль: магниты блоками, пучок линиями)
    sc.screenshot("ring.png", view="xy")       # кадр без окна
    sc.to_html("ring.html")                    # самодостаточный HTML (plotly внутри файла): крутить/зумить, наведение
    sc.animate("beam.mp4")                     # анимация по оборотам: .mp4 (H.264, imageio-ffmpeg) или .gif
    viz.Scene(ring, models=ms)                 # 3D-модели элементов (synchrotronsim.models3d): набор, файл набора,
    #                                            "auto" (по умолчанию — справочник БД, если есть) или None (блоки)
    viz.phase_space(before, after, "beam.html")   # пучок до и после: x–px, y–py, x–y, t–δ (наведение — значения)

Геометрия — из описания ядра (`ring.describe()`): рамки входа/выхода каждого элемента, изгибы — дугой по
касательным на входе и выходе. Элемент с назначенной 3D-моделью рисуется ею (в рамке ящика элемента — центр, ось,
поперечная, верх, как у кокпита; растяжение по длине — `length` модели), остальные — блоками по видам. Тяжёлые
сетки прореживаются под бюджет треугольников (`tri_cap` окна, `html_tri_cap` HTML; нужен pyvista). Траектория — состояния `track_elements` на выходе каждого элемента, переведённые
в глобальные координаты рамки выхода (x вдоль u, y вдоль v) — ровно то, что трекает ядро, с возмущениями.
Масштаб отклонений — `scale` (по умолчанию 1: реальные метры; для наглядности малых орбит — 100…1000).
"""
from __future__ import annotations

import io
import math
import os
from typing import Dict, Optional, Sequence

import numpy as np

os.environ.setdefault("SS_SECTOR", "1")       # секторное тело изгибов у Python-эталона (как ядро C++ и response) — до matrix_tracker

KIND_COLORS = {"quad": "#4e79a7", "dipole": "#e15759", "dq": "#f28e2b", "sext": "#59a14f", "oct": "#b07aa1",
               "multipole": "#76b7b2", "kicker": "#9c755f", "corrector": "#9c755f", "monitor": "#bab0ac",
               "marker": "#d0d0d0", "solenoid": "#edc948", "matrix": "#ff9da7", "lens": "#b07aa1", "matter": "#9c755f", "esep": "#86bcb6"}
KIND_SIZE = {"quad": 0.24, "dipole": 0.30, "dq": 0.30, "sext": 0.20, "oct": 0.18, "multipole": 0.18,
             "kicker": 0.14, "corrector": 0.14, "monitor": 0.06, "marker": 0.04, "solenoid": 0.30, "matrix": 0.16, "lens": 0.20, "matter": 0.10, "esep": 0.18}
PARTICLE_COLORS = ("#d62728", "#1f77b4", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf", "#8c564b", "#e377c2")


def as_ring(obj, **kw):
    """Кольцо ядра из CppRing (как есть), Machine или lattice.Lattice (ext-ядро, без излучения)."""
    if hasattr(obj, "track_elements") and hasattr(obj, "describe"):
        return obj
    from .lattice import Lattice
    if isinstance(obj, Lattice):
        obj = obj.machine(int(kw.pop("lattice_id", 990)))
    from .response import make_ring
    return make_ring(obj, nsl=int(kw.pop("nsl", 8)), **kw)


# ---------------------------------------------------------------------------------------------- геометрия
def _arc_points(p0, a0, p1, a1, L, k):
    """k+1 точек дуги длины L, касательной a0 в p0 и a1 в p1 (изгиб любой ориентации); прямая — при θ → 0."""
    c = float(np.clip(np.dot(a0, a1), -1.0, 1.0))
    th = math.acos(c)
    t = np.linspace(0.0, 1.0, k + 1)
    if th < 1e-9 or L <= 0:
        return p0[None, :] + t[:, None] * (p1 - p0)[None, :], np.repeat(a0[None, :], k + 1, 0)
    n = (a1 - c * a0) / math.sin(th)                          # к центру кривизны
    rho = L / th
    ph = t * th
    pts = p0[None, :] + rho * (np.sin(ph)[:, None] * a0[None, :] + (1 - np.cos(ph))[:, None] * n[None, :])
    tan = np.cos(ph)[:, None] * a0[None, :] + np.sin(ph)[:, None] * n[None, :]
    return pts, tan


def _box(p0, p1, u, v, w, h):
    """8 вершин бруска от p0 до p1 сечением w×h (u — ширина, v — высота)."""
    du, dv = 0.5 * w * u, 0.5 * h * v
    return np.array([p0 - du - dv, p0 + du - dv, p0 + du + dv, p0 - du + dv,
                     p1 - du - dv, p1 + du - dv, p1 + du + dv, p1 - du + dv])


_QUADS = ((0, 1, 2, 3), (4, 7, 6, 5), (0, 4, 5, 1), (1, 5, 6, 2), (2, 6, 7, 3), (3, 7, 4, 0))


def element_boxes(D, kinds, min_len=0.02, arc_seg=8, rows=None, sizes=None):
    """{вид: (вершины (m, 3), четырёхугольники (q, 4))} — блоки элементов по описанию ядра D. Изгибы — arc_seg
    брусков по дуге; элементы нулевой длины — тонкие пластины min_len. rows — только эти элементы (None — все);
    sizes — {j: (ширина, высота)} вместо размера вида."""
    out: Dict[str, list] = {}
    n = len(kinds)
    for j in (range(n) if rows is None else rows):
        kind = str(kinds[j] or "multipole")
        P0, A0, U0, V0 = (np.asarray(D["fr_in"][j][q], float) for q in range(4))
        P1, A1 = np.asarray(D["fr_out"][j][0], float), np.asarray(D["fr_out"][j][1], float)
        L = float(D["Leff"][j])
        sw, sh = (sizes or {}).get(j) or (KIND_SIZE.get(kind, 0.18),) * 2
        verts, quads = out.setdefault(kind, ([], []))
        if L < min_len:                                          # тонкий элемент — пластина по оси
            c = 0.5 * (P0 + P1)
            segs = [(c - 0.5 * min_len * A0, c + 0.5 * min_len * A0, U0, V0)]
        else:
            pts, tan = _arc_points(P0, A0, P1, A1, L, arc_seg if bool(D["sector"][j]) else 1)
            segs = []
            for q in range(len(pts) - 1):
                a = tan[q] / np.linalg.norm(tan[q])
                vv = V0 - np.dot(V0, a) * a
                vv = vv / (np.linalg.norm(vv) or 1.0)
                uu = np.cross(vv, a)
                segs.append((pts[q], pts[q + 1], uu, vv))
        for p0, p1, uu, vv in segs:
            base = sum(len(x) for x in verts)
            verts.append(_box(p0, p1, uu, vv, sw, sh))
            quads.extend(tuple(base + i for i in f) for f in _QUADS)
    return {k: (np.vstack(v), np.asarray(qd, int)) for k, (v, qd) in out.items() if v}


def row_frames(D, tilt=None):
    """Описание ядра с рамками входа/выхода в ОПОРНОЙ рамке строк (проектный крен ψ магнита снят: u = c·u′ − s·v′,
    v = s·u′ + c·v′) — в них заданы координаты строк track_elements. Без крена — то же описание."""
    if tilt is None or not np.any(tilt):
        return D
    t = np.asarray(tilt, float)
    out = dict(D)
    for key in ("fr_in", "fr_out"):
        F = np.array(D[key], float, copy=True)
        c, s_ = np.cos(t)[:, None], np.sin(t)[:, None]
        U, V = F[:, 2].copy(), F[:, 3].copy()
        F[:, 2] = c * U - s_ * V
        F[:, 3] = s_ * U + c * V
        out[key] = F
    return out


def global_points(states_rows, D, plane_frame=None):
    """Состояния (…, n_mag[+1], 6) в строках track_elements → глобальные XYZ: строка j — рамка выхода магнита j,
    строка n_mag (если есть) — плоскость конца оборота plane_frame (4, 3)."""
    S = np.asarray(states_rows, float)
    n = len(D["Leff"])
    fr = np.asarray(D["fr_out"], float)                           # (n, 4, 3)
    if S.shape[-2] == n + 1:
        pf = np.asarray(plane_frame if plane_frame is not None else D.get("finish_fr_in", D["plane_fr_in"]), float)
        fr = np.concatenate([fr, pf[None]], 0)
    P, U, V = fr[:, 0], fr[:, 2], fr[:, 3]
    x, y = S[..., 0], S[..., 2]
    return P + x[..., None] * U + y[..., None] * V


# ---------------------------------------------------------------------------------------------- сцена
class Scene:
    """Магниты кольца + траектории частиц. ring — CppRing / Machine / Lattice (см. as_ring)."""

    def __init__(self, ring, scale: float = 1.0, models="auto", tri_cap: int = 3_000_000,
                 html_tri_cap: int = 400_000, **ring_kw):
        from .models3d import as_model_set
        if isinstance(models, os.PathLike) or (isinstance(models, str) and models != "auto"):
            raise TypeError(f"Scene: models — ModelSet, 'auto' или None, а не путь (набор из файла: "
                            f"models3d.ModelSet.load({str(models)!r}))")
        self.ring = as_ring(ring, **ring_kw)
        self.D = self.ring.describe()                         # рамки ящиков (тела элементов, 3D-модели)
        self.Drows = row_frames(self.D, getattr(self.ring, "row_tilt", None))   # рамки строк (траектории)
        self.kinds = [str(k or "") for k in self.ring.kinds]
        self.names = [str(n or "") for n in self.ring.names]
        self.scale = float(scale)
        self.tri_cap, self.html_tri_cap = int(tri_cap), int(html_tri_cap)
        self.models = as_model_set(models, self.ring)
        self.unmatched = []                                    # селекторы набора без элементов в этой машине
        self._assigned = [None] * len(self.kinds)              # модель элемента (None — блок)
        if self.models is not None:
            self._assigned, _, self.unmatched = self.models.resolve(self.ring)
        rows = [j for j, m in enumerate(self._assigned) if m is None]
        self.boxes = element_boxes(self.D, self.kinds, rows=rows)
        self.counts = {k: sum(1 for x in self.kinds if (x or "multipole") == k)     # все элементы по видам
                       for k in {str(x or "multipole") for x in self.kinds}}
        self.box_counts = {k: sum(1 for j in rows if (self.kinds[j] or "multipole") == k) for k in self.boxes}
        self._parts_cache: Dict[int, list] = {}
        self.states: Optional[np.ndarray] = None              # (N, turns, n_mag+1, 6) — выходы элементов
        self.starts: Optional[np.ndarray] = None              # (N, turns, 6) — состояние у старта оборота
        self._turns: Optional[int] = None                     # рисовать обороты 0…_turns−1 (анимация)

    # ---- 3D-модели ----
    def model_table(self):
        """Кто какую модель получил: [{index, name, device, kind, selector, model}] (ModelSet.table)."""
        if self.models is None:
            return []
        return self.models.table(self.ring)

    def model_parts(self, tri_cap: Optional[int] = None):
        """Тела элементов с моделями: [{label, kind, V (n, 3), F (m, 3), color, opacity, count}] — по одной части на
        модель и вид (инстансы склеены). Сетки файлов прорежены под tri_cap треугольников (pyvista)."""
        cap = int(self.tri_cap if tri_cap is None else tri_cap)
        if cap in self._parts_cache:
            return self._parts_cache[cap]
        from .models3d import read_mesh
        groups: Dict[tuple, list] = {}
        arcs: Dict[tuple, list] = {}                            # брусок-примитив на изгибе — дугой (element_boxes)
        for j, m in enumerate(self._assigned):
            if m is None or m.hidden:
                continue
            dst = arcs if (m.shape == "box" and bool(self.D["sector"][j])) else groups
            dst.setdefault((m.key(), self.kinds[j] or "multipole"), [m, []])[1].append(j)
        total = 0                                               # треугольников без прореживания
        for m, rows in groups.values():
            total += (len(read_mesh(m.file)[1]) if m.file else 12) * len(rows)
        red = 1.0 - cap / total if total > cap > 0 else 0.0
        meshes: Dict[str, tuple] = {}
        parts = []
        for (_, kind), (m, rows) in groups.items():
            mesh = None
            if m.file and red > 0:
                if m.file not in meshes:
                    meshes[m.file] = _decimated(read_mesh(m.file), red)
                mesh = meshes[m.file]
            Vs, Fs, base, cache = [], [], 0, {}
            for j in rows:
                L = float(self.D["Leff"][j])
                key = round(L, 9)
                if key not in cache:
                    cache[key] = m.local(L, kind_size=KIND_SIZE.get(kind, 0.18), mesh=mesh)
                V, F = cache[key]
                R = np.stack([np.asarray(self.D["axis"][j], float), np.asarray(self.D["uhat"][j], float),
                              np.asarray(self.D["vhat"][j], float)])
                Vs.append(np.asarray(self.D["center"][j], float) + V @ R)
                Fs.append(F + base)
                base += len(V)
            label = (os.path.basename(m.file) if m.file else m.shape)
            parts.append(dict(label=f"{label} ({kind}) x{len(rows)}", kind=kind, V=np.vstack(Vs), F=np.vstack(Fs),
                              color=m.color or KIND_COLORS.get(kind, "#999999"), opacity=m.opacity, count=len(rows)))
        for (_, kind), (m, rows) in arcs.items():
            for _, (V, Q) in element_boxes(self.D, self.kinds, rows=rows, sizes={j: m.size for j in rows}).items():
                parts.append(dict(label=f"box ({kind}) x{len(rows)}", kind=kind, V=V,
                                  F=np.vstack([Q[:, [0, 1, 2]], Q[:, [0, 2, 3]]]),
                                  color=m.color or KIND_COLORS.get(kind, "#999999"), opacity=m.opacity,
                                  count=len(rows)))
        self._parts_cache[cap] = parts
        return parts

    @staticmethod
    def _model_legend(parts):
        """Подписи легенды моделей: одна на вид («quad x322 (3D)») у первой части вида, остальным — None."""
        tot: Dict[str, int] = {}
        for p in parts:
            tot[p["kind"]] = tot.get(p["kind"], 0) + p["count"]
        seen, out = set(), []
        for p in parts:
            out.append(None if p["kind"] in seen else f"{p['kind']} x{tot[p['kind']]} (3D)")
            seen.add(p["kind"])
        return out

    # ---- пучок ----
    def track(self, states, turns: int = 1, turn0: int = 0) -> "Scene":
        """Протрекать частицы states (N, 6) turns оборотов (у линии — проходов через порталы): на каждом обороте
        состояния на выходе каждого элемента. Потерянная частица — NaN с места потери."""
        st = np.ascontiguousarray(np.atleast_2d(np.asarray(states, float)))
        rows, starts = [], []
        for k in range(int(turns)):
            starts.append(st.copy())
            rows.append(np.asarray(self.ring.track_elements(st, turn0 + k), float))       # (N, n+1, 6)
            st = np.ascontiguousarray(np.asarray(self.ring.track(st, 1, turn0 + k), float))
        self.states = np.stack(rows, 1)
        self.starts = np.stack(starts, 1)
        return self

    @property
    def paths(self):
        """Глобальные XYZ выходов элементов (N, turns, n_mag+1, 3) с масштабом отклонений scale."""
        if self.states is None:
            return None
        sc = self.states.copy()
        sc[..., 0] *= self.scale
        sc[..., 2] *= self.scale
        return global_points(sc, self.Drows)

    def _particle_path(self, p, arc_pts=6, gaps=False):
        """Путь частицы p: старт → (вход, [дуга], выход) каждого элемента → … по оборотам. Вход — выход прошлого
        элемента, продолженный дрейфом по px/py (стык ядра — тот же дрейф); внутри изгиба отклонение
        интерполируется линейно от входа к выходу (только для рисунка). Возврат (XYZ (m, 3), подписи).
        gaps=True — у ОТКРЫТОЙ линии между проходами вставляется точка-разрыв NaN (портал финиш → старт не
        рисуется хордой через всю линию); у кольца разрывов нет."""
        D, k = self.Drows, self.scale
        fin, fout = np.asarray(D["fr_in"], float), np.asarray(D["fr_out"], float)
        s_in, s_out = np.asarray(self.ring.s_in, float), np.asarray(self.ring.s_out, float)
        L = np.asarray(D["Leff"], float)
        sector = np.asarray(D["sector"], bool)
        pl = np.asarray(D["plane_fr_in"], float)
        n = len(L)
        T = self.states.shape[1] if self._turns is None else min(self._turns, self.states.shape[1])
        pts, lab = [], []
        put = lambda fr, x, y: fr[0] + k * x * fr[2] + k * y * fr[3]
        if gaps:
            import ring_analysis as ra
            gaps = bool(ra.is_line(self.ring))
        for t in range(T):
            z0 = self.starts[p, t]
            if not np.all(np.isfinite(z0)):
                break
            if gaps and t:                                      # линия: новый проход — новая ломаная
                pts.append(np.full(3, np.nan)); lab.append((t, "портал", None))
            pts.append(put(pl, z0[0], z0[2])); lab.append((t, "старт", z0))
            prev, s_prev = z0, 0.0
            for j in range(n):
                z = self.states[p, t, j]
                if not np.all(np.isfinite(z)):
                    break
                g = s_in[j] - s_prev
                xe, ye = prev[0] + prev[1] * g, prev[2] + prev[3] * g
                if sector[j] and L[j] > 0:
                    A, _ = _arc_points(fin[j][0], fin[j][1], fout[j][0], fout[j][1], L[j], arc_pts)
                    for q in range(arc_pts + 1):
                        w = q / arc_pts
                        fr = fin[j] if q == 0 else (fout[j] if q == arc_pts else None)
                        if fr is None:                          # рамка на дуге: касательная, v — как у входа
                            a = A[min(q + 1, arc_pts)] - A[q - 1]; a = a / np.linalg.norm(a)
                            v = fin[j][3] - np.dot(fin[j][3], a) * a; v = v / (np.linalg.norm(v) or 1.0)
                            fr = np.array([A[q], a, np.cross(v, a), v])
                        pts.append(put(fr, (1 - w) * xe + w * z[0], (1 - w) * ye + w * z[2]))
                        lab.append((t, self.names[j], z if q == arc_pts else None))
                else:
                    pts.append(put(fin[j], xe, ye)); lab.append((t, self.names[j] + " (вход)", None))
                    pts.append(put(fout[j], z[0], z[2])); lab.append((t, self.names[j], z))
                prev, s_prev = z, s_out[j]
        return (np.asarray(pts, float).reshape(-1, 3), lab)

    def _polylines(self):
        if self.states is None:
            return []
        out = []
        for p in range(self.states.shape[0]):
            P, _ = self._particle_path(p, gaps=True)
            cut = np.flatnonzero(~np.isfinite(P).all(1)) if len(P) else []
            for seg in np.split(P, cut):                        # линия: по ломаной на проход (разрывы NaN)
                seg = seg[np.isfinite(seg).all(1)]
                if len(seg) >= 2:
                    out.append((p, seg))
        return out

    # ---- pyvista ----
    def plotter(self, off_screen: bool = False, window_size=(1400, 900), opacity: float = 0.55,
                beam_width: float = 3.0):
        import pyvista as pv
        pl = pv.Plotter(off_screen=off_screen, window_size=list(window_size))
        pl.set_background("white")
        for kind, (V, Q) in self.boxes.items():
            faces = np.hstack([np.full((len(Q), 1), 4), Q]).ravel()
            pl.add_mesh(pv.PolyData(V, faces), color=KIND_COLORS.get(kind, "#999999"), opacity=opacity,
                        show_edges=False, label=f"{kind} x{self.box_counts.get(kind, 0)}")
        legend = self._model_legend(self.model_parts())
        for part, lab in zip(self.model_parts(), legend):
            faces = np.hstack([np.full((len(part["F"]), 1), 3), part["F"]]).ravel()
            pl.add_mesh(pv.PolyData(part["V"], faces), color=part["color"], show_edges=False,
                        opacity=opacity if part["opacity"] is None else part["opacity"], label=lab)
        named = set()
        for p, pts in self._polylines():
            if len(pts) < 2:
                continue
            line = pv.lines_from_points(pts)
            lab_p = f"P{p}" if p < 8 and p not in named else None       # подпись — у первой ломаной частицы
            pl.add_mesh(line, color=PARTICLE_COLORS[p % len(PARTICLE_COLORS)], line_width=beam_width,
                        label=lab_p)                                    # шрифт VTK без кириллицы
            if lab_p:
                named.add(p)
        pl.add_axes()
        if self.boxes or named or any(lab for lab in legend):   # пустая сцена: легенда без подписей — ошибка pyvista
            pl.add_legend(bcolor="white", size=(0.16, 0.22))
        return pl

    def show(self, **kw):
        """Окно pyvista (интерактивно)."""
        self.plotter(**kw).show()

    def screenshot(self, path: str, view: str = "iso", zoom: float = 1.0, **kw) -> str:
        """Кадр без окна (PNG). view: iso | xy (сверху) | xz | yz."""
        pl = self.plotter(off_screen=True, **kw)
        {"xy": pl.view_xy, "xz": pl.view_xz, "yz": pl.view_yz}.get(view, pl.view_isometric)()
        pl.camera.zoom(zoom)
        pl.screenshot(path)
        pl.close()
        return path

    # ---- анимация ----
    def animate(self, path: str, frame_every: int = 1, fps: int = 4, view: str = "xy", zoom: float = 1.0,
                window_size=(1000, 700)) -> str:
        """Анимация по оборотам: кадр k — путь частиц за обороты 0…k. .gif — Pillow (всегда); .mp4 — через
        imageio-ffmpeg (если установлен; иначе ошибка с подсказкой)."""
        if self.states is None:
            raise ValueError("animate: сначала track(states, turns)")
        from PIL import Image
        T = self.states.shape[1]
        frames = []
        try:
            for k in range(0, T, max(1, int(frame_every))):
                self._turns = k + 1
                pl = self.plotter(off_screen=True, window_size=window_size)
                {"xy": pl.view_xy, "xz": pl.view_xz, "yz": pl.view_yz}.get(view, pl.view_isometric)()
                pl.camera.zoom(zoom)
                pl.add_text(f"turn {k + 1} / {T}", font_size=12, color="black")
                img = pl.screenshot(return_img=True)
                pl.close()
                frames.append(Image.fromarray(np.asarray(img)))
        finally:
            self._turns = None
        return save_frames(frames, path, fps=fps)

    # ---- HTML ----
    def figure(self, opacity: float = 0.5):
        """plotly-фигура: магниты Mesh3d по видам, частицы Scatter3d с подписью элемента и оборота при наведении."""
        import plotly.graph_objects as go
        fig = go.Figure()
        for kind, (V, Q) in self.boxes.items():
            tri = np.vstack([Q[:, [0, 1, 2]], Q[:, [0, 2, 3]]])
            fig.add_trace(go.Mesh3d(x=V[:, 0], y=V[:, 1], z=V[:, 2], i=tri[:, 0], j=tri[:, 1], k=tri[:, 2],
                                    color=KIND_COLORS.get(kind, "#999999"), opacity=opacity,
                                    name=f"{kind} ×{self.box_counts.get(kind, 0)}",
                                    showlegend=True, hoverinfo="name", flatshading=True))
        parts = self.model_parts(self.html_tri_cap)
        for part, lab in zip(parts, self._model_legend(parts)):
            V, F = part["V"], part["F"]
            fig.add_trace(go.Mesh3d(x=V[:, 0], y=V[:, 1], z=V[:, 2], i=F[:, 0], j=F[:, 1], k=F[:, 2],
                                    color=part["color"], opacity=opacity if part["opacity"] is None else part["opacity"],
                                    name=(lab or "").replace(" x", " ×"), legendgroup=f"3d:{part['kind']}",
                                    showlegend=lab is not None, hovertext=part["label"].replace(" x", " ×"),
                                    hoverinfo="text", flatshading=True))
        if self.states is not None:
            for p in range(self.states.shape[0]):
                P, lab = self._particle_path(p, gaps=True)        # NaN-точка рвёт линию plotly между проходами
                txt = [f"оборот {t + 1}, {nm}" + (f"<br>x = {z[0] * 1e3:.4g} мм, px = {z[1] * 1e3:.4g} мрад<br>"
                                                  f"y = {z[2] * 1e3:.4g} мм, py = {z[3] * 1e3:.4g} мрад"
                                                  if z is not None else "") for t, nm, z in lab]
                fig.add_trace(go.Scatter3d(x=P[:, 0], y=P[:, 1], z=P[:, 2], mode="lines+markers",
                                           marker=dict(size=1.5), line=dict(width=3,
                                           color=PARTICLE_COLORS[p % len(PARTICLE_COLORS)]),
                                           name=f"частица {p}", text=txt, hovertemplate="%{text}<extra></extra>"))
        fig.update_layout(scene=dict(aspectmode="data", xaxis_title="X, м", yaxis_title="Y, м", zaxis_title="Z, м"),
                          margin=dict(l=0, r=0, t=30, b=0), legend=dict(itemsizing="constant"),
                          title=f"машина: {len(self.kinds)} элементов" + (
                              f", масштаб отклонений ×{self.scale:g}" if self.scale != 1 else ""))
        return fig

    def to_html(self, path: str, title: str = "SynchrotronSim") -> str:
        """Самодостаточный HTML (plotly внутри файла): передать можно без установок и интернета."""
        fig = self.figure()
        fig.update_layout(title=title)
        fig.write_html(path, include_plotlyjs="inline", full_html=True)
        return path


def _decimated(mesh, reduction: float):
    """Сетка (V, F), прореженная на долю reduction (pyvista decimate); без pyvista — как есть."""
    V, F = mesh
    try:
        import pyvista as pv
    except ImportError:
        return mesh
    m = pv.PolyData(np.asarray(V, float), np.hstack([np.full((len(F), 1), 3), np.asarray(F, int)]).ravel())
    try:
        d = m.decimate(min(0.98, float(reduction)))
    except Exception:
        return mesh
    return np.asarray(d.points, float), np.asarray(d.faces).reshape(-1, 4)[:, 1:].astype(int)


# ---------------------------------------------------------------------------------------------- кадры
def mp4_available() -> bool:
    """Есть ли кодировщик видео (imageio + imageio-ffmpeg со встроенным ffmpeg)."""
    try:
        import imageio.v2                                          # noqa: F401
        import imageio_ffmpeg                                      # noqa: F401
        return True
    except ImportError:
        return False


def video_bytes(frames, fps: float = 4.0, ext: str = ".mp4") -> bytes:
    """Кадры (PIL.Image) → байты видео (H.264 в MP4; кадры дополняются до чётных размеров белым — так требует
    yuv420p; размер кадров выравнивается по первому)."""
    import tempfile
    import imageio.v2 as iio
    from PIL import Image
    W, H = frames[0].size
    W2, H2 = W + (W % 2), H + (H % 2)
    fd, tmp = tempfile.mkstemp(suffix=ext)
    os.close(fd)
    try:
        with iio.get_writer(tmp, fps=float(fps), codec="libx264", quality=8, macro_block_size=2,
                            pixelformat="yuv420p") as w:
            for f in frames:
                im = f.convert("RGB")
                if im.size != (W, H):
                    im = im.resize((W, H))
                if (W2, H2) != (W, H):
                    pad = Image.new("RGB", (W2, H2), (255, 255, 255))
                    pad.paste(im, (0, 0))
                    im = pad
                w.append_data(np.asarray(im))
        with open(tmp, "rb") as fh:
            return fh.read()
    finally:
        try:
            os.remove(tmp)
        except OSError:
            pass


def save_frames(frames, path: str, fps: int = 4) -> str:
    """Кадры (PIL.Image) → .gif (Pillow) или .mp4 (H.264, imageio-ffmpeg)."""
    if not frames:
        raise ValueError("нет кадров")
    ext = os.path.splitext(path)[1].lower()
    if ext == ".gif":
        frames[0].save(path, save_all=True, append_images=frames[1:], duration=int(1000 / max(1, fps)), loop=0)
        return path
    if not mp4_available():
        raise RuntimeError(f"{ext}: нужен imageio-ffmpeg (pip install imageio imageio-ffmpeg); GIF работает без "
                           f"него — сохраните в .gif")
    data = video_bytes(frames, fps, ext)
    with open(path, "wb") as fh:
        fh.write(data)
    return path


def heatmap_frames(frames, extent=None, zlabel: str = "", size=(640, 520)):
    """Массивы тепловых карт (k, ny, nx) → кадры PIL (matplotlib, общая шкала) — для save_frames."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image
    F = np.asarray(frames, float)
    vmax = float(np.nanmax(F)) if np.isfinite(F).any() else 1.0
    out = []
    for k in range(len(F)):
        fig, ax = plt.subplots(figsize=(size[0] / 100, size[1] / 100), dpi=100)
        im = ax.imshow(F[k], origin="lower", extent=extent, vmin=0.0, vmax=vmax, cmap="inferno", aspect="auto")
        fig.colorbar(im, ax=ax, label=zlabel)
        ax.set_title(f"кадр {k + 1} / {len(F)}")
        buf = io.BytesIO()
        fig.savefig(buf, format="png")
        plt.close(fig)
        buf.seek(0)
        out.append(Image.open(buf).convert("RGB"))
    return out


# ---------------------------------------------------------------------------------------------- пучок
def phase_space(before, after=None, path: Optional[str] = None, labels=("до", "после"), max_points: int = 20000):
    """Пучок до и после (N, 6 координат ядра): x–px, y–py, x–y, t–δ. Возврат plotly-фигуры; path — HTML (или
    PNG/SVG, если установлен kaleido). Наведение показывает значения точки; потерянные (NaN) не рисуются."""
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    pairs = ((0, 1, "x, мм", "px, мрад"), (2, 3, "y, мм", "py, мрад"), (0, 2, "x, мм", "y, мм"),
             (4, 5, "t (путь), мм", "δ, 10⁻³"))
    fig = make_subplots(rows=2, cols=2, subplot_titles=[f"{a} — {b}" for _, _, a, b in pairs])
    sets = [(np.asarray(before, float), labels[0], "#7f7f7f")]
    if after is not None:
        sets.append((np.asarray(after, float), labels[1], "#d62728"))
    for Z, name, col in sets:
        Z = Z[np.all(np.isfinite(Z), 1)]
        if len(Z) > max_points:
            Z = Z[np.linspace(0, len(Z) - 1, max_points).astype(int)]
        for q, (i, j, a, b) in enumerate(pairs):
            fig.add_trace(go.Scattergl(x=Z[:, i] * 1e3, y=Z[:, j] * 1e3, mode="markers", name=name,
                                       legendgroup=name, showlegend=(q == 0),
                                       marker=dict(size=3, color=col, opacity=0.6),
                                       hovertemplate=f"{a} = %{{x:.4g}}<br>{b} = %{{y:.4g}}<extra>{name}</extra>"),
                          row=q // 2 + 1, col=q % 2 + 1)
            fig.update_xaxes(title_text=a, row=q // 2 + 1, col=q % 2 + 1)
            fig.update_yaxes(title_text=b, row=q // 2 + 1, col=q % 2 + 1)
    fig.update_layout(height=820, title="пучок: " + " и ".join(s[1] for s in sets), hovermode="closest")
    if path:
        if path.lower().endswith(".html"):
            fig.write_html(path, include_plotlyjs="inline", full_html=True)
        else:
            fig.write_image(path)
    return fig
