# -*- coding: utf-8 -*-
"""Кадр фотонного экрана и запись экранов в прогон — общий слой кокпита и пакетного прогона.

Кадр (`compute_screen`) — то, что показывает окно экрана кокпита: тепловая карта (поток на E₁ или плотность
мощности, Вт/мм²; у экрана диполя — веера по траектории), спектр в точке экрана, зазор и E₁ источника, мощность.
Раньше эти расчёты жили в `client.engine.EngineThread` и в прогон не попадали; теперь их зовут и кокпит (в
фоновом потоке), и запись прогона:
  * пакетный прогон (`synchrotronsim.simulation.Simulation`) — подписка `Watch("screen.<id>", every=N,
    params="quantity=power;res=81;point=0,0")` → рекордер `ScreenVideoRecorder` (control/recorders.py);
  * кокпит (`Runner.record_tick`) — подписка на адрес `screen.<id>` берёт готовые фоновые кадры движка.
В прогоне — артефакт `screen_<id>` (кадры (n, сетка, сетка), шаги, модельное время, зазор, E₁, пик, мощность,
спектры в точке) и анимация `screen_<id>.gif` + видео `screen_<id>.mp4` (при imageio-ffmpeg) — общая шкала цвета
на все кадры, изменения видны.
"""
from __future__ import annotations

import io
import os
import sys
from typing import Any, Dict, List, Optional

import numpy as np

_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def quantity_of(cfg) -> str:
    """Что рисует экран: "power" (мощность, Вт/мм²) или "flux" (поток на E₁, по умолчанию)."""
    return "power" if str((cfg or {}).get("quantity") or "").lower() == "power" else "flux"


def parse_params(params: str) -> Dict[str, Any]:
    """Строка подписки «quantity=power;res=81;point=1.5,0;every=2» → настройки окна экрана."""
    out: Dict[str, Any] = {}
    for tok in str(params or "").split(";"):
        k, _, v = tok.partition("=")
        k, v = k.strip(), v.strip()
        if not k or not v:
            continue
        if k == "res":
            out["res"] = int(v)
        elif k == "point":
            u, _, w = v.partition(",")
            out["point"] = (float(u), float(w or 0.0))
        elif k == "every":
            out["every"] = max(1, int(v))
        elif k == "fps":
            out["fps"] = float(v)
        else:
            out[k] = v
    return out


def _sa():
    und = os.path.join(_ROOT, "undulators")
    if und not in sys.path:
        sys.path.insert(0, und)
    import screen_analysis as sa
    return sa


def _lat(machine, lattice):
    """Машина для screen_analysis: документ, а без него — номер решётки (прежний путь через таблицы)."""
    return machine if machine is not None else int(lattice)


def bend_context(sid: str, machine=None, lattice: int = 26):
    """Контекст экрана, если его источник — ДИПОЛЬ (экраны у линеек SCR_DP…, замороженные mode=bend); иначе None."""
    try:
        sa = _sa()
        lat = _lat(machine, lattice)
        if not str(sid).startswith("SCR_DP") and not any(
                r.get("screen_id") == sid and r.get("lattice_id") == str(int(lattice)) and r.get("mode") == "bend"
                for r in sa._screen_rows(lat)):
            return None
        c = sa.live_context(lat, sid)
        return c if c is not None and c["scr"].get("mode") == "bend" else None
    except Exception:                                      # noqa: BLE001 — нет таблиц: не диполь
        return None


def _spectrum_dict(sp, u=None, v=None, e1=None):
    return {"E_keV": np.asarray(sp["E_keV"], float).tolist(), "flux": np.asarray(sp["flux"], float).tolist(),
            "u_mm": float(sp.get("u_mm", u)), "v_mm": float(sp.get("v_mm", v)),
            "E1": float(sp.get("E1_keV", e1) if e1 is None else e1)}


def compute_bend(sid: str, c: dict, mesh: int, pt, quantity: str, machine=None, lattice: int = 26) -> dict:
    """Экран у диполя — по траектории электрона (точный режим, мягкий край, без стыков вееров): «мощность» —
    Вт/мм², «поток» — на ε_c центрального модуля; спектр в точке — сплошной, с локальной ε_c. Карта статична."""
    try:
        sa = _sa()
        lat = _lat(machine, lattice)
        v = sa.bend_view(lat, sid, mesh, quantity)
        out = {"mesh": mesh, "quantity": quantity, "kind": "bend", "ec": v["ec"], "dev": v["dev"], "D": v["D"],
               "heatmap": np.asarray(v["S"], float).tolist(), "extent": [float(e) for e in v["extent"]]}
        if quantity == "power":
            out.update(peak=v["peak"], total=v["total"], und_W=0.0, bend_W=v["bend_W"], n_bend=v["n_bend"],
                       centroid=[v["cu"], v["cv"]])
        sp = sa.bend_spectrum(lat, sid, float(pt[0]), float(pt[1]))
        out["spectrum"] = {"E_keV": np.asarray(sp["E_keV"], float).tolist(),
                           "flux": np.asarray(sp["flux"], float).tolist(),
                           "u_mm": float(pt[0]), "v_mm": float(pt[1]), "E1": v["ec"]}
        return out
    except Exception as e:                                 # noqa: BLE001 — экран опционален
        return {"error": f"{type(e).__name__}: {e}"}


def compute_power(sid: str, mesh: int, pt, st, machine=None, lattice: int = 26) -> dict:
    """Карта ПЛОТНОСТИ МОЩНОСТИ (Вт/мм², быстрый режим `screen_analysis.live_power_map`) на живых зазорах всех
    ондуляторов + веера соседних диполей. Спектр в точке — как в режиме потока (зазор источника)."""
    try:
        sa = _sa()
        import undulator_sr as sr
        from control.recorders import ScreenRecorder
        gaps = {gid: float(u.gap_mm) for gid, u in (getattr(st, "undulators", None) or {}).items()}
        fp = sa.live_power_map(_lat(machine, lattice), sid, gaps, mesh)
        if fp is None:
            return {"error": f"карта мощности: экран {sid} не построить (источник — не ондулятор решётки {lattice})"}
        rec = ScreenRecorder(params=sid, mesh=mesh, point=pt, machine=machine)
        gap = float(rec._live_gap(st))
        up = rec._und_p()                                  # тип ондулятора-источника (или общая модель)
        out ={"heatmap": np.asarray(fp["S"], float).tolist(), "extent": [float(e) for e in fp["extent"]],
               "mesh": mesh, "quantity": "power", "gap": gap,
               "e1": float(sr.harmonic_energy_keV(1, sr.K_of_B0(sr.B0_of_gap(gap, up), up), 0.0, up)),
               "peak": fp["peak"], "total": fp["total"], "und_W": fp["und_W"], "bend_W": fp["bend_W"],
               "n_bend": fp["n_bend"], "centroid": [fp["cu"], fp["cv"]], "D": fp.get("D")}
        sp = rec.point_spectrum(gap)
        if isinstance(sp, dict):
            out["spectrum"] = _spectrum_dict(sp)
        return out
    except Exception as e:                                 # noqa: BLE001 — экран опционален
        return {"error": f"{type(e).__name__}: {e}"}


def compute_flux(sid: str, mesh: int, pt, st, machine=None) -> dict:
    """Поток на E₁ (интерференционная картина ондулятора, ScreenRecorder) на живом зазоре источника."""
    try:
        from control.recorders import ScreenRecorder
        rec = ScreenRecorder(params=sid, mesh=mesh, point=pt, machine=machine)
        rec.sample(st, 0, None)                            # ScreenRecorder читает только доску (снимок)
        rec.finalize(st, None)
        art = rec.artifact()
        if not art:
            return {"error": "экран не дал артефакта"}
        data = art[1]
        heat = np.asarray(data.get("measured", data.get("ideal_end", [])), float)
        out = {"heatmap": heat.tolist() if heat.size else None,
               "extent": np.asarray(data.get("extent", []), float).tolist(),
               "e1_series": np.asarray(data.get("gap_series", []), float).tolist(),
               "mesh": mesh}
        if "gap_end_mm" in data:
            out["gap"] = float(np.ravel(data["gap_end_mm"])[0])
        if "energy_end_keV" in data:
            out["e1"] = float(np.ravel(data["energy_end_keV"])[0])
        sp = data.get("spectrum")
        if isinstance(sp, dict) and sp.get("E_keV") is not None:
            out["spectrum"] = _spectrum_dict(sp)
        out["quantity"] = "flux"
        return out
    except Exception as e:                                 # noqa: BLE001 — ошибку отдаём окну, не падаем
        return {"error": f"{type(e).__name__}: {e}"}


def compute_screen(sid: str, cfg: Optional[dict], st, machine=None, lattice: int = 26) -> dict:
    """Кадр экрана sid (как окно кокпита): cfg — {res, point, quantity}; st — доска или её снимок
    (`snapshot_inputs`). Экран диполя — веера по траектории; иначе мощность или поток на E₁ ондулятора."""
    cfg = dict(cfg or {})
    mesh = int(cfg.get("res") or 121)
    pt = cfg.get("point") or (0.0, 0.0)
    q = quantity_of(cfg)
    bend = bend_context(sid, machine, lattice)
    if bend is not None:
        return compute_bend(sid, bend, mesh, pt, q, machine, lattice)
    if q == "power":
        return compute_power(sid, mesh, pt, st, machine, lattice)
    return compute_flux(sid, mesh, pt, st, machine)


def snapshot_inputs(state):
    """Снимок доски для расчёта экрана в фоне: живые зазоры ондуляторов и положение фотонного пятна — копии."""
    from types import SimpleNamespace
    obs = {k: np.array(state.observables[k], float, copy=True)
           for k in ("photon.x", "photon.y") if state.observables.get(k) is not None}
    und = {gid: SimpleNamespace(gap_mm=float(u.gap_mm))
           for gid, u in (getattr(state, "undulators", None) or {}).items()}
    return SimpleNamespace(observables=obs, undulators=und)


# ---------------------------------------------------------------------------------------------- запись в прогон
class ScreenFrames:
    """Кадры одного экрана за прогон: тепловые карты, спектры в точке, зазор, E₁, мощность — и их запись в Run
    (артефакт npz + анимация GIF)."""

    def __init__(self, sid: str, cfg: Optional[dict] = None):
        self.sid = str(sid)
        self.cfg = dict(cfg or {})
        self.frames: List[dict] = []

    def add(self, step: int, t: float, val: Optional[dict]) -> bool:
        """Добавить кадр (результат compute_screen); без карты или с ошибкой — не добавляется. Возврат: добавлен."""
        if not isinstance(val, dict) or val.get("error") or val.get("heatmap") is None:
            return False
        heat = np.asarray(val["heatmap"], float)
        if heat.ndim != 2 or not heat.size:
            return False
        sp = val.get("spectrum") or {}
        self.frames.append({"step": int(step), "t": float(t), "I": heat.astype(np.float32),
                            "extent": np.asarray(val.get("extent") or [np.nan] * 4, float)[:4],
                            "gap": float(val.get("gap", np.nan) or np.nan), "e1": float(val.get("e1", val.get("ec", np.nan)) or np.nan),
                            "peak": float(val.get("peak", np.nan) if val.get("peak") is not None else np.nan),
                            "total": float(val.get("total", np.nan) if val.get("total") is not None else np.nan),
                            "quantity": str(val.get("quantity", quantity_of(self.cfg))),
                            "E": np.asarray(sp.get("E_keV", []), float), "F": np.asarray(sp.get("flux", []), float)})
        return True

    def arrays(self) -> Dict[str, np.ndarray]:
        """Массивы для npz: кадры (n, ny, nx), шаги, время, границы, зазор, E₁, пик, мощность, спектры (дополнены NaN)."""
        fr = self.frames
        if not fr:
            return {}
        shape = fr[0]["I"].shape
        same = [f for f in fr if f["I"].shape == shape]
        nE = max((f["E"].size for f in same), default=0)
        pad = lambda a: np.concatenate([a, np.full(nE - a.size, np.nan)]) if a.size < nE else a
        out = {"frames": np.stack([f["I"] for f in same]),
               "step": np.array([f["step"] for f in same], int), "t": np.array([f["t"] for f in same], float),
               "extent": np.stack([f["extent"] for f in same]), "gap_mm": np.array([f["gap"] for f in same]),
               "e1_keV": np.array([f["e1"] for f in same]), "peak": np.array([f["peak"] for f in same]),
               "total_W": np.array([f["total"] for f in same])}
        if nE:
            out["spectrum_E_keV"] = np.stack([pad(f["E"]) for f in same])
            out["spectrum_flux"] = np.stack([pad(f["F"]) for f in same])
        return out

    def gif(self, fps: float = 4.0) -> Optional[bytes]:
        """Анимация кадров (общая шкала цвета) — байты GIF; нет matplotlib/Pillow или кадров — None."""
        imgs = self.images()
        if not imgs:
            return None
        out = io.BytesIO()
        imgs[0].save(out, format="GIF", save_all=True, append_images=imgs[1:], duration=int(1000 / max(fps, 0.1)),
                     loop=0)
        return out.getvalue()

    def mp4(self, fps: float = 4.0) -> Optional[bytes]:
        """Те же кадры видео H.264 (MP4); нет кодировщика (imageio-ffmpeg) или кадров — None."""
        from synchrotronsim.viz import mp4_available, video_bytes
        if not mp4_available():
            return None
        imgs = self.images()
        return video_bytes(imgs, fps) if imgs else None

    def images(self):
        """Кадры анимации (PIL.Image, общая шкала цвета); нет matplotlib/Pillow или кадров — []."""
        if not self.frames:
            return []
        try:
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            from PIL import Image
        except Exception:                                  # noqa: BLE001 — видео опционально
            return []
        q = self.frames[0]["quantity"]
        vmax = max(float(np.nanmax(f["I"])) for f in self.frames) or 1.0
        unit = "Вт/мм²" if q == "power" else "поток на E₁, отн."
        imgs = []
        for f in self.frames:
            fig = Figure(figsize=(5.2, 4.2), dpi=90)
            FigureCanvasAgg(fig)
            ax = fig.add_subplot(111)
            ext = f["extent"] if np.all(np.isfinite(f["extent"])) else None
            im = ax.imshow(np.asarray(f["I"]).T, origin="lower", cmap="inferno", vmin=0.0, vmax=vmax, extent=ext,
                           aspect="auto")                     # карта [u, v] → строки v, столбцы u
            fig.colorbar(im, ax=ax, label=unit)
            ax.set_xlabel("u, мм"); ax.set_ylabel("v, мм")
            bits = [f"шаг {f['step']}", f"t = {f['t'] * 1e3:.3f} мс"]
            if np.isfinite(f.get("turn", np.nan)) and f["turn"] >= 0:
                bits.append(f"оборот {int(f['turn'])}")
            if np.isfinite(f.get("gap", np.nan)):
                bits.append(f"зазор {f['gap']:.2f} мм")
            if np.isfinite(f.get("e1", np.nan)):
                bits.append(f"E₁ {f['e1']:.2f} кэВ")
            if np.isfinite(f.get("peak", np.nan)):
                bits.append(f"пик {f['peak']:.1f}")
            if np.isfinite(f.get("total", np.nan)):
                bits.append(f"всего {f['total']:.0f} Вт")
            ax.set_title(f"{self.sid}: " + ", ".join(bits), fontsize=8)
            fig.tight_layout()
            fig.canvas.draw()
            buf = np.asarray(fig.canvas.buffer_rgba())
            imgs.append(Image.fromarray(buf[..., :3].copy()))
        return imgs

    def write(self, run) -> Optional[str]:
        """Артефакт `screen_<id>` (npz) и анимация `screen_<id>.gif` в прогон run. Возврат пути npz или None."""
        arr = self.arrays()
        if not arr:
            return None
        n = len(arr["step"])
        meta = f"экран {self.sid}: {n} кадр(ов), {self.frames[0]['quantity']}, шаги {arr['step'][0]}…{arr['step'][-1]}"
        rel = run.artifact(f"screen_{self.sid}", arr, meta=meta)
        fps = float(self.cfg.get("fps") or 4.0)
        g = self.gif(fps)
        if g:
            run.attach(f"screen_{self.sid}.gif", g, meta=f"анимация экрана {self.sid} ({n} кадров)")
        try:
            v = self.mp4(fps)
        except Exception as e:                             # noqa: BLE001 — видео опционально, GIF уже есть
            v = None
            run.log(f"экран {self.sid}: MP4 не записан ({type(e).__name__}: {e})")
        if v:
            run.attach(f"screen_{self.sid}.mp4", v, meta=f"видео экрана {self.sid} ({n} кадров, H.264)")
        return rel

    # ---- история из прогона чёрного ящика (lt.Recorder) ------------------------------------------
    @classmethod
    def from_run(cls, run, screen: Optional[str] = None, gap_channel: Optional[str] = None) -> "ScreenFrames":
        """Кадры экрана ИЗ ПРОГОНА чёрного ящика (`lt.Recorder` + `write` в папку, чтение `lt.Recorder.read`):
        канал `screen:<экран>` (value — карты (n, сетка, сетка), extent — границы кадра) и, если он писался,
        `spectrum:<экран>` (x — энергия, value — поток). gap_channel — любой канал с зазором
        (`field:undulator.U06.gap`), тогда он попадёт в подпись кадра. screen=None — взять единственный
        канал screen: в прогоне. Пик и полная мощность кадра считаются из карты и extent."""
        names = run.channels()
        if screen is None:
            cand = [n for n in names if n.startswith("screen:")]
            if len(cand) != 1:
                raise ValueError(f"в прогоне {len(cand)} каналов screen: — укажите экран: "
                                 f"{', '.join(cand) or 'нет'}")
            ch = cand[0]
        else:
            ch = str(screen) if str(screen).startswith("screen:") else f"screen:{screen}"
            if ch not in names:
                raise ValueError(f"в прогоне нет канала {ch} (есть: {', '.join(sorted(names))})")
        c = run.channel(ch)
        I = np.asarray(c["value"], float)
        if I.ndim != 3 or not I.size:
            raise ValueError(f"канал {ch}: кадры карты должны быть (n, сетка, сетка), а не {I.shape}")
        n = len(I)
        ext = np.asarray(c.get("extent", np.full((n, 4), np.nan)), float)
        if ext.ndim != 2 or ext.shape[1] != 4:
            ext = np.full((n, 4), np.nan)
        step = np.asarray(c.get("step", np.arange(n)), float)
        t = np.asarray(c.get("t", np.zeros(n)), float)
        turn = np.asarray(c.get("turn", np.full(n, -1)), float)
        unit = str((run.channels().get(ch) or {}).get("unit", ""))
        q = "power" if "Вт" in unit else "flux"
        sid = ch.split(":", 1)[1]
        sp_E = sp_F = None
        if f"spectrum:{sid}" in names:
            s = run.channel(f"spectrum:{sid}")
            sp_E, sp_F = np.asarray(s["x"], float), np.asarray(s["value"], float)
        gap = np.full(n, np.nan)
        if gap_channel is not None:
            g = np.asarray(run.channel(gap_channel)["value"], float).ravel()
            if g.size == n:
                gap = g
        out = cls(sid, {"quantity": q})
        for k in range(n):
            e = np.asarray(ext[k], float)
            area = (abs(float(e[1] - e[0]) * float(e[3] - e[2])) / max((I.shape[2] - 1) * (I.shape[1] - 1), 1)
                    if np.all(np.isfinite(e)) else np.nan)
            out.frames.append({"step": int(step[k]), "t": float(t[k]), "turn": int(turn[k]),
                               "I": I[k].astype(np.float32), "extent": e[:4], "gap": float(gap[k]),
                               "e1": np.nan,
                               "peak": float(np.nanmax(I[k])) if np.isfinite(I[k]).any() else np.nan,
                               "total": float(np.nansum(I[k]) * area) if np.isfinite(area) else np.nan,
                               "quantity": q,
                               "E": np.asarray(sp_E[k], float) if sp_E is not None else np.asarray([], float),
                               "F": np.asarray(sp_F[k], float) if sp_F is not None else np.asarray([], float)})
        return out

    def save(self, path: str, fps: float = 4.0, png: bool = True, gif: bool = True, mp4: bool = True,
             name: Optional[str] = None) -> dict:
        """История кадров в папку path: `<имя>_0001.png…` (png=True), `<имя>.gif`, `<имя>.mp4` (MP4 — если
        установлен кодировщик imageio-ffmpeg). name — имя без расширения (по умолчанию — имя экрана).
        Возврат {"png": [пути], "gif": путь|None, "mp4": путь|None, "name": имя}."""
        os.makedirs(path, exist_ok=True)
        stem = str(name or self.sid)
        out = {"png": [], "gif": None, "mp4": None, "name": stem}
        imgs = self.images()
        if not imgs:
            return out
        if png:
            for k, im in enumerate(imgs):
                p = os.path.join(path, f"{stem}_{k + 1:04d}.png")
                im.save(p)
                out["png"].append(p)
        if gif:
            data = self.gif(fps)
            if data:
                out["gif"] = os.path.join(path, f"{stem}.gif")
                with open(out["gif"], "wb") as fh:
                    fh.write(data)
        if mp4:
            from synchrotronsim.viz import mp4_available
            if mp4_available():
                data = self.mp4(fps)
                if data:
                    out["mp4"] = os.path.join(path, f"{stem}.mp4")
                    with open(out["mp4"], "wb") as fh:
                        fh.write(data)
        return out


# ---------------------------------------------------------------------------------------------- история спектра
class SpectrumFrames:
    """Кадры одного канала `spectrum:<экран>[@u,v]` за прогон чёрного ящика: поток(E) от серии к серии — и их
    запись в GIF/MP4/PNG. Шкалы энергии и потока общие на всю историю (сравнимы между кадрами), в подписи —
    серия, оборот, время, точка и пик."""

    def __init__(self, channel: str, axes: Optional[dict] = None):
        self.channel = str(channel)
        self.axes = dict(axes or {})
        self.frames: List[dict] = []

    def stem(self, name: Optional[str] = None) -> str:
        """Имя файлов без расширения: name или `спектр`-имя канала (spectrum:<экран>[@u,v] → spectrum_<экран>[_u_v])."""
        if name:
            return str(name)
        tail = self.channel[len("spectrum:"):] if self.channel.startswith("spectrum:") else self.channel
        from synchrotronsim.recording import safe_name
        return "spectrum_" + safe_name(tail)

    @classmethod
    def from_run(cls, run, channel: Optional[str] = None) -> "SpectrumFrames":
        """Кадры спектра ИЗ ПРОГОНА (`lt.Recorder` + `write`, чтение `lt.Recorder.read`): канал
        `spectrum:<экран>[@u,v]` (x — энергия, кэВ; value — поток, ф/с/мрад²/0.1%BW; оси и точка — из axes канала).
        channel — имя канала (можно без префикса `spectrum:`); None — единственный канал spectrum: в прогоне."""
        names = run.channels()
        cand = [n for n in names if n.startswith("spectrum:")]
        if channel is None:
            if len(cand) != 1:
                raise ValueError(f"в прогоне {len(cand)} каналов spectrum: — укажите канал: "
                                 f"{', '.join(cand) or 'нет'}")
            ch = cand[0]
        else:
            ch = str(channel) if str(channel).startswith("spectrum:") else f"spectrum:{channel}"
            if ch not in names:
                raise ValueError(f"в прогоне нет канала {ch} (есть: {', '.join(sorted(names))})")
        c = run.channel(ch)
        E = np.asarray(c.get("x", []), float)
        F = np.asarray(c.get("value", []), float)
        if E.ndim != 2 or F.ndim != 2 or not F.size or E.shape != F.shape:
            raise ValueError(f"канал {ch}: кадры спектра должны быть (n, nE) одного размера, "
                             f"а не x {E.shape}, value {F.shape}")
        n = len(F)
        step = np.asarray(c.get("step", np.arange(n)), float)
        t = np.asarray(c.get("t", np.zeros(n)), float)
        turn = np.asarray(c.get("turn", np.full(n, -1)), float)
        out = cls(ch, (names.get(ch) or {}).get("axes") or {})
        for k in range(n):
            out.frames.append({"step": int(step[k]), "t": float(t[k]), "turn": int(turn[k]),
                               "E": E[k], "F": F[k]})
        return out

    def gif(self, fps: float = 4.0) -> Optional[bytes]:
        """Анимация кадров (общие шкалы E и потока) — байты GIF; нет matplotlib/Pillow или кадров — None."""
        imgs = self.images()
        if not imgs:
            return None
        out = io.BytesIO()
        imgs[0].save(out, format="GIF", save_all=True, append_images=imgs[1:], duration=int(1000 / max(fps, 0.1)),
                     loop=0)
        return out.getvalue()

    def mp4(self, fps: float = 4.0) -> Optional[bytes]:
        """Те же кадры видео H.264 (MP4); нет кодировщика (imageio-ffmpeg) или кадров — None."""
        from synchrotronsim.viz import mp4_available, video_bytes
        if not mp4_available():
            return None
        imgs = self.images()
        return video_bytes(imgs, fps) if imgs else None

    def images(self):
        """Кадры анимации (PIL.Image, общие шкалы); нет matplotlib/Pillow или кадров — []."""
        if not self.frames:
            return []
        try:
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            from PIL import Image
        except Exception:                                  # noqa: BLE001 — анимация опционально
            return []
        E_all = np.concatenate([np.asarray(f["E"], float).ravel() for f in self.frames])
        F_all = np.concatenate([np.asarray(f["F"], float).ravel() for f in self.frames])
        e_ok = np.isfinite(E_all)
        xmin, xmax = (float(E_all[e_ok].min()), float(E_all[e_ok].max())) if e_ok.any() else (0.0, 1.0)
        if xmax <= xmin:
            xmax = xmin + 1.0
        ymax = float(np.nanmax(F_all[np.isfinite(F_all)])) if np.isfinite(F_all).any() else 1.0
        if not np.isfinite(ymax) or ymax <= 0.0:
            ymax = 1.0
        unit = str(self.axes.get("y") or "ф/с/мрад²/0.1%BW")
        xlab = str(self.axes.get("x") or "E, кэВ")
        pt = self.axes.get("point_mm")
        imgs = []
        for f in self.frames:
            E = np.asarray(f["E"], float)
            F = np.asarray(f["F"], float)
            ok = np.isfinite(E) & np.isfinite(F)
            fig = Figure(figsize=(5.8, 4.0), dpi=90)
            FigureCanvasAgg(fig)
            ax = fig.add_subplot(111)
            if ok.any():
                ax.plot(E[ok], F[ok], lw=1.0)
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(0.0, ymax * 1.08)
            ax.set_xlabel(xlab)
            ax.set_ylabel(unit)
            ax.grid(alpha=0.3)
            bits = [f"шаг {f['step']}", f"t = {f['t'] * 1e3:.3f} мс"]
            if np.isfinite(f.get("turn", np.nan)) and f["turn"] >= 0:
                bits.append(f"оборот {int(f['turn'])}")
            tail = self.channel.split(":", 1)[1] if self.channel.startswith("spectrum:") else self.channel
            title = f"{tail} — " + ", ".join(bits)
            bits2 = []
            if pt is not None and len(pt) >= 2:
                bits2.append(f"точка ({float(pt[0]):.2f}, {float(pt[1]):.2f}) мм")
            if ok.any():
                Fm = np.where(ok, F, -np.inf)
                j = int(np.argmax(Fm))
                bits2.append(f"пик {F[j]:.3g} на {E[j]:.2f} кэВ")
            if bits2:
                title += "\n" + ", ".join(bits2)
            ax.set_title(title, fontsize=8)
            fig.tight_layout()
            fig.canvas.draw()
            buf = np.asarray(fig.canvas.buffer_rgba())
            imgs.append(Image.fromarray(buf[..., :3].copy()))
        return imgs

    def save(self, path: str, fps: float = 4.0, png: bool = True, gif: bool = True, mp4: bool = True,
             name: Optional[str] = None) -> dict:
        """История спектра в папку path: `<имя>_0001.png…` (png=True), `<имя>.gif`, `<имя>.mp4` (MP4 — если
        установлен кодировщик imageio-ffmpeg). name — имя без расширения (по умолчанию `spectrum_<канал>`).
        Возврат {"png": [пути], "gif": путь|None, "mp4": путь|None, "name": имя}."""
        os.makedirs(path, exist_ok=True)
        stem = self.stem(name)
        out = {"png": [], "gif": None, "mp4": None, "name": stem}
        imgs = self.images()
        if not imgs:
            return out
        if png:
            for k, im in enumerate(imgs):
                p = os.path.join(path, f"{stem}_{k + 1:04d}.png")
                im.save(p)
                out["png"].append(p)
        if gif:
            data = self.gif(fps)
            if data:
                out["gif"] = os.path.join(path, f"{stem}.gif")
                with open(out["gif"], "wb") as fh:
                    fh.write(data)
        if mp4:
            from synchrotronsim.viz import mp4_available
            if mp4_available():
                data = self.mp4(fps)
                if data:
                    out["mp4"] = os.path.join(path, f"{stem}.mp4")
                    with open(out["mp4"], "wb") as fh:
                        fh.write(data)
        return out
