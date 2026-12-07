# -*- coding: utf-8 -*-
"""JSON-API симулятора: машину и управляющие воздействия готовит ЛЮБАЯ среда (MATLAB, Julia, C#, curl), SynchrotronSim
считает систему в заданном состоянии и возвращает результаты. Логика контуров — на стороне SynchrotronSim
(Python); внешний клиент задаёт уже готовые воздействия и забирает отклик.

    py -3.14 ss_server.py sim --port 8703                                   # этот компьютер (без токена)
    py -3.14 ss_server.py sim --host 0.0.0.0 --port 8703 --token-file lab.token   # в сети — только с токеном

HTTP: GET /v1/ping — служба и протокол; POST /v1/call — тело JSON {"op": …, <параметры>} → {"ok": true,
"result": …} | {"ok": false, "error": имя, "message": текст}. Токен — заголовок Authorization: Bearer <токен>.
Массивы — synchrotronsim.jsonwire: на входе вложенные списки или {"$nd": [dtype, форма, base64]}; на выходе
по умолчанию base64 ("arrays": "list" в запросе — вложенные списки, null вместо NaN). Порядок — C (строки).

Операции (session — номер сеанса из open; сеанс = кольцо ядра в памяти сервера):
  open      машина → сеанс. Источник — один из: lattice_id (решётка хранилища/БД) | lte (текст .lte) [+ line_name —
            имя линии файла (то же — line строкой); по умолчанию RING/…/последняя] | elements: [{type, name, L, k1,
            angle, …}] (конструктор synchrotronsim.lattice: drift, bend, quad, sext, oct, multipole, kicker, monitor,
            marker, cavity). У lte и elements — паспорт: energy_mev, superperiods, rf_passport: [МВ, кратность]
            (то же — rf списком; ВЧ в ядре он НЕ включает — для этого rf: true вместе с rf_passport).
            Параметры ядра: nsl, order, radiation (off|mean|quantum), rf (true — ВЧ паспорта), line (true/false —
            открытая линия с порталами; по умолчанию по геометрии), twiss0, orbit0 (вход пучка линии); particle —
            частица пучка (имя «proton», «e+», … или {name, mass_mev, charge}; по умолчанию — из паспорта, электрон).
            → session, n_elements, names, kinds, s_in, s_out, length, line, fingerprint, particle
  set       values: {адрес ручки: значение | массив} — воздействия (element.<сел>.<атр>, rf.freq, …; как
            synchrotronsim.knobs); живут до reset. → текущие значения
  get       knobs: [адреса] → значения
  reset     снять все воздействия сеанса
  track     particles (N×6: x, px, y, py, t, δ), turns, mode: final | turns (у старта, N×(turns+1)×6) |
            elements (выход каждого элемента за один оборот, N×(n+1)×6) | bpm (BPM, N×turns×nBPM×6) | loss (потери)
  observe   observables: [адреса synchrotronsim.response: optics.nux, orbit.x, rad.ex0, obs.ebpm.x, …] → значения
  twiss     функции Твисса в строках элементов (у линии — от twiss0) + s, имена
  matrix    матрица оборота/линии 6×6 вокруг орбиты (elements=true — до выхода каждого элемента)
  response  knobs, observables[, method] → matrix, rows, cols
  close     закрыть сеанс;  sessions — список сеансов
"""
from __future__ import annotations

import hmac
import itertools
import json
import os
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any, Dict, Optional

import numpy as np

os.environ.setdefault("SS_SECTOR", "1")

from . import jsonwire as jw

PROTOCOL = "synchrotronsim.json/1"
OPS = ("open", "set", "get", "reset", "track", "observe", "twiss", "matrix", "response", "close", "sessions")


class ApiError(ValueError):
    pass


# ---------------------------------------------------------------------------------------------- сеансы
class Session:
    def __init__(self, sid: int, ring, label: str):
        self.sid, self.ring, self.label = sid, ring, label
        self.knobs: Dict[str, Any] = {}
        self.lock = threading.Lock()
        self.created = self.used = time.time()


def _elements(spec):
    from . import lattice as lt
    fac = {"drift": lt.Drift, "bend": lt.Bend, "sbend": lt.Bend, "quad": lt.Quad, "quadrupole": lt.Quad,
           "sext": lt.Sext, "sextupole": lt.Sext, "oct": lt.Oct, "octupole": lt.Oct, "multipole": lt.Multipole,
           "kicker": lt.Kicker, "monitor": lt.Monitor, "bpm": lt.Monitor, "marker": lt.Marker, "cavity": lt.Cavity}
    out = []
    for i, e in enumerate(spec):
        e = dict(e)
        typ = str(e.pop("type", "")).lower()
        if typ not in fac:
            raise ApiError(f"элемент {i}: тип {typ!r}, допустимы {sorted(fac)}")
        if typ == "drift":
            out.append(lt.Drift(float(e.get("L", 0.0)), e.get("name", "D")))
            continue
        name = e.pop("name", f"E{i}")
        for k in ("knl", "ksl"):                                   # мультиполи: {"порядок": сила}
            if isinstance(e.get(k), dict):
                e[k] = {int(n): float(v) for n, v in e[k].items()}
        out.append(fac[typ](name, **e))
    return out


def _particle(p):
    """Частица запроса: имя («proton», «e+», …) или {name, mass_mev, charge[, anomaly, spin]}; None — электрон."""
    if p is None:
        return None
    from . import particles as _pt
    try:
        return _pt.get(p)
    except (ValueError, KeyError, TypeError) as e:
        raise ApiError(f"open: частица {p!r}: {e}")


def _machine(req):
    from . import lattice as lt
    n_src = sum(k in req for k in ("lattice_id", "lte", "elements"))
    if n_src != 1:
        raise ApiError("open: задайте ровно один источник машины — lattice_id | lte | elements")
    if "lattice_id" in req:
        from .store import open_store
        m = open_store().machine(int(req["lattice_id"]))
        if req.get("particle") is not None:                       # частица поверх паспорта решётки
            from .model import with_particle
            m = with_particle(m, _particle(req["particle"]))
        return m
    rf = req.get("rf_passport") or (req.get("rf") if isinstance(req.get("rf"), list) else None)
    kw = dict(energy_mev=float(req.get("energy_mev", 6000.0)), rf=tuple(rf) if rf else None,
              superperiods=int(req.get("superperiods", 1)), particle=_particle(req.get("particle")))
    if "lte" in req:
        import tempfile
        with tempfile.NamedTemporaryFile("w", suffix=".lte", delete=False, encoding="utf-8") as f:
            f.write(str(req["lte"]))
            path = f.name
        line_name = req.get("line_name") or (req["line"] if isinstance(req.get("line"), str) else None)
        try:                                                       # line строкой — ИМЯ линии .lte (не «открытая линия»)
            lat = lt._from_lte(path, line=line_name, name=req.get("name", "json"), **kw)
        finally:
            os.unlink(path)
    else:
        if isinstance(req.get("line"), str):
            raise ApiError("open: line — true/false (открытая линия); имя линии есть только у источника lte")
        lat = lt.Lattice(req.get("name", "json"), _elements(req["elements"]), **kw)
    if req.get("line") is not None and not isinstance(req["line"], str):
        lat.line = bool(req["line"])
    return lat.machine(int(req.get("as_lattice_id", 990)))


class SimService:
    """Сеансы и операции (без HTTP — удобно и для тестов)."""

    def __init__(self, max_sessions: int = 32):
        self.sessions: Dict[int, Session] = {}
        self._ids = itertools.count(1)
        self._lock = threading.Lock()
        self.max_sessions = int(max_sessions)

    def _get(self, req) -> Session:
        try:
            s = self.sessions[int(req["session"])]
        except (KeyError, TypeError, ValueError):
            raise ApiError(f"нет сеанса {req.get('session')!r} (open)")
        s.used = time.time()
        return s

    def call(self, req: Dict[str, Any]) -> Any:
        op = req.get("op")
        if op not in OPS:
            raise ApiError(f"неизвестная операция {op!r}; есть {', '.join(OPS)}")
        if op == "open":
            return self.op_open(req)
        if op == "sessions":
            return [{"session": s.sid, "label": s.label, "knobs": sorted(s.knobs), "idle_s": time.time() - s.used}
                    for s in self.sessions.values()]
        s = self._get(req)
        with s.lock:
            return getattr(self, "op_" + op)(s, req)

    # ---- операции ----
    def op_open(self, req):
        import ring_cpp
        from .machines import info_of
        m = _machine(req)
        inf = info_of(m)
        rf = req.get("rf")
        rfd = dict(volt_mv=inf["rf"][0], harmonic=inf["rf"][1]) if rf is True else (dict(rf) if isinstance(rf, dict)
                                                                                     else None)
        ring = ring_cpp.CppRing(machine=m, design_mev=float(inf["energy_mev"]), nsl=int(req.get("nsl", 8)),
                                order=int(req.get("order", 4)), radiation=str(req.get("radiation", "off")), rf=rfd,
                                backend="ext", twiss0=req.get("twiss0"),
                                orbit0=None if req.get("orbit0") is None else jw.array(req["orbit0"]))
        with self._lock:
            if len(self.sessions) >= self.max_sessions:
                old = min(self.sessions.values(), key=lambda x: x.used)
                self._close(old)
            sid = next(self._ids)
            self.sessions[sid] = Session(sid, ring, inf["label"])
        import ring_analysis as ra
        return dict(session=sid, n_elements=int(ring.n_mag), names=list(ring.names), kinds=list(ring.kinds),
                    s_in=np.asarray(ring.s_in, float), s_out=np.asarray(ring.s_out, float),
                    length=float(ring.circumference), line=bool(ra.is_line(ring)), fingerprint=m.fingerprint,
                    label=inf["label"], energy_mev=float(inf["energy_mev"]), particle=ring.particle.as_dict())

    def op_set(self, s, req):
        vals = req.get("values") or {}
        if not isinstance(vals, dict) or not vals:
            raise ApiError("set: values — {адрес: значение}")
        todo = []                                                     # сначала разобрать ВСЕ адреса и значения —
        for addr, v in vals.items():                                  # ошибка в одном не оставит применённым другое
            k = s.knobs.get(addr)
            todo.append((addr, k if k is not None else s.ring.knob(addr),
                         jw.array(v) if isinstance(v, (list, np.ndarray)) else float(v)))
        out, done = {}, []
        try:
            for addr, k, v in todo:
                old = np.array(k.get(), float)
                k.set(v)
                done.append((k, old))
                s.knobs.setdefault(addr, k)
                out[addr] = np.asarray(k.get(), float)
        except Exception:
            for k, old in reversed(done):                             # отказ посреди набора — вернуть уже поставленное
                k.set(old)
            raise
        return out

    def op_get(self, s, req):
        out = {}
        for addr in req.get("knobs") or []:
            k = s.knobs.get(addr) or s.ring.knob(addr)
            out[addr] = np.asarray(k.get(), float)
        return out

    def op_reset(self, s, req):
        for k in reversed(list(s.knobs.values())):                    # ручки вне apply_perturb (ВЧ: rf.freq, rf.volt,
            k.reset()                                                 # rf.phase…) — к значениям до первого set
        s.ring.apply_perturb()
        s.knobs.clear()
        return True

    def op_track(self, s, req):
        P = np.ascontiguousarray(jw.array(req["particles"], ndim=2, name="particles"))
        if P.shape[1] != 6:
            raise ApiError("particles: N×6 (x, px, y, py, t, δ)")
        turns = int(req.get("turns", 1))
        turn0 = int(req.get("turn0", 0))
        mode = str(req.get("mode", "final"))
        r = s.ring
        if mode == "final":
            return np.asarray(r.track(P, turns, turn0), float)
        if mode == "turns":
            return np.asarray(r.track_tbt(P, turns, req.get("limit"), turn0), float)
        if mode == "elements":
            return np.asarray(r.track_elements(P, turn0), float)
        if mode == "bpm":
            rows = [j for j, k in enumerate(r.kinds) if k == "monitor"] if req.get("rows") is None else \
                [int(j) for j in req["rows"]]
            return dict(rows=np.asarray(rows, int), names=[r.names[j] for j in rows],
                        states=np.asarray(r.track_bpm(P, turns, rows, turn0), float))
        if mode == "loss":
            d = r.track_loss(P, turns, req.get("limit"), turn0)
            return {k: np.asarray(v) for k, v in d.items()}
        raise ApiError("track: mode — final | turns | elements | bpm | loss")

    def op_observe(self, s, req):
        from . import match
        obs = req.get("observables") or []
        if not obs:
            raise ApiError("observe: observables — список адресов")
        return match.values(s.ring, obs)

    def op_twiss(self, s, req):
        import ring_analysis as ra
        tw = ra.twiss(s.ring, twiss0=req.get("twiss0"))
        keys = ("betax", "betay", "alphax", "alphay", "psix", "psiy", "etax", "etaxp", "etay", "etayp")
        out = {k: np.asarray(tw[k], float) for k in keys}
        out.update(nux=float(tw["nux"]), nuy=float(tw["nuy"]), s=np.append(np.asarray(s.ring.s_out, float),
                                                                           float(s.ring.circumference)),
                   names=list(s.ring.names) + ["конец"])
        return out

    def op_matrix(self, s, req):
        import ring_analysis as ra
        z0 = ra.closed_orbit(s.ring)
        _, R, orb = ra.transfer_matrices(s.ring, orbit=z0)
        if req.get("elements"):
            return dict(R=R, orbit=np.asarray(orb, float))
        return dict(R=R[-1], orbit0=np.asarray(z0, float))

    def op_response(self, s, req):
        from .response import response
        R = response(s.ring, req.get("knobs") or [], req.get("observables") or [],
                     method=str(req.get("method", "central")))
        return dict(matrix=np.asarray(R.matrix, float), rows=list(R.rows), cols=list(R.cols),
                    col_units=list(R.col_units))

    def _close(self, s):
        try:
            s.ring.close()
        finally:
            self.sessions.pop(s.sid, None)

    def op_close(self, s, req):
        with self._lock:
            self._close(s)
        return True


# ---------------------------------------------------------------------------------------------- HTTP
class _Handler(BaseHTTPRequestHandler):
    server_version = "SynchrotronSimJSON/1"

    def log_message(self, fmt, *args):
        fn = getattr(self.server, "log_fn", None)
        if fn:
            fn(f"{self.address_string()} {fmt % args}")

    def _send(self, code, obj, arrays="b64"):
        body = jw.dumps(obj, arrays)
        self.send_response(code)
        self.send_header("Content-Type", jw.CONTENT_TYPE + "; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _authorized(self):
        tok = self.server.token
        if not tok:
            return True
        got = self.headers.get("Authorization", "")
        return got.startswith("Bearer ") and hmac.compare_digest(got[7:].strip(), tok)

    def do_GET(self):
        if self.path.rstrip("/") == "/v1/ping":
            from .remote import server_info
            return self._send(200, dict(server_info("sim"), protocol=PROTOCOL, ops=list(OPS)))
        self._send(404, {"ok": False, "error": "NotFound", "message": self.path})

    def do_POST(self):
        if self.path.rstrip("/") != "/v1/call":
            return self._send(404, {"ok": False, "error": "NotFound", "message": self.path})
        if not self._authorized():
            return self._send(401, {"ok": False, "error": "AuthError", "message": "нет доступа (токен)"})
        arrays = "b64"
        try:
            n = max(0, int(self.headers.get("Content-Length", "0")))   # отрицательная длина — не читать до конца потока
            req = jw.loads(self.rfile.read(n))
            if not isinstance(req, dict):
                raise ApiError("тело — JSON-объект {\"op\": …}")
            arrays = str(req.get("arrays", "b64"))
            out = {"ok": True, "result": self.server.service.call(req)}
        except Exception as e:                                         # noqa: BLE001 — ошибку отдаём клиенту
            out = {"ok": False, "error": type(e).__name__, "message": str(e)}
        try:
            self._send(200, out, arrays if arrays in ("b64", "list") else "b64")
        except Exception as e:                                         # noqa: BLE001
            self._send(200, {"ok": False, "error": type(e).__name__, "message": f"ответ: {e}"})


class SimServer(ThreadingHTTPServer):
    daemon_threads = True

    def __init__(self, host="127.0.0.1", port=8703, token: Optional[str] = None, log_fn=None, max_sessions=32):
        from .remote import _loopback
        if not token and not _loopback(host):
            raise ValueError(f"сервер симуляции на {host} без токена — откажусь: в сети нужен токен (--token-file)")
        super().__init__((host, int(port)), _Handler)
        self.token, self.log_fn = token or "", log_fn
        self.service = SimService(max_sessions=max_sessions)

    @property
    def url(self):
        h, p = self.server_address[:2]
        return f"http://{h}:{p}"

    def start(self):
        threading.Thread(target=self.serve_forever, name="sim-server", daemon=True).start()
        return self

    def close(self):
        for s in list(self.service.sessions.values()):
            self.service._close(s)
        self.shutdown()
        self.server_close()


def call(url: str, op: str, token: Optional[str] = None, timeout: float = 600.0, arrays: str = "b64", **params):
    """Клиент на Python (для проверки и примеров): POST /v1/call → result (или ApiError)."""
    import urllib.request
    body = jw.dumps(dict(op=op, arrays=arrays, **params))
    rq = urllib.request.Request(url.rstrip("/") + "/v1/call", data=body, method="POST",
                                headers={"Content-Type": jw.CONTENT_TYPE})
    if token:
        rq.add_header("Authorization", "Bearer " + token)
    with urllib.request.urlopen(rq, timeout=timeout) as f:
        out = jw.loads(f.read())
    if not out.get("ok"):
        raise ApiError(f"{out.get('error')}: {out.get('message')}")
    return out["result"]
