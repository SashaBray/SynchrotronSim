# -*- coding: utf-8 -*-
"""Снимок опыта (Snapshot): установка + модель расчёта + доска + пучок — одной папкой, чтобы продолжить опыт с того
же оборота (в другом скрипте, на другом компьютере, позже — на сервере).

    from synchrotronsim import lattice as lt
    snap = lt.Snapshot(facility, model, board, beam)          # beam — BeamState серии (или описание lt.Beam)
    snap.save("workspace/snapshots/example_03")               # папка снимка
    ...
    snap = lt.Snapshot.load("workspace/snapshots/example_03")  # в другом скрипте
    sim = lt.Simulator(snap.facility, snap.model)
    beam, board = sim.run(snap.board, snap.beam, turns=1000)   # дальше — с того же оборота

ПАПКА:
    snapshot.json   оглавление: формат, время записи, заметка, оборот и модельное время, отпечаток установки, файлы
    facility/       паспорт установки (Facility.save: решётка .ssmachine, устройства, экраны, неточности, старт) —
                    или ссылка на уже записанный паспорт (save(…, passport=путь): длинный опыт — один паспорт на
                    много снимков; при чтении отпечаток сверяется)
    model.json      модель расчёта (Model.save)
    board/          доска (Board.save): board.json — документ; parameters.csv, results/*.csv — таблицы для глаз
    beam.npz        состояние пучка (BeamState.save: частицы, оборот, летопись потерь) — или beam.json (описание
                    lt.Beam, если пучок ещё не считали)

Продолжение бит в бит (излучение off и mean): серии до снимка + серии после загрузки ≡ те же серии подряд — время
сигналов модельное, симулятор доводит свежее ядро до доски. Квантовое излучение: шум ядра — от (зерно, номер
запроса), поэтому продолжение — другая, статистически равноценная реализация (как при другой разрезке на серии).
Сигналы на доске — описанием (числа, рампы, waveforms.Wave, отклик SupplyModel); произвольная функция f(t) не
сохраняется (ValueError с подсказкой). Самописец (Recorder) — своя папка прогона, в снимок не входит."""
from __future__ import annotations

import io
import json
import os
import shutil
import time
from typing import Optional

SNAPSHOT_FORMAT = "synchrotronsim.snapshot/1"


class Snapshot:
    """Снимок опыта (см. шапку модуля): Snapshot(facility, model, board, beam=None, note=""); save(папка),
    Snapshot.load(папка) → снимок с полями facility, model, board, beam, note, meta."""

    def __init__(self, facility, model, board, beam=None, note: str = ""):
        from .beam import Beam
        from .board import Board
        from .facility import Facility, Model
        from .simulator import BeamState
        for v, cls, what in ((facility, Facility, "facility"), (model, Model, "model"), (board, Board, "board")):
            if not isinstance(v, cls):
                raise TypeError(f"Snapshot: {what} — {cls.__name__}, а не {type(v).__name__}")
        if board.facility is not facility and board.facility._key() != facility._key():
            raise ValueError("Snapshot: доска другой установки")
        if beam is not None and not isinstance(beam, (BeamState, Beam)):
            raise TypeError(f"Snapshot: beam — BeamState (состояние после серии) или Beam (описание), а не "
                            f"{type(beam).__name__}")
        if isinstance(beam, BeamState) and beam.turn != board.turn:
            raise ValueError(f"Snapshot: пучок на обороте {beam.turn}, а доска — на {board.turn}")
        self.facility, self.model, self.board, self.beam = facility, model, board, beam
        self.note = str(note)
        self.meta: dict = {}

    def __repr__(self):
        b = self.beam
        bs = "без пучка" if b is None else repr(b)
        return (f"Snapshot({self.facility.name!r}: оборот {self.board.turn}, t = {self.board.t:.6g} с; {self.model!r}; "
                f"{bs})")

    # ---- файл
    def save(self, folder: str, passport: Optional[str] = None, overwrite: bool = False) -> str:
        """Снимок в папку folder (см. шапку модуля). passport — путь к уже записанному паспорту этой установки
        (Facility.save): снимок сошлётся на него, а не скопирует; None — паспорт внутри (facility/). Папка непуста —
        ValueError, кроме overwrite=True для прежнего снимка (папки с snapshot.json). Возврат пути к snapshot.json."""
        from .beam import Beam
        from .simulator import facility_fingerprint
        folder = os.fspath(folder)
        if os.path.isdir(folder) and os.listdir(folder):
            if not overwrite:
                raise ValueError(f"Snapshot.save: папка {folder} не пуста (overwrite=True — заменить прежний снимок)")
            if not os.path.isfile(os.path.join(folder, "snapshot.json")):
                raise ValueError(f"Snapshot.save: {folder} — не снимок (нет snapshot.json); чужую папку не очищаю")
            shutil.rmtree(folder)
        os.makedirs(folder, exist_ok=True)
        fp = facility_fingerprint(self.facility)
        if passport is None:
            self.facility.save(os.path.join(folder, "facility"))
            fac_ref = "facility"
        else:
            from .facility import Facility
            pp = os.path.abspath(os.fspath(passport))
            other = Facility.load(pp)
            if facility_fingerprint(other) != fp:
                raise ValueError(f"Snapshot.save: паспорт {pp} — другой установки (отпечаток "
                                 f"{facility_fingerprint(other)}, а у снимка {fp})")
            fac_ref = os.path.relpath(pp, folder) if os.path.splitdrive(pp)[0] == os.path.splitdrive(
                os.path.abspath(folder))[0] else pp
        self.model.save(os.path.join(folder, "model.json"))
        self.board.save(os.path.join(folder, "board"))
        beam_ref = None
        if self.beam is not None:
            if isinstance(self.beam, Beam):
                beam_ref = os.path.basename(self.beam.save(os.path.join(folder, "beam.json")))
            else:
                beam_ref = os.path.basename(self.beam.save(os.path.join(folder, "beam.npz")))
        toc = {"format": SNAPSHOT_FORMAT, "created": time.strftime("%Y-%m-%d %H:%M:%S"), "note": self.note,
               "facility": {"name": self.facility.name, "fingerprint": fp, "passport": fac_ref.replace(os.sep, "/")},
               "turn": int(self.board.turn), "t_s": float(self.board.t), "T0_s": float(self.board.T0),
               "model": "model.json", "board": "board", "beam": beam_ref}
        p = os.path.join(folder, "snapshot.json")
        with io.open(p, "w", encoding="utf-8") as f:
            json.dump(toc, f, ensure_ascii=False, indent=1)
        return p

    @classmethod
    def load(cls, folder: str) -> "Snapshot":
        """Снимок из папки (или её snapshot.json): паспорт установки, модель, доска (к этой установке — сверка
        отпечатка), пучок."""
        from .beam import Beam
        from .board import Board
        from .facility import Facility, Model
        from .simulator import BeamState, facility_fingerprint
        p = os.fspath(folder)
        if os.path.isdir(p):
            p = os.path.join(p, "snapshot.json")
        with io.open(p, encoding="utf-8") as f:
            toc = json.load(f)
        if not str(toc.get("format", "")).startswith("synchrotronsim.snapshot/"):
            raise ValueError(f"{p}: не снимок опыта SynchrotronSim (format synchrotronsim.snapshot/…)")
        base = os.path.dirname(os.path.abspath(p))
        at = lambda r: r if os.path.isabs(r) else os.path.normpath(os.path.join(base, *str(r).split("/")))
        fac = Facility.load(at(toc["facility"]["passport"]))
        if facility_fingerprint(fac) != toc["facility"]["fingerprint"]:
            raise ValueError(f"{p}: паспорт {toc['facility']['passport']} — не та установка (отпечаток изменился)")
        model = Model.load(at(toc["model"]))
        board = Board.load(at(toc["board"]), fac)
        beam = None
        if toc.get("beam"):
            bp = at(toc["beam"])
            beam = Beam.load(bp) if bp.endswith(".json") else BeamState.load(bp)
        snap = cls(fac, model, board, beam, note=toc.get("note", ""))
        snap.meta = toc
        return snap
