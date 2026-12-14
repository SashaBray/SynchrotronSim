# -*- coding: utf-8 -*-
"""История тепловой карты экрана из прогона чёрного ящика → картинки, GIF, видео.

    py -3.14 screen_history.py workspace/runs/settle_A                       # экран — единственный в прогоне
    py -3.14 screen_history.py workspace/runs/settle_A --screen SCR_A_U06 --out workspace/results/settle_A
    py -3.14 screen_history.py workspace/runs/settle_A --list                # какие каналы есть в прогоне

ОТКУДА БЕРЁТСЯ ИСТОРИЯ. Пишет её чёрный ящик (`lt.Recorder`): после каждой серии `rec.write(board)` кладёт
кадр в папку прогона — канал `screen:<экран>` (тепловые карты, серии × сетка × сетка, и границы кадра) и, если
заказан, `spectrum:<экран>` (спектр в точке). Что писать и с какой сеткой — задаётся в опыте:

    rec = lt.Recorder(["screen:SCR_A_U06", "spectrum:SCR_A_U06"], path="workspace/runs/settle_A",
                      screen=dict(mesh=31, beam=True))
    rec.attach(board)
    for ...:
        state, board = sim.run(board, state, turns=150)
        rec.write(board)                       # кадр карты этой серии
    rec.close()

ЧТО ДЕЛАЕТ КОМАНДА. Собирает кадры из записанного канала (`control.screens.ScreenFrames.from_run`) — общая
шкала цвета на всю историю, в подписи серия, оборот, время, пик и полная мощность — и раскладывает их в папку:

    --out ПАПКА   куда писать (по умолчанию <папка прогона>/history)
    --fps ЧИСЛО   кадров в секунду анимации (по умолчанию 2)
    --no-png      не писать отдельные PNG (по умолчанию пишутся: frame_0001.png, …)
    --no-gif      не писать GIF
    --no-mp4      не писать MP4 (по умолчанию пишется, если установлен кодировщик)
    --screen ИМЯ  какой экран (без него — единственный канал screen: в прогоне)
    --gap КАНАЛ   канал с зазором для подписи кадра, напр. field:undulator.U06.gap
    --list        показать каналы прогона и выйти

MP4 требует imageio + imageio-ffmpeg (`pip install imageio imageio-ffmpeg`); PNG и GIF работают без них.
Спектры в кадры этой командой не рисуются — они лежат в прогоне отдельным каналом (см. --list).
"""
import argparse
import os
import sys

import numpy as np


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="история тепловых карт экрана из прогона чёрного ящика → PNG / GIF / MP4")
    ap.add_argument("run", help="папка прогона (workspace/runs/<имя>)")
    ap.add_argument("--screen", default=None, help="экран (без него — единственный канал screen: в прогоне)")
    ap.add_argument("--out", default=None, help="папка или файл .gif/.mp4 (по умолчанию — папка прогона)")
    ap.add_argument("--name", default=None, help="имя без расширения (по умолчанию screen_<экран>)")
    ap.add_argument("--fps", type=float, default=2.0, help="кадров в секунду анимации (по умолчанию 2)")
    ap.add_argument("--gap", default=None, help="канал с зазором для подписи, напр. field:undulator.U06.gap")
    ap.add_argument("--no-png", action="store_true", help="не писать отдельные PNG")
    ap.add_argument("--no-gif", action="store_true", help="не писать GIF")
    ap.add_argument("--no-mp4", action="store_true", help="не писать MP4")
    ap.add_argument("--list", action="store_true", help="показать каналы прогона и выйти")
    a = ap.parse_args(argv)

    from synchrotronsim import lattice as lt
    from synchrotronsim.viz import mp4_available
    from control.screens import ScreenFrames

    if not os.path.isdir(a.run):
        print(f"нет папки прогона: {a.run}", file=sys.stderr)
        return 2
    run = lt.Recorder.read(a.run)
    channels = run.channels()

    if a.list:
        print(f"прогон: {os.path.abspath(a.run)}  (каналов {len(channels)})")
        for name in sorted(channels):
            info = channels[name] or {}
            print(f"  {name:34s} {str(info.get('kind', '?')):10s} {str(info.get('unit', '')):9s} "
                  f"отсчётов {info.get('n', 0)}")
        return 0

    # Вся работа — одним вызовом библиотеки (путь и имя — там же); таблица кадров рисуется по тем же данным.
    written = run.screen_video(screen=a.screen, path=a.out, name=a.name, fps=a.fps, png=not a.no_png,
                              gif=not a.no_gif, mp4=not a.no_mp4, gap_channel=a.gap)
    frames = ScreenFrames.from_run(run, screen=written["screen"], gap_channel=a.gap)
    if not frames.frames:
        print("в прогоне нет кадров экрана (канал screen:<экран> пуст)", file=sys.stderr)
        return 1
    unit = "Вт/мм²" if frames.frames[0]["quantity"] == "power" else "поток на E₁"
    print(f"прогон: {os.path.abspath(a.run)}")
    print(f"экран:  {frames.sid} — кадров {len(frames.frames)}, {unit}")
    for k, f in enumerate(frames.frames, 1):
        peak = f"{f['peak']:8.2f}" if np.isfinite(f["peak"]) else "       —"
        total = f"{f['total']:8.1f}" if np.isfinite(f["total"]) else "       —"
        print(f"  кадр {k}: серия {f['step']}, оборот {f['turn']:5d}, t = {f['t'] * 1e3:7.3f} мс, "
              f"пик {peak} {unit}, всего {total} Вт")

    print(f"папка:  {written['dir']}")
    print(f"  имя: {written['name']}")
    print(f"  PNG: {len(written['png'])}" + (f" ({os.path.basename(written['png'][0])} … "
                                             f"{os.path.basename(written['png'][-1])})" if written["png"] else ""))
    print(f"  GIF: {written['gif'] or '—'}")
    if a.no_mp4:
        print("  MP4: отключён (--no-mp4)")
    elif written["mp4"]:
        print(f"  MP4: {written['mp4']}")
    elif not mp4_available():
        print("  MP4: нет кодировщика — pip install imageio imageio-ffmpeg (GIF записан и без него)")
    else:
        print("  MP4: не записан")
    return 0


if __name__ == "__main__":
    sys.exit(main())
