# -*- coding: utf-8 -*-
"""Единый источник ring-производных матриц отклика — одно место, знающее, как зондировать кольцо.

Оборачивает ring_cpp.CppRing (через facility_report) + карты индексов (корректоры/мониторы/квадруполи)
и отдаёт applier/reader для response.build_response. Через него проходят ВСЕ матрицы отклика, так что
россыпь построителей (orbit_correct/regulator/xbpm_svd/shift_basis/loco) сводится к одному механизму.

Актуаторы: corr.NNN.hkick / corr.NNN.vkick (кики корректоров), quad.NNN.dx / quad.NNN.dy (сдвиг
квадруполя через feed-down: кик = K1L·сдвиг). Наблюдаемые: ebpm.x / ebpm.y (орбита в мониторах),
plane.<row>.<x|px|y|py> (любая плоскость — основа XBPM-селектора). Добавить тип = одна ветка.
"""
import os

os.environ.setdefault("SS_SECTOR", "1")

import numpy as np

import ring_cpp
import orbit_correct as oc
import orbit_infer as oi

from . import response as resp
from . import bpm_map

ID_FOCUS_SUFFIX = "UFC"


def is_id_focus(dev):
    """Прежний фокус-элемент ондулятора (`<prefix>UFC`, kind=quad) — в текущих решётках его НЕТ (фокусировку несут
    полюса-«жёсткий край», undulators/migrate_hardedge_poles.py). Оставлено для старых БД: такой элемент не ручка
    контура тюна (своего источника питания нет, силу задаёт зазор)."""
    return str(dev or "").endswith(ID_FOCUS_SUFFIX)


# Полюса ондуляторов (секторные диполи-«жёсткий край»): по ним ищутся устройства. Группа = непрерывный прогон
# полюсов по индексу кольца, номер — порядок по s (und_01…), как element_groups/TbtPlant.
ID_POLE_DEVS = ("und_UPP", "und_UPM", "und_UE0", "und_UE1")


def id_devices(mags):
    """[(group_id, [индексы полюсов])] — ондуляторы кольца по s-порядку (прогоны полюсов ID_POLE_DEVS; полюса
    второго и далее типа ондулятора конструктора — und_UPP_2… — по семейству machines.family, как response.Index)."""
    from synchrotronsim.machines import family
    runs, cur = [], []
    for i, m in enumerate(mags):
        d = str(getattr(m, "dev", "") or "")
        if d in ID_POLE_DEVS or family(d) in ID_POLE_DEVS:
            cur.append(i)
        elif cur:
            runs.append(cur); cur = []
    if cur:
        runs.append(cur)
    return [(f"und_{k + 1:02d}", r) for k, r in enumerate(runs)]



class RingModel:
    def __init__(self, lattice=26, nsl=8, n_photon=0, photon_d=15.0, machine=None, particle=None):
        if machine is None:                                   # машина — документ (docs/DATA_PROTOCOL.md); нет — из хранилища
            from synchrotronsim.store import open_store
            machine = open_store().machine(lattice)
        if particle is not None:                              # частица пучка поверх паспорта (synchrotronsim.particles)
            from synchrotronsim.model import with_particle
            machine = with_particle(machine, particle)
        from synchrotronsim.machines import info_of
        self.machine = machine
        self.lattice = lattice = int(machine.lattice_id)
        self.nsl = nsl
        inf = info_of(machine)                                # паспорт — из документа машины
        self.ring = ring_cpp.CppRing(lattice=lattice, design_mev=inf["energy_mev"], nsl=nsl, order=4, machine=machine)
        self.corr = oc.corrector_indices(self.ring)
        self.mon = oi.monitor_rows(self.ring)
        # карты имён ↔ индексов (из того же кольца, индексы те же, что в векторах/actuator-схеме)
        _sp = bpm_map.sp_count(lattice, machine)            # СИЛА — 10; машина конструктора — суперпериоды паспорта
        self.bpm = bpm_map.BpmMap(bpm_map.from_ring(self.ring, self.mon, _sp))              # BPM: SP<nn>.BPM<mm>
        self.correctors = bpm_map.BpmMap(bpm_map.corrector_entries(self.ring, self.corr, _sp))  # корректоры: SP<nn>.COR<mm>
        self.magnets = bpm_map.BpmMap(bpm_map.magnet_entries(self.ring, _sp))               # ВСЕ элементы: SP<nn>.<dev>
        self.quads = oi.quad_indices(self.ring, kinds=("quad",))
        self.K1L = np.array([float(self.ring.mags[q].k1) * float(self.ring.mags[q].Leff) for q in self.quads])
        self.hk_ids = [f"corr.{i:03d}.hkick" for i in range(len(self.corr))]
        self.vk_ids = [f"corr.{i:03d}.vkick" for i in range(len(self.corr))]
        self.qx_ids = [f"quad.{i:03d}.dx" for i in range(len(self.quads))]
        self.qy_ids = [f"quad.{i:03d}.dy" for i in range(len(self.quads))]
        self._act = {}
        for i, c in enumerate(self.corr):
            self._act[self.hk_ids[i]] = ("hkick", c, 1.0)
            self._act[self.vk_ids[i]] = ("vkick", c, 1.0)
        for i, q in enumerate(self.quads):
            self._act[self.qx_ids[i]] = ("hkick", q, float(self.K1L[i]))   # сдвиг dx → гор. feed-down кик K1L·dx
            self._act[self.qy_ids[i]] = ("vkick", q, -float(self.K1L[i]))  # сдвиг dy → верт. feed-down (знак как в regulator)
        # --- градиентные актуаторы ПО СЕМЕЙСТВАМ (контуры оптики): Δk1 квадруполя, Δk2 секступоля, Δk3 октуполя ---
        # фокус ондуляторов (UFC) — не градиентная ручка: иначе контур тюна «крутит» зазор-зависимую фокусировку
        # как квадруполь (самая большая относительная добавка — 0,11% силы UFC — при рычаге ×20 слабее QF1/QD3)
        self.quad_fams = self._families([i for i in oi.quad_indices(self.ring, kinds=("quad",))
                                         if not is_id_focus(self.ring.mags[i].dev)])
        self.sext_fams = self._families([i for i, k in enumerate(self.ring.kinds) if k == "sext"])
        self.oct_fams = self._families([i for i, k in enumerate(self.ring.kinds) if k == "oct"])
        self.dk_ids = [f"quad.{f}.dk" for f in self.quad_fams]
        self.dk2_ids = [f"sext.{f}.dk2" for f in self.sext_fams]
        self.dk3_ids = [f"oct.{f}.dk3" for f in self.oct_fams]
        for f, idx in self.quad_fams.items():
            self._act[f"quad.{f}.dk"] = ("dk", idx, 1.0)       # Δk1 на всё семейство (на длину)
        for f, idx in self.sext_fams.items():
            self._act[f"sext.{f}.dk2"] = ("dk2", idx, 1.0)     # Δk2 на всё семейство
        for f, idx in self.oct_fams.items():
            self._act[f"oct.{f}.dk3"] = ("dk3", idx, 1.0)      # Δk3 на всё семейство
        # источники для XBPM: центроид фотона = x + d·x' в центре ондулятора (плечо d до экрана)
        self.photon_rows, self.photon_d = self._source_rows(n_photon, photon_d) if n_photon else (np.array([], int), photon_d)

    def _families(self, indices):
        """Группировка индексов магнитов по имени семейства (machines.family по m.dev): {fam: [idx, …]}."""
        from synchrotronsim.machines import family
        fams = {}
        for i in indices:
            f = family(self.ring.mags[i].dev)
            fams.setdefault(f, []).append(int(i))
        return fams

    def applier(self, ring, aid, eps):
        kind, idx, scale = self._act[aid]
        if kind == "hkick":
            ring.apply_perturb(kicks=[(idx, scale * eps)])
        elif kind == "vkick":
            ring.apply_perturb(vkicks=[(idx, scale * eps)])
        elif kind == "dk":
            ring.apply_perturb(dks=[(j, scale * eps) for j in idx])          # Δk1 семейства
        elif kind == "dk2":
            ring.apply_perturb(dk2s=[(j, scale * eps) for j in idx])         # Δk2 семейства
        elif kind == "dk3":
            ring.apply_perturb(dk3s=[(j, scale * eps) for j in idx])         # Δk3 семейства
        else:
            raise ValueError(f"RingModel.applier: неизвестный тип актуатора {kind}")

    def _source_rows(self, n_photon, d):
        """Строки track_elements в центрах первых n_photon ондуляторов — общий отбор orbit_infer.id_sources
        (ближайший mag.center к pivot группы; строка j — выход элемента j; до 2026-11-26 было ошибочно +1)."""
        rows, _ = oi.id_sources(self.ring, self.machine, n=n_photon)
        return rows, float(d)

    def reader(self, oid, orbit):
        if oid == "ebpm.x":
            return orbit[self.mon, 0]
        if oid == "ebpm.y":
            return orbit[self.mon, 2]
        if oid == "photon.x":                                # центроид фотона: x + d·x' в источниках
            return orbit[self.photon_rows, 0] + self.photon_d * orbit[self.photon_rows, 1]
        if oid == "photon.y":
            return orbit[self.photon_rows, 2] + self.photon_d * orbit[self.photon_rows, 3]
        if oid.startswith("plane."):                         # plane.<row>.<x|px|y|py> — произвольная плоскость
            _, row, comp = oid.split(".")
            col = {"x": 0, "px": 1, "y": 2, "py": 3}[comp]
            return np.array([orbit[int(row), col]])
        raise ValueError(f"RingModel: наблюдаемая {oid} не поддержана")

    def response(self, actuators, observables, rebuild=False):
        # строки мониторов — в ключе (reader читает orbit[self.mon]): кэш на прежних строках (i+1) не подхватится
        key = (self.lattice, self.nsl, tuple(int(r) for r in self.photon_rows), self.photon_d,
               oi.ROWS_TAG, tuple(int(r) for r in self.mon))
        return resp.cached_build(key, self.ring, list(actuators), list(observables),
                                 self.applier, self.reader, rebuild=rebuild)

    def close(self):
        self.ring.apply_perturb()
        self.ring.close()
