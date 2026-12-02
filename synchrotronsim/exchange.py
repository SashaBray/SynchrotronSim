# -*- coding: utf-8 -*-
"""Обмен с другими кодами (инструмент 9 обзора): решётка ядра → pyAT (Accelerator Toolbox) и MAD-X (cpymad),
пучок ↔ openPMD (HDF5). Это и третий эталон: тот же магнит описан тремя независимыми кодами.

РЕШЁТКА — из описания ядра (ring.mags, s_in/s_out), то есть ровно та машина, которую трекает SynchrotronSim:
  изгиб (m.sector)      → угол = −θ0 (у ядра θ0 < 0 для изгиба наружу, ρ = −L/θ0), края E1 = −edge1, E2 = −edge2
                          (соглашение ядра: kEdge = tan(E)·h — сверено), градиент K1, секступоль K2, октуполь K3
                          в теле; фриндж lf = FINT·FullGap (HGAP = FullGap/2);
  прямой с полем (kick)  → мультиполь толщины L: полный спектр Kₙ, Jₙ (K1v = K1);
  элемент нулевой длины с мультиполями → тонкий мультиполь (интегральные KₙL, JₙL);
  остальное (BPM, корректор без кика) → дрейф своей длины; промежутки между гранями — дрейфы (s_in − s_out).
Мультиполи — конвенция MAD-X (Δpx − iΔpy = −L·Σ (Kₙ + iJₙ)(x + iy)ⁿ/n!), полный спектр — Magnet.multipole: свёрнутые
k1/k2/k3/ks (скью-квадруполь ядра ks = −J₁) + полином. pyAT: PolynomB[n] = Kₙ/n!, PolynomA[n] = Jₙ/n!. MAD-X: SBEND
(angle, k1, k2, e1, e2, fint, hgap), QUADRUPOLE k1, k1s, SEXTUPOLE k2, OCTUPOLE k3, тонкий — MULTIPOLE knl/ksl; прочие
члены толстых элементов MAD-X не принимает (пишется комментарий).

Интеграторы pyAT: exact=True — ExactSectorBendPass / ExactMultipolePass / ExactDriftPass (точный гамильтониан,
как ядро), exact=False — BndMPoleSymplectic4Pass / StrMPoleSymplectic4Pass / DriftPass (разложенный).
NumIntSteps — срезы ядра у элемента (сравнение «тот же интегратор — та же точность»).

openPMD (стандарт 1.1 + расширение beamphysics): пучок у плоскости s — «экран»: position/{x,y,z} [м] (z = s),
momentum/{x,y,z} [эВ/c, unitSI = e/c], time [с] (запаздывание t/(β·c) относительно опорной частицы), weight [Кл],
particleStatus; частица — постоянные записи mass [кг] и charge [Кл] вида (openPMD 1.1). Состояние ядра (x, px, y,
py, t, δ): px = P_x/P0, δ = ΔP/P0, t — запаздывание пути, м.

ЧАСТИЦА (synchrotronsim.particles) — частица кольца (`ring.particle`, по умолчанию электрон): pyAT —
at.Particle(имя, rest_energy, charge) (масса и заряд ЯВНО: у пресетов pyAT 0.9 масса протона CODATA 2022, а у
антипротона — масса мюона), Energy — полная энергия этой частицы, частота ВЧ h·β0c/C; MAD-X — beam particle, mass,
charge, pc (частоту по harmon MAD-X считает сам, с β0). Электрон — запись прежняя (бит в бит).
"""
import math
import re

import numpy as np

C_LIGHT = 299792458.0
E_CHARGE = 1.602176634e-19
ME_MEV = 0.51099895069


def _particle(ring):
    """Частица кольца (synchrotronsim.particles) и признак «электрон» (запись прежняя)."""
    from .particles import of_ring
    P = of_ring(ring)
    return P, (P.mass_mev == ME_MEV and P.charge == -1.0)


def _beta0(pc_mev, P):
    return pc_mev / math.sqrt(pc_mev * pc_mev + P.mass_mev * P.mass_mev)


# ---------------------------------------------------------------- список элементов
def _spectrum(m):
    """Полный спектр мультиполей магнита (MAD-X): (K, J) длины max(4, N) — свёрнутые k1/k2/k3/ks + полином."""
    N = max(4, len(getattr(m, "mpK", ()) or ()))
    if hasattr(m, "multipole"):
        return ([float(m.multipole(n, False)) for n in range(N)], [float(m.multipole(n, True)) for n in range(N)])
    return [0.0, float(m.k1), float(m.k2), float(m.k3)], [0.0, -float(getattr(m, "ks", 0.0)), 0.0, 0.0]


def _polynom(K):
    """Kₙ → PolynomB/A pyAT: Kₙ/n! (n! — как прекэш ядра)."""
    out, fact = [], 1.0
    for n, v in enumerate(K):
        if n > 0:
            fact *= float(n)
        out.append(v / fact)
    return out


def element_list(ring, gap_tol=1e-9):
    """Элементы решётки ядра по порядку с дрейфами-промежутками: список dict(type ∈ {drift, bend, mult, thin},
    name, L, angle, e1, e2, k1, k2, k3, ks, K, J (полный спектр MAD-X), fint1, fint2, gap, nsl, j (индекс магнита
    или None)). ks — скью ядра (= −J₁)."""
    mags = ring.mags
    s_in, s_out = np.asarray(ring.s_in, float), np.asarray(ring.s_out, float)
    out = []
    # крен элемента в системе MAD-X/pyAT: проектный TILT + накопленные плоскости поворота (SROT) — силы K/J ядра
    # заданы в рамке элемента; Rotate(φ) + элемент + Rotate(−φ) ≡ элемент с TILT φ
    rt = np.asarray(getattr(ring, "row_tilt", np.zeros(len(mags))), float)
    fj = (np.asarray(ring.frame_rolls(), float)[:len(mags)] if hasattr(ring, "frame_rolls")
          else np.zeros(len(mags)))
    tilt = rt + np.cumsum(fj)

    def drift(L, name):
        if L > gap_tol:
            out.append(dict(type="drift", name=name, L=float(L), j=None))
        elif L < -gap_tol:
            raise ValueError(f"перекрытие элементов {L:.3e} м у {name}: обмен не определён")
    crab = _crab_points(ring)                         # краб-резонаторы: {промежуток: [(доля, резонатор)]}

    def gap(g, L, name):
        pos = 0.0
        for u, c in sorted(crab.get(g, ()), key=lambda x: x[0]):
            drift(u * L - pos, f"{name}a{len(out)}")
            out.append(dict(type="crab", name=f"CRAB_{c['id']}".replace(".", "_"), L=0.0, cav=c, j=None))
            pos = u * L
        drift(L - pos, name)
    gap(0, s_in[0], "D_LEAD")
    for j, m in enumerate(mags):
        if j > 0:
            gap(j, s_in[j] - s_out[j - 1], f"D{j:05d}")
        L = float(m.Leff)
        name = f"{str(m.dev or m.kind).upper()}_{j:05d}".replace(".", "_").replace("-", "_")
        nsl = int(getattr(m, "_nsl_sector", 0) or getattr(m, "nsl", 1) or 1)
        K, J = _spectrum(m)
        if getattr(m, "sol_ks", 0.0):
            out.append(dict(type="solenoid", name=name, L=L, ks=float(m.sol_ks), nsl=nsl, j=j, kind=m.kind,
                            tilt=float(tilt[j])))
            continue
        kmaps = getattr(ring, "_kmaps", {}) or {}
        if j in kmaps:                                       # кик-карта ИД на элементе (таблицы в рад, nslice)
            out.append(dict(type="kickmap", name=name, L=L, tables=kmaps[j][0], nslice=int(kmaps[j][1]), j=j,
                            kind=m.kind, tilt=float(tilt[j])))
            continue
        if getattr(m, "esep", None) is not None:
            out.append(dict(type="esep", name=name, L=L, Ex=m.esep[0], Ey=m.esep[1], j=j, kind=m.kind,
                            tilt=float(tilt[j])))
            continue
        if m.kind == "matter":
            out.append(dict(type="matter", name=name, L=L, f=float(getattr(m, "matter_f", 1.0)),
                            params=dict(getattr(m, "params", {}) or {}), j=j, kind=m.kind, tilt=float(tilt[j])))
            continue
        if getattr(m, "bb6", None) is not None:
            out.append(dict(type="bb6", name=name, L=L, p=dict(m.bb6), j=j, kind=m.kind, tilt=float(tilt[j])))
            continue
        if getattr(m, "lens", None) is not None:
            out.append(dict(type="lens", name=name, L=L, p=dict(m.lens), nsl=int(getattr(m, "lens_nsl", 1) or 1),
                            j=j, kind=m.kind, tilt=float(tilt[j])))
            continue
        if getattr(m, "mat", None) is not None:
            Cm, Rm, Tm = m.mat
            out.append(dict(type="matrix", name=name, L=L, C=np.asarray(Cm, float), R=np.asarray(Rm, float),
                            T=None if Tm is None else np.asarray(Tm, float), j=j, kind=m.kind, tilt=float(tilt[j])))
            continue
        if m.sector:
            ang = -float(m.theta0)
            fg = 1.0                                                  # FullGap — условная; FINT = lf/FullGap
            out.append(dict(type="bend", name=name, L=L, angle=ang, e1=-float(m.edge1), e2=-float(m.edge2),
                            k1=float(m.k1), k2=float(m.k2), k3=float(m.k3), ks=float(m.ks), K=K, J=J,
                            fint1=float(m.lf1) / fg, fint2=float(m.lf2) / fg, gap=fg, nsl=nsl, j=j, kind=m.kind,
                            tilt=float(tilt[j])))
            continue
        if L == 0.0 and getattr(m, "mp_on", False):
            out.append(dict(type="thin", name=name, L=0.0, K=K, J=J, k1=K[1], k2=K[2], k3=K[3], ks=-J[1],
                            nsl=1, j=j, kind=m.kind, tilt=float(tilt[j])))
            continue
        th0 = float(getattr(m, "theta0", 0.0) or 0.0) if L > 0 and m.kind not in ("dipole", "dq") else 0.0
        if th0:                                       # статический кик прямого элемента (Kicker(hkick), HKICK у
            K = list(K)                               # квадруполя): Δpx = θ0 ⇒ дипольный член MAD-X K₀ = −θ0/L
            K[0] -= th0 / L
        if m.kick_sector or getattr(m, "mp_on", False) or any((m.k1, m.k2, m.k3, m.ks)) or th0:
            if m.k1v != m.k1:
                raise ValueError(f"{name}: K1v ≠ K1 — несимметричный градиент нельзя передать мультиполем")
            out.append(dict(type="mult", name=name, L=L, k1=float(m.k1), k2=float(m.k2), k3=float(m.k3),
                            ks=float(m.ks), K=K, J=J, nsl=nsl, j=j, kind=m.kind, tilt=float(tilt[j]),
                            fringe=int(getattr(m, "qfringe", 0) or 0)))
        else:
            out.append(dict(type="drift", name=name, L=L, j=j, kind=m.kind))
    gap(len(mags), float(ring.circumference) - s_out[-1], "D_TAIL")
    return out


def _crab_points(ring):
    """Краб-резонаторы кольца по промежуткам: {g: [(доля пути в промежутке, описание резонатора)]}; g — номер
    промежутка перед магнитом g (len — хвост). Место — проекция точки резонатора на отрезок между гранями."""
    if not hasattr(ring, "cavities") or not hasattr(ring, "describe"):
        return {}
    cav = {c["id"]: c for c in ring.cavities() if c.get("crab_deg") is not None}
    if not cav:
        return {}
    D = ring.describe()
    n = len(D["Leff"])
    out = {}
    for c in ring.machine.cavities:
        if c.cavity_id not in cav:
            continue
        P = np.asarray(c.point, float)
        best = None
        for g in range(n + 1):
            A = np.asarray(D["plane_fr_out"][0] if g == 0 else D["fr_out"][g - 1][0], float)
            B = np.asarray(D["fr_in"][g][0] if g < n else D.get("finish_fr_in", D["plane_fr_in"])[0], float)
            d = B - A
            L2 = float(d @ d)
            u = float(np.clip((P - A) @ d / L2, 0.0, 1.0)) if L2 > 0 else 0.0
            dist = float(np.linalg.norm(A + u * d - P))
            if best is None or dist < best[0]:
                best = (dist, g, u)
        out.setdefault(best[1], []).append((best[2], cav[c.cavity_id]))
    return out


# ---------------------------------------------------------------- pyAT
def to_pyat(ring, energy_mev=None, exact=True, rf=None, nsl=None, radiation=False):
    """at.Lattice той же машины. rf — dict(volt_mv, harmonic[, phase_deg]) или None; nsl — общее число шагов
    интегратора (None — срезы ядра у элемента). radiation — Rad-версии интеграторов изгибов/мультиполей."""
    import at
    from .energy import total_energy
    pc_mev = float(energy_mev or getattr(ring, "design_mev", 6000.0))   # опорная — p0c (как ядро)
    P, is_e = _particle(ring)
    E_ev = total_energy(pc_mev, None if is_e else P) * 1e6   # у pyAT Energy — полная энергия частицы
    els = []
    pb = "ExactSectorBendPass" if exact else "BndMPoleSymplectic4Pass"
    pm = "ExactMultipolePass" if exact else "StrMPoleSymplectic4Pass"
    pdr = "ExactDriftPass" if exact else "DriftPass"
    if radiation:
        pb = pb.replace("Pass", "RadPass"); pm = pm.replace("Pass", "RadPass")
    for e in element_list(ring):
        n = int(nsl or e.get("nsl", 1) or 1)
        if e["type"] == "drift":
            els.append(at.Drift(e["name"], e["L"], PassMethod=pdr))
        elif e["type"] == "bend":
            PB, PA = _polynom(e["K"]), _polynom(e["J"])
            el = at.Dipole(e["name"], e["L"], e["angle"], e["k1"], EntranceAngle=e["e1"], ExitAngle=e["e2"],
                           PolynomB=PB, PolynomA=PA, MaxOrder=len(PB) - 1, NumIntSteps=n, PassMethod=pb,
                           FringeInt1=e["fint1"], FringeInt2=e["fint2"], FullGap=e["gap"])
            els.append(el)
        elif e["type"] == "thin":
            PB, PA = _polynom(e["K"]), _polynom(e["J"])
            els.append(at.ThinMultipole(e["name"], PA, PB, MaxOrder=len(PB) - 1, PassMethod="ThinMPolePass"))
        elif e["type"] == "crab":                              # краб: CrabCavityPass (Vx, Vy, частота, фаза)
            c = e["cav"]
            V, ps = float(c["volt_mv"]) * 1e6, math.radians(float(c["crab_deg"]))
            c_rf = float(ring.rf_circumference()) if hasattr(ring, "rf_circumference") else float(ring.circumference)
            # pyAT: θ = k·(ct − TimeLag) − PhaseLag (сверено пробой); у нас θ = k·τ + φ ⇒ PhaseLag = −φ
            els.append(at.Element(e["name"], PassMethod="CrabCavityPass", Length=0.0,
                                  Voltages=np.array([V * math.cos(ps), V * math.sin(ps)]),
                                  Frequency=float(c["harmonic"]) * C_LIGHT / c_rf,
                                  PhaseLag=-math.radians(float(c["phase_deg"])), TimeLag=0.0,
                                  Energy=E_ev, SigPhi=0.0, SigVV=0.0))
        elif e["type"] == "kickmap":                           # pyAT InsertionDeviceKickMap (IdTablePass)
            import os, tempfile
            from .kickmap import KickMap, brho
            x, y, kx, ky, k1x, k1y = e["tables"]
            b = brho(pc_mev)                                  # таблицы ядра — в рад при опорной p0c
            km = KickMap(x, y, np.asarray(kx) * b * b, np.asarray(ky) * b * b, e["L"],
                         None if k1x is None else np.asarray(k1x) * b, None if k1y is None else np.asarray(k1y) * b)
            fd, path = tempfile.mkstemp(prefix="ss_kmap_", suffix=".txt")
            os.close(fd)
            try:
                km.write_radia(path)
                els.append(at.InsertionDeviceKickMap(e["name"], e["nslice"], path, E_ev / 1e9))
            finally:
                os.remove(path)
        elif e["type"] == "esep":                              # в pyAT нет электростатического сепаратора
            import warnings
            warnings.warn(f"pyAT: сепаратора нет — {e['name']} передан дрейфом (удар полем потерян)")
            els.append(at.Drift(e["name"], e["L"], PassMethod=pdr))
        elif e["type"] == "matter":                            # в pyAT нет вещества (рассеяние, потеря)
            import warnings
            warnings.warn(f"pyAT: вещества нет — {e['name']} передан дрейфом (рассеяние и потеря импульса потеряны)")
            els.append(at.Drift(e["name"], e["L"], PassMethod=pdr) if e["L"] else at.Marker(e["name"]))
        elif e["type"] == "bb6":                               # в pyAT нет 6D встречного пучка
            import warnings
            warnings.warn(f"pyAT: 6D встречного пучка нет — {e['name']} передан дрейфом (удар потерян)")
            els.append(at.Drift(e["name"], e["L"], PassMethod=pdr) if e["L"] else at.Marker(e["name"]))
        elif e["type"] == "lens":                              # в pyAT нет прохода линзы-пучка / НЛ-линзы
            import warnings
            warnings.warn(f"pyAT: линзы-пучка и НЛ-линзы нет — {e['name']} передан дрейфом (удар потерян)")
            els.append(at.Drift(e["name"], e["L"], PassMethod=pdr) if e["L"] else at.Marker(e["name"]))
        elif e["type"] == "solenoid":                          # pyAT: K = Bs/(Bρ) = ks (сверено), линейный проход
            els.append(at.Element(e["name"], Length=e["L"], K=e["ks"], PassMethod="SolenoidLinearPass"))
        elif e["type"] == "matrix":                            # pyAT: (x, px, y, py, δ, ct); только линейная часть
            if np.any(e["C"]) or (e["T"] is not None and np.any(e["T"])):
                import warnings
                warnings.warn(f"pyAT: M66 — только линейная часть: у {e['name']} сдвиг C и второй порядок T потеряны")
            P = [0, 1, 2, 3, 5, 4]
            m66 = e["R"][np.ix_(P, P)]
            el = at.M66(e["name"], m66=m66)
            el.Length = e["L"]
            els.append(el)
        else:
            PB, PA = _polynom(e["K"]), _polynom(e["J"])
            fr = int(e.get("fringe", 0) or 0)
            el = at.Multipole(e["name"], e["L"], PA, PB, MaxOrder=len(PB) - 1, NumIntSteps=n, PassMethod=pm)
            if fr:                                             # жёсткий край Ли-Уайтинга (как ядро): атрибуты AT
                el.FringeQuadEntrance, el.FringeQuadExit = int(bool(fr & 1)), int(bool(fr & 2))
            els.append(el)
    C = float(ring.circumference)
    if rf:
        h = float(rf["harmonic"])
        f_rf = h * C_LIGHT / C if is_e else h * _beta0(pc_mev, P) * C_LIGHT / C   # f = h·β0c/C (электрон — h·c/C)
        cav = at.RFCavity("RFC", 0.0, float(rf["volt_mv"]) * 1e6, f_rf, int(round(h)), E_ev)
        els.append(cav)
    for el, e in zip([x for x in els if x.FamName != "RFC"], element_list(ring)):
        if e.get("tilt"):                                      # TILT/плоскости поворота: R1/R2 — чистый поворот
            c, s_ = math.cos(float(e["tilt"])), math.sin(float(e["tilt"]))   # (at.tilt_elem у диполя крутит
            R = np.eye(6)                                                    #  вокруг центра дуги — не TILT MAD-X)
            R[0, 0] = R[1, 1] = R[2, 2] = R[3, 3] = c
            R[0, 2] = R[1, 3] = s_
            R[2, 0] = R[3, 1] = -s_
            el.R1, el.R2 = R, R.T.copy()
    if is_e:
        lat = at.Lattice(els, name="SynchrotronSim", energy=E_ev, periodicity=1)
    else:                                                      # масса и заряд — явно (имя pyAT-пресета перекрыло бы)
        lat = at.Lattice(els, name="SynchrotronSim", energy=E_ev, periodicity=1,
                         particle=at.Particle(f"ss_{P.name}".replace(" ", "_"), rest_energy=P.mass_mev * 1e6,
                                              charge=float(P.charge)))
    return lat


# ---------------------------------------------------------------- MAD-X
BB_NPART = 1.0e10                     # npart в beam MAD-X при экспорте линз (сила beambeam ∝ npart·charge)


def bb_unit_K(energy_mev, particle=None):
    """K линзы от одной встречной частицы заряда +1 при npart = BB_NPART (частица кольца; None — электрон):
    MAD-X beambeam."""
    from .lenses import beam_beam_K
    if particle is None:
        return beam_beam_K(BB_NPART, energy_mev, opposing_charge=1.0)
    return beam_beam_K(BB_NPART, energy_mev, opposing_charge=1.0, particle=particle)


def to_madx(ring, energy_mev=None, rf=None, seq="SSRING"):
    """Текст MAD-X: определения элементов + последовательность (refer=entry) + beam. rf — dict(volt_mv, harmonic,
    lag (доля 2π; по умолчанию 0,5 — выше критической энергии, у не-электрона ниже перехода — 0)). Частица —
    кольца (beam particle/mass/charge; электрон — прежняя строка)."""
    pc_mev = float(energy_mev or getattr(ring, "design_mev", 6000.0))   # опорная — p0c (как ядро): MAD-X pc=
    E_gev = pc_mev / 1e3
    P, is_e = _particle(ring)
    if is_e:
        beam = f"beam, particle=electron, pc={E_gev!r};"
    else:                                                      # масса (ГэВ) и заряд — явно, имя — пресет MAD-X или своё
        nm = _MADX_NAME.get(P.name, re.sub(r"[^A-Za-z0-9_]", "_", P.name).lower() or "ion")
        beam = f"beam, particle={nm}, mass={P.mass_mev / 1e3!r}, charge={float(P.charge)!r}, pc={E_gev!r};"
    lines = ["! SynchrotronSim → MAD-X (synchrotronsim.exchange.to_madx)", "option, -echo, -info, warn;", beam]
    seq_items = []
    s = 0.0
    has_bb = False
    for e in element_list(ring):
        nm = e["name"]
        tl = f", tilt={float(e['tilt'])!r}" if e.get("tilt") else ""     # TILT/плоскости поворота (SROT)
        if e["type"] == "drift":
            s += e["L"]                                              # дрейфы MAD-X строит сам по позициям
            continue
        if e["type"] == "crab":
            lines.append(f"! {nm}: краб-резонатор (V {e['cav']['volt_mv']} МВ, h {e['cav']['harmonic']}, "
                         f"φ {e['cav']['phase_deg']}°, плоскость {e['cav']['crab_deg']}°) — в MAD-X CRABCAVITY вручную")
            continue
        if e["type"] == "kickmap":
            lines.append(f"! {nm}: кик-карта ИД (nslice {e['nslice']}) — в MAD-X не передаётся (дрейф)")
            s += e["L"]
            continue
        if e["type"] == "esep":                                      # MAD-X ELSEPARATOR: ex, ey в МВ/м
            lines.append(f"{nm}: elseparator, l={e['L']!r}, ex={e['Ex']!r}, ey={e['Ey']!r}{tl};")
            seq_items.append(f"  {nm}, at={s!r};")
            s += e["L"]
            continue
        if e["type"] == "matter":
            lines.append(f"! {nm}: вещество/случайные удары {e['params']} — в MAD-X не передаётся (дрейф)")
            s += e["L"]
            continue
        if e["type"] == "bb6":
            lines.append(f"! {nm}: 6D встречный пучок (Хирата) {e['p']} — в MAD-X не передаётся (дрейф)")
            s += e["L"]
            continue
        if e["type"] == "lens":                                      # тонкие beambeam/nllens по срезам ядра
            p = e["p"]
            n = max(1, int(e.get("nsl", 1))) if e["L"] else 1
            parts = []
            if p["K"] and p["prof"] == 0 and not p["sz"]:
                q = p["K"] / bb_unit_K(pc_mev, None if is_e else P) / n                      # заряд встречной частицы при npart = BB_NPART
                parts.append(("BB", f"beambeam, sigx={p['sx']!r}, sigy={p['sy']!r}, xma={p['x0']!r}, "
                                    f"yma={p['y0']!r}, charge={q!r}, bbshape=1, bbdir=-1"))
                has_bb = True
            elif p["K"]:
                lines.append(f"! {nm}: линза-пучок (профиль {p['prof']}, σz {p['sz']}) — в MAD-X не передаётся")
            if p["nk"]:
                parts.append(("NL", f"nllens, knll={p['nk'] / n!r}, cnll={p['nc']!r}"))
            if e.get("tilt"):
                lines.append(f"! {nm}: наклон линзы {e['tilt']!r} рад в MAD-X не передаётся")
            for i in range(n):
                pos = s + (i + 0.5) * e["L"] / n if e["L"] else s
                for tag, body in parts:
                    nmi = f"{nm}_{tag}{i}" if n > 1 else f"{nm}_{tag}"
                    lines.append(f"{nmi}: {body};")
                    seq_items.append(f"  {nmi}, at={pos!r};")
            s += e["L"]
            continue
        if e["type"] == "solenoid":
            lines.append(f"{nm}: solenoid, l={e['L']!r}, ks={e['ks']!r};")
            seq_items.append(f"  {nm}, at={s!r};")
            s += e["L"]
            continue
        if e["type"] == "matrix":                                    # MAD-X: t = −путь ⇒ знак 5-й строки
            sg = np.array([1, 1, 1, 1, -1, 1.0])
            parts = [f"l={e['L']!r}"]
            parts += [f"kick{i + 1}={sg[i] * e['C'][i]!r}" for i in range(6) if e["C"][i]]
            parts += [f"rm{i + 1}{j + 1}={sg[i] * sg[j] * e['R'][i, j]!r}" for i in range(6) for j in range(6)
                      if e["R"][i, j] != (1.0 if i == j else 0.0)]
            if e["T"] is not None:
                parts += [f"tm{i + 1}{j + 1}{k + 1}={sg[i] * sg[j] * sg[k] * e['T'][i, j, k]!r}"
                          for i in range(6) for j in range(6) for k in range(6) if e["T"][i, j, k]]
            lines.append(f"{nm}: matrix, {', '.join(parts)};")
            seq_items.append(f"  {nm}, at={s!r};")
            s += e["L"]
            continue
        if e.get("fringe"):
            lines.append(f"! {nm}: края квадруполя (жёсткие) — в толстом квадруполе MAD-X без PTC не передаются")
        if e["type"] == "thin":                                      # тонкий мультиполь: knl/ksl = KₙL/JₙL
            knl = ", ".join(repr(float(v)) for v in e["K"]); ksl = ", ".join(repr(float(v)) for v in e["J"])
            lines.append(f"{nm}: multipole, knl={{{knl}}}, ksl={{{ksl}}}{tl};")
            seq_items.append(f"  {nm}, at={s!r};")
            continue
        K, J = e["K"], e["J"]
        if e["type"] == "bend":
            lines.append(f"{nm}: sbend, l={e['L']!r}, angle={e['angle']!r}, k1={e['k1']!r}, k2={e['k2']!r},"
                         f" e1={e['e1']!r}, e2={e['e2']!r}, fint={e['fint1']!r}, fintx={e['fint2']!r},"
                         f" hgap={0.5 * e['gap']!r}{tl};")
            if e["k3"]:
                lines.append(f"! {nm}: октуполь в теле изгиба K3={e['k3']!r} в MAD-X не передаётся")
            lost = [f"K{n}={K[n]!r}" for n in range(len(K)) if K[n] and n not in (1, 2, 3)]
            lost += [f"J{n}={J[n]!r}" for n in range(len(J)) if J[n]]
            if lost:
                lines.append(f"! {nm}: мультиполи изгиба {', '.join(lost)} в MAD-X не передаются")
        else:
            only_dip = not any(K[n] for n in range(1, len(K))) and not any(J[n] for n in range(1, len(J)))
            if only_dip:                                             # только дипольный член (статический кик
                kw = []                                              # прямого элемента): толстый KICKER MAD-X,
                if K[0]:                                             # Δpx = hkick = −K₀·L, Δpy = vkick = J₀·L
                    kw.append(f", hkick={-K[0] * e['L']!r}")
                if J[0]:
                    kw.append(f", vkick={J[0] * e['L']!r}")
                lines.append(f"{nm}: kicker, l={e['L']!r}{''.join(kw)}{tl};")
                seq_items.append(f"  {nm}, at={s!r};")
                s += e["L"]
                continue
            if e["k3"] and not (e["k1"] or e["k2"]):
                body, kept = f"octupole, l={e['L']!r}, k3={e['k3']!r}", (3,)
            elif e["k2"] and not e["k1"]:
                body, kept = f"sextupole, l={e['L']!r}, k2={e['k2']!r}", (2,)
            else:
                body, kept = f"quadrupole, l={e['L']!r}, k1={e['k1']!r}, k1s={-e['ks']!r}", (1,)   # k1s = J₁ = −ks
            lost = [f"K{n}={K[n]!r}" for n in range(len(K)) if K[n] and n not in kept]
            lost += [f"J{n}={J[n]!r}" for n in range(len(J)) if J[n] and not (n == 1 and kept == (1,))]
            if lost:                                                 # всё, что не вошло в тип MAD-X (в т. ч. скью
                lines.append(f"! {nm}: мультиполи {', '.join(lost)} толстого элемента в MAD-X не передаются")
            lines.append(f"{nm}: {body}{tl};")                       #  J₁ у секступоля/октуполя, K₀ кика)
        seq_items.append(f"  {nm}, at={s!r};")
        s += e["L"]
    if rf:
        lag = rf.get("lag")
        if lag is None:                                              # выше перехода — 0,5; ниже (η < 0) — 0
            lag = 0.5 if is_e else (0.5 if _eta(ring, pc_mev, P) > 0.0 else 0.0)
        lines.append(f"RFC: rfcavity, l=0, volt={float(rf['volt_mv'])!r}, harmon={int(round(float(rf['harmonic'])))},"
                     f" lag={float(lag)!r};")
        seq_items.append(f"  RFC, at={s!r};")
    if has_bb:                                                       # сила beambeam MAD-X — от npart пучка
        lines[2] = lines[2][:-1] + f", npart={BB_NPART!r};"
    lines.append(f"{seq}: sequence, l={float(ring.circumference)!r}, refer=entry;")
    lines += seq_items
    lines.append("endsequence;")
    lines.append(f"use, sequence={seq};")
    return "\n".join(lines) + "\n"


_MADX_NAME = {"electron": "electron", "positron": "positron", "proton": "proton", "antiproton": "antiproton",
              "muon": "negmuon", "antimuon": "posmuon"}


def _eta(ring, pc_mev, P):
    """Коэффициент скольжения η0 = αc − 1/γ² кольца (αc — геометрический, ra.twiss)."""
    import ring_analysis as ra
    from .energy import slip_factor
    return float(slip_factor(ra.twiss(ring)["alphac"], pc_mev, P))


def madx(ring, energy_mev=None, rf=None, stdout=False):
    """cpymad.Madx с загруженной последовательностью (use)."""
    from cpymad.madx import Madx
    m = Madx(stdout=stdout)
    m.input(to_madx(ring, energy_mev, rf))
    return m


# ---------------------------------------------------------------- openPMD
def write_openpmd(path, states, energy_mev, charge_c=None, s=0.0, species=None, alive=None, particle=None):
    """Пучок у плоскости s в openPMD (HDF5, h5py). states — (n, 6) ядра; charge_c — полный заряд (делится поровну);
    alive — маска живых (иначе все живые); particle — частица (synchrotronsim.particles; None — электрон): её масса
    в β0 и времени, записи mass/charge вида; species — имя вида (по умолчанию имя частицы)."""
    import h5py
    from .particles import get as _get
    part = _get(particle)
    species = species or part.name
    st = np.asarray(states, float)
    n = len(st)
    m = part.mass_mev * 1e6
    p0 = float(energy_mev) * 1e6                                       # эВ/c — опорная p0c (как ядро)
    E = math.sqrt(p0 * p0 + m * m)
    P = p0 * (1.0 + st[:, 5])
    px, py = st[:, 1] * p0, st[:, 3] * p0
    pz = np.sqrt(np.maximum(P * P - px * px - py * py, 0.0))
    beta0 = p0 / E
    w = np.full(n, (float(charge_c) / n) if charge_c else E_CHARGE * abs(float(part.charge)))
    status = np.ones(n, np.int32) if alive is None else np.asarray(alive, np.int32)
    with h5py.File(path, "w") as f:
        f.attrs.update({"openPMD": "1.1.0", "openPMDextension": "beamphysics", "basePath": "/data/%T/",
                        "particlesPath": "particles/", "software": "SynchrotronSim", "iterationEncoding": "groupBased",
                        "iterationFormat": "/data/%T/"})
        g = f.create_group("data/0/particles/" + species)
        g.attrs.update({"speciesType": species, "numParticles": n, "chargeUnitSI": 1.0,
                        "totalCharge": float(np.sum(w)), "s_plane_m": float(s), "reference_pc_eV": p0,
                        "particle_name": part.name, "particle_mass_eV": m, "particle_charge_e": float(part.charge),
                        "particle_anomaly": float(part.anomaly), "particle_spin": float(part.spin)})
        for rec, val, unit, dim in (("mass", m, E_CHARGE / C_LIGHT ** 2, (0, 1, 0, 0, 0, 0, 0)),   # эВ/c² → кг
                                    ("charge", float(part.charge), E_CHARGE, (0, 0, 1, 1, 0, 0, 0))):   # e → Кл
            r = g.create_group(rec)                                     # постоянная запись openPMD (value, shape)
            r.attrs.update({"value": val, "shape": np.array([n], np.uint64), "unitSI": unit,
                            "unitDimension": np.array(dim, float), "timeOffset": 0.0})

        def ds(path_, arr, unitSI, dim):
            d = g.create_dataset(path_, data=np.asarray(arr))
            d.attrs["unitSI"] = unitSI
            d.attrs["unitDimension"] = np.array(dim, float)
        L = (1, 0, 0, 0, 0, 0, 0); Pdim = (1, 1, -1, 0, 0, 0, 0); T = (0, 0, 1, 0, 0, 0, 0); Q = (0, 0, 1, 1, 0, 0, 0)
        ds("position/x", st[:, 0], 1.0, L); ds("position/y", st[:, 2], 1.0, L); ds("position/z", np.full(n, s), 1.0, L)
        u = E_CHARGE / C_LIGHT                                          # эВ/c → кг·м/с
        ds("momentum/x", px, u, Pdim); ds("momentum/y", py, u, Pdim); ds("momentum/z", pz, u, Pdim)
        ds("time", st[:, 4] / (beta0 * C_LIGHT), 1.0, T)
        ds("weight", w, 1.0, Q)
        g.create_dataset("particleStatus", data=status)
    return path


def read_openpmd(path, energy_mev=None, species=None):
    """Обратно в состояния ядра: (states (n, 6), meta dict). energy_mev — опорная энергия (по умолчанию из файла);
    species — вид (по умолчанию electron, а нет его — единственный в файле). meta["particle"] — частица файла
    (synchrotronsim.particles.Particle: записи mass/charge вида, без них — электрон; пресет — сам пресет)."""
    import h5py
    from .particles import Particle, get as _get
    with h5py.File(path, "r") as f:
        grp = f["data/0/particles"]
        if species is None:
            names = list(grp.keys())
            species = "electron" if "electron" in names or len(names) != 1 else names[0]
        g = grp[species]
        P = None
        if "mass" in g and "charge" in g:                                # частица — из постоянных записей вида
            mk = float(g["mass"].attrs["value"]) * float(g["mass"].attrs["unitSI"])          # кг
            qc = float(g["charge"].attrs["value"]) * float(g["charge"].attrs["unitSI"])      # Кл
            a = g.attrs                                                  # точные числа — из атрибутов SynchrotronSim
            nm = a.get("particle_name", species)
            nm = nm.decode() if isinstance(nm, bytes) else str(nm)
            P = Particle(nm, float(a.get("particle_mass_eV", mk * C_LIGHT ** 2 / E_CHARGE)) / 1e6,
                         float(a.get("particle_charge_e", qc / E_CHARGE)), float(a.get("particle_anomaly", 0.0)),
                         float(a.get("particle_spin", 0.5)))
            if "particle_mass_eV" not in a:                              # файл чужого кода: масса через кг —
                from .particles import names as _names                   # пресет с тем же зарядом и массой до 1e-8
                for k in _names():
                    q_ = _get(k)
                    if q_.charge == round(P.charge, 9) and abs(P.mass_mev / q_.mass_mev - 1.0) < 1e-8:
                        P = q_
                        break
        x = g["position/x"][()] * g["position/x"].attrs["unitSI"]
        y = g["position/y"][()] * g["position/y"].attrs["unitSI"]
        u = g["momentum/x"].attrs["unitSI"] / (E_CHARGE / C_LIGHT)
        px, py, pz = (g[f"momentum/{a}"][()] * u for a in "xyz")
        t = g["time"][()]
        meta = {k: (v.item() if hasattr(v, "item") else v) for k, v in g.attrs.items()}
        w = g["weight"][()]
        status = g["particleStatus"][()] if "particleStatus" in g else np.ones(len(x), np.int32)
    p0 = float(meta["reference_pc_eV"]) if energy_mev is None else float(energy_mev) * 1e6   # опорная — p0c
    from .model import particle_canon
    c = particle_canon(P)                                                # пресет (и электрон) — сам пресет
    part = _get(c) if (c is None or isinstance(c, str)) else P
    E = math.sqrt(p0 * p0 + (part.mass_mev * 1e6) ** 2)
    Pm = np.sqrt(px * px + py * py + pz * pz)
    st = np.column_stack([x, px / p0, y, py / p0, t * (p0 / E) * C_LIGHT, Pm / p0 - 1.0])
    for k in [k for k in meta if k.startswith("particle_")]:
        meta.pop(k)
    meta.update(weight=w, status=status, particle=part)
    return st, meta
