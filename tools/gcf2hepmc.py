#!/usr/bin/env python3
"""Convert GCF generator trees (target rest frame) to collider-frame HepMC3 for the EIC.

The generators work in the target rest frame with the electron beam along +z.
An EIC event with an electron of energy E_e colliding head-on with an ion of
momentum A * p_N (p_N per nucleon) is the same event in the rest frame with an
electron of energy

    E_IRF = gamma * (1 + beta) * E_e,    gamma * beta = A * p_N / M_A,

so run the generator at E_IRF (about 440 GeV for e+12C at 5x41 and 2362 GeV at
10x110; this script prints the value) and convert its output here. The
conversion rotates by pi about y, so that the electron moves along -z (ePIC
convention), and boosts along +z with the ion velocity. The output is head-on,
with the electron and the ion as status-4 beams. Feed it to the afterburner
(abconv) for the crossing angle and beam effects, then to npsim:

    tools/gcf2hepmc.py gen.root gen.hepmc3 --beams 5x41 --ion C12 --paper-cuts
    abconv -p ip6_hidiv_41x5 -f hepmc3 -o ab gen.hepmc3   # light-ion stand-in, see run_eic_sim.sh
    npsim --compactFile geometry.xml --inputFiles ab.hepmc --outputFile sim.edm4hep.root -N -1

Supported inputs (detected from the tree):
  * genQE (genQE_FSI/build/genQE), tree genT: the scattered electron, the
    leading and recoil nucleons and the A-2 remnant nucleus. The remnant needs
    the mAm2 branch; use --no-remnant for files written before it existed.
    The remnant is skipped when it is not a bound nucleus (e.g. nn, pp).
  * genDIS, tree genT with pHadron: tagged DIS off an SRC pair. The electron, the recoil and the A-2
    remnant are written. The struck system is a single unhadronized four-vector: it is left out, or with
    --struck-system written as a status 3 string for tools/hadronize.
  * genElectro, tree genT with pMeson: J/psi electroproduction off an SRC pair. The electron, the outgoing
    nucleon, the recoil and the A-2 remnant, and the J/psi (status 2) with its decay to a lepton pair
    (--jpsi-decay), whose branching ratio is in the event weight. The decay angle in the s-channel helicity
    frame follows the longitudinal fraction r04_00 = eps R / (1 + eps R) the generator stores, assuming
    helicity conservation; the azimuthal modulations are left out, as is photon radiation off the leptons.
  * genQE_FSI and genQE_3N_FSI, tree genT with the part_* list, and
    SRC_analysis_2N, tree events: the scattered electron plus the final-state
    particle list (post-FSI, or the unscattered nucleons with FSI off). GENIE
    drops the residual nucleus from that list, so no remnant is written.

The HepMC event number is the source tree entry, so simulated events can be
joined back to the generator tree, and the event weight ("Default") is the
generator weight (nb per attempt). Each event carries the cross section of the
written sample in pb per nucleus (GenCrossSection) and the PDG code of the struck
nucleon (attribute struck_nucleon_pdg, for tools/add_beam_nucleon.py); the run
header names the generator, its version, seed, attempts and beams. A JSON file
next to the output records the source, beams, cuts, counts and the cross section.
"""
import argparse
import json
import math
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import uproot

M_E = 0.51099895e-3
M_P = 0.93827208816
M_N = 0.93956542052
M_N_GCF = 0.93892  # nucleon mass the GCF generators put on shell (particleMasses.hh)
M_MU = 0.1056583755
M_JPSI = 3.096916  # as in particleMasses.hh
JPSI_BR = {"ee": ((11, M_E, 0.05971),), "mumu": ((13, M_MU, 0.05961),)}  # PDG 2024
JPSI_BR["ll"] = JPSI_BR["ee"] + JPSI_BR["mumu"]
STRING = 92  # PDG code of a string, for genDIS's struck system
M_U = 0.9314941024  # atomic mass unit [GeV], as in nuclearMasses.hh

# Target nuclei: (Z, A, nuclear mass [GeV]); masses as in nuclearMasses.hh
IONS = {
    "d": (1, 2, 2.01410178 * M_U - M_E),
    "He3": (2, 3, 3.0160293 * M_U - 2 * M_E),
    "He4": (2, 4, 4.00260325415 * M_U - 2 * M_E),
    "C12": (6, 12, 12.0 * M_U - 6 * M_E),
}
PDG_MASS = {11: M_E, 2212: M_P, 2112: M_N}
PDG_CHARGE = {2212: 1, 2112: 0, 211: 1, -211: -1, 111: 0, 22: 0}  # what genQE_FSI's GENIE cascade emits
# Ground-state nuclear masses [GeV] of the pre-cascade remnants (A-1, A-2 of 12C), as in nuclearMasses.hh
M_GS = {(4, 10): 10.013534 * M_U - 4 * M_E, (5, 10): 10.0129370 * M_U - 5 * M_E, (6, 10): 10.016853 * M_U - 6 * M_E,
        (5, 11): 11.0093054 * M_U - 5 * M_E, (6, 11): 11.0114336 * M_U - 6 * M_E}
# Residual nucleus after GENIE's cascade (#210): one hole per extra nucleon the cascade removed, each adding
# E_F - T_h of excitation, T_h drawn from a Fermi gas with GENIE's k_F (INUKE-FermiMomentum of the override)
K_F_GENIE = 0.250


def ion_pdg(z, a):
    return 1000000000 + 10000 * z + 10 * a


def liquid_drop_mass(z, a):
    """Approximate nuclear mass [GeV] (Weizsaecker), for the HepMC record of a residual whose exact E* travels
    in the 'estar' attribute: tools/deexcite takes the ground state from Geant4."""
    n = a - z
    b = (15.75 * a - 17.8 * a ** (2 / 3) - 0.711 * z * (z - 1) / a ** (1 / 3) - 23.7 * (n - z) ** 2 / a) * 1e-3
    return z * M_P + n * M_N - max(b, 0.0)


def cascade_residual(z_t, a_t, m_t, omega, q, lead, rec, p_am2, parts, rng):
    """The residual nucleus of a genQE_FSI event after GENIE's cascade (#210), in the rest frame.

    (Z, A) from baryon number and charge, momentum from momentum conservation (GENIE drops its own residual).
    GENIE hN does not conserve energy for it, so E* is modelled: the pre-cascade E* of the GCF remnant, exact from
    the generator's conserved kinematics (on-shell nucleons of mass M_N_GCF), plus E_F - T_h per extra nucleon the
    cascade removed. lead and rec are (pdg, p) of the generated nucleons (rec pdg 0: mean field, no recoil); parts
    the final hadrons as (pdg, px, py, pz, E, m). Returns (particles as (pdg, px, py, pz, E, m, {attribute: value} or None),
    info) or raises ValueError for a hadron of unknown charge."""
    gen = [x for x in (lead, rec) if x[0]]
    z_pre = z_t - sum(pdg == 2212 for pdg, _ in gen)
    a_pre = a_t - len(gen)
    e_pre = m_t + omega - sum(math.sqrt(M_N_GCF**2 + p @ p) for _, p in gen)
    estar_pre = math.sqrt(max(e_pre**2 - p_am2 @ p_am2, 0.0)) - M_GS[(z_pre, a_pre)]
    unknown = [p[0] for p in parts if p[0] not in PDG_CHARGE]
    if unknown:
        raise ValueError(f"hadrons of unknown charge {unknown}")
    a_res = a_t - sum(p[0] in (2212, 2112) for p in parts)
    z_res = z_t - sum(PDG_CHARGE[p[0]] for p in parts)
    p_res = q - np.array([sum(p[i] for p in parts) for i in (1, 2, 3)])
    holes = max(a_pre - a_res, 0)
    e_f = K_F_GENIE**2 / (2 * M_N)
    t_h = (K_F_GENIE * rng.random(holes) ** (1 / 3)) ** 2 / (2 * M_N)
    estar = estar_pre + float(np.sum(e_f - t_h))
    info = {"za": (z_res, a_res), "holes": holes, "estar_pre": estar_pre, "estar": estar}
    if a_res <= 0:
        return [], info
    if a_res == 1 and z_res in (0, 1):
        pdg = 2212 if z_res else 2112
        m = PDG_MASS[pdg]
        return [(pdg, *p_res, math.sqrt(m * m + p_res @ p_res), m, None)], info
    if a_res == 2 and z_res == 1:  # deuteron, at its ground state (tools/deexcite takes A >= 3)
        m = 2.01410178 * M_U - M_E
        return [(ion_pdg(1, 2), *p_res, math.sqrt(m * m + p_res @ p_res), m, None)], info
    if a_res == 2 or not 0 <= z_res <= a_res or (a_res >= 3 and z_res in (0, a_res)):
        # unbound: pp, nn, or all-neutron / all-proton clusters; split into nucleons sharing the momentum
        out = []
        for k in range(a_res):
            pdg = 2212 if k < z_res else 2112
            m, pk = PDG_MASS[pdg], p_res / a_res
            out.append((pdg, *pk, math.sqrt(m * m + pk @ pk), m, None))
        info["split"] = True
        return out, info
    m = liquid_drop_mass(z_res, a_res) + max(estar, 0.0)
    return [(ion_pdg(z_res, a_res), *p_res, math.sqrt(m * m + p_res @ p_res), m, {"estar": f"{estar:.10e}"})], info


def parse_args():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", nargs="?", help="generator ROOT file")
    ap.add_argument("output", nargs="?", help="output HepMC3 ASCII file")
    ap.add_argument("--print-ebeam-irf", action="store_true",
                    help="print the rest-frame electron energy to run the generator at, and exit")
    ap.add_argument("--beams", required=True,
                    help="electron energy x ion momentum per nucleon, in GeV, e.g. 5x41 or 10x110")
    ap.add_argument("--ion", required=True, choices=sorted(IONS), help="target nucleus of the generator run")
    ap.add_argument("--ebeam-irf", type=float,
                    help="rest-frame electron energy of the generator run [GeV]; needed only for "
                         "trees that do not store q (genQE_3N_FSI), and checked against --beams")
    ap.add_argument("--rtol", type=float, default=1e-3,
                    help="allowed relative mismatch between the run's and the beams' E_IRF (default 1e-3)")
    # --paper-cuts: the cuts of PRC 105, 034001 (doi:10.1103/PhysRevC.105.034001)
    ap.add_argument("--paper-cuts", action="store_true", help="Q2 > 3 GeV^2 and xB > 1.2 (PRC 105, 034001)")
    ap.add_argument("--q2-min", type=float, help="keep Q2 > this [GeV^2]")
    ap.add_argument("--q2-max", type=float, help="keep Q2 < this [GeV^2]")
    ap.add_argument("--xb-min", type=float, help="keep xB > this (xB = Q2 / 2 m_p nu)")
    ap.add_argument("--no-remnant", action="store_true", help="do not write the A-2 remnant nucleus (genQE input)")
    ap.add_argument("--unweight", type=int, metavar="N",
                    help="even out the weights before the costly simulation: keep about N of the passing events, each with "
                         "probability min(1, w / w_ref), at weight max(w, w_ref). w_ref is chosen for N and stored in the "
                         "JSON file. Cross sections are unchanged on average")
    ap.add_argument("--struck-system", action="store_true",
                    help="genDIS: write the struck system as a status 3 particle (PDG 92) with the attribute struck_quark, "
                         "the input of tools/hadronize")
    ap.add_argument("--jpsi-decay", choices=sorted(JPSI_BR), default="ll",
                    help="genElectro: decay of the J/psi: ee, mumu, or ll for both (default)")
    ap.add_argument("--generator", help="generator program, with any flags worth recording, for the run header")
    ap.add_argument("--first", type=int, default=0, help="first tree entry to consider")
    ap.add_argument("-n", "--max-events", type=int, help="write at most this many events")
    args = ap.parse_args()
    if not args.print_ebeam_irf and (args.input is None or args.output is None):
        ap.error("input and output are required")
    if args.paper_cuts:
        args.q2_min = 3.0 if args.q2_min is None else args.q2_min
        args.xb_min = 1.2 if args.xb_min is None else args.xb_min
    return args


class Frame:
    """Rest frame (electron along +z) -> head-on collider frame (electron along -z, ion along +z)."""

    def __init__(self, e_beam, p_nucleon, ion):
        z, a, m_ion = IONS[ion]
        self.e_beam, self.p_nucleon, self.z, self.a, self.m_ion = e_beam, p_nucleon, z, a, m_ion
        self.bg = a * p_nucleon / m_ion
        self.g = math.hypot(1.0, self.bg)
        self.e_irf = self.g * (1.0 + self.bg / self.g) * e_beam

    def __call__(self, px, py, pz, e):
        """Transform rest-frame four-momenta (arrays or scalars)."""
        px, pz = -np.asarray(px), -np.asarray(pz)  # rotation by pi about y
        return px, np.asarray(py), self.g * pz + self.bg * e, self.g * e + self.bg * pz


def read_tree(path):
    f = uproot.open(path)
    keys = {k.split(";")[0] for k in f.keys()}
    if "genT" in keys:
        t = f["genT"]
    elif "events" in keys:
        t = f["events"]
    else:
        sys.exit(f"{path}: no genT or events tree")
    names = set(t.keys())
    if "part_pdg" in names:
        kind = "particles"
    elif {"pHadron", "pRec", "pe"} <= names:
        kind = "genDIS"
    elif {"pMeson", "pBaryon", "pRec", "pe"} <= names:
        kind = "genElectro"
        if not {"q", "lead_type", "mAm2"} <= names:
            sys.exit(f"{path}: written by an older genElectro, without q, lead_type and mAm2: rebuild and regenerate")
    elif {"pLead", "pRec", "pe"} <= names:
        kind = "genQE"
    else:
        sys.exit(f"{path}: tree {t.name} has neither part_pdg nor pLead/pRec/pe")
    seed = int(f["seed"].member("fVal")) if "seed" in keys else None
    attempts = None
    if "hAttempts" in keys:
        attempts = float(f["hAttempts"].values()[0])
    meta = Path(str(path) + ".meta.txt")
    if attempts is None and meta.exists():
        for line in meta.read_text().splitlines():
            if line.startswith("n_events_attempts="):
                attempts = float(line.split("=", 1)[1])
    return t, names, kind, attempts, seed


def electron_and_beam(t, names, sl):
    """Scattered electron (px, py, pz, E) per entry and the run's rest-frame beam energy (or None)."""
    if "electron" in names:  # SRC_analysis_2N: electron[4] and q[4] as (px, py, pz, E)
        k = t["electron"].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
        q = t["q"].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
        beam = k + q
    else:  # genT: pe[3] (massless) and, except genQE_3N_FSI, q[3]
        pe = t["pe"].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
        k = np.column_stack([pe, np.linalg.norm(pe, axis=1)])
        beam = None
        if "q" in names:
            q = t["q"].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
            b = pe + q
            beam = np.column_stack([b, np.linalg.norm(b, axis=1)])
    e_beam = None
    if beam is not None and len(beam):
        if np.max(np.abs(beam[:, :2])) > 1e-6 * np.max(beam[:, 3]):
            sys.exit("the run's beam (electron + q) is not along +z: not a GCF rest-frame tree?")
        e_beam = float(np.median(beam[:, 2]))
        if np.max(np.abs(beam[:, 2] / e_beam - 1)) > 1e-6:
            sys.exit("the beam energy (electron + q) varies between entries: radiative (-O) or Coulomb (-C) "
                     "runs are not supported")
    return k, e_beam


def kinematics(k, e_beam):
    nu = e_beam - k[:, 3]
    q2 = 2.0 * e_beam * (k[:, 3] - k[:, 2])  # massless electron along +z
    with np.errstate(divide="ignore", invalid="ignore"):
        xb = q2 / (2.0 * M_P * nu)
    return q2, xb


def remnant_species(z, a, lead, rec):
    """PDG of the A-2 remnant (a nucleon, or a nucleus), or None when it is not bound; and its (Z, A)."""
    z2 = z - int(lead == 2212) - int(rec == 2212)
    a2 = a - 2
    if a2 == 1:
        return (2212 if z2 == 1 else 2112), (z2, a2)
    if a2 >= 2 and 0 < z2 < a2:
        return ion_pdg(z2, a2), (z2, a2)
    return None, (z2, a2)


def decay_jpsi(p_jpsi, p_baryon, r04, channels, rng):
    """Lepton pair of a J/psi as [(pdg, px, py, pz, E, m)], in the frame of the given three-momenta.

    The polar angle is that of the positive lepton to the J/psi direction in the photon-nucleon rest frame, i.e.
    opposite to the baryon in the J/psi rest frame: W(cos) = 3/8 [1 + r04 + (1 - 3 r04) cos^2]."""
    br = np.array([c[2] for c in channels])
    pdg, m, _ = channels[rng.choice(len(channels), p=br / br.sum())]
    while True:
        c = 2 * rng.random() - 1
        if rng.random() * max(1 + r04, 2 - 2 * r04) < 1 + r04 + (1 - 3 * r04) * c * c:
            break
    phi = 2 * math.pi * rng.random()
    e_v = math.sqrt(M_JPSI**2 + p_jpsi @ p_jpsi)
    boost = lambda p, e, s: p + p_jpsi * ((p @ p_jpsi) / (M_JPSI * (e_v + M_JPSI)) + s * e / M_JPSI)  # noqa: E731
    z = -boost(p_baryon, math.sqrt(M_N_GCF**2 + p_baryon @ p_baryon), -1)
    z /= np.linalg.norm(z)
    x = np.cross(z, [1.0, 0.0, 0.0] if abs(z[0]) < 0.9 else [0.0, 1.0, 0.0])
    x /= np.linalg.norm(x)
    k = math.sqrt(M_JPSI**2 / 4 - m * m)
    d = k * (math.sqrt(1 - c * c) * (math.cos(phi) * x + math.sin(phi) * np.cross(z, x)) + c * z)
    out = []
    for s, p in ((-1, d), (1, -d)):  # the positive lepton has the negative PDG code
        p = boost(p, M_JPSI / 2, 1)
        out.append((s * pdg, *p, math.sqrt(m * m + p @ p), m))
    return out


def fmt(*x):
    return " ".join(f"{v:.10e}" for v in x)


def hepmc_header(tools, attributes):
    """HepMC3 ASCII header with the run information: the weight name, tools as (name, version, description), attributes."""
    esc = lambda s: str(s).replace("\\", "\\\\").replace("\n", "\\|")  # noqa: E731  as WriterAscii::escape
    lines = ["HepMC::Version 3.02.02", "HepMC::Asciiv3-START_EVENT_LISTING", "W Default"]
    lines += ["T " + esc("\n".join(map(str, t))) for t in tools]
    lines += [f"A {name} {esc(value)}" for name, value in attributes.items() if value is not None]
    return "\n".join(lines) + "\n"


def struck_nucleon(t, names, sl):
    """PDG code of the nucleon the electron hit, per entry, or None for trees that do not store it."""
    for b in ("lead_type", "N1_type"):  # 2N, mean field and genDIS; 3N
        if b in names:
            return t[b].array(library="np", entry_start=sl.start, entry_stop=sl.stop).astype(int)
    return None


def git_commit():
    try:
        return subprocess.run(["git", "-C", str(Path(__file__).resolve().parent), "describe", "--tags", "--always", "--dirty"],
                              capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def main():
    args = parse_args()
    e_beam, p_nucleon = map(float, args.beams.lower().split("x"))
    frame = Frame(e_beam, p_nucleon, args.ion)
    if args.print_ebeam_irf:
        print(f"{frame.e_irf:.6f}")
        return
    t, names, kind, attempts, seed = read_tree(args.input)
    stop = t.num_entries
    sl = slice(args.first, stop)

    k, e_run = electron_and_beam(t, names, sl)
    if e_run is None:
        if args.ebeam_irf is None:
            sys.exit(f"{args.input}: the tree does not store q, so pass --ebeam-irf (the generator's beam energy)")
        e_run = args.ebeam_irf
    if abs(e_run / frame.e_irf - 1) > args.rtol:
        sys.exit(f"the generator ran at E_IRF = {e_run:.4f} GeV, but {args.beams} with {args.ion} needs "
                 f"{frame.e_irf:.4f} GeV (gamma = {frame.g:.4f})")

    w = t["weight"].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
    if kind == "genElectro":
        w = w * sum(c[2] for c in JPSI_BR[args.jpsi_decay])
    q2, xb = kinematics(k, e_run)
    sel = w > 0
    if args.q2_min is not None:
        sel &= q2 > args.q2_min
    if args.q2_max is not None:
        sel &= q2 < args.q2_max
    if args.xb_min is not None:
        sel &= xb > args.xb_min
    n_pass, unweight = int(sel.sum()), None
    if args.unweight and n_pass > args.unweight:
        ws = w[sel]
        lo, hi = 0.0, float(ws.sum()) / args.unweight  # the expected count falls with w_ref and is at most N at hi
        for _ in range(100):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if np.minimum(1.0, ws / mid).sum() > args.unweight else (lo, mid)
        sel[sel] = np.random.default_rng((seed or 0) * 1000 + 194).random(n_pass) * hi < ws
        w = np.maximum(w, hi)
        ws = w[sel]
        unweight = {"target": args.unweight, "w_ref": hi, "kept": int(sel.sum()), "above_w_ref": int((ws > hi).sum()),
                    "max_over_w_ref": float(ws.max() / hi), "n_eff": float(ws.sum() ** 2 / (ws**2).sum())}
    idx = np.flatnonzero(sel)[: args.max_events]

    # Final-state particles per selected entry, as (pdg, px, py, pz, E, m[, attributes or None[, status[, id of the decayed
    # parent]]]) in the rest frame; the particle ids count from 3, after the beams.
    events = []
    balance = 0.0
    skipped_remnant = {}
    res_stats = {"species": {}, "holes": [], "estar": [], "estar_pre": [], "split": 0}
    if args.struck_system and kind != "genDIS":
        sys.exit("--struck-system: only genDIS trees have one")
    d_above_pn = 0  # deuteron remnants (4He pn pairs) given a mass above the p + n threshold by E* (-M, -E)
    if kind == "genQE":
        a = {b: t[b].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
             for b in ("pLead", "pRec", "pAm2", "lead_type", "rec_type")}
        has_m = "mAm2" in names
        if not args.no_remnant and not has_m:
            sys.exit(f"{args.input} has no mAm2 branch (genQE older than this script): pass --no-remnant")
        m_am2 = t["mAm2"].array(library="np", entry_start=sl.start, entry_stop=sl.stop) if has_m else None
        z, a_num, m_a = IONS[args.ion]
        for i in idx:
            parts = [(11, *k[i, :3], math.hypot(np.linalg.norm(k[i, :3]), M_E), M_E)]
            for pdg, p in ((int(a["lead_type"][i]), a["pLead"][i]), (int(a["rec_type"][i]), a["pRec"][i])):
                m = PDG_MASS[pdg]
                parts.append((pdg, *p, math.sqrt(m * m + p @ p), m))
            if has_m:  # four-momentum balance with the generator's own masses
                e_tot = (k[i, 3] + math.sqrt(M_N_GCF**2 + a["pLead"][i] @ a["pLead"][i])
                         + math.sqrt(M_N_GCF**2 + a["pRec"][i] @ a["pRec"][i])
                         + math.sqrt(m_am2[i]**2 + a["pAm2"][i] @ a["pAm2"][i]))
                p_tot = k[i, :3] + a["pLead"][i] + a["pRec"][i] + a["pAm2"][i]
                d = np.append(p_tot - [0.0, 0.0, e_run], e_tot - e_run - m_a)
                balance = max(balance, float(np.max(np.abs(d))))
            if not args.no_remnant:
                pdg, (z2, a2) = remnant_species(z, a_num, int(a["lead_type"][i]), int(a["rec_type"][i]))
                if pdg is None:
                    if a2 > 0:
                        key = f"Z={z2},A={a2}"
                        skipped_remnant[key] = skipped_remnant.get(key, 0) + 1
                else:
                    p, m = a["pAm2"][i], PDG_MASS.get(pdg, float(m_am2[i]))  # 3He: a nucleon, at its own mass like the pair
                    d_above_pn += (z2, a2) == (1, 2) and m > M_P + M_N
                    parts.append((pdg, *p, math.sqrt(m * m + p @ p), m))
            events.append(parts)
    elif kind == "genDIS":
        # Tagged DIS off an SRC pair: the electron, the recoil and the A-2 remnant. The struck system
        # (pHadron, EHadron) is a single unhadronized four-vector; the recoil tagging does not depend on it.
        a = {b: t[b].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
             for b in ("pRec", "ERec", "pAm2", "EAm2", "pHadron", "EHadron", "ipart", "lead_type", "rec_type")}
        z, a_num, m_a = IONS[args.ion]
        for i in idx:
            d = np.append(k[i, :3] + a["pHadron"][i] + a["pRec"][i] + a["pAm2"][i] - [0.0, 0.0, e_run],
                          k[i, 3] + a["EHadron"][i] + a["ERec"][i] + a["EAm2"][i] - e_run - m_a)
            balance = max(balance, float(np.max(np.abs(d))))
            parts = [(11, *k[i, :3], math.hypot(np.linalg.norm(k[i, :3]), M_E), M_E)]
            pdg, p = int(a["rec_type"][i]), a["pRec"][i]
            m = PDG_MASS[pdg]
            parts.append((pdg, *p, math.sqrt(m * m + p @ p), m))
            if not args.no_remnant:
                rpdg, (z2, a2) = remnant_species(z, a_num, int(a["lead_type"][i]), pdg)
                if rpdg is None:
                    if a2 > 0:
                        key = f"Z={z2},A={a2}"
                        skipped_remnant[key] = skipped_remnant.get(key, 0) + 1
                else:
                    p2, e2 = a["pAm2"][i], float(a["EAm2"][i])
                    m2 = math.sqrt(max(e2 * e2 - p2 @ p2, 0.0))
                    if a2 == 1:  # 3He: a nucleon, at its own mass like the recoil
                        m2 = PDG_MASS[rpdg]
                        e2 = math.sqrt(m2 * m2 + p2 @ p2)
                    d_above_pn += (z2, a2) == (1, 2) and m2 > M_P + M_N
                    parts.append((rpdg, *p2, e2, m2))
            if args.struck_system:
                ph, eh, f = a["pHadron"][i], float(a["EHadron"][i]), int(a["ipart"][i])
                quark = {1: 2, 2: 1}.get(abs(f), abs(f)) * (1 if f > 0 else -1)  # CTEQ numbers u 1 and d 2 (#145)
                parts.append((STRING, *ph, eh, math.sqrt(eh * eh - ph @ ph), {"struck_quark": quark}, 3))
            events.append(parts)
        if args.struck_system and balance > 1e-6 * e_run:
            sys.exit(f"{args.input}: the struck system violates four-momentum conservation by up to {balance:.3g} GeV "
                     "(genDIS before #88): rebuild and regenerate")
    elif kind == "genElectro":
        a = {b: t[b].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
             for b in ("pMeson", "pBaryon", "pRec", "pAm2", "mAm2", "meson_type", "baryon_type", "lead_type", "rec_type", "r")}
        if np.any(a["meson_type"] != 443):
            sys.exit(f"{args.input}: only J/psi events can be converted")
        if np.any(a["baryon_type"] != a["lead_type"]):
            sys.exit(f"{args.input}: the outgoing nucleon differs from the struck one (genElectro before #96): rebuild "
                     "and regenerate")
        z, a_num, m_a = IONS[args.ion]
        rng = np.random.default_rng((seed or 0) * 1000 + 443)
        for i in idx:
            pv, pb, pr, p2, m2 = a["pMeson"][i], a["pBaryon"][i], a["pRec"][i], a["pAm2"][i], float(a["mAm2"][i])
            ev = math.sqrt(M_JPSI**2 + pv @ pv)
            d = np.append(k[i, :3] + pv + pb + pr + p2 - [0.0, 0.0, e_run],
                          k[i, 3] + ev + math.sqrt(M_N_GCF**2 + pb @ pb) + math.sqrt(M_N_GCF**2 + pr @ pr)
                          + math.sqrt(m2 * m2 + p2 @ p2) - e_run - m_a)
            balance = max(balance, float(np.max(np.abs(d))))
            parts = [(11, *k[i, :3], math.hypot(np.linalg.norm(k[i, :3]), M_E), M_E)]
            for pdg, p in ((int(a["baryon_type"][i]), pb), (int(a["rec_type"][i]), pr)):
                m = PDG_MASS[pdg]
                parts.append((pdg, *p, math.sqrt(m * m + p @ p), m))
            if not args.no_remnant:
                pdg, (z2, a2) = remnant_species(z, a_num, int(a["lead_type"][i]), int(a["rec_type"][i]))
                if pdg is not None:
                    m = PDG_MASS.get(pdg, m2)
                    d_above_pn += (z2, a2) == (1, 2) and m > M_P + M_N
                    parts.append((pdg, *p2, math.sqrt(m * m + p2 @ p2), m))
                elif a2 > 0:
                    skipped_remnant[f"Z={z2},A={a2}"] = skipped_remnant.get(f"Z={z2},A={a2}", 0) + 1
            parts.append((443, *pv, ev, M_JPSI, None, 2))
            parts += [(*lep, None, 1, len(parts) + 2) for lep in decay_jpsi(pv, pb, float(a["r"][i]), JPSI_BR[args.jpsi_decay], rng)]
            events.append(parts)
    else:
        b = {n: t[n].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
             for n in ("part_pdg", "part_px", "part_py", "part_pz", "part_E")}
        # genQE_FSI (SRC pair, or one nucleon with -F) keeps the generated kinematics: write the residual nucleus
        residual = {"pLead", "pRec", "pAm2", "q", "lead_type", "rec_type"} <= names and not args.no_remnant
        if residual:
            g = {n: t[n].array(library="np", entry_start=sl.start, entry_stop=sl.stop)
                 for n in ("pLead", "pRec", "pAm2", "q", "lead_type", "rec_type")}
            z, a_num, m_a = IONS[args.ion]
            rng = np.random.default_rng((seed or 0) * 1000 + 210)
        for i in idx:
            parts = [(11, *k[i, :3], math.hypot(np.linalg.norm(k[i, :3]), M_E), M_E)]
            for pdg, px, py, pz, e in zip(*(b[n][i] for n in ("part_pdg", "part_px", "part_py", "part_pz", "part_E"))):
                m2 = e * e - (px * px + py * py + pz * pz)
                parts.append((int(pdg), px, py, pz, e, math.sqrt(max(m2, 0.0))))
            if residual:
                res, rinfo = cascade_residual(z, a_num, m_a, e_run - k[i, 3], g["q"][i],
                                              (int(g["lead_type"][i]), g["pLead"][i]), (int(g["rec_type"][i]), g["pRec"][i]),
                                              g["pAm2"][i], parts[1:], rng)
                key = f"Z={rinfo['za'][0]},A={rinfo['za'][1]}"
                res_stats["species"][key] = res_stats["species"].get(key, 0) + 1
                res_stats["holes"].append(rinfo["holes"])
                res_stats["estar"].append(rinfo["estar"])
                res_stats["estar_pre"].append(rinfo["estar_pre"])
                res_stats["split"] += bool(rinfo.get("split"))
                parts.extend(res)
            events.append(parts)

    # Beams: the rest-frame beams transformed with the same map as the final state.
    ebx, eby, ebz, ebe = frame(0.0, 0.0, e_run, math.hypot(e_run, M_E))
    ibx, iby, ibz, ibe = frame(0.0, 0.0, 0.0, frame.m_ion)
    pdg_ion = ion_pdg(frame.z, frame.a)
    beams = (f"P 1 0 11 {fmt(ebx, eby, ebz, ebe, M_E)} 4\n"
             f"P 2 0 {pdg_ion} {fmt(ibx, iby, ibz, ibe, frame.m_ion)} 4\n"
             "V -1 0 [1,2]\n")

    n_part = {}
    struck, commit, program = struck_nucleon(t, names, sl), git_commit(), args.generator or kind
    sigma_pb = err_pb = None
    if attempts:
        sigma_pb, err_pb = 1e3 * float(w[idx].sum()) / attempts, 1e3 * math.sqrt(float((w[idx] ** 2).sum())) / attempts
    header = hepmc_header(
        [("GCF_with3N", commit, f"Generalized Contact Formalism event generator, {program}"),
         ("gcf2hepmc.py", commit, "target rest frame to head-on collider frame")],
        {"gcf_program": program, "gcf_seed": seed, "gcf_attempts": f"{attempts:.0f}" if attempts else None,
         "gcf_beams": args.beams, "gcf_ion": args.ion, "gcf_weight": "nb per attempt, per nucleus",
         "gcf_cross_section": "of the written events, pb per nucleus",
         "gcf_cuts": f"Q2 {args.q2_min}:{args.q2_max} GeV2, xB > {args.xb_min}"})
    with open(args.output, "w") as out:
        out.write(header)
        for i, parts in zip(idx, events):
            # attributes go in the event header, before the particles (HepMC3 ReaderAscii); object 0 is the event
            attrs = f"A 0 GenCrossSection {sigma_pb:.8e} {err_pb:.8e} {len(idx)} {attempts:.0f}\n" if attempts else ""
            if struck is not None:
                attrs += f"A 0 struck_nucleon_pdg {struck[i]}\n"
            # the residual nucleus' E* for tools/deexcite (#210), the struck quark for tools/hadronize
            attrs += "".join(f"A {j + 3} {name} {value}\n" for j, p in enumerate(parts) if len(p) > 6 and p[6]
                             for name, value in p[6].items())
            n_vtx = 1 + len({p[8] for p in parts if len(p) > 8})
            out.write(f"E {i + sl.start} {n_vtx} {len(parts) + 2}\nU GEV MM\nW {w[i]:.10e}\n{attrs}{beams}")
            for j, (pdg, px, py, pz, e, m, *more) in enumerate(parts):  # more: attributes, status, parent
                lx, ly, lz, le = frame(px, py, pz, e)
                out.write(f"P {j + 3} {more[2] if len(more) > 2 else -1} {pdg} {fmt(lx, ly, lz, le, m)} "
                          f"{more[1] if len(more) > 1 else 1}\n")
                n_part[pdg] = n_part.get(pdg, 0) + 1
        out.write("HepMC::Asciiv3-END_EVENT_LISTING\n")

    info = {
        "input": str(Path(args.input).resolve()),
        "tree": t.name,
        "input_kind": kind,
        "output": str(Path(args.output).resolve()),
        "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "gcf_commit": commit,
        "generator": program,
        "generator_seed": seed,
        "beams": {"electron_GeV": e_beam, "ion": args.ion, "ion_pdg": pdg_ion,
                  "ion_momentum_per_nucleon_GeV": p_nucleon, "ion_momentum_GeV": ibz,
                  "gamma": frame.g, "E_IRF_beams_GeV": frame.e_irf, "E_IRF_run_GeV": e_run},
        "frame": "head-on: electron along -z, ion along +z; no crossing angle or beam effects",
        "cuts": {"q2_min": args.q2_min, "q2_max": args.q2_max, "xb_min": args.xb_min,
                 "xb_definition": "Q2 / (2 m_p nu), m_p = 0.938272 GeV"},
        "entries_scanned": int(len(w)),
        "entries_passing": n_pass,
        "unweight": unweight,
        "events_written": int(len(idx)),
        "first_entry": args.first,
        "attempts": attempts,
        "sum_weight_written": float(w[idx].sum()),
        "sigma_written_nb": float(w[idx].sum() / attempts) if attempts else None,
        "sum_weight2_written": float((w[idx] ** 2).sum()),
        "remnant": ("residual nucleus after GENIE's cascade: (Z, A) and momentum from conservation, E* = pre-cascade E* "
                    f"+ (E_F - T_h) per extra hole, k_F = {K_F_GENIE} GeV/c; E* in the HepMC attribute 'estar' (#210)"
                    if res_stats["estar"] else
                    None if kind not in ("genQE", "genDIS") or args.no_remnant else "A-2 nucleus with generator mass (incl. E*)"),
        "residual": {"by_species": dict(sorted(res_stats["species"].items(), key=lambda x: -x[1])),
                     "mean_holes": float(np.mean(res_stats["holes"])),
                     "mean_estar_pre_GeV": float(np.mean(res_stats["estar_pre"])),
                     "mean_estar_GeV": float(np.mean(res_stats["estar"])),
                     "estar_pre_below_zero": int(np.sum(np.array(res_stats["estar_pre"]) < 0)),
                     "split_into_nucleons": res_stats["split"]} if res_stats["estar"] else None,
        "struck_system": None if kind != "genDIS" else "written as a string, for tools/hadronize" if args.struck_system
                         else "not written (genDIS hadronic system is unhadronized)",
        "jpsi_decay": {"channels": args.jpsi_decay, "branching_ratio_in_weight": sum(c[2] for c in JPSI_BR[args.jpsi_decay])}
                      if kind == "genElectro" else None,
        "remnant_skipped_unbound": skipped_remnant,
        "deuteron_remnants_above_pn_threshold": d_above_pn,
        "particles_written_by_pdg": {str(p): n for p, n in sorted(n_part.items())},
        "max_rest_frame_4momentum_imbalance_GeV": balance if kind in ("genDIS", "genElectro") or (kind == "genQE" and "mAm2" in names) else None,
    }
    if args.max_events is not None and len(idx) == args.max_events:
        info["note"] = "event count capped by --max-events: sigma_written_nb covers the written events only"
    Path(args.output + ".json").write_text(json.dumps(info, indent=2) + "\n")
    sigma = f"{info['sigma_written_nb']:.4g} nb" if info["sigma_written_nb"] is not None else "n/a (attempts unknown)"
    print(f"{args.input}: {n_pass} of {len(w)} entries pass, wrote {len(idx)} events to {args.output} "
          f"(E_IRF = {e_run:.3f} GeV, gamma = {frame.g:.3f}, sigma = {sigma})")
    if unweight:
        print(f"  unweighted: kept {unweight['kept']}, worth {unweight['n_eff']:.0f} events of equal weight; "
              f"{unweight['above_w_ref']} are above w_ref, by up to {unweight['max_over_w_ref']:.1f}x")
    if skipped_remnant:
        print(f"  unbound A-2 remnants not written: {skipped_remnant}")
    if d_above_pn:
        print(f"  warning: {d_above_pn} deuteron remnants have a mass above m_p + m_n (E* from -M or -E on 4He); "
              "they are written as deuterons with that mass", file=sys.stderr)


if __name__ == "__main__":
    main()
