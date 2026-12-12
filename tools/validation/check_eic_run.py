#!/usr/bin/env python3
"""Pass/fail check of finished run_eic_sim.sh runs, for CI (.github/workflows/eic-chain.yml) or by hand.

    tools/eic_src_analysis.py extract RUN_DIR
    tools/validation/check_eic_run.py RUN_DIR [RUN_DIR ...] [--markdown FILE]

run_eic_sim.sh exits 0 whatever happened inside the container, and a chain can finish with empty or wrong
collections, so this looks at the result: every event made it through npsim and eicrecon with its weight, and the
kinematics after the boost, the afterburner, DD4hep and EICrecon are still the generator's. The limits are loose
enough for a handful of events and tight enough for a wrong beam, frame, unit or collection. Exits 1 on a failure.
Run inside eic-shell (numpy, uproot, awkward).
"""
import argparse
import json
import sys
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

RECOIL_DP_MAX = 0.05   # GeV/c, median |p_recoil(after the beam effects) - p_recoil(generated)|, rest frame; ~0.01 seen
Q2_RTOL = 1e-4         # EICrecon's InclusiveKinematicsTruthBare against the generator; ~1e-7 seen
MIN_E_TRUTH, MIN_E_ID = 0.5, 0.3   # fraction of events with the scattered electron found; 0.91-0.99 and 0.81-0.89 seen


def first(tree, name):
    """Per event, the first entry of a collection's branch (NaN when the collection is empty)."""
    return ak.to_numpy(ak.fill_none(ak.firsts(tree[name].array()), np.nan)).astype(float)


def check(run):
    """[(what, passed, detail)] for one run directory."""
    out = []
    add = lambda what, ok, detail="": out.append((what, bool(ok), str(detail)))  # noqa: E731
    meta = json.loads((run / "run.json").read_text())
    jobs, chunks = meta["jobs"], len(list(run.glob("chunk_*.hepmc")))
    for step in ("sim", "reco"):
        add(f"{step}: all chunks succeeded", chunks and jobs[f"{step}_ok"] == chunks, f"{jobs[f'{step}_ok']} of {chunks}")
    versions = {k: (meta.get(k) or {}).get("version") for k in ("epic", "eicrecon")}
    versions["afterburner"] = (meta.get("container") or {}).get("container_afterburner")
    add("software versions recorded", all(versions.values()), ", ".join(f"{k} {v}" for k, v in versions.items()))
    if meta.get("deexcitation"):
        dx = meta["deexcitation"]
        add("de-excitation conserves A, Z and momentum", dx["remnants"] > 0 and dx["A_or_Z_not_conserved"] == 0,
            f"{dx['remnants']} remnants, mean E* {1e3 * dx['mean_Estar_GeV']:.1f} MeV")

    if meta.get("hadronization"):
        h = meta["hadronization"]
        add("hadronization conserves momentum", h["events"] == meta["converter"]["events_written"]
            and h["max_4momentum_imbalance_rest_frame_GeV"] < 1e-4,
            f"{h['events']} events, {h['mean_particles']:.1f} particles at a mean W of {h['W_GeV']['mean']:.1f} GeV")

    conv = meta["converter"]
    npz = run / "analysis_events.npz"
    if not npz.exists():
        add("analysis extracted", False, "no analysis_events.npz: eic_src_analysis.py extract failed or was not run")
        return out
    d = np.load(npz)
    add("every event simulated", len(d["num"]) == conv["events_written"], f"{len(d['num'])} of {conv['events_written']}")
    if meta.get("hadronization"):
        made = round(meta["hadronization"]["mean_particles"] * meta["hadronization"]["events"])
        add("every hadron simulated", abs(int(d["n_hadrons"].sum()) - made) <= 1e-4 * made, f"{int(d['n_hadrons'].sum())} of {made}")
    add("every event reconstructed", d["reco"].all(), f"{int(d['reco'].sum())} of {len(d['reco'])}")
    if not d["reco"].all():
        return out
    dp = np.abs(d["rec_true_p_irf"] - d["rec_p_irf"])
    dp = dp[np.isfinite(dp)]
    add("recoil momentum closes in the rest frame", len(dp) and np.median(dp) < RECOIL_DP_MAX,
        f"median |dp| {1e3 * np.median(dp) if len(dp) else np.nan:.1f} MeV/c (limit {1e3 * RECOIL_DP_MAX:.0f})")

    num, w, q2 = [], [], []
    for f in sorted(run.glob("reco_*.edm4eic.root")):
        t = uproot.open(f)["events"]
        num.append(first(t, "EventHeader/EventHeader.eventNumber"))
        w.append(first(t, "EventHeader/EventHeader.weight"))
        q2.append(first(t, "InclusiveKinematicsTruthBare/InclusiveKinematicsTruthBare.Q2"))
    order = np.argsort(np.concatenate(num))
    w, q2, mine = np.concatenate(w)[order], np.concatenate(q2)[order], np.argsort(d["num"])
    add("event weights survive", np.allclose(w / conv["attempts"], d["w_nb"][mine], rtol=1e-5), f"sum {w.sum() / conv['attempts']:.4g} nb")
    r = np.abs(q2 / d["q2"][mine] - 1)
    add("EICrecon's true Q2 is the generator's", np.all(r < Q2_RTOL),
        f"max deviation {np.max(r):.1e}" if np.isfinite(r).all() else f"InclusiveKinematicsTruthBare empty in {np.isnan(r).sum()} events")
    for key, what, least in (("e_truth_matched", "scattered electron reconstructed", MIN_E_TRUTH), ("e_id", "scattered electron identified", MIN_E_ID)):
        add(what, d[key].mean() >= least, f"{d[key].mean():.0%} (limit {least:.0%})")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", type=Path)
    ap.add_argument("--markdown", type=Path, help="also append the results as a table to this file")
    args = ap.parse_args()
    bad, md = 0, []
    for run in args.runs:
        try:
            rows = check(run)
        except (OSError, KeyError, ValueError) as e:  # a missing file, collection or record entry is a failure to report
            rows = [("run can be read", False, f"{type(e).__name__}: {e}")]
        print(run)
        md += [f"### {run.name}", "", "| Check | Result | Detail |", "|---|---|---|"]
        for what, ok, detail in rows:
            bad += not ok
            print(f"  {'ok  ' if ok else 'FAIL'}  {what}: {detail}")
            md.append(f"| {what} | {'ok' if ok else '**FAIL**'} | {detail.replace('|', '/')} |")
        md.append("")
    if args.markdown:
        with open(args.markdown, "a") as f:
            f.write("\n".join(md) + "\n")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
