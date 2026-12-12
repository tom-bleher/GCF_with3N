#!/usr/bin/env python3
"""Package run_eic_sim.sh event samples as input files for an ePIC simulation campaign.

    tools/run_eic_sim.sh --stage hepmc --beams 9x166 --ion He3 --q2 3:5 --attempts 2000000 --out work/he3_3_5
    git tag GCF1.0.0; tools/campaign_files.py work/he3_3_5 [work/...] --tag GCF1.0.0 --out campaign

Run inside eic-shell (HepMC3 through ROOT). Follows ePIC's input requirements
(https://eic.github.io/epic-prod/documentation/input_preprocessing.html): the afterburned events of each run go to

    <process>/<tag>/<system>/<e>x<p>/q2_<min>to<max>/<tag>_<process>_<system>_<e>x<p>_q2_<min>to<max>_run<NNN>.hepmc3.tree.root

with a README.md and a manifest.json (provenance, normalization, checksums) in <process>/<tag>/. Runs of one Q2 range
that differ only in their seed are one dataset: their files are numbered on, and every event carries the cross section
of the whole dataset. Each file holds events of one run, so its run header (seed, attempts) applies to all of it.

The tag must be a release tag of this repository at the commit that generated the events, with a clean tree, because
it is what identifies the generator and the scripts. --dev writes files named after the commit instead, for tests.
"""
import argparse
import hashlib
import json
import math
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SYSTEMS = {"d": ("eH2", 2), "He3": ("eHe3", 3), "He4": ("eHe4", 4), "C12": ("eC12", 12)}  # as BeAGLE's campaign datasets
JPSI = {"ee": "e+ e-", "mumu": "mu+ mu-", "ll": "e+ e- or mu+ mu-"}
CONTENT = {  # final state in the order it is written, for the README
    "genQE": "scattered electron, leading (struck) nucleon, recoil nucleon, A-2 remnant if bound",
    "genQE_FSI": "scattered electron, nucleons and pions after GENIE's cascade, residual nucleus",
    "genQE_3N_FSI": "scattered electron, then the nucleons (after GENIE's cascade without -n); the A-3 remnant is not written",
    "genElectro": "scattered electron, outgoing (struck) nucleon, recoil nucleon, A-2 remnant if bound, and the positive "
                  "and negative lepton of the J/psi, which has status 2",
    "genDIS": "scattered electron, recoil nucleon, A-2 remnant if bound",
}

CPP = r"""
#include "HepMC3/Attribute.h"
#include "HepMC3/GenCrossSection.h"
#include "HepMC3/GenEvent.h"
#include "HepMC3/GenParticle.h"
#include "HepMC3/GenRunInfo.h"
#include "HepMC3/ReaderAscii.h"
#include "HepMC3/ReaderRootTree.h"
#include "HepMC3/WriterRootTree.h"
#include <cmath>
#include <stdexcept>
struct CampaignFile { std::string name; long events; double sumw; };
// Split one run into ROOT tree files of at most per_file events, base + "_run%03d" from index first on, with the
// dataset's cross section in every event, and these tools and attributes added to the run header.
std::vector<CampaignFile> campaign_write(const std::string& in, const std::string& base, int first, long per_file,
                                         double xs, double xs_err, long accepted, long attempted,
                                         const std::vector<std::vector<std::string>>& tools,
                                         const std::vector<std::vector<std::string>>& attributes) {
  using namespace HepMC3;
  ReaderAscii rd(in);
  std::vector<CampaignFile> files;
  std::unique_ptr<WriterRootTree> wr;
  GenEvent ev;
  while (rd.read_event(ev) && !rd.failed()) {
    if (!wr) {
      auto run = rd.run_info();
      for (auto& t : tools) run->tools().push_back({t[0], t[1], t[2]});
      for (auto& a : attributes) run->add_attribute(a[0], std::make_shared<StringAttribute>(a[1]));
    }
    if (!wr || files.back().events == per_file) {
      if (wr) wr->close();
      files.push_back({Form("%s_run%03d.hepmc3.tree.root", base.c_str(), first + int(files.size())), 0, 0.});
      wr = std::make_unique<WriterRootTree>(files.back().name, rd.run_info());
      if (wr->failed()) throw std::runtime_error("cannot write " + files.back().name);
    }
    auto cs = std::make_shared<GenCrossSection>();
    ev.set_cross_section(cs);
    cs->set_cross_section(xs, xs_err, accepted, attempted);
    wr->write_event(ev);
    files.back().events++;
    files.back().sumw += ev.weight();
  }
  if (wr) wr->close();
  return files;
}
// Read a file back: events, sum of weights, and that every event has its beams and cross section.
CampaignFile campaign_check(const std::string& name, double xs) {
  using namespace HepMC3;
  ReaderRootTree rd(name);
  CampaignFile f{name, 0, 0.};
  GenEvent ev;
  while (rd.read_event(ev) && !rd.failed()) {
    int electron = 0, nucleon = 0;
    for (auto& p : ev.particles())
      if (p->status() == 4) { electron += p->pid() == 11; nucleon += p->pid() == 2212 || p->pid() == 2112; }
    if (electron != 1 || nucleon != 1) throw std::runtime_error(name + ": an event without one electron and one nucleon beam");
    if (!ev.cross_section() || std::abs(ev.cross_section()->xsec() / xs - 1) > 1e-6) throw std::runtime_error(name + ": wrong cross section");
    f.events++;
    f.sumw += ev.weight();
  }
  rd.close();
  return f;
}
"""


def git(*args):
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True).stdout.strip()


def process_of(generator):
    """Process label from the generator and its flags."""
    prog, flags = generator[0], generator[1:]
    fsi = "" if "-n" in flags or not prog.endswith("_FSI") else "-FSI"
    if prog == "genQE" or prog == "genQE_FSI":
        return ("MF-QE" if "-F" in flags else "SRC-QE") + fsi
    return {"genQE_3N_FSI": "3N-QE" + fsi, "genDIS": "SRC-DIS", "genElectro": "SRC-JPSI"}[prog]


def read_run(d):
    """What identifies and normalizes one run_eic_sim.sh run."""
    if not (d / "ab.hepmc").is_file() or not (d / "run.json").is_file():
        sys.exit(f"{d}: no ab.hepmc and run.json; make it with run_eic_sim.sh --stage hepmc")
    r = json.loads((d / "run.json").read_text())
    c = r["converter"]
    if not r["beam_nucleon"]:
        sys.exit(f"{d}: made with --no-beam-nucleon; EICrecon needs the nucleon beam particle")
    if not c["attempts"]:
        sys.exit(f"{d}: the number of attempts is unknown, so the sample has no cross section")
    if c.get("note"):
        sys.exit(f"{d}: {c['note']}")
    commit, modified = r["gcf"][0], int(r["gcf"][1].split("=")[1])
    soft = r["container"]
    same = {"generator": r["generator"], "beams": r["beams"], "ion": r["ion"], "q2": r["q2_range_GeV2"], "cuts": c["cuts"],
            "deexcitation": bool(r["deexcitation"]),
            "hadronization": {k: r["hadronization"][k] for k in ("pythia", "mean_kT2_GeV2")} if r.get("hadronization") else None, "genie": (r["genie"] or {}).get("hN_compound_nucleus"),
            "phase_space": (r.get("phase_space") or [])[1:], "jpsi_decay": c.get("jpsi_decay"),
            "abconv_preset": r["abconv_preset"], "afterburner": soft.get("container_afterburner"),
            "geant4": soft.get("geant4") if r["deexcitation"] else None, "commit": commit}
    command = re.sub(r"(^| )\S*/(gen\w+) ", r"\1\2 ", " " + r["generator"][0] + " " + (r["generator_command"] or "")).split()
    return {"dir": d, "same": same, "seed": r["genQE_seed"], "modified": modified, "attempts": int(c["attempts"]),
            "events": c["events_written"], "sumw": c["sum_weight_written"], "sumw2": c["sum_weight2_written"],
            "unweight": c["unweight"], "abconv_seed": r["abconv_seed"], "command": " ".join(command), "record": r}


def check_version(runs, tag, dev):
    commits = {r["same"]["commit"] for r in runs}
    if len(commits) > 1:
        sys.exit("the runs come from different commits: " + ", ".join(sorted(commits)))
    commit = commits.pop()
    if dev:
        return f"GCFdev-{commit[:8]}"
    if not re.fullmatch(r"GCF\d+\.\d+\.\d+", tag or ""):
        sys.exit("--tag must be a release tag GCF<major>.<minor>.<patch> (or use --dev for a test)")
    if git("rev-list", "-n1", tag) != commit:
        sys.exit(f"tag {tag} is not at {commit}, the commit the events were generated with")
    if any(r["modified"] for r in runs):
        sys.exit("events generated from a tree with uncommitted changes can't be released: commit, tag and regenerate")
    return tag


def readme(process, tag, datasets, commit):
    d0 = datasets[0]
    s = d0["runs"][0]["same"]
    prog = s["generator"][0]
    out = [f"# {tag} {process}", "",
           "Electron scattering from nucleons in short-range-correlated pairs or the mean field, from the Generalized Contact "
           f"Formalism generator [GCF_with3N](https://github.com/tom-bleher/GCF_with3N), release `{tag}` (`{commit}`).", "",
           "## Files", "",
           "| System | Beams | Q2 [GeV2] | Files | Events | Equivalent equal-weight events | Cross section [pb per nucleus] |",
           "|---|---|---|---|---|---|---|"]
    for d in datasets:
        out.append(f"| {d['system']} | {d['beams']} | {d['q2'][0]:g}-{d['q2'][1]:g} | {len(d['files'])} | {d['events']} | "
                   f"{d['n_eff']:.0f} | {d['sigma_pb']:.4g} +- {d['sigma_err_pb']:.1g} |")
    cuts = s["cuts"]
    out += ["", "Q2 ranges of one system and beam setting don't overlap: add them.", "", "## Normalization", "",
            "The events are weighted; simulation and reconstruction carry the weight in `EventHeader.weight`. For a Q2 range, the "
            "expected number of events passing a selection is", "",
            "    N = L * sigma * sum(weight of selected events) / sum(weight of all processed events)", "",
            "with sigma from the table (also the `GenCrossSection` of every event, in pb) and L the luminosity **per nucleus**. "
            "ePIC quotes luminosity per nucleon, which is A times larger: " +
            ", ".join(f"1 fb^-1 per nucleon is {1000 / SYSTEMS[i][1]:.4g} pb^-1 per nucleus for {SYSTEMS[i][0]}"
                      for i in dict.fromkeys(d["runs"][0]["same"]["ion"] for d in datasets)) + ".", "",
            "No transparency or other final-state interaction factor is applied." if "FSI" not in process else
            "GENIE's hN cascade absorbs and rescatters nucleons event by event; apply no transparency factor.", "",
            "## Event record", "",
            "- Beams (status 4): the electron, the nucleus, and the struck nucleon's species with the nucleus momentum / A, which "
            "EICrecon takes as the hadron beam. The nucleon's Fermi motion is not in its momentum.",
            f"- Final state (status 1), in this order: {CONTENT[prog]}."
            + (" The struck nucleon's hadrons follow, as daughters of a string (PDG 92, status 3)." if s["hadronization"] else
               " **The hadrons of the struck nucleon are not in the event.**" if prog == "genDIS" else "")
            + (" With de-excitation the remnant has status 3 and its products follow." if s["deexcitation"] else ""),
            "- `struck_nucleon_pdg` (event attribute) is the nucleon the electron hit.", "",
            "## Steps", "",
            f"1. Generation in the rest frame of the nucleus with `{prog}`, uniformly in Q2 within its range, "
            + (f"keeping xB > {cuts['xb_min']}." if cuts["xb_min"] is not None else
               f"with {', '.join(s['phase_space'])} GeV (photon energy)." if s["phase_space"] else
               "with genDIS's own limits 0.3 < xB < 0.7 and W > 2 GeV." if prog == "genDIS" else "without an xB cut."),
            "2. `tools/gcf2hepmc.py`: boost to the head-on collider frame"
            + (f"; decay of the J/psi to {JPSI[s['jpsi_decay']['channels']]} with its polar angle from s-channel helicity conservation, and "
               f"the branching ratio {s['jpsi_decay']['branching_ratio_in_weight']:.4f} in the weights and the cross section"
               if s["jpsi_decay"] else "")
            + ("; events kept with probability min(1, w / w_ref) at weight max(w, w_ref), which evens out the weights "
               "without changing cross sections." if d0["runs"][0]["unweight"] else "."),
            "3. " + (f"Hadronization of the struck nucleon with Pythia {s['hadronization']['pythia']} string fragmentation "
                     f"(`tools/hadronize`, <kT2> = {s['hadronization']['mean_kT2_GeV2']} GeV2). " if s["hadronization"] else "")
            + (f"De-excitation of the remnant with Geant4 {s['geant4']} (`tools/deexcite`)." if s["deexcitation"] else "No de-excitation of the remnant."),
            f"4. Beam effects (crossing angle, divergence, bunch lengths, crabbing) with the "
            f"[afterburner](https://github.com/eic/afterburner) {s['afterburner']}: "
            + ", ".join(f"`{p}` for {b}" for b, p in dict.fromkeys((d["beams"], d["runs"][0]["same"]["abconv_preset"]) for d in datasets))
            + ". **Already applied: don't run the afterburner again.**",
            "5. `tools/add_beam_nucleon.py`: the nucleon beam particle.",
            "6. `tools/campaign_files.py`: these files.", "",
            "All of it is `tools/run_eic_sim.sh --stage hepmc` followed by `tools/campaign_files.py`. The generator commands, with "
            "`ps.txt` holding the phase space:", "", "```"]
    out += [f"{r['command']}   # {d['system']} {d['beams']}, {', '.join([f"QSq {d['q2'][0]:g} {d['q2'][1]:g}", *d['runs'][0]['same']['phase_space']])}" for d in datasets for r in d["runs"]]
    out += ["```", "", "`manifest.json` has the full record of every run and the checksum of every file."]
    return "\n".join(out) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("runs", nargs="+", type=Path, help="run directories of run_eic_sim.sh --stage hepmc (or all)")
    ap.add_argument("--out", type=Path, required=True, help="campaign directory to write into")
    ap.add_argument("--tag", help="release tag, GCF<major>.<minor>.<patch>, at the commit that generated the runs")
    ap.add_argument("--dev", action="store_true", help="test files, named after the commit instead of a release")
    ap.add_argument("--process", help="process label (default from the generator: SRC-QE, MF-QE, 3N-QE, SRC-DIS, SRC-JPSI, with -FSI)")
    ap.add_argument("--events-per-file", type=int, default=10000, help="at most this many; a run's files are of equal size")
    args = ap.parse_args()
    if args.events_per_file < 1:
        ap.error("--events-per-file must be positive")
    runs = [read_run(d) for d in args.runs]
    empty = [str(r["dir"]) for r in runs if not r["events"]]
    if empty:
        sys.exit("no events in " + ", ".join(empty))
    tag = check_version(runs, args.tag, args.dev)

    processes = {args.process or process_of(r["same"]["generator"]) for r in runs}
    if len(processes) > 1:
        sys.exit("one process at a time: " + ", ".join(sorted(processes)))
    process = processes.pop()
    top = args.out / process / tag
    if top.exists():
        sys.exit(f"{top} exists: released files are never rewritten; use a new tag or directory")

    groups = {}
    for r in runs:
        groups.setdefault((r["same"]["ion"], r["same"]["beams"], *r["same"]["q2"]), []).append(r)
    spans = {}
    for (ion, beams, lo, hi), rs in sorted(groups.items()):
        for other in rs[1:]:
            diff = [k for k in rs[0]["same"] if rs[0]["same"][k] != other["same"][k]]
            if diff:
                sys.exit(f"{rs[0]['dir']} and {other['dir']} are the same dataset but differ in {', '.join(diff)}")
        if len({r["seed"] for r in rs}) < len(rs):
            sys.exit(f"runs of {beams} {ion} Q2 {lo:g}-{hi:g} share a seed: they are the same events")
        if any(lo < b and a < hi for a, b in spans.setdefault((ion, beams), [])):
            sys.exit(f"Q2 range {lo:g}-{hi:g} of {beams} {ion} overlaps another: events would count twice")
        spans[ion, beams].append((lo, hi))

    import ROOT
    for lib in ("libHepMC3", "libHepMC3rootIO"):
        ROOT.gSystem.Load(lib)
    if not ROOT.gInterpreter.Declare(CPP):
        sys.exit("HepMC3 with ROOT I/O not found: run inside eic-shell")

    def strings(rows):
        out = ROOT.std.vector("std::vector<std::string>")()
        for row in rows:
            out.push_back(ROOT.std.vector("std::string")([str(x) for x in row]))
        return out

    datasets = []
    for (ion, beams, lo, hi), rs in sorted(groups.items()):
        system = SYSTEMS[ion][0]
        attempts, events = sum(r["attempts"] for r in rs), sum(r["events"] for r in rs)
        sumw, sumw2 = sum(r["sumw"] for r in rs), sum(r["sumw2"] for r in rs)
        sigma, err = 1e3 * sumw / attempts, 1e3 * math.sqrt(sumw2) / attempts  # nb -> pb
        q2 = f"q2_{lo:g}to{hi:g}"
        where = top / system / beams / q2
        where.mkdir(parents=True)
        files = []
        for r in rs:
            s = r["same"]
            tools = [("abconv", s["afterburner"], "crossing angle and beam effects")]
            if s["deexcitation"]:
                tools.insert(0, ("deexcite", s["geant4"], "Geant4 de-excitation of the nuclear remnant"))
            tools.append(("campaign_files.py", tag, "ePIC campaign files"))
            # abconv fills its beam attributes with those of another setting (18 GeV, PDG 11 for both): put ours
            e_beam, p_beam = s["beams"].split("x")
            attributes = {"afterburner_config_name": s["abconv_preset"], "electron_beam_energy": e_beam, "electron_beam_pdg": 11,
                          "ion_beam_energy": p_beam, "ion_beam_pdg": r["record"]["converter"]["beams"]["ion_pdg"],
                          "gcf_cross_section": "of the events of this dataset, pb per nucleus"}
            per_file = math.ceil(r["events"] / math.ceil(r["events"] / args.events_per_file))  # equal files, no small last one
            made = ROOT.campaign_write(str(r["dir"] / "ab.hepmc"), str(where / f"{tag}_{process}_{system}_{beams}_{q2}"),
                                       len(files) + 1, per_file, sigma, err, events, attempts,
                                       strings(tools), strings(attributes.items()))
            n, w = sum(f.events for f in made), sum(f.sumw for f in made)
            if n != r["events"] or abs(w / r["sumw"] - 1) > 1e-6:
                sys.exit(f"{r['dir']}: wrote {n} events with weight {w:g}, expected {r['events']} and {r['sumw']:g}")
            for f in made:
                name, back = Path(str(f.name)), ROOT.campaign_check(f.name, sigma)
                if back.events != f.events or abs(back.sumw / f.sumw - 1) > 1e-9:
                    sys.exit(f"{name}: reads back as {back.events} events, weight {back.sumw:g}; wrote {f.events}, {f.sumw:g}")
                files.append({"file": str(name.relative_to(top)), "events": int(f.events), "sum_weight": f.sumw, "seed": r["seed"],
                              "bytes": name.stat().st_size, "sha256": hashlib.sha256(name.read_bytes()).hexdigest()})
        datasets.append({"system": system, "beams": beams, "q2": [lo, hi], "events": events, "attempts": attempts,
                         "n_eff": sumw**2 / sumw2, "sigma_pb": sigma, "sigma_err_pb": err, "files": files, "runs": rs})
        print(f"{where}: {len(files)} files, {events} events, {sigma:.4g} +- {err:.1g} pb per nucleus")

    commit = runs[0]["same"]["commit"]
    (top / "README.md").write_text(readme(process, tag, datasets, commit))
    (top / "manifest.json").write_text(json.dumps(
        {"tag": tag, "commit": commit, "process": process, "cross_section": "pb per nucleus, of the events written",
         "datasets": [{**{k: v for k, v in d.items() if k != "runs"}, "runs": [r["record"] for r in d["runs"]]} for d in datasets]},
        indent=1) + "\n")
    print(f"wrote {top}/README.md and manifest.json")


if __name__ == "__main__":
    main()
