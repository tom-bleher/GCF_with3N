#!/usr/bin/env python3
"""Add the per-nucleon beam particle EICrecon needs to afterburned GCF events (#158).

    add_beam_nucleon.py IN.hepmc3 OUT.hepmc3

EICrecon takes the hadron beam from the status-4 protons and neutrons only (Beam.h), so with the nucleus as the
only hadron beam its beam-dependent outputs (InclusiveKinematics*, HadronicFinalState, the Breit frame) are empty.
As in ePIC's nuclear samples, each event gets an 'active nucleon': a status-4 nucleon along the (crossed, smeared)
nucleus beam with the nucleus momentum / A, as a second incoming particle of the beam vertex. It is a proton or a
neutron as the electron hit one or the other (event attribute struck_nucleon_pdg of gcf2hepmc.py; a proton without
it). It runs after abconv, which accepts exactly two beam particles. Run inside eic-shell (HepMC3 through ROOT).

Caveat: the Roman Pot / OMD matrix reconstruction then finds a beam momentum (41 GeV/c at 5x41) and applies the
proton-beam matrix for it, which does not describe the ion beamline: ForwardRomanPot*RecParticles and
ForwardOffMRecParticles are not valid for these runs. At a momentum it has no matrix for (110 and 166 GeV/c) the
Roman Pot polynomial reconstruction logs "No valid beam energy found" for every event and writes nothing; eicrecon
carries on. The GCF analysis uses the hits only.
"""
import ctypes
import sys

import ROOT

M_P, M_N = 0.93827208816, 0.93956542052
ROOT.gSystem.Load("libHepMC3")
ROOT.gInterpreter.Declare(r"""
#include "HepMC3/Attribute.h"
#include "HepMC3/ReaderAscii.h"
#include "HepMC3/WriterAscii.h"
#include "HepMC3/GenEvent.h"
#include "HepMC3/GenParticle.h"
#include "HepMC3/GenVertex.h"
#include <cmath>
#include <stdexcept>
long add_beam_nucleon(const char* in, const char* out, double m_p, double m_n, long* n_neutron) {
  using namespace HepMC3;
  ReaderAscii rd(in);
  WriterAscii* wr = nullptr;
  GenEvent ev;
  long n = 0;
  while (rd.read_event(ev) && !rd.failed()) {
    if (!wr) wr = new WriterAscii(out, rd.run_info());
    GenParticlePtr ion;
    int n_beam = 0;
    for (auto& p : ev.particles())
      if (p->status() == 4) { n_beam++; if (p->pid() > 1000000000) ion = p; }
    if (!ion || n_beam != 2) throw std::runtime_error("event without exactly one nucleus and one electron beam");
    const int a = (ion->pid() / 10) % 1000;
    const FourVector P = ion->momentum();
    const double px = P.px() / a, py = P.py() / a, pz = P.pz() / a;
    const auto struck = ev.attribute<IntAttribute>("struck_nucleon_pdg");
    const int pdg = struck ? struck->value() : 2212;
    if (pdg != 2212 && pdg != 2112) throw std::runtime_error("struck_nucleon_pdg is neither proton nor neutron");
    const double m = pdg == 2212 ? m_p : m_n;
    *n_neutron += pdg == 2112;
    auto nuc = std::make_shared<GenParticle>(FourVector(px, py, pz, std::sqrt(px * px + py * py + pz * pz + m * m)), pdg, 4);
    nuc->set_generated_mass(m);
    if (!ion->end_vertex()) throw std::runtime_error("nucleus beam has no vertex");
    ion->end_vertex()->add_particle_in(nuc);
    wr->write_event(ev);
    n++;
  }
  if (wr) wr->close();
  return n;
}
""")
if len(sys.argv) != 3:
    sys.exit(__doc__)
neutrons = ctypes.c_long(0)
n = ROOT.add_beam_nucleon(sys.argv[1], sys.argv[2], M_P, M_N, neutrons)
if n <= 0:
    sys.exit(f"add_beam_nucleon: no events in {sys.argv[1]}")
print(f"add_beam_nucleon: {n} events, active-nucleon beam added ({n - neutrons.value} proton, {neutrons.value} neutron)")
