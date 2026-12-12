// Hadronize the struck system of genDIS events with Pythia 8's string fragmentation.
//
//   hadronize IN.hepmc3 OUT.hepmc3 [--seed S] [--kt2 GeV2] [--json OUT.json]
//
// genDIS gives the struck nucleon + virtual photon as one four-momentum, the nucleon's species and the flavour of the
// struck quark. gcf2hepmc.py --struck-system writes it as a status 3 particle with PDG code 92 (a string) and the
// attribute "struck_quark" (a PDG code). Here it becomes, in its rest frame and back to back along the photon,
//
//   u or d quark   the quark and the diquark left of the nucleon. ud is the spin 0 state 3 times out of 4 (SU(6)), uu
//                  and dd always spin 1. Sea u and d quarks are treated as valence quarks: they can't be told apart.
//   any other      the quark or antiquark, and as remnant its partner from a gluon splitting, a quark and a diquark of
//                  the nucleon, at equal velocities. One string joins the struck (anti)quark to the remnant (anti)
//                  colour it matches, the other joins the rest and usually makes one hadron.
//
// with a Gaussian transverse momentum of the struck quark relative to the photon, <kT^2> = 0.25 GeV^2 (Anselmino et
// al., PRD 71, 074006), and is hadronized with Pythia's default (Monash) tune. Hadrons with c tau < 10 mm decay here,
// the others in Geant4, as in ePIC's other event samples. There is no parton shower and there are no nuclear effects
// on the hadrons: with Q^2 and W of a few GeV most of the final state is the string's, but nucleon resonances and the
// broadening at high Q^2 are absent.
//
// The hadrons are appended after all other particles as status 1 daughters of the struck system, so the order of the
// other final-state particles is unchanged. Charge, baryon number and four-momentum are conserved.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "HepMC3/Attribute.h"
#include "HepMC3/GenEvent.h"
#include "HepMC3/GenParticle.h"
#include "HepMC3/GenRunInfo.h"
#include "HepMC3/GenVertex.h"
#include "HepMC3/ReaderAscii.h"
#include "HepMC3/WriterAscii.h"
#include "Pythia8/Pythia.h"

using namespace HepMC3;
using Pythia8::RotBstMatrix;
using Pythia8::Vec4;

namespace {

constexpr int STRING = 92;
constexpr int MAX_TRIES = 50;

void usage() { std::cerr << "usage: hadronize IN.hepmc3 OUT.hepmc3 [--seed S] [--kt2 GeV2] [--json OUT.json]\n"; }

struct Parton { int pid, col, acol; double m; };

// The struck quark (first) and the pieces of the remnant, with colours that make each string a singlet.
std::vector<Parton> partons(int quark, bool proton, Pythia8::Pythia& py) {
  auto m0 = [&](int id) { return py.particleData.m0(id); };
  const int major = proton ? 2 : 1, minor = proton ? 1 : 2;  // uud or ddu
  const int ud = py.rndm.flat() < 0.75 ? 2101 : 2103, pair = proton ? 2203 : 1103;
  if (quark == major) return {{quark, 101, 0, m0(quark)}, {ud, 0, 101, m0(ud)}};
  if (quark == minor) return {{quark, 101, 0, m0(quark)}, {pair, 0, 101, m0(pair)}};
  // sea: one of the three valence quarks and the diquark of the other two
  const bool take_minor = py.rndm.flat() < 1. / 3.;
  const int val = take_minor ? minor : major, diq = take_minor ? pair : ud;
  if (quark > 0)  // q -- diquark, valence quark -- partner antiquark
    return {{quark, 101, 0, m0(quark)}, {diq, 0, 101, m0(diq)}, {val, 102, 0, m0(val)}, {-quark, 0, 102, m0(quark)}};
  return {{quark, 0, 101, m0(quark)}, {val, 101, 0, m0(val)}, {-quark, 102, 0, m0(quark)}, {diq, 0, 102, m0(diq)}};
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) { usage(); return 2; }
  const std::string in = argv[1], out = argv[2];
  std::string json = out + ".json";
  long seed = 1;
  double kt2 = 0.25;
  for (int i = 3; i < argc; i++) {
    const std::string a = argv[i];
    if (a == "--seed" && i + 1 < argc) seed = std::atol(argv[++i]);
    else if (a == "--kt2" && i + 1 < argc) kt2 = std::atof(argv[++i]);
    else if (a == "--json" && i + 1 < argc) json = argv[++i];
    else { usage(); return 2; }
  }

  Pythia8::Pythia py("", false);
  for (const std::string& s : {std::string("ProcessLevel:all = off"), std::string("Print:quiet = on"),
                               std::string("Next:numberShowEvent = 0"), std::string("ParticleDecays:limitTau0 = on"),
                               std::string("ParticleDecays:tau0Max = 10."), std::string("Random:setSeed = on"),
                               "Random:seed = " + std::to_string(1 + std::labs(seed) % 900000000)})
    if (!py.readString(s)) { std::cerr << "hadronize: Pythia rejects " << s << "\n"; return 3; }
  if (!py.init()) { std::cerr << "hadronize: Pythia does not initialize\n"; return 3; }
  char version_[16];
  std::snprintf(version_, sizeof version_, "%.3f", py.settings.parm("Pythia:versionNumber"));
  const std::string version = version_;

  ReaderAscii reader(in);
  if (reader.failed()) { std::cerr << "hadronize: cannot read " << in << "\n"; return 3; }
  WriterAscii* writer = nullptr;

  long n_events = 0, n_retried = 0, n_valence = 0, n_hadrons = 0, n_charged = 0;
  double max_dp = 0, sum_w = 0, min_w = 1e9, max_w = 0;
  std::map<int, long> quarks, products;
  GenEvent evt(Units::GEV, Units::MM);
  while (true) {
    reader.read_event(evt);
    if (reader.failed()) break;
    if (!writer) {
      reader.run_info()->tools().push_back({"hadronize", "Pythia " + version, "string fragmentation of the struck nucleon"});
      writer = new WriterAscii(out, reader.run_info());
    }
    evt.set_units(Units::GEV, Units::MM);
    n_events++;

    GenParticlePtr sys, beam, scattered;
    for (auto& p : evt.particles()) {
      if (p->pid() == STRING && p->status() == 3 && !sys) sys = p;
      if (p->pid() == 11 && p->status() == 4 && !beam) beam = p;
      if (p->pid() == 11 && p->status() == 1 && !scattered) scattered = p;
    }
    const auto flavour = sys ? sys->attribute<IntAttribute>("struck_quark") : nullptr;
    const auto nucleon = evt.attribute<IntAttribute>("struck_nucleon_pdg");
    if (!flavour || !nucleon || !beam || !scattered) {
      std::cerr << "hadronize: event " << evt.event_number() << " has no struck system (gcf2hepmc.py --struck-system)\n";
      return 3;
    }
    int quark = flavour->value();
    const bool proton = nucleon->value() == 2212;
    const auto vec = [](const FourVector& v) { return Vec4(v.px(), v.py(), v.pz(), v.e()); };
    const double w = sys->generated_mass();
    Vec4 P = vec(sys->momentum());
    P.e(std::sqrt(P.pAbs2() + w * w));
    sum_w += w; min_w = std::min(min_w, w); max_w = std::max(max_w, w);

    // rest frame of the struck system, with the photon along z
    Vec4 q = vec(beam->momentum()) - vec(scattered->momentum());
    q.bstback(P);
    RotBstMatrix to_lab;
    to_lab.rot(q.theta(), q.phi());
    to_lab.bst(P);

    bool done = false;
    for (int attempt = 0; attempt < MAX_TRIES && !done; attempt++) {
      if (attempt == MAX_TRIES / 2 && (quark < 0 || quark > 2)) {
        quark = proton ? 2 : 1;  // W too low for the sea quark's remnant (charm, mostly)
        n_valence++;
      }
      const auto ps = partons(quark, proton, py);
      double m_rem = 0;
      for (size_t i = 1; i < ps.size(); i++) m_rem += ps[i].m;
      const double m_q = ps[0].m;
      if (w <= m_q + m_rem) continue;
      const double p = 0.5 / w * std::sqrt((w * w - (m_q + m_rem) * (m_q + m_rem)) * (w * w - (m_q - m_rem) * (m_q - m_rem)));
      const double kt = std::sqrt(-kt2 * std::log(py.rndm.flat()));  // exp(-kT^2 / <kT^2>)
      if (kt >= p) continue;
      const double phi = 2 * M_PI * py.rndm.flat(), pz = std::sqrt(p * p - kt * kt);
      py.event.reset();
      for (size_t i = 0; i < ps.size(); i++) {
        const double f = i == 0 ? 1. : -ps[i].m / m_rem;  // the remnant's pieces share its velocity
        const double x = f * kt * std::cos(phi), y = f * kt * std::sin(phi), z = f * pz;
        py.event.append(ps[i].pid, i == 0 ? 23 : 63, ps[i].col, ps[i].acol, x, y, z,
                        std::sqrt(x * x + y * y + z * z + ps[i].m * ps[i].m), ps[i].m);
      }
      done = py.next();
      n_retried += !done;
    }
    if (!done) {
      std::cerr << "hadronize: event " << evt.event_number() << " (W = " << w << " GeV, quark " << quark << ") does not hadronize\n";
      return 4;
    }
    quarks[quark]++;

    auto v = std::make_shared<GenVertex>(sys->production_vertex() ? sys->production_vertex()->position() : FourVector());
    v->add_particle_in(sys);
    evt.add_vertex(v);
    Vec4 sum;
    int charge3 = 0, baryon3 = 0;
    for (int i = 0; i < py.event.size(); i++) {
      const auto& h = py.event[i];
      if (!h.isFinal()) continue;
      Vec4 pl = h.p();
      pl.rotbst(to_lab);
      sum += h.p();
      charge3 += h.chargeType();
      baryon3 += h.particleDataEntry().baryonNumberType(h.id());
      auto gp = std::make_shared<GenParticle>(FourVector(pl.px(), pl.py(), pl.pz(), pl.e()), h.id(), 1);
      gp->set_generated_mass(h.m());
      v->add_particle_out(gp);
      products[h.id()]++;
      n_hadrons++;
      n_charged += h.isCharged();
    }
    max_dp = std::max({max_dp, std::fabs(sum.px()), std::fabs(sum.py()), std::fabs(sum.pz()), std::fabs(sum.e() - w)});
    if (charge3 != (proton ? 3 : 0) || baryon3 != 3) {
      std::cerr << "hadronize: event " << evt.event_number() << " does not conserve charge or baryon number\n";
      return 4;
    }
    writer->write_event(evt);
  }
  if (writer) writer->close();
  if (!n_events) { std::cerr << "hadronize: no events in " << in << "\n"; return 3; }

  auto table = [](const std::map<int, long>& m) {
    std::string s = "{";
    for (auto& [k, c] : m) s += (s.size() > 1 ? ", \"" : "\"") + std::to_string(k) + "\": " + std::to_string(c);
    return s + "}";
  };
  std::ofstream js(json);
  js << "{\n  \"input\": \"" << in << "\",\n  \"output\": \"" << out << "\",\n  \"seed\": " << seed << ",\n  \"pythia\": \"" << version
     << "\",\n  \"mean_kT2_GeV2\": " << kt2 << ",\n  \"events\": " << n_events << ",\n  \"W_GeV\": {\"min\": " << min_w
     << ", \"mean\": " << sum_w / n_events << ", \"max\": " << max_w << "},\n  \"failed_tries\": " << n_retried
     << ",\n  \"sea_quarks_replaced_by_valence\": " << n_valence << ",\n  \"mean_particles\": " << double(n_hadrons) / n_events
     << ",\n  \"mean_charged\": " << double(n_charged) / n_events << ",\n  \"max_4momentum_imbalance_rest_frame_GeV\": " << max_dp
     << ",\n  \"events_by_struck_quark\": " << table(quarks) << ",\n  \"products_by_pdg\": " << table(products) << "\n}\n";
  std::cout << "hadronize: " << n_events << " events, mean W " << sum_w / n_events << " GeV, " << double(n_charged) / n_events
            << " charged of " << double(n_hadrons) / n_events << " particles per event, max 4-momentum imbalance " << max_dp
            << " GeV, " << n_valence << " sea quarks replaced for lack of energy\n";
  if (max_dp > 1e-4) { std::cerr << "hadronize: four-momentum is not conserved\n"; return 4; }
  return 0;
}
