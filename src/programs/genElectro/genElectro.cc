#include <iostream>
#include <unistd.h>
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TParameter.h"
#include "electroGenerator.hh"
#include "constants.hh"
#include "helpers.hh"

using namespace std;

int nEvents;
UInt_t seed = 0;
TFile * outfile;
bool verbose = false;
double Ebeam;
TVector3 boost_vector;
gcfNucleus * myInfo;
TRandom3 * myRand;
photoCrossSection * myCS;
electroGenerator * myGen;
TTree * outtree;

// Tree variables
Double_t pe[3], q[3], pMeson[3], pBaryon[3], pRec[3], pAm2[3];
Double_t weight, r, nu, mAm2;
Int_t meson_type, baryon_type, lead_type, rec_type;

void Usage()
{
  cerr << "Usage: ./genElectro <Z> <N> <Beam energy (GeV)> <path/to/output.root> <# of events>\n\n"
       << "Optional flags:\n"
       << "-v: Verbose\n"
       << "-P: Use text file to specify phase space\n"
       << "-S: Random seed (positive integer; default 0 = random, printed at start)\n"
       << "-h: Print this message and exit\n\n\n";
}

bool init(int argc, char ** argv)
{
  int numargs = 6;
 
  if (argc < numargs)
    {
      Usage();
      return false;
    }

  // Read in the arguments
  int Z = atoi(argv[1]);
  int N = atoi(argv[2]);
  Ebeam = atof(argv[3]);
  outfile = new TFile(argv[4],"RECREATE");
  nEvents = atoi(argv[5]);

  // Optional flags
  bool custom_ps = false;
  char * phase_space;
  char * uType = (char *)"AV18";
  if ((Z == 1) and (N == 1))
    uType = (char *)"AV18_deut";
  
  int c;
  while ((c = getopt (argc-numargs+1, &argv[numargs-1], "vP:S:h")) != -1)
    switch(c)
      {
	
      case 'v':
	verbose = true;
	break;
      case 'P':
	custom_ps = true;
	phase_space = optarg;
	break;
      case 'S':
	seed = strtoul(optarg, nullptr, 10);
	break;
      case 'h':
	Usage();
	return false;
      default:
	abort();
	
      }

  // Initialize objects
  myInfo = new gcfNucleus(Z,N,uType);
  // Seed 0 (the default) draws a fresh seed; print and store it either way so
  // any run can be reproduced.
  if (seed == 0) { TRandom3 seeder(0); seed = 1 + seeder.Integer(0xfffffffe); }
  cout << "Random seed: " << seed << "\n";
  myRand = new TRandom3(seed);
  myCS = new photoCrossSection();
  
  // Initialize generator
  myGen = new electroGenerator(Ebeam, myInfo, myCS, myRand);
  if ((Z == 1) and (N == 1))
    myGen->set_deuteron();
  if (custom_ps)
    myGen->parse_phase_space_file(phase_space);

  // Set up the tree
  outfile->cd();
  outtree = new TTree("genTbuffer","Generator Tree");
  outtree->Branch("meson_type",&meson_type,"meson_type/I");
  outtree->Branch("baryon_type",&baryon_type,"baryon_type/I");
  outtree->Branch("lead_type",&lead_type,"lead_type/I");
  outtree->Branch("rec_type",&rec_type,"rec_type/I");
  outtree->Branch("pe",pe,"pe[3]/D");
  outtree->Branch("q",q,"q[3]/D");
  outtree->Branch("nu",&nu,"nu/D");
  outtree->Branch("pMeson",pMeson,"pMeson[3]/D");
  outtree->Branch("pBaryon",pBaryon,"pBaryon[3]/D");
  outtree->Branch("pRec",pRec,"pRec[3]/D");
  outtree->Branch("pAm2",pAm2,"pAm2[3]/D");
  outtree->Branch("mAm2",&mAm2,"mAm2/D");
  outtree->Branch("r",&r,"r/D");
  outtree->Branch("weight",&weight,"weight/D");
  
  return true;
  
}

void evnt(int event)
{

  TLorentzVector vk;
  TLorentzVector vMeson;
  TLorentzVector vBaryon;
  TLorentzVector vRec;
  TLorentzVector vAm2;

  myGen->generate_event(weight, meson_type, baryon_type, lead_type, rec_type, vk, vMeson, vBaryon, vRec, vAm2, r);

  pe[0] = vk.X();
  pe[1] = vk.Y();
  pe[2] = vk.Z();
  q[0] = -vk.X();
  q[1] = -vk.Y();
  q[2] = Ebeam - vk.Z();
  nu = Ebeam - vk.T();
  pMeson[0] = vMeson.X();
  pMeson[1] = vMeson.Y();
  pMeson[2] = vMeson.Z();
  pBaryon[0] = vBaryon.X();
  pBaryon[1] = vBaryon.Y();
  pBaryon[2] = vBaryon.Z();
  pRec[0] = vRec.X();
  pRec[1] = vRec.Y();
  pRec[2] = vRec.Z();
  pAm2[0] = vAm2.X();
  pAm2[1] = vAm2.Y();
  pAm2[2] = vAm2.Z();
  mAm2 = sqrt(max(vAm2.M2(), 0.));

  if (weight > 0.)
    outtree->Fill();
  
}

void fini()
{
  outtree->SetName("genT");
  outtree->Write();
  // attempts (exactly nEvents; only weight > 0 is stored) for per-attempt normalization, and the seed
  TH1D hAttempts("hAttempts", "generation attempts", 1, 0., 1.);
  hAttempts.SetBinContent(1, (double)nEvents);
  hAttempts.Write();
  TParameter<Long64_t>("seed", seed).Write();
  outfile->Delete("genTbuffer;*");
  outfile->Close();
}

int main(int argc, char ** argv)
{

  if (not init(argc,argv))
    return -1;

  for (int event=0; event < nEvents; event++)
    {
      if ((event %100000==0) && (verbose))
	cout << "Working on event " << event << "\n";

      evnt(event);
    }

  fini();
  
  return 0;
  
}
