
// Sorting for Miniball Coulex data and building histograms
// Cuts are done in doppler.hh using function, doppler::Cut()
// Liam Gaffney (liam.gaffney@cern.ch) - 26/10/2016

#define g_clx_cxx

// Select settings by uncommenting one of the following:
// #define TWOPART 		// define to plot every 2p combination
// #define GEANG			// define for plotting Ge angles per
// cluster #define SPEDEGEOMETRY	// define to overwrite Spede angles with
// SpedeGeometry routine

#ifndef __SpedeGeometry_HH__
#include "SpedeGeometry.hh"
#endif
#ifndef hist_hh
#include "hists.hh"
#endif
#ifndef g_clx_hh
#include "g_clx.hh"
#endif


void g_clx::Loop(string outputfilename) {
  if (fChain == 0)
    return;

  // Output file name
  TFile *out = new TFile(outputfilename.c_str(), "RECREATE");

  // There are 8 clusters, each with 3 crystals.
  std::vector<Cluster> clusters = {};

  // Create doppler instance and set experimental parameters
  doppler dc;
  dc.ExpDefs(Zb, Ab, Zt, At, Eb, Ex, thick, depth, cddist, cdoffset, deadlayer,
             contaminant, spededist, Bcut, Tcut, srim, emit_outside_targ, usekin, usekinloss,
             calfile, intcalfile);

  dc.mbAngles(clusters); // re-define MB angles

  if (clusters.size() != 8) {
    std::cerr << "Failed to set crystal angles. " << std::endl;
    return;
  }

  if (print_angles) {
    std::cout << "Printing angles for Crystals: (theta, phi)." << std::endl;
    for (size_t i = 0; i < clusters.size(); i++) {
      std::cout << "Cluster " << i << "\n"
                << "\tCrystal 0 (" << clusters[i].crystals[0].theta << ", " << clusters[i].crystals[0].phi << ")\n"
                << "\tCrystal 1 (" << clusters[i].crystals[1].theta << ", " << clusters[i].crystals[1].phi << ")\n"
                << "\tCrystal 2 (" << clusters[i].crystals[2].theta << ", " << clusters[i].crystals[2].phi << ")\n"
                << std::endl;
    }
  }

  // Create stopping power curves from the srim output files
  // Comment out to use the default parameters in doppler.hh
  if (!dc.prepSP(true, true, true, true, false, false)) {
    cout << "Definition of stopping powers failed" << endl;
    return;
  }

  // Include errors on histograms (required for correct bg subtraction)
  TH1::SetDefaultSumw2();

  // Declare the histograms here and initialise!
  hists h;
  cout << "initializing hists" << endl;
  h.Initialise(dc);
  cout << "Hists initialized" << endl;

  // Particle-particle time difference (from tppdiff)
  h.Set_ppwin(100.);

  // Maximum strip number where recoils and projectiles are separable
  // Applicable mostly for inverse kinematics. To turn off, set to 16
  h.Set_maxrecoil(16);

  // Minimum strip number to define high CoM recoils
  // For normal kinematics, this is likely to be the limit of the safe condition
  // i.e. strips that are >= minrecoil are unsafe. Only low CoM solution is safe
  h.Set_minrecoil(0);

  // Loop over events
  cout << "Looping over events...\n";
  Int_t nbytes = 0, nbs = 0;
  Int_t skipFactor = 1;

  if (intcalfile.size() != 0) {
    if (dc.setupIntCal()) {
      cout << "Internal calibration has been setup." << endl;
    } else {
      cerr << "Failed to setup internal calibration." << endl;
      return;
    }
  }

  Long64_t evt_acc = 0;
  Long64_t evt_rej = 0;

  for (Long64_t jentry = 0; jentry < fChain->GetEntries() / skipFactor; jentry++) {
    bool result = false;
    Long64_t ientry = LoadTree(jentry);

    if (ientry < 0)
      break;

    nbs = fChain->GetEntry(jentry);
    nbytes += nbs;

    if (jentry % 5000 == 0) {
      cout << " " << jentry << "/" << fChain->GetEntries() << "  ("
           << jentry * 100. / fChain->GetEntries() << "%)    \r";
      cout << flush;
    }

    if (cluid > 8) {
      cout << "Unexpected cluid: " << cluid << endl;
      break;
    }

    // fill CLX tree according to standard convention

    // adjust MB angles according to cid, sid
    tha = dc.GetGTh(cid, sid);
    pha = dc.GetGPh(cid, sid);
    for (size_t j = 0; j < gcor_gen.size(); j++) {
      gcor_tha[j] = dc.GetGTh(gcor_cid[j], gcor_sid[j]);
      gcor_pha[j] = dc.GetGPh(gcor_cid[j], gcor_sid[j]);
    }

    result = h.FillTree(gen, tha, pha, cluid, cid, sid, // single gamma
                        gcor_gen, gcor_tha, gcor_pha, gcor_cluid, gcor_cid, gcor_sid, gcor_gtd, // correlated gamma
                        laser, pen, nf, nb, sector, det, td, p_time, ss_time, t1_time, cur_run_nbr); // particle info

    if (result)
      evt_acc++;
    else
      evt_rej++;
  }

  if (intcalfile.size() != 0)
    dc.freeIntCal();

  // Keep a tally of how many events are good/bad.
  std::cout << "Number of processed events: " << (evt_acc + evt_rej) << ".\n"
            << "Number of accepted events: " << evt_acc << ".\n"
            << "Numebr of rejected events: " << evt_rej << ".\n"
            << std::endl;

  out->Write();
}
