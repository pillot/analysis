#include <algorithm>
#include <array>
#include <cmath>
#include <chrono>
#include <filesystem>
#include <string>
#include <vector>

#include <fmt/format.h>

#include <TCanvas.h>
#include <TFile.h>
#include <TStyle.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include "DataFormatsMCH/Cluster.h"
#include "DataFormatsMCH/Digit.h"
#include "MCHBase/TrackBlock.h"

#include "CCDBUtils.h"
#include "ClusterUtils.h"
#include "DataUtils.h"
#include "DigitUtils.h"
#include "FitUtils.h"
#include "PreClusterUtils.h"

using o2::mch::Cluster;
using o2::mch::Digit;
using o2::mch::TrackParamStruct;

static constexpr double pi = 3.14159265358979323846;

//_________________________________________________________________________________________________
// run: run number
//
// inFile: root data file
//
// fitAsymm = true --> fit bending and non-bending cluster charge separately
//
// errorMode = "LS", "MLS", "MC", "MULT_X_Y_Z" or "const", combined with errorAlpha (see FitUtils.h)
// MULT_X_Y_Z uses sigma = X*sqrt(Q) + Y*Q + Z*Q*sqrt(Q), matching the TMC noise model syntax
//
// k3x and k3y: K3 parameters used to initialize the fit
//
// correctCharge = true --> use corrected precluster charges instead of raw charges to initialize the fit
//
// fix: fix (=1) or not (=0) each of the fit parameters (x, y, k3x, k3y, qBtot, qNBtot)
//
// minADC: select preclusters with all digit charges above this threshold (or reject them if minADC < 0)
//
// minADCFit: select preclusters with all digit charges from fit above this threshold (or reject them if minADCFit < 0)
//_________________________________________________________________________________________________
/// fit the digits attached to the selected preclusters with Mathieson functions.
/// store the new clusters together with the corresponding input data and fit results
/// in a subdirectory inFile__fit/ at the same location as inFile.
/// require the MCH mapping to be loaded: gSystem->Load("libO2MCHMappingImpl4")
//_________________________________________________________________________________________________
void ClusterFit(int run, std::string inFile, bool fitAsymm = true,
                std::string errorMode = "MLS", double errorAlpha = 1.,
                double k3x = 0.3, double k3y = 0.3, bool correctCharge = false,
                std::array<int, 6> fix = {0, 0, 1, 1, 0, 0},
                double minADC = 14., double minADCFit = 0.)
{
  // get error function for chi2 calculation
  auto error = GetErrorFunc(errorMode, errorAlpha);

  // load CCDB objects
  InitFromCCDB(run, true, true, false);

  // load input data
  auto [dataFileIn, dataReader] = LoadData(inFile.c_str(), "data");
  TTreeReaderValue<TrackParamStruct> trackParam(*dataReader, "trackParameters");
  TTreeReaderValue<int> trackTime(*dataReader, "trackTime");
  TTreeReaderValue<Cluster> cluster(*dataReader, "clusters");
  TTreeReaderValue<std::vector<Digit>> digits(*dataReader, "digits");
  std::unique_ptr<TTreeReaderArray<double>> mcParameters{};
  if (dataReader->GetTree()->FindBranch("parameters")) {
    mcParameters = std::make_unique<TTreeReaderArray<double>>(*dataReader, "parameters");
  }

  // Create the output directory if it doesn't exist
  std::filesystem::path inFilePath(inFile);
  auto outDir = inFilePath.parent_path() / (inFilePath.stem().string() + "__fit");
  std::filesystem::create_directories(outDir);

  // setup the output
  auto outFile = fmt::format("{}/newclusters_{}_{}_{}_{}_{}_{}_{}-{}-{}-{}-{}-{}_{}_{}.root",
                             outDir.string(), fitAsymm, errorMode, errorAlpha, k3x, k3y, correctCharge,
                             fix[0], fix[1], fix[2], fix[3], fix[4], fix[5], minADC, minADCFit);
  TFile dataFileOut(outFile.c_str(), "recreate");
  TTree* dataTreeOut = dataReader->GetTree()->CloneTree(0);
  dataTreeOut->SetTitle("tree with input and output data");
  Cluster newCluster;
  dataTreeOut->Branch("newClusters", &newCluster);
  std::array<double, 6> fitParameters;
  dataTreeOut->Branch("fitParameters", &fitParameters);
  double pvalue;
  dataTreeOut->Branch("pvalue", &pvalue);
  double chi2;
  dataTreeOut->Branch("chi2", &chi2);

  std::vector<TH1*> preClusterInfo{};
  CreatePreClusterInfo(preClusterInfo);
  std::vector<TH1*> preClusterInfoSt[3] = {{}, {}, {}};
  CreatePreClusterInfo(preClusterInfoSt[0], "St1");
  CreatePreClusterInfo(preClusterInfoSt[1], "St2");
  CreatePreClusterInfo(preClusterInfoSt[2], "St345");

  int nClusters = dataReader->GetEntries(false);
  int iCluster = 0;
  int selected = 0;
  int fitted = 0;
  int selected2 = 0;
  auto tStart = std::chrono::high_resolution_clock::now();
  while (dataReader->Next()) {
    if (++iCluster % 10000 == 0) {
      std::cout << "\rprocessing cluster " << iCluster << " / " << nClusters << "..." << std::flush;
    }

    // those 2 DE have lower HV for the run 529691
    if (run == 529691 && (cluster->getDEId() == 202 || cluster->getDEId() == 300)) {
      continue;
    }

    // cut on track angle at chamber
    if (std::abs(std::atan2(trackParam->py, -trackParam->pz)) / pi * 180. > 10.) {
      continue;
    }

    // cut on digit time
    std::vector<Digit> selectedDigits(*digits);
    selectedDigits.erase(
      std::remove_if(selectedDigits.begin(), selectedDigits.end(), [&trackTime](const auto& digit) {
        return std::abs(digit.getTime() + 1.5 - *trackTime) > 10.;
      }),
      selectedDigits.end());
    if (selectedDigits.empty()) {
      continue;
    }

    // reject mono-cathode preclusters after digit selection
    if (IsMonoCathode(selectedDigits)) {
      continue;
    }

    // check if precluster pass the fit selection
    if (!IsFittable(selectedDigits)) {
      continue;
    }

    // reject composite preclusters
    if (IsComposite(selectedDigits, true)) {
      continue;
    }

    // cut on digit charge
    if (!PassChargeThreshold(selectedDigits, minADC, run < 300000)) {
      continue;
    }

    // cut on precluster charge asymmetry
    auto [chargeNB, chargeB] = GetCharge(selectedDigits, run < 300000);
    double chargeAsymm = (chargeNB - chargeB) / (chargeNB + chargeB);
    if (std::abs(chargeAsymm) > 0.5) {
      continue;
    }

    ++selected;

    // init fit parameters (x, y, k3x, k3y, qBtot, qNBtot)
    auto local = GlobalToLocal(cluster->getDEId(), cluster->x, cluster->y, cluster->z, run < 300000);
    std::array<double, 6> param = {local.x(), local.y(), k3x, k3y, chargeB, chargeNB};
    // init with corrected charge if requested
    if (correctCharge) {
      auto [chargeFracNB, chargeFracB] = GetChargeFraction(selectedDigits, local.x(), local.y(), k3x, k3y);
      param[4] /= chargeFracB;
      param[5] /= chargeFracNB;
    }

    // do the fit
    auto result = Fit(selectedDigits, param, fix, fitAsymm, error);
    if (result.Status() != 0) {
      continue;
    }

    // get the fit results
    for (int i = 0; i < 5; ++i) {
      fitParameters[i] = result.Parameter(i);
    }
    fitParameters[5] = fitAsymm ? result.Parameter(5) : result.Parameter(4);
    chi2 = result.Chi2();
    pvalue = result.Prob();
    ++fitted;

    // cut on digit ADC values from the fit, using corrected charge on both cathodes if not fitted
    if (minADCFit != 0.) {
      auto fitChargeB = fitParameters[4];
      auto fitChargeNB = fitParameters[5];
      if (!fitAsymm) {
        auto [chargeFracNB, chargeFracB] = GetChargeFraction(selectedDigits, fitParameters[0], fitParameters[1],
                                                             fitParameters[2], fitParameters[3]);
        fitChargeB = chargeB / chargeFracB;
        fitChargeNB = chargeNB / chargeFracNB;
      }
      if (!PassChargeIntegralThreshold(selectedDigits, fitParameters[0], fitParameters[1], fitParameters[2],
                                       fitParameters[3], fitChargeNB, fitChargeB, minADCFit)) {
        continue;
      }
    }
    ++selected2;

    // fill characteristics of selected preclusters successfully fitted
    const auto [sizeX, sizeY] = GetSize(selectedDigits);
    FillPreClusterInfo(chargeNB, chargeB, sizeX, sizeY, preClusterInfo);
    int iSt = (cluster->getChamberId() < 4) ? cluster->getChamberId() / 2 : 2;
    FillPreClusterInfo(chargeNB, chargeB, sizeX, sizeY, preClusterInfoSt[iSt]);

    // fill output tree
    *trackParam; // this is just to trigger the reading/copying of input data even if not used
    *trackTime;  // this is just to trigger the reading/copying of input data even if not used
    if (mcParameters) {
      (*mcParameters)[0]; // this is just to trigger the reading/copying of input data even if not used
    }
    newCluster = MakeCluster(cluster->uid, result.Parameter(0), result.Parameter(1));
    dataTreeOut->Fill();
  }

  auto tEnd = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> timer = tEnd - tStart;
  cout << "\r\033[Kprocessing completed. Duration = " << timer.count() << " s" << endl;
  cout << "selected clusters = " << selected << " / " << nClusters << " (" << 100. * selected / nClusters << "%)" << endl;
  cout << "successfully fitted = " << fitted << " / " << selected << " (" << 100. * fitted / selected << "%)" << endl;
  cout << "selected on digit ADCfit = " << selected2 << " / " << fitted << " (" << 100. * selected2 / fitted << "%)" << endl;
  cout << "input file : " << inFile << endl;
  cout << "output file : " << outFile << endl;

  gStyle->SetOptStat(1);

  auto c = DrawPreClusterInfo(preClusterInfo);
  auto cSt1 = DrawPreClusterInfo(preClusterInfoSt[0], "St1");
  auto cSt2 = DrawPreClusterInfo(preClusterInfoSt[1], "St2");
  auto cSt345 = DrawPreClusterInfo(preClusterInfoSt[2], "St345");

  dataFileOut.Write();
  c->Write();
  cSt1->Write();
  cSt2->Write();
  cSt345->Write();
  dataFileOut.Close();
  dataFileIn->Close();
}
