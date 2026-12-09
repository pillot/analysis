#include <array>
#include <cmath>
#include <chrono>
#include <filesystem>
#include <memory>
#include <string>
#include <vector>

#include <fmt/format.h>

#include <TFile.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TTreeReaderArray.h>
#include "CommonUtils/ConfigurableParam.h"
#include "DataFormatsMCH/Cluster.h"
#include "DataFormatsMCH/Digit.h"
#include "Framework/Logger.h"
#include "MCHBase/TrackBlock.h"

#include "CCDBUtils.h"
#include "ClusterUtils.h"
#include "DataUtils.h"
#include "PreClusterUtils.h"
#include "ToyMCUtils.h"

using o2::mch::Cluster;
using o2::mch::Digit;
using o2::mch::TrackParamStruct;

static constexpr double pi = 3.14159265358979323846;

//_________________________________________________________________________________________________
// run: run number
//
// inFile: root data file
//
// mode:
//      "single" = run the toy MC once per selected precluster and reject only empty or mono-cathod simulated ones
//      "retry" = run the toy MC until the simulated precluster passes the same selections as the input precluster
//                (except the ones requiring a refit) or the maximum number of retries (maxTrials) is reached
//
// selectFittable: select fittable preclusters (must be enabled if any fit parameter is used, for consistency)
//
// selectCharge (used for precluster selection):
//      "corrected" = use corrected precluster bending and non-bending charges
//      "fit" = use cluster bending and non-bending charges from fit
//
// selectK3xy (used for precluster selection):
//      "X_Y" = use k3x = X and k3y = Y values
//      "fit" = use k3x and k3y from fit
//
// pos (used for precluster selection and generation):
//      "original" = use original cluster position
//      "fit" = use cluster position from fit
//
// genCharge (used for precluster generation):
//      "corrected" = use corrected precluster bending and non-bending charges
//      "fit" = use cluster bending and non-bending charges from fit
//
// genK3xy (used for precluster generation):
//      "X_Y" = use k3x = X and k3y = Y values
//      "predefined" = use predefined k3x and k3y values
//      "fit" = use k3x and k3y from fit
//
// asymm:
//      "none" = no asymmetry
//      "copy" = copy the asymmetry from the data or from the fit
//      "gaus_X" = default asymm function in MC * X
//      "tripleGaus" = triple gaussians
//
// noise:
//      "none" = no noise
//      "MC_X" = gaussian noise with sigma = 0.5 * (sqrt(nSamples) + X)
//      "MULT_X_Y_Z" = gaussian noise with sigma = X * sqrt(ADC) + Y * ADC + Z * sqrt(ADC) * ADC
//      "predefined" = tuning per-station and cathode
//
// threshold:
//      "none" = no threshold
//      "gaus" = gaussian threshold
//      "const" = constant threshold
//
// maxTrials: number of times the toy MC is retried before the precluster is dropped
//
// minADC: select preclusters with all digit charges above this threshold (or reject them if minADC < 0)
//
// minADCFit: select preclusters with all digit charges from the theoretical Mathieson distribution
//            above this threshold (or reject them if minADCFit < 0)
//_________________________________________________________________________________________________
/// simulate new clusters and associated digits based on input precluster/cluster informations
/// store the new clusters and digits together with the corresponding input parameters
/// in a subdirectory inFile__tmc/ at the same location as inFile.
/// require the MCH mapping to be loaded: gSystem->Load("libO2MCHMappingImpl4")
//_________________________________________________________________________________________________
void BuildToyMC(int run, std::string inFile, std::string mode,
                bool selectFittable, std::string selectCharge, std::string selectK3xy,
                std::string pos, std::string genCharge, std::string genK3xy,
                std::string asymm, std::string noise, std::string threshold,
                uint32_t maxTrials = 50, double minADC = 14., double minADCFit = 5.)
{

  if (mode != "single" && mode != "retry") {
    LOGP(error, "unknown simulation mode {}. Must be 'single' or 'retry'", mode);
    exit(-1);
  }

  auto useFitParam = pos == "fit" || selectCharge == "fit" || genCharge == "fit" || selectK3xy == "fit" || genK3xy == "fit";
  if (!selectFittable && useFitParam) {
    LOGP(error, "selection of fittable preclusters must be activated when fit parameters are used");
    exit(-1);
  }

  if (pos != "original" && pos != "fit") {
    LOGP(error, "unknown pos mode {}. Must be 'original' or 'fit'", pos);
    exit(-1);
  }

  if (selectCharge != "corrected" && selectCharge != "fit") {
    LOGP(error, "unknown selectCharge mode {}. Must be 'corrected' or 'fit'", selectCharge);
    exit(-1);
  }

  if (genCharge != "corrected" && genCharge != "fit") {
    LOGP(error, "unknown genCharge mode {}. Must be 'corrected' or 'fit'", genCharge);
    exit(-1);
  }

  auto [selectK3x, selectK3y] = GetK3xK3y(selectK3xy, false);
  auto [genK3x, genK3y] = GetK3xK3y(genK3xy, true);
  auto generateAsymm = GetGenerateAsymmFunc(asymm);
  auto addNoise = GetAddNoiseFunc(noise);
  auto isAboveThreshold = GetIsAboveThresholdFunc(threshold);

  // load CCDB objects
  InitFromCCDB(run, true, true, false);

  // load input data
  auto [dataFileIn, dataReader] = LoadData(inFile.c_str(), "data");
  TTreeReaderValue<TrackParamStruct> trackParam(*dataReader, "trackParameters");
  TTreeReaderValue<int> trackTime(*dataReader, "trackTime");
  TTreeReaderValue<Cluster> cluster(*dataReader, "clusters");
  TTreeReaderValue<std::vector<Digit>> digits(*dataReader, "digits");
  std::unique_ptr<TTreeReaderArray<double>> fitParameters{};
  if (useFitParam) {
    if (!dataReader->GetTree()->FindBranch("fitParameters")) {
      LOGP(error, "unable to load branch \"fitParameters\" from {}", inFile);
      exit(-1);
    }
    fitParameters = std::make_unique<TTreeReaderArray<double>>(*dataReader, "fitParameters");
  }

  // Create the output directory if it doesn't exist
  std::filesystem::path inFilePath(inFile);
  auto outDir = inFilePath.parent_path() / (inFilePath.stem().string() + "__tmc");
  std::filesystem::create_directories(outDir);

  // setup the output
  auto outFile = fmt::format("{}/clusters_{}_{}_{}_{}_{}_{}_{}_{}_{}_{}_{}_{}_{}.root",
                             outDir.string(), mode, selectFittable, selectCharge, selectK3xy, pos,
                             genCharge, genK3xy, asymm, noise, threshold, maxTrials, minADC, minADCFit);
  TFile dataFileOut(outFile.c_str(), "recreate");
  TTree* dataTreeOut = new TTree("data", "tree tmc data");
  TrackParamStruct etrackParam;
  dataTreeOut->Branch("trackParameters", &etrackParam);
  int etrackTime;
  dataTreeOut->Branch("trackTime", &etrackTime);
  Cluster ecluster;
  dataTreeOut->Branch("clusters", &ecluster);
  std::vector<Digit> edigits;
  dataTreeOut->Branch("digits", &edigits);
  std::array<double, 6> parameters;
  dataTreeOut->Branch("parameters", &parameters);

  int nClusters = dataReader->GetEntries(false);
  int iCluster = 0;
  int selected = 0;
  int discardedGenK3 = 0;
  int discarded = 0;
  int totalTrials = 0;
  int retriedClusters = 0;
  auto tStart = std::chrono::high_resolution_clock::now();

  while (dataReader->Next()) {

    if (++iCluster % 10000 == 0) {
      std::cout << "\rprocessing cluster " << iCluster << " / " << nClusters << "..." << std::flush;
    }

    //___________________PRE-SELECTION__________________________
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

    // check if precluster pass the fit selection if needed
    if (selectFittable && !IsFittable(selectedDigits)) {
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

    // get the cluster position used for selection and generation
    double x, y;
    if (pos == "original") {
      auto local = GlobalToLocal(cluster->getDEId(), cluster->x, cluster->y, cluster->z, run < 300000);
      x = local.x();
      y = local.y();
    } else {
      x = (*fitParameters)[0];
      y = (*fitParameters)[1];
    }

    // get k3x and k3y used for selection and check their validity
    if (selectK3xy == "fit") {
      selectK3x = (*fitParameters)[2];
      selectK3y = (*fitParameters)[3];
      if (selectK3x < 1.e-5 || selectK3y < 1.e-5) {
        continue;
      }
    }

    // cut on cluster charge asymmetry using fitted charge or correct pad charge
    double selectChargeNB, selectChargeB;
    if (selectCharge == "corrected") {
      auto [chargeFracNB, chargeFracB] = GetChargeFraction(selectedDigits, x, y, selectK3x, selectK3y);
      selectChargeNB = chargeNB / chargeFracNB;
      selectChargeB = chargeB / chargeFracB;
    } else {
      selectChargeNB = (*fitParameters)[5];
      selectChargeB = (*fitParameters)[4];
    }
    chargeAsymm = (selectChargeNB - selectChargeB) / (selectChargeNB + selectChargeB);
    if (std::abs(chargeAsymm) > 0.5) {
      continue;
    }

    // cut on the smallest digit charge from the theoretical Mathieson distribution
    if (!PassChargeIntegralThreshold(selectedDigits, x, y, selectK3x, selectK3y,
                                     selectChargeNB, selectChargeB, minADCFit)) {
      continue;
    }

    ++selected;

    //___________________INIT PARAMETERS___________________________
    // initialize cluster position
    parameters[0] = x;
    parameters[1] = y;

    // initialize k3x and k3y
    if (genK3xy == "fit") {
      parameters[2] = (*fitParameters)[2];
      parameters[3] = (*fitParameters)[3];
      if (parameters[2] < 1.e-5 || parameters[3] < 1.e-5) {
        ++discardedGenK3;
        continue;
      }
    } else if (genK3xy == "predefined") {
      int iSt = (cluster->getChamberId() < 4) ? cluster->getChamberId() / 2 : 2;
      if (iSt == 0) {
        parameters[2] = 0.3;
        parameters[3] = 0.32;
      } else if (iSt == 1) {
        parameters[2] = 0.46;
        parameters[3] = 0.43;
      } else if (iSt == 2) {
        parameters[2] = 0.35;
        parameters[3] = 0.33;
      }
    } else {
      parameters[2] = genK3x;
      parameters[3] = genK3y;
    }

    // initialize bending and non-bending charges
    if (genCharge == "corrected") {
      auto [chargeFracNB, chargeFracB] = GetChargeFraction(selectedDigits, x, y, parameters[2], parameters[3]);
      parameters[5] = chargeNB / chargeFracNB;
      parameters[4] = chargeB / chargeFracB;
    } else {
      parameters[5] = (*fitParameters)[5];
      parameters[4] = (*fitParameters)[4];
    }

    //___________________RUN MC___________________________
    if (mode == "single") {

      edigits.clear();
      TMC(edigits, *trackTime, cluster->getDEId(), parameters, generateAsymm, addNoise, isAboveThreshold);

      if (edigits.empty() || IsMonoCathode(edigits)) {
        ++discarded;
        continue;
      }

    } else {

      uint32_t failedTrials = 0;
      while (failedTrials < maxTrials) {
        edigits.clear();
        TMC(edigits, *trackTime, cluster->getDEId(), parameters, generateAsymm, addNoise, isAboveThreshold);

        if (!edigits.empty() && !IsMonoCathode(edigits) && (!selectFittable || IsFittable(edigits)) &&
            !IsComposite(edigits, true) && PassChargeThreshold(edigits, minADC, run < 300000)) {
          auto [echargeNB, echargeB] = GetCharge(edigits, run < 300000);
          double echargeAsymm = (echargeNB - echargeB) / (echargeNB + echargeB);
          if (std::abs(echargeAsymm) <= 0.5) {
            break;
          }
        }

        ++failedTrials;
      }

      if (failedTrials == maxTrials) {
        ++discarded;
        continue;
      }

      totalTrials += failedTrials + 1;
      if (failedTrials > 0) {
        ++retriedClusters;
      }
    }

    //___________________SAVE OUTPUT___________________________
    // TMC process will associate the same tracks and time as data on the corresponding precluster
    etrackParam = *trackParam;
    etrackTime = *trackTime;
    ecluster = MakeCluster(cluster->uid, parameters[0], parameters[1]);
    dataTreeOut->Fill();
  }

  auto tEnd = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> timer = tEnd - tStart;
  cout << "\r\033[Kprocessing completed. Duration = " << timer.count() << " s" << endl;
  cout << "selected clusters = " << selected << " / " << nClusters << endl;
  cout << "discarded gen K3 : " << discardedGenK3 << " / " << selected << endl;
  cout << "discarded clusters : " << discarded << " / " << (selected - discardedGenK3) << endl;
  if (mode == "retry") {
    int accepted = selected - discardedGenK3 - discarded;
    cout << "clusters needing at least 1 retry : " << retriedClusters << " / " << accepted
         << fmt::format(" ({:.1f}%)", 100. * retriedClusters / accepted) << endl;
    cout << fmt::format("average TMC attempts per accepted cluster : {:.2f}", static_cast<double>(totalTrials) / accepted) << endl;
  }
  dataFileOut.Write("", TObject::kOverwrite);
  dataFileOut.Close();
  dataFileIn->Close();
  cout << "input file : " << inFile << endl;
  cout << "output file : " << outFile << endl;
}
