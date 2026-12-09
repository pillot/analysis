#include <algorithm>
#include <cmath>
#include <filesystem>
#include <numeric>
#include <string>
#include <vector>

#include <fmt/format.h>

#include <gsl/span>

#include <TFile.h>
#include <TROOT.h>
#include <TTreeReaderArray.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <THnSparse.h>
#include <TH2D.h>
#include <TH1D.h>

#include "CommonUtils/ConfigurableParam.h"
#include "DataFormatsMCH/Cluster.h"
#include "DataFormatsMCH/Digit.h"
#include "Framework/Logger.h"
#include "MCHBase/TrackBlock.h"

#include "CCDBUtils.h"
#include "ClusterUtils.h"
#include "DataUtils.h"
#include "DigitUtils.h"
#include "PlotsUtils.h"
#include "PreClusterUtils.h"
#include "ResolutionUtils.h"

using o2::mch::Cluster;
using o2::mch::Digit;
using o2::mch::TrackParamStruct;

static constexpr double pi = 3.14159265358979323846;

void CheckConsistency(bool useCorrectedCharge, double fitChargeNB, double fitChargeB);

//_________________________________________________________________________________________________
/// Fill a THnSparse (10 axis) with the residuals and others information of the pre-cluster, to be treated later in ProjectionSparse.C
/// Can useCorrectedCharge for asymmetry and ADCFit selections in case e.g. bending and non-bending charges were not fitted separately
/// Residuals are always computed using fitted charge(s)
/// The output file name is based on inFile and stored at the same location
/// require the MCH mapping to be loaded: gSystem->Load("libO2MCHMappingImpl4")
void ResidualsSparse(int run, std::string inFile = "clusters.root",
                     double minADC = 14., double minADCFit = 5., bool useCorrectedCharge = false)
{

  // load CCDB objects
  InitFromCCDB(run, true, true, false);

  if (minADC != 0.) {
    std::cout << "-- WARNING -- : ADC selection is activated" << std::endl;
    std::cout << "SELECTION : ADC >= " << std::abs(minADC) << std::endl;
  }

  auto adcFitThreshold = std::abs(minADCFit);
  if (minADCFit != 0.) {
    std::cout << "-- WARNING -- : Fit ADC selection is activated" << std::endl;
    std::cout << "SELECTION : Fit ADC >= " << adcFitThreshold << std::endl;
  }

  // load histograms
  LoadHist();

  //________________________________________________________________________________________________
  // load input data and loop
  //________________________________________________________________________________________________
  std::cout << "loading data ..." << std::endl;

  auto [dataFileIn, dataReader] = LoadData(inFile.c_str(), "data");
  TTreeReaderValue<TrackParamStruct> trackParam(*dataReader, "trackParameters");
  TTreeReaderValue<int> trackTime(*dataReader, "trackTime");
  TTreeReaderValue<Cluster> cluster(*dataReader, "clusters");
  TTreeReaderValue<std::vector<Digit>> digits(*dataReader, "digits");

  if (!dataReader->GetTree()->FindBranch("fitParameters")) {
    LOGP(error, "unable to load branch \"fitParameters\" from {}", inFile);
    exit(-1);
  }
  TTreeReaderArray<double> fitParameters(*dataReader, "fitParameters");

  // detect ToyMC input : "parameters" carries true pre-noise values {X, Y, K3x, K3y, Qb_true, Qnb_true} (optional)
  std::unique_ptr<TTreeReaderArray<double>> trueParameters{};
  if (dataReader->GetTree()->FindBranch("parameters")) {
    trueParameters = std::make_unique<TTreeReaderArray<double>>(*dataReader, "parameters");
  }
  bool isTMC = trueParameters != nullptr;

  if (!dataReader->GetTree()->FindBranch("pvalue")) {
    LOGP(error, "unable to load branch \"pvalue\" from {}", inFile);
    exit(-1);
  }
  TTreeReaderValue<double> pvalue(*dataReader, "pvalue");

  if (!dataReader->GetTree()->FindBranch("chi2")) {
    LOGP(error, "unable to load branch \"chi2\" from {}", inFile);
    exit(-1);
  }
  TTreeReaderValue<double> chi2(*dataReader, "chi2");

  int nClusters = dataReader->GetEntries(false);
  int iCluster(0);

  // multi dimensional histogram : contains as dim : {p-value, residuals, ADC_fit, ADC_mes, ADC_cluster, nSamples, Asymm, Wire, Bending, fraction}
  THnSparseD* hPreClusterInfoMULTI[3];
  hPreClusterInfoMULTI[0] = CreatePreClusterInfoMULTI("St1");
  hPreClusterInfoMULTI[1] = CreatePreClusterInfoMULTI("St2");
  hPreClusterInfoMULTI[2] = CreatePreClusterInfoMULTI("St345");
  // ToyMC only : sigma_noise (Qb_true/Qnb_true reference) and sigma_total = sqrt(sigma_noise^2 + sigma_Y^2) (Q_tot reference)
  THnSparseD* hPreClusterInfoNoise[3] = {nullptr, nullptr, nullptr};
  THnSparseD* hPreClusterInfoTotal[3] = {nullptr, nullptr, nullptr};
  if (isTMC) {
    hPreClusterInfoNoise[0] = CreatePreClusterInfoMULTI("NoiseSt1");
    hPreClusterInfoNoise[1] = CreatePreClusterInfoMULTI("NoiseSt2");
    hPreClusterInfoNoise[2] = CreatePreClusterInfoMULTI("NoiseSt345");
    hPreClusterInfoTotal[0] = CreatePreClusterInfoMULTI("TotalSt1");
    hPreClusterInfoTotal[1] = CreatePreClusterInfoMULTI("TotalSt2");
    hPreClusterInfoTotal[2] = CreatePreClusterInfoMULTI("TotalSt345");
  }

  static const char* sStationNames[3] = {"St1", "St2", "St345"};
  TH2D* h2ADCtrueVsADCfit[3] = {nullptr, nullptr, nullptr};
  if (isTMC) {
    for (int i = 0; i < 3; ++i) {
      auto hName = fmt::format("h2ADCtrueVsADCfit_{}", sStationNames[i]);
      h2ADCtrueVsADCfit[i] = new TH2D(hName.c_str(), sStationNames[i], 500, -0.5, 9999.5, 500, -0.5, 9999.5);
      h2ADCtrueVsADCfit[i]->SetDirectory(0);
      h2ADCtrueVsADCfit[i]->GetXaxis()->SetTitle("ADC_fit");
      h2ADCtrueVsADCfit[i]->GetYaxis()->SetTitle("ADC_true");
    }
  }

  auto tStart = std::chrono::high_resolution_clock::now();
  std::cout << "looping over data ..." << std::endl;

  // loop precluster data
  int nClustersSelected = 0;
  int discarded_cut_k3 = 0;
  int discarded_cut_ADC = 0;
  int discarded_cut_ADC_fit = 0;
  while (dataReader->Next()) {

    if (++iCluster % 100000 == 0) {
      std::cout << "\rprocessing cluster " << iCluster << " / " << nClusters << "..." << std::flush;
    }
    //___________________SELECTION__________________________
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

    // check if precluster pass the fit selection if needed (N° pads, size, ...)
    if (!IsFittable(selectedDigits)) {
      continue;
    }

    // reject composite preclusters
    if (IsComposite(selectedDigits, true)) {
      continue;
    }

    // cut on precluster charge asymmetry
    auto [chargeNB, chargeB] = GetCharge(selectedDigits, run < 300000);
    double chargeAsymm = (chargeNB - chargeB) / (chargeNB + chargeB);
    if (std::abs(chargeAsymm) > 0.5) {
      continue;
    }

    // check consistency between cluster charges used for selection and available informations from fit
    CheckConsistency(useCorrectedCharge, fitParameters[5], fitParameters[4]);

    // use fitted charge or correct pad charge and re-cut on cluster charge asymmetry
    if (useCorrectedCharge) {
      auto [chargeFracNB, chargeFracB] = GetChargeFraction(selectedDigits, fitParameters[0], fitParameters[1], fitParameters[2], fitParameters[3]);
      chargeNB /= chargeFracNB;
      chargeB /= chargeFracB;
    } else {
      chargeNB = fitParameters[5];
      chargeB = fitParameters[4];
    }
    chargeAsymm = (chargeNB - chargeB) / (chargeNB + chargeB);
    if (std::abs(chargeAsymm) > 0.5) {
      continue;
    }

    ++nClustersSelected;

    // cut on K3
    if ((fitParameters[2] < 1e-5) || (fitParameters[3] < 1e-5)) {
      ++discarded_cut_k3;
      continue;
    }

    // store the integrated charge with fit parameters and the plane for each digit
    gsl::span<double> fitParam(static_cast<double*>(fitParameters.GetAddress()), fitParameters.GetSize());
    std::vector<double> adcFit{};
    std::vector<double> plane{};
    for (const auto& digit : selectedDigits) {
      adcFit.push_back(GetChargeIntegral(digit, fitParam));
      plane.push_back(IsBending(digit) ? 1. : -1.);
    }

    // cut on ADC (protection)
    if (!PassChargeThreshold(selectedDigits, minADC, run < 300000)) {
      ++discarded_cut_ADC;
      continue;
    }

    // cut on ADCfit
    if (useCorrectedCharge) {
      if (!PassChargeIntegralThreshold(selectedDigits, fitParameters[0], fitParameters[1], fitParameters[2],
                                       fitParameters[3], chargeNB, chargeB, minADCFit)) {
        ++discarded_cut_ADC_fit;
        continue;
      }
    } else if (minADCFit != 0.) { // use already computed digits integrated charges with fit parameters
      auto skip = std::any_of(adcFit.begin(), adcFit.end(), [t = adcFitThreshold](double v) { return v < t; });
      if ((skip && minADCFit > 0.) || (!skip && minADCFit < 0.)) {
        ++discarded_cut_ADC_fit;
        continue;
      }
    }

    double charge = sqrt(chargeNB * chargeB);
    double chargeAsymm2 = 0.5 * std::log(chargeNB / chargeB);
    float dx_new = DistanceToClosestWire(cluster->getDEId(), fitParameters[0]); // use local X

    std::vector<double> clusterParameters;
    clusterParameters.push_back(charge);       // consistent with the charges
    clusterParameters.push_back(chargeAsymm2); // used for precluster selections
    clusterParameters.push_back(dx_new);
    clusterParameters.push_back(*pvalue);
    clusterParameters.push_back(fitParameters[4]); // must be consistent with the
    clusterParameters.push_back(fitParameters[5]); // charge used to compute adcFit

    int iSt = (cluster->getChamberId() < 4) ? cluster->getChamberId() / 2 : 2;
    int iDigit = -1;
    for (const auto& digit : selectedDigits) {
      ++iDigit;
      FillResolutionInfo(digit, adcFit[iDigit], plane[iDigit], clusterParameters, hPreClusterInfoMULTI[iSt]);
    }

    // fill true-charge THnSparses for ToyMC (Measured - True)
    if (isTMC) {
      // parNoise: residual = ADC_measured - rho(X_true, K3_true) * Q_true_cathode = pure noise
      gsl::span<double> parNoise(static_cast<double*>(trueParameters->GetAddress()), trueParameters->GetSize());

      // parTotal: residual = ADC_measured - rho(X_true, K3_true) * Q_tot = noise + asymmetry (non-zero when Qb_true != Qnb_true)
      std::vector<double> parTotal(parNoise.data(), parNoise.data() + 4);
      double Q_tot = std::sqrt((*trueParameters)[4] * (*trueParameters)[5]);
      parTotal.push_back(Q_tot);
      parTotal.push_back(Q_tot);

      iDigit = -1;
      for (const auto& digit : selectedDigits) {
        ++iDigit;
        auto adcTrue = GetChargeIntegral(digit, parNoise);
        clusterParameters[4] = parNoise[4]; // must be consistent with the
        clusterParameters[5] = parNoise[5]; // charge used to compute adcTrue
        FillResolutionInfo(digit, adcTrue, plane[iDigit], clusterParameters, hPreClusterInfoNoise[iSt]);
        clusterParameters[4] = parTotal[4]; // must be consistent with the
        clusterParameters[5] = parTotal[5]; // charge used to compute adcTotal
        FillResolutionInfo(digit, GetChargeIntegral(digit, parTotal), plane[iDigit], clusterParameters, hPreClusterInfoTotal[iSt]);
        h2ADCtrueVsADCfit[iSt]->Fill(adcFit[iDigit], adcTrue);
      }
    }

    // histograms that can't be in the THnSparse
    hAsymm[2 * iSt]->Fill(chargeAsymm); // asymmetry used in the precluster selection
    hAsymm[2 * iSt + 1]->Fill((fitParameters[5] - fitParameters[4]) / (fitParameters[4] + fitParameters[5]));
    auto [nPadsNB, nPadsB] = GetNPads(selectedDigits);
    h2chi2_ndf[iSt]->Fill((nPadsNB + nPadsB - 4), *chi2);
    hprob[iSt]->Fill(*pvalue);
  }

  auto tEnd = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> timer = tEnd - tStart;
  cout << "\r\033[Kprocessing completed. Duration = " << timer.count() << " s" << endl;

  dataFileIn->Close();

  std::cout << "Creating fit status plots ..." << std::endl;
  gStyle->SetOptStat(1);
  plot2D(h2chi2_ndf, "c_chi2_ndf", "chi2 vs ndf");
  plot1D(hprob, "c_prob", "p-value");
  plotSAME(hAsymm, "c_asymm", "Asymmetry");
  if (isTMC) {
    TCanvas* cADC = new TCanvas("c_ADCtrueVsADCfit", "ADC_true vs ADC_fit", 1800, 600);
    cADC->Divide(3, 1);
    for (int i = 0; i < 3; ++i) {
      cADC->cd(i + 1);
      gPad->SetLogz();
      h2ADCtrueVsADCfit[i]->Draw("colz");
    }
  }

  // output
  std::cout << "Saving plots ..." << std::endl;
  std::filesystem::path inFilePath(inFile);
  auto outFileExt = fmt::format("__residuals_{}_{}_{}.root", minADC, minADCFit, useCorrectedCharge);
  auto outFile = inFilePath.parent_path() / (inFilePath.stem().string() + outFileExt);
  TFile fOut(outFile.c_str(), "recreate");
  for (THnSparseD* const& h : hPreClusterInfoMULTI) {
    if (h)
      h->Write();
  }
  if (isTMC) {
    for (THnSparseD* const& h : hPreClusterInfoNoise) {
      if (h)
        h->Write();
    }
    for (THnSparseD* const& h : hPreClusterInfoTotal) {
      if (h)
        h->Write();
    }
  }
  if (isTMC) {
    for (int i = 0; i < 3; ++i) {
      if (h2ADCtrueVsADCfit[i])
        h2ADCtrueVsADCfit[i]->Write();
    }
    if (TCanvas* c = (TCanvas*)gROOT->FindObject("c_ADCtrueVsADCfit"))
      c->Write();
  }

  std::vector<std::string> canvasNames = {
    "c_chi2_ndf",
    "c_prob",
    "c_asymm"};
  for (const auto& name : canvasNames) {
    if (TCanvas* c = (TCanvas*)gROOT->FindObject(name.c_str())) {
      c->Write();
    } else {
      std::cerr << "Warning: Canvas " << name << " not found." << std::endl;
    }
  }

  fOut.Close();

  cout << "selected clusters: " << nClustersSelected << " / " << nClusters << endl;
  cout << "discarded clusters (cut on K3): " << discarded_cut_k3 << " / " << nClustersSelected << endl;
  cout << "discarded clusters (cut on ADC): " << discarded_cut_ADC << " / " << nClustersSelected - discarded_cut_k3 << endl;
  cout << "discarded clusters (cut on ADCfit): " << discarded_cut_ADC_fit << " / " << nClustersSelected - discarded_cut_k3 - discarded_cut_ADC << endl;
  cout << "TOTAL discarded clusters : " << discarded_cut_ADC_fit + discarded_cut_ADC + discarded_cut_k3 << " / " << nClustersSelected << endl;
  cout << "input file : " << inFile << endl;
  cout << "output file : " << outFile << endl;
}

//_________________________________________________________________________________________________
/// check consistency between cluster charges used for selection and available informations from fit
/// process 10 clusters to decide whether bending and non-bending charges where fitted separately or not
void CheckConsistency(bool useCorrectedCharge, double fitChargeNB, double fitChargeB)
{
  static int count = 0;
  ++count;

  static bool fitAsymm = false;

  if (count > 10) {
    return;
  } else if (count < 10) {
    fitAsymm |= (fitChargeNB != fitChargeB);
  } else if (fitAsymm) {
    if (useCorrectedCharge) {
      LOGP(warning, "!!! bending and non-bending charges are fitted separately but corrected charges are used for selection");
    } else {
      LOGP(info, "bending and non-bending charges are fitted separately and used for selection");
    }
  } else {
    if (useCorrectedCharge) {
      LOGP(info, "bending and non-bending charges are not fitted separately and corrected charges are used for selection");
    } else {
      LOGP(warning, "!!! bending and non-bending charges are not fitted separately but still used for selection");
    }
  }
}
