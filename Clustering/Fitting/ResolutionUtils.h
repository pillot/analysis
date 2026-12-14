#ifndef RESOLUTIONUTILS_H_
#define RESOLUTIONUTILS_H_

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <fmt/format.h>

#include <Math/ProbFunc.h>
#include <TAxis.h>
#include <TF1.h>
#include <TFile.h>
#include <THnSparse.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TList.h>
#include <TMath.h>
#include <TString.h>

#include "DataFormatsMCH/Digit.h"

using o2::mch::Digit;

typedef std::vector<std::pair<int, int>> Intervals;
typedef std::function<Intervals(TH2D*)> SetupBinsFunc;

//_________________________________________________________________________________________________
// create the THnSparse (10 axes) to extract the resolution in the residuals later
THnSparseD* CreatePreClusterInfoMULTI(const char* extension = "")
{
  const Int_t nDim = 10;

  Int_t nbins[nDim] = {
    1000,  // pvalue
    8000,  // residuals
    10001, // ADC_fit
    10001, // ADC_mes
    5001,  // ADC_cluster
    301,   // nSamples
    280,   // Asymm
    3,     // Wire
    2,     // Cathode
    500    // fraction
  };

  Double_t xmin[nDim] = {
    0.,     // pvalue
    -2000., // residuals
    -0.5,   // ADC_fit
    -0.5,   // ADC_mes
    -5,     // ADC_cluster
    -0.5,   // nSamples
    -0.7,   // Asymm
    -0.5,   // Wire
    -2,     // NonBending
    0.      // fraction
  };

  Double_t xmax[nDim] = {
    1.,      // pvalue
    2000.,   // residuals
    10000.5, // ADC_fit
    10000.5, // ADC_mes
    50005,   // ADC_cluster
    300.5,   // nSamples
    0.7,     // Asymm
    2.5,     // Wire
    2,       // Bending
    1.       // fraction
  };

  TString name = Form("MultiResolutionPreCluster%s", extension);
  TString title = "10D Sparse Histograms for Pre-Cluster ";

  THnSparseD* hSparse = new THnSparseD(name, title, nDim, nbins, xmin, xmax);

  const char* axisTitles[nDim] = {
    "pvalue", "residuals", "ADC_fit", "ADC_mes", "ADC_cluster",
    "nSamples", "Asymm", "Wire", "Cathode", "fraction"};

  for (Int_t i = 0; i < nDim; ++i) {
    hSparse->GetAxis(i)->SetTitle(axisTitles[i]);
  }

  return hSparse;
}
//_________________________________________________________________________________________________
// fill THnSparse (10 axes) with the preclusters characteristics
// plane = 1. (bending) or -1. (non-bending)
// the vector "parameters" is a 6 size vector which is defined as :
// parameters = {sqrt(Qb_tot * Qnb_tot), (NB - B)/(NB + B), distance closest wire, pvalue, chargeB, chargeNB}
void FillResolutionInfo(const Digit& digit, double ADC_fit, double plane,
                        const std::vector<double>& parameters, THnSparseD* h)
{
  Double_t position = -1.;
  if ((std::abs(parameters[2]) < 0.015)) { //"top"
    position = 0.;
  } else if (std::abs(parameters[2]) > 0.075) { //"between"
    position = 2.;
  } else if ((std::abs(parameters[2]) > 0.015) && (std::abs(parameters[2]) < 0.075)) { //"crossover"
    position = 1.;
  }

  Double_t ADC_mes = digit.getADC();
  Double_t residuals = ADC_mes - ADC_fit;
  Double_t nSamples = digit.getNofSamples();
  Double_t fraction = (plane > 0.) ? ADC_fit / parameters[4] : ADC_fit / parameters[5];

  Double_t values[10] = {
    parameters[3], // pvalue
    residuals,     // residuals
    ADC_fit,       // ADC_fit
    ADC_mes,       // ADC_mes
    parameters[0], // ADC_cluster
    nSamples,      // nSamples
    parameters[1], // Asymm
    position,      // Wire
    plane,         // Cathode
    fraction       // fraction
  };

  h->Fill(values);
}
//_________________________________________________________________________________________________
// create the THnSparse (8 axis) for k3 studies
THnSparseD* CreatePreClusterInfoMULTIK3(const char* extension = "")
{
  const Int_t nDim = 8;

  Int_t nbins[nDim] = {
    1000, // pvalue
    40,   // k3x
    40,   // k3y
    5001, // ADC_cluster
    51,   // p
    62,   // phi
    280,  // Asymm
    3     // Wire
  };

  Double_t xmin[nDim] = {
    0.,    // pvalue
    0.,    // k3x
    0.,    // k3y
    -5,    // ADC_cluster
    -0.5,  // p
    -15.5, // phi
    -0.7,  // Asymm
    -0.5   // Wire
  };

  Double_t xmax[nDim] = {
    1.,    // pvalue
    1.,    // k3x
    1.,    // k3y
    50005, // ADC_cluster
    50.5,  // p
    15.5,  // phi
    0.7,   // Asymm
    2.5    // Wire
  };

  TString name = Form("MultiK3PreCluster%s", extension);
  TString title = "9D Sparse Histograms for Pre-Cluster ";

  THnSparseD* hSparse = new THnSparseD(name, title, nDim, nbins, xmin, xmax);

  const char* axisTitles[nDim] = {
    "pvalue", "k3x", "k3y", "ADC_cluster", "p", "phi", "Asymm", "Wire"};

  for (Int_t i = 0; i < nDim; ++i) {
    hSparse->GetAxis(i)->SetTitle(axisTitles[i]);
  }

  return hSparse;
}
//_________________________________________________________________________________________________
// fill THnSparse (8 axis) for k3 studies
// the vector parameters is a 12 size vector which is defined as :
// parameters = {X, Y, K3x, K3y, Qb_tot, Qnb_tot, sqrt(Qb_tot * Qnb_tot), (NB - B)/(NB + B), distance closest wire, pvalue, track angle, track momentum}
void FillK3Info(const std::vector<double>& parameters, THnSparseD* h)
{
  Double_t position = -1.;
  if ((std::abs(parameters[8]) < 0.015)) { //"top"
    position = 0.;
  } else if (std::abs(parameters[8]) > 0.075) { //"between"
    position = 2.;
  } else if ((std::abs(parameters[8]) > 0.015) && (std::abs(parameters[8]) < 0.075)) { //"crossover"
    position = 1.;
  }

  Double_t values[8] = {
    parameters[9],  // pvalue
    parameters[2],  // k3x
    parameters[3],  // k3y
    parameters[6],  // ADC_cluster
    parameters[11], // p
    parameters[10], // phi
    parameters[7],  // Asymm
    position        // Wire
  };

  h->Fill(values);
}

//_________________________________________________________________________________________________
/// return the function that will define the binning in X to study the resolution versus X
/// that function takes a 2D histogram as input to define the binning and/or
/// ensure that the statistics in each bin passes a certain threshold
SetupBinsFunc GetSetupBinsFunc(std::string binning = "auto", std::string binRefFile = "")
{
  // automatic binning
  if (binning == "auto") {
    return [](TH2D* hist2D) -> Intervals {
      static const int minStat = 2000;
      std::unique_ptr<TH1D> projX(hist2D->ProjectionX());
      int min = projX->FindFirstBinAbove(0);
      Intervals intervals{};
      for (int max = min; max <= projX->GetNbinsX(); max++) {
        if (projX->Integral(min, max) > minStat) {
          intervals.push_back(std::make_pair(min, max));
          min = max + 1;
        }
      }
      return intervals;
    };
  }

  // hardcoded binning in the ADC range [20, 10000]
  if (binning == "fix") {
    return [](TH2D* hist2D) -> Intervals {
      static const int minStat = 300;
      static const int binSize[5] = {1, 4, 10, 25, 100};
      static const int binSwitch[5] = {500, 1000, 2500, 5000, 10001 - binSize[4] + 1};
      int binStart = 20;
      std::unique_ptr<TH1D> projX(hist2D->ProjectionX());
      Intervals intervals{};
      for (int i = 0; i < 5; ++i) {
        for (; binStart < binSwitch[i]; binStart += binSize[i]) {
          int min = projX->FindBin(binStart);
          int max = projX->FindBin(binStart + binSize[i] - 1);
          if (projX->Integral(min, max) > minStat) {
            intervals.push_back(std::make_pair(min, max));
          }
        }
      }
      return intervals;
    };
  }

  // binning taken from binRefFile
  if (binning == "copy") {
    if (binRefFile.empty()) {
      std::cerr << "the binning mode 'copy' requires a reference file to be provided" << std::endl;
      exit(-1);
    }
    return [binRefFile](TH2D* hist2D) -> Intervals {
      std::unique_ptr<TFile> file(TFile::Open(binRefFile.c_str(), "READ"));
      if (!file || file->IsZombie()) {
        std::cerr << "reference binning file '" << binRefFile << "' not found" << std::endl;
        exit(-1);
      }
      auto bName = fmt::format("Bins_{}_{}", hist2D->GetTitle(), hist2D->GetXaxis()->GetTitle());
      for (const std::string_view label : {"Noise", "Total"}) {
        if (auto pos = bName.find(label); pos != std::string::npos) {
          bName.replace(pos, label.size(), "Fit");
        }
      }
      std::unique_ptr<Intervals> intervalsIn(file->Get<Intervals>(bName.c_str()));
      if (!intervalsIn) {
        std::cerr << "reference binning '" << bName << "' not found" << std::endl;
        exit(-1);
      }
      file->Close();
      static const int minStat = 500;
      std::unique_ptr<TH1D> projX(hist2D->ProjectionX());
      Intervals intervals{};
      for (const auto [min, max] : *intervalsIn) {
        if (projX->Integral(min, max) > minStat) {
          intervals.push_back(std::make_pair(min, max));
        }
      }
      return intervals;
    };
  }

  std::cerr << "unknown binning mode " << binning << ". Must be 'auto', 'fix' or 'copy'" << std::endl;
  exit(-1);
}

//_________________________________________________________________________________________________
// fit function of the ADC_mes - ADC_fit residuals that convolutes pad charge resolution with ADC threshold
// p[0] = normalization
// p[1] = systematic shift
// p[2] = resolution
// p[3] = mean value of the ADC_fit interval being fitted (should be fixed)
double ADCResolutionWithThreshold(double* x, double* p)
{
  // threshold parameters
  static const double thresholdMean = 22.2;
  static const double thresholdSigma = 2.8;

  // pad charge resolution
  double resolution = TMath::Gaus(*x, p[1], p[2], true);

  // probability that the measured value (= fit value + residual) passes the gaussian threshold
  double threshold = ROOT::Math::gaussian_cdf(p[3] + (*x), thresholdSigma, thresholdMean);

  return p[0] * resolution * threshold;
}

//_________________________________________________________________________________________________
// extract the resolution from the residuals distribution for different ADC intervals
// hist2D is expected to contain residuals (defined as ADC_mes - ADC_fit) versus ADC_fit
// the fit of the residuals is done several times because of the shape of the distribution
// return the list of residuals distributions with their last fit results
TList* Resolution(const TH2D* hist2D, const Intervals& intervals)
{
  TList* list = new TList();

  for (const auto& [min, max] : intervals) {
    // we save the charge interval into the name of the 1D projection
    auto minADC = static_cast<int>(std::round(hist2D->GetXaxis()->GetBinCenter(min)));
    auto maxADC = static_cast<int>(std::round(hist2D->GetXaxis()->GetBinCenter(max)));
    TH1D* projY = hist2D->ProjectionY(Form("projY_%s_%d_%d", hist2D->GetName(), minADC, maxADC), min, max);

    // first gaussian fit to define the binning and set the next fit range around the peak
    static TF1* fit1 = new TF1("fit1", "gausn");
    double norm = projY->GetEntries() * projY->GetBinWidth(1);
    double mean = projY->GetMean();
    double stdDev = projY->GetStdDev();
    fit1->SetParameters(norm, mean, 0.5 * stdDev);
    fit1->SetParLimits(0, 0., 2. * norm);
    fit1->SetParLimits(1, std::max(mean - 2. * stdDev, projY->GetXaxis()->GetXmin()),
                       std::min(mean + 2. * stdDev, projY->GetXaxis()->GetXmax()));
    fit1->SetParLimits(2, 0., 3. * stdDev);
    int status = projY->Fit(fit1, "BQ");
    if (status != 0) {
      printf("%s: first fit first attempt failed with status %d (result = [%f, %f, %f])\n",
             projY->GetName(), status, fit1->GetParameter(0), fit1->GetParameter(1), fit1->GetParameter(2));
      fit1->SetParameters(norm, 0., stdDev);
      fit1->SetParLimits(2, 0., 2. * stdDev);
      status = projY->Fit(fit1, "BQ", "", -5. * stdDev, 5. * stdDev);
      if (status != 0) {
        printf("%s: first fit second attempt failed with status %d (result = [%f, %f, %f])\n",
               projY->GetName(), status, fit1->GetParameter(0), fit1->GetParameter(1), fit1->GetParameter(2));
      }
    }

    // rebin
    double mean1 = fit1->GetParameter(1);
    double sigma1 = std::abs(fit1->GetParameter(2));
    if (status != 0 || stdDev < sigma1) {
      sigma1 = stdDev;
      mean1 = mean;
    }
    int rebin = std::round(sigma1 / 10. / projY->GetXaxis()->GetBinWidth(1));
    if (rebin > 0) {
      gErrorIgnoreLevel = kWarning + 1; // silence warning "ngroup=xxx is not an exact divider of nbins=yyy"
      projY->Rebin(rebin);
      gErrorIgnoreLevel = 0;
    }

    // second fit repeated n times to refine the fit range around the peak
    for (int i = 0; i < 5; ++i) {
      static TF1* fit2 = new TF1("fit2", "gausn");
      double xMin = mean1 - 2. * sigma1;
      double xMax = mean1 + 2. * sigma1;
      fit2->SetParameters(norm, mean1, sigma1);
      status = projY->Fit(fit2, "BQ", "", xMin, xMax);
      if (status != 0) {
        printf("%s: second fit first attempt failed with status %d (result = [%f, %f, %f])\n",
               projY->GetName(), status, fit2->GetParameter(0), fit2->GetParameter(1), fit2->GetParameter(2));
        fit2->SetParameters(norm, 0., 0.5 * sigma1);
        status = projY->Fit(fit2, "BQ", "", xMin, xMax);
        if (status != 0) {
          printf("%s: second fit second attempt failed with status %d (result = [%f, %f, %f])\n",
                 projY->GetName(), status, fit2->GetParameter(0), fit2->GetParameter(1), fit2->GetParameter(2));
          break;
        }
      }
      mean1 = fit2->GetParameter(1);
      sigma1 = std::abs(fit2->GetParameter(2));
    }

    // third fit to extract the resolution
    static TF1* fit3 = new TF1("fit", ADCResolutionWithThreshold, -1000., 1000., 4);
    double xMin = mean1 - 2. * sigma1;
    double xMax = mean1 + 2. * sigma1;
    double meanADC = 0.5 * (minADC + maxADC);
    fit3->SetParameters(norm, mean1, sigma1, meanADC);
    fit3->FixParameter(3, meanADC);
    status = projY->Fit(fit3, "BQ", "", xMin, xMax);
    if (status != 0) {
      printf("%s: third fit first attempt failed with status %d (result = [%f, %f, %f])\n",
             projY->GetName(), status, fit3->GetParameter(0), fit3->GetParameter(1), fit3->GetParameter(2));
      fit3->SetParameters(norm, 0., 0.5 * sigma1, meanADC);
      status = projY->Fit(fit3, "BQ", "", xMin, xMax);
      if (status != 0) {
        printf("%s: third fit second attempt failed with status %d (result = [%f, %f, %f])\n",
               projY->GetName(), status, fit3->GetParameter(0), fit3->GetParameter(1), fit3->GetParameter(2));
      }
    }

    list->Add(projY);
  }

  return list;
}

#endif
