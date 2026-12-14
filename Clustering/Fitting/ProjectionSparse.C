#include <cmath>
#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include <fmt/format.h>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <THnSparse.h>
#include <TROOT.h>

#include "PlotsUtils.h"
#include "ResolutionUtils.h"

typedef std::pair<std::optional<double>, std::optional<double>> Range;

//_________________________________________________________________________________________________
/// This macro creates a root file containing, for each (station x cathode x sparse type) combination,
/// a 2D projection histogram according to projYX (default is residual vs ADC from fit)
/// + a list of 1D projection histograms along Y in various bins of X
/// from which the resolution in extracted (meaningful if projYX = {1, 2}).
/// Sparse types: Fit (sigma_output), Noise (sigma_noise, ToyMC only), Total (sqrt(sigma_noise^2+sigma_Y^2), ToyMC only).
/// - binning in X can be adjusted automatically ("auto"), fixed ("fix") or copied from binRef file ("copy")
/// - a range of cluster charge asymmetry, cluster charge, pvalue, NofSamples and charge fraction seen by digits can be selected
/// - clusters can also be selected according to their distance to the closest wire ("top", "between" or "crossover")
/// The output file name is based on inFile and stored at the same location
void ProjectionSparse(const std::string inFile,
                      const std::string binning = "auto", const std::string binRefFile = "",
                      const std::pair<int, int> projYX = {1, 2},
                      const Range asymm = {std::nullopt, std::nullopt},
                      const Range chargetot = {std::nullopt, std::nullopt},
                      const Range pvalue = {std::nullopt, std::nullopt},
                      const Range nsamples = {std::nullopt, std::nullopt},
                      const Range fraction = {std::nullopt, std::nullopt},
                      const std::string wire = "")
{

  // currently the function that extracts the resolution works with residuals vs ADC_fit 2D histograms
  if (projYX.first != 1 && projYX.second != 2) {
    std::cout << "-- WARNING -- : extraction of resolution expects projYX = {1, 2} ({residuals, ADC_fit})" << endl;
  }

  // check to requested selections
  auto info = [](const std::string& label, const auto& range) {
    if (range.first && range.second) {
      std::cout << "-- INFO -- : " << label << " selection is activated\n";
      std::cout << "SELECTION : " << *range.first << " < " << label << " < " << *range.second << "\n";
    }
  };

  info("Asymmetry", asymm);
  info("Total Charge (ADC)", chargetot);
  info("P-Value", pvalue);
  info("NofSamples", nsamples);
  info("Fraction", fraction);

  if (!wire.empty()) {
    if (wire != "top" && wire != "between" && wire != "crossover") {
      std::cerr << "unknown wire selection mode " << wire << ". Must be 'top', 'between' or 'crossover'" << std::endl;
      exit(-1);
    }
    std::cout << "-- INFO -- : WIRE selection is activated" << std::endl;
    std::cout << "SELECTION : " << wire << std::endl;
  }

  // get the function that will define the binning to study the resolution
  auto setupBins = GetSetupBinsFunc(binning, binRefFile);

  std::cout << "loading data ..." << std::endl;
  TFile f(inFile.c_str(), "read");
  if (f.IsZombie()) {
    std::cerr << "Error: Cannot open file " << inFile << std::endl;
    return;
  }

  // TList created on-the-fly for each (station x cathode x sparse type) found in the file
  std::map<std::string, std::vector<TH2D*>> labelHistos;
  std::vector<TList*> allListResidual;
  std::map<std::string, Intervals> allBins;
  std::string sStation[3] = {"St1", "St2", "St345"};

  // sparse types : {THnSparse name prefix, output label}
  // Noise and Total are only present in files produced from ToyMC input (see ResidualsSparse.C)
  const std::vector<std::pair<std::string, std::string>> sparseTypes = {
    {"MultiResolutionPreCluster", "Fit"},        // sigma_output (DATA or fitted TMC)
    {"MultiResolutionPreClusterNoise", "Noise"}, // sigma_noise (ToyMC only, asymm="copy" or "none")
    {"MultiResolutionPreClusterTotal", "Total"}  // sqrt(sigma_noise^2 + sigma_Y^2) (ToyMC only)
  };

  auto tStart = std::chrono::high_resolution_clock::now();
  std::cout << "looping over the THnSparses ..." << std::endl;

  for (const auto& [prefix, label] : sparseTypes) {
    for (int i = 0; i < 6; i++) {
      // multi dimensional histogram whose axes are : {pvalue, residuals, ADC_fit, ADC_mes, ADC_cluster, nSamples, Asymm, Wire, Cathode, fraction}
      auto sName = fmt::format("{}{}", prefix, sStation[i / 2]);
      auto hSparse = dynamic_cast<THnSparse*>(f.Get(sName.c_str()));
      if (!hSparse) {
        continue; // skip if sparse not present in file (Noise/Total absent on DATA input)
      }

      // apply range cuts if needed :
      auto setRangeUser = [hSparse](int axis, const Range& range) -> void {
        if (range.first && range.second) {
          hSparse->GetAxis(axis)->SetRangeUser(*range.first, *range.second);
        }
      };
      setRangeUser(0, pvalue);    // P-Value
      setRangeUser(6, asymm);     // Asymmetry
      setRangeUser(4, chargetot); // Total Charge (ADC)
      setRangeUser(5, nsamples);  // nSamples
      setRangeUser(9, fraction);  // fraction

      TAxis* axis7 = hSparse->GetAxis(7); // Wire
      if (wire == "top") {
        axis7->SetRange(1, 1);
      } else if (wire == "between") {
        axis7->SetRange(3, 3);
      } else if (wire == "crossover") {
        axis7->SetRange(2, 2);
      }

      TAxis* axis8 = hSparse->GetAxis(8); // Cathode
      std::string cathode = (i % 2 == 0) ? "Bend" : "NBend";
      if (i % 2 == 0) {
        axis8->SetRange(2, 2); // Bending bin
      } else {
        axis8->SetRange(1, 1); // NonBending bin
      }

      // 2D projection
      TH2D* h2D = dynamic_cast<TH2D*>(hSparse->Projection(projYX.first, projYX.second));
      auto hTitle = fmt::format("{}_{}_{}", label, sStation[i / 2], cathode);
      auto hName = fmt::format("h2D_{}", hTitle);
      h2D->SetName(hName.c_str());
      h2D->SetTitle(hTitle.c_str());
      h2D->SetDirectory(0);

      // define the binning to study the resolution
      auto bins = setupBins(h2D);
      if (label == "Fit") {
        auto bName = fmt::format("Bins_{}_{}", hTitle, h2D->GetXaxis()->GetTitle());
        allBins.try_emplace(bName, bins);
      }

      // extract the resolution in each bin
      auto list = Resolution(h2D, bins);
      auto lName = fmt::format("Residual_{}", hTitle);
      list->SetName(lName.c_str());
      allListResidual.push_back(list);

      // reduce the binning to avoid memory issue when saving the canvas
      h2D->RebinX(5);

      int firstBin = h2D->GetXaxis()->FindBin(20);
      int lastBin = h2D->FindLastBinAbove(0);
      if (lastBin > firstBin) {
        h2D->GetXaxis()->SetRange(firstBin, lastBin);
      }

      labelHistos[label].push_back(h2D);
    }
  }

  gStyle->SetOptStat(1);
  for (const auto& [prefix, label] : sparseTypes) {
    if (labelHistos.count(label) && !labelHistos[label].empty()) {
      auto cName = fmt::format("c_2Dresiduals_{}", label);
      plot2D(labelHistos[label], cName.c_str(), "residuals vs ADC", true);
    }
  }

  std::cout << "Saving plots ..." << std::endl;

  auto addExt = [](std::string label, const Range& range) -> std::string {
    if (range.first && range.second) {
      return fmt::format("_{}_{}-{}", label, *range.first, *range.second);
    }
    return "";
  };

  auto outFileExt = fmt::format("__projection_{}", binning);
  outFileExt += addExt("asymm", asymm);
  outFileExt += addExt("chargetot", chargetot);
  outFileExt += addExt("pvalue", pvalue);
  outFileExt += addExt("nsamples", nsamples);
  outFileExt += addExt("fraction", fraction);
  if (!wire.empty()) {
    outFileExt += fmt::format("_{}", wire);
  }
  outFileExt += ".root";

  std::filesystem::path inFilePath(inFile);
  auto outFile = inFilePath.parent_path() / (inFilePath.stem().string() + outFileExt);
  TFile fOut(outFile.c_str(), "recreate");
  if (fOut.IsZombie()) {
    std::cerr << "Error: Cannot open output file " << outFile << std::endl;
    return;
  }

  for (auto* list : allListResidual) {
    fOut.WriteTObject(list, list->GetName());
  }

  for (const auto& [name, bins] : allBins) {
    fOut.WriteObject(&bins, name.c_str());
  }

  for (const auto& [prefix, label] : sparseTypes) {
    auto cName = fmt::format("c_2Dresiduals_{}", label);
    if (TCanvas* c = dynamic_cast<TCanvas*>(gROOT->FindObject(cName.c_str()))) {
      c->Write();
    }
  }

  fOut.Close();

  auto tEnd = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> timer = tEnd - tStart;
  cout << "processing completed. Duration = " << timer.count() << " s" << endl;
  cout << "input file : " << inFile << endl;
  cout << "output file : " << outFile << endl;
}
