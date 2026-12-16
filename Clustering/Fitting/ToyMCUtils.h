#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <functional>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "DataFormatsMCH/Digit.h"
#include "MCHMappingInterface/Segmentation.h"
#include "MCHSimulation/Response.h"
#include "Framework/Logger.h"

#include "DigitUtils.h"
#include "PreClusterUtils.h"

using o2::mch::Digit;
using o2::mch::Response;

// parameters are (charge, nSamples, deId, isBending), used or not depending on the function
typedef std::function<void(double&, uint32_t, int, bool)> AddNoise;

// parameters are (chargeB, chargeNB)
typedef std::function<void(double&, double&)> GenerateAsymm;

// parameter is (charge)
typedef std::function<bool(double)> IsAboveThreshold;

// generate random numbers
std::mt19937 mRandom{std::random_device{}()};

//_________________________________________________________________________________________________
bool extractValue(const std::string& str, size_t a, size_t b, double& value)
{
  /// extract the value from the string at the location [a, b[

  // check the location
  if (a >= b || b > str.size()) {
    return false;
  }

  try {
    std::string sub = str.substr(a, b - a);

    size_t idx;
    double tmp = std::stod(sub, &idx);

    // check that the full sub-string is numerical
    if (idx != sub.size() || !std::isfinite(tmp)) {
      return false;
    }

    value = tmp;
    return true;
  } catch (const std::exception&) {
    return false;
  }
}

//_________________________________________________________________________________________________
std::pair<double, double> GetK3xK3y(std::string k3xy, bool genMode)
{
  /// return k3x and k3y values if provided, or (-1, -1) otherwise

  // will use predefined or fit values
  if ((genMode && k3xy == "predefined") || k3xy == "fit") {
    return std::make_pair(-1., -1.);
  }

  // extract provided values
  double k3x, k3y;
  size_t p = k3xy.find('_');
  if (p == std::string::npos || k3xy.find('_', p + 1) != std::string::npos ||
      !extractValue(k3xy, 0, p, k3x) || !extractValue(k3xy, p + 1, k3xy.size(), k3y)) {
    LOGP(error, "GetK3xy: unknown {} mode {}. Must be 'X_Y'{} or 'fit'",
         genMode ? "gen" : "select", k3xy, genMode ? ", 'predefined'" : "");
    exit(-1);
  }
  if (genMode && (k3x < 1.e-5 || k3y < 1.e-5)) {
    LOGP(error, "GetK3xy: invalid gen k3 value(s) ({}, {})", k3x, k3y);
    exit(-1);
  }

  return std::make_pair(k3x, k3y);
}

//_________________________________________________________________________________________________
void AddConfiguredNoise(double& charge, int iSt, bool isBending)
{

  // tuning per-station and cathode
  static constexpr std::array<std::array<double, 2>, 3> alpha = {{{1.3, 1.3}, {0.79, 0.82}, {0.77, 0.93}}};
  static constexpr std::array<std::array<double, 2>, 3> beta = {{{-0.085, -0.095}, {0.0058, 0.012}, {-0.034, -0.068}}};
  static constexpr std::array<std::array<double, 2>, 3> gamma = {{{0.0048, 0.005}, {0.0067, 0.0071}, {0.004, 0.006}}};

  static std::normal_distribution mNoise{0., 1.};
  const int cathodeIndex = isBending ? 0 : 1;

  const double a = alpha[iSt][cathodeIndex];
  const double b = beta[iSt][cathodeIndex];
  const double g = gamma[iSt][cathodeIndex];

  const double sqrtQ = std::sqrt(charge);
  const double sigma = a * sqrtQ + b * charge + g * charge * sqrtQ;
  charge += mNoise(mRandom) * sigma;
}

//_________________________________________________________________________________________________
AddNoise GetAddNoiseFunc(std::string mode)
{
  /// return the function adding the noise to the digit charge

  // no noise
  if (mode == "none") {
    return [](double&, uint32_t, int, bool) -> void {};
  }

  // MC noise + constant : 0.5 * (sqrt(nSamples) + alpha)
  if (mode.rfind("MC_", 0) == 0) {
    double alpha;
    size_t p = mode.find('_');
    if (mode.find('_', p + 1) != std::string::npos || !extractValue(mode, p + 1, mode.size(), alpha)) {
      LOGP(error, "GetAddNoiseFunc: failed to parse {}", mode);
      exit(-1);
    }
    return [alpha](double& charge, uint32_t nSamples, int, bool) -> void {
      static std::normal_distribution mNoiseMC{0., 0.5};
      charge += mNoiseMC(mRandom) * (std::sqrt(static_cast<double>(nSamples)) + alpha);
    };
  }

  // parameterized noise : alpha * sqrt(charge) + beta * charge + gamma * charge^(3/2)
  if (mode.rfind("MULT_", 0) == 0) {
    double a, b, g;
    size_t p1 = mode.find('_');
    size_t p2 = mode.find('_', p1 + 1);
    size_t p3 = mode.find('_', p2 + 1);
    if (mode.find('_', p3 + 1) != std::string::npos || !extractValue(mode, p1 + 1, p2, a) ||
        !extractValue(mode, p2 + 1, p3, b) || !extractValue(mode, p3 + 1, mode.size(), g)) {
      LOGP(error, "GetAddNoiseFunc: failed to parse {}", mode);
      exit(-1);
    }
    return [a, b, g](double& charge, uint32_t, int, bool) -> void {
      static std::normal_distribution mNoise{0., 1.};
      const double sqrtQ = std::sqrt(charge);
      const double sigma = a * sqrtQ + b * charge + g * charge * sqrtQ;
      charge += mNoise(mRandom) * sigma;
    };
  }

  // tuned noise
  if (mode == "predefined") {
    return [](double& charge, uint32_t, int deId, bool isBending) -> void {
      int iSt = (deId < 300) ? 0 : ((deId < 500) ? 1 : 2);
      AddConfiguredNoise(charge, iSt, isBending);
    };
  }

  LOGP(error, "GetAddNoiseFunc: unknown mode {}. Must be 'none', 'MC_X', 'MULT_X_Y_Z' or 'predefined'", mode);
  exit(-1);
}

//_________________________________________________________________________________________________
GenerateAsymm GetGenerateAsymmFunc(std::string mode)
{
  /// return the function that generate cluster charge asymmetry

  // no asymmetry
  if (mode == "none") {
    return [](double& chargeB, double& chargeNB) -> void {
      double charge = std::sqrt(chargeB * chargeNB);
      chargeB = charge;
      chargeNB = charge;
    };
  }

  // input asymmetry
  if (mode == "copy") {
    return [](double&, double&) -> void {};
  }

  // MC asymmetry * constant
  if (mode.starts_with("gaus_")) {
    double gamma;
    size_t p = mode.find('_');
    if (mode.find('_', p + 1) != std::string::npos || !extractValue(mode, p + 1, mode.size(), gamma)) {
      LOGP(error, "GetGenerateAsymmFunc: failed to parse {}", mode);
      exit(-1);
    }
    return [gamma](double& chargeB, double& chargeNB) -> void {
      static std::normal_distribution mAsym{0., 0.055};
      double chargeCorr = std::exp(gamma * mAsym(mRandom));
      double charge = std::sqrt(chargeB * chargeNB);
      chargeB = charge * chargeCorr;
      chargeNB = charge / chargeCorr;
    };
  }

  // triple gaussian asymmetry
  if (mode == "tripleGaus") {
    LOGP(error, "GetGenerateAsymmFunc: mode {} not implemented yet", mode);
    exit(-1);
  }

  LOGP(error, "GetGenerateAsymmFunc: unknown mode {}. Must be 'none', 'copy', 'gaus_X' or 'tripleGaus'", mode);
  exit(-1);
}

//_________________________________________________________________________________________________
IsAboveThreshold GetIsAboveThresholdFunc(std::string mode)
{
  /// return the function that select digit charges above threshold

  // no threshold (just > 0)
  if (mode == "none") {
    return [](double charge) -> bool {
      return charge > 0.;
    };
  }

  // gaussian MC threshold + cutoff at 14
  if (mode == "gaus") {
    return [](double charge) -> bool {
      static std::normal_distribution mThreshold{22.2, 2.8};
      return charge > 14. && charge > mThreshold(mRandom);
    };
  }

  // constant MC threshold
  if (mode == "const") {
    return [](double charge) -> bool {
      return charge > 22.2;
    };
  }

  LOGP(error, "GetIsAboveThresholdFunc: unknown mode {}. Must be 'none', 'gaus' or 'const'", mode);
  exit(-1);
}

//_________________________________________________________________________________________________
void TMC(std::vector<Digit>& digits, int32_t time, int deId, std::array<double, 6>& param,
         GenerateAsymm generateAsymm, AddNoise addNoise, IsAboveThreshold isAboveThreshold)
{
  static const Response response[] = {{o2::mch::Station::Type1}, {o2::mch::Station::Type2345}};
  const auto& mathieson = GetMathieson((deId / 100 - 1) / 2, sqrt(param[2]), sqrt(param[3]));
  const auto& mSegmentation = o2::mch::mapping::segmentation(deId);
  int iSt = (deId < 300) ? 0 : 1;

  // generate cluster charge asymmetry
  generateAsymm(param[4], param[5]);

  // borders of charge integration area
  auto dxy = response[iSt].getSigmaIntegration() * response[iSt].getChargeSpread();
  auto xMin = param[0] - dxy;
  auto xMax = param[0] + dxy;
  auto yMin = param[1] - dxy;
  auto yMax = param[1] + dxy;

  mSegmentation.forEachPadInArea(xMin, yMin, xMax, yMax, [&](int padid) {
    auto dx = mSegmentation.padSizeX(padid) * 0.5;
    auto dy = mSegmentation.padSizeY(padid) * 0.5;
    auto xPad = mSegmentation.padPositionX(padid) - param[0];
    auto yPad = mSegmentation.padPositionY(padid) - param[1];
    double q = mathieson.integrate(xPad - dx, yPad - dy, xPad + dx, yPad + dy);
    if (response[iSt].isAboveThreshold(q)) {
      q *= mSegmentation.isBendingPad(padid) ? param[4] : param[5];
      auto nSamples = response[iSt].nSamples(q);
      addNoise(q, nSamples, deId, mSegmentation.isBendingPad(padid));
      if (isAboveThreshold(q)) {
        digits.emplace_back(deId, padid, std::round(q), time - 2, std::min(nSamples, 0x3FFU), false);
      }
    }
  });
}
