#include <cmath>
#include <exception>
#include <functional>
#include <string>

#include "Framework/Logger.h"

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
double MCNoise(double nSamples, double alpha)
{
  /// return the MC noise + constant

  return 0.5 * (std::sqrt(nSamples) + alpha);
}

//_________________________________________________________________________________________________
std::function<double(double)> MCNoiseFunc(std::string mode)
{
  /// return the function noise(nSamples) corresponding to the noise mode MC_X

  double alpha;
  size_t p = mode.find('_');
  if (mode.find('_', p + 1) != std::string::npos || !extractValue(mode, p + 1, mode.size(), alpha)) {
    LOGP(error, "failed to parse {}", mode);
    exit(-1);
  }

  return [alpha](double nSamples) -> double {
    return MCNoise(nSamples, alpha);
  };
}

//_________________________________________________________________________________________________
double MULTNoise(double adc, double a, double b, double g)
{
  /// return the parameterized noise

  auto sqrtQ = std::sqrt(adc);
  return a * sqrtQ + b * adc + g * adc * sqrtQ;
}

//_________________________________________________________________________________________________
std::function<double(double)> MULTNoiseFunc(std::string mode)
{
  /// return the function noise(ADC) corresponding to the noise mode MULT_X_Y_Z

  double a, b, g;
  size_t p1 = mode.find('_');
  size_t p2 = mode.find('_', p1 + 1);
  size_t p3 = mode.find('_', p2 + 1);
  if (mode.find('_', p3 + 1) != std::string::npos || !extractValue(mode, p1 + 1, p2, a) ||
      !extractValue(mode, p2 + 1, p3, b) || !extractValue(mode, p3 + 1, mode.size(), g)) {
    LOGP(error, "failed to parse {}", mode);
    exit(-1);
  }

  return [a, b, g](double adc) -> double {
    return MULTNoise(adc, a, b, g);
  };
}

//_________________________________________________________________________________________________
double ConfiguredNoise(double adc, int iStation, bool isBending)
{
  /// return the configured noise per station and cathode
  /// iStation = 0 (station 1), 1 (station 2) or 2 (stations 3,4,5)

  static constexpr std::array<std::array<double, 2>, 3> a = {{{1.3, 1.3}, {0.79, 0.82}, {0.77, 0.93}}};
  static constexpr std::array<std::array<double, 2>, 3> b = {{{-0.085, -0.095}, {0.0058, 0.012}, {-0.034, -0.068}}};
  static constexpr std::array<std::array<double, 2>, 3> g = {{{0.0048, 0.005}, {0.0067, 0.0071}, {0.004, 0.006}}};

  const int iCathode = isBending ? 0 : 1;

  return MULTNoise(adc, a[iStation][iCathode], b[iStation][iCathode], g[iStation][iCathode]);
}
