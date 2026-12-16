* [Requirements](#requirements)
* [Macros](#macros)
  * [ClusterFit.C](#clusterfitc)
  * [BuildToyMC.C](#buildtoymcc)
  * [K3Sparse.C](#k3sparsec)
  * [ProjectionK3Sparse.C](#projectionk3sparsec)
  * [ResidualsSparse.C](#residualssparsec)
  * [ProjectionSparse.C](#projectionsparsec)
  * [DrawResolutionRatioComp.C](#drawresolutionratiocompc)
* [Utils](#utils)
  * [FitUtils.h](#fitutilsh)
  * [ToyMCUtils.h](#toymcutilsh)
  * [ResolutionUtils.h](#resolutionutilsh)
  * [PlotsUtils.h](#plotsutilsh)

# Requirements

Same as [README.md](README.md#requirements): the input `clusters.root` must be produced by `SelectClusters.C` with the appropriate reconstruction options.

These macros implement a **ToyMC closure test** for the tuning of the MCH noise model. The goal is to find the noise parameters `sigma_input` such that the ADC residuals extracted from the ToyMC match those from DATA (`sigma_output(TMC) = sigma_output(DATA)`).

The typical pipeline is:
```
clusters.root (DATA)
  --> ClusterFit.C        --> clusterfit_data.root
  --> BuildToyMC.C        --> tmc.root
  --> ClusterFit.C        --> clusterfit_tmc.root
  --> ResidualsSparse.C   --> residuals_{data,tmc}.root
  --> ProjectionSparse.C  --> projection_{data,tmc}.root
  --> DrawResolutionRatioComp.C  --> comparison.root
```

K3 parameters can be studied independently with `K3Sparse.C` + `ProjectionK3Sparse.C`.

# Macros

## ClusterFit.C

### Description
- Loop over the clusters selected by [SelectClusters.C](README.md#selectclustersc) (DATA) or produced by [BuildToyMC.C](#buildtoymcc) (TMC).
- Apply selections on track angle (< 10°), digit time, mono-cathode precluster, composite precluster, digit charge, precluster charge asymmetry (< 0.5) and fittability.
- Fit the digits of each selected precluster with Mathieson functions using configurable parameters.

### Output
The output is a root file named `newclusters_XXX.root`, where `XXX` lists the input parameters, and stored at the same location as the input file `inFile` in a subdirectory `inFile__fit/`. It contains:
* a tree named `data`. Each entry contains:
    * the original cluster and associated track parameters, track time and digits (preserved from input)
    * a new `o2::mch::Cluster` at the fitted position: (branch `newClusters`)
    * the fit parameters `{X, Y, k3x, k3y, Qb, Qnb}`: `std::array<double, 6>` (branch `fitParameters`)
    * the p-value and chi2 of the fit: `double` (branches `pvalue`, `chi2`)
    * if the input comes from [BuildToyMC.C](#buildtoymcc), the true pre-noise parameters branch `parameters` is propagated unchanged to the output
* canvases with control plots of the selected preclusters

### Parameters
- `run`: run number
- `inFile`: input file
- `fitAsymm` (default `true`): if `true`, the bending and non-bending total charges `Qb`/`Qnb` are fitted separately; if `false`, a single charge is used for both cathodes
- `errorMode` (default `"MLS"`): type of error used to weight the chi2 of the fit:
  - `"LS"`: standard error expected from the fit (`sigma = errorAlpha * sqrt(ADCfit)`)
  - `"MLS"`: standard error (`sigma = errorAlpha * sqrt(ADC)`)
  - `"MC"`: original noise used in MC (`sigma = 0.5 * (sqrt(nSamples) + errorAlpha)`)
  - `"MULT_X_Y_Z"`: parameterized noised used in TMC (`sigma = X*sqrt(Q) + Y*Q + Z*Q*sqrt(Q)`)
  - `"const"`: constant (`sigma = errorAlpha`)
- `errorAlpha` (default `1.`): scaling factor or additional error applied in some `errorMode`
- `k3x`, `k3y` (default `0.3`): Mathieson K3 values used to initialize the fit
- `correctCharge` (default `false`): if `true`, use the corrected bending/non-bending precluster charges with the Mathieson charge fraction computed at the cluster position instead of the raw charges to initialize the fit
- `fix` (default `{0,0,1,1,0,0}`): array of 6 flags to fix the fit parameters `{X, Y, k3x, k3y, Qb, Qnb}` (1 = fixed, 0 = free); by default K3 parameters are fixed to `k3x`/`k3y`
- `minADC` (default `14`): if positive, discards preclusters with at least one digit having `ADC < minADC`; if negative, keeps only preclusters that would be rejected by the positive cut (i.e. preclusters with at least one digit having `ADC < |minADC|`)
- `minADCFit` (default `0`): same as `minADC` but the selection in done with the ADC value expected from the fit

### Example
```shell
gSystem->Load("libO2MCHMappingImpl4")
.x ClusterFit.C+(559410,"clusters_pT1GeV-p10GeV.root",true,"MLS",1.,0.3,0.3,false,{0,0,1,1,0,0},14.,0.)
```

---

## BuildToyMC.C

### Description
- Loop over clusters selected by [SelectClusters.C](README.md#selectclustersc) and possibly refitted by [ClusterFit.C](#clusterfitc).
- Apply selections on track angle (< 10°), digit time, mono-cathode precluster, composite precluster, digit charge and expected charge, precluster charge asymmetry and corrected charge asymmetry and fittability.
- Regenerate the digits of each selected precluster based on the input precluster/cluster/fit informations (bending and non-bending charges, position) and the parameterized detector response (Mathieson K3, noise, asymmetry, threshold).

### Output

The output is a root file named `clusters_XXX.root`, where `XXX` lists the input parameters, and stored at the same location as the input file `inFile` in a subdirectory `inFile__tmc/`. It contains a tree named `data` with branches holding:
  * the original track parameters and track time (preserved from input)
  * a new `o2::mch::Cluster` at the simulated position
  * the generated digits
  * the **true** parameters `{X, Y, k3x, k3y, Qb, Qnb}` used to generate the precluster. `Qb` and `Qnb` are the simulated precluster bending and non-bending charges including the charge asymmetry generated according to the `asymm` mode.

### Parameters

- `run`: run number
- `inFile`: input file
- `mode`:
  - `"single"` = run the toy MC once per selected precluster and reject only empty or mono-cathode simulated ones
  - `"retry"` = run the toy MC until the simulated precluster passes the same selections as the input precluster (except the ones requiring a refit) or the maximum number of retries (maxTrials) is reached
- `selectFittable`: select fittable preclusters (must be enabled if any fit parameter is used, for consistency)
- `selectCharge` (used for precluster selection):
  - `"corrected"` = use corrected precluster bending and non-bending charges
  - `"fit"` = use cluster bending and non-bending charges from fit
- `selectK3xy` (used for precluster selection):
  - `"X_Y"` = use k3x = X and k3y = Y values
  - `"fit"` = use k3x and k3y from fit
- `pos` (used for precluster selection and generation):
  - `"original"` = use original cluster position
  - `"fit"` = use cluster position from fit
- `genCharge` (used for precluster generation):
  - `"corrected"` = use corrected precluster bending and non-bending charges
  - `"fit"` = use cluster bending and non-bending charges from fit
- `genK3xy` (used for precluster generation):
  - `"X_Y"` = use k3x = X and k3y = Y values
  - `"predefined"` = use predefined k3x and k3y values
  - `"fit"` = use k3x and k3y from fit
- `asymm`:
  - `"none"` = no asymmetry
  - `"copy"` = copy the asymmetry from the data or from the fit
  - `"gaus_X"` = default asymm function in MC * X
  - `"tripleGaus"` = triple gaussians
- `noise`:
  - `"none"` = no noise
  - `"MC_X"` = gaussian noise with sigma = 0.5 * (sqrt(nSamples) + X)
  - `"MULT_X_Y_Z"` = gaussian noise with sigma = X * sqrt(ADC) + Y * ADC + Z * sqrt(ADC) * ADC
  - `"predefined"` = tuning per-station and cathode (defined in [ToyMCUtils.h](#toymcutilsh))
- `threshold`:
  - `"none"` = no threshold (just > 0)
  - `"gaus"` = gaussian MC threshold + cutoff at 14
  - `"const"` = constant MC threshold
- `maxTrials`: number of times the toy MC is retried before the precluster is dropped
- `minADC`: select preclusters with all digit charges above this threshold (or reject them if minADC < 0)
- `minADCFit`: select preclusters with all digit charges from the theoretical Mathieson distribution above this threshold (or reject them if minADCFit < 0)

### Example
```shell
gSystem->Load("libO2MCHMappingImpl4")
.x BuildToyMC.C+(559410,"clusters_pT1GeV-p10GeV__fit/newclusters_true_MLS_1_0.3_0.3_false_0-0-1-1-0-0_14_0.root","retry",true,"fit","fit","fit","fit","fit","copy","MULT_1_0_0","gaus",50,14.,5.)
```

---

## K3Sparse.C

### Description
- Loop over the clusters from a ClusterFit output.
- Apply the same selections as [ClusterFit.C](#clusterfitc): track angle, digit time, mono-cathode rejection, disjoint precluster rejection, fittability, charge asymmetry, K3, and ADC cuts.
- Fill a 8-dimensional THnSparse per station with axes `{pvalue, K3x, K3y, ADC_cluster, p, phi, Asymm, Wire}` to study the distribution of the Mathieson K3 parameters as a function of kinematic and cluster variables.
- To be projected with [ProjectionK3Sparse.C](#projectionk3sparsec).

The THnSparse axes are:
| Axis | Variable | Description |
|---|---|---|
| 0 | `pvalue` | p-value of the Mathieson fit |
| 1 | `K3x` | fitted `sqrt(K3x)` Mathieson parameter |
| 2 | `K3y` | fitted `sqrt(K3y)` Mathieson parameter |
| 3 | `ADC_cluster` | total cluster charge `sqrt(Qb * Qnb)` |
| 4 | `p` | track total momentum (GeV/c) |
| 5 | `phi` | track angle at chamber (degrees) |
| 6 | `Asymm` | charge asymmetry `(Qnb - Qb) / (Qnb + Qb)` |
| 7 | `Wire` | distance to closest wire (0 = top, 1 = crossover, 2 = between) |

### Output
The output is a root file (default = `k3sparse.root`) containing:
* one `THnSparse` per station: `MultiK3PreClusterSt1`, `MultiK3PreClusterSt2`, `MultiK3PreClusterSt345`
* control canvases (`c_chi2_ndf`, `c_prob`, `c_k3x`, `c_k3y`)

### Parameters
- `run`: run number
- `inFile` (default `"clusters.root"`): input file — must be the output of [ClusterFit.C](#clusterfitc)
- `outFile` (default `"k3sparse.root"`): output file
- `minADCFit` (default `5`): same ADCfit cut as in [ResidualsSparse.C](#residualssparsec)

### Example
```shell
gSystem->Load("libO2MCHMappingImpl4")
.x K3Sparse.C+(529691, "clusterfit_data.root", "k3sparse.root")
```

---

## ProjectionK3Sparse.C

### Description
- Read the THnSparses produced by [K3Sparse.C](#k3sparsec).
- Apply optional range cuts on p-value, charge asymmetry, total charge, track momentum, track angle, and wire position.
- Project onto TH1D distributions of K3x and K3y for each station.

### Output
The output is a root file (default = `projection_sparse.root`) containing:
* for each station: `h1D_k3x_<station>` and `h1D_k3y_<station>` histograms

### Parameters
All cut parameters are `std::pair<std::optional<double>, std::optional<double>>` — omitting them (or passing `{std::nullopt, std::nullopt}`) disables the cut:
- `inFile`, `outFile`: input and output file paths
- `pvalue`: p-value range (axis 0 of the THnSparse), e.g. `{0.05, 1.0}` to reject bad fits
- `asym`: charge asymmetry `(Qnb - Qb) / (Qnb + Qb)` range (axis 6), e.g. `{-0.1, 0.1}`
- `chargetot`: total cluster charge `sqrt(Qb * Qnb)` range (axis 3), in ADC counts
- `p`: track total momentum range (axis 4), in GeV/c
- `phi`: track angle at chamber range (axis 5), in degrees
- `wire`: wire position cut (axis 7): `"top"`, `"crossover"`, `"between"`, or `""` for no cut

### Example
```shell
.x ProjectionK3Sparse.C+("k3sparse.root", "k3projection.root", {0.05, 1.0}, {-0.1, 0.1})
```

---

## ResidualsSparse.C

### Description
- Loop over clusters refitted by [ClusterFit.C](#clusterfitc).
- Apply selections on track angle (< 10°), digit time, mono-cathode precluster, composite precluster, digit charge and expected charge, precluster charge asymmetry and corrected or fitted charge asymmetry, K3 values and fittability.
- For each selected digit, fill a 10-dimensional THnSparse per station (see below).
- If the input comes from [BuildToyMC.C](#buildtoymcc) (branch `parameters` present), two additional THnSparse series are filled, with the following differences:
  - `Noise` series: `ADC_fit` is replaced by `ADC_true` computed with the MC-truth parameters and corresponding to the true digit charge without noise --> `residuals` = pure electronic noise, regardless of the asymmetry mode
  - `Total` series: `ADC_fit` is replaced by `ADC_true_woAsymm` computed with the MC-truth parameters except `Qb = Qnb = sqrt(Qb * Qnb)` and corresponding to the true digit charge without noise and charge asymmetry --> `residuals` = electronic noise + charge asymmetry

The THnSparse axes are:
| Axis | Variable | Description |
|---|---|---|
| 0 | `pvalue` | p-value of the Mathieson fit |
| 1 | `residuals` | `ADC_mes - ADC_fit` |
| 2 | `ADC_fit` | digit charge expected from the Mathieson fit |
| 3 | `ADC_mes` | measured digit charge |
| 4 | `ADC_cluster` | total cluster charge `sqrt(Qb * Qnb)` (same charges as for precluster selections) |
| 5 | `nSamples` | number of ADC samples associated with the measured digit charge |
| 6 | `Asymm` | cluster charge asymmetry `(Qnb - Qb) / (Qnb + Qb)` (same charges as for precluster selections) |
| 7 | `Wire` | position w.r.t. to closest wire (0 = top, 1 = crossover, 2 = between) |
| 8 | `Cathode` | cathode plane (-1 = non-bending, 1 = bending) |
| 9 | `fraction` | expected cluster charge fraction seen by the digit (computed with same parameters as `ADC_digit`) |

### Output
The output is a root file stored at the same location as the input file `inFile` and named `inFile__residuals_XXX.root`, where `XXX` lists the input parameters. It contains:
* `MultiResolutionPreClusterSt1/St2/St345`: Fit sparse (always produced)
* `MultiResolutionPreClusterNoiseSt1/St2/St345`: Noise sparse (ToyMC only)
* `MultiResolutionPreClusterTotalSt1/St2/St345`: Total sparse (ToyMC only)
* `h2ADCtrueVsADCfit_St1/St2/St345`: TH2D of `ADC_true` vs `ADC_fit` per station (ToyMC only) — allows diagnosing the bias between fitted and true expected digit charge
* control canvases (`c_chi2_ndf`, `c_prob`, `c_asymm`, `c_ADCtrueVsADCfit`)

### Parameters
- `run`: run number
- `inFile`: input file — must be the output of [ClusterFit.C](#clusterfitc) (DATA or TMC)
- `minADC` (default `14`): if positive, discards preclusters with at least one digit having `ADC < minADC`; if negative, keeps only preclusters that would be rejected by the positive cut (i.e. preclusters with at least one digit having `ADC < |minADC|`)
- `minADCFit` (default `5`): same as `minADC` but the selection in done with the expected digit charge from the fit
- `useCorrectedCharge` (default `false`): if `true`, uses the corrected bending/non-bending precluster charges instead of the fitted cluster charges for the precluster selection on charge asymmetry and `minADCFit` (in case e.g. bending and non-bending charges were not fitted separately). The same charges are used to fill the THnSparse variables `ADC_cluster` and `Asymm`.

### Example
```shell
gSystem->Load("libO2MCHMappingImpl4")
.x ResidualsSparse.C+(559410,"clusters_pT1GeV-p10GeV__fit/newclusters_true_MLS_1_0.3_0.3_false_0-0-1-1-0-0_14_0.root",14.,5.,false)
```

---

## ProjectionSparse.C

### Description
- Read the THnSparses produced by [ResidualsSparse.C](#residualssparsec).
- Automatically detects which sparse types are present in the file (`Fit`, `Noise`, `Total`) and skips those absent (e.g. on DATA input, only `Fit` is present).
- Apply optional range cuts on the THnSparse axes (see table in [ResidualsSparse.C](#residualssparsec)).
- Project onto a YvsX TH2D (residuals vs ADCfit by default), then further project it onto Y (residuals) histograms in various X (ADCfit) bins from which the resolution `sigma_output` is extracted via multiple fits using [ResolutionUtils.h](#resolutionutilsh).

### Output
The output is a root file stored at the same location as the input file `inFile` and named `inFile__projection_XXX.root`, where `XXX` lists the input parameters. It contains:
* a `TList` named `Residual_<SparseType>_<Station>_<Cathode>` for each combination found (e.g. `Residual_Fit_St1_Bend`, `Residual_Noise_St2_NBend`, `Residual_Total_St345_Bend`, ...), which contains the list of Y (residuals) histograms with their latest fit
* the binning in X (ADCfit) used to project the YvsX TH2D and study the resolution
* one canvas per sparse type present (`c_2Dresiduals_Fit`, `c_2Dresiduals_Noise`, `c_2Dresiduals_Total`) showing the YvsX TH2D.

### Parameters
- `inFile`: input file
- `binning`: the binning in X (ADCfit) can be adjusted automatically ("auto"), fixed ("fix") or copied from `binRefFile` ("copy")
- `binRefFile`: reference file from which the binning in X (ADCfit) is taken
- `projYX` (default `{1, 2}`): axes indices for the 2D projection `{Y axis, X axis}` — default is residuals (axis 1) vs ADCfit (axis 2)
- `asymm`: cluster charge asymmetry range cut (axis 6), e.g. `{-0.1, 0.1}`
- `chargetot`: total cluster charge range cut (axis 4), in ADC counts
- `pvalue`: cluster fit p-value range cut (axis 0), e.g. `{0.05, 1.0}` to reject bad fits
- `nsamples`: digit nSamples range cut (axis 5)
- `fraction`: digit exected charge fraction range cut (axis 9), e.g. `{0.1, 1.0}`
- `wire`: cluster vs wire position cut (axis 7): `"top"`, `"crossover"`, `"between"`, or `""` for no cut

### Example
```shell
.x ProjectionSparse.C+("newclusters_true_MLS_1_0.3_0.3_false_0-0-1-1-0-0_14_0__residuals_14_5_false.root","auto")
```

---

## DrawResolutionRatioComp.C

### Description
- Read two `projection_sparse.root` files (typically one DATA and one TMC) produced by [ProjectionSparse.C](#projectionsparsec).
- For each `(station × cathode)` combination, produce 5 types of canvases:
    1. `sigma_output` vs ADCfit for the two inputs, overlaid with the theoretical noise curve from `noise`
    2. Ratio `sigma_output(file1) / sigma_output(file2)` vs ADCfit, overlaid with the theoretical noise curve from `noise`
    3. Mean of the residuals distribution vs ADCfit for the two inputs
    4. Reduced chi2 of the sigma extraction vs ADCfit for the two inputs
    5. Residuals distribution in slices of ADCfit for the two inputs

### Output
The output is a root file (default = `resolution_ratio.root`) containing:
* canvases for each of the 5 types above, per station and cathode

### Parameters
- `file1` (default `"data_projection_sparse.root"`): first input file, typically DATA
- `file2` (default `"tmc_projection_sparse.root"`): second input file, typically TMC
- `outFile` (default `"resolution_ratio.root"`): output file
- `sparseType1` (default `"Fit"`): sparse type to read from `file1` — `"Fit"`, `"Noise"`, or `"Total"`
- `sparseType2` (default `"Fit"`): sparse type to read from `file2` — `"Fit"`, `"Noise"`, or `"Total"`; can differ from `sparseType1` to compare e.g. `"Noise"` (TMC) vs `"Fit"` (DATA)
- `noise` (default `""`): theoretical noise model to overlay on canvases — same string convention as [BuildToyMC.C](#buildtoymcc):
  - `""`: default to `sqrt(ADC)` (alpha = 1)
  - `"sADC_XpX"`: `alpha * sqrt(ADC)`
  - `"MC_XpX"`: `0.5 * (sqrt(nSamples) + XpX)`
  - `"MULT_XpX_XpX_XpX"`: `alpha*sqrt(ADC) + beta*ADC + gamma*ADC*sqrt(ADC)`

### Example
```shell
// compare Fit (DATA) vs Fit (TMC) with MULT theoretical curve:
.x DrawResolutionRatioComp.C+("projection_data.root", "projection_tmc.root", "comparison.root", "Fit", "Fit", "MULT_1p3_0p0_0p005")
// compare Noise (TMC) vs Fit (DATA):
.x DrawResolutionRatioComp.C+("projection_data.root", "projection_tmc.root", "comparison.root", "Fit", "Noise", "MULT_1p3_0p0_0p005")
```

# Utils

## FitUtils.h

Contains the Mathieson fit function used by [ClusterFit.C](#clusterfitc):
- `ROOT::Fit::FitResult Fit(const std::vector<Digit>& digits, const std::array<double, 6> param, const std::array<int, 6> fix, bool fitAsymm, ErrorFunc error)`: runs the Minuit fit on a precluster and returns the ROOT fit result

## ToyMCUtils.h

Contains the core functions for ToyMC digit generation used by [BuildToyMC.C](#buildtoymcc):
- `void TMC(std::vector<Digit>& digits, int32_t time, int deId, std::array<double, 6> param, GenerateAsymm generateAsymm, AddNoise addNoise, IsAboveThreshold isAboveThreshold)`: main ToyMC function: regenerates the digits of a precluster simulating the detector response
- `AddNoise GetAddNoiseFunc(std::string mode)`: returns the function adding the noise to the digit charge after Mathieson integration
- `GenerateAsymm GetGenerateAsymmFunc(std::string mode)`: returns the function generating the cluster charge asymmetry
- `IsAboveThreshold GetIsAboveThresholdFunc(std::string mode)`: returns the function selecting digit charges above threshold

## ResolutionUtils.h

Contains the functions to fill the THnSparses and study the digit charge resolution, used by [ResidualsSparse.C](#residualssparsec) and [ProjectionSparse.C](#projectionsparsec):
- `THnSparseD* CreatePreClusterInfoMULTI(const char* extension = "")`: creates the THnSparse (10 axes) with digit and cluster informations
- `void FillResolutionInfo(const Digit& digit, double ADC_fit, double plane, const std::vector<double>& parameters, THnSparseD* h)`: fills one entry of the THnSparse created by `CreatePreClusterInfoMULTI`
- `SetupBinsFunc GetSetupBinsFunc(std::string binning = "auto", std::string binRefFile = "")`: returns the function that will define the binning in X to study the resolution versus X from a YvxX TH2D
- `TList* Resolution(const TH2D* hist2D, const Intervals& intervals)`: projects the residuals vs ADC_fit 2D histograms in various bins of ADC_fit defined by `intervals`, fit the residuals distributions to extract the resolution `sigma_output` and returns them.

## PlotsUtils.h

Contains utility functions to produce and draw control plots, used by [ResidualsSparse.C](#residualssparsec) and [ProjectionSparse.C](#projectionsparsec).
