#include "SimulationTestSupport.hpp"
#include "rheology/fn/SilicateResponse.hpp"

#include <algorithm>
#include <array>
#include <limits>

namespace derivean::simulation::test {
namespace {

using namespace rheology;

SilicateLoad moltenPeridotite() {
    // Huang, Li & Murakami (2024), section 2. Formula amounts scaled to
    // moles of atoms, equivalent to 62 moles of dry oxide coordinates.
    SilicateLoad load;
    load.pressurePascals = 100000.;
    load.temperatureKelvin = 2000.;
    auto& liquid = load.liquidElements;
    liquid[chemistry::magnesium] = 30. * .024305;
    liquid[chemistry::silicon] = 24. * .028085;
    liquid[chemistry::iron] = 4. * .055845;
    liquid[chemistry::aluminium] = 3. * .026982;
    liquid[chemistry::calcium] = 2. * .040078;
    liquid[chemistry::sodium] = .022990;
    liquid[chemistry::oxygen] = 89. * .015999;
    return load;
}

void checkLiquid(int& failures) {
    auto load = moltenPeridotite();
    const auto dry = evaluateSilicateResponse(load);
    // Decimal evaluation of Russell et al. (2024), equations 1–3,
    // Mg#=3000/34. Tolerances allow rounding of the power and oxide sums.
    requireSimulationNear(failures, "Dry 2000 K, 1 bar", dry.effectiveViscosityPascalSeconds.value_or(-1.),
                          .056086857456561391, 1.e-15, "Pa s");
    requireSimulationCondition(failures,
                               !dry.extrapolatedLiquidViscosity && !dry.shearStressPascals &&
                                   dry.liquidViscosityPascalSeconds == dry.effectiveViscosityPascalSeconds,
                               "Pure liquid needs no rate to report viscosity, unknown rate gives no stress");
    auto altered = load;
    altered.liquidElements[chemistry::oxygen] = .015999;
    requireSimulationCondition(failures, !evaluateSilicateResponse(altered).liquidViscosityPascalSeconds,
                               "Not enough oxygen for the nominal oxide recipe");
    altered = load;
    altered.liquidElements[chemistry::sulfur] = 100.;
    requireSimulationCondition(failures, !evaluateSilicateResponse(altered).liquidViscosityPascalSeconds,
                               "Dilution by sulfur changes actual dry mass");
    altered.liquidElements[chemistry::sulfur] = .0001;
    requireSimulationCondition(failures, evaluateSilicateResponse(altered).extrapolatedLiquidViscosity,
                               "Trace mass outside the fit is reported");
    load.shearRatePerSecond = -2.;
    load.liquidElements[chemistry::hydrogen] = 8. * .001008;
    load.liquidElements[chemistry::oxygen] += 4. * .015999;
    const auto wet = evaluateSilicateResponse(load);
    requireSimulationNear(failures, "4/66 mole fraction water, 2000 K, -2/s", wet.shearStressPascals.value_or(1.),
                          -.044101513289179121, 1.e-15, "Pa");
    for (double& quantity : load.liquidElements) {
        quantity *= 1.e17;
    }
    load.pressurePascals = 7.e9;
    const auto compressed = evaluateSilicateResponse(load);
    requireSimulationCondition(failures,
                               compressed.extrapolatedLiquidViscosity &&
                                   compressed.liquidViscosityPascalSeconds > wet.liquidViscosityPascalSeconds,
                               "Hydrous high pressure is an extrapolation, elevated pressure increases viscosity");
    load.liquidElements[chemistry::iron] *= 10.;
    requireSimulationCondition(failures, !evaluateSilicateResponse(load).liquidViscosityPascalSeconds,
                               "Iron-rich liquid outside the ultramafic calibration family");

    // Huang et al., figure 2. Read at 4000 K, 131 GPa. This AIMD datum
    // was not a fit parameter. Compare with the published 0.21 dex fit scale.
    load = moltenPeridotite();
    load.temperatureKelvin = 4000.;
    load.pressurePascals = 131.e9;
    const auto deep = evaluateSilicateResponse(load);
    requireSimulationNear(failures, "Peridotite AIMD 4000 K, 131 GPa",
                          std::log10(deep.liquidViscosityPascalSeconds.value_or(0.)), std::log10(.18), .21, "dex");
    // The shallow end misses the AIMD point (~0.0014 Pa s) by a factor
    // of ~6.8. Check the calculation and disclosure, not agreement.
    load.pressurePascals = 2.e9;
    const auto shallow = evaluateSilicateResponse(load);
    requireSimulationNear(failures, "VFT extrapolation 4000 K, 2 GPa",
                          shallow.liquidViscosityPascalSeconds.value_or(-1.), .00020450572630184626, 1.e-17, "Pa s");
    requireSimulationCondition(failures, deep.extrapolatedLiquidViscosity && shallow.extrapolatedLiquidViscosity,
                               "Both hot predictions are extrapolations");
    load.pressurePascals = 160.e9;
    load.temperatureKelvin = 6000.;
    requireSimulationCondition(failures, evaluateSilicateResponse(load).extrapolatedLiquidViscosity,
                               "Outer comparison envelope remains flagged");
    load.pressurePascals += 1.;
    requireSimulationCondition(failures, !evaluateSilicateResponse(load).liquidViscosityPascalSeconds,
                               "Pressure above 160 GPa must not be clipped");
    load.pressurePascals = 140.e9;
    load.temperatureKelvin += 1.;
    requireSimulationCondition(failures, !evaluateSilicateResponse(load).liquidViscosityPascalSeconds,
                               "Temperature above 6000 K must not be clipped");
}

void checkFallingSpheres(int& failures) {
    // Liebske (2005) tables 5.1–5.2. Independent conversion of 100 g
    // (SiO2 46.1, Al2O3 4.0, FeO 8.8, MgO 37.5 and CaO 3.6 wt%).
    SilicateLoad load;
    auto& liquid = load.liquidElements;
    liquid[chemistry::silicon] = .021548832448446315;
    liquid[chemistry::aluminium] = .0021170447524053314;
    liquid[chemistry::iron] = .006840320694838818;
    liquid[chemistry::magnesium] = .022614070563715758;
    liquid[chemistry::calcium] = .0025729051126130143;
    liquid[chemistry::oxygen] = .04430682642798076;
    // All reported runs, including cell C and S1129, in table order.
    constexpr std::array<std::array<double, 3>, 21> observations{
        {{2.5, 2053., .057}, {4.2, 2073., .084}, {6.9, 2223., .093},  {3.4, 2093., .050}, {4., 2283., .0230},
         {4., 2173., .0282}, {2.5, 2043., .096}, {2.5, 2223., .0203}, {6., 2143., .127},  {5., 2123., .094},
         {7., 2293., .056},  {11., 2173., .048}, {11., 2373., .019},  {10., 2373., .052}, {10., 2403., .031},
         {9., 2443., .043},  {9., 2523., .023},  {1.9, 2123., .071},  {1.9, 2283., .022}, {12.5, 2253., .032},
         {12.5, 2273., .018}}};
    std::array<double, observations.size()> errors{};
    for (std::size_t index = 0; index < observations.size(); ++index) {
        const auto [pressureGigapascals, temperatureKelvin, viscosityPascalSeconds] = observations[index];
        load.pressurePascals = pressureGigapascals * 1.e9;
        load.temperatureKelvin = temperatureKelvin;
        const auto predicted = evaluateSilicateResponse(load).liquidViscosityPascalSeconds;
        errors[index] = std::abs(std::log10(predicted.value_or(0.) / viscosityPascalSeconds));
    }
    // Russell et al. fig. 6B: most observations within 0.25 dex.
    // S1123 (9 GPa, 2443 K) misses even 0.50 dex at the central values.
    std::sort(errors.begin(), errors.end());
    requireSimulationNear(failures, "Median absolute log residual, 21 withheld falling-sphere observations",
                          errors[errors.size() / 2], 0., .25, "dex");
}

void checkSuspension(int& failures) {
    auto load = moltenPeridotite();
    load.crystalVolumeFraction = .33;
    const auto suspended = evaluateSilicateResponse(load);
    const double reference = 4. * .056086857456561391;
    requireSimulationNear(failures, "Half the smooth maximum packing at 1/s",
                          suspended.suspensionReferenceViscosityPascalSeconds.value_or(-1.), reference, 5.e-15, "Pa s");
    requireSimulationNear(failures, "Flow exponent at half packing", suspended.suspensionFlowIndex.value_or(-1.),
                          79. / 80., 2.e-16, "dimensionless");
    requireSimulationCondition(failures, !suspended.effectiveViscosityPascalSeconds && !suspended.shearStressPascals,
                               "No fictitious shear in a suspension");
    load.shearRatePerSecond = 0.;
    const auto resting = evaluateSilicateResponse(load);
    requireSimulationCondition(failures, resting.shearStressPascals == 0. && !resting.effectiveViscosityPascalSeconds,
                               "Power-law zero-rate limit yields zero stress without a finite viscosity");
    load.shearRatePerSecond = -4.;
    const auto sheared = evaluateSilicateResponse(load);
    requireSimulationNear(failures, "Packing 1/2, flow index 79/80, -4/s", sheared.shearStressPascals.value_or(0.),
                          -reference * std::pow(4., 79. / 80.), 2.e-14, "Pa");
    load.crystalSurface = EquantCrystalSurface::Rough;
    requireSimulationCondition(failures,
                               evaluateSilicateResponse(load).effectiveViscosityPascalSeconds >
                                   sheared.effectiveViscosityPascalSeconds,
                               "Rough grains increase resistance at the same shear rate");
    load.crystalVolumeFraction = .45;
    requireSimulationCondition(failures, !evaluateSilicateResponse(load).effectiveViscosityPascalSeconds,
                               "Rough crystal packing above 0.8 is outside the flow index fit");
    load.crystalVolumeFraction = .8;
    const auto dense = evaluateSilicateResponse(load);
    requireSimulationCondition(failures,
                               dense.liquidViscosityPascalSeconds && !dense.effectiveViscosityPascalSeconds &&
                                   !dense.suspensionReferenceViscosityPascalSeconds,
                               "Dense mixture with known liquid retains only the liquid response");
    load.bubbleVolumeFraction = .25;
    requireSimulationCondition(failures, !evaluateSilicateResponse(load).liquidViscosityPascalSeconds,
                               "Combined phase volumes above one reject the load");
}

void checkCrystalCreep(int& failures) {
    SilicateLoad load;
    load.crystalVolumeFraction = 1.;
    load.pressurePascals = 40.e9;
    load.temperatureKelvin = 2300.;
    load.shearRatePerSecond = 0.;
    requireSimulationCondition(failures, !evaluateSilicateResponse(load).effectiveViscosityPascalSeconds,
                               "Unidentified solids do not inherit a creep law from depth alone");
    load.crystalAssemblage = CrystalAssemblage::BridgmaniteFerropericlase;
    requireSimulationCondition(failures, !evaluateSilicateResponse(load).effectiveViscosityPascalSeconds,
                               "Unknown grain size is not a reference grain size");
    load.grainDiameterMeters = 100.e-6;
    // Decimal evaluation of Paul et al. (2024) at M5 reference grain size.
    // At 1 MPa each parallel mechanism carries half the total rate.
    const double diffusionViscosity = 2.2047878202013791e21;
    load.shearRatePerSecond.reset();
    const auto unmeasured = evaluateSilicateResponse(load);
    requireSimulationNear(failures, "40 GPa, 2300 K, unknown shear, upper bound",
                          unmeasured.creepViscosityUpperBoundPascalSeconds.value_or(0.), diffusionViscosity,
                          2.e-14 * diffusionViscosity, "Pa s");
    requireSimulationCondition(failures, !unmeasured.effectiveViscosityPascalSeconds && !unmeasured.shearStressPascals,
                               "Creep bound is not an observation of shear");
    load.shearRatePerSecond = 0.;
    requireSimulationNear(failures, "40 GPa, 2300 K, 100 micrometres, zero shear",
                          evaluateSilicateResponse(load).effectiveViscosityPascalSeconds.value_or(0.),
                          diffusionViscosity, 2.e-14 * diffusionViscosity, "Pa s");
    load.shearRatePerSecond = -9.0711676728027535e-16;
    requireSimulationNear(failures, "40 GPa, 2300 K, 100 micrometres, equal creep rates",
                          evaluateSilicateResponse(load).shearStressPascals.value_or(0.), -1.e6, 2.e-8, "Pa");
    load.grainDiameterMeters = 200.e-6;
    load.shearRatePerSecond = 5.1025318159515488e-16;
    requireSimulationNear(failures, "Double grains reduce diffusion rate eightfold at fixed stress",
                          evaluateSilicateResponse(load).shearStressPascals.value_or(0.), 1.e6, 2.e-8, "Pa");
}

} // namespace

int runRheologyTests() {
    int failures = 0;
    checkLiquid(failures);
    checkFallingSpheres(failures);
    checkSuspension(failures);
    checkCrystalCreep(failures);
    auto load = moltenPeridotite();
    for (double invalid : {-1., 1.01, std::numeric_limits<double>::quiet_NaN()}) {
        load.crystalVolumeFraction = invalid;
        requireSimulationCondition(failures, !evaluateSilicateResponse(load).liquidViscosityPascalSeconds,
                                   "Invalid volume fraction rejects the local state");
    }
    return failures;
}

} // namespace derivean::simulation::test
