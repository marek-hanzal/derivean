#include "PlanetaryIsostasyComponentAndEdgeUnitTests.hpp"
#include "PlanetaryIsostasyContinuityUnitTests.hpp"
#include "PlanetaryIsostasyLowGravityUnitTests.hpp"
#include "PlanetaryIsostasyPlateIsolationUnitTests.hpp"
#include "PlanetaryIsostasySolverUnitTests.hpp"
#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/fn/EvaluateColumnIsostasy.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <cmath>
#include <cstdio>
#include <numeric>

namespace derivean::simulation::test {
namespace {

void verifyAiryPrattDynamicAndTrenchUnitLaws(int& failureCount) {
    using namespace crustEvolution;
    using namespace planetaryIsostasy;
    constexpr double gravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared;
    constexpr double mantleDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    constexpr double thermalExpansivity = secularThermal::mantleThermalExpansivityPerKelvin;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;

    // 1. Exact Airy compositional balance for shallow basalt, 35 km craton, AND deep metamorphic compaction (>0.70 GPa
    //    garnet-granulite/eclogite basalt + >1.60 GPa densified lower felsic crust).
    secularThermal::SecularThermalCellState isothermalMantle{};
    isothermalMantle.mantlePotentialTemperatureKelvin = 1'600.0;
    isothermalMantle.surfaceTemperatureKelvin = 1'600.0;

    CrustCellState ridgeBasalt{};
    ridgeBasalt.oceanicBasaltMassPerSquareMeter = 7'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    ridgeBasalt.crustMeanTemperatureKelvin = 1'600.0;
    refreshDerivedCrustCellProperties(ridgeBasalt);
    const auto ridgeIsostasy = evaluateColumnEquilibriumIsostasy(isothermalMantle, ridgeBasalt, 1'600.0,
                                                                 gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const double expectedRidgeAiry = 7'000.0 * (1.0 - oceanicBasaltDensityKilogramsPerCubicMeter / mantleDensity);

    CrustCellState continentalCraton{};
    continentalCraton.continentalFelsicMassPerSquareMeter = 35'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    continentalCraton.crustMeanTemperatureKelvin = 1'600.0;
    refreshDerivedCrustCellProperties(continentalCraton);
    const auto cratonIsostasy = evaluateColumnEquilibriumIsostasy(isothermalMantle, continentalCraton, 1'600.0,
                                                                  gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const double expectedCratonAiry = 35'000.0 * (1.0 - continentalFelsicDensityKilogramsPerCubicMeter / mantleDensity);

    CrustCellState deepMetamorphicColumn{};
    deepMetamorphicColumn.sedimentMassPerSquareMeter = 2'000.0 * sedimentDensityKilogramsPerCubicMeter;
    deepMetamorphicColumn.continentalFelsicMassPerSquareMeter =
        68'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    deepMetamorphicColumn.oceanicBasaltMassPerSquareMeter = 12'000.0 * oceanicBasaltDensityKilogramsPerCubicMeter;
    deepMetamorphicColumn.crustMeanTemperatureKelvin = 1'600.0;
    refreshDerivedCrustCellProperties(deepMetamorphicColumn);
    const auto deepIsostasy = evaluateColumnEquilibriumIsostasy(isothermalMantle, deepMetamorphicColumn, 1'600.0,
                                                                gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const double uncompactedThickness = 2'000.0 + 68'000.0 + 12'000.0;
    const auto deepDisabledAtGravity = evaluateColumnEquilibriumIsostasy(
        isothermalMantle, deepMetamorphicColumn, 1'600.0, gravityMetersPerSecondSquared, 0.0, 2.0e11, true, false);
    requireSimulationCondition(
        failureCount,
        std::abs(ridgeIsostasy.airyCrustalBuoyancyMeters - expectedRidgeAiry) < 1.0e-9 &&
            std::abs(cratonIsostasy.airyCrustalBuoyancyMeters - expectedCratonAiry) < 1.0e-9 &&
            std::abs(ridgeIsostasy.mohoDepthMeters - 7'000.0) < 1.0e-9 &&
            std::abs(cratonIsostasy.mohoDepthMeters - 35'000.0) < 1.0e-9 &&
            cratonIsostasy.airyCrustalBuoyancyMeters > ridgeIsostasy.airyCrustalBuoyancyMeters + 5'000.0 &&
            deepIsostasy.mohoDepthMeters < uncompactedThickness - 2'000.0 &&
            std::abs(deepDisabledAtGravity.mohoDepthMeters - deepIsostasy.mohoDepthMeters) < 1.0e-12 &&
            deepDisabledAtGravity.equilibriumElevationMeters == 0.0,
        "Airy balance matches shallow basalt/craton exactly and compacts deep >0.70/1.60 GPa metamorphic roots");

    // 2. Thermal Pratt lithospheric subsidence: mature 100 Myr ocean subsides significantly below a young 1 Myr ridge.
    secularThermal::SecularThermalCellState cooledOceanThermal = isothermalMantle;
    cooledOceanThermal.surfaceTemperatureKelvin = 288.0;
    CrustCellState youngOcean = ridgeBasalt;
    youngOcean.plateThermalAgeSeconds = 1.0e6 * secondsPerYear;
    youngOcean.crustMeanTemperatureKelvin = 950.0;
    CrustCellState oldOcean = ridgeBasalt;
    oldOcean.plateThermalAgeSeconds = 100.0e6 * secondsPerYear;
    oldOcean.crustMeanTemperatureKelvin = 500.0;
    const auto youngOceanIsostasy = evaluateColumnEquilibriumIsostasy(cooledOceanThermal, youngOcean, 1'600.0,
                                                                      gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto oldOceanIsostasy = evaluateColumnEquilibriumIsostasy(cooledOceanThermal, oldOcean, 1'600.0,
                                                                    gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const double ridgeToAbyssalDropMeters =
        youngOceanIsostasy.equilibriumElevationMeters - oldOceanIsostasy.equilibriumElevationMeters;
    requireSimulationCondition(
        failureCount,
        youngOceanIsostasy.thermalPrattSubsidenceMeters < 0.0 &&
            oldOceanIsostasy.thermalPrattSubsidenceMeters < youngOceanIsostasy.thermalPrattSubsidenceMeters &&
            ridgeToAbyssalDropMeters > 1'000.0 && ridgeToAbyssalDropMeters < 2'500.0,
        "Thermal Pratt cooling subsides 100 Myr oceanic crust 1.0-2.5 km (dry) below a young 1 Myr mid-ocean ridge");

    // 3. Dynamic topography: symmetric over plumes/downwellings, C1 smooth across phi in [0.25, 0.40], zero when off.
    secularThermal::SecularThermalCellState hotPlumeThermal = cooledOceanThermal;
    hotPlumeThermal.mantlePotentialTemperatureKelvin = 1'720.0;
    secularThermal::SecularThermalCellState coldDownwellingThermal = cooledOceanThermal;
    coldDownwellingThermal.mantlePotentialTemperatureKelvin = 1'480.0;
    secularThermal::SecularThermalCellState halfRampedMushThermal = hotPlumeThermal;
    halfRampedMushThermal.mantleMeltFraction = 0.325;
    secularThermal::SecularThermalCellState fluidMagmaThermal = hotPlumeThermal;
    fluidMagmaThermal.mantleMeltFraction = 0.80;
    const auto plumeIsostasy = evaluateColumnEquilibriumIsostasy(hotPlumeThermal, oldOcean, 1'600.0,
                                                                 gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto downwellingIsostasy = evaluateColumnEquilibriumIsostasy(
        coldDownwellingThermal, oldOcean, 1'600.0, gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto rampedIsostasy = evaluateColumnEquilibriumIsostasy(halfRampedMushThermal, oldOcean, 1'600.0,
                                                                  gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto magmaIsostasy = evaluateColumnEquilibriumIsostasy(fluidMagmaThermal, oldOcean, 1'600.0,
                                                                 gravityMetersPerSecondSquared, 0.0, 2.0e11, true);
    const auto disabledConvectionIsostasy = evaluateColumnEquilibriumIsostasy(
        hotPlumeThermal, oldOcean, 1'600.0, gravityMetersPerSecondSquared, 0.0, 2.0e11, false);
    const double expectedPlumeDynamic =
        dynamicTopographyAdmittanceFactor * thermalExpansivity * upperMantleDynamicTopographyDepthMeters * 120.0;
    requireSimulationCondition(
        failureCount,
        std::abs(plumeIsostasy.dynamicTopographyMeters - expectedPlumeDynamic) < 1.0e-9 &&
            std::abs(downwellingIsostasy.dynamicTopographyMeters + expectedPlumeDynamic) < 1.0e-9 &&
            std::abs(rampedIsostasy.dynamicTopographyMeters - 0.5 * expectedPlumeDynamic) < 1.0e-9 &&
            magmaIsostasy.dynamicTopographyMeters == 0.0 && disabledConvectionIsostasy.dynamicTopographyMeters == 0.0,
        "Convective dynamic topography matches G*alpha*H*dT, C1-ramps across [0.25, 0.40], and vanishes when off");

    // 4. Subduction trench flexure: exact planar Winkler volume across cell areas + continuous g = 0 contract.
    constexpr double edgeLength = 300'000.0;
    constexpr double slabPull = 6.0e12;
    const auto trenchIsostasy = evaluateColumnEquilibriumIsostasy(
        cooledOceanThermal, oldOcean, 1'600.0, gravityMetersPerSecondSquared, slabPull * edgeLength, 2.0e11, true);
    const auto fineAreaTrench = evaluateColumnEquilibriumIsostasy(
        cooledOceanThermal, oldOcean, 1'600.0, gravityMetersPerSecondSquared, slabPull * edgeLength, 1.0e9, true);
    const auto zeroGravityUnloaded =
        evaluateColumnEquilibriumIsostasy(cooledOceanThermal, continentalCraton, 1'600.0, 0.0, 0.0, 2.0e11, true);
    const auto tinyGravityUnloaded =
        evaluateColumnEquilibriumIsostasy(cooledOceanThermal, continentalCraton, 1'600.0, 1.0e-12, 0.0, 2.0e11, true);
    const auto zeroGravityUnsupportedLoad = evaluateColumnEquilibriumIsostasy(
        cooledOceanThermal, continentalCraton, 1'600.0, 0.0, slabPull * edgeLength, 2.0e11, true);
    const auto zeroGravitySupportedSphere =
        evaluateColumnEquilibriumIsostasy(cooledOceanThermal, oldOcean, 1'600.0, 0.0, slabPull * edgeLength, 2.0e11,
                                          true, true, secularThermal::planetReferenceRadiusMeters);
    const double expectedWinklerVolume = -(subductionTrenchFlexuralLoadMultiplier * slabPull * edgeLength) /
                                         (mantleDensity * gravityMetersPerSecondSquared);
    requireSimulationCondition(
        failureCount,
        std::abs(trenchIsostasy.trenchFlexureMeters * 2.0e11 - expectedWinklerVolume) < 1.0 &&
            std::abs(fineAreaTrench.trenchFlexureMeters * 1.0e9 - expectedWinklerVolume) < 1.0 &&
            isWithinTolerance(zeroGravityUnloaded.equilibriumElevationMeters,
                              tinyGravityUnloaded.equilibriumElevationMeters, 1.0e-12) &&
            zeroGravityUnloaded.mohoDepthMeters > 34'000.0 && zeroGravityUnloaded.trenchFlexureMeters == 0.0 &&
            !std::isfinite(zeroGravityUnsupportedLoad.equilibriumElevationMeters) &&
            zeroGravitySupportedSphere.trenchFlexureMeters < -1'000.0 &&
            std::isfinite(zeroGravitySupportedSphere.trenchFlexureMeters),
        "Subduction trench flexure conserves exact Winkler volume without capping and keeps g=0 continuous for "
        "unloaded and spherical membrane columns while flagging unsupported static loads");

    // 5. Unconditional viscoelastic relaxation across 0 s, 1 s, 1 * tau_iso, and 5 Myr.
    const double zeroStepElevation =
        computeRelaxedIsostaticElevationMeters(-1'500.0, 3'500.0, 0.0, isostaticRelaxationTimescaleSeconds);
    const double oneTauElevation = computeRelaxedIsostaticElevationMeters(
        0.0, 1'000.0, isostaticRelaxationTimescaleSeconds, isostaticRelaxationTimescaleSeconds);
    const double oneSecondElevation =
        computeRelaxedIsostaticElevationMeters(0.0, 1'000.0, 1.0, isostaticRelaxationTimescaleSeconds);
    const double geologicalStepElevation = computeRelaxedIsostaticElevationMeters(
        -2'000.0, 3'500.0, 5.0e6 * secondsPerYear, isostaticRelaxationTimescaleSeconds);
    requireSimulationCondition(
        failureCount,
        zeroStepElevation == -1'500.0 &&
            isWithinTolerance(oneTauElevation, 1'000.0 * (1.0 - std::exp(-1.0)), 1.0e-11) &&
            isWithinTolerance(oneSecondElevation, 1'000.0 / isostaticRelaxationTimescaleSeconds, 1.0e-12) &&
            geologicalStepElevation == 3'500.0,
        "Viscoelastic isostatic relaxation preserves elevation at dt=0 and matches 1-exp(-dt/tau) at 1 s, 20 kyr, 5 "
        "Myr");
}

void verifyPlanetaryVolumeConservationAndHypsometry(int& failureCount) {
    using namespace planetaryIsostasy;
    using namespace secularThermal;
    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const double fullAgeSeconds = chronology::planetGenerationYears * secondsPerYear;

    // Full 4.568 Gyr L=3 (642 cells) planetary hypsometry + ablations.
    const auto evolvedState = evaluateSecularThermalPlanetAtAge({.subdivisionLevel = 3U}, fullAgeSeconds);
    const auto& isostasy = evolvedState.isostasy;
    const double histogramSum =
        std::accumulate(isostasy.hypsometricAreaFractions.begin(), isostasy.hypsometricAreaFractions.end(), 0.0);
    std::printf("[planetary-isostasy] L=3 @4.568Gyr: min=%+.0f m, oc_mean=%+.0f m (mode=%+.0f m), "
                "cont_mean=%+.0f m (mode=%+.0f m), max=%+.0f m, moho=%.1f/%.1f km, mean=%.2e m, hist=%.12f\n",
                isostasy.minimumElevationMeters, isostasy.meanOceanicElevationMeters,
                isostasy.oceanicModalElevationMeters, isostasy.meanContinentalElevationMeters,
                isostasy.continentalModalElevationMeters, isostasy.maximumElevationMeters,
                isostasy.meanMohoDepthMeters * 1.0e-3, isostasy.maximumMohoDepthMeters * 1.0e-3,
                isostasy.meanElevationMeters, histogramSum);
    requireSimulationCondition(
        failureCount,
        evolvedState.lastAdvanceSucceeded && std::abs(isostasy.meanElevationMeters) < 1.0e-11 &&
            std::abs(histogramSum - 1.0) < 1.0e-12 &&
            isostasy.meanContinentalElevationMeters > isostasy.meanOceanicElevationMeters + 3'000.0 &&
            isostasy.hypsometricBimodalitySeparationMeters >= 3'000.0 && isostasy.minimumElevationMeters < -2'000.0 &&
            isostasy.maximumElevationMeters > 2'500.0 &&
            isostasy.maximumMohoDepthMeters > isostasy.meanMohoDepthMeters + 10'000.0,
        "4.568 Gyr planet develops bimodal continental/oceanic hypsometry with exact zero-mean datum");

    // Disabled isostasy, disabled convection, and zero-gravity ablations.
    const auto ablationAt = [&](SecularThermalConfiguration configuration) {
        configuration.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel;
        return evaluateSecularThermalPlanetAtAge(configuration, 200.0e6 * secondsPerYear);
    };
    const auto zeroGravityState = ablationAt({.surfaceGravityMetersPerSecondSquared = 0.0});
    const auto disabledState = ablationAt({.enablePlanetaryIsostasy = false});
    const auto noConvectionState = ablationAt({.enableMantleConvection = false});
    bool noConvectionHasZeroDynamicTopography = noConvectionState.lastAdvanceSucceeded;
    for (const auto& cell : noConvectionState.isostasy.cells) {
        noConvectionHasZeroDynamicTopography &= cell.dynamicTopographyMeters == 0.0;
    }
    requireSimulationCondition(
        failureCount,
        zeroGravityState.lastAdvanceSucceeded && zeroGravityState.isostasy.minimumElevationMeters == 0.0 &&
            zeroGravityState.isostasy.maximumElevationMeters == 0.0 && disabledState.lastAdvanceSucceeded &&
            disabledState.isostasy.minimumElevationMeters == 0.0 &&
            disabledState.isostasy.maximumElevationMeters == 0.0 && noConvectionHasZeroDynamicTopography,
        "Zero-gravity, disabled-isostasy, and disabled-convection ablations respect physical isolation invariants");
}

} // namespace

int runPlanetaryIsostasyTests() {
    int failureCount = 0;
    verifyAiryPrattDynamicAndTrenchUnitLaws(failureCount);
    verifyUnplatedTrianglePlateIsolationAndAtomicGuards(failureCount);
    verifyDisconnectedPlateComponentsAndSingleGraphConsistency(failureCount);
    verifyTrenchFlexureResolutionContinuityAndSphericalSweeps(failureCount);
    verifyScaleInvariantHelmholtzSolverAndNonNegativeBalance(failureCount);
    verifyLowGravitySphericalSubductionAndUncenteredDatum(failureCount);
    verifyPlanetaryVolumeConservationAndHypsometry(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
