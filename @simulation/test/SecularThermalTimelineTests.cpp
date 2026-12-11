#include "PlanetConservationChecks.hpp"
#include "SimulationTestSupport.hpp"

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <thread>

namespace derivean::simulation::test {
namespace {

void verifyFullTimelineEvolutionAndConservation(int& failureCount) {
    using namespace secularThermal;
    const double secondsPerYear = chronology::secondsPerJulianYear;
    const double fullAgeSeconds = chronology::planetGenerationYears * secondsPerYear;

    // Compare canonical L=4 with L=3 at 4.568 Gyr and L=5 at 5 Myr.
    const SecularThermalConfiguration standardConfiguration{.subdivisionLevel =
                                                                sphere::standardPlanetarySubdivisionLevel};
    const double highDetailHorizonSeconds = 5.0e6 * secondsPerYear;
    SecularThermalConfiguration mediumConfiguration = standardConfiguration;
    mediumConfiguration.subdivisionLevel = 3U;
    SecularThermalConfiguration highDetailConfiguration = standardConfiguration;
    highDetailConfiguration.subdivisionLevel = sphere::highDetailPlanetarySubdivisionLevel;

    SecularThermalPlanetState mediumState{};
    SecularThermalPlanetState highDetailState{};
    std::jthread meshConvergenceThread([&] {
        mediumState = evaluateSecularThermalPlanetAtAge(mediumConfiguration, fullAgeSeconds);
        highDetailState = evaluateSecularThermalPlanetAtAge(highDetailConfiguration, highDetailHorizonSeconds);
    });

    auto state = initializeSecularThermalPlanet(standardConfiguration);
    SecularThermalPlanetState checkpointSample{};
    SecularThermalPlanetState standardHighDetailSample{};
    const auto startWall = std::chrono::steady_clock::now();
    const bool reachedHighDetailHorizon =
        advanceSecularThermalCanonicalSteps(state, highDetailHorizonSeconds) &&
        sampleSecularThermalPlanetAtTarget(state, highDetailHorizonSeconds, standardHighDetailSample);
    const bool reachedTenMillionYears =
        reachedHighDetailHorizon && advanceSecularThermalCanonicalSteps(state, 10.0e6 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(state, 10.0e6 * secondsPerYear, checkpointSample);
    const bool initialViscosityValid = reachedTenMillionYears && hasZeroClampedMantleViscosity(checkpointSample);
    const bool reachedOneBillionYears =
        reachedTenMillionYears && advanceSecularThermalCanonicalSteps(state, 1.0e9 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(state, 1.0e9 * secondsPerYear, checkpointSample);
    const bool laterViscosityValid = reachedOneBillionYears && hasZeroClampedMantleViscosity(checkpointSample);
    const bool reachedFullAge = reachedOneBillionYears && advanceSecularThermalPlanet(state, fullAgeSeconds);
    if (currentTest.verbose) {
        std::printf("[secular-thermal] L=4 4.568 Gyr in %.3f s, %llu steps, mantle %.2f K, inner core %.2f km, energy "
                    "residual %.3e\n",
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - startWall).count(),
                    static_cast<unsigned long long>(state.completedSubstepCount),
                    state.meanMantlePotentialTemperatureKelvin, state.core.innerCoreRadiusMeters * 1.0e-3,
                    state.ledger.relativeEnergyBalanceResidual);
    }
    requireSimulationCondition(
        failureCount,
        initialViscosityValid && laterViscosityValid && reachedFullAge && state.elapsedSeconds == fullAgeSeconds &&
            hasConservativeMantleEvolution(state),
        "L=4 unclamped viscosity at 10 Myr and 1 Gyr, closed ledgers and <1e-12 divergence at 4.568 Gyr");

    // At the reference age all four decay factors are one. Partitioning must preserve
    // total power to the same relative tolerance as the radiogenic mass inventory.
    const auto& interior = standardConfiguration.interiorConfiguration;
    const double referencePowerWatts =
        mantleTotalMassKilograms *
        (interior.uranium238PresentPowerWattsPerKilogram + interior.uranium235PresentPowerWattsPerKilogram +
         interior.thorium232PresentPowerWattsPerKilogram + interior.potassium40PresentPowerWattsPerKilogram);
    requireSimulationNear(failureCount, "L=4 at 4.568 Gyr, four-isotope radiogenic power", state.radiogenicPowerWatts,
                          referencePowerWatts, referencePowerWatts * 1.0e-12, "W");
    requireSimulationNear(failureCount, "L=4 at 4.568 Gyr, mantle plus crust",
                          state.mantleRadiogenicPowerWatts + state.crustRadiogenicPowerWatts, referencePowerWatts,
                          referencePowerWatts * 1.0e-12, "W");
    // At the solar reference age Gough's luminosity factor is unity. Use the same
    // irradiance resolution as the independent orbital test.
    requireSimulationNear(failureCount, "L=4 at 4.568 Gyr, solar irradiance", state.solarConstantWattsPerSquareMeter,
                          astronomy::PlanetaryOrbitConfiguration{}.presentSolarConstantWattsPerSquareMeter, 0.1,
                          "W/m^2");

    // 2. Causal ablations (zero gravity, disabled convection, no radiogenics, no core) & 5x step refinement.
    const SecularThermalConfiguration baselineCoarseConfiguration{.subdivisionLevel =
                                                                      sphere::coarsePostImpactSubdivisionLevel};
    SecularThermalConfiguration zeroGravityConfiguration = baselineCoarseConfiguration;
    zeroGravityConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
    SecularThermalConfiguration disabledConvectionConfiguration = baselineCoarseConfiguration;
    disabledConvectionConfiguration.enableMantleConvection = false;
    SecularThermalConfiguration noRadiogenicConfiguration = baselineCoarseConfiguration;
    noRadiogenicConfiguration.enableRadiogenicHeating = false;
    SecularThermalConfiguration noCoreConfiguration = baselineCoarseConfiguration;
    noCoreConfiguration.enableCoreHeatFlux = false;
    SecularThermalConfiguration refinedConvectiveConfiguration = baselineCoarseConfiguration;
    refinedConvectiveConfiguration.maximumSecularStepYears = 1.0e6;
    SecularThermalConfiguration refinedNonConvectiveConfiguration = disabledConvectionConfiguration;
    refinedNonConvectiveConfiguration.maximumSecularStepYears = 1.0e6;

    const auto baselineCoarse = evaluateSecularThermalPlanetAtAge(baselineCoarseConfiguration, fullAgeSeconds);
    const auto repeatedBaseline = evaluateSecularThermalPlanetAtAge(baselineCoarseConfiguration, fullAgeSeconds);
    const auto zeroGravityState = evaluateSecularThermalPlanetAtAge(zeroGravityConfiguration, fullAgeSeconds);
    const auto disabledConvectionState =
        evaluateSecularThermalPlanetAtAge(disabledConvectionConfiguration, fullAgeSeconds);
    const auto noRadiogenicState = evaluateSecularThermalPlanetAtAge(noRadiogenicConfiguration, fullAgeSeconds);
    const auto noCoreState = evaluateSecularThermalPlanetAtAge(noCoreConfiguration, fullAgeSeconds);
    const auto refinedConvectiveState =
        evaluateSecularThermalPlanetAtAge(refinedConvectiveConfiguration, fullAgeSeconds);
    const auto refinedNonConvectiveState =
        evaluateSecularThermalPlanetAtAge(refinedNonConvectiveConfiguration, fullAgeSeconds);

    const bool ablationsValid =
        baselineCoarse.lastAdvanceSucceeded && baselineCoarse.elapsedSeconds == fullAgeSeconds &&
        zeroGravityState.lastAdvanceSucceeded && zeroGravityState.elapsedSeconds == fullAgeSeconds &&
        zeroGravityState.rootMeanSquareMantleSpeedMetersPerSecond == 0.0 && zeroGravityState.activePlumeCount == 0U &&
        zeroGravityState.ledger.energyBalanceWithinTolerance && disabledConvectionState.lastAdvanceSucceeded &&
        disabledConvectionState.rootMeanSquareMantleSpeedMetersPerSecond == 0.0 &&
        disabledConvectionState.activePlumeCount == 0U && disabledConvectionState.ledger.energyBalanceWithinTolerance &&
        noRadiogenicState.lastAdvanceSucceeded && noRadiogenicState.ledger.cumulativeRadiogenicEnergyJoules == 0.0 &&
        baselineCoarse.meanMantlePotentialTemperatureKelvin - noRadiogenicState.meanMantlePotentialTemperatureKelvin >
            100.0 &&
        noRadiogenicState.ledger.energyBalanceWithinTolerance && noCoreState.lastAdvanceSucceeded &&
        noCoreState.ledger.cumulativeCoreToMantleEnergyJoules == 0.0 &&
        noCoreState.core.coreMantleBoundaryTemperatureKelvin == initialCoreMantleBoundaryTemperatureKelvin &&
        noCoreState.core.innerCoreRadiusMeters == 0.0 && noCoreState.ledger.energyBalanceWithinTolerance;
    requireSimulationCondition(failureCount, ablationsValid,
                               "Zero-gravity, disabled-convection, no-radiogenic, and no-core 4.568 Gyr ablations "
                               "reach full age and conserve energy");

    const auto computeBulkMantleTemperature = [](const SecularThermalPlanetState& planet) {
        return upperMantleMassFraction * planet.meanMantlePotentialTemperatureKelvin +
               lowerMantleMassFraction * planet.meanLowerMantlePotentialTemperatureKelvin;
    };
    // Pure mantle-convection 5x step refinement stays tightly converged (< 5 K bulk mantle, < 5 K CMB), while the
    // full coupled 42-cell plate+crust system remains bounded (< 12 K bulk mantle, < 10 K CMB = 0.25%).
    SecularThermalConfiguration bareConvectiveConfiguration = baselineCoarseConfiguration;
    bareConvectiveConfiguration.enableTectonicPlates = false;
    bareConvectiveConfiguration.enableCrustEvolution = false;
    SecularThermalConfiguration refinedBareConvectiveConfiguration = bareConvectiveConfiguration;
    refinedBareConvectiveConfiguration.maximumSecularStepYears = 1.0e6;
    const auto bareConvectiveState = evaluateSecularThermalPlanetAtAge(bareConvectiveConfiguration, fullAgeSeconds);
    const auto refinedBareConvectiveState =
        evaluateSecularThermalPlanetAtAge(refinedBareConvectiveConfiguration, fullAgeSeconds);
    const double bareConvectiveBulkDifference = std::abs(computeBulkMantleTemperature(bareConvectiveState) -
                                                         computeBulkMantleTemperature(refinedBareConvectiveState));
    const double bareConvectiveCoreDifference =
        std::abs(bareConvectiveState.core.coreMantleBoundaryTemperatureKelvin -
                 refinedBareConvectiveState.core.coreMantleBoundaryTemperatureKelvin);

    const double nonConvectiveDifference = std::abs(disabledConvectionState.meanMantlePotentialTemperatureKelvin -
                                                    refinedNonConvectiveState.meanMantlePotentialTemperatureKelvin);
    const double convectiveBulkDifference =
        std::abs(computeBulkMantleTemperature(baselineCoarse) - computeBulkMantleTemperature(refinedConvectiveState));
    const double convectiveCoreDifference = std::abs(baselineCoarse.core.coreMantleBoundaryTemperatureKelvin -
                                                     refinedConvectiveState.core.coreMantleBoundaryTemperatureKelvin);
    requireSimulationCondition(
        failureCount,
        repeatedBaseline.lastAdvanceSucceeded && refinedConvectiveState.lastAdvanceSucceeded &&
            refinedNonConvectiveState.lastAdvanceSucceeded && bareConvectiveState.lastAdvanceSucceeded &&
            refinedBareConvectiveState.lastAdvanceSucceeded &&
            baselineCoarse.meanMantlePotentialTemperatureKelvin ==
                repeatedBaseline.meanMantlePotentialTemperatureKelvin &&
            baselineCoarse.ledger.energyBalanceResidualJoules == repeatedBaseline.ledger.energyBalanceResidualJoules,
        "Expected successful 4.568 Gyr refinement runs and identical baseline temperature and energy replay");
    requireSimulationNear(failureCount, "5x refinement, no convection, mantle difference", nonConvectiveDifference, 0.0,
                          1.5, "K");
    requireSimulationNear(failureCount, "5x refinement, bare mantle difference", bareConvectiveBulkDifference, 0.0, 5.0,
                          "K");
    requireSimulationNear(failureCount, "5x refinement, bare core difference", bareConvectiveCoreDifference, 0.0, 5.0,
                          "K");
    requireSimulationNear(failureCount, "5x refinement, coupled mantle difference", convectiveBulkDifference, 0.0, 12.0,
                          "K");
    requireSimulationNear(failureCount, "5x refinement, coupled core difference", convectiveCoreDifference, 0.0, 10.0,
                          "K");

    // 3. Compare bulk and shell temperatures at matching ages against L=4.
    meshConvergenceThread.join();
    requireSimulationCondition(failureCount,
                               mediumState.lastAdvanceSucceeded && mediumState.elapsedSeconds == fullAgeSeconds &&
                                   mediumState.cells.size() == 642U &&
                                   mediumState.ledger.energyBalanceWithinTolerance &&
                                   mediumState.crust.massLedger.massBalanceWithinTolerance,
                               "Expected L=3 to reach 4.568 Gyr with 642 cells and closed mass and energy ledgers");
    requireSimulationNear(failureCount, "L=3, 4.568 Gyr, relative energy residual",
                          mediumState.ledger.relativeEnergyBalanceResidual, 0.0, 1.0e-11, "relative");
    requireSimulationNear(failureCount, "L=3 vs L=4, 4.568 Gyr, bulk mantle", computeBulkMantleTemperature(mediumState),
                          computeBulkMantleTemperature(state), 25.0, "K");
    requireSimulationCondition(
        failureCount,
        highDetailState.lastAdvanceSucceeded && highDetailState.elapsedSeconds == highDetailHorizonSeconds &&
            highDetailState.cells.size() == 10242U && highDetailState.ledger.energyBalanceWithinTolerance &&
            highDetailState.crust.massLedger.massBalanceWithinTolerance,
        "Expected L=5 to reach 5 Myr with 10242 cells and closed mass and energy ledgers");
    requireSimulationNear(failureCount, "L=5, 5 Myr, relative energy residual",
                          highDetailState.ledger.relativeEnergyBalanceResidual, 0.0, 1.0e-11, "relative");
    requireSimulationNear(failureCount, "L=5 vs L=4, 5 Myr, bulk mantle", computeBulkMantleTemperature(highDetailState),
                          computeBulkMantleTemperature(standardHighDetailSample), 12.0, "K");
    requireSimulationNear(failureCount, "L=5 vs L=4, 5 Myr, upper mantle",
                          highDetailState.meanMantlePotentialTemperatureKelvin,
                          standardHighDetailSample.meanMantlePotentialTemperatureKelvin, 18.0, "K");
    requireSimulationNear(failureCount, "L=5 vs L=4, 5 Myr, lower mantle",
                          highDetailState.meanLowerMantlePotentialTemperatureKelvin,
                          standardHighDetailSample.meanLowerMantlePotentialTemperatureKelvin, 18.0, "K");
}

} // namespace

int runSecularThermalTimelineTests() {
    int failureCount = 0;
    verifyFullTimelineEvolutionAndConservation(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
