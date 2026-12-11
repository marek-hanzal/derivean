#include "PlanetConservationChecks.hpp"
#include "SimulationTestSupport.hpp"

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
    double mediumWallMilliseconds = 0.0;
    SecularThermalPlanetState highDetailState{};
    double highDetailWallMilliseconds = 0.0;
    std::jthread meshConvergenceThread([&] {
        const auto mediumStart = std::chrono::steady_clock::now();
        mediumState = evaluateSecularThermalPlanetAtAge(mediumConfiguration, fullAgeSeconds);
        mediumWallMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - mediumStart).count();

        const auto highDetailStart = std::chrono::steady_clock::now();
        highDetailState = evaluateSecularThermalPlanetAtAge(highDetailConfiguration, highDetailHorizonSeconds);
        highDetailWallMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - highDetailStart).count();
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
    const bool convergedAndDeterministic =
        repeatedBaseline.lastAdvanceSucceeded && refinedConvectiveState.lastAdvanceSucceeded &&
        refinedNonConvectiveState.lastAdvanceSucceeded && bareConvectiveState.lastAdvanceSucceeded &&
        refinedBareConvectiveState.lastAdvanceSucceeded && nonConvectiveDifference < 1.5 &&
        bareConvectiveBulkDifference < 5.0 && bareConvectiveCoreDifference < 5.0 && convectiveBulkDifference < 12.0 &&
        convectiveCoreDifference < 10.0 &&
        baselineCoarse.meanMantlePotentialTemperatureKelvin == repeatedBaseline.meanMantlePotentialTemperatureKelvin &&
        baselineCoarse.ledger.energyBalanceResidualJoules == repeatedBaseline.ledger.energyBalanceResidualJoules;
    if (currentTest.verbose) {
        std::printf("[secular-convergence] 1D dT=%.3f K, bare-conv dT=%.3f K (dT_cmb=%.3f K), coupled dT=%.3f K "
                    "(dT_cmb=%.3f K)\n",
                    nonConvectiveDifference, bareConvectiveBulkDifference, bareConvectiveCoreDifference,
                    convectiveBulkDifference, convectiveCoreDifference);
    }
    requireSimulationCondition(failureCount, convergedAndDeterministic,
                               "4.568 Gyr integration is bit-deterministic and converges under 5x step refinement");

    // 3. Full 4.568 Gyr 4x mesh convergence (L=3 642 cells vs L=4 2,562 cells) and L=5 (10,242 cells) lockup/quench
    //    verification against canonical L=4.
    meshConvergenceThread.join();
    const double mediumBulkDifference =
        std::abs(computeBulkMantleTemperature(mediumState) - computeBulkMantleTemperature(state));
    const bool mediumValid = mediumState.lastAdvanceSucceeded && mediumState.elapsedSeconds == fullAgeSeconds &&
                             mediumState.cells.size() == 642U && mediumState.ledger.energyBalanceWithinTolerance &&
                             mediumState.crust.massLedger.massBalanceWithinTolerance &&
                             std::abs(mediumState.ledger.relativeEnergyBalanceResidual) < 1.0e-11 &&
                             mediumBulkDifference < 25.0;
    if (currentTest.verbose) {
        std::printf("[secular-thermal] L=3 (642 cells) 0->4.568 Gyr in %.1f ms (%llu steps), "
                    "T_u=%.1f K (L4=%.1f K, T_l=%.1f K, L4=%.1f K), plumes=%u, R_ic=%.1f km, drift=%.3e (%s)\n",
                    mediumWallMilliseconds, static_cast<unsigned long long>(mediumState.completedSubstepCount),
                    mediumState.meanMantlePotentialTemperatureKelvin, state.meanMantlePotentialTemperatureKelvin,
                    mediumState.meanLowerMantlePotentialTemperatureKelvin,
                    state.meanLowerMantlePotentialTemperatureKelvin, mediumState.activePlumeCount,
                    mediumState.core.innerCoreRadiusMeters * 1.0e-3, mediumState.ledger.relativeEnergyBalanceResidual,
                    mediumValid ? "PASS" : "FAIL");
    }
    requireSimulationCondition(failureCount, mediumValid,
                               "L=3 mass and energy budgets, bulk temperature within 25 K of L=4 at 4.568 Gyr");

    const double highDetailBulkDifference = std::abs(computeBulkMantleTemperature(highDetailState) -
                                                     computeBulkMantleTemperature(standardHighDetailSample));
    const bool highDetailValid =
        highDetailState.lastAdvanceSucceeded && highDetailState.elapsedSeconds == highDetailHorizonSeconds &&
        highDetailState.cells.size() == 10242U && highDetailState.ledger.energyBalanceWithinTolerance &&
        highDetailState.crust.massLedger.massBalanceWithinTolerance &&
        std::abs(highDetailState.ledger.relativeEnergyBalanceResidual) < 1.0e-11 && highDetailBulkDifference < 12.0 &&
        std::abs(highDetailState.meanMantlePotentialTemperatureKelvin -
                 standardHighDetailSample.meanMantlePotentialTemperatureKelvin) < 18.0 &&
        std::abs(highDetailState.meanLowerMantlePotentialTemperatureKelvin -
                 standardHighDetailSample.meanLowerMantlePotentialTemperatureKelvin) < 18.0;
    if (currentTest.verbose) {
        std::printf("[secular-thermal] L=5 (10242 cells) 0->5 Myr in %.1f ms (%llu steps), "
                    "T_u=%.1f K (L4=%.1f K, T_l=%.1f K, L4=%.1f K), lockup=%d, drift=%.3e (%s)\n",
                    highDetailWallMilliseconds, static_cast<unsigned long long>(highDetailState.completedSubstepCount),
                    highDetailState.meanMantlePotentialTemperatureKelvin,
                    standardHighDetailSample.meanMantlePotentialTemperatureKelvin,
                    highDetailState.meanLowerMantlePotentialTemperatureKelvin,
                    standardHighDetailSample.meanLowerMantlePotentialTemperatureKelvin,
                    highDetailState.isMagmaOceanLockedUp ? 1 : 0, highDetailState.ledger.relativeEnergyBalanceResidual,
                    highDetailValid ? "PASS" : "FAIL");
    }
    requireSimulationCondition(failureCount, highDetailValid,
                               "L=5 mass and energy, bulk within 12 K and each shell within 18 K of L=4 at 5 Myr");
}

} // namespace

int runSecularThermalTimelineTests() {
    int failureCount = 0;
    verifyFullTimelineEvolutionAndConservation(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
