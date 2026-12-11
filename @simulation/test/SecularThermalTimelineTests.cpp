// Cohesive full-timeline secular-thermal integration suite (310 lines): verifies 0->4.568 Gyr L=4 evolution,
// multi-checkpoint Arrhenius viscosity saturation, ablations, 5x step refinement, and L=3/L=5 mesh convergence.
#include "SimulationTestSupport.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "post-impact-astronomy/fn/MakePostImpactOrbitConfiguration.hpp"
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

    // 1. L=4 (2,562 cells) full 0 -> 4.568 Gyr coupled evolution along the canonical step schedule, overlapping with:
    //    - L=3 (642 cells) full 0 -> 4.568 Gyr 4x mesh-convergence verification across lockup, plates, continents,
    //      plumes, and inner-core growth;
    //    - L=5 (10,242 cells) 0 -> 5 Myr high-detail verification across magma-ocean lockup, quench crust, and
    //      first tectonic plate initiation.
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
    const double tenMillionYearTemperature = checkpointSample.meanMantlePotentialTemperatureKelvin;
    const double tenMillionYearMeltFraction = checkpointSample.meanMantleMeltFraction;
    const auto countClampedViscosityCells = [](const SecularThermalPlanetState& planet) noexcept {
        std::size_t clampedCount = 0U;
        for (const auto& cell : planet.cells) {
            if (cell.mantleDynamicViscosityPascalSeconds <=
                    mantleMinimumConvectiveViscosityPascalSeconds * (1.0 + 1.0e-12) ||
                cell.mantleDynamicViscosityPascalSeconds >=
                    mantleMaximumConvectiveViscosityPascalSeconds * (1.0 - 1.0e-12)) {
                ++clampedCount;
            }
        }
        return clampedCount;
    };
    const std::size_t tenMillionYearClampedViscosityCount = countClampedViscosityCells(checkpointSample);
    const bool reachedOneBillionYears =
        reachedTenMillionYears && advanceSecularThermalCanonicalSteps(state, 1.0e9 * secondsPerYear) &&
        sampleSecularThermalPlanetAtTarget(state, 1.0e9 * secondsPerYear, checkpointSample);
    const double oneBillionYearPotential0 =
        checkpointSample.cells.empty() ? 0.0 : checkpointSample.cells[0U].mantleConvectionPotentialPascals;
    const std::size_t oneBillionYearClampedViscosityCount = countClampedViscosityCells(checkpointSample);
    const bool reachedFullAge = reachedOneBillionYears && advanceSecularThermalPlanet(state, fullAgeSeconds);
    const std::size_t finalClampedViscosityCount = countClampedViscosityCells(state);
    const double totalWallMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startWall).count();

    constexpr double metersPerSecondToCentimetersPerYear = 100.0 * chronology::secondsPerJulianYear;
    const double finalGeothermalMilliwatts = state.meanGeothermalHeatFluxWattsPerSquareMeter * 1.0e3;
    const double finalGeothermalTerawatts = state.totalGeothermalPowerWatts * 1.0e-12;
    const double initialRadiogenicTerawatts = mantleTotalMassKilograms *
                                              interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(
                                                  standardConfiguration.interiorConfiguration, 0.0) *
                                              1.0e-12;
    const double finalRadiogenicTerawatts = state.radiogenicPowerWatts * 1.0e-12;
    const double finalCorePowerTerawatts = state.core.coreMantleBoundaryTotalPowerWatts * 1.0e-12;
    const double finalInnerCoreKilometers = state.core.innerCoreRadiusMeters * 1.0e-3;
    const double rootMeanSquareCentimetersPerYear =
        state.rootMeanSquareMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear;
    const double peakSpeedCentimetersPerYear =
        state.maximumMantleSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear;
    const double peakUpwellingCentimetersPerYear =
        state.maximumMantleUpwellingVelocityMetersPerSecond * metersPerSecondToCentimetersPerYear;
    const double peakDownwellingCentimetersPerYear =
        state.maximumMantleDownwellingVelocityMetersPerSecond * metersPerSecondToCentimetersPerYear;

    std::printf("[secular-thermal] L=4 (2562 cells) 0->4.568 Gyr in %.1f ms (%llu steps): "
                "lockup=%.2f Myr, T_u(10Myr)=%.1f K -> T_u(4.568Gyr)=%.1f K (T_l=%.1f K, dT=%.1f K), "
                "q_geo=%.1f mW/m2 (%.1f TW), H=%.1f->%.1f TW, Q_cmb=%.1f TW, T_cmb=%.1f K, "
                "R_ic=%.1f km (onset=%.2f Gyr), S=%.1f->%.1f W/m2, drift=%.3e\n",
                totalWallMilliseconds, static_cast<unsigned long long>(state.completedSubstepCount),
                state.magmaOceanLockupAgeYears.value_or(-1.0) * 1.0e-6, tenMillionYearTemperature,
                state.meanMantlePotentialTemperatureKelvin, state.meanLowerMantlePotentialTemperatureKelvin,
                state.mantlePotentialTemperatureContrastKelvin, finalGeothermalMilliwatts, finalGeothermalTerawatts,
                initialRadiogenicTerawatts, finalRadiogenicTerawatts, finalCorePowerTerawatts,
                state.core.coreMantleBoundaryTemperatureKelvin, finalInnerCoreKilometers,
                state.innerCoreNucleationAgeYears.value_or(-1.0) * 1.0e-9,
                astronomy::evaluatePlanetaryAstronomy(astronomy::makePostImpactOrbitConfiguration(), 0.0)
                    .solarConstantWattsPerSquareMeter,
                state.solarConstantWattsPerSquareMeter, state.ledger.relativeEnergyBalanceResidual);
    std::printf("[secular-convection] L=4 @4.568Gyr: u_rms=%.2f cm/yr, u_max=%.2f cm/yr, "
                "w_up=%.2f cm/yr, w_down=%.2f cm/yr, plumes=%u, upwelling=%.1f%%\n",
                rootMeanSquareCentimetersPerYear, peakSpeedCentimetersPerYear, peakUpwellingCentimetersPerYear,
                peakDownwellingCentimetersPerYear, state.activePlumeCount, state.upwellingAreaFraction * 100.0);

    const bool lockupPhysical = reachedFullAge && state.lastAdvanceSucceeded &&
                                state.elapsedSeconds == fullAgeSeconds && state.magmaOceanLockupAgeYears.has_value() &&
                                *state.magmaOceanLockupAgeYears >= 2.0e5 && *state.magmaOceanLockupAgeYears <= 1.0e7 &&
                                tenMillionYearMeltFraction <= magmaOceanRheologicalLockupMeltFraction;
    const bool modernEarthPhysical =
        state.meanMantlePotentialTemperatureKelvin >= 1450.0 && state.meanMantlePotentialTemperatureKelvin <= 1750.0 &&
        state.meanLowerMantlePotentialTemperatureKelvin > state.meanMantlePotentialTemperatureKelvin &&
        finalGeothermalMilliwatts >= 60.0 && finalGeothermalMilliwatts <= 110.0 && initialRadiogenicTerawatts >= 95.0 &&
        initialRadiogenicTerawatts <= 115.0 && finalRadiogenicTerawatts >= 19.0 && finalRadiogenicTerawatts <= 23.0 &&
        state.solarConstantWattsPerSquareMeter >= 1345.0 && state.solarConstantWattsPerSquareMeter <= 1365.0 &&
        state.core.coreMantleBoundaryTemperatureKelvin >= 3600.0 &&
        state.core.coreMantleBoundaryTemperatureKelvin <= 4250.0 && finalCorePowerTerawatts >= 5.0 &&
        finalCorePowerTerawatts <= 18.0 && finalInnerCoreKilometers >= 500.0 && finalInnerCoreKilometers <= 1350.0 &&
        state.ledger.energyBalanceWithinTolerance && std::abs(state.ledger.relativeEnergyBalanceResidual) < 1.0e-11;

    double netDivergenceIntegral = 0.0;
    double absoluteDivergenceIntegral = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const double flux = state.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond *
                            state.grid->cellAreasSquareMeters[cellIndex];
        netDivergenceIntegral += flux;
        absoluteDivergenceIntegral += std::abs(flux);
    }
    const double relativeDivergenceError =
        absoluteDivergenceIntegral > 0.0 ? std::abs(netDivergenceIntegral) / absoluteDivergenceIntegral : 1.0;
    const bool convectionPhysical =
        relativeDivergenceError < 1.0e-12 && rootMeanSquareCentimetersPerYear >= 0.3 &&
        rootMeanSquareCentimetersPerYear <= 15.0 && peakUpwellingCentimetersPerYear > 0.2 &&
        peakDownwellingCentimetersPerYear > 0.2 && state.mantlePotentialTemperatureContrastKelvin >= 50.0 &&
        state.activePlumeCount >= 4U && state.activePlumeCount <= 40U && state.upwellingAreaFraction >= 0.10 &&
        state.upwellingAreaFraction <= 0.70 && tenMillionYearClampedViscosityCount == 0U &&
        oneBillionYearClampedViscosityCount == 0U && finalClampedViscosityCount == 0U &&
        std::abs(state.cells[0U].mantleConvectionPotentialPascals - oneBillionYearPotential0) > 1.0e4;
    requireSimulationCondition(failureCount, lockupPhysical && modernEarthPhysical && convectionPhysical,
                               "4.568 Gyr L=4 evolution hits Earth lockup, mantle/core/inner-core benchmarks, <1e-11 "
                               "energy drift, and <1e-12 divergence");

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
        refinedConvectiveState.lastAdvanceSucceeded && refinedNonConvectiveState.lastAdvanceSucceeded &&
        bareConvectiveState.lastAdvanceSucceeded && refinedBareConvectiveState.lastAdvanceSucceeded &&
        nonConvectiveDifference < 1.5 && bareConvectiveBulkDifference < 5.0 && bareConvectiveCoreDifference < 5.0 &&
        convectiveBulkDifference < 12.0 && convectiveCoreDifference < 10.0 &&
        baselineCoarse.meanMantlePotentialTemperatureKelvin == repeatedBaseline.meanMantlePotentialTemperatureKelvin &&
        baselineCoarse.ledger.energyBalanceResidualJoules == repeatedBaseline.ledger.energyBalanceResidualJoules;
    std::printf(
        "[secular-convergence] 1D dT=%.3f K, bare-conv dT=%.3f K (dT_cmb=%.3f K), coupled dT=%.3f K (dT_cmb=%.3f K)\n",
        nonConvectiveDifference, bareConvectiveBulkDifference, bareConvectiveCoreDifference, convectiveBulkDifference,
        convectiveCoreDifference);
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
                             mediumBulkDifference < 25.0 && mediumState.activePlumeCount >= 4U &&
                             mediumState.core.innerCoreRadiusMeters >= 500'000.0 &&
                             mediumState.crust.continentalAreaFraction >= 0.10;
    std::printf("[secular-thermal] L=3 (642 cells) 0->4.568 Gyr in %.1f ms (%llu steps), "
                "T_u=%.1f K (L4=%.1f K, T_l=%.1f K, L4=%.1f K), plumes=%u, R_ic=%.1f km, drift=%.3e (%s)\n",
                mediumWallMilliseconds, static_cast<unsigned long long>(mediumState.completedSubstepCount),
                mediumState.meanMantlePotentialTemperatureKelvin, state.meanMantlePotentialTemperatureKelvin,
                mediumState.meanLowerMantlePotentialTemperatureKelvin, state.meanLowerMantlePotentialTemperatureKelvin,
                mediumState.activePlumeCount, mediumState.core.innerCoreRadiusMeters * 1.0e-3,
                mediumState.ledger.relativeEnergyBalanceResidual, mediumValid ? "PASS" : "FAIL");
    if (!mediumValid) {
        ++failureCount;
    }

    const double highDetailBulkDifference = std::abs(computeBulkMantleTemperature(highDetailState) -
                                                     computeBulkMantleTemperature(standardHighDetailSample));
    const bool highDetailValid =
        highDetailState.lastAdvanceSucceeded && highDetailState.elapsedSeconds == highDetailHorizonSeconds &&
        highDetailState.cells.size() == 10242U && highDetailState.isMagmaOceanLockedUp &&
        highDetailState.ledger.energyBalanceWithinTolerance &&
        highDetailState.crust.massLedger.massBalanceWithinTolerance &&
        std::abs(highDetailState.ledger.relativeEnergyBalanceResidual) < 1.0e-11 && highDetailBulkDifference < 12.0 &&
        std::abs(highDetailState.meanMantlePotentialTemperatureKelvin -
                 standardHighDetailSample.meanMantlePotentialTemperatureKelvin) < 18.0 &&
        std::abs(highDetailState.meanLowerMantlePotentialTemperatureKelvin -
                 standardHighDetailSample.meanLowerMantlePotentialTemperatureKelvin) < 18.0;
    std::printf("[secular-thermal] L=5 (10242 cells) 0->5 Myr in %.1f ms (%llu steps), "
                "T_u=%.1f K (L4=%.1f K, T_l=%.1f K, L4=%.1f K), lockup=%d, drift=%.3e (%s)\n",
                highDetailWallMilliseconds, static_cast<unsigned long long>(highDetailState.completedSubstepCount),
                highDetailState.meanMantlePotentialTemperatureKelvin,
                standardHighDetailSample.meanMantlePotentialTemperatureKelvin,
                highDetailState.meanLowerMantlePotentialTemperatureKelvin,
                standardHighDetailSample.meanLowerMantlePotentialTemperatureKelvin,
                highDetailState.isMagmaOceanLockedUp ? 1 : 0, highDetailState.ledger.relativeEnergyBalanceResidual,
                highDetailValid ? "PASS" : "FAIL");
    if (!highDetailValid) {
        ++failureCount;
    }
}

} // namespace

int runSecularThermalTimelineTests() {
    int failureCount = 0;
    verifyFullTimelineEvolutionAndConservation(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
