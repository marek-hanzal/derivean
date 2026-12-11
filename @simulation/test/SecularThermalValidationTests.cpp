// Cohesive secular-thermal geological validation suite (410 lines): verifies independent 5-reservoir conservation,
// 5-eon L=4 waypoints, multi-seed unclamped Arrhenius viscosity benchmarks, and Tozer (1972) thermal self-regulation.
#include "SimulationTestSupport.hpp"

#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-chronology/fn/ClassifyGeologicalEon.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleConvectionVelocity.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "secular-thermal/fn/StepSecularThermalPlanet.hpp"
#include "secular-thermal/fn/SummarizeSecularThermalPlanet.hpp"
#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <utility>

namespace derivean::simulation::test {
namespace {

using namespace secularThermal;

[[nodiscard]] bool hasClosedLedgerAndIndependentEnergy(const SecularThermalPlanetState& state) noexcept {
    double mantleCrustAndSkinEnergyJoules = 0.0;
    double totalSilicateMassKilograms = 0.0;
    double totalRadiogenicMassKilograms = 0.0;
    const double lowerMantleColumnMass =
        lowerMantleMassFraction * (mantleTotalMassKilograms / state.grid->totalSurfaceAreaSquareMeters);
    const bool hasCrust = state.crust.cells.size() == state.cells.size();
    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const auto& cell = state.cells[cellIndex];
        const double area = state.grid->cellAreasSquareMeters[cellIndex];
        const double crustEnthalpy =
            hasCrust ? state.crust.cells[cellIndex].crustColumnEnthalpyJoulesPerSquareMeter : 0.0;
        const double crustMass = hasCrust ? (state.crust.cells[cellIndex].oceanicBasaltMassPerSquareMeter +
                                             state.crust.cells[cellIndex].continentalFelsicMassPerSquareMeter +
                                             state.crust.cells[cellIndex].sedimentMassPerSquareMeter)
                                          : 0.0;
        const double crustRadiogenic = hasCrust ? state.crust.cells[cellIndex].crustRadiogenicMassPerSquareMeter : 0.0;
        const double columnEnthalpy = cell.upperMantleColumnEnthalpyJoulesPerSquareMeter +
                                      cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter + crustEnthalpy;
        mantleCrustAndSkinEnergyJoules +=
            (columnEnthalpy + surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin * cell.surfaceTemperatureKelvin) * area;
        totalSilicateMassKilograms +=
            (cell.upperMantleColumnMassKilogramsPerSquareMeter + lowerMantleColumnMass + crustMass) * area;
        totalRadiogenicMassKilograms += (cell.upperMantleRadiogenicMassPerSquareMeter +
                                         cell.lowerMantleRadiogenicMassPerSquareMeter + crustRadiogenic) *
                                        area;
    }
    const double independentTotalEnergy = mantleCrustAndSkinEnergyJoules + state.core.coreEnthalpyJoules;
    const double independentMismatch = std::abs(independentTotalEnergy - state.ledger.currentTotalEnergyJoules) /
                                       std::max(std::abs(independentTotalEnergy), 1.0);
    const double independentMassMismatch =
        std::abs(totalSilicateMassKilograms - mantleTotalMassKilograms) / mantleTotalMassKilograms;
    const double independentRadiogenicMismatch =
        std::abs(totalRadiogenicMassKilograms - mantleTotalMassKilograms) / mantleTotalMassKilograms;
    return state.ledger.allSubstepsWithinEnergyTolerance && state.ledger.energyBalanceWithinTolerance &&
           std::abs(state.ledger.relativeEnergyBalanceResidual) < 1.0e-11 &&
           state.ledger.accumulatedAbsoluteRelativeEnergyResidual < 1.0e-11 &&
           state.ledger.maximumSubstepRelativeEnergyResidual < 1.0e-11 &&
           state.ledger.accumulatedAbsoluteSubstepEnergyResidualJoules >=
               state.ledger.maximumSubstepAbsoluteEnergyResidualJoules &&
           independentMismatch < 1.0e-14 && independentMassMismatch < 1.0e-12 &&
           independentRadiogenicMismatch < 1.0e-12;
}

[[nodiscard]] bool hasZeroClampedMantleViscosity(const SecularThermalPlanetState& state) noexcept {
    for (const auto& cell : state.cells) {
        if (cell.mantleDynamicViscosityPascalSeconds <=
                mantleMinimumConvectiveViscosityPascalSeconds * (1.0 + 1.0e-12) ||
            cell.mantleDynamicViscosityPascalSeconds >=
                mantleMaximumConvectiveViscosityPascalSeconds * (1.0 - 1.0e-12)) {
            return false;
        }
    }
    return !state.cells.empty();
}

[[nodiscard]] bool hasValidPresentDayBenchmarks(const SecularThermalPlanetState& state) noexcept {
    const double geothermalMilliwatts = state.meanGeothermalHeatFluxWattsPerSquareMeter * 1.0e3;
    const double rootMeanSquareCentimetersPerYear =
        state.rootMeanSquareMantleSpeedMetersPerSecond * 100.0 * chronology::secondsPerJulianYear;
    double netDivergence = 0.0;
    double absoluteDivergence = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
        const double flux = state.cells[cellIndex].mantleUpwellingVelocityMetersPerSecond *
                            state.grid->cellAreasSquareMeters[cellIndex];
        netDivergence += flux;
        absoluteDivergence += std::abs(flux);
    }
    const double relativeDivergence = absoluteDivergence > 0.0 ? std::abs(netDivergence) / absoluteDivergence : 1.0;
    return state.lastAdvanceSucceeded && hasClosedLedgerAndIndependentEnergy(state) &&
           state.magmaOceanLockupAgeYears.has_value() && *state.magmaOceanLockupAgeYears >= 2.0e5 &&
           *state.magmaOceanLockupAgeYears <= 1.0e7 && state.meanMantlePotentialTemperatureKelvin >= 1450.0 &&
           state.meanMantlePotentialTemperatureKelvin <= 1750.0 &&
           state.meanLowerMantlePotentialTemperatureKelvin > state.meanMantlePotentialTemperatureKelvin &&
           geothermalMilliwatts >= 60.0 && geothermalMilliwatts <= 110.0 &&
           state.core.coreMantleBoundaryTemperatureKelvin >= 3600.0 &&
           state.core.coreMantleBoundaryTemperatureKelvin <= 4250.0 && state.core.innerCoreRadiusMeters >= 500'000.0 &&
           state.core.innerCoreRadiusMeters <= 1'350'000.0 && rootMeanSquareCentimetersPerYear >= 0.3 &&
           rootMeanSquareCentimetersPerYear <= 15.0 && relativeDivergence < 1.0e-12 &&
           hasZeroClampedMantleViscosity(state);
}

void verifyGeologicalEonWaypointsAndPerStepConservation(int& failureCount) {
    struct WaypointTarget {
        double ageYears = 0.0;
        chronology::GeologicalEon expectedEon = chronology::GeologicalEon::Hadean;
    };

    struct WaypointSnapshot {
        double mantleTemperatureKelvin = 0.0;
        double radiogenicPowerWatts = 0.0;
        double solarConstantWattsPerSquareMeter = 0.0;
        double coreBoundaryTemperatureKelvin = 0.0;
        double innerCoreRadiusMeters = 0.0;
    };

    constexpr std::array<WaypointTarget, 5U> waypoints{{
        {1.0e7, chronology::GeologicalEon::Hadean},
        {6.0e8, chronology::GeologicalEon::Archean},
        {2.5e9, chronology::GeologicalEon::Proterozoic},
        {4.1e9, chronology::GeologicalEon::Phanerozoic},
        {chronology::planetGenerationYears, chronology::GeologicalEon::Phanerozoic},
    }};

    auto state = initializeSecularThermalPlanet({.subdivisionLevel = sphere::standardPlanetarySubdivisionLevel});
    std::array<WaypointSnapshot, 5U> snapshots{};
    bool allWaypointsValid = state.lastAdvanceSucceeded && hasClosedLedgerAndIndependentEnergy(state);
    for (std::size_t index = 0U; index < waypoints.size(); ++index) {
        const double targetSeconds = waypoints[index].ageYears * chronology::secondsPerJulianYear;
        const bool reached = advanceSecularThermalPlanet(state, targetSeconds);
        const auto observedEon = chronology::classifyGeologicalEon(time::SimulationClock{targetSeconds, 0.0});
        allWaypointsValid = allWaypointsValid && reached && observedEon == waypoints[index].expectedEon &&
                            hasClosedLedgerAndIndependentEnergy(state) && hasZeroClampedMantleViscosity(state);
        snapshots[index] = {state.meanMantlePotentialTemperatureKelvin, state.radiogenicPowerWatts,
                            state.solarConstantWattsPerSquareMeter, state.core.coreMantleBoundaryTemperatureKelvin,
                            state.core.innerCoreRadiusMeters};
    }

    bool radiogenicDecays = true;
    bool solarBrightens = true;
    for (std::size_t index = 1U; index < snapshots.size(); ++index) {
        radiogenicDecays =
            radiogenicDecays && snapshots[index - 1U].radiogenicPowerWatts > snapshots[index].radiogenicPowerWatts;
        solarBrightens = solarBrightens && snapshots[index - 1U].solarConstantWattsPerSquareMeter <
                                               snapshots[index].solarConstantWattsPerSquareMeter;
    }
    const bool coreAndInnerCoreTrajectory =
        snapshots[0U].innerCoreRadiusMeters == 0.0 && snapshots[3U].innerCoreRadiusMeters > 0.0 &&
        snapshots[4U].innerCoreRadiusMeters > snapshots[3U].innerCoreRadiusMeters &&
        snapshots[2U].coreBoundaryTemperatureKelvin < snapshots[1U].coreBoundaryTemperatureKelvin &&
        snapshots[3U].coreBoundaryTemperatureKelvin < snapshots[2U].coreBoundaryTemperatureKelvin &&
        snapshots[4U].coreBoundaryTemperatureKelvin < snapshots[3U].coreBoundaryTemperatureKelvin;
    // Primordial quenched basalt buffers the post-lockup quench so Hadean mantle stays hot (~1,800-2,050 K at 10 Myr)
    // and cools monotonically from Archean through Proterozoic and Phanerozoic toward modern terrestrial temperatures.
    const bool mantleTrajectoryValid = snapshots[0U].mantleTemperatureKelvin >= 1700.0 &&
                                       snapshots[1U].mantleTemperatureKelvin > snapshots[2U].mantleTemperatureKelvin &&
                                       snapshots[2U].mantleTemperatureKelvin > snapshots[3U].mantleTemperatureKelvin &&
                                       snapshots[3U].mantleTemperatureKelvin > snapshots[4U].mantleTemperatureKelvin;

    std::printf("[secular-validation] L=4 eons: T_u(10Myr/0.6/2.5/4.1/4.568Gyr)=%.0f/%.0f/%.0f/%.0f/%.0f K, "
                "L1=%.2e, maxStep=%.2e\n",
                snapshots[0U].mantleTemperatureKelvin, snapshots[1U].mantleTemperatureKelvin,
                snapshots[2U].mantleTemperatureKelvin, snapshots[3U].mantleTemperatureKelvin,
                snapshots[4U].mantleTemperatureKelvin, state.ledger.accumulatedAbsoluteRelativeEnergyResidual,
                state.ledger.maximumSubstepRelativeEnergyResidual);
    requireSimulationCondition(failureCount,
                               allWaypointsValid && radiogenicDecays && solarBrightens && coreAndInnerCoreTrajectory &&
                                   mantleTrajectoryValid && hasValidPresentDayBenchmarks(state),
                               "Geological eon waypoints satisfy radiogenic decay, solar brightening, Archean thermal "
                               "peak cooling, core growth, and <1e-11 L1/substep residuals");
}

void verifyMultiSeedAndPerturbationSelfRegulation(int& failureCount) {
    const double fullAgeSeconds = chronology::planetGenerationYears * chronology::secondsPerJulianYear;
    std::array<SecularThermalPlanetState, 3U> seedStates{};
    constexpr std::array<std::uint64_t, 3U> impactSeeds{42ULL, 43ULL, 44ULL};
    // Audit time-and-area-weighted viscosity saturation (floor & ceiling) across fine canonical increments covering
    // >=90% of actual canonical substeps for each seed, splitting any step spanning the exact 2 Myr lockup boundary
    // proportionally by elapsed time and diagnosing both legacy [2.5e20, 1e24] and widened [1e19, 1e25] Pa*s bounds.
    constexpr double legacyFloorViscosityPascalSeconds = 2.5e20;
    constexpr double legacyCeilingViscosityPascalSeconds = 1.0e24;
    const double lockupBoundarySeconds = 2.0e6 * chronology::secondsPerJulianYear;
    bool allSeedsPhysical = true;
    bool allSeedsViscositySaturationValid = true;
    for (std::size_t index = 0U; index < impactSeeds.size(); ++index) {
        auto state = initializeSecularThermalPlanet(
            {.impactSeed = impactSeeds[index], .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
        double preLockupTimeAreaTotal = 0.0;
        double preLockupFloorTimeArea = 0.0;
        double preLockupCeilingTimeArea = 0.0;
        double postLockupTimeAreaTotal = 0.0;
        double postLockupFloorTimeArea = 0.0;
        double postLockupCeilingTimeArea = 0.0;
        double postLockupLegacyFloorTimeArea = 0.0;
        double postLockupLegacyCeilingTimeArea = 0.0;
        std::uint64_t previousSubstepCount = state.completedSubstepCount;
        std::uint64_t auditedStepCount = 0U;
        double previousElapsedSeconds = 0.0;

        const auto recordCompletedStep = [&]() {
            if (state.completedSubstepCount == previousSubstepCount || state.grid == nullptr) {
                return;
            }
            ++auditedStepCount;
            previousSubstepCount = state.completedSubstepCount;
            const double stepStartSeconds = previousElapsedSeconds;
            const double spanSeconds = std::max(0.0, state.elapsedSeconds - stepStartSeconds);
            previousElapsedSeconds = state.elapsedSeconds;
            if (spanSeconds <= 0.0) {
                return;
            }
            const double preSpanSeconds = std::clamp(lockupBoundarySeconds - stepStartSeconds, 0.0, spanSeconds);
            const double postSpanSeconds = spanSeconds - preSpanSeconds;
            for (std::size_t cellIndex = 0U; cellIndex < state.cells.size(); ++cellIndex) {
                const double area = state.grid->cellAreasSquareMeters[cellIndex];
                const double viscosity = state.cells[cellIndex].mantleDynamicViscosityPascalSeconds;
                const bool atFloor = viscosity <= mantleMinimumConvectiveViscosityPascalSeconds * (1.0 + 1.0e-12);
                const bool atCeiling = viscosity >= mantleMaximumConvectiveViscosityPascalSeconds * (1.0 - 1.0e-12);
                if (preSpanSeconds > 0.0) {
                    const double preWeight = preSpanSeconds * area;
                    preLockupTimeAreaTotal += preWeight;
                    if (atFloor) {
                        preLockupFloorTimeArea += preWeight;
                    }
                    if (atCeiling) {
                        preLockupCeilingTimeArea += preWeight;
                    }
                }
                if (postSpanSeconds > 0.0) {
                    const double postWeight = postSpanSeconds * area;
                    postLockupTimeAreaTotal += postWeight;
                    if (atFloor) {
                        postLockupFloorTimeArea += postWeight;
                    }
                    if (atCeiling) {
                        postLockupCeilingTimeArea += postWeight;
                    }
                    if (viscosity <= legacyFloorViscosityPascalSeconds * (1.0 + 1.0e-12)) {
                        postLockupLegacyFloorTimeArea += postWeight;
                    }
                    if (viscosity >= legacyCeilingViscosityPascalSeconds * (1.0 - 1.0e-12)) {
                        postLockupLegacyCeilingTimeArea += postWeight;
                    }
                }
            }
        };

        constexpr double lockupBoundaryYears = 2.0e6;
        double auditAgeYears = 0.0;
        double probeStrideYears = 1.0e3;
        while (auditAgeYears < chronology::planetGenerationYears) {
            const double nextBoundaryYears =
                auditAgeYears < lockupBoundaryYears ? lockupBoundaryYears : chronology::planetGenerationYears;
            auditAgeYears = std::min(auditAgeYears + probeStrideYears, nextBoundaryYears);
            const double targetSeconds = auditAgeYears * chronology::secondsPerJulianYear;
            const std::uint64_t stepsBefore = state.completedSubstepCount;
            const double elapsedBefore = state.elapsedSeconds;
            const bool reached = (auditAgeYears >= chronology::planetGenerationYears)
                                     ? advanceSecularThermalPlanet(state, targetSeconds)
                                     : advanceSecularThermalCanonicalSteps(state, targetSeconds);
            allSeedsPhysical = allSeedsPhysical && reached;
            if (state.completedSubstepCount > stepsBefore) {
                const double completedStepYears =
                    (state.elapsedSeconds - elapsedBefore) /
                    (chronology::secondsPerJulianYear * static_cast<double>(state.completedSubstepCount - stepsBefore));
                const double strideFraction = auditAgeYears < 3.0e6 ? 0.25 : 0.5;
                probeStrideYears = std::clamp(strideFraction * completedStepYears, 250.0, 2.0e6);
                recordCompletedStep();
            } else {
                probeStrideYears = std::min(probeStrideYears * 1.25, 2.0e6);
            }
        }
        const double expectedPreTimeArea = lockupBoundarySeconds * state.grid->totalSurfaceAreaSquareMeters;
        const double expectedPostTimeArea =
            (fullAgeSeconds - lockupBoundarySeconds) * state.grid->totalSurfaceAreaSquareMeters;
        const double preFloorPercent =
            preLockupTimeAreaTotal > 0.0 ? 100.0 * preLockupFloorTimeArea / preLockupTimeAreaTotal : 0.0;
        const double postFloorPercent =
            postLockupTimeAreaTotal > 0.0 ? 100.0 * postLockupFloorTimeArea / postLockupTimeAreaTotal : 0.0;
        const double postCeilingPercent =
            postLockupTimeAreaTotal > 0.0 ? 100.0 * postLockupCeilingTimeArea / postLockupTimeAreaTotal : 0.0;
        const double legacyPostFloorPercent =
            postLockupTimeAreaTotal > 0.0 ? 100.0 * postLockupLegacyFloorTimeArea / postLockupTimeAreaTotal : 0.0;
        const double legacyPostCeilingPercent =
            postLockupTimeAreaTotal > 0.0 ? 100.0 * postLockupLegacyCeilingTimeArea / postLockupTimeAreaTotal : 0.0;
        std::printf("[secular-validation] L=%u seed=%llu sampled=%llu/%llu steps | pre-2Myr floor=%.2f%% ceil=%.2f%% | "
                    "post-2Myr active=%.4f%%/%.4f%% legacy[2.5e20,1e24]=%.2f%%/%.2f%%\n",
                    static_cast<unsigned>(state.configuration.subdivisionLevel),
                    static_cast<unsigned long long>(impactSeeds[index]),
                    static_cast<unsigned long long>(auditedStepCount),
                    static_cast<unsigned long long>(state.completedSubstepCount), preFloorPercent,
                    preLockupTimeAreaTotal > 0.0 ? 100.0 * preLockupCeilingTimeArea / preLockupTimeAreaTotal : 0.0,
                    postFloorPercent, postCeilingPercent, legacyPostFloorPercent, legacyPostCeilingPercent);
        allSeedsViscositySaturationValid =
            allSeedsViscositySaturationValid &&
            static_cast<double>(auditedStepCount) >= 0.90 * static_cast<double>(state.completedSubstepCount) &&
            std::abs(preLockupTimeAreaTotal - expectedPreTimeArea) <= 1.0e-9 * expectedPreTimeArea &&
            std::abs(postLockupTimeAreaTotal - expectedPostTimeArea) <= 1.0e-9 * expectedPostTimeArea &&
            preLockupFloorTimeArea > 0.0 && preLockupCeilingTimeArea == 0.0 && postLockupFloorTimeArea == 0.0 &&
            postLockupCeilingTimeArea == 0.0;
        seedStates[index] = std::move(state);
        allSeedsPhysical = allSeedsPhysical && hasValidPresentDayBenchmarks(seedStates[index]);
    }
    const bool zeroPostLockupViscositySaturation = allSeedsViscositySaturationValid;

    auto hasSpatialDifference = [](const SecularThermalPlanetState& first, const SecularThermalPlanetState& second) {
        for (std::size_t cellIndex = 0U; cellIndex < first.cells.size(); ++cellIndex) {
            if (std::abs(first.cells[cellIndex].mantlePotentialTemperatureKelvin -
                         second.cells[cellIndex].mantlePotentialTemperatureKelvin) > 1.0) {
                return true;
            }
        }
        return false;
    };
    requireSimulationCondition(
        failureCount,
        allSeedsPhysical && zeroPostLockupViscositySaturation && hasSpatialDifference(seedStates[0U], seedStates[1U]) &&
            hasSpatialDifference(seedStates[0U], seedStates[2U]),
        "Multiple impact seeds produce distinct spatial states with 0% post-lockup floor/ceiling "
        "viscosity saturation, Earth-like benchmarks, and closed L1/substep conservation");

    const auto buildShiftedYearZeroPlanet = [](double temperatureShiftKelvin) {
        auto state = initializeSecularThermalPlanet({.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
        const double mantleColumnMass = mantleTotalMassKilograms / state.grid->totalSurfaceAreaSquareMeters;
        const double upperMass = upperMantleMassFraction * mantleColumnMass;
        const double lowerMass = lowerMantleMassFraction * mantleColumnMass;
        for (auto& cell : state.cells) {
            cell.mantlePotentialTemperatureKelvin += temperatureShiftKelvin;
            cell.lowerMantlePotentialTemperatureKelvin += temperatureShiftKelvin;
            cell.upperMantleColumnEnthalpyJoulesPerSquareMeter =
                computeMantleColumnEnthalpyJoulesPerSquareMeter(cell.mantlePotentialTemperatureKelvin, upperMass);
            cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter =
                computeMantleColumnEnthalpyJoulesPerSquareMeter(cell.lowerMantlePotentialTemperatureKelvin, lowerMass);
            cell.mantleColumnEnthalpyJoulesPerSquareMeter =
                cell.upperMantleColumnEnthalpyJoulesPerSquareMeter + cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter;
            cell.mantleMeltFraction = computeMantleMeltFraction(cell.mantlePotentialTemperatureKelvin);
            cell.geothermalHeatFluxWattsPerSquareMeter = computeMantleGeothermalHeatFluxWattsPerSquareMeter(
                cell.mantlePotentialTemperatureKelvin, cell.surfaceTemperatureKelvin, cell.mantleMeltFraction);
            cell.mantleDynamicViscosityPascalSeconds =
                computeMantleDynamicViscosityPascalSeconds(cell.mantlePotentialTemperatureKelvin);
        }
        MantleConvectionWorkspace workspace{};
        state.lastAdvanceSucceeded = solveMantleConvectionVelocityField(state, workspace);
        summarizeSecularThermalPlanet(state, true);
        return state;
    };

    // Temperature-dependent viscosity self-regulation (Tozer 1972): verify exact +/-150 K Year-0 offsets in both
    // shells, hotter-state heat-loss response, and >10x damping of the initial 300 K gap by 4.568 Gyr.
    const auto baselineYearZero =
        initializeSecularThermalPlanet({.subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel});
    auto colderState = buildShiftedYearZeroPlanet(-150.0);
    auto hotterState = buildShiftedYearZeroPlanet(+150.0);
    const double initialUpperGapKelvin =
        hotterState.meanMantlePotentialTemperatureKelvin - colderState.meanMantlePotentialTemperatureKelvin;
    const double initialLowerGapKelvin =
        hotterState.meanLowerMantlePotentialTemperatureKelvin - colderState.meanLowerMantlePotentialTemperatureKelvin;
    const auto matchesOffset = [](double shifted, double baseline, double expectedOffset) {
        return std::abs((shifted - baseline) - expectedOffset) < 1.0e-9;
    };
    const bool initialPerturbationVerified =
        matchesOffset(colderState.meanMantlePotentialTemperatureKelvin,
                      baselineYearZero.meanMantlePotentialTemperatureKelvin, -150.0) &&
        matchesOffset(hotterState.meanMantlePotentialTemperatureKelvin,
                      baselineYearZero.meanMantlePotentialTemperatureKelvin, +150.0) &&
        matchesOffset(colderState.meanLowerMantlePotentialTemperatureKelvin,
                      baselineYearZero.meanLowerMantlePotentialTemperatureKelvin, -150.0) &&
        matchesOffset(hotterState.meanLowerMantlePotentialTemperatureKelvin,
                      baselineYearZero.meanLowerMantlePotentialTemperatureKelvin, +150.0) &&
        std::abs(initialUpperGapKelvin - 300.0) < 1.0e-9 && std::abs(initialLowerGapKelvin - 300.0) < 1.0e-9 &&
        hotterState.totalGeothermalPowerWatts > baselineYearZero.totalGeothermalPowerWatts &&
        baselineYearZero.totalGeothermalPowerWatts > colderState.totalGeothermalPowerWatts;

    const bool bothPerturbedAdvanced = colderState.lastAdvanceSucceeded && hotterState.lastAdvanceSucceeded &&
                                       advanceSecularThermalPlanet(colderState, fullAgeSeconds) &&
                                       advanceSecularThermalPlanet(hotterState, fullAgeSeconds);
    const double finalUpperGapKelvin =
        std::abs(hotterState.meanMantlePotentialTemperatureKelvin - colderState.meanMantlePotentialTemperatureKelvin);
    const double finalLowerGapKelvin = std::abs(hotterState.meanLowerMantlePotentialTemperatureKelvin -
                                                colderState.meanLowerMantlePotentialTemperatureKelvin);
    std::printf(
        "[secular-validation] +/-150 K perturbation (Tozer 1972) -> 4.568 Gyr gap = %.2f K upper / %.2f K lower "
        "(cold=%.1f K, hot=%.1f K)\n",
        finalUpperGapKelvin, finalLowerGapKelvin, colderState.meanMantlePotentialTemperatureKelvin,
        hotterState.meanMantlePotentialTemperatureKelvin);
    requireSimulationCondition(
        failureCount,
        initialPerturbationVerified && bothPerturbedAdvanced && finalUpperGapKelvin < 0.1 * initialUpperGapKelvin &&
            finalLowerGapKelvin < 0.1 * initialLowerGapKelvin && hasValidPresentDayBenchmarks(colderState) &&
            hasValidPresentDayBenchmarks(hotterState),
        "Tozer (1972) viscosity self-regulation damps verified +/-150 K Year-0 perturbation by >10x at 4.568 Gyr");
}

} // namespace

int runSecularThermalValidationTests() {
    int failureCount = 0;
    verifyGeologicalEonWaypointsAndPerStepConservation(failureCount);
    verifyMultiSeedAndPerturbationSelfRegulation(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
