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
#include "time/type/SimulationClock.hpp"

#include <array>
#include <cmath>
#include <cstdio>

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
           rootMeanSquareCentimetersPerYear <= 15.0 && relativeDivergence < 1.0e-12;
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
        {5.0e8, chronology::GeologicalEon::Archean},
        {2.5e9, chronology::GeologicalEon::Proterozoic},
        {4.0e9, chronology::GeologicalEon::Phanerozoic},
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
                            hasClosedLedgerAndIndependentEnergy(state);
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

    std::printf("[secular-validation] L=4 eons: T_u(10Myr/0.5/2.5/4.0/4.5Gyr)=%.0f/%.0f/%.0f/%.0f/%.0f K, "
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
    bool allSeedsPhysical = true;
    for (std::size_t index = 0U; index < impactSeeds.size(); ++index) {
        seedStates[index] = evaluateSecularThermalPlanetAtAge(
            {.impactSeed = impactSeeds[index], .subdivisionLevel = sphere::coarsePostImpactSubdivisionLevel},
            fullAgeSeconds);
        allSeedsPhysical = allSeedsPhysical && hasValidPresentDayBenchmarks(seedStates[index]);
    }

    auto hasSpatialDifference = [](const SecularThermalPlanetState& first, const SecularThermalPlanetState& second) {
        for (std::size_t cellIndex = 0U; cellIndex < first.cells.size(); ++cellIndex) {
            if (std::abs(first.cells[cellIndex].mantlePotentialTemperatureKelvin -
                         second.cells[cellIndex].mantlePotentialTemperatureKelvin) > 1.0) {
                return true;
            }
        }
        return false;
    };
    requireSimulationCondition(failureCount,
                               allSeedsPhysical && hasSpatialDifference(seedStates[0U], seedStates[1U]) &&
                                   hasSpatialDifference(seedStates[0U], seedStates[2U]),
                               "Multiple impact seeds produce distinct spatial states within Earth-like benchmarks "
                               "and closed L1/substep conservation");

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
    // shells, hotter-state heat-loss response, and >10x damping of the initial 300 K gap by 4.5 Gyr.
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
    std::printf("[secular-validation] +/-150 K perturbation (Tozer 1972) -> 4.5 Gyr gap = %.2f K upper / %.2f K lower "
                "(cold=%.1f K, hot=%.1f K)\n",
                finalUpperGapKelvin, finalLowerGapKelvin, colderState.meanMantlePotentialTemperatureKelvin,
                hotterState.meanMantlePotentialTemperatureKelvin);
    requireSimulationCondition(
        failureCount,
        initialPerturbationVerified && bothPerturbedAdvanced && finalUpperGapKelvin < 0.1 * initialUpperGapKelvin &&
            finalLowerGapKelvin < 0.1 * initialLowerGapKelvin && hasValidPresentDayBenchmarks(colderState) &&
            hasValidPresentDayBenchmarks(hotterState),
        "Tozer (1972) viscosity self-regulation damps verified +/-150 K Year-0 perturbation by >10x at 4.5 Gyr");
}

} // namespace

int runSecularThermalValidationTests() {
    int failureCount = 0;
    verifyGeologicalEonWaypointsAndPerStepConservation(failureCount);
    verifyMultiSeedAndPerturbationSelfRegulation(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
