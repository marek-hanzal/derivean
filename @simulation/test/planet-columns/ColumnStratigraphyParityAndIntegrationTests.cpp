#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace columnStratigraphySuite;

void checkLevelFourBitwiseParityAndLevelSixOperatorOverhead(int& failures) {
    core::WorkQueue workQueue(4U);

    planetColumns::PlanetParameters levelFourParameters{};
    levelFourParameters.seed = 42U;
    levelFourParameters.subdivisionLevel = 4U;
    auto levelFourInitialized = planetEvolution::initializePlanetColumns(levelFourParameters);
    requireSimulationCondition(failures, levelFourInitialized.has_value(), "L4 initializes for 1T == 4T parity check");
    if (levelFourInitialized) {
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(2.0e6 * chronology::secondsPerJulianYear)},
        };
        const planetEvolution::PlanetStepInputs singleInputs{.workQueue = nullptr, .enableSurfaceErosion = true};
        const planetEvolution::PlanetStepInputs multiInputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
        auto singleStep = planetEvolution::advancePlanetColumns(*levelFourInitialized, interval, singleInputs);
        auto multiStep = planetEvolution::advancePlanetColumns(*levelFourInitialized, interval, multiInputs);
        const bool levelFourParity =
            singleStep.has_value() && multiStep.has_value() &&
            stratigraphyLayersBitwiseEqual(singleStep->columns.stratigraphy, multiStep->columns.stratigraphy, true) &&
            vectorsBitwiseEqual(singleStep->columns.crustalTotalThicknessMeters,
                                multiStep->columns.crustalTotalThicknessMeters) &&
            vectorsBitwiseEqual(singleStep->columns.crustalHydrostaticMomentKilogramsPerMeter,
                                multiStep->columns.crustalHydrostaticMomentKilogramsPerMeter) &&
            vectorsBitwiseEqual(singleStep->columns.crustalThermalResistanceSquareMeterKelvinPerWatt,
                                multiStep->columns.crustalThermalResistanceSquareMeterKelvinPerWatt);
        requireSimulationCondition(
            failures, levelFourParity,
            "L4 coupled advancePlanetColumns preserves exact 1T == 4T bitwise parity across stratigraphy and derived "
            "2D aggregates");
    }

    planetColumns::PlanetParameters levelSixParameters{};
    levelSixParameters.seed = 42U;
    levelSixParameters.subdivisionLevel = 6U;
    levelSixParameters.enableAtmosphere = false;
    auto levelSixInitialized = planetEvolution::initializePlanetColumns(levelSixParameters);
    requireSimulationCondition(failures, levelSixInitialized.has_value(),
                               "L6 (40,962 columns) initializes for stratigraphy operator overhead and parity check");
    if (!levelSixInitialized) {
        return;
    }
    auto levelSixColumns = std::move(*levelSixInitialized);
    const std::uint32_t cellCount = levelSixColumns.columnCount();
    columnStratigraphy::ensureStratigraphySlotCapacity(levelSixColumns.stratigraphy, 4U);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (columnIndex % 3U == 0U) {
            columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(
                levelSixColumns.stratigraphy, columnIndex, 0.0,
                18'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter, 0.5F, 0U);
        }
        if (columnIndex % 5U == 0U) {
            columnStratigraphy::StratigraphicDepositionRequest request{};
            request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 4.0e5;
            request.incomingPoreFluidMassPerAreaKilogramsPerSquareMeter = 8.0e4;
            request.initialPorosityFraction = 0.30F;
            request.initialCementationFraction = 0.25F;
            static_cast<void>(
                columnStratigraphy::depositOntoColumnStratigraphy(levelSixColumns.stratigraphy, columnIndex, request));
        }
    }

    auto levelSixSingle = levelSixColumns;
    auto levelSixMulti = levelSixColumns;
    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(levelSixSingle, nullptr);
    planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(levelSixMulti, &workQueue);

    const bool levelSixParity =
        vectorsBitwiseEqual(levelSixSingle.crustalTotalThicknessMeters, levelSixMulti.crustalTotalThicknessMeters) &&
        vectorsBitwiseEqual(levelSixSingle.crustalAiryElevationMeters, levelSixMulti.crustalAiryElevationMeters) &&
        vectorsBitwiseEqual(levelSixSingle.crustalHydrostaticMomentKilogramsPerMeter,
                            levelSixMulti.crustalHydrostaticMomentKilogramsPerMeter) &&
        vectorsBitwiseEqual(levelSixSingle.crustalThermalResistanceSquareMeterKelvinPerWatt,
                            levelSixMulti.crustalThermalResistanceSquareMeterKelvinPerWatt);

    columnStratigraphy::ColumnStratigraphyState snapshot{};
    columnStratigraphy::prepareActiveStratigraphySnapshotCapacity(levelSixMulti.stratigraphy, snapshot);
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    std::vector<double> refreshMilliseconds{};
    std::vector<double> snapshotMilliseconds{};
    constexpr int benchmarkIterations = 15;
    refreshMilliseconds.reserve(benchmarkIterations);
    snapshotMilliseconds.reserve(benchmarkIterations);
    for (int iteration = 0; iteration < benchmarkIterations; ++iteration) {
        const auto refreshStart = std::chrono::steady_clock::now();
        planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(levelSixMulti, &workQueue);
        refreshMilliseconds.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - refreshStart).count());

        const auto snapshotStart = std::chrono::steady_clock::now();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, &workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                columnStratigraphy::copyActiveStratigraphySnapshotRange(levelSixMulti.stratigraphy, snapshot,
                                                                        beginIndex, endIndex);
            });
        snapshotMilliseconds.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - snapshotStart).count());
    }
    std::ranges::sort(refreshMilliseconds);
    std::ranges::sort(snapshotMilliseconds);
    const double medianRefreshMilliseconds = refreshMilliseconds[benchmarkIterations / 2];
    const double medianSnapshotMilliseconds = snapshotMilliseconds[benchmarkIterations / 2];
    const bool snapshotMatches = stratigraphyLayersBitwiseEqual(levelSixMulti.stratigraphy, snapshot, false);

#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
    constexpr double maximumOperatorMilliseconds = 20.0;
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer)
    constexpr double maximumOperatorMilliseconds = 20.0;
#else
    constexpr double maximumOperatorMilliseconds = 1.0;
#endif
#else
    constexpr double maximumOperatorMilliseconds = 1.0;
#endif
    if (currentTest.verbose) {
        std::printf("  [L6 %u columns Benchmark] refreshMedian=%.3f ms/step snapshotMedian=%.3f ms/step "
                    "limit=%.1f ms/step 1T==4T=%d snapshotExact=%d\n",
                    cellCount, medianRefreshMilliseconds, medianSnapshotMilliseconds, maximumOperatorMilliseconds,
                    levelSixParity ? 1 : 0, snapshotMatches ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        cellCount == 40'962U && levelSixParity && snapshotMatches &&
            medianRefreshMilliseconds < maximumOperatorMilliseconds &&
            medianSnapshotMilliseconds < maximumOperatorMilliseconds,
        "L6 (40,962 columns) ColumnStratigraphy derived refresh and snapshot copy achieve 1T == 4T parity and "
        "< 1.0 ms/step release overhead on WorkQueue");
}

void checkFastCoupledStratigraphyIntegrationWindow(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U; // 642 columns: fast (< 3 s) coupled multi-horizon integration check.
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Seed 42 L3 initializes for fast coupled stratigraphy integration check");
    if (!initialized) {
        return;
    }

    auto state = std::move(*initialized);
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs multiInputs{.workQueue = &workQueue, .enableSurfaceErosion = true};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;
    const double checkpointsMillionYears[] = {5.0, 10.0, 30.0, 60.0, 100.0};

    double elapsedMillionYears = 0.0;
    StratigraphyBoundsSnapshot bounds{};
    for (const double targetMillionYears : checkpointsMillionYears) {
        const double stepMillionYears = targetMillionYears - elapsedMillionYears;
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(
                std::llround(elapsedMillionYears * secondsPerMillionYears))},
            .durationSeconds =
                time::ExactSeconds{static_cast<std::int64_t>(std::llround(stepMillionYears * secondsPerMillionYears))},
        };
        auto next = planetEvolution::advancePlanetColumns(state, interval, multiInputs);
        requireSimulationCondition(failures, next.has_value(),
                                   "Seed 42 L3 coupled stratigraphy integration step passes exact balance closure");
        if (!next) {
            return;
        }
        state = std::move(next->columns);
        elapsedMillionYears = targetMillionYears;
        updateColumnStratigraphyPeakBounds(state, bounds);
    }

    const time::PhysicalInterval parityInterval{
        .beginSeconds =
            time::ExactSeconds{static_cast<std::int64_t>(std::llround(elapsedMillionYears * secondsPerMillionYears))},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(std::llround(5.0 * secondsPerMillionYears))},
    };
    const planetEvolution::PlanetStepInputs singleInputs{.workQueue = nullptr, .enableSurfaceErosion = true};
    const auto singleStep = planetEvolution::advancePlanetColumns(state, parityInterval, singleInputs);
    const auto multiStep = planetEvolution::advancePlanetColumns(state, parityInterval, multiInputs);
    const bool bitwiseParity =
        singleStep.has_value() && multiStep.has_value() &&
        stratigraphyLayersBitwiseEqual(singleStep->columns.stratigraphy, multiStep->columns.stratigraphy, true);

    if (currentTest.verbose) {
        std::printf("  [Seed 42 L3 0->100 Myr] peakCarbonate=%.1f m peakElevation=%.1f m peakUnits=%u "
                    "effectiveKeelExcess=%.2e m parity=%d\n",
                    bounds.peakCarbonateThicknessMeters, bounds.peakElevationMeters, bounds.peakActiveUnits,
                    bounds.maximumEffectiveKeelExcessMeters, bitwiseParity ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        bounds.peakCarbonateThicknessMeters < 10'000.0 && bounds.peakElevationMeters < 15'000.0 &&
            bounds.peakActiveUnits >= 2U && bounds.maximumEffectiveKeelExcessMeters <= 1.0e-9 && bitwiseParity,
        "Seed 42 L3 coupled 0->100 Myr integration builds multi-horizon stratigraphy without carbonate needles, "
        "preserves H_c + H_keel <= H_L, and keeps 1T == 4T bitwise parity");
}

} // namespace

int runColumnStratigraphyCoreTests() {
    int failures = 0;
    columnStratigraphySuite::runColumnStratigraphyCoreBalanceChecks(failures);
    columnStratigraphySuite::runColumnStratigraphyAdvectionAndRoutingChecks(failures);
    columnStratigraphySuite::runColumnStratigraphyIsostasyAndBlanketingChecks(failures);
    columnStratigraphySuite::runColumnStratigraphyDecarbonationChecks(failures);
    columnStratigraphySuite::runColumnStratigraphyMechanicsChecks(failures);
    columnStratigraphySuite::runColumnConservationAuditChecks(failures);
    columnStratigraphySuite::runColumnStratigraphyDerivedParityChecks(failures);
    checkLevelFourBitwiseParityAndLevelSixOperatorOverhead(failures);
    return failures;
}

int runColumnStratigraphyIntegrationTests() {
    int failures = 0;
    checkFastCoupledStratigraphyIntegrationWindow(failures);
    return failures;
}

} // namespace derivean::simulation::test
