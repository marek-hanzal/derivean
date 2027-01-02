// Explicit throughput benchmark suite for loop-fused 64B-aligned structure-of-arrays and Google Highway SIMD kernels
// across L6 planetary columns (40,962 columns), L5/L6 surface flow, and L5 coupled Deep-Time / Day-Time steps.
#include "LoopFusionStructureOfArraysHighwayFixture.hpp"
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphySummary.hpp"
#include "column-thermal/fn/ColumnThermalEvolutionSteps.hpp"
#include "column-thermal/fn/ThermalRadiativePreScan.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "surface-flow/fn/ApplySurfaceFlowFluxes.hpp"
#include "surface-flow/fn/AssembleSurfaceFlowSystem.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "surface-flow/fn/SolveSurfaceFlowLinearSystem.hpp"
#include "surface-flow/fn/SolveSurfaceFlowThermals.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

template <typename CallbackType> [[nodiscard]] double medianMilliseconds(int iterations, CallbackType&& callback) {
    std::vector<double> samples{};
    samples.reserve(static_cast<std::size_t>(iterations));
    for (int iteration = 0; iteration < iterations; ++iteration) {
        const auto started = std::chrono::steady_clock::now();
        callback();
        samples.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
    }
    std::ranges::sort(samples);
    return samples[samples.size() / 2U];
}

void benchmarkLevelSixColumnPasses(core::WorkQueue* workQueue, const char* threadLabel) {
    auto fixture = detail::buildValidatedHighwayColumnFixture(6U, workQueue);
    if (!fixture.has_value()) {
        return;
    }
    auto columns = std::move(*fixture);
    const std::uint32_t cellCount = columns.columnCount();
    const auto latitudeFactors = columnThermal::detail::acquireNormalizedLatitudeInsolationFactors(*columns.grid);

    const double refreshStratigraphyMilliseconds = medianMilliseconds(9, [&]() {
        planetColumns::refreshAllDerivedColumnAggregatesFromStratigraphy(columns, workQueue);
    });
    const double exposedSurfaceMilliseconds = medianMilliseconds(9, [&]() {
        columnStratigraphy::refreshColumnStratigraphyExposedSurfaceRange(columns.stratigraphy, 0U, cellCount);
    });
    const double isostasyMilliseconds = medianMilliseconds(9, [&]() {
        planetColumns::refreshColumnIsostasyPreservingFlexure(columns, workQueue);
    });
    const double balanceOnlyMilliseconds = medianMilliseconds(9, [&]() {
        const auto balance = planetColumns::computePlanetColumnBalance(columns, workQueue);
        static_cast<void>(balance);
    });
    const double validateBalanceMilliseconds = medianMilliseconds(9, [&]() {
        const auto balance = planetColumns::validateAndComputePlanetColumnBalance(columns, workQueue);
        static_cast<void>(balance);
    });
    const double coolingRegimeMilliseconds = medianMilliseconds(9, [&]() {
        const auto summary = planetEvolution::detail::evaluatePlanetCoolingRegimeSummary(columns, workQueue);
        static_cast<void>(summary);
    });
    const double atmosphereSummaryMilliseconds = medianMilliseconds(9, [&]() {
        const auto summary = columnAtmosphere::summarizeGlobalSurfaceColumns(columns, workQueue);
        static_cast<void>(summary);
    });
    const double thermalPreScanMilliseconds = medianMilliseconds(9, [&]() {
        const auto scan =
            columnThermal::detail::scanThermalColumnRadiativeInputsDeterministic(columns, *latitudeFactors, workQueue);
        static_cast<void>(scan);
    });
    std::vector<double> snowCover;
    const double snowCoverMilliseconds = medianMilliseconds(9, [&]() {
        const double albedo = columnClimate::evaluateTerrestrialSnowCoverAndMeanBareAlbedo(columns, {}, true, 1.4e21,
                                                                                           snowCover, workQueue);
        static_cast<void>(albedo);
    });

    columnClimate::TwoDimensionalSurfaceWindField windField{};
    const double windMilliseconds = medianMilliseconds(5, [&]() {
        columnClimate::evaluateTwoDimensionalSurfaceWindInto(columns, windField, 0.0, workQueue);
    });
    columnClimate::PlanetaryOceanCirculationField oceanField{};
    const double oceanMilliseconds = medianMilliseconds(5, [&]() {
        columnClimate::evaluatePlanetaryOceanCirculationInto(columns, windField, oceanField, workQueue);
    });
    columnClimate::LateralClimateThermalForcing lateralForcing{};
    columnClimate::LateralClimateHeatTransportWorkspace lateralWorkspace{};
    const columnClimate::LateralClimateHeatTransportInputs lateralInputs{
        .solarConstantWattsPerSquareMeter = 1361.0,
        .baseGreenhouseBlanketingFactor = 1.6,
        .atmosphericInfraredOpticalDepth = 1.0,
        .atmosphericShortwaveAlbedo = 0.2,
        .meanBareBondAlbedo = 0.15,
        .globalEffectiveBondAlbedo = 0.3,
        .totalSpatialSurfaceWaterMassKilograms = 1.4e21,
        .atmosphereActive = true,
    };
    const double lateralHeatMilliseconds = medianMilliseconds(3, [&]() {
        columnClimate::evaluateLateralClimateHeatTransportInto(columns, windField, oceanField, lateralInputs,
                                                               lateralForcing, workQueue, &lateralWorkspace);
    });

    std::vector<double> evaporationFlux(cellCount, 0.0);
    for (std::uint32_t columnIndex = 0U; columnIndex < cellCount; ++columnIndex) {
        if (columns.waterMassKilograms[columnIndex] > 0.0) {
            evaporationFlux[columnIndex] = 3.0e-5;
        }
    }
    const double moistureMilliseconds = medianMilliseconds(3, [&]() {
        const auto result = columnClimate::evaluateAdvectiveMoistureTransport(
            columns, windField, columns.elevationMeters, {}, evaporationFlux, workQueue);
        static_cast<void>(result);
    });

    std::printf("\n=== L6 (40,962 columns, %s) PER-PASS BREAKDOWN ===\n", threadLabel);
    std::printf("  %-40s : %8.3f ms\n", "refreshStratigraphyDerived", refreshStratigraphyMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "refreshStratigraphyExposedSurface", exposedSurfaceMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "refreshIsostasyPreservingFlexure", isostasyMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "computePlanetColumnBalance", balanceOnlyMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "validateAndComputePlanetColumnBalance", validateBalanceMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "evaluatePlanetCoolingRegimeSummary", coolingRegimeMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "summarizeGlobalSurfaceColumns", atmosphereSummaryMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "scanThermalColumnRadiativeInputs", thermalPreScanMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "evaluateTerrestrialSnowCover", snowCoverMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "evaluateTwoDimensionalSurfaceWind", windMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "evaluatePlanetaryOceanCirculation", oceanMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "evaluateLateralClimateHeatTransport", lateralHeatMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "evaluateAdvectiveMoistureTransport", moistureMilliseconds);
    std::fflush(stdout);
}

void benchmarkSurfaceFlowPasses(std::uint32_t subdivisionLevel, const char* label, core::WorkQueue* workQueue) {
    const auto gridPointer =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(subdivisionLevel, 6'371'000.0);
    const auto graph = surfaceFlow::buildVoronoiSphereSurfaceFlowGraph(*gridPointer);
    if (!graph.has_value()) {
        return;
    }
    const std::size_t cellCount = graph->cellAreasSquareMeters.size();
    const std::size_t edgeCount = graph->edges.size();
    const surfaceFlow::SurfaceFlowState initialState = detail::buildSurfaceFlowHighwayState(*gridPointer, *graph);
    surfaceFlow::SurfaceFlowConfiguration configuration{};
    configuration.enableThermalEvolution = true;
    configuration.enablePhaseExchange = true;
    configuration.enableViscousHeating = true;
    configuration.freeSurfaceImplicitnessTheta = 0.55;
    surfaceFlow::SurfaceFlowWorkspace workspace{};
    surfaceFlow::SurfaceFlowState state = initialState;
    const auto warmupOutcome =
        surfaceFlow::evolveSurfaceFlow(*graph, state, 10.0, configuration, workspace, {}, workQueue);
    if (!warmupOutcome.has_value()) {
        return;
    }

    std::vector<double> assembleSamples{};
    std::vector<double> solveSamples{};
    std::vector<double> applySamples{};
    std::vector<double> thermalSamples{};
    std::vector<double> totalSamples{};
    std::uint32_t lastIterationCount = 0U;
    for (int iteration = 0; iteration < 7; ++iteration) {
        state = initialState;
        const auto markZero = std::chrono::steady_clock::now();
        surfaceFlow::assembleSurfaceFlowSystem(*graph, state, 10.0, configuration, workspace, workQueue);
        const auto markOne = std::chrono::steady_clock::now();
        const auto iterations = surfaceFlow::solveSurfaceFlowLinearSystem(
            *graph, workspace.diagonalEntriesSquareMeters, workspace.edgeMatrixWeightsSquareMeters,
            workspace.rightHandSideCubicMeters, configuration.conjugateGradientRelativeTolerance,
            configuration.maximumConjugateGradientIterations, workspace, {}, workQueue);
        const auto markTwo = std::chrono::steady_clock::now();
        lastIterationCount = iterations.value_or(0U);
        static_cast<void>(
            surfaceFlow::applyLimitedSurfaceFlowFluxes(*graph, state, 10.0, configuration, workspace, workQueue));
        const auto markThree = std::chrono::steady_clock::now();
        static_cast<void>(
            surfaceFlow::evolveSurfaceFlowThermalsAndPhase(*graph, state, 10.0, configuration, workspace, workQueue));
        const auto markFour = std::chrono::steady_clock::now();
        assembleSamples.push_back(std::chrono::duration<double, std::milli>(markOne - markZero).count());
        solveSamples.push_back(std::chrono::duration<double, std::milli>(markTwo - markOne).count());
        applySamples.push_back(std::chrono::duration<double, std::milli>(markThree - markTwo).count());
        thermalSamples.push_back(std::chrono::duration<double, std::milli>(markFour - markThree).count());
        totalSamples.push_back(std::chrono::duration<double, std::milli>(markFour - markZero).count());
    }
    const auto computeMedian = [](std::vector<double>& values) {
        std::ranges::sort(values);
        return values[values.size() / 2U];
    };
    std::printf("\n=== SurfaceFlow %s (cells=%zu, edges=%zu, iterations=%u, threads=%s) ===\n", label, cellCount,
                edgeCount, lastIterationCount, workQueue != nullptr ? "4T" : "1T");
    std::printf("  %-40s : %8.3f ms\n", "assembleSurfaceFlowSystem", computeMedian(assembleSamples));
    std::printf("  %-40s : %8.3f ms\n", "solveSurfaceFlowLinearSystem", computeMedian(solveSamples));
    std::printf("  %-40s : %8.3f ms\n", "applyLimitedSurfaceFlowFluxes", computeMedian(applySamples));
    std::printf("  %-40s : %8.3f ms\n", "evolveSurfaceFlowThermalsAndPhase", computeMedian(thermalSamples));
    std::printf("  %-40s : %8.3f ms\n", "TOTAL", computeMedian(totalSamples));
    std::fflush(stdout);
}

void benchmarkCoupledLevelFiveSteps(core::WorkQueue& workQueue) {
    auto fixture = detail::buildValidatedHighwayColumnFixture(5U, &workQueue);
    if (!fixture.has_value()) {
        return;
    }
    auto columns = std::move(*fixture);
    std::int64_t elapsedSeconds = static_cast<std::int64_t>(300.0e6 * chronology::secondsPerJulianYear);
    const std::int64_t fiveMillionYearsSeconds = static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear);
    const time::PhysicalInterval deepInterval{.beginSeconds = time::ExactSeconds{elapsedSeconds},
                                              .durationSeconds = time::ExactSeconds{fiveMillionYearsSeconds}};
    const auto startedDeep = std::chrono::steady_clock::now();
    auto deepStepped = planetEvolution::advancePlanetColumns(columns, deepInterval, {.workQueue = &workQueue});
    const double deepTimeMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startedDeep).count();
    if (!deepStepped.has_value()) {
        return;
    }
    columns = std::move(deepStepped->columns);
    elapsedSeconds += fiveMillionYearsSeconds;

    const time::PhysicalInterval dayInterval{.beginSeconds = time::ExactSeconds{elapsedSeconds},
                                             .durationSeconds = time::ExactSeconds{900}};
    const auto startedDay = std::chrono::steady_clock::now();
    auto dayStepped = planetEvolution::advancePlanetColumns(columns, dayInterval, {.workQueue = &workQueue});
    const double dayTimeMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startedDay).count();
    static_cast<void>(dayStepped);

    std::printf("\n=== L5 (10,242 columns, 4T) COUPLED ADVANCE AT 300 Myr ===\n");
    std::printf("  %-40s : %8.3f ms\n", "Deep-Time (+5 Myr)", deepTimeMilliseconds);
    std::printf("  %-40s : %8.3f ms\n", "Day-Time (+900 s)", dayTimeMilliseconds);
    std::fflush(stdout);
}

} // namespace

int runLoopFusionStructureOfArraysHighwayBenchmarkTests() {
    core::WorkQueue workQueue(4U);
    benchmarkLevelSixColumnPasses(nullptr, "1T");
    benchmarkLevelSixColumnPasses(&workQueue, "4T");
    benchmarkSurfaceFlowPasses(5U, "L5", nullptr);
    benchmarkSurfaceFlowPasses(5U, "L5", &workQueue);
    benchmarkSurfaceFlowPasses(6U, "L6", nullptr);
    benchmarkSurfaceFlowPasses(6U, "L6", &workQueue);
    benchmarkCoupledLevelFiveSteps(workQueue);
    return 0;
}

} // namespace derivean::simulation::test
