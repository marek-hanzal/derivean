// Cohesive software-prefetch correctness, 1T == 4T bitwise determinism, and L6 Voronoi gather benchmark suite (378
// lines): keeps the portable prefetch checks, multi-thread bitwise solver parity, and interleaved L6 gather
// measurements together.
#include "LoopFusionStructureOfArraysHighwayFixture.hpp"
#include "SimulationTestSupport.hpp"

#include "column-climate/fn/BuildSparseVoronoiMultigrid.hpp"
#include "column-climate/fn/EvaluateAdvectiveMoistureTransport.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/fn/EvaluatePlanetaryOceanCirculation.hpp"
#include "column-climate/fn/EvaluateTwoDimensionalSurfaceWind.hpp"
#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-climate/schema/SparseVoronoiLinearSystem.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "scratch-memory/fn/SoftwarePrefetch.hpp"
#include "spherical-multigrid/fn/ScreenedHelmholtzSolver.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <span>
#include <vector>

namespace derivean::simulation::test {
namespace {

template <typename ElementType>
[[nodiscard]] bool areVectorsBitwiseIdentical(const std::vector<ElementType>& firstValues,
                                              const std::vector<ElementType>& secondValues) noexcept {
    if (firstValues.size() != secondValues.size()) {
        return false;
    }
    return firstValues.empty() ||
           std::memcmp(firstValues.data(), secondValues.data(), firstValues.size() * sizeof(ElementType)) == 0;
}

template <bool EnablePrefetch, std::size_t LookaheadDistance>
[[nodiscard]] __attribute__((noinline)) double runLateralHeatMatrixAssemblyBenchmark(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> atmosphericDiffusion,
    std::span<const double> oceanDiffusion, std::span<const double> atmosphericAdvection,
    std::span<const double> oceanAdvection, columnClimate::SparseVoronoiLinearSystem& systemOut,
    std::vector<double>& baseTransportDiagonalOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const auto* edgesData = grid.edges.data();
    double checksum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if constexpr (EnablePrefetch) {
            if (cellIndex + LookaheadDistance < cellCount) {
                columnClimate::prefetchCellIncidentLargeEdgesLowLocality(grid, cellIndex + LookaheadDistance,
                                                                         edgesData);
            }
        }
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        systemOut.neighborCounts[cellIndex] = neighborCount;
        double transportDiagonal = 0.0;
        for (std::uint8_t slotIndex = 0U; slotIndex < neighborCount; ++slotIndex) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slotIndex];
            const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slotIndex]);
            const auto& edge = edgesData[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double totalDiffusion = atmosphericDiffusion[edgeIndex] + oceanDiffusion[edgeIndex];
            const double outwardAtmosphericAdvection = sign * atmosphericAdvection[edgeIndex];
            const double outwardOceanAdvection = sign * oceanAdvection[edgeIndex];
            transportDiagonal +=
                totalDiffusion + std::max(0.0, outwardAtmosphericAdvection) + std::max(0.0, outwardOceanAdvection);
            auto& row = systemOut.offDiagonalRows[cellIndex];
            row.neighborCellIndices[slotIndex] = neighborIndex;
            row.offDiagonalWeights[slotIndex] =
                -totalDiffusion + std::min(0.0, outwardAtmosphericAdvection) + std::min(0.0, outwardOceanAdvection);
        }
        systemOut.padUnusedNeighborSlots(cellIndex, neighborCount);
        baseTransportDiagonalOut[cellIndex] = transportDiagonal;
        checksum += transportDiagonal;
    }
    return checksum;
}

template <bool EnablePrefetch, std::size_t LookaheadDistance>
[[nodiscard]] __attribute__((noinline)) double runMoistureMatrixAssemblyBenchmark(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const columnClimate::VoronoiDualEdgeTopology& dualTopology,
    std::span<const double> airElevationMeters, std::span<const double> edgeVelocityMetersPerSecond,
    columnClimate::SparseVoronoiLinearSystem& systemOut) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    const auto* edgesData = grid.edges.data();
    const auto* dualEdgesData = dualTopology.edges.data();
    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    double checksum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if constexpr (EnablePrefetch) {
            if (cellIndex + LookaheadDistance < cellCount) {
                columnClimate::prefetchCellIncidentLargeEdgesLowLocality(grid, cellIndex + LookaheadDistance, edgesData,
                                                                         dualEdgesData);
            }
        }
        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        double diagonalSum = cellArea * 1.0e-6;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slotIndex = 0U; slotIndex < neighborCount; ++slotIndex) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slotIndex];
            const auto& edge = edgesData[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const auto& dualEdge = dualEdgesData[edgeIndex];
            const double deltaElevation =
                std::abs(airElevationMeters[edge.firstCellIndex] - airElevationMeters[edge.secondCellIndex]);
            const double barrier = 1.0 / (1.0 + deltaElevation * 1.0e-4);
            const double conductance =
                2.0e6 * dualEdge.baroclinicEdgeDiffusivityScale * barrier * dualEdge.edgeLengthOverCenterDistance;
            const double outwardFlux = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slotIndex]) *
                                       edgeVelocityMetersPerSecond[edgeIndex] *
                                       (edge.edgeArcRadians * planetRadiusMeters);
            diagonalSum += conductance + std::max(outwardFlux, 0.0);
            auto& row = systemOut.offDiagonalRows[cellIndex];
            row.neighborCellIndices[slotIndex] = neighborIndex;
            row.offDiagonalWeights[slotIndex] = -conductance + std::min(outwardFlux, 0.0);
        }
        systemOut.neighborCounts[cellIndex] = neighborCount;
        systemOut.padUnusedNeighborSlots(cellIndex, neighborCount);
        systemOut.diagonalWeights[cellIndex] = diagonalSum;
        checksum += diagonalSum;
    }
    return checksum;
}

void evictLevelTwoCache(std::vector<std::uint8_t>& evictionBuffer, volatile std::uint64_t& accumulatorSink) noexcept {
    std::uint64_t localSum = 0U;
    for (std::size_t byteOffset = 0U; byteOffset < evictionBuffer.size(); byteOffset += 128U) {
        evictionBuffer[byteOffset] = static_cast<std::uint8_t>(evictionBuffer[byteOffset] + 1U);
        localSum += evictionBuffer[byteOffset];
    }
    accumulatorSink += localSum;
}

[[nodiscard]] int verifySingleVersusFourThreadBitwiseDeterminism(core::WorkQueue& workQueue) {
    int failures = 0;
    auto fixture = detail::buildValidatedHighwayColumnFixture(5U, &workQueue);
    if (!fixture.has_value()) {
        requireSimulationCondition(failures, false, "Failed to build L5 column fixture for prefetch determinism");
        return failures;
    }
    requireSimulationCondition(failures, true, "Built L5 column fixture for prefetch determinism");
    const auto& columns = *fixture;
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();

    columnClimate::TwoDimensionalSurfaceWindField windSingle{};
    columnClimate::TwoDimensionalSurfaceWindField windParallel{};
    columnClimate::evaluateTwoDimensionalSurfaceWindInto(columns, windSingle, 0.0, nullptr);
    columnClimate::evaluateTwoDimensionalSurfaceWindInto(columns, windParallel, 0.0, &workQueue);
    requireSimulationCondition(
        failures,
        areVectorsBitwiseIdentical(windSingle.windEastMetersPerSecond, windParallel.windEastMetersPerSecond) &&
            areVectorsBitwiseIdentical(windSingle.windNorthMetersPerSecond, windParallel.windNorthMetersPerSecond),
        "Surface wind 1T == 4T bitwise parity");

    columnClimate::PlanetaryOceanCirculationField oceanSingle{};
    columnClimate::PlanetaryOceanCirculationField oceanParallel{};
    columnClimate::evaluatePlanetaryOceanCirculationInto(columns, windSingle, oceanSingle, nullptr);
    columnClimate::evaluatePlanetaryOceanCirculationInto(columns, windParallel, oceanParallel, &workQueue);
    requireSimulationCondition(failures,
                               areVectorsBitwiseIdentical(oceanSingle.barotropicStreamfunctionCubicMetersPerSecond,
                                                          oceanParallel.barotropicStreamfunctionCubicMetersPerSecond) &&
                                   areVectorsBitwiseIdentical(oceanSingle.oceanHeatConvergenceWattsPerSquareMeter,
                                                              oceanParallel.oceanHeatConvergenceWattsPerSquareMeter),
                               "Planetary ocean circulation 1T == 4T bitwise parity");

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
    columnClimate::LateralClimateThermalForcing forcingSingle{};
    columnClimate::LateralClimateThermalForcing forcingParallel{};
    columnClimate::evaluateLateralClimateHeatTransportInto(columns, windSingle, oceanSingle, lateralInputs,
                                                           forcingSingle, nullptr);
    columnClimate::evaluateLateralClimateHeatTransportInto(columns, windParallel, oceanParallel, lateralInputs,
                                                           forcingParallel, &workQueue);
    requireSimulationCondition(failures,
                               areVectorsBitwiseIdentical(forcingSingle.lateralHeatFluxWattsPerSquareMeter,
                                                          forcingParallel.lateralHeatFluxWattsPerSquareMeter),
                               "Lateral climate heat transport 1T == 4T bitwise parity");

    std::vector<double> evaporationFlux(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.waterMassKilograms[cellIndex] > 0.0) {
            evaporationFlux[cellIndex] = 3.0e-5;
        }
    }
    const auto moistureSingle = columnClimate::evaluateAdvectiveMoistureTransport(
        columns, windSingle, columns.elevationMeters, {}, evaporationFlux, nullptr);
    const auto moistureParallel = columnClimate::evaluateAdvectiveMoistureTransport(
        columns, windParallel, columns.elevationMeters, {}, evaporationFlux, &workQueue);
    requireSimulationCondition(
        failures,
        areVectorsBitwiseIdentical(moistureSingle.columnPrecipitableWaterKilogramsPerSquareMeter,
                                   moistureParallel.columnPrecipitableWaterKilogramsPerSquareMeter) &&
            areVectorsBitwiseIdentical(moistureSingle.grossPrecipitationRateKilogramsPerSquareMeterPerSecond,
                                       moistureParallel.grossPrecipitationRateKilogramsPerSquareMeterPerSecond),
        "Advective moisture transport 1T == 4T bitwise parity");

    const auto dualTopology = columnClimate::acquireVoronoiDualEdgeTopology(grid);
    columnClimate::SparseVoronoiLinearSystem helmholtzSystem{};
    columnClimate::assembleScreenedHelmholtzVoronoiSystem(grid, *dualTopology, 1.8e6, columns.surfaceTemperatureKelvin,
                                                          helmholtzSystem);
    columnClimate::SparseVoronoiMultigridHierarchy multigridSingle{};
    columnClimate::SparseVoronoiMultigridHierarchy multigridParallel{};
    requireSimulationCondition(failures,
                               columnClimate::buildSparseVoronoiMultigridHierarchy(
                                   helmholtzSystem, grid.subdivisionLevel, multigridSingle, 1.0, {}, nullptr) &&
                                   columnClimate::buildSparseVoronoiMultigridHierarchy(
                                       helmholtzSystem, grid.subdivisionLevel, multigridParallel, 1.0, {}, &workQueue),
                               "Sparse Voronoi multigrid hierarchy build");
    std::vector<double> solutionSingle(cellCount, 0.0);
    std::vector<double> solutionParallel(cellCount, 0.0);
    static_cast<void>(columnClimate::solveSparseVoronoiLinearSystem(helmholtzSystem, solutionSingle, false, nullptr,
                                                                    1.0e-12, 200U, &multigridSingle));
    static_cast<void>(columnClimate::solveSparseVoronoiLinearSystem(helmholtzSystem, solutionParallel, false,
                                                                    &workQueue, 1.0e-12, 200U, &multigridParallel));
    requireSimulationCondition(failures, areVectorsBitwiseIdentical(solutionSingle, solutionParallel),
                               "Screened Helmholtz multigrid BiCGSTAB 1T == 4T bitwise parity");

    const auto flowGraph = surfaceFlow::buildVoronoiSphereSurfaceFlowGraph(grid);
    requireSimulationCondition(failures, flowGraph.has_value(), "SurfaceFlow graph construction");
    if (flowGraph.has_value()) {
        surfaceFlow::SurfaceFlowConfiguration configuration{};
        configuration.enableThermalEvolution = true;
        configuration.enablePhaseExchange = true;
        configuration.enableViscousHeating = true;
        surfaceFlow::SurfaceFlowState stateSingle = detail::buildSurfaceFlowHighwayState(grid, *flowGraph);
        surfaceFlow::SurfaceFlowState stateParallel = stateSingle;
        surfaceFlow::SurfaceFlowWorkspace workspaceSingle{};
        surfaceFlow::SurfaceFlowWorkspace workspaceParallel{};
        const auto singleOutcome =
            surfaceFlow::evolveSurfaceFlow(*flowGraph, stateSingle, 10.0, configuration, workspaceSingle, {}, nullptr);
        const auto parallelOutcome = surfaceFlow::evolveSurfaceFlow(*flowGraph, stateParallel, 10.0, configuration,
                                                                    workspaceParallel, {}, &workQueue);
        requireSimulationCondition(
            failures,
            singleOutcome.has_value() && parallelOutcome.has_value() &&
                areVectorsBitwiseIdentical(stateSingle.edgeUnitDischargesSquareMetersPerSecond,
                                           stateParallel.edgeUnitDischargesSquareMetersPerSecond),
            "SurfaceFlow 1T == 4T bitwise parity");
    }

    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const auto laplacianGeometry = sphericalMultigrid::acquireCompactScalarLaplacianGeometry(grid);
    requireSimulationCondition(failures,
                               compactGeometry != nullptr &&
                                   compactGeometry->edgeEndpoints.size() == grid.edges.size() &&
                                   laplacianGeometry != nullptr && laplacianGeometry->cells.size() == cellCount,
                               "Compact Voronoi edge/Laplacian geometry caches populated");
    return failures;
}

} // namespace

int runSoftwarePrefetchAndCacheCoreTests() {
    int failures = 0;
    std::array<double, 8U> scratchValues{1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0};
    constexpr std::array<std::uint32_t, 4U> sampleIndices{0U, 2U, 4U, 6U};
    scratchMemory::prefetchReadHighLocality(scratchValues.data());
    scratchMemory::prefetchReadLowLocality(scratchValues.data());
    scratchMemory::prefetchWrite(scratchValues.data());
    scratchMemory::prefetchWriteLowLocality(scratchValues.data());
    scratchMemory::prefetchIndexedElementsLowLocality(sampleIndices.data(), sampleIndices.size(), scratchValues.data());

    core::WorkQueue workQueue(4U);
    failures += verifySingleVersusFourThreadBitwiseDeterminism(workQueue);

    // Interleaved before/after L6 (40,962 cells, 122,880 edges = 18.75 MiB VoronoiSphereEdge + 7.50 MiB dual edges)
    // microbenchmark measuring irregular cell-incident-edge gather speedup and verifying exact 0-ULP output equality.
    const auto gridPointer = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(6U, 6'371'000.0);
    const auto& grid = *gridPointer;
    const auto dualTopology = columnClimate::acquireVoronoiDualEdgeTopology(grid);
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();

    columnClimate::SparseVoronoiLinearSystem systemBaseline{};
    columnClimate::SparseVoronoiLinearSystem systemPrefetched{};
    systemBaseline.resize(cellCount);
    systemPrefetched.resize(cellCount);
    std::vector<double> baseDiagonalBaseline(cellCount, 0.0);
    std::vector<double> baseDiagonalPrefetched(cellCount, 0.0);
    std::vector<double> airElevation(cellCount, 200.0);
    std::vector<double> atmosphericDiffusion(edgeCount, 1.5);
    std::vector<double> oceanDiffusion(edgeCount, 0.5);
    std::vector<double> atmosphericAdvection(edgeCount, 0.25);
    std::vector<double> oceanAdvection(edgeCount, -0.15);
    std::vector<std::uint8_t> evictionBuffer(32U * 1024U * 1024U, 1U);

    volatile std::uint64_t integerSink = 0U;
    const auto computeMedian = [](std::vector<double>& values) {
        std::ranges::sort(values);
        return values[values.size() / 2U];
    };
    const auto measurePair = [&](const char* label, bool coldCache, auto&& baselineKernel, auto&& prefetchedKernel) {
        std::vector<double> baselineSamples{};
        std::vector<double> prefetchedSamples{};
        double baselineChecksum = 0.0;
        double prefetchedChecksum = 0.0;
        for (int roundIndex = 0; roundIndex < 9; ++roundIndex) {
            if (coldCache) {
                evictLevelTwoCache(evictionBuffer, integerSink);
            }
            const auto baselineStart = std::chrono::steady_clock::now();
            baselineChecksum = baselineKernel();
            baselineSamples.push_back(
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - baselineStart).count());
            if (coldCache) {
                evictLevelTwoCache(evictionBuffer, integerSink);
            }
            const auto prefetchedStart = std::chrono::steady_clock::now();
            prefetchedChecksum = prefetchedKernel();
            prefetchedSamples.push_back(
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - prefetchedStart).count());
        }
        requireSimulationCondition(failures,
                                   std::bit_cast<std::uint64_t>(baselineChecksum) ==
                                       std::bit_cast<std::uint64_t>(prefetchedChecksum),
                                   "Baseline vs prefetched L6 gather 0-ULP parity");
        const double baselineMilliseconds = computeMedian(baselineSamples);
        const double prefetchedMilliseconds = computeMedian(prefetchedSamples);
        if (currentTest.verbose) {
            std::printf("[software-prefetch] L6 %-28s (%s) | baseline=%.3f ms vs prefetch=%.3f ms (%.2fx)\n", label,
                        coldCache ? "COLD" : "WARM", baselineMilliseconds, prefetchedMilliseconds,
                        baselineMilliseconds / prefetchedMilliseconds);
        }
    };

    for (const bool coldCache : {false, true}) {
        measurePair(
            "LateralHeatMatrixAssembly", coldCache,
            [&]() {
                return runLateralHeatMatrixAssemblyBenchmark<false, 0U>(grid, atmosphericDiffusion, oceanDiffusion,
                                                                        atmosphericAdvection, oceanAdvection,
                                                                        systemBaseline, baseDiagonalBaseline);
            },
            [&]() {
                return runLateralHeatMatrixAssemblyBenchmark<true,
                                                             columnClimate::voronoiLargeEdgeGatherPrefetchLookahead>(
                    grid, atmosphericDiffusion, oceanDiffusion, atmosphericAdvection, oceanAdvection, systemPrefetched,
                    baseDiagonalPrefetched);
            });
        measurePair(
            "MoistureMatrixAssembly", coldCache,
            [&]() {
                return runMoistureMatrixAssemblyBenchmark<false, 0U>(grid, *dualTopology, airElevation,
                                                                     atmosphericAdvection, systemBaseline);
            },
            [&]() {
                return runMoistureMatrixAssemblyBenchmark<true, columnClimate::voronoiLargeEdgeGatherPrefetchLookahead>(
                    grid, *dualTopology, airElevation, atmosphericAdvection, systemPrefetched);
            });
    }
    requireSimulationCondition(failures, areVectorsBitwiseIdentical(baseDiagonalBaseline, baseDiagonalPrefetched),
                               "Lateral matrix diagonal baseline vs prefetched bitwise parity");
    static_cast<void>(integerSink);
    return failures;
}

} // namespace derivean::simulation::test
