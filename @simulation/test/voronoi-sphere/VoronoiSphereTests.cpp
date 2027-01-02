#include "SimulationTestSupport.hpp"
#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/constant/PlanetaryGridResolution.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <numbers>

namespace derivean::simulation::test {

namespace {

void verifyGridTopologyAndWalk(int& failures, std::uint32_t subdivisionLevel, double planetRadiusMeters,
                               std::uint32_t cellLocationSamples, std::uint32_t fibonacciLocationSamples,
                               bool expectWeakCacheRelease) {
    using namespace world::voronoiSphere;

    const auto startedAt = std::chrono::steady_clock::now();
    std::shared_ptr<const VoronoiSphereGrid> grid =
        acquireSharedVoronoiSphereGridForSubdivisionLevel(subdivisionLevel, planetRadiusMeters);
    const double buildMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startedAt).count();

    requireSimulationCondition(failures, grid != nullptr, "acquired VoronoiSphereGrid is non-null");
    if (!grid) {
        return;
    }

    const std::uint32_t expectedCells = computeIcosahedralCellCount(subdivisionLevel);
    const std::uint32_t expectedTriangles = computeIcosahedralTriangleCount(subdivisionLevel);
    const std::uint32_t expectedEdges = computeIcosahedralEdgeCount(subdivisionLevel);
    requireSimulationCondition(failures, grid->totalCellCount == expectedCells, "exact icosahedral cell count");
    requireSimulationCondition(failures, grid->triangles.size() == expectedTriangles, "exact Delaunay triangle count");
    requireSimulationCondition(failures, grid->edges.size() == expectedEdges, "exact Voronoi dual edge count");

    const std::int64_t eulerCharacteristic = static_cast<std::int64_t>(grid->totalCellCount) -
                                             static_cast<std::int64_t>(grid->edges.size()) +
                                             static_cast<std::int64_t>(grid->triangles.size());
    requireSimulationCondition(failures, eulerCharacteristic == 2, "Euler characteristic V - E + F equals 2");

    std::uint32_t pentagonCount = 0U;
    std::uint32_t hexagonCount = 0U;
    for (const std::uint8_t vertexCount : grid->cellPolygonVertexCounts) {
        if (vertexCount == 5U) {
            ++pentagonCount;
        } else if (vertexCount == 6U) {
            ++hexagonCount;
        }
    }
    requireSimulationCondition(failures, pentagonCount == 12U && hexagonCount == expectedCells - 12U,
                               "grid contains exactly 12 pentagons and N - 12 hexagons");

    const double exactSphereAreaSquareMeters = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    const double relativeAreaError =
        std::abs(grid->totalSurfaceAreaSquareMeters - exactSphereAreaSquareMeters) / exactSphereAreaSquareMeters;
    requireSimulationCondition(failures, relativeAreaError < 1.0e-11, "surface area matches 4 pi R^2 within 1e-11");

    const std::uint32_t cellStride = std::max(1U, grid->totalCellCount / std::max(1U, cellLocationSamples));
    bool sampledCellsSelfLocated = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid->totalCellCount; cellIndex += cellStride) {
        if (locateVoronoiCell(*grid, grid->cellDirections[cellIndex]) != cellIndex) {
            sampledCellsSelfLocated = false;
            break;
        }
    }
    requireSimulationCondition(failures, sampledCellsSelfLocated, "sampled cell centers self-locate via Delaunay walk");

    bool allOffCenterOptimal = true;
    const double goldenAngle = std::numbers::pi * (3.0 - std::sqrt(5.0));
    const auto walkStartedAt = std::chrono::steady_clock::now();
    for (std::uint32_t sampleIndex = 0U; sampleIndex < fibonacciLocationSamples; ++sampleIndex) {
        const double coordinateY =
            1.0 - (2.0 * (static_cast<double>(sampleIndex) + 0.5) / static_cast<double>(fibonacciLocationSamples));
        const double ringRadius = std::sqrt(std::max(0.0, 1.0 - coordinateY * coordinateY));
        const double azimuth = goldenAngle * static_cast<double>(sampleIndex);
        const core::Vector3Double queryDirection =
            core::normalizeVector({std::cos(azimuth) * ringRadius, coordinateY, std::sin(azimuth) * ringRadius});
        const DelaunayBarycentricLocation location = locateDelaunayBarycentric(*grid, queryDirection);
        const double weightSum =
            location.barycentricWeights[0] + location.barycentricWeights[1] + location.barycentricWeights[2];
        if (!std::isfinite(weightSum) || std::abs(weightSum - 1.0) > 1.0e-9) {
            allOffCenterOptimal = false;
            break;
        }
        const double matchedDot =
            core::computeDotProduct(queryDirection, grid->cellDirections[location.nearestCellIndex]);
        const std::uint8_t neighborCount = grid->cellPolygonVertexCounts[location.nearestCellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborCell = grid->cellNeighborIndices[location.nearestCellIndex][slot];
            if (core::computeDotProduct(queryDirection, grid->cellDirections[neighborCell]) > matchedDot + 1.0e-13) {
                allOffCenterOptimal = false;
                break;
            }
        }
        if (!allOffCenterOptimal) {
            break;
        }
    }
    const double nanosecondsPerQuery =
        std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - walkStartedAt).count() /
        static_cast<double>(std::max(1U, fibonacciLocationSamples));
    requireSimulationCondition(failures, allOffCenterOptimal,
                               "off-center Fibonacci queries converge to optimal Voronoi cell");

    const double gridMebibytes = static_cast<double>(estimateVoronoiSphereGridMemoryBytes(*grid)) / (1024.0 * 1024.0);
    if (currentTest.verbose) {
        std::printf(
            "  [voronoiSphere] L%u: %u cells, build=%.2f ms, grid=%.1f MiB, walk=%.1f ns/query, relAreaErr=%.2e\n",
            subdivisionLevel, grid->totalCellCount, buildMilliseconds, gridMebibytes, nanosecondsPerQuery,
            relativeAreaError);
    }

    // While a caller holds the shared grid, re-acquiring must return the exact same instance.
    std::shared_ptr<const VoronoiSphereGrid> deduplicatedGrid =
        acquireSharedVoronoiSphereGridForSubdivisionLevel(subdivisionLevel, planetRadiusMeters);
    requireSimulationCondition(failures, deduplicatedGrid.get() == grid.get(),
                               "active grid acquisition deduplicates via cache");

    if (expectWeakCacheRelease) {
        const std::weak_ptr<const VoronoiSphereGrid> lifetimeObserver = grid;
        grid.reset();
        requireSimulationCondition(failures, !lifetimeObserver.expired(),
                                   "L8/L9 grid remains alive while another caller holds a reference");
        deduplicatedGrid.reset();
        requireSimulationCondition(failures, lifetimeObserver.expired(),
                                   "L8/L9 grid releases immediately when last caller drops reference");
    }
}

} // namespace

int runVoronoiSphereTests() {
    using namespace world;
    using namespace world::voronoiSphere;
    int failures = 0;

    requireSimulationCondition(failures, maximumPlanetarySubdivisionLevel == 9U,
                               "maximum planetary subdivision level is L9");
    requireSimulationCondition(failures, computeIcosahedralCellCount(8U) == 655362U, "L8 cell count is 655,362");
    requireSimulationCondition(failures, computeIcosahedralCellCount(9U) == 2621442U, "L9 cell count is 2,621,442");

    planetColumns::PlanetParameters validationParameters{};
    validationParameters.subdivisionLevel = 8U;
    requireSimulationCondition(failures, planetColumns::validatePlanetParameters(validationParameters).has_value(),
                               "planet parameter validation accepts L8");
    validationParameters.subdivisionLevel = 9U;
    requireSimulationCondition(failures, planetColumns::validatePlanetParameters(validationParameters).has_value(),
                               "planet parameter validation accepts L9");
    validationParameters.subdivisionLevel = 10U;
    requireSimulationCondition(failures, !planetColumns::validatePlanetParameters(validationParameters).has_value(),
                               "planet parameter validation rejects L10");

    constexpr double earthRadiusMeters = 6.371e6;
    const auto coarseGrid = buildVoronoiSphereGridForSubdivisionLevel(1U, earthRadiusMeters);
    requireSimulationCondition(failures, coarseGrid.totalCellCount == 42U, "level 1 has 42 Voronoi cells");
    requireSimulationCondition(failures, coarseGrid.triangles.size() == 80U, "level 1 has 80 Delaunay triangles");
    requireSimulationCondition(failures, coarseGrid.edges.size() == 120U, "level 1 has 120 dual edges");

    const auto standardGrid = buildVoronoiSphereGridForSubdivisionLevel(4U, earthRadiusMeters);
    requireSimulationCondition(failures, standardGrid.totalCellCount == 2562U, "level 4 has 2,562 Voronoi cells");

    double solidAngleSum = 0.0;
    for (double solidAngle : standardGrid.cellSolidAnglesSteradians) {
        solidAngleSum += solidAngle;
    }
    requireSimulationNear(failures, "Girard solid angles sum to 4 pi", solidAngleSum, 4.0 * std::numbers::pi, 1.0e-11,
                          "sr");

    // Every cell center direction must locate back to its own exact cell index in O(log N).
    bool allSelfLocated = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < standardGrid.totalCellCount; ++cellIndex) {
        if (locateVoronoiCell(standardGrid, standardGrid.cellDirections[cellIndex]) != cellIndex) {
            allSelfLocated = false;
            break;
        }
    }
    requireSimulationCondition(failures, allSelfLocated, "every Voronoi cell center self-locates via 20-root walk");

    // Verify incident edge sign antisymmetry.
    bool antisymmetric = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < coarseGrid.totalCellCount; ++cellIndex) {
        const std::uint8_t count = coarseGrid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < count; ++slot) {
            const std::uint32_t edgeIndex = coarseGrid.cellIncidentEdgeIndices[cellIndex][slot];
            const std::int8_t sign = coarseGrid.cellIncidentEdgeSigns[cellIndex][slot];
            const auto& edge = coarseGrid.edges[edgeIndex];
            if (!((edge.firstCellIndex == cellIndex && sign == 1) ||
                  (edge.secondCellIndex == cellIndex && sign == -1))) {
                antisymmetric = false;
            }
        }
    }
    requireSimulationCondition(failures, antisymmetric, "incident edge tables are strictly antisymmetric");

    // Verify L7 (strong-cached) and L8 (655,362 cells, weak-cached) topology, area, walk, and cache hygiene.
    verifyGridTopologyAndWalk(failures, 7U, earthRadiusMeters, 2048U, 1024U, false);
    verifyGridTopologyAndWalk(failures, 8U, earthRadiusMeters, 2048U, 1024U, true);

    // Run L9 (2,621,442 cells, ~2.6 GiB) smoke check under --verbose so default test-core stays fast (< 5 s).
    if (currentTest.verbose) {
        verifyGridTopologyAndWalk(failures, 9U, earthRadiusMeters, 4096U, 2048U, true);
    }
    return failures;
}

} // namespace derivean::simulation::test
