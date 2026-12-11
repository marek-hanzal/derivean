// The grid topology and locator oracle share one exhaustive subdivision sweep (318 lines).
#include "SimulationTestSupport.hpp"

#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "math/schema/Vector3Double.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "sphere/schema/DelaunayBarycentricLocation.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <set>
#include <utility>

namespace derivean::simulation::test {
namespace {

[[nodiscard]] std::uint32_t findBruteForceNearestVoronoiCell(const sphere::VoronoiSphereGrid& grid,
                                                             const math::Vector3Double& probeDirection) noexcept {
    std::uint32_t bruteForceNearest = 0U;
    double bestDot = -2.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double dotValue = math::computeDotProduct(probeDirection, grid.cellDirections[cellIndex]);
        if (dotValue > bestDot || (dotValue == bestDot && cellIndex < bruteForceNearest)) {
            bestDot = dotValue;
            bruteForceNearest = cellIndex;
        }
    }
    return bruteForceNearest;
}

void verifyVoronoiSphereGeometry(int& failureCount) {
    constexpr double planetRadiusMeters = 6371000.0;
    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 12U);
    const sphere::VoronoiSphereGrid cachedGrid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 12U);
    requireSimulationCondition(failureCount,
                               grid.totalCellCount == cachedGrid.totalCellCount &&
                                   grid.cellDirections.size() == cachedGrid.cellDirections.size() &&
                                   grid.cellAreasSquareMeters == cachedGrid.cellAreasSquareMeters,
                               "SCVT memoization cache returns bit-identical grid for identical parameters");

    const double analyticalSphereArea = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    const double relativeAreaError =
        std::abs(grid.totalSurfaceAreaSquareMeters - analyticalSphereArea) / analyticalSphereArea;
    requireSimulationCondition(failureCount, relativeAreaError < 1.0e-12,
                               "SCVT total surface area equals 4*pi*R^2 within 1e-12");

    const std::int64_t eulerCharacteristic = static_cast<std::int64_t>(grid.totalCellCount) -
                                             static_cast<std::int64_t>(grid.edges.size()) +
                                             static_cast<std::int64_t>(grid.triangles.size());
    requireSimulationCondition(failureCount, eulerCharacteristic == 2,
                               "SCVT dual triangulation satisfies Euler characteristic V - E + F = 2");

    std::uint32_t pentagonCount = 0U;
    std::uint32_t hexagonCount = 0U;
    bool allOutwardWinding = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
        if (vertexCount == 5U) {
            ++pentagonCount;
        } else if (vertexCount == 6U) {
            ++hexagonCount;
        }

        const auto& corners = grid.cellPolygonCornerDirections[cellIndex];
        for (std::uint8_t cornerSlot = 0U; cornerSlot < vertexCount; ++cornerSlot) {
            const std::uint8_t nextCornerSlot = static_cast<std::uint8_t>((cornerSlot + 1U) % vertexCount);
            const math::Vector3Double edgeFirst =
                math::subtractVectors(corners[cornerSlot], grid.cellDirections[cellIndex]);
            const math::Vector3Double edgeSecond =
                math::subtractVectors(corners[nextCornerSlot], grid.cellDirections[cellIndex]);
            const math::Vector3Double normal = math::computeCrossProduct(edgeFirst, edgeSecond);
            if (math::computeDotProduct(normal, grid.cellDirections[cellIndex]) <= 0.0) {
                allOutwardWinding = false;
            }
        }
    }
    requireSimulationCondition(failureCount, pentagonCount == 12U && hexagonCount == grid.totalCellCount - 12U,
                               "SCVT consists of exactly 12 pentagons and (totalCellCount - 12) hexagons");
    requireSimulationCondition(failureCount, allOutwardWinding,
                               "All SCVT Voronoi polygons have strictly outward CCW winding");

    const sphere::VoronoiSphereGrid unrelaxedGrid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 0U);
    requireSimulationCondition(failureCount,
                               grid.maximumCentroidOffsetFraction < unrelaxedGrid.maximumCentroidOffsetFraction * 0.5 &&
                                   grid.maximumCentroidOffsetFraction < 0.02 && grid.maximumToMinimumAreaRatio < 1.6,
                               "Lloyd relaxation reduces SCVT generator-to-centroid error by > 2x (< 2% of spacing)");

    double maximumOrthogonalityDot = 0.0;
    std::set<std::pair<std::uint32_t, std::uint32_t>> uniqueEdges;
    bool allEdgesUnique = true;
    for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
        const auto edgeKey = std::make_pair(std::min(edge.firstCellIndex, edge.secondCellIndex),
                                            std::max(edge.firstCellIndex, edge.secondCellIndex));
        if (!uniqueEdges.insert(edgeKey).second) {
            allEdgesUnique = false;
        }
        const math::Vector3Double delaunayChord = math::normalizeVector(
            math::subtractVectors(grid.cellDirections[edge.secondCellIndex], grid.cellDirections[edge.firstCellIndex]));
        const math::Vector3Double voronoiChord =
            math::normalizeVector(math::subtractVectors(edge.voronoiEndDirection, edge.voronoiStartDirection));
        maximumOrthogonalityDot =
            std::max(maximumOrthogonalityDot, std::abs(math::computeDotProduct(delaunayChord, voronoiChord)));
    }
    requireSimulationCondition(failureCount, allEdgesUnique, "All SCVT undirected Voronoi edges are unique");
    requireSimulationCondition(failureCount, maximumOrthogonalityDot < 1.0e-13,
                               "Every Voronoi edge is orthogonal to its dual Delaunay chord within 1e-13");

    bool locatorExact = true;
    for (std::uint64_t sampleIndex = 0ULL; sampleIndex < 256ULL; ++sampleIndex) {
        const math::Vector3Double probeDirection = math::normalizeVector(math::Vector3Double{
            math::sampleDeterministicSignedUnit(777ULL, sampleIndex * 3ULL + 1ULL),
            math::sampleDeterministicSignedUnit(777ULL, sampleIndex * 3ULL + 2ULL),
            math::sampleDeterministicSignedUnit(777ULL, sampleIndex * 3ULL + 3ULL),
        });
        const sphere::DelaunayBarycentricLocation location = sphere::locateDelaunayBarycentric(grid, probeDirection);
        const double weightSum =
            location.barycentricWeights[0] + location.barycentricWeights[1] + location.barycentricWeights[2];
        if (std::abs(weightSum - 1.0) > 1.0e-12 ||
            location.nearestCellIndex != findBruteForceNearestVoronoiCell(grid, probeDirection)) {
            locatorExact = false;
        }
    }
    requireSimulationCondition(failureCount, locatorExact,
                               "Delaunay hierarchical + walk locator matches exact brute-force nearest Voronoi cell");

    // Verify exact Voronoi boundary tie-breaking is invariant across starting triangle hints.
    bool boundaryTiesInvariant = true;
    for (std::uint32_t triangleIndex = 0U; triangleIndex < grid.triangles.size(); ++triangleIndex) {
        const auto& triangle = grid.triangles[triangleIndex];
        for (std::uint32_t edgeSlot = 0U; edgeSlot < 3U; ++edgeSlot) {
            const std::uint32_t neighborTriangle = triangle.neighborTriangleIndices[edgeSlot];
            if (neighborTriangle <= triangleIndex) {
                continue;
            }
            const std::uint32_t firstVertex = triangle.vertexIndices[edgeSlot];
            const std::uint32_t secondVertex = triangle.vertexIndices[(edgeSlot + 1U) % 3U];
            const math::Vector3Double edgeMidpoint = math::normalizeVector(
                math::addVectors(grid.cellDirections[firstVertex], grid.cellDirections[secondVertex]));
            std::uint32_t hintFirst = triangleIndex;
            std::uint32_t hintSecond = neighborTriangle;
            const std::uint32_t unhinted = sphere::locateVoronoiCell(grid, edgeMidpoint);
            const std::uint32_t fromFirst =
                sphere::locateDelaunayBarycentricWithHint(grid, edgeMidpoint, hintFirst).nearestCellIndex;
            const std::uint32_t fromSecond =
                sphere::locateDelaunayBarycentricWithHint(grid, edgeMidpoint, hintSecond).nearestCellIndex;
            if (unhinted != fromFirst || unhinted != fromSecond ||
                unhinted != findBruteForceNearestVoronoiCell(grid, edgeMidpoint)) {
                boundaryTiesInvariant = false;
                break;
            }
        }
        if (!boundaryTiesInvariant) {
            break;
        }
    }
    requireSimulationCondition(failureCount, boundaryTiesInvariant,
                               "Shared-edge Voronoi ties resolve identically regardless of starting triangle hint");
}

void verifyPlanetarySubdivisionLevels(int& failureCount) {
    constexpr double planetRadiusMeters = 6371000.0;
    const double analyticalSphereArea = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    constexpr std::uint32_t testedLevels[] = {
        sphere::coarsePostImpactSubdivisionLevel,
        sphere::standardPlanetarySubdivisionLevel,
        sphere::highDetailPlanetarySubdivisionLevel,
    };

    for (const std::uint32_t subdivisionLevel : testedLevels) {
        const auto startedAt = std::chrono::steady_clock::now();
        const auto sharedGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
            subdivisionLevel, planetRadiusMeters, sphere::defaultPlanetaryLloydRelaxationIterations);
        const double buildMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startedAt).count();
        const auto cachedSharedGrid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
            subdivisionLevel, planetRadiusMeters, sphere::defaultPlanetaryLloydRelaxationIterations);

        const std::uint32_t expectedCells = sphere::computeIcosahedralCellCount(subdivisionLevel);
        const std::uint32_t expectedTriangles = sphere::computeIcosahedralTriangleCount(subdivisionLevel);
        const std::uint32_t expectedEdges = sphere::computeIcosahedralEdgeCount(subdivisionLevel);
        const bool countsMatch = sharedGrid != nullptr && sharedGrid.get() == cachedSharedGrid.get() &&
                                 sharedGrid->totalCellCount == expectedCells &&
                                 sharedGrid->triangles.size() == expectedTriangles &&
                                 sharedGrid->edges.size() == expectedEdges;
        const double relativeAreaError =
            sharedGrid != nullptr
                ? std::abs(sharedGrid->totalSurfaceAreaSquareMeters - analyticalSphereArea) / analyticalSphereArea
                : 1.0;

        bool incidentEdgesConsistent = sharedGrid != nullptr;
        std::uint32_t pentagonCount = 0U;
        if (sharedGrid != nullptr) {
            for (std::uint32_t cellIndex = 0U; cellIndex < sharedGrid->totalCellCount; ++cellIndex) {
                const std::uint8_t neighborCount = sharedGrid->cellPolygonVertexCounts[cellIndex];
                if (neighborCount == 5U) {
                    ++pentagonCount;
                } else if (neighborCount != 6U) {
                    incidentEdgesConsistent = false;
                }
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = sharedGrid->cellIncidentEdgeIndices[cellIndex][slot];
                    if (edgeIndex >= sharedGrid->edges.size() ||
                        (sharedGrid->edges[edgeIndex].firstCellIndex != cellIndex &&
                         sharedGrid->edges[edgeIndex].secondCellIndex != cellIndex)) {
                        incidentEdgesConsistent = false;
                        break;
                    }
                }
            }
        }

        bool locatorMatchesBruteForce = sharedGrid != nullptr;
        if (sharedGrid != nullptr) {
            const std::uint64_t seed = 9001ULL + subdivisionLevel * 101ULL;
            std::uint32_t hintTriangleIndex = 0U;
            for (std::uint64_t sampleIndex = 0ULL; sampleIndex < 128ULL; ++sampleIndex) {
                const math::Vector3Double probeDirection = math::normalizeVector(math::Vector3Double{
                    math::sampleDeterministicSignedUnit(seed, sampleIndex * 3ULL + 1ULL),
                    math::sampleDeterministicSignedUnit(seed, sampleIndex * 3ULL + 2ULL),
                    math::sampleDeterministicSignedUnit(seed, sampleIndex * 3ULL + 3ULL),
                });
                const std::uint32_t expectedCell = findBruteForceNearestVoronoiCell(*sharedGrid, probeDirection);
                const std::uint32_t hintedCell =
                    sphere::locateDelaunayBarycentricWithHint(*sharedGrid, probeDirection, hintTriangleIndex)
                        .nearestCellIndex;
                if (sphere::locateVoronoiCell(*sharedGrid, probeDirection) != expectedCell ||
                    hintedCell != expectedCell) {
                    locatorMatchesBruteForce = false;
                    break;
                }
            }
            // Exercise the >24-step non-converged hint fallback inside the 0.85 alignment cone on fine L=5 meshes.
            if (subdivisionLevel == sphere::highDetailPlanetarySubdivisionLevel) {
                const math::Vector3Double targetDirection = sharedGrid->cellDirections[0U];
                std::uint32_t distantConeHint = 0U;
                bool foundDistantConeHint = false;
                for (std::uint32_t triangleIndex = 0U; triangleIndex < sharedGrid->triangles.size(); ++triangleIndex) {
                    const double alignment = math::computeDotProduct(
                        targetDirection, sharedGrid->triangles[triangleIndex].centroidDirection);
                    if (alignment > 0.855 && alignment < 0.870) {
                        distantConeHint = triangleIndex;
                        foundDistantConeHint = true;
                        break;
                    }
                }
                const sphere::DelaunayBarycentricLocation unhintedLocation =
                    sphere::locateDelaunayBarycentric(*sharedGrid, targetDirection);
                const sphere::DelaunayBarycentricLocation resolvedLocation =
                    sphere::locateDelaunayBarycentricWithHint(*sharedGrid, targetDirection, distantConeHint);
                const bool weightsMatch =
                    std::abs(resolvedLocation.barycentricWeights[0] - unhintedLocation.barycentricWeights[0]) <
                        1.0e-12 &&
                    std::abs(resolvedLocation.barycentricWeights[1] - unhintedLocation.barycentricWeights[1]) <
                        1.0e-12 &&
                    std::abs(resolvedLocation.barycentricWeights[2] - unhintedLocation.barycentricWeights[2]) < 1.0e-12;
                if (!foundDistantConeHint || resolvedLocation.nearestCellIndex != 0U ||
                    resolvedLocation.triangleIndex != unhintedLocation.triangleIndex ||
                    distantConeHint != unhintedLocation.triangleIndex || !weightsMatch) {
                    locatorMatchesBruteForce = false;
                }
            }
        }

        const bool levelPassed = countsMatch && relativeAreaError < 1.0e-12 && pentagonCount == 12U &&
                                 incidentEdgesConsistent && locatorMatchesBruteForce;
        char details[384];
        std::snprintf(details, sizeof(details),
                      "L=%u (%.1f ms) cells/edges/triangles expected %u/%u/%u, actual %u/%zu/%zu, pentagons %u/12, "
                      "area error %.6g (expected < 1e-12), expected cache/edges/locator 1/1/1, actual %d/%d/%d",
                      subdivisionLevel, buildMilliseconds, expectedCells, expectedEdges, expectedTriangles,
                      sharedGrid ? sharedGrid->totalCellCount : 0U, sharedGrid ? sharedGrid->edges.size() : 0U,
                      sharedGrid ? sharedGrid->triangles.size() : 0U, pentagonCount, relativeAreaError,
                      sharedGrid && sharedGrid == cachedSharedGrid, incidentEdgesConsistent, locatorMatchesBruteForce);
        requireSimulationCondition(failureCount, levelPassed, details);
    }

    // Verify invalid radius/NaN rejection and corrupted-hint fallback to exact brute-force Voronoi cell.
    const auto invalidZeroRadius = sphere::buildVoronoiSphereGridForSubdivisionLevel(2U, 0.0);
    const auto invalidNegativeRadius = sphere::buildVoronoiSphereGridForSubdivisionLevel(2U, -1000.0);
    const auto invalidNanRadius =
        sphere::buildVoronoiSphereGridForSubdivisionLevel(2U, std::numeric_limits<double>::quiet_NaN());
    auto corruptedGrid =
        sphere::buildVoronoiSphereGridForSubdivisionLevel(sphere::coarsePostImpactSubdivisionLevel, planetRadiusMeters);
    for (auto& triangle : corruptedGrid.triangles) {
        triangle.neighborTriangleIndices = {0U, 0U, 0U};
    }
    const math::Vector3Double antipodeQuery = math::normalizeVector({-0.4, -0.7, 0.59});
    const std::uint32_t expectedAntipodeCell = findBruteForceNearestVoronoiCell(corruptedGrid, antipodeQuery);
    std::uint32_t trappedHint = 0U;
    const auto fallbackLocation = sphere::locateDelaunayBarycentricWithHint(corruptedGrid, antipodeQuery, trappedHint);
    const double fallbackWeightSum = fallbackLocation.barycentricWeights[0] + fallbackLocation.barycentricWeights[1] +
                                     fallbackLocation.barycentricWeights[2];
    requireSimulationCondition(
        failureCount,
        invalidZeroRadius.totalCellCount == 0U && invalidNegativeRadius.totalCellCount == 0U &&
            invalidNanRadius.totalCellCount == 0U && fallbackLocation.nearestCellIndex == expectedAntipodeCell &&
            std::abs(fallbackWeightSum - 1.0) < 1.0e-12,
        "Voronoi grid rejects non-positive/NaN radii and Delaunay locator falls back exactly when walk stalls");
}

} // namespace

int runVoronoiSphereGridTests() {
    int failureCount = 0;
    verifyVoronoiSphereGeometry(failureCount);
    verifyPlanetarySubdivisionLevels(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
