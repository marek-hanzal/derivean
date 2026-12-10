// 339 lines. Cohesive sphere Voronoi geometry, geodesic subdivision invariants, and geographic coordinate verification suite.
#include "geography/fn/GeographicCoordinates.hpp"
#include "geography/type/GeographicCoordinatesDegrees.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "math/type/Vector3Double.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "sphere/type/DelaunayBarycentricLocation.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <set>
#include <utility>

namespace derivean::simulation::test {
namespace {

void requireCondition(int& failureCount, bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++failureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

void verifyVoronoiSphereGeometry(int& failureCount) {
    constexpr double planetRadiusMeters = 6371000.0;
    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 12U);
    const sphere::VoronoiSphereGrid cachedGrid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 12U);
    requireCondition(failureCount,
        grid.totalCellCount == cachedGrid.totalCellCount &&
            grid.cellDirections.size() == cachedGrid.cellDirections.size() &&
            grid.cellAreasSquareMeters == cachedGrid.cellAreasSquareMeters,
        "SCVT memoization cache returns bit-identical grid for identical parameters");

    const double analyticalSphereArea = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    const double relativeAreaError =
        std::abs(grid.totalSurfaceAreaSquareMeters - analyticalSphereArea) / analyticalSphereArea;
    requireCondition(failureCount, relativeAreaError < 1.0e-12, "SCVT total surface area equals 4*pi*R^2 within 1e-12");

    // Euler characteristic on S^2: V - E + F = 2, with exactly 12 pentagons and V - 12 hexagons.
    const std::int64_t eulerCharacteristic =
        static_cast<std::int64_t>(grid.totalCellCount) -
        static_cast<std::int64_t>(grid.edges.size()) +
        static_cast<std::int64_t>(grid.triangles.size());
    requireCondition(failureCount, eulerCharacteristic == 2,
        "SCVT dual triangulation satisfies Euler characteristic V - E + F = 2");

    std::uint32_t pentagonCount = 0U;
    std::uint32_t hexagonCount = 0U;
    bool allOutwardWinding = true;
    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
        if (vertexCount == 5U) ++pentagonCount;
        else if (vertexCount == 6U) ++hexagonCount;

        const auto& corners = grid.cellPolygonCornerDirections[cellIndex];
        for (std::uint8_t cornerSlot = 0; cornerSlot < vertexCount; ++cornerSlot) {
            const std::uint8_t nextCornerSlot = static_cast<std::uint8_t>((cornerSlot + 1U) % vertexCount);
            const math::Vector3Double edgeFirst = math::subtractVectors(corners[cornerSlot], grid.cellDirections[cellIndex]);
            const math::Vector3Double edgeSecond = math::subtractVectors(corners[nextCornerSlot], grid.cellDirections[cellIndex]);
            const math::Vector3Double normal = math::computeCrossProduct(edgeFirst, edgeSecond);
            if (math::computeDotProduct(normal, grid.cellDirections[cellIndex]) <= 0.0) {
                allOutwardWinding = false;
            }
        }
    }
    requireCondition(failureCount, pentagonCount == 12U && hexagonCount == grid.totalCellCount - 12U,
        "SCVT consists of exactly 12 pentagons and (totalCellCount - 12) hexagons");
    requireCondition(failureCount, allOutwardWinding, "All SCVT Voronoi polygons have strictly outward CCW winding");

    // Verify true SCVT centroidality (Du, Gunzburger & Ju 2003).
    const sphere::VoronoiSphereGrid unrelaxedGrid = sphere::buildVoronoiSphereGrid(440.0, planetRadiusMeters, 0U);
    requireCondition(failureCount,
        grid.maximumCentroidOffsetFraction < unrelaxedGrid.maximumCentroidOffsetFraction * 0.5 &&
            grid.maximumCentroidOffsetFraction < 0.02 &&
            grid.maximumToMinimumAreaRatio < 1.6,
        "Lloyd relaxation reduces SCVT generator-to-centroid error by > 2x (< 2% of spacing)");

    double maximumOrthogonalityDot = 0.0;
    std::set<std::pair<std::uint32_t, std::uint32_t>> uniqueEdges;
    bool allEdgesUnique = true;
    for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
        const auto edgeKey = std::make_pair(
            std::min(edge.firstCellIndex, edge.secondCellIndex),
            std::max(edge.firstCellIndex, edge.secondCellIndex));
        if (!uniqueEdges.insert(edgeKey).second) {
            allEdgesUnique = false;
        }
        const math::Vector3Double delaunayChord = math::normalizeVector(
            math::subtractVectors(grid.cellDirections[edge.secondCellIndex], grid.cellDirections[edge.firstCellIndex]));
        const math::Vector3Double voronoiChord = math::normalizeVector(
            math::subtractVectors(edge.voronoiEndDirection, edge.voronoiStartDirection));
        maximumOrthogonalityDot = std::max(
            maximumOrthogonalityDot, std::abs(math::computeDotProduct(delaunayChord, voronoiChord)));
    }
    requireCondition(failureCount, allEdgesUnique, "All SCVT undirected Voronoi edges are unique");
    requireCondition(failureCount, maximumOrthogonalityDot < 1.0e-13,
        "Every Voronoi edge is orthogonal to its dual Delaunay chord within 1e-13");

    bool locatorExact = true;
    for (std::uint64_t sampleIndex = 0; sampleIndex < 256ULL; ++sampleIndex) {
        const math::Vector3Double probeDirection = math::normalizeVector(math::Vector3Double{
            math::sampleDeterministicSignedUnit(777ULL, sampleIndex * 3ULL + 1ULL),
            math::sampleDeterministicSignedUnit(777ULL, sampleIndex * 3ULL + 2ULL),
            math::sampleDeterministicSignedUnit(777ULL, sampleIndex * 3ULL + 3ULL),
        });
        const sphere::DelaunayBarycentricLocation location = sphere::locateDelaunayBarycentric(grid, probeDirection);
        const double weightSum =
            location.barycentricWeights[0] + location.barycentricWeights[1] + location.barycentricWeights[2];
        if (std::abs(weightSum - 1.0) > 1.0e-12) locatorExact = false;

        std::uint32_t bruteForceNearest = 0U;
        double bestDot = -2.0;
        for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double dotValue = math::computeDotProduct(probeDirection, grid.cellDirections[cellIndex]);
            if (dotValue > bestDot) {
                bestDot = dotValue;
                bruteForceNearest = cellIndex;
            }
        }
        if (location.nearestCellIndex != bruteForceNearest) locatorExact = false;
    }
    requireCondition(failureCount, locatorExact,
        "Delaunay hierarchical + walk locator matches exact brute-force nearest Voronoi cell");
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

        const double relativeAreaError = sharedGrid != nullptr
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
                    if (edgeIndex >= sharedGrid->edges.size()) {
                        incidentEdgesConsistent = false;
                        break;
                    }
                    const sphere::VoronoiSphereEdge& edge = sharedGrid->edges[edgeIndex];
                    if (edge.firstCellIndex != cellIndex && edge.secondCellIndex != cellIndex) {
                        incidentEdgesConsistent = false;
                        break;
                    }
                }
            }
        }

        bool locatorMatchesBruteForce = sharedGrid != nullptr;
        if (sharedGrid != nullptr) {
            const std::uint64_t seed = 9001ULL + subdivisionLevel * 101ULL;
            for (std::uint64_t sampleIndex = 0ULL; sampleIndex < 128ULL; ++sampleIndex) {
                const math::Vector3Double probeDirection = math::normalizeVector(math::Vector3Double{
                    math::sampleDeterministicSignedUnit(seed, sampleIndex * 3ULL + 1ULL),
                    math::sampleDeterministicSignedUnit(seed, sampleIndex * 3ULL + 2ULL),
                    math::sampleDeterministicSignedUnit(seed, sampleIndex * 3ULL + 3ULL),
                });
                const std::uint32_t locatedCell = sphere::locateVoronoiCell(*sharedGrid, probeDirection);
                std::uint32_t bruteForceNearest = 0U;
                double bestDot = -2.0;
                for (std::uint32_t cellIndex = 0U; cellIndex < sharedGrid->totalCellCount; ++cellIndex) {
                    const double alignment = math::computeDotProduct(probeDirection, sharedGrid->cellDirections[cellIndex]);
                    if (alignment > bestDot) {
                        bestDot = alignment;
                        bruteForceNearest = cellIndex;
                    }
                }
                if (locatedCell != bruteForceNearest) {
                    locatorMatchesBruteForce = false;
                    break;
                }
            }
        }

        const bool levelPassed = countsMatch && relativeAreaError < 1.0e-12 &&
            pentagonCount == 12U && incidentEdgesConsistent && locatorMatchesBruteForce;
        std::printf("[%s] Subdivision level=%u (%u cells, %u edges, %u triangles, build %.1f ms, areaError=%.2e)\n",
            levelPassed ? "PASS" : "FAIL",
            subdivisionLevel,
            expectedCells,
            expectedEdges,
            expectedTriangles,
            buildMilliseconds,
            relativeAreaError);
        if (!levelPassed) {
            ++failureCount;
        }
    }
}

void verifyGeographicLongitudeConventionAndRoundTrip(int& failureCount) {
    const math::Vector3Double primeMeridianDirection = sphere::computeDirectionFromGeographicDegrees(0.0, 0.0);
    const math::Vector3Double eastNinetyDirection = sphere::computeDirectionFromGeographicDegrees(0.0, 90.0);
    const math::Vector3Double westNinetyDirection = sphere::computeDirectionFromGeographicDegrees(0.0, -90.0);
    const math::Vector3Double positiveAntimeridianDirection = sphere::computeDirectionFromGeographicDegrees(0.0, 180.0);
    const math::Vector3Double negativeAntimeridianDirection = sphere::computeDirectionFromGeographicDegrees(0.0, -180.0);
    const math::Vector3Double northPoleDirection = sphere::computeDirectionFromGeographicDegrees(90.0, 0.0);
    const math::Vector3Double southPoleDirection = sphere::computeDirectionFromGeographicDegrees(-90.0, 0.0);

    const sphere::GeographicCoordinatesDegrees primeMeridianCoordinates =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{1.0, 0.0, 0.0});
    const sphere::GeographicCoordinatesDegrees eastNinetyCoordinates =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{0.0, 0.0, -1.0});
    const sphere::GeographicCoordinatesDegrees westNinetyCoordinates =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{0.0, 0.0, 1.0});
    const sphere::GeographicCoordinatesDegrees exactAntimeridianPositiveZero =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{-1.0, 0.0, 0.0});
    const sphere::GeographicCoordinatesDegrees exactAntimeridianNegativeZero =
        sphere::computeGeographicCoordinatesDegrees(math::Vector3Double{-1.0, 0.0, -0.0});

    const bool cardinalDirectionsValid =
        std::abs(primeMeridianDirection.coordinateX - 1.0) < 1.0e-14 &&
        std::abs(primeMeridianDirection.coordinateY) < 1.0e-14 &&
        std::abs(primeMeridianDirection.coordinateZ) < 1.0e-14 &&
        !std::signbit(primeMeridianDirection.coordinateZ) &&
        std::abs(eastNinetyDirection.coordinateX) < 1.0e-14 &&
        std::abs(eastNinetyDirection.coordinateY) < 1.0e-14 &&
        std::abs(eastNinetyDirection.coordinateZ + 1.0) < 1.0e-14 &&
        std::abs(westNinetyDirection.coordinateX) < 1.0e-14 &&
        std::abs(westNinetyDirection.coordinateY) < 1.0e-14 &&
        std::abs(westNinetyDirection.coordinateZ - 1.0) < 1.0e-14 &&
        std::abs(positiveAntimeridianDirection.coordinateX + 1.0) < 1.0e-14 &&
        std::abs(negativeAntimeridianDirection.coordinateX + 1.0) < 1.0e-14 &&
        std::abs(northPoleDirection.coordinateY - 1.0) < 1.0e-14 &&
        std::abs(southPoleDirection.coordinateY + 1.0) < 1.0e-14 &&
        std::abs(primeMeridianCoordinates.longitudeDegrees) < 1.0e-14 &&
        !std::signbit(primeMeridianCoordinates.longitudeDegrees) &&
        std::abs(eastNinetyCoordinates.longitudeDegrees - 90.0) < 1.0e-12 &&
        std::abs(westNinetyCoordinates.longitudeDegrees + 90.0) < 1.0e-12 &&
        std::abs(exactAntimeridianPositiveZero.longitudeDegrees - 180.0) < 1.0e-12 &&
        std::abs(exactAntimeridianNegativeZero.longitudeDegrees - 180.0) < 1.0e-12;
    requireCondition(failureCount, cardinalDirectionsValid,
        "#138: Geographic conversion uses East-positive longitude (-Z is +90E, +Z is -90W, -X is +/-180, no -0.0)");

    const math::Vector3Double eastAcrossDatelineDirection = sphere::computeDirectionFromGeographicDegrees(15.0, 180.5);
    const math::Vector3Double westEquivalentDirection = sphere::computeDirectionFromGeographicDegrees(15.0, -179.5);
    const math::Vector3Double westAcrossDatelineDirection = sphere::computeDirectionFromGeographicDegrees(-25.0, -180.5);
    const math::Vector3Double eastEquivalentDirection = sphere::computeDirectionFromGeographicDegrees(-25.0, 179.5);
    const sphere::GeographicCoordinatesDegrees eastAcrossDatelineCoordinates =
        sphere::computeGeographicCoordinatesDegrees(eastAcrossDatelineDirection);
    const sphere::GeographicCoordinatesDegrees westAcrossDatelineCoordinates =
        sphere::computeGeographicCoordinatesDegrees(westAcrossDatelineDirection);

    const bool antimeridianCrossingValid =
        math::computeDotProduct(eastAcrossDatelineDirection, westEquivalentDirection) > 1.0 - 1.0e-14 &&
        math::computeDotProduct(westAcrossDatelineDirection, eastEquivalentDirection) > 1.0 - 1.0e-14 &&
        std::abs(eastAcrossDatelineCoordinates.latitudeDegrees - 15.0) < 1.0e-12 &&
        std::abs(eastAcrossDatelineCoordinates.longitudeDegrees + 179.5) < 1.0e-12 &&
        std::abs(westAcrossDatelineCoordinates.latitudeDegrees + 25.0) < 1.0e-12 &&
        std::abs(westAcrossDatelineCoordinates.longitudeDegrees - 179.5) < 1.0e-12;
    requireCondition(failureCount, antimeridianCrossingValid,
        "#138: Antimeridian/dateline crossing wraps +180.5 -> -179.5 and -180.5 -> +179.5 continuously");

    constexpr double testLatitudesDegrees[] = {-75.0, -45.0, -14.0, 0.0, 14.0, 45.0, 75.0};
    constexpr double testLongitudesDegrees[] = {-179.9, -150.0, -90.0, -22.0, -0.1, 0.0, 0.1, 22.0, 90.0, 150.0, 179.9};
    const math::Vector3Double northPoleAxis{0.0, 1.0, 0.0};
    bool roundTripAndEastTangentValid = true;
    for (const double latitudeDegrees : testLatitudesDegrees) {
        for (const double longitudeDegrees : testLongitudesDegrees) {
            const math::Vector3Double direction =
                sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
            const double lengthError = std::abs(math::computeVectorLength(direction) - 1.0);
            const sphere::GeographicCoordinatesDegrees recovered =
                sphere::computeGeographicCoordinatesDegrees(direction);
            const math::Vector3Double reconstructed =
                sphere::computeDirectionFromGeographicDegrees(recovered.latitudeDegrees, recovered.longitudeDegrees);
            const math::Vector3Double eastwardStepDirection =
                sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees + 1.0e-4);
            const math::Vector3Double finiteDifferenceEast =
                math::normalizeVector(math::subtractVectors(eastwardStepDirection, direction));
            const math::Vector3Double localEastTangent =
                math::normalizeVector(math::computeCrossProduct(northPoleAxis, direction));

            if (lengthError > 1.0e-14 ||
                std::abs(recovered.latitudeDegrees - latitudeDegrees) > 1.0e-11 ||
                std::abs(recovered.longitudeDegrees - longitudeDegrees) > 1.0e-11 ||
                math::computeDotProduct(direction, reconstructed) < 1.0 - 1.0e-14 ||
                math::computeDotProduct(finiteDifferenceEast, localEastTangent) < 0.999999) {
                roundTripAndEastTangentValid = false;
            }
        }
    }
    requireCondition(failureCount, roundTripAndEastTangentValid,
        "#138: Geographic <-> unit-vector round-trip (<1e-11 deg) and local ENU east tangent agreement hold across S^2");
}

} // namespace

int runVoronoiAndGeographyTests() {
    int failureCount = 0;
    verifyVoronoiSphereGeometry(failureCount);
    verifyPlanetarySubdivisionLevels(failureCount);
    verifyGeographicLongitudeConventionAndRoundTrip(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
