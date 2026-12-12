#include "sphere/construction/fn/PopulateVoronoiGeometry.hpp"

#include "geometry/fn/SphericalGeometry.hpp"
#include "sphere/construction/fn/OrderedVertexPairKey.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <limits>
#include <unordered_map>

namespace derivean::simulation::sphere {

void populateVoronoiGeometry(VoronoiSphereGrid& grid,
                             const std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTriangles) {
    const auto triangleCount = static_cast<std::uint32_t>(grid.triangles.size());
    const double planetRadiusMeters = grid.planetRadiusMeters;
    // Build exact Voronoi polygon corners, tangent bases, Girard spherical areas, and SCVT centroidality metric.
    grid.cellEastTangents.resize(grid.totalCellCount);
    grid.cellNorthTangents.resize(grid.totalCellCount);
    grid.cellAreasSquareMeters.resize(grid.totalCellCount);
    grid.cellNormalIntegrals.resize(grid.totalCellCount);
    grid.cellInverseAreasPerSquareMeter.resize(grid.totalCellCount);
    grid.cellPolygonCornerDirections.resize(grid.totalCellCount);
    grid.cellNeighborIndices.assign(grid.totalCellCount, std::array<std::uint32_t, 6>{0U, 0U, 0U, 0U, 0U, 0U});

    double minimumCellArea = std::numeric_limits<double>::max();
    double maximumCellArea = 0.0;
    double maximumCentroidOffsetMeters = 0.0;
    const double planetRadiusSquared = planetRadiusMeters * planetRadiusMeters;

    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        const math::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
        computeLocalEastNorthTangents(centerDirection, grid.cellEastTangents[cellIndex],
                                      grid.cellNorthTangents[cellIndex]);

        const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
        double polygonSolidAngle = 0.0;
        math::Vector3Double normalIntegral{};
        math::Vector3Double weightedCentroidSum{0.0, 0.0, 0.0};
        for (std::uint8_t cornerIndex = 0; cornerIndex < vertexCount; ++cornerIndex) {
            const std::uint8_t nextCornerIndex = static_cast<std::uint8_t>((cornerIndex + 1U) % vertexCount);
            const math::Vector3Double& cornerA =
                grid.triangles[orderedIncidentTriangles[cellIndex][cornerIndex]].circumcenterDirection;
            const math::Vector3Double& cornerB =
                grid.triangles[orderedIncidentTriangles[cellIndex][nextCornerIndex]].circumcenterDirection;
            grid.cellPolygonCornerDirections[cellIndex][cornerIndex] = cornerA;
            normalIntegral = math::addVectors(normalIntegral, sphericalArcMoment(cornerA, cornerB));
            const double subSolidAngle = computeSphericalTriangleSolidAngle(centerDirection, cornerA, cornerB);
            polygonSolidAngle += subSolidAngle;
            const math::Vector3Double subCentroid =
                math::normalizeVector(math::addVectors(math::addVectors(centerDirection, cornerA), cornerB));
            weightedCentroidSum = math::addVectors(weightedCentroidSum, math::scaleVector(subCentroid, subSolidAngle));
        }

        const math::Vector3Double exactAreaCentroid = math::normalizeVector(weightedCentroidSum);
        const double centroidOffsetMeters =
            computeGreatCircleArcLengthMeters(centerDirection, exactAreaCentroid, planetRadiusMeters);
        maximumCentroidOffsetMeters = std::max(maximumCentroidOffsetMeters, centroidOffsetMeters);

        const double cellArea = polygonSolidAngle * planetRadiusSquared;
        grid.cellNormalIntegrals[cellIndex] = normalIntegral;
        grid.cellAreasSquareMeters[cellIndex] = cellArea;
        grid.cellInverseAreasPerSquareMeter[cellIndex] = 1.0 / cellArea;
        grid.totalSurfaceAreaSquareMeters += cellArea;
        minimumCellArea = std::min(minimumCellArea, cellArea);
        maximumCellArea = std::max(maximumCellArea, cellArea);
    }
    grid.maximumToMinimumAreaRatio = (minimumCellArea > 0.0) ? (maximumCellArea / minimumCellArea) : 1.0;

    // Pair adjacent Delaunay triangles across shared edges to construct exact orthogonal Voronoi edges.
    struct EdgeAdjacencyRecord {
        std::uint32_t triangleIndex = 0U;
        std::uint32_t edgeSlot = 0U;
    };

    std::unordered_map<std::uint64_t, EdgeAdjacencyRecord> sharedEdgeLookup;
    sharedEdgeLookup.reserve(static_cast<std::size_t>(triangleCount) * 2U);

    std::vector<std::uint8_t> neighborFillCounts(grid.totalCellCount, 0U);
    grid.edges.reserve(static_cast<std::size_t>(triangleCount) * 3U / 2U);

    for (std::uint32_t triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex) {
        const auto& triangleVertices = grid.triangles[triangleIndex].vertexIndices;
        for (std::uint32_t edgeSlot = 0; edgeSlot < 3U; ++edgeSlot) {
            const std::uint32_t vertexA = triangleVertices[edgeSlot];
            const std::uint32_t vertexB = triangleVertices[(edgeSlot + 1U) % 3U];
            const std::uint64_t edgeKey = makeOrderedVertexPairKey(vertexA, vertexB);

            const auto foundIterator = sharedEdgeLookup.find(edgeKey);
            if (foundIterator == sharedEdgeLookup.end()) {
                sharedEdgeLookup.emplace(edgeKey, EdgeAdjacencyRecord{triangleIndex, edgeSlot});
            } else {
                const EdgeAdjacencyRecord partnerRecord = foundIterator->second;
                grid.triangles[triangleIndex].neighborTriangleIndices[edgeSlot] = partnerRecord.triangleIndex;
                grid.triangles[partnerRecord.triangleIndex].neighborTriangleIndices[partnerRecord.edgeSlot] =
                    triangleIndex;

                const std::uint32_t firstCellIndex = std::min(vertexA, vertexB);
                const std::uint32_t secondCellIndex = std::max(vertexA, vertexB);

                if (neighborFillCounts[firstCellIndex] < 6U) {
                    grid.cellNeighborIndices[firstCellIndex][neighborFillCounts[firstCellIndex]++] = secondCellIndex;
                }
                if (neighborFillCounts[secondCellIndex] < 6U) {
                    grid.cellNeighborIndices[secondCellIndex][neighborFillCounts[secondCellIndex]++] = firstCellIndex;
                }

                const math::Vector3Double& firstDirection = grid.cellDirections[firstCellIndex];
                const math::Vector3Double& secondDirection = grid.cellDirections[secondCellIndex];
                const math::Vector3Double& voronoiStart =
                    grid.triangles[partnerRecord.triangleIndex].circumcenterDirection;
                const math::Vector3Double& voronoiEnd = grid.triangles[triangleIndex].circumcenterDirection;

                const double voronoiEdgeLengthMeters =
                    computeGreatCircleArcLengthMeters(voronoiStart, voronoiEnd, planetRadiusMeters);
                const double centerDistanceMeters =
                    computeGreatCircleArcLengthMeters(firstDirection, secondDirection, planetRadiusMeters);
                grid.minimumCellWidthMeters = std::min(grid.minimumCellWidthMeters, centerDistanceMeters);

                const math::Vector3Double outwardTangentFromFirst = math::normalizeVector(math::projectOntoTangentPlane(
                    math::subtractVectors(secondDirection, firstDirection), firstDirection));
                const math::Vector3Double outwardTangentFromSecond =
                    math::normalizeVector(math::projectOntoTangentPlane(
                        math::subtractVectors(firstDirection, secondDirection), secondDirection));
                const math::Vector3Double midpointDirection =
                    math::normalizeVector(math::addVectors(voronoiStart, voronoiEnd));

                grid.edges.push_back(VoronoiSphereEdge{
                    firstCellIndex,
                    secondCellIndex,
                    voronoiEdgeLengthMeters,
                    centerDistanceMeters,
                    outwardTangentFromFirst,
                    outwardTangentFromSecond,
                    voronoiStart,
                    voronoiEnd,
                    midpointDirection,
                });
            }
        }
    }

    // Sort undirected edges by firstCellIndex so finite-volume flux sweeps stream sequentially through L1/L2 cache.
    std::sort(grid.edges.begin(), grid.edges.end(),
              [](const VoronoiSphereEdge& firstEdge, const VoronoiSphereEdge& secondEdge) {
                  if (firstEdge.firstCellIndex != secondEdge.firstCellIndex) {
                      return firstEdge.firstCellIndex < secondEdge.firstCellIndex;
                  }
                  return firstEdge.secondCellIndex < secondEdge.secondCellIndex;
              });

    // Populate per-cell incident edge index & sign tables for lock-free GPU compute flux accumulation.
    grid.cellIncidentEdgeIndices.assign(grid.totalCellCount, std::array<std::uint32_t, 6>{0U, 0U, 0U, 0U, 0U, 0U});
    grid.cellIncidentEdgeSigns.assign(grid.totalCellCount, std::array<std::int8_t, 6>{0, 0, 0, 0, 0, 0});
    std::vector<std::uint8_t> incidentEdgeFillCounts(grid.totalCellCount, 0U);
    for (std::uint32_t edgeIndex = 0; edgeIndex < static_cast<std::uint32_t>(grid.edges.size()); ++edgeIndex) {
        const VoronoiSphereEdge& edge = grid.edges[edgeIndex];
        const std::uint8_t firstSlot = incidentEdgeFillCounts[edge.firstCellIndex]++;
        if (firstSlot < 6U) {
            grid.cellIncidentEdgeIndices[edge.firstCellIndex][firstSlot] = edgeIndex;
            grid.cellIncidentEdgeSigns[edge.firstCellIndex][firstSlot] = 1;
        }
        const std::uint8_t secondSlot = incidentEdgeFillCounts[edge.secondCellIndex]++;
        if (secondSlot < 6U) {
            grid.cellIncidentEdgeIndices[edge.secondCellIndex][secondSlot] = edgeIndex;
            grid.cellIncidentEdgeSigns[edge.secondCellIndex][secondSlot] = -1;
        }
    }

    const double meanCellAreaSquareMeters =
        grid.totalSurfaceAreaSquareMeters / static_cast<double>(grid.totalCellCount);
    grid.meanCellSpacingKilometers = std::sqrt(meanCellAreaSquareMeters) * 1.0e-3;
    grid.maximumCentroidOffsetFraction =
        (grid.minimumCellWidthMeters > 0.0) ? (maximumCentroidOffsetMeters / grid.minimumCellWidthMeters) : 0.0;
}

} // namespace derivean::simulation::sphere
