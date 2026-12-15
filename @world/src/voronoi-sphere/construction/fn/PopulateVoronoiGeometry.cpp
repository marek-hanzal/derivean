#include "voronoi-sphere/construction/fn/PopulateVoronoiGeometry.hpp"

#include "vector/fn/SphericalGeometry.hpp"
#include "voronoi-sphere/construction/fn/OrderedVertexPairKey.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>

namespace derivean::world::voronoiSphere {

void populateVoronoiGeometry(VoronoiSphereGrid& grid,
                             const std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTriangles) {
    const auto triangleCount = static_cast<std::uint32_t>(grid.triangles.size());
    const double planetRadiusMeters = grid.planetRadiusMeters;

    grid.cellEastTangents.resize(grid.totalCellCount);
    grid.cellNorthTangents.resize(grid.totalCellCount);
    grid.cellSolidAnglesSteradians.resize(grid.totalCellCount);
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
        const core::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
        computeLocalEastNorthTangents(centerDirection, grid.cellEastTangents[cellIndex],
                                      grid.cellNorthTangents[cellIndex]);

        const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
        double polygonSolidAngle = 0.0;
        core::Vector3Double normalIntegral{};
        core::Vector3Double weightedCentroidSum{0.0, 0.0, 0.0};
        for (std::uint8_t cornerIndex = 0; cornerIndex < vertexCount; ++cornerIndex) {
            const std::uint8_t nextCornerIndex = static_cast<std::uint8_t>((cornerIndex + 1U) % vertexCount);
            const core::Vector3Double& cornerA =
                grid.triangles[orderedIncidentTriangles[cellIndex][cornerIndex]].circumcenterDirection;
            const core::Vector3Double& cornerB =
                grid.triangles[orderedIncidentTriangles[cellIndex][nextCornerIndex]].circumcenterDirection;
            grid.cellPolygonCornerDirections[cellIndex][cornerIndex] = cornerA;
            normalIntegral = addVectors(normalIntegral, sphericalArcMoment(cornerA, cornerB));
            const double subSolidAngle = computeSphericalTriangleSolidAngle(centerDirection, cornerA, cornerB);
            polygonSolidAngle += subSolidAngle;
            const core::Vector3Double subCentroid =
                normalizeVector(addVectors(addVectors(centerDirection, cornerA), cornerB));
            weightedCentroidSum = addVectors(weightedCentroidSum, scaleVector(subCentroid, subSolidAngle));
        }

        const core::Vector3Double exactAreaCentroid = normalizeVector(weightedCentroidSum);
        const double centroidOffsetMeters =
            computeGreatCircleArcLengthMeters(centerDirection, exactAreaCentroid, planetRadiusMeters);
        maximumCentroidOffsetMeters = std::max(maximumCentroidOffsetMeters, centroidOffsetMeters);

        const double cellArea = polygonSolidAngle * planetRadiusSquared;
        grid.cellSolidAnglesSteradians[cellIndex] = polygonSolidAngle;
        grid.cellNormalIntegrals[cellIndex] = normalIntegral;
        grid.cellAreasSquareMeters[cellIndex] = cellArea;
        grid.cellInverseAreasPerSquareMeter[cellIndex] = 1.0 / cellArea;
        grid.totalSurfaceAreaSquareMeters += cellArea;
        minimumCellArea = std::min(minimumCellArea, cellArea);
        maximumCellArea = std::max(maximumCellArea, cellArea);
    }
    grid.maximumToMinimumAreaRatio = (minimumCellArea > 0.0) ? (maximumCellArea / minimumCellArea) : 1.0;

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

                const core::Vector3Double& firstDirection = grid.cellDirections[firstCellIndex];
                const core::Vector3Double& secondDirection = grid.cellDirections[secondCellIndex];
                const core::Vector3Double& voronoiStart =
                    grid.triangles[partnerRecord.triangleIndex].circumcenterDirection;
                const core::Vector3Double& voronoiEnd = grid.triangles[triangleIndex].circumcenterDirection;

                const double voronoiEdgeArcRadians = computeGreatCircleArcRadians(voronoiStart, voronoiEnd);
                const double centerArcRadians = computeGreatCircleArcRadians(firstDirection, secondDirection);
                const double voronoiEdgeLengthMeters = voronoiEdgeArcRadians * planetRadiusMeters;
                const double centerDistanceMeters = centerArcRadians * planetRadiusMeters;
                grid.minimumCellWidthMeters = std::min(grid.minimumCellWidthMeters, centerDistanceMeters);

                const core::Vector3Double outwardTangentFromFirst = normalizeVector(
                    projectOntoTangentPlane(subtractVectors(secondDirection, firstDirection), firstDirection));
                const core::Vector3Double outwardTangentFromSecond = normalizeVector(
                    projectOntoTangentPlane(subtractVectors(firstDirection, secondDirection), secondDirection));
                const core::Vector3Double midpointDirection = normalizeVector(addVectors(voronoiStart, voronoiEnd));

                grid.edges.push_back(VoronoiSphereEdge{
                    firstCellIndex,
                    secondCellIndex,
                    voronoiEdgeArcRadians,
                    centerArcRadians,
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

    std::sort(grid.edges.begin(), grid.edges.end(),
              [](const VoronoiSphereEdge& firstEdge, const VoronoiSphereEdge& secondEdge) {
                  if (firstEdge.firstCellIndex != secondEdge.firstCellIndex) {
                      return firstEdge.firstCellIndex < secondEdge.firstCellIndex;
                  }
                  return firstEdge.secondCellIndex < secondEdge.secondCellIndex;
              });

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

} // namespace derivean::world::voronoiSphere
