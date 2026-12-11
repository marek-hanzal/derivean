#include "sphere/construction/fn/RelaxVoronoiCellDirections.hpp"

#include "geometry/fn/SphericalGeometry.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>

namespace derivean::simulation::sphere {

namespace {

void buildOrderedCellIncidentTriangles(std::uint32_t totalCellCount,
                                       const std::vector<math::Vector3Double>& cellDirections,
                                       const std::vector<DelaunayTriangle>& triangles,
                                       std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTrianglesOut,
                                       std::vector<std::uint8_t>& incidentCountsOut) {
    orderedIncidentTrianglesOut.assign(totalCellCount, std::array<std::uint32_t, 6>{0U, 0U, 0U, 0U, 0U, 0U});
    incidentCountsOut.assign(totalCellCount, 0U);

    for (std::uint32_t triangleIndex = 0; triangleIndex < static_cast<std::uint32_t>(triangles.size());
         ++triangleIndex) {
        const auto& vertices = triangles[triangleIndex].vertexIndices;
        for (std::uint32_t cornerSlot = 0; cornerSlot < 3U; ++cornerSlot) {
            const std::uint32_t cellIndex = vertices[cornerSlot];
            const std::uint8_t slot = incidentCountsOut[cellIndex];
            if (slot < 6U) {
                orderedIncidentTrianglesOut[cellIndex][slot] = triangleIndex;
                incidentCountsOut[cellIndex] = static_cast<std::uint8_t>(slot + 1U);
            }
        }
    }

    // Sort incident triangles strictly CCW around each cell generator direction.
    for (std::uint32_t cellIndex = 0; cellIndex < totalCellCount; ++cellIndex) {
        const std::uint8_t count = incidentCountsOut[cellIndex];
        const math::Vector3Double& cellDirection = cellDirections[cellIndex];
        math::Vector3Double eastTangent{};
        math::Vector3Double northTangent{};
        computeLocalEastNorthTangents(cellDirection, eastTangent, northTangent);

        std::array<std::pair<double, std::uint32_t>, 6> anglePairs{};
        for (std::uint8_t slot = 0; slot < count; ++slot) {
            const std::uint32_t triangleIndex = orderedIncidentTrianglesOut[cellIndex][slot];
            const math::Vector3Double offset =
                math::subtractVectors(triangles[triangleIndex].circumcenterDirection, cellDirection);
            const double coordinateEast = math::computeDotProduct(offset, eastTangent);
            const double coordinateNorth = math::computeDotProduct(offset, northTangent);
            anglePairs[slot] = {std::atan2(coordinateNorth, coordinateEast), triangleIndex};
        }
        std::sort(anglePairs.begin(), anglePairs.begin() + count, [](const auto& firstPair, const auto& secondPair) {
            return firstPair.first < secondPair.first;
        });
        for (std::uint8_t slot = 0; slot < count; ++slot) {
            orderedIncidentTrianglesOut[cellIndex][slot] = anglePairs[slot].second;
        }
    }
}

void refreshHierarchyCentroidsBottomUp(VoronoiSphereGrid& grid, std::uint32_t nodeIndex) noexcept {
    TriangleHierarchyNode& node = grid.hierarchyNodes[nodeIndex];
    if (node.isLeafNode) {
        node.centroidDirection = grid.triangles[node.leafTriangleIndex].centroidDirection;
        return;
    }
    math::Vector3Double accumulatedCentroid{0.0, 0.0, 0.0};
    for (std::uint32_t childSlot = 0; childSlot < 4U; ++childSlot) {
        const std::uint32_t childIndex = node.childNodeIndices[childSlot];
        refreshHierarchyCentroidsBottomUp(grid, childIndex);
        accumulatedCentroid = math::addVectors(accumulatedCentroid, grid.hierarchyNodes[childIndex].centroidDirection);
    }
    node.centroidDirection = math::normalizeVector(accumulatedCentroid);
}

} // namespace

std::vector<std::array<std::uint32_t, 6>> relaxVoronoiCellDirections(VoronoiSphereGrid& grid,
                                                                     std::uint32_t lloydRelaxationIterations) {
    // Build CCW incident triangle rings per Voronoi cell (topology stays fixed during Lloyd relaxation).
    std::vector<std::array<std::uint32_t, 6>> orderedIncidentTriangles;
    buildOrderedCellIncidentTriangles(grid.totalCellCount, grid.cellDirections, grid.triangles,
                                      orderedIncidentTriangles, grid.cellPolygonVertexCounts);

    // Lloyd centroidal relaxation on S^2 (Du, Gunzburger & Ju 2003).
    std::vector<math::Vector3Double> updatedCellDirections(grid.totalCellCount);
    for (std::uint32_t iterationIndex = 0; iterationIndex < lloydRelaxationIterations; ++iterationIndex) {
        for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
            const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
            const math::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
            math::Vector3Double weightedCentroidSum{0.0, 0.0, 0.0};

            for (std::uint8_t cornerIndex = 0; cornerIndex < vertexCount; ++cornerIndex) {
                const std::uint8_t nextCornerIndex = static_cast<std::uint8_t>((cornerIndex + 1U) % vertexCount);
                const math::Vector3Double& cornerA =
                    grid.triangles[orderedIncidentTriangles[cellIndex][cornerIndex]].circumcenterDirection;
                const math::Vector3Double& cornerB =
                    grid.triangles[orderedIncidentTriangles[cellIndex][nextCornerIndex]].circumcenterDirection;

                const double subTriangleSolidAngle =
                    computeSphericalTriangleSolidAngle(centerDirection, cornerA, cornerB);
                const math::Vector3Double subTriangleCentroid =
                    math::normalizeVector(math::addVectors(math::addVectors(centerDirection, cornerA), cornerB));
                weightedCentroidSum = math::addVectors(weightedCentroidSum,
                                                       math::scaleVector(subTriangleCentroid, subTriangleSolidAngle));
            }
            updatedCellDirections[cellIndex] = math::normalizeVector(weightedCentroidSum);
        }
        grid.cellDirections.swap(updatedCellDirections);

        for (DelaunayTriangle& triangle : grid.triangles) {
            const math::Vector3Double& vertex0 = grid.cellDirections[triangle.vertexIndices[0]];
            const math::Vector3Double& vertex1 = grid.cellDirections[triangle.vertexIndices[1]];
            const math::Vector3Double& vertex2 = grid.cellDirections[triangle.vertexIndices[2]];
            triangle.circumcenterDirection = computeSphericalCircumcenter(vertex0, vertex1, vertex2);
            triangle.centroidDirection =
                math::normalizeVector(math::addVectors(math::addVectors(vertex0, vertex1), vertex2));
        }
    }

    // Refresh hierarchy centroids from relaxed Delaunay triangles.
    for (const std::uint32_t rootNodeIndex : grid.rootHierarchyNodeIndices) {
        refreshHierarchyCentroidsBottomUp(grid, rootNodeIndex);
    }
    return orderedIncidentTriangles;
}

} // namespace derivean::simulation::sphere
