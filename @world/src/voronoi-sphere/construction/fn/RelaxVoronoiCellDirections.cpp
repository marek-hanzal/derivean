#include "voronoi-sphere/construction/fn/RelaxVoronoiCellDirections.hpp"

#include "vector/fn/SphericalGeometry.hpp"
#include "voronoi-sphere/construction/fn/ParallelChunkDispatch.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::world::voronoiSphere {

namespace {

constexpr std::size_t relaxationParallelChunkSize = 4096U;

void buildOrderedCellIncidentTriangles(std::uint32_t totalCellCount,
                                       const std::vector<core::Vector3Double>& cellDirections,
                                       const std::vector<DelaunayTriangle>& triangles,
                                       std::vector<std::array<std::uint32_t, 6>>& orderedIncidentTrianglesOut,
                                       std::vector<std::uint8_t>& incidentTriangleCountsOut,
                                       core::WorkQueue* workQueue) {
    orderedIncidentTrianglesOut.assign(totalCellCount, std::array<std::uint32_t, 6>{0U, 0U, 0U, 0U, 0U, 0U});
    incidentTriangleCountsOut.assign(totalCellCount, 0U);

    for (std::uint32_t triangleIndex = 0; triangleIndex < static_cast<std::uint32_t>(triangles.size());
         ++triangleIndex) {
        for (const std::uint32_t cellIndex : triangles[triangleIndex].vertexIndices) {
            const std::uint8_t slot = incidentTriangleCountsOut[cellIndex];
            if (slot < 6U) {
                orderedIncidentTrianglesOut[cellIndex][slot] = triangleIndex;
                incidentTriangleCountsOut[cellIndex] = static_cast<std::uint8_t>(slot + 1U);
            }
        }
    }

    runParallelIndexChunks(
        workQueue, totalCellCount, relaxationParallelChunkSize, [&](std::size_t beginIndex, std::size_t endIndex) {
            for (std::size_t cellSlot = beginIndex; cellSlot < endIndex; ++cellSlot) {
                const auto cellIndex = static_cast<std::uint32_t>(cellSlot);
                const std::uint8_t count = incidentTriangleCountsOut[cellIndex];
                const core::Vector3Double& cellDirection = cellDirections[cellIndex];
                core::Vector3Double eastTangent;
                core::Vector3Double northTangent;
                computeLocalEastNorthTangents(cellDirection, eastTangent, northTangent);

                std::array<std::pair<double, std::uint32_t>, 6> anglePairs{};
                for (std::uint8_t slot = 0; slot < count; ++slot) {
                    const std::uint32_t triangleIndex = orderedIncidentTrianglesOut[cellIndex][slot];
                    const core::Vector3Double offset =
                        subtractVectors(triangles[triangleIndex].circumcenterDirection, cellDirection);
                    const double coordinateEast = computeDotProduct(offset, eastTangent);
                    const double coordinateNorth = computeDotProduct(offset, northTangent);
                    anglePairs[slot] = {std::atan2(coordinateNorth, coordinateEast), triangleIndex};
                }
                std::sort(anglePairs.begin(), anglePairs.begin() + count,
                          [](const auto& firstPair, const auto& secondPair) {
                              return firstPair.first < secondPair.first;
                          });
                for (std::uint8_t slot = 0; slot < count; ++slot) {
                    orderedIncidentTrianglesOut[cellIndex][slot] = anglePairs[slot].second;
                }
            }
        });
}

void refreshHierarchyCentroidsBottomUp(VoronoiSphereGrid& grid, std::uint32_t nodeIndex) noexcept {
    TriangleHierarchyNode& node = grid.hierarchyNodes[nodeIndex];
    if (node.isLeafNode) {
        node.centroidDirection = grid.triangles[node.leafTriangleIndex].centroidDirection;
        return;
    }
    core::Vector3Double accumulatedCentroid{0.0, 0.0, 0.0};
    for (std::uint32_t childSlot = 0; childSlot < 4U; ++childSlot) {
        const std::uint32_t childIndex = node.childNodeIndices[childSlot];
        refreshHierarchyCentroidsBottomUp(grid, childIndex);
        accumulatedCentroid = addVectors(accumulatedCentroid, grid.hierarchyNodes[childIndex].centroidDirection);
    }
    node.centroidDirection = normalizeVector(accumulatedCentroid);
}

} // namespace

std::vector<std::array<std::uint32_t, 6>> relaxVoronoiCellDirections(VoronoiSphereGrid& grid,
                                                                     std::uint32_t lloydRelaxationIterations,
                                                                     core::WorkQueue* workQueue) {
    std::vector<std::array<std::uint32_t, 6>> orderedIncidentTriangles;
    buildOrderedCellIncidentTriangles(grid.totalCellCount, grid.cellDirections, grid.triangles,
                                      orderedIncidentTriangles, grid.cellPolygonVertexCounts, workQueue);

    // Lloyd centroidal relaxation on S^2 (Du, Gunzburger & Ju 2003).
    std::vector<core::Vector3Double> updatedCellDirections(grid.totalCellCount);
    for (std::uint32_t iterationIndex = 0; iterationIndex < lloydRelaxationIterations; ++iterationIndex) {
        runParallelIndexChunks(
            workQueue, grid.totalCellCount, relaxationParallelChunkSize,
            [&](std::size_t beginIndex, std::size_t endIndex) {
                for (std::size_t cellSlot = beginIndex; cellSlot < endIndex; ++cellSlot) {
                    const auto cellIndex = static_cast<std::uint32_t>(cellSlot);
                    const std::uint8_t vertexCount = grid.cellPolygonVertexCounts[cellIndex];
                    const core::Vector3Double& centerDirection = grid.cellDirections[cellIndex];
                    core::Vector3Double weightedCentroidSum{0.0, 0.0, 0.0};

                    for (std::uint8_t cornerIndex = 0; cornerIndex < vertexCount; ++cornerIndex) {
                        const std::uint8_t nextCornerIndex =
                            static_cast<std::uint8_t>((cornerIndex + 1U) % vertexCount);
                        const core::Vector3Double& cornerA =
                            grid.triangles[orderedIncidentTriangles[cellIndex][cornerIndex]].circumcenterDirection;
                        const core::Vector3Double& cornerB =
                            grid.triangles[orderedIncidentTriangles[cellIndex][nextCornerIndex]].circumcenterDirection;

                        const double subTriangleSolidAngle =
                            computeSphericalTriangleSolidAngle(centerDirection, cornerA, cornerB);
                        const core::Vector3Double subTriangleCentroid =
                            normalizeVector(addVectors(addVectors(centerDirection, cornerA), cornerB));
                        weightedCentroidSum =
                            addVectors(weightedCentroidSum, scaleVector(subTriangleCentroid, subTriangleSolidAngle));
                    }
                    updatedCellDirections[cellIndex] = normalizeVector(weightedCentroidSum);
                }
            });
        grid.cellDirections.swap(updatedCellDirections);

        runParallelIndexChunks(
            workQueue, grid.triangles.size(), relaxationParallelChunkSize,
            [&](std::size_t beginIndex, std::size_t endIndex) {
                for (std::size_t triangleSlot = beginIndex; triangleSlot < endIndex; ++triangleSlot) {
                    DelaunayTriangle& triangle = grid.triangles[triangleSlot];
                    const core::Vector3Double& vertex0 = grid.cellDirections[triangle.vertexIndices[0]];
                    const core::Vector3Double& vertex1 = grid.cellDirections[triangle.vertexIndices[1]];
                    const core::Vector3Double& vertex2 = grid.cellDirections[triangle.vertexIndices[2]];
                    triangle.circumcenterDirection = computeSphericalCircumcenter(vertex0, vertex1, vertex2);
                    triangle.centroidDirection = normalizeVector(addVectors(addVectors(vertex0, vertex1), vertex2));
                }
            });
    }

    if (workQueue != nullptr && workQueue->threadCount() > 1U &&
        grid.hierarchyNodes.size() > relaxationParallelChunkSize) {
        workQueue->runBatch(grid.rootHierarchyNodeIndices.size(), [&](std::size_t rootSlot) {
            refreshHierarchyCentroidsBottomUp(grid, grid.rootHierarchyNodeIndices[rootSlot]);
        });
    } else {
        for (const std::uint32_t rootNodeIndex : grid.rootHierarchyNodeIndices) {
            refreshHierarchyCentroidsBottomUp(grid, rootNodeIndex);
        }
    }
    return orderedIncidentTriangles;
}

} // namespace derivean::world::voronoiSphere
