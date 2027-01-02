#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <limits>

namespace derivean::world::voronoiSphere {

namespace {

struct DelaunayWalkResult {
    DelaunayBarycentricLocation location{};
    bool converged = false;
};

[[nodiscard]] bool isBetterNearestCell(double candidateDot, std::uint32_t candidateCell, double bestDot,
                                       std::uint32_t bestCell) noexcept {
    return candidateDot > bestDot || (candidateDot == bestDot && candidateCell < bestCell);
}

constexpr std::uint32_t hintWalkStepBudget = 24U;

[[nodiscard]] std::uint32_t computeHierarchyWalkStepBudget(std::uint32_t subdivisionLevel) noexcept {
    // Scale the Delaunay walk budget with 2^subdivisionLevel so L8/L9 boundary queries converge
    // without falling back to an O(triangles) linear scan across millions of triangles.
    const std::uint32_t clampedLevel = std::min(subdivisionLevel, 12U);
    return std::max(hintWalkStepBudget, 4U * (1U << clampedLevel));
}

DelaunayWalkResult walkDelaunayFromStartingTriangle(const VoronoiSphereGrid& grid,
                                                    const core::Vector3Double& unitDirection,
                                                    std::uint32_t startingTriangleIndex, std::uint32_t maximumWalkSteps,
                                                    bool computeNearestCell = true) noexcept {
    std::uint32_t currentTriangleIndex = startingTriangleIndex;
    std::uint32_t previousTriangleIndex = std::numeric_limits<std::uint32_t>::max();
    double signedVolume0 = 0.0;
    double signedVolume1 = 0.0;
    double signedVolume2 = 0.0;
    bool converged = false;

    for (std::uint32_t walkStep = 0; walkStep < maximumWalkSteps; ++walkStep) {
        const DelaunayTriangle& triangle = grid.triangles[currentTriangleIndex];
        const core::Vector3Double& vertex0 = grid.cellDirections[triangle.vertexIndices[0]];
        const core::Vector3Double& vertex1 = grid.cellDirections[triangle.vertexIndices[1]];
        const core::Vector3Double& vertex2 = grid.cellDirections[triangle.vertexIndices[2]];

        signedVolume0 = computeDotProduct(unitDirection, computeCrossProduct(vertex0, vertex1));
        signedVolume1 = computeDotProduct(unitDirection, computeCrossProduct(vertex1, vertex2));
        signedVolume2 = computeDotProduct(unitDirection, computeCrossProduct(vertex2, vertex0));

        if (signedVolume0 >= -1.0e-13 && signedVolume1 >= -1.0e-13 && signedVolume2 >= -1.0e-13) {
            converged = true;
            break;
        }
        const std::uint32_t nextTriangleIndex =
            (signedVolume0 <= signedVolume1 && signedVolume0 <= signedVolume2)
                ? triangle.neighborTriangleIndices[0]
                : (signedVolume1 <= signedVolume2 ? triangle.neighborTriangleIndices[1]
                                                  : triangle.neighborTriangleIndices[2]);
        if (nextTriangleIndex == previousTriangleIndex) {
            break;
        }
        previousTriangleIndex = currentTriangleIndex;
        currentTriangleIndex = nextTriangleIndex;
    }

    const DelaunayTriangle& matchedTriangle = grid.triangles[currentTriangleIndex];
    if (!converged) {
        const core::Vector3Double& vertex0 = grid.cellDirections[matchedTriangle.vertexIndices[0]];
        const core::Vector3Double& vertex1 = grid.cellDirections[matchedTriangle.vertexIndices[1]];
        const core::Vector3Double& vertex2 = grid.cellDirections[matchedTriangle.vertexIndices[2]];
        signedVolume0 = computeDotProduct(unitDirection, computeCrossProduct(vertex0, vertex1));
        signedVolume1 = computeDotProduct(unitDirection, computeCrossProduct(vertex1, vertex2));
        signedVolume2 = computeDotProduct(unitDirection, computeCrossProduct(vertex2, vertex0));
        converged = (signedVolume0 >= -1.0e-13 && signedVolume1 >= -1.0e-13 && signedVolume2 >= -1.0e-13);
    }

    const double clampedWeight0 = std::max(0.0, signedVolume1);
    const double clampedWeight1 = std::max(0.0, signedVolume2);
    const double clampedWeight2 = std::max(0.0, signedVolume0);
    const double weightSum = clampedWeight0 + clampedWeight1 + clampedWeight2;
    const double inverseWeightSum = (weightSum > 1.0e-18) ? (1.0 / weightSum) : 1.0;

    const std::array<double, 3> weights = {
        clampedWeight0 * inverseWeightSum,
        clampedWeight1 * inverseWeightSum,
        clampedWeight2 * inverseWeightSum,
    };

    std::uint32_t nearestCellIndex = matchedTriangle.vertexIndices[0];
    if (computeNearestCell) {
        double bestVertexDot = computeDotProduct(unitDirection, grid.cellDirections[nearestCellIndex]);
        for (std::uint32_t cornerSlot = 1U; cornerSlot < 3U; ++cornerSlot) {
            const std::uint32_t candidateCell = matchedTriangle.vertexIndices[cornerSlot];
            const double candidateDot = computeDotProduct(unitDirection, grid.cellDirections[candidateCell]);
            if (isBetterNearestCell(candidateDot, candidateCell, bestVertexDot, nearestCellIndex)) {
                bestVertexDot = candidateDot;
                nearestCellIndex = candidateCell;
            }
        }

        if (grid.cellPolygonVertexCounts.size() == grid.totalCellCount &&
            grid.cellNeighborIndices.size() == grid.totalCellCount) {
            for (std::uint32_t ascentStep = 0U; ascentStep < 8U; ++ascentStep) {
                std::uint32_t improvedCell = nearestCellIndex;
                double improvedDot = bestVertexDot;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[nearestCellIndex];
                const auto& neighbors = grid.cellNeighborIndices[nearestCellIndex];
                for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
                    const std::uint32_t neighborCell = neighbors[neighborSlot];
                    const double neighborDot = computeDotProduct(unitDirection, grid.cellDirections[neighborCell]);
                    if (isBetterNearestCell(neighborDot, neighborCell, improvedDot, improvedCell)) {
                        improvedDot = neighborDot;
                        improvedCell = neighborCell;
                    }
                }
                if (improvedCell == nearestCellIndex) {
                    break;
                }
                nearestCellIndex = improvedCell;
                bestVertexDot = improvedDot;
            }
        }
    }

    return DelaunayWalkResult{
        .location =
            DelaunayBarycentricLocation{
                currentTriangleIndex,
                nearestCellIndex,
                matchedTriangle.vertexIndices,
                weights,
            },
        .converged = converged,
    };
}

} // namespace

DelaunayBarycentricLocation locateDelaunayBarycentric(const VoronoiSphereGrid& grid,
                                                      const core::Vector3Double& unitDirection) noexcept {
    std::uint32_t activeNodeIndex = grid.rootHierarchyNodeIndices[0];
    double bestRootDot = -2.0;
    for (const std::uint32_t rootIndex : grid.rootHierarchyNodeIndices) {
        const double alignment = computeDotProduct(unitDirection, grid.hierarchyNodes[rootIndex].centroidDirection);
        if (alignment > bestRootDot) {
            bestRootDot = alignment;
            activeNodeIndex = rootIndex;
        }
    }

    while (!grid.hierarchyNodes[activeNodeIndex].isLeafNode) {
        const auto& children = grid.hierarchyNodes[activeNodeIndex].childNodeIndices;
        std::uint32_t bestChild = children[0];
        double bestChildDot = -2.0;
        for (std::uint32_t childSlot = 0; childSlot < 4U; ++childSlot) {
            const std::uint32_t candidateIndex = children[childSlot];
            const double alignment =
                computeDotProduct(unitDirection, grid.hierarchyNodes[candidateIndex].centroidDirection);
            if (alignment > bestChildDot) {
                bestChildDot = alignment;
                bestChild = candidateIndex;
            }
        }
        activeNodeIndex = bestChild;
    }

    const std::uint32_t maximumWalkSteps = computeHierarchyWalkStepBudget(grid.subdivisionLevel);
    const DelaunayWalkResult walk = walkDelaunayFromStartingTriangle(
        grid, unitDirection, grid.hierarchyNodes[activeNodeIndex].leafTriangleIndex, maximumWalkSteps);
    if (walk.converged || grid.triangles.empty()) {
        return walk.location;
    }

    std::uint32_t bestTriangleIndex = walk.location.triangleIndex;
    double bestMinimumSignedVolume = -2.0;
    for (std::uint32_t triangleIndex = 0U; triangleIndex < static_cast<std::uint32_t>(grid.triangles.size());
         ++triangleIndex) {
        const DelaunayTriangle& triangle = grid.triangles[triangleIndex];
        const core::Vector3Double& vertex0 = grid.cellDirections[triangle.vertexIndices[0]];
        const core::Vector3Double& vertex1 = grid.cellDirections[triangle.vertexIndices[1]];
        const core::Vector3Double& vertex2 = grid.cellDirections[triangle.vertexIndices[2]];
        const double volume0 = computeDotProduct(unitDirection, computeCrossProduct(vertex0, vertex1));
        const double volume1 = computeDotProduct(unitDirection, computeCrossProduct(vertex1, vertex2));
        const double volume2 = computeDotProduct(unitDirection, computeCrossProduct(vertex2, vertex0));
        const double minimumVolume = std::min({volume0, volume1, volume2});
        if (minimumVolume > bestMinimumSignedVolume) {
            bestMinimumSignedVolume = minimumVolume;
            bestTriangleIndex = triangleIndex;
            if (minimumVolume >= -1.0e-13) {
                break;
            }
        }
    }
    return walkDelaunayFromStartingTriangle(grid, unitDirection, bestTriangleIndex, hintWalkStepBudget).location;
}

DelaunayBarycentricLocation locateDelaunayBarycentricWithHint(const VoronoiSphereGrid& grid,
                                                              const core::Vector3Double& unitDirection,
                                                              std::uint32_t& hintTriangleIndex,
                                                              bool computeNearestCell) noexcept {
    if (hintTriangleIndex < static_cast<std::uint32_t>(grid.triangles.size())) {
        const double alignment = computeDotProduct(unitDirection, grid.triangles[hintTriangleIndex].centroidDirection);
        if (alignment > 0.85) {
            const DelaunayWalkResult walk = walkDelaunayFromStartingTriangle(grid, unitDirection, hintTriangleIndex,
                                                                             hintWalkStepBudget, computeNearestCell);
            if (walk.converged) {
                hintTriangleIndex = walk.location.triangleIndex;
                return walk.location;
            }
        }
    }
    const DelaunayBarycentricLocation location = locateDelaunayBarycentric(grid, unitDirection);
    hintTriangleIndex = location.triangleIndex;
    return location;
}

std::uint32_t locateVoronoiCell(const VoronoiSphereGrid& grid, const core::Vector3Double& unitDirection) noexcept {
    return locateDelaunayBarycentric(grid, unitDirection).nearestCellIndex;
}

} // namespace derivean::world::voronoiSphere
