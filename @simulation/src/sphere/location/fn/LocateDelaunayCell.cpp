#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "math/schema/Vector3Double.hpp"
#include "sphere/schema/DelaunayBarycentricLocation.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>

namespace derivean::simulation::sphere {

namespace {

struct DelaunayWalkResult {
    DelaunayBarycentricLocation location{};
    bool converged = false;
};

[[nodiscard]] bool isBetterNearestCell(double candidateDot, std::uint32_t candidateCell, double bestDot,
                                       std::uint32_t bestCell) noexcept {
    return candidateDot > bestDot || (candidateDot == bestDot && candidateCell < bestCell);
}

DelaunayWalkResult walkDelaunayFromStartingTriangle(const VoronoiSphereGrid& grid,
                                                    const math::Vector3Double& unitDirection,
                                                    std::uint32_t startingTriangleIndex) noexcept {
    std::uint32_t currentTriangleIndex = startingTriangleIndex;
    double signedVolume0 = 0.0;
    double signedVolume1 = 0.0;
    double signedVolume2 = 0.0;
    bool converged = false;

    for (std::uint32_t walkStep = 0; walkStep < 24U; ++walkStep) {
        const DelaunayTriangle& triangle = grid.triangles[currentTriangleIndex];
        const math::Vector3Double& vertex0 = grid.cellDirections[triangle.vertexIndices[0]];
        const math::Vector3Double& vertex1 = grid.cellDirections[triangle.vertexIndices[1]];
        const math::Vector3Double& vertex2 = grid.cellDirections[triangle.vertexIndices[2]];

        signedVolume0 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex0, vertex1));
        signedVolume1 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex1, vertex2));
        signedVolume2 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex2, vertex0));

        if (signedVolume0 >= -1.0e-13 && signedVolume1 >= -1.0e-13 && signedVolume2 >= -1.0e-13) {
            converged = true;
            break;
        }
        if (signedVolume0 <= signedVolume1 && signedVolume0 <= signedVolume2) {
            currentTriangleIndex = triangle.neighborTriangleIndices[0];
        } else if (signedVolume1 <= signedVolume2) {
            currentTriangleIndex = triangle.neighborTriangleIndices[1];
        } else {
            currentTriangleIndex = triangle.neighborTriangleIndices[2];
        }
    }

    const DelaunayTriangle& matchedTriangle = grid.triangles[currentTriangleIndex];
    if (!converged) {
        // Re-evaluate signed volumes against the final triangle so weights always correspond to matchedTriangle.
        const math::Vector3Double& vertex0 = grid.cellDirections[matchedTriangle.vertexIndices[0]];
        const math::Vector3Double& vertex1 = grid.cellDirections[matchedTriangle.vertexIndices[1]];
        const math::Vector3Double& vertex2 = grid.cellDirections[matchedTriangle.vertexIndices[2]];
        signedVolume0 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex0, vertex1));
        signedVolume1 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex1, vertex2));
        signedVolume2 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex2, vertex0));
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
    double bestVertexDot = math::computeDotProduct(unitDirection, grid.cellDirections[nearestCellIndex]);
    for (std::uint32_t cornerSlot = 1U; cornerSlot < 3U; ++cornerSlot) {
        const std::uint32_t candidateCell = matchedTriangle.vertexIndices[cornerSlot];
        const double candidateDot = math::computeDotProduct(unitDirection, grid.cellDirections[candidateCell]);
        if (isBetterNearestCell(candidateDot, candidateCell, bestVertexDot, nearestCellIndex)) {
            bestVertexDot = candidateDot;
            nearestCellIndex = candidateCell;
        }
    }

    // Refine across immediate Voronoi neighbors under strict (dot, -cellIndex) total order so exact
    // boundary ties and near-edge early stops resolve identically regardless of starting triangle hint.
    if (grid.cellPolygonVertexCounts.size() == grid.totalCellCount &&
        grid.cellNeighborIndices.size() == grid.totalCellCount) {
        for (std::uint32_t ascentStep = 0U; ascentStep < 8U; ++ascentStep) {
            std::uint32_t improvedCell = nearestCellIndex;
            double improvedDot = bestVertexDot;
            const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[nearestCellIndex];
            const auto& neighbors = grid.cellNeighborIndices[nearestCellIndex];
            for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
                const std::uint32_t neighborCell = neighbors[neighborSlot];
                const double neighborDot = math::computeDotProduct(unitDirection, grid.cellDirections[neighborCell]);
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
                                                      const math::Vector3Double& unitDirection) noexcept {
    // Descend icosahedral hierarchy in O(log(totalCellCount)) dot products.
    std::uint32_t activeNodeIndex = grid.rootHierarchyNodeIndices[0];
    double bestRootDot = -2.0;
    for (const std::uint32_t rootIndex : grid.rootHierarchyNodeIndices) {
        const double alignment =
            math::computeDotProduct(unitDirection, grid.hierarchyNodes[rootIndex].centroidDirection);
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
                math::computeDotProduct(unitDirection, grid.hierarchyNodes[candidateIndex].centroidDirection);
            if (alignment > bestChildDot) {
                bestChildDot = alignment;
                bestChild = candidateIndex;
            }
        }
        activeNodeIndex = bestChild;
    }

    const DelaunayWalkResult walk =
        walkDelaunayFromStartingTriangle(grid, unitDirection, grid.hierarchyNodes[activeNodeIndex].leafTriangleIndex);
    if (walk.converged || grid.triangles.empty()) {
        return walk.location;
    }

    // Exact linear fallback if hierarchy + local walk did not enclose unitDirection (e.g. heavily relaxed triangles).
    std::uint32_t bestTriangleIndex = walk.location.triangleIndex;
    double bestMinimumSignedVolume = -2.0;
    for (std::uint32_t triangleIndex = 0U; triangleIndex < static_cast<std::uint32_t>(grid.triangles.size());
         ++triangleIndex) {
        const DelaunayTriangle& triangle = grid.triangles[triangleIndex];
        const math::Vector3Double& vertex0 = grid.cellDirections[triangle.vertexIndices[0]];
        const math::Vector3Double& vertex1 = grid.cellDirections[triangle.vertexIndices[1]];
        const math::Vector3Double& vertex2 = grid.cellDirections[triangle.vertexIndices[2]];
        const double volume0 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex0, vertex1));
        const double volume1 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex1, vertex2));
        const double volume2 = math::computeDotProduct(unitDirection, math::computeCrossProduct(vertex2, vertex0));
        const double minimumVolume = std::min({volume0, volume1, volume2});
        if (minimumVolume > bestMinimumSignedVolume) {
            bestMinimumSignedVolume = minimumVolume;
            bestTriangleIndex = triangleIndex;
            if (minimumVolume >= -1.0e-13) {
                break;
            }
        }
    }
    return walkDelaunayFromStartingTriangle(grid, unitDirection, bestTriangleIndex).location;
}

DelaunayBarycentricLocation locateDelaunayBarycentricWithHint(const VoronoiSphereGrid& grid,
                                                              const math::Vector3Double& unitDirection,
                                                              std::uint32_t& hintTriangleIndex) noexcept {
    if (hintTriangleIndex < static_cast<std::uint32_t>(grid.triangles.size())) {
        const double alignment =
            math::computeDotProduct(unitDirection, grid.triangles[hintTriangleIndex].centroidDirection);
        if (alignment > 0.85) {
            const DelaunayWalkResult walk = walkDelaunayFromStartingTriangle(grid, unitDirection, hintTriangleIndex);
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

std::uint32_t locateVoronoiCell(const VoronoiSphereGrid& grid, const math::Vector3Double& unitDirection) noexcept {
    return locateDelaunayBarycentric(grid, unitDirection).nearestCellIndex;
}

} // namespace derivean::simulation::sphere
