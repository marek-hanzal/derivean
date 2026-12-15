#include "sphere-bvh/fn/QuerySphereBvh.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::world::sphereBvh {

namespace {

[[nodiscard]] bool intersectRayBoundingSphere(const core::Vector3Double& originMeters,
                                              const core::Vector3Double& unitDirection,
                                              const core::Vector3Double& centerMeters, double radiusMeters,
                                              double maximumDistanceMeters, double& nearDistanceOut) noexcept {
    const core::Vector3Double offset = subtractVectors(originMeters, centerMeters);
    const double projection = computeDotProduct(offset, unitDirection);
    const double distanceSquaredMinusRadiusSquared = computeVectorLengthSquared(offset) - radiusMeters * radiusMeters;
    if (distanceSquaredMinusRadiusSquared > 0.0 && projection > 0.0) {
        return false;
    }
    const double discriminant = projection * projection - distanceSquaredMinusRadiusSquared;
    if (discriminant < 0.0) {
        return false;
    }
    const double root = std::sqrt(discriminant);
    const double nearHit = -projection - root;
    const double farHit = -projection + root;
    if (farHit < 0.0 || nearHit > maximumDistanceMeters) {
        return false;
    }
    nearDistanceOut = std::max(0.0, nearHit);
    return true;
}

[[nodiscard]] bool belongsToVoronoiColumn(const voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t columnIndex,
                                          const core::Vector3Double& unitDirection) noexcept {
    const double cellAlignment = computeDotProduct(unitDirection, grid.cellDirections[columnIndex]);
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
    const auto& neighbors = grid.cellNeighborIndices[columnIndex];
    constexpr double boundaryTolerance = 1.0e-11;
    for (std::uint8_t slot = 0; slot < neighborCount; ++slot) {
        const std::uint32_t neighborIndex = neighbors[slot];
        const double neighborAlignment = computeDotProduct(unitDirection, grid.cellDirections[neighborIndex]);
        if (neighborAlignment > cellAlignment + boundaryTolerance) {
            return false;
        }
    }
    return true;
}

} // namespace

std::optional<ColumnRayHit> traceSurfaceRay(const SphereBvh& bvh, const voronoiSphere::VoronoiSphereGrid& grid,
                                            std::span<const double> surfaceRadiusMeters, std::uint32_t radialLayerCount,
                                            const core::Vector3Double& originMeters,
                                            const core::Vector3Double& unitDirection) noexcept {
    if (bvh.nodes.empty() || radialLayerCount == 0U) {
        return std::nullopt;
    }

    double bestDistanceMeters = std::numeric_limits<double>::infinity();
    std::optional<ColumnRayHit> bestHit;

    // Explicit fixed stack is more than deep enough for up to 4^16 columns with zero heap allocation.
    std::array<std::uint32_t, 128> traversalStack{};
    std::size_t stackSize = 0U;

    double rootNearDistance = 0.0;
    const SphereBvhNode& rootNode = bvh.nodes[bvh.rootNodeIndex];
    if (!intersectRayBoundingSphere(originMeters, unitDirection, rootNode.centerMeters, rootNode.radiusMeters,
                                    bestDistanceMeters, rootNearDistance)) {
        return std::nullopt;
    }
    traversalStack[stackSize++] = bvh.rootNodeIndex;

    const double originProjection = computeDotProduct(originMeters, unitDirection);
    const double originLengthSquared = computeVectorLengthSquared(originMeters);

    while (stackSize > 0U) {
        const SphereBvhNode& node = bvh.nodes[traversalStack[--stackSize]];
        if (node.isLeaf) {
            for (std::uint32_t slot = 0; slot < node.childCount; ++slot) {
                const std::uint32_t columnIndex = node.childOrColumnIndices[slot];
                double boundNear = 0.0;
                if (!intersectRayBoundingSphere(originMeters, unitDirection, bvh.columnBoundCentersMeters[columnIndex],
                                                bvh.columnBoundRadiiMeters[columnIndex], bestDistanceMeters,
                                                boundNear)) {
                    continue;
                }
                const double columnRadius = surfaceRadiusMeters[columnIndex];
                const double discriminant =
                    originProjection * originProjection - (originLengthSquared - columnRadius * columnRadius);
                if (discriminant < 0.0) {
                    continue;
                }
                const double root = std::sqrt(discriminant);
                const std::array<double, 2> candidates{-originProjection - root, -originProjection + root};
                for (const double hitDistance : candidates) {
                    if (hitDistance < 0.0 || hitDistance >= bestDistanceMeters) {
                        continue;
                    }
                    const core::Vector3Double hitPosition =
                        addVectors(originMeters, scaleVector(unitDirection, hitDistance));
                    const core::Vector3Double hitDirection = normalizeVector(hitPosition);
                    if (belongsToVoronoiColumn(grid, columnIndex, hitDirection)) {
                        bestDistanceMeters = hitDistance;
                        const std::uint32_t surfaceCellIndex =
                            1U + columnIndex * radialLayerCount + (radialLayerCount - 1U);
                        bestHit = ColumnRayHit{
                            .columnIndex = columnIndex,
                            .surfaceCellIndex = surfaceCellIndex,
                            .rayDistanceMeters = hitDistance,
                            .hitPositionMeters = hitPosition,
                            .surfaceNormalUnit = hitDirection,
                            .surfaceRadiusMeters = columnRadius,
                        };
                        break;
                    }
                }
            }
        } else {
            std::array<std::pair<double, std::uint32_t>, 4> hitChildren{};
            std::size_t hitChildCount = 0U;
            for (std::uint32_t slot = 0; slot < node.childCount; ++slot) {
                const std::uint32_t childIndex = node.childOrColumnIndices[slot];
                const SphereBvhNode& child = bvh.nodes[childIndex];
                double childNearDistance = 0.0;
                if (intersectRayBoundingSphere(originMeters, unitDirection, child.centerMeters, child.radiusMeters,
                                               bestDistanceMeters, childNearDistance)) {
                    hitChildren[hitChildCount++] = {childNearDistance, childIndex};
                }
            }
            // Push farthest first so nearest child is popped and tested first.
            std::sort(hitChildren.begin(), hitChildren.begin() + static_cast<std::ptrdiff_t>(hitChildCount),
                      [](const auto& first, const auto& second) {
                          return first.first > second.first;
                      });
            for (std::size_t index = 0U; index < hitChildCount && stackSize < traversalStack.size(); ++index) {
                traversalStack[stackSize++] = hitChildren[index].second;
            }
        }
    }

    return bestHit;
}

std::vector<std::uint32_t> queryColumnsInSphere(const SphereBvh& bvh, const core::Vector3Double& centerMeters,
                                                double radiusMeters) {
    std::vector<std::uint32_t> results;
    if (bvh.nodes.empty() || !(radiusMeters >= 0.0) || !std::isfinite(radiusMeters)) {
        return results;
    }

    auto spheresOverlap = [&](const core::Vector3Double& otherCenter, double otherRadius) noexcept {
        const double combinedRadius = radiusMeters + otherRadius;
        return computeVectorLengthSquared(subtractVectors(centerMeters, otherCenter)) <=
               combinedRadius * combinedRadius;
    };

    if (!spheresOverlap(bvh.nodes[bvh.rootNodeIndex].centerMeters, bvh.nodes[bvh.rootNodeIndex].radiusMeters)) {
        return results;
    }

    std::array<std::uint32_t, 128> traversalStack{};
    std::size_t stackSize = 0U;
    traversalStack[stackSize++] = bvh.rootNodeIndex;

    while (stackSize > 0U) {
        const SphereBvhNode& node = bvh.nodes[traversalStack[--stackSize]];
        if (node.isLeaf) {
            for (std::uint32_t slot = 0; slot < node.childCount; ++slot) {
                const std::uint32_t columnIndex = node.childOrColumnIndices[slot];
                if (spheresOverlap(bvh.columnBoundCentersMeters[columnIndex],
                                   bvh.columnBoundRadiiMeters[columnIndex])) {
                    results.push_back(columnIndex);
                }
            }
        } else {
            for (std::uint32_t slot = 0; slot < node.childCount && stackSize < traversalStack.size(); ++slot) {
                const std::uint32_t childIndex = node.childOrColumnIndices[slot];
                const SphereBvhNode& child = bvh.nodes[childIndex];
                if (spheresOverlap(child.centerMeters, child.radiusMeters)) {
                    traversalStack[stackSize++] = childIndex;
                }
            }
        }
    }
    return results;
}

} // namespace derivean::world::sphereBvh
