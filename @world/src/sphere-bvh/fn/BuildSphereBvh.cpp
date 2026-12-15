#include "sphere-bvh/fn/BuildSphereBvh.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace derivean::world::sphereBvh {

namespace {

struct BoundingSphere {
    core::Vector3Double centerMeters{};
    double radiusMeters = 0.0;
};

[[nodiscard]] BoundingSphere mergeBoundingSpheres(const BoundingSphere& first, const BoundingSphere& second) noexcept {
    const core::Vector3Double delta = subtractVectors(second.centerMeters, first.centerMeters);
    const double distance = computeVectorLength(delta);
    if (distance + second.radiusMeters <= first.radiusMeters) {
        return first;
    }
    if (distance + first.radiusMeters <= second.radiusMeters) {
        return second;
    }
    const double mergedRadius = 0.5 * (distance + first.radiusMeters + second.radiusMeters);
    const double shiftFraction = (distance > 0.0) ? ((mergedRadius - first.radiusMeters) / distance) : 0.0;
    return BoundingSphere{
        .centerMeters = addVectors(first.centerMeters, scaleVector(delta, shiftFraction)),
        .radiusMeters = mergedRadius * 1.000001,
    };
}

[[nodiscard]] BoundingSphere computeColumnSurfaceSphere(const voronoiSphere::VoronoiSphereGrid& grid,
                                                        std::uint32_t columnIndex,
                                                        double surfaceRadiusMeters) noexcept {
    const core::Vector3Double centerMeters = scaleVector(grid.cellDirections[columnIndex], surfaceRadiusMeters);
    const std::uint8_t cornerCount = grid.cellPolygonVertexCounts[columnIndex];
    double maximumSquaredDistance = 0.0;
    for (std::uint8_t cornerIndex = 0; cornerIndex < cornerCount; ++cornerIndex) {
        const core::Vector3Double cornerPosition =
            scaleVector(grid.cellPolygonCornerDirections[columnIndex][cornerIndex], surfaceRadiusMeters);
        const double squaredDistance = computeVectorLengthSquared(subtractVectors(cornerPosition, centerMeters));
        maximumSquaredDistance = std::max(maximumSquaredDistance, squaredDistance);
    }
    // Include generous radial envelope margin for spherical cap sagitta and floating-point safety.
    return BoundingSphere{
        .centerMeters = centerMeters,
        .radiusMeters = std::sqrt(maximumSquaredDistance) * 1.01 + surfaceRadiusMeters * 1.0e-5,
    };
}

} // namespace

SphereBvh buildSphereBvh(const voronoiSphere::VoronoiSphereGrid& grid, std::span<const double> surfaceRadiusMeters) {
    SphereBvh bvh{};
    const std::size_t columnCount = std::min<std::size_t>(grid.totalCellCount, surfaceRadiusMeters.size());
    if (columnCount == 0U) {
        return bvh;
    }

    bvh.columnBoundCentersMeters.resize(columnCount);
    bvh.columnBoundRadiiMeters.resize(columnCount);
    std::vector<BoundingSphere> columnSpheres(columnCount);
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const double radius = surfaceRadiusMeters[columnIndex];
        bvh.maximumRadiusMeters = std::max(bvh.maximumRadiusMeters, radius);
        columnSpheres[columnIndex] = computeColumnSurfaceSphere(grid, static_cast<std::uint32_t>(columnIndex), radius);
        bvh.columnBoundCentersMeters[columnIndex] = columnSpheres[columnIndex].centerMeters;
        bvh.columnBoundRadiiMeters[columnIndex] = columnSpheres[columnIndex].radiusMeters;
    }

    // Reserve roughly (N/4) * (4/3) nodes for the bottom-up 4-ary hierarchy.
    bvh.nodes.reserve((columnCount / 3U) + 16U);

    std::vector<std::uint32_t> currentLevelNodeIndices;
    currentLevelNodeIndices.reserve((columnCount + 3U) / 4U);
    for (std::size_t startIndex = 0U; startIndex < columnCount; startIndex += 4U) {
        const std::size_t count = std::min<std::size_t>(4U, columnCount - startIndex);
        SphereBvhNode leaf{};
        leaf.isLeaf = true;
        leaf.childCount = static_cast<std::uint32_t>(count);
        BoundingSphere merged = columnSpheres[startIndex];
        leaf.childOrColumnIndices[0] = static_cast<std::uint32_t>(startIndex);
        for (std::size_t slot = 1U; slot < count; ++slot) {
            const std::uint32_t columnIndex = static_cast<std::uint32_t>(startIndex + slot);
            leaf.childOrColumnIndices[slot] = columnIndex;
            merged = mergeBoundingSpheres(merged, columnSpheres[columnIndex]);
        }
        leaf.centerMeters = merged.centerMeters;
        leaf.radiusMeters = merged.radiusMeters;
        currentLevelNodeIndices.push_back(static_cast<std::uint32_t>(bvh.nodes.size()));
        bvh.nodes.push_back(leaf);
    }

    while (currentLevelNodeIndices.size() > 1U) {
        std::vector<std::uint32_t> nextLevelNodeIndices;
        nextLevelNodeIndices.reserve((currentLevelNodeIndices.size() + 3U) / 4U);
        for (std::size_t startIndex = 0U; startIndex < currentLevelNodeIndices.size(); startIndex += 4U) {
            const std::size_t count = std::min<std::size_t>(4U, currentLevelNodeIndices.size() - startIndex);
            SphereBvhNode internalNode{};
            internalNode.isLeaf = false;
            internalNode.childCount = static_cast<std::uint32_t>(count);
            const std::uint32_t firstChild = currentLevelNodeIndices[startIndex];
            internalNode.childOrColumnIndices[0] = firstChild;
            BoundingSphere merged{bvh.nodes[firstChild].centerMeters, bvh.nodes[firstChild].radiusMeters};
            for (std::size_t slot = 1U; slot < count; ++slot) {
                const std::uint32_t childIndex = currentLevelNodeIndices[startIndex + slot];
                internalNode.childOrColumnIndices[slot] = childIndex;
                merged = mergeBoundingSpheres(
                    merged, BoundingSphere{bvh.nodes[childIndex].centerMeters, bvh.nodes[childIndex].radiusMeters});
            }
            internalNode.centerMeters = merged.centerMeters;
            internalNode.radiusMeters = merged.radiusMeters;
            nextLevelNodeIndices.push_back(static_cast<std::uint32_t>(bvh.nodes.size()));
            bvh.nodes.push_back(internalNode);
        }
        currentLevelNodeIndices.swap(nextLevelNodeIndices);
    }

    bvh.rootNodeIndex = currentLevelNodeIndices.front();
    return bvh;
}

} // namespace derivean::world::sphereBvh
