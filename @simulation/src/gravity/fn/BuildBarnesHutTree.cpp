#include "gravity/constant/BarnesHutParameters.hpp"
#include "gravity/fn/BarnesHutTree.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>

namespace derivean::simulation::gravity {
namespace {
struct TreeBuilderContext {
    BarnesHutTree& tree;
    std::vector<BarnesHutBody>& scratchBodies;
};

[[nodiscard]] unsigned selectOctant(world::Vector3Double positionMeters, world::Vector3Double boxCenterMeters) {
    return (positionMeters.coordinateX >= boxCenterMeters.coordinateX ? 1U : 0U) |
           (positionMeters.coordinateY >= boxCenterMeters.coordinateY ? 2U : 0U) |
           (positionMeters.coordinateZ >= boxCenterMeters.coordinateZ ? 4U : 0U);
}

[[nodiscard]] world::Vector3Double childBoxCenter(world::Vector3Double parentCenterMeters, double childHalfExtentMeters,
                                                  unsigned octant) {
    return {parentCenterMeters.coordinateX + ((octant & 1U) != 0U ? childHalfExtentMeters : -childHalfExtentMeters),
            parentCenterMeters.coordinateY + ((octant & 2U) != 0U ? childHalfExtentMeters : -childHalfExtentMeters),
            parentCenterMeters.coordinateZ + ((octant & 4U) != 0U ? childHalfExtentMeters : -childHalfExtentMeters)};
}

std::expected<std::uint32_t, std::string> buildNode(TreeBuilderContext& context, std::uint32_t firstEntry,
                                                    std::uint32_t entryCount, world::Vector3Double boxCenterMeters,
                                                    double boxHalfExtentMeters, unsigned depth) {
    const auto nodeIndex = static_cast<std::uint32_t>(context.tree.nodes.size());
    context.tree.nodes.emplace_back();
    const std::uint32_t endEntry = firstEntry + entryCount;

    world::CompensatedSum massSum;
    for (std::uint32_t entry = firstEntry; entry < endEntry; ++entry) {
        world::accumulate(massSum, context.tree.bodies[entry].massKilograms);
    }
    const double totalMassKilograms = world::combined(massSum);
    if (!std::isfinite(totalMassKilograms) || !(totalMassKilograms > 0.0)) {
        return std::unexpected("non-finite Barnes-Hut node mass in kilograms");
    }

    const world::Vector3Double referencePositionMeters = context.tree.bodies[firstEntry].centroidMeters;
    world::CompensatedSum offsetX, offsetY, offsetZ;
    for (std::uint32_t entry = firstEntry; entry < endEntry; ++entry) {
        const auto& body = context.tree.bodies[entry];
        const double weight = body.massKilograms / totalMassKilograms;
        const world::Vector3Double relativeMeters =
            world::subtractVectors(body.centroidMeters, referencePositionMeters);
        world::accumulate(offsetX, weight * relativeMeters.coordinateX);
        world::accumulate(offsetY, weight * relativeMeters.coordinateY);
        world::accumulate(offsetZ, weight * relativeMeters.coordinateZ);
    }
    const world::Vector3Double centerOfMassMeters = world::addVectors(
        referencePositionMeters, {world::combined(offsetX), world::combined(offsetY), world::combined(offsetZ)});
    if (!world::finitePosition(centerOfMassMeters)) {
        return std::unexpected("non-finite Barnes-Hut node center of mass in meters");
    }

    double boundingRadiusMeters = 0.0;
    double maximumSofteningRadiusMeters = 0.0;
    for (std::uint32_t entry = firstEntry; entry < endEntry; ++entry) {
        const auto& body = context.tree.bodies[entry];
        const double centroidDistanceMeters =
            displacementDistanceMeters(world::subtractVectors(body.centroidMeters, centerOfMassMeters));
        if (!std::isfinite(centroidDistanceMeters)) {
            return std::unexpected("non-finite Barnes-Hut node bounding radius in meters");
        }
        boundingRadiusMeters = std::max(boundingRadiusMeters, centroidDistanceMeters);
        maximumSofteningRadiusMeters = std::max(maximumSofteningRadiusMeters, body.equivalentRadiusMeters);
    }

    BarnesHutNode node{};
    node.centerOfMassMeters = centerOfMassMeters;
    node.massKilograms = totalMassKilograms;
    node.boundingRadiusMeters = boundingRadiusMeters;
    node.maximumSofteningRadiusMeters = maximumSofteningRadiusMeters;
    node.firstEntry = firstEntry;
    node.entryCount = entryCount;

    const double childHalfExtentMeters = 0.5 * boxHalfExtentMeters;
    if (entryCount <= barnesHutLeafCapacity || depth >= barnesHutMaximumDepth || !(boundingRadiusMeters > 0.0) ||
        !(childHalfExtentMeters > 0.0)) {
        node.isLeaf = true;
        context.tree.nodes[nodeIndex] = node;
        return nodeIndex;
    }

    std::array<std::uint32_t, 8> octantCounts{};
    for (std::uint32_t entry = firstEntry; entry < endEntry; ++entry) {
        ++octantCounts[selectOctant(context.tree.bodies[entry].centroidMeters, boxCenterMeters)];
    }
    std::array<std::uint32_t, 8> octantStarts{};
    std::uint32_t cursor = firstEntry;
    for (unsigned octant = 0; octant < 8U; ++octant) {
        octantStarts[octant] = cursor;
        cursor += octantCounts[octant];
    }
    auto writeOffsets = octantStarts;
    for (std::uint32_t entry = firstEntry; entry < endEntry; ++entry) {
        const auto& body = context.tree.bodies[entry];
        context.scratchBodies[writeOffsets[selectOctant(body.centroidMeters, boxCenterMeters)]++] = body;
    }
    std::copy_n(context.scratchBodies.begin() + firstEntry, entryCount, context.tree.bodies.begin() + firstEntry);

    node.isLeaf = false;
    for (unsigned octant = 0; octant < 8U; ++octant) {
        if (octantCounts[octant] == 0U) {
            continue;
        }
        const auto child = buildNode(context, octantStarts[octant], octantCounts[octant],
                                     childBoxCenter(boxCenterMeters, childHalfExtentMeters, octant),
                                     childHalfExtentMeters, depth + 1U);
        if (!child) {
            return std::unexpected(child.error());
        }
        node.children[octant] = *child;
    }
    context.tree.nodes[nodeIndex] = node;
    return nodeIndex;
}
} // namespace

std::expected<BarnesHutTree, std::string> buildBarnesHutTree(std::span<const world::Vector3Double> centroidsMeters,
                                                             std::span<const double> massesKilograms,
                                                             std::span<const double> equivalentRadiiMeters) {
    BarnesHutTree tree;
    const std::size_t count = centroidsMeters.size();
    if (count == 0) {
        return tree;
    }

    world::Vector3Double minimumMeters = centroidsMeters.front();
    world::Vector3Double maximumMeters = centroidsMeters.front();
    tree.bodies.reserve(count);
    for (std::size_t index = 0; index < count; ++index) {
        const auto& centroidMeters = centroidsMeters[index];
        minimumMeters.coordinateX = std::min(minimumMeters.coordinateX, centroidMeters.coordinateX);
        minimumMeters.coordinateY = std::min(minimumMeters.coordinateY, centroidMeters.coordinateY);
        minimumMeters.coordinateZ = std::min(minimumMeters.coordinateZ, centroidMeters.coordinateZ);
        maximumMeters.coordinateX = std::max(maximumMeters.coordinateX, centroidMeters.coordinateX);
        maximumMeters.coordinateY = std::max(maximumMeters.coordinateY, centroidMeters.coordinateY);
        maximumMeters.coordinateZ = std::max(maximumMeters.coordinateZ, centroidMeters.coordinateZ);
        tree.bodies.push_back(BarnesHutBody{centroidMeters, massesKilograms[index], equivalentRadiiMeters[index],
                                            static_cast<std::uint32_t>(index)});
    }

    const world::Vector3Double rootCenterMeters{std::midpoint(minimumMeters.coordinateX, maximumMeters.coordinateX),
                                                std::midpoint(minimumMeters.coordinateY, maximumMeters.coordinateY),
                                                std::midpoint(minimumMeters.coordinateZ, maximumMeters.coordinateZ)};
    const double rootHalfExtentMeters = std::max({0.5 * maximumMeters.coordinateX - 0.5 * minimumMeters.coordinateX,
                                                  0.5 * maximumMeters.coordinateY - 0.5 * minimumMeters.coordinateY,
                                                  0.5 * maximumMeters.coordinateZ - 0.5 * minimumMeters.coordinateZ});
    if (!world::finitePosition(rootCenterMeters) || !std::isfinite(rootHalfExtentMeters)) {
        return std::unexpected("non-finite Barnes-Hut root bounds in meters");
    }

    tree.nodes.reserve(count / 2 + 16);
    std::vector<BarnesHutBody> scratchBodies(count);
    TreeBuilderContext context{tree, scratchBodies};
    const auto root =
        buildNode(context, 0U, static_cast<std::uint32_t>(count), rootCenterMeters, rootHalfExtentMeters, 0U);
    if (!root) {
        return std::unexpected(root.error());
    }
    return tree;
}
} // namespace derivean::simulation::gravity
