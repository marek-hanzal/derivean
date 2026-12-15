#include "gravity/constant/BarnesHutParameters.hpp"
#include "gravity/fn/BarnesHutTree.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::gravity {
std::expected<GravitySample, std::string> evaluateTreeSample(const GravityField& field,
                                                             world::Vector3Double targetPositionMeters,
                                                             double targetSofteningRadiusMeters,
                                                             std::optional<std::size_t> excludedPoint) {
    static_assert(7U * barnesHutMaximumDepth + 8U <= 256U, "Traversal stack must cover maximum octree depth");
    if (field.tree.nodes.empty()) {
        return GravitySample{0.0, {0.0, 0.0, 0.0}};
    }

    constexpr double openingDistanceFactor = 2.0 / barnesHutOpeningAngle;
    world::CompensatedSum potential, accelerationX, accelerationY, accelerationZ;
    std::array<std::uint32_t, 256> nodeStack{};
    std::size_t stackSize = 0;
    nodeStack[stackSize++] = 0U;

    const auto accumulateSample = [&](const GravitySample& sample) {
        world::accumulate(potential, sample.potentialJoulesPerKilogram);
        world::accumulate(accelerationX, sample.accelerationMetersPerSecondSquared.coordinateX);
        world::accumulate(accelerationY, sample.accelerationMetersPerSecondSquared.coordinateY);
        world::accumulate(accelerationZ, sample.accelerationMetersPerSecondSquared.coordinateZ);
    };

    const auto* nodes = field.tree.nodes.data();
    const auto* bodies = field.tree.bodies.data();

    while (stackSize > 0) {
        const BarnesHutNode& node = nodes[nodeStack[--stackSize]];
        if (node.isLeaf) {
            const std::uint32_t endEntry = node.firstEntry + node.entryCount;
            for (std::uint32_t entry = node.firstEntry; entry < endEntry; ++entry) {
                const BarnesHutBody& body = bodies[entry];
                if (excludedPoint && body.sourceIndex == *excludedPoint) {
                    continue;
                }
                const double softeningRadiusMeters =
                    excludedPoint
                        ? pairwiseSofteningRadiusMeters(targetSofteningRadiusMeters, body.equivalentRadiusMeters)
                        : body.equivalentRadiusMeters;
                GravitySample sample{};
                if (!tryEvaluateSphereSample(body.centroidMeters, body.massKilograms, softeningRadiusMeters,
                                             targetPositionMeters, sample)) {
                    const auto fallback = evaluateSphereSample(body.centroidMeters, body.massKilograms,
                                                               softeningRadiusMeters, targetPositionMeters);
                    if (!fallback) {
                        return std::unexpected("gravity source " + std::to_string(body.sourceIndex) + ": " +
                                               fallback.error());
                    }
                    sample = *fallback;
                }
                accumulateSample(sample);
            }
            continue;
        }

        const double displacementX = node.centerOfMassMeters.coordinateX - targetPositionMeters.coordinateX;
        const double displacementY = node.centerOfMassMeters.coordinateY - targetPositionMeters.coordinateY;
        const double displacementZ = node.centerOfMassMeters.coordinateZ - targetPositionMeters.coordinateZ;
        const double squaredDistance =
            displacementX * displacementX + displacementY * displacementY + displacementZ * displacementZ;
        const double softeningClearanceMeters =
            node.boundingRadiusMeters + std::max(node.maximumSofteningRadiusMeters, targetSofteningRadiusMeters);
        const double minimumDistanceMeters =
            std::max(openingDistanceFactor * node.boundingRadiusMeters, softeningClearanceMeters);
        const double minimumSquaredDistance = minimumDistanceMeters * minimumDistanceMeters;

        bool acceptMonopole = false;
        if (std::isnormal(squaredDistance) && std::isfinite(minimumSquaredDistance)) {
            acceptMonopole = squaredDistance > minimumSquaredDistance;
        } else {
            const double distanceMeters = displacementDistanceMeters({displacementX, displacementY, displacementZ});
            acceptMonopole = std::isfinite(distanceMeters) && distanceMeters > minimumDistanceMeters;
        }

        if (acceptMonopole) {
            GravitySample sample{};
            if (!tryEvaluateSphereSample(node.centerOfMassMeters, node.massKilograms, 0.0, targetPositionMeters,
                                         sample)) {
                const auto fallback =
                    evaluateSphereSample(node.centerOfMassMeters, node.massKilograms, 0.0, targetPositionMeters);
                if (!fallback) {
                    return std::unexpected("gravity node: " + fallback.error());
                }
                sample = *fallback;
            }
            accumulateSample(sample);
            continue;
        }

        for (unsigned offset = 8U; offset > 0U; --offset) {
            const std::uint32_t childIndex = node.children[offset - 1U];
            if (childIndex != emptyBarnesHutChild) {
                nodeStack[stackSize++] = childIndex;
            }
        }
    }

    const GravitySample result{
        world::combined(potential),
        {world::combined(accelerationX), world::combined(accelerationY), world::combined(accelerationZ)}};
    if (!std::isfinite(result.potentialJoulesPerKilogram) ||
        !world::finitePosition(result.accelerationMetersPerSecondSquared)) {
        return std::unexpected("gravity sum exceeds the representable range");
    }
    return result;
}
} // namespace derivean::simulation::gravity
