#include "gravity/constant/BarnesHutParameters.hpp"
#include "gravity/fn/BarnesHutTree.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::gravity {
std::expected<GravitySample, std::string> evaluateTreeSample(const GravityField& field,
                                                             core::Vector3Double targetPositionMeters,
                                                             double targetSofteningRadiusMeters,
                                                             std::optional<std::size_t> excludedPoint) {
    static_assert(7U * barnesHutMaximumDepth + 8U <= 256U, "Traversal stack must cover maximum octree depth");
    if (field.tree.nodes.empty()) {
        return GravitySample{0.0, {0.0, 0.0, 0.0}};
    }

    world::CompensatedSum potential, accelerationX, accelerationY, accelerationZ;
    std::array<std::uint32_t, 256> nodeStack{};
    std::size_t stackSize = 0;
    nodeStack[stackSize++] = 0U;

    const auto accumulateComponents = [&](double samplePotential, double sampleAccelerationX,
                                          double sampleAccelerationY, double sampleAccelerationZ) noexcept {
        world::accumulate(potential, samplePotential);
        world::accumulate(accelerationX, sampleAccelerationX);
        world::accumulate(accelerationY, sampleAccelerationY);
        world::accumulate(accelerationZ, sampleAccelerationZ);
    };

    const auto* nodes = field.tree.nodes.data();
    const double* bodyPositionsX = field.tree.bodyPositionsXMeters.data();
    const double* bodyPositionsY = field.tree.bodyPositionsYMeters.data();
    const double* bodyPositionsZ = field.tree.bodyPositionsZMeters.data();
    const double* bodyMasses = field.tree.bodyMassesKilograms.data();
    const double* bodyGravitationalParameters = field.tree.bodyGravitationalParameters.data();
    const double* bodyRadii = field.tree.bodyEquivalentRadiiMeters.data();
    const std::uint32_t* bodySourceIndices = field.tree.bodySourceIndices.data();
    const double targetX = targetPositionMeters.coordinateX;
    const double targetY = targetPositionMeters.coordinateY;
    const double targetZ = targetPositionMeters.coordinateZ;
    const bool hasExcludedPoint = excludedPoint.has_value();
    const std::size_t excludedIndex = hasExcludedPoint ? *excludedPoint : 0U;

    constexpr std::uint32_t leafBlockCapacity = static_cast<std::uint32_t>(barnesHutLeafCapacity);
    std::array<double, leafBlockCapacity> blockDisplacementX{};
    std::array<double, leafBlockCapacity> blockDisplacementY{};
    std::array<double, leafBlockCapacity> blockDisplacementZ{};
    std::array<double, leafBlockCapacity> blockSquaredDistance{};
    std::array<double, leafBlockCapacity> blockSoftening{};
    std::array<double, leafBlockCapacity> blockPotential{};
    std::array<double, leafBlockCapacity> blockAccelerationX{};
    std::array<double, leafBlockCapacity> blockAccelerationY{};
    std::array<double, leafBlockCapacity> blockAccelerationZ{};

    while (stackSize > 0) {
        const BarnesHutNode& node = nodes[nodeStack[--stackSize]];
        if (node.isLeaf) {
            const std::uint32_t endEntry = node.firstEntry + node.entryCount;
            for (std::uint32_t blockBegin = node.firstEntry; blockBegin < endEntry; blockBegin += leafBlockCapacity) {
                const std::uint32_t blockCount = std::min(leafBlockCapacity, endEntry - blockBegin);
                bool canUseFastUnsoftenedBlock = true;
                for (std::uint32_t lane = 0U; lane < blockCount; ++lane) {
                    const std::uint32_t entry = blockBegin + lane;
                    if (hasExcludedPoint && bodySourceIndices[entry] == excludedIndex) {
                        canUseFastUnsoftenedBlock = false;
                        break;
                    }
                    const double displacementX = bodyPositionsX[entry] - targetX;
                    const double displacementY = bodyPositionsY[entry] - targetY;
                    const double displacementZ = bodyPositionsZ[entry] - targetZ;
                    const double squaredDistance =
                        displacementX * displacementX + displacementY * displacementY + displacementZ * displacementZ;
                    const double softening =
                        hasExcludedPoint ? pairwiseSofteningRadiusMeters(targetSofteningRadiusMeters, bodyRadii[entry])
                                         : bodyRadii[entry];
                    blockDisplacementX[lane] = displacementX;
                    blockDisplacementY[lane] = displacementY;
                    blockDisplacementZ[lane] = displacementZ;
                    blockSquaredDistance[lane] = squaredDistance;
                    blockSoftening[lane] = softening;
                    const double squaredSoftening = softening * softening;
                    if (!std::isnormal(squaredDistance) ||
                        (softening > 0.0 && (!std::isnormal(squaredSoftening) || squaredDistance < squaredSoftening))) {
                        canUseFastUnsoftenedBlock = false;
                        break;
                    }
                }

                if (canUseFastUnsoftenedBlock) {
                    bool allNormal = true;
                    for (std::uint32_t lane = 0U; lane < blockCount; ++lane) {
                        const std::uint32_t entry = blockBegin + lane;
                        const double inverseDistance = 1.0 / std::sqrt(blockSquaredDistance[lane]);
                        const double potentialMagnitude = bodyGravitationalParameters[entry] * inverseDistance;
                        const double accelerationMagnitude = potentialMagnitude * inverseDistance;
                        const double accelerationOverDistance = accelerationMagnitude * inverseDistance;
                        const double sampleAccelerationX = accelerationOverDistance * blockDisplacementX[lane];
                        const double sampleAccelerationY = accelerationOverDistance * blockDisplacementY[lane];
                        const double sampleAccelerationZ = accelerationOverDistance * blockDisplacementZ[lane];
                        blockPotential[lane] = -potentialMagnitude;
                        blockAccelerationX[lane] = sampleAccelerationX;
                        blockAccelerationY[lane] = sampleAccelerationY;
                        blockAccelerationZ[lane] = sampleAccelerationZ;
                        if (!std::isnormal(potentialMagnitude) || !std::isnormal(accelerationMagnitude) ||
                            !std::isnormal(accelerationOverDistance) || !std::isfinite(sampleAccelerationX) ||
                            !std::isfinite(sampleAccelerationY) || !std::isfinite(sampleAccelerationZ)) {
                            allNormal = false;
                        }
                    }
                    if (allNormal) {
                        for (std::uint32_t lane = 0U; lane < blockCount; ++lane) {
                            accumulateComponents(blockPotential[lane], blockAccelerationX[lane],
                                                 blockAccelerationY[lane], blockAccelerationZ[lane]);
                        }
                        continue;
                    }
                }

                for (std::uint32_t lane = 0U; lane < blockCount; ++lane) {
                    const std::uint32_t entry = blockBegin + lane;
                    const std::uint32_t sourceIndex = bodySourceIndices[entry];
                    if (hasExcludedPoint && sourceIndex == excludedIndex) {
                        continue;
                    }
                    const core::Vector3Double bodyCentroid{bodyPositionsX[entry], bodyPositionsY[entry],
                                                           bodyPositionsZ[entry]};
                    const double softeningRadiusMeters =
                        hasExcludedPoint ? pairwiseSofteningRadiusMeters(targetSofteningRadiusMeters, bodyRadii[entry])
                                         : bodyRadii[entry];
                    GravitySample sample{};
                    if (!tryEvaluateSphereSample(bodyCentroid, bodyMasses[entry], softeningRadiusMeters,
                                                 targetPositionMeters, sample)) {
                        const auto fallback = evaluateSphereSample(bodyCentroid, bodyMasses[entry],
                                                                   softeningRadiusMeters, targetPositionMeters);
                        if (!fallback) {
                            return std::unexpected("gravity source " + std::to_string(sourceIndex) + ": " +
                                                   fallback.error());
                        }
                        sample = *fallback;
                    }
                    accumulateComponents(sample.potentialJoulesPerKilogram,
                                         sample.accelerationMetersPerSecondSquared.coordinateX,
                                         sample.accelerationMetersPerSecondSquared.coordinateY,
                                         sample.accelerationMetersPerSecondSquared.coordinateZ);
                }
            }
            continue;
        }

        const double displacementX = node.centerOfMassMeters.coordinateX - targetX;
        const double displacementY = node.centerOfMassMeters.coordinateY - targetY;
        const double displacementZ = node.centerOfMassMeters.coordinateZ - targetZ;
        const double squaredDistance =
            displacementX * displacementX + displacementY * displacementY + displacementZ * displacementZ;
        const double softeningClearanceMeters =
            node.boundingRadiusMeters + std::max(node.maximumSofteningRadiusMeters, targetSofteningRadiusMeters);
        const double minimumDistanceMeters = std::max(node.openingDistanceMeters, softeningClearanceMeters);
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
            if (!tryEvaluateMonopoleFromDisplacement(displacementX, displacementY, displacementZ, squaredDistance,
                                                     node.gravitationalParameterCubicMetersPerSecondSquared, sample)) {
                const auto fallback =
                    evaluateSphereSample(node.centerOfMassMeters, node.massKilograms, 0.0, targetPositionMeters);
                if (!fallback) {
                    return std::unexpected("gravity node: " + fallback.error());
                }
                sample = *fallback;
            }
            accumulateComponents(sample.potentialJoulesPerKilogram,
                                 sample.accelerationMetersPerSecondSquared.coordinateX,
                                 sample.accelerationMetersPerSecondSquared.coordinateY,
                                 sample.accelerationMetersPerSecondSquared.coordinateZ);
            continue;
        }

        for (std::uint32_t childSlot = 0U; childSlot < node.childCount; ++childSlot) {
            nodeStack[stackSize++] = node.children[childSlot];
        }
    }

    const GravitySample result{
        world::combined(potential),
        {world::combined(accelerationX), world::combined(accelerationY), world::combined(accelerationZ)}};
    if (!std::isfinite(result.potentialJoulesPerKilogram) ||
        !core::finitePosition(result.accelerationMetersPerSecondSquared)) {
        return std::unexpected("gravity sum exceeds the representable range");
    }
    return result;
}
} // namespace derivean::simulation::gravity
