// Cohesive Barnes (1990) target-group octree traversal with portable Google Highway SIMD evaluation (~330 lines).
// Builds one shared interaction list per localized leaf group and evaluates monopole + direct forces with Highway.
// See docs/credits.md (Barnes 1990; Google Highway).
#include "gravity/constant/BarnesHutParameters.hpp"
#include "gravity/fn/BarnesHutTree.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::gravity {
namespace {
namespace highway = hwy::HWY_NAMESPACE;

constexpr double separationSafetyFactor = 1.0 + 1.0e-9;

void buildGroupInteractionLists(const BarnesHutTree& tree, const BarnesHutNode& groupNode,
                                BarnesHutGroupScratch& scratch) {
    static_assert(7U * barnesHutMaximumDepth + 8U <= 256U, "Traversal stack must cover maximum octree depth");
    scratch.unsoftenedPositionsXMeters.clear();
    scratch.unsoftenedPositionsYMeters.clear();
    scratch.unsoftenedPositionsZMeters.clear();
    scratch.unsoftenedGravitationalParameters.clear();
    scratch.nearBodyEntries.clear();

    const BarnesHutNode* nodes = tree.nodes.data();
    const double* bodyPositionsX = tree.bodyPositionsXMeters.data();
    const double* bodyPositionsY = tree.bodyPositionsYMeters.data();
    const double* bodyPositionsZ = tree.bodyPositionsZMeters.data();
    const double* bodyParameters = tree.bodyGravitationalParameters.data();

    const double groupCenterX = groupNode.centerOfMassMeters.coordinateX;
    const double groupCenterY = groupNode.centerOfMassMeters.coordinateY;
    const double groupCenterZ = groupNode.centerOfMassMeters.coordinateZ;
    const double groupBoundingRadius = groupNode.boundingRadiusMeters;
    const double groupMaximumSoftening = groupNode.maximumSofteningRadiusMeters;

    std::array<std::uint32_t, 256> nodeStack{};
    std::size_t stackSize = 0U;
    nodeStack[stackSize++] = 0U;

    while (stackSize > 0U) {
        const BarnesHutNode& node = nodes[nodeStack[--stackSize]];
        const double displacementX = node.centerOfMassMeters.coordinateX - groupCenterX;
        const double displacementY = node.centerOfMassMeters.coordinateY - groupCenterY;
        const double displacementZ = node.centerOfMassMeters.coordinateZ - groupCenterZ;
        const double squaredDistance =
            displacementX * displacementX + displacementY * displacementY + displacementZ * displacementZ;
        const double softeningClearanceMeters =
            node.boundingRadiusMeters + std::max(node.maximumSofteningRadiusMeters, groupMaximumSoftening);

        if (node.isLeaf) {
            const double leafMinimumDistance =
                separationSafetyFactor * (groupBoundingRadius + softeningClearanceMeters);
            const double leafMinimumSquaredDistance = leafMinimumDistance * leafMinimumDistance;
            const bool strictlyUnsoftenedLeaf = std::isnormal(squaredDistance) &&
                                                std::isfinite(leafMinimumSquaredDistance) &&
                                                (squaredDistance > leafMinimumSquaredDistance);
            const std::uint32_t endEntry = node.firstEntry + node.entryCount;
            if (strictlyUnsoftenedLeaf) {
                for (std::uint32_t entry = node.firstEntry; entry < endEntry; ++entry) {
                    scratch.unsoftenedPositionsXMeters.push_back(bodyPositionsX[entry]);
                    scratch.unsoftenedPositionsYMeters.push_back(bodyPositionsY[entry]);
                    scratch.unsoftenedPositionsZMeters.push_back(bodyPositionsZ[entry]);
                    scratch.unsoftenedGravitationalParameters.push_back(bodyParameters[entry]);
                }
            } else {
                for (std::uint32_t entry = node.firstEntry; entry < endEntry; ++entry) {
                    scratch.nearBodyEntries.push_back(entry);
                }
            }
            continue;
        }

        const double minimumDistanceMeters =
            separationSafetyFactor *
            (groupBoundingRadius + std::max(node.openingDistanceMeters, softeningClearanceMeters));
        const double minimumSquaredDistance = minimumDistanceMeters * minimumDistanceMeters;

        bool acceptMonopole = false;
        if (std::isnormal(squaredDistance) && std::isfinite(minimumSquaredDistance)) {
            acceptMonopole = squaredDistance > minimumSquaredDistance;
        } else if (!std::isfinite(squaredDistance) || !std::isfinite(minimumSquaredDistance)) {
            const double distanceMeters = displacementDistanceMeters({displacementX, displacementY, displacementZ});
            acceptMonopole = std::isfinite(distanceMeters) && distanceMeters > minimumDistanceMeters;
        }

        if (acceptMonopole) {
            scratch.unsoftenedPositionsXMeters.push_back(node.centerOfMassMeters.coordinateX);
            scratch.unsoftenedPositionsYMeters.push_back(node.centerOfMassMeters.coordinateY);
            scratch.unsoftenedPositionsZMeters.push_back(node.centerOfMassMeters.coordinateZ);
            scratch.unsoftenedGravitationalParameters.push_back(node.gravitationalParameterCubicMetersPerSecondSquared);
            continue;
        }
        for (std::uint32_t childSlot = 0U; childSlot < node.childCount; ++childSlot) {
            nodeStack[stackSize++] = node.children[childSlot];
        }
    }
}

void reduceVectorToCompensatedSum(highway::Vec<highway::ScalableTag<double>> vectorValue,
                                  world::CompensatedSum& targetSum) noexcept {
    const highway::ScalableTag<double> doubleTag;
    alignas(64) std::array<double, HWY_MAX_LANES_D(highway::ScalableTag<double>)> laneValues{};
    highway::Store(vectorValue, doubleTag, laneValues.data());
    const std::size_t laneCount = highway::Lanes(doubleTag);
    for (std::size_t lane = 0U; lane < laneCount; ++lane) {
        world::accumulate(targetSum, laneValues[lane]);
    }
}

template <std::size_t TargetBlockSize>
void accumulateUnsoftenedBlockHighway(const double* sourcePositionsX, const double* sourcePositionsY,
                                      const double* sourcePositionsZ, const double* sourceParameters,
                                      std::size_t sourceCount, const double* targetPositionsX,
                                      const double* targetPositionsY, const double* targetPositionsZ,
                                      std::size_t targetBaseOffset, GravitySample* groupSamplesOut) noexcept {
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto oneVector = highway::Set(doubleTag, 1.0);
    const auto zeroVector = highway::Zero(doubleTag);
    using DoubleVector = highway::Vec<highway::ScalableTag<double>>;

    std::array<DoubleVector, TargetBlockSize> targetXVectors, targetYVectors, targetZVectors;
    std::array<DoubleVector, TargetBlockSize> potentialAccumulators, accelerationXAccumulators,
        accelerationYAccumulators, accelerationZAccumulators;

    for (std::size_t slot = 0U; slot < TargetBlockSize; ++slot) {
        const std::size_t targetOffset = targetBaseOffset + slot;
        targetXVectors[slot] = highway::Set(doubleTag, targetPositionsX[targetOffset]);
        targetYVectors[slot] = highway::Set(doubleTag, targetPositionsY[targetOffset]);
        targetZVectors[slot] = highway::Set(doubleTag, targetPositionsZ[targetOffset]);
        potentialAccumulators[slot] = zeroVector;
        accelerationXAccumulators[slot] = zeroVector;
        accelerationYAccumulators[slot] = zeroVector;
        accelerationZAccumulators[slot] = zeroVector;
    }

    std::size_t sourceIndex = 0U;
    for (; sourceIndex + laneCount <= sourceCount; sourceIndex += laneCount) {
        const auto sourceX = highway::LoadU(doubleTag, sourcePositionsX + sourceIndex);
        const auto sourceY = highway::LoadU(doubleTag, sourcePositionsY + sourceIndex);
        const auto sourceZ = highway::LoadU(doubleTag, sourcePositionsZ + sourceIndex);
        const auto sourceParameter = highway::LoadU(doubleTag, sourceParameters + sourceIndex);

        for (std::size_t slot = 0U; slot < TargetBlockSize; ++slot) {
            const auto displacementX = highway::Sub(sourceX, targetXVectors[slot]);
            const auto displacementY = highway::Sub(sourceY, targetYVectors[slot]);
            const auto displacementZ = highway::Sub(sourceZ, targetZVectors[slot]);
            const auto squaredDistance = highway::MulAdd(
                displacementX, displacementX,
                highway::MulAdd(displacementY, displacementY, highway::Mul(displacementZ, displacementZ)));
            const auto inverseDistance = highway::Div(oneVector, highway::Sqrt(squaredDistance));
            const auto potentialMagnitude = highway::Mul(sourceParameter, inverseDistance);
            const auto accelerationOverDistance =
                highway::Mul(potentialMagnitude, highway::Mul(inverseDistance, inverseDistance));
            potentialAccumulators[slot] = highway::Sub(potentialAccumulators[slot], potentialMagnitude);
            accelerationXAccumulators[slot] =
                highway::MulAdd(accelerationOverDistance, displacementX, accelerationXAccumulators[slot]);
            accelerationYAccumulators[slot] =
                highway::MulAdd(accelerationOverDistance, displacementY, accelerationYAccumulators[slot]);
            accelerationZAccumulators[slot] =
                highway::MulAdd(accelerationOverDistance, displacementZ, accelerationZAccumulators[slot]);
        }
    }

    for (std::size_t slot = 0U; slot < TargetBlockSize; ++slot) {
        const std::size_t targetOffset = targetBaseOffset + slot;
        world::CompensatedSum potentialSum, accelerationXSum, accelerationYSum, accelerationZSum;
        reduceVectorToCompensatedSum(potentialAccumulators[slot], potentialSum);
        reduceVectorToCompensatedSum(accelerationXAccumulators[slot], accelerationXSum);
        reduceVectorToCompensatedSum(accelerationYAccumulators[slot], accelerationYSum);
        reduceVectorToCompensatedSum(accelerationZAccumulators[slot], accelerationZSum);

        const double targetX = targetPositionsX[targetOffset];
        const double targetY = targetPositionsY[targetOffset];
        const double targetZ = targetPositionsZ[targetOffset];
        for (std::size_t tailIndex = sourceIndex; tailIndex < sourceCount; ++tailIndex) {
            const double displacementX = sourcePositionsX[tailIndex] - targetX;
            const double displacementY = sourcePositionsY[tailIndex] - targetY;
            const double displacementZ = sourcePositionsZ[tailIndex] - targetZ;
            const double squaredDistance =
                displacementX * displacementX + displacementY * displacementY + displacementZ * displacementZ;
            const double inverseDistance = 1.0 / std::sqrt(squaredDistance);
            const double potentialMagnitude = sourceParameters[tailIndex] * inverseDistance;
            const double accelerationOverDistance = potentialMagnitude * (inverseDistance * inverseDistance);
            world::accumulate(potentialSum, -potentialMagnitude);
            world::accumulate(accelerationXSum, accelerationOverDistance * displacementX);
            world::accumulate(accelerationYSum, accelerationOverDistance * displacementY);
            world::accumulate(accelerationZSum, accelerationOverDistance * displacementZ);
        }
        groupSamplesOut[targetOffset] = GravitySample{
            world::combined(potentialSum),
            {world::combined(accelerationXSum), world::combined(accelerationYSum), world::combined(accelerationZSum)}};
    }
}
} // namespace

std::vector<std::uint32_t> collectBarnesHutTargetGroups(const BarnesHutTree& tree,
                                                        std::uint32_t maximumGroupBodyCount) {
    std::vector<std::uint32_t> groupNodeIndices;
    if (tree.nodes.empty()) {
        return groupNodeIndices;
    }
    groupNodeIndices.reserve(tree.bodies.size() / std::max<std::uint32_t>(maximumGroupBodyCount / 2U, 1U) + 16U);
    std::array<std::uint32_t, 256> nodeStack{};
    std::size_t stackSize = 0U;
    nodeStack[stackSize++] = 0U;
    while (stackSize > 0U) {
        const std::uint32_t nodeIndex = nodeStack[--stackSize];
        const BarnesHutNode& node = tree.nodes[nodeIndex];
        if (node.isLeaf || node.entryCount <= maximumGroupBodyCount) {
            groupNodeIndices.push_back(nodeIndex);
            continue;
        }
        for (std::uint32_t childSlot = 0U; childSlot < node.childCount; ++childSlot) {
            nodeStack[stackSize++] = node.children[childSlot];
        }
    }
    return groupNodeIndices;
}

std::expected<void, std::pair<std::size_t, std::string>> evaluateBarnesHutTargetGroup(
    const GravityField& field, std::uint32_t groupNodeIndex, BarnesHutGroupScratch& scratch,
    std::span<GravitySample> groupSamplesOut) {
    const BarnesHutTree& tree = field.tree;
    const BarnesHutNode& groupNode = tree.nodes[groupNodeIndex];
    const std::uint32_t firstEntry = groupNode.firstEntry;
    const std::uint32_t targetCount = groupNode.entryCount;
    buildGroupInteractionLists(tree, groupNode, scratch);

    const double* targetPositionsX = tree.bodyPositionsXMeters.data() + firstEntry;
    const double* targetPositionsY = tree.bodyPositionsYMeters.data() + firstEntry;
    const double* targetPositionsZ = tree.bodyPositionsZMeters.data() + firstEntry;
    const double* targetRadii = tree.bodyEquivalentRadiiMeters.data() + firstEntry;
    const std::uint32_t* targetSourceIndices = tree.bodySourceIndices.data() + firstEntry;
    const std::size_t unsoftenedCount = scratch.unsoftenedPositionsXMeters.size();

    std::size_t targetOffset = 0U;
    for (; targetOffset + 4U <= targetCount; targetOffset += 4U) {
        accumulateUnsoftenedBlockHighway<4U>(
            scratch.unsoftenedPositionsXMeters.data(), scratch.unsoftenedPositionsYMeters.data(),
            scratch.unsoftenedPositionsZMeters.data(), scratch.unsoftenedGravitationalParameters.data(),
            unsoftenedCount, targetPositionsX, targetPositionsY, targetPositionsZ, targetOffset,
            groupSamplesOut.data());
    }
    for (; targetOffset < targetCount; ++targetOffset) {
        accumulateUnsoftenedBlockHighway<1U>(
            scratch.unsoftenedPositionsXMeters.data(), scratch.unsoftenedPositionsYMeters.data(),
            scratch.unsoftenedPositionsZMeters.data(), scratch.unsoftenedGravitationalParameters.data(),
            unsoftenedCount, targetPositionsX, targetPositionsY, targetPositionsZ, targetOffset,
            groupSamplesOut.data());
    }

    const double* bodyPositionsX = tree.bodyPositionsXMeters.data();
    const double* bodyPositionsY = tree.bodyPositionsYMeters.data();
    const double* bodyPositionsZ = tree.bodyPositionsZMeters.data();
    const double* bodyMasses = tree.bodyMassesKilograms.data();
    const double* bodyRadii = tree.bodyEquivalentRadiiMeters.data();
    const std::uint32_t* bodySourceIndices = tree.bodySourceIndices.data();

    for (std::uint32_t localTarget = 0U; localTarget < targetCount; ++localTarget) {
        const std::size_t sourcePointIndex = targetSourceIndices[localTarget];
        const core::Vector3Double targetPosition{targetPositionsX[localTarget], targetPositionsY[localTarget],
                                                 targetPositionsZ[localTarget]};
        const double targetSoftening = targetRadii[localTarget];
        const GravitySample& unsoftenedSample = groupSamplesOut[localTarget];
        const bool unsoftenedValid = std::isfinite(unsoftenedSample.potentialJoulesPerKilogram) &&
                                     core::finitePosition(unsoftenedSample.accelerationMetersPerSecondSquared) &&
                                     (unsoftenedCount == 0U || unsoftenedSample.potentialJoulesPerKilogram < 0.0);
        if (!unsoftenedValid) {
            const auto fallback = evaluateTreeSample(field, targetPosition, targetSoftening, sourcePointIndex);
            if (!fallback) {
                return std::unexpected(std::pair{sourcePointIndex, fallback.error()});
            }
            groupSamplesOut[localTarget] = *fallback;
            continue;
        }

        world::CompensatedSum potentialSum, accelerationXSum, accelerationYSum, accelerationZSum;
        world::accumulate(potentialSum, unsoftenedSample.potentialJoulesPerKilogram);
        world::accumulate(accelerationXSum, unsoftenedSample.accelerationMetersPerSecondSquared.coordinateX);
        world::accumulate(accelerationYSum, unsoftenedSample.accelerationMetersPerSecondSquared.coordinateY);
        world::accumulate(accelerationZSum, unsoftenedSample.accelerationMetersPerSecondSquared.coordinateZ);

        for (const std::uint32_t entry : scratch.nearBodyEntries) {
            const std::uint32_t sourceIndex = bodySourceIndices[entry];
            if (sourceIndex == sourcePointIndex) {
                continue;
            }
            const core::Vector3Double bodyCentroid{bodyPositionsX[entry], bodyPositionsY[entry], bodyPositionsZ[entry]};
            const double softeningRadiusMeters = pairwiseSofteningRadiusMeters(targetSoftening, bodyRadii[entry]);
            GravitySample sample{};
            if (!tryEvaluateSphereSample(bodyCentroid, bodyMasses[entry], softeningRadiusMeters, targetPosition,
                                         sample)) {
                const auto fallback =
                    evaluateSphereSample(bodyCentroid, bodyMasses[entry], softeningRadiusMeters, targetPosition);
                if (!fallback) {
                    return std::unexpected(std::pair{sourcePointIndex, "gravity source " + std::to_string(sourceIndex) +
                                                                           ": " + fallback.error()});
                }
                sample = *fallback;
            }
            world::accumulate(potentialSum, sample.potentialJoulesPerKilogram);
            world::accumulate(accelerationXSum, sample.accelerationMetersPerSecondSquared.coordinateX);
            world::accumulate(accelerationYSum, sample.accelerationMetersPerSecondSquared.coordinateY);
            world::accumulate(accelerationZSum, sample.accelerationMetersPerSecondSquared.coordinateZ);
        }

        const GravitySample combinedSample{
            world::combined(potentialSum),
            {world::combined(accelerationXSum), world::combined(accelerationYSum), world::combined(accelerationZSum)}};
        if (!std::isfinite(combinedSample.potentialJoulesPerKilogram) ||
            !core::finitePosition(combinedSample.accelerationMetersPerSecondSquared)) {
            return std::unexpected(
                std::pair{sourcePointIndex, std::string{"gravity sum exceeds the representable range"}});
        }
        groupSamplesOut[localTarget] = combinedSample;
    }
    return {};
}
} // namespace derivean::simulation::gravity
