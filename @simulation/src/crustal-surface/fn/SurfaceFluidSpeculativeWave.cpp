// Cohesive spatial-clustered speculative parallel wave scheduler (~500 lines): groups a wide chronological
// batch of surface-fluid injections into spatially separated clusters via geodesic proximity Union-Find,
// evaluates all clusters concurrently in LPT order inside compact per-worker L1 workspaces, and commits
// the maximal conflict-free causally closed chronological prefix with 100% bit-exact sequential equivalence.
#include "crustal-surface/fn/SurfaceFluidSpeculativeWave.hpp"

#include "crustal-surface/fn/SurfaceFluidSpeculativeRunner.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mutex>
#include <numeric>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

struct InjectionCluster {
    std::vector<std::size_t> injectionIndices;
    std::vector<std::size_t> batchSlots;
    std::size_t minimumBatchSlot = 0U;
    std::size_t maximumBatchSlot = 0U;
    double totalVolumeCubicMeters = 0.0;
};

[[nodiscard]] bool footprintConflictsWithCommittedWave(const SurfaceFluidTransportGeometry& geometry,
                                                       std::span<const std::uint32_t> localToGlobalCells,
                                                       std::span<const std::uint32_t> dirtyCellStamp,
                                                       std::uint32_t currentWaveStamp) noexcept {
    for (const std::uint32_t globalCell : localToGlobalCells) {
        if (dirtyCellStamp[globalCell] == currentWaveStamp) {
            return true;
        }
        const std::uint8_t neighborCount = geometry.neighborCounts[globalCell];
        const std::size_t baseSlot = static_cast<std::size_t>(globalCell) * maximumSurfaceFluidNeighborSlots;
        for (std::uint8_t edgeSlot = 0U; edgeSlot < neighborCount; ++edgeSlot) {
            if (dirtyCellStamp[geometry.outflowNeighborEdges[baseSlot + edgeSlot].neighborCellIndex] ==
                currentWaveStamp) {
                return true;
            }
        }
    }
    return false;
}

void initializeInjectionGeometryIfNeeded(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                         std::span<const SurfaceFluidScheduledInjection> positiveInjections,
                                         SpeculativeFluidWaveScratch& waveScratchInOut) {
    if (waveScratchInOut.injectionCenterDirections.size() == positiveInjections.size()) {
        return;
    }
    waveScratchInOut.injectionCenterDirections.resize(positiveInjections.size());
    waveScratchInOut.injectionSourceRadiusRadians.assign(positiveInjections.size(), 0.0);
    for (std::size_t index = 0U; index < positiveInjections.size(); ++index) {
        const auto* distribution = positiveInjections[index].distribution;
        if (distribution == nullptr || distribution->sourceCells.empty()) {
            waveScratchInOut.injectionCenterDirections[index] = {1.0, 0.0, 0.0};
            continue;
        }
        const core::Vector3Double center = surfaceGrid.cellDirections[distribution->sourceCells.front()];
        waveScratchInOut.injectionCenterDirections[index] = center;
        double maximumRadius = 0.0;
        for (const std::uint32_t cellIndex : distribution->sourceCells) {
            const double dotProduct =
                std::clamp(core::computeDotProduct(center, surfaceGrid.cellDirections[cellIndex]), -1.0, 1.0);
            maximumRadius = std::max(maximumRadius, std::acos(dotProduct));
        }
        waveScratchInOut.injectionSourceRadiusRadians[index] = maximumRadius;
    }
}

[[nodiscard]] std::size_t findRoot(std::vector<std::size_t>& parents, std::size_t index) noexcept {
    while (parents[index] != index) {
        parents[index] = parents[parents[index]];
        index = parents[index];
    }
    return index;
}

[[nodiscard]] bool areExpectedMobileSourceCellsConnected(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                         double radiusSquaredSquareMeters,
                                                         const SurfaceFluidScheduledInjection& injection,
                                                         double exposedCrustFraction,
                                                         const SurfaceFluidTransportGeometry& geometry,
                                                         const SurfaceFluidTransportWorkspace& workspace,
                                                         std::span<const double> retiredRemainingTimeSeconds) {
    if (injection.distribution == nullptr || !(injection.emergingFluidVolumeCubicMeters > 0.0)) {
        return true;
    }
    const auto& distribution = *injection.distribution;
    if (distribution.sourceCells.size() <= 1U) {
        return true;
    }
    std::array<std::uint32_t, 64U> stackMobileCells{};
    std::vector<std::uint32_t> overflowMobileCells;
    std::uint32_t* mobileCells = stackMobileCells.data();
    std::size_t mobileCount = 0U;

    const double targetRemaining = injection.spreadDurationSeconds;
    for (std::size_t slot = 0U; slot < distribution.sourceCells.size(); ++slot) {
        const std::uint32_t cell = distribution.sourceCells[slot];
        const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cell];
        if (!(cellArea > 0.0)) {
            continue;
        }
        const double addedThickness =
            (injection.emergingFluidVolumeCubicMeters * distribution.sourceWeights[slot]) / cellArea;
        if (!(addedThickness > 0.0)) {
            continue;
        }
        const double existingThickness = workspace.thicknessMeters[cell];
        const double combinedThickness = existingThickness + addedThickness;
        if (!(combinedThickness > 1.0e-6)) {
            continue;
        }
        double temperature = injection.sourceTemperatureKelvin;
        double lockupTemperature = injection.rheology.lockupTemperatureKelvin;
        if (existingThickness > 0.0) {
            double existingTemp = workspace.temperatureKelvin[cell];
            const double retiredRemaining = retiredRemainingTimeSeconds[cell];
            if (retiredRemaining > targetRemaining) {
                const auto& existingRheology = workspace.cellRheology[cell];
                existingTemp = coolSurfaceFluidRadiatively(
                    existingTemp, geometry.ambientSkinTemperatureKelvin[cell], existingThickness,
                    existingRheology.fluidDensityKilogramsPerCubicMeter,
                    existingRheology.effectiveHeatCapacityJoulesPerKilogramKelvin, existingRheology.thermalEmissivity,
                    exposedCrustFraction, retiredRemaining - targetRemaining);
            }
            temperature = (existingThickness * existingTemp + addedThickness * injection.sourceTemperatureKelvin) /
                          combinedThickness;
            const auto& existingRheology = workspace.cellRheology[cell];
            if (!surfaceFluidRheologyPrimaryFieldsEqual(existingRheology, injection.rheology)) {
                SurfaceFluidRheologyParameters blended = existingRheology;
                WeightedSurfaceFluidRheologyAccumulator added{};
                accumulateWeightedSurfaceFluidRheology(added, injection.rheology, addedThickness);
                blendSurfaceFluidCellRheology(blended, existingThickness, added, combinedThickness);
                lockupTemperature = blended.lockupTemperatureKelvin;
            } else {
                lockupTemperature = existingRheology.lockupTemperatureKelvin;
            }
        }
        if (temperature > lockupTemperature) {
            if (mobileCount < stackMobileCells.size() && overflowMobileCells.empty()) {
                mobileCells[mobileCount++] = cell;
            } else {
                if (overflowMobileCells.empty()) {
                    overflowMobileCells.assign(stackMobileCells.begin(), stackMobileCells.begin() + mobileCount);
                }
                overflowMobileCells.push_back(cell);
                mobileCells = overflowMobileCells.data();
                mobileCount = overflowMobileCells.size();
            }
        }
    }
    if (mobileCount <= 1U) {
        return true;
    }

    std::array<std::uint8_t, 64U> stackVisited{};
    std::vector<std::uint8_t> overflowVisited;
    std::uint8_t* visited = stackVisited.data();
    if (mobileCount > stackVisited.size()) {
        overflowVisited.assign(mobileCount, 0U);
        visited = overflowVisited.data();
    }
    std::array<std::size_t, 64U> stackQueue{};
    std::vector<std::size_t> overflowQueue;
    std::size_t* queue = stackQueue.data();
    if (mobileCount > stackQueue.size()) {
        overflowQueue.resize(mobileCount, 0U);
        queue = overflowQueue.data();
    }

    visited[0U] = 1U;
    queue[0U] = 0U;
    std::size_t queueSize = 1U;
    for (std::size_t head = 0U; head < queueSize; ++head) {
        const std::uint32_t currentCell = mobileCells[queue[head]];
        const std::uint8_t neighborCount = geometry.neighborCounts[currentCell];
        const std::size_t baseSlot = static_cast<std::size_t>(currentCell) * maximumSurfaceFluidNeighborSlots;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex;
            for (std::size_t candidate = 0U; candidate < mobileCount; ++candidate) {
                if (visited[candidate] == 0U && mobileCells[candidate] == neighbor) {
                    visited[candidate] = 1U;
                    queue[queueSize++] = candidate;
                }
            }
        }
    }
    return queueSize == mobileCount;
}

} // namespace

std::size_t advanceSpeculativeIsolatedFluidWave(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double radiusSquaredSquareMeters,
    std::span<const SurfaceFluidScheduledInjection> positiveInjections, std::size_t startCursor,
    std::size_t maximumBatchSize, std::uint32_t maximumSubsteps, double safeMaximumSpreadTimeSeconds,
    double exposedCrustFraction, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidFutureInjectionWatchlist& watchlist, std::vector<std::uint8_t>& injectionConsumedInOut,
    SurfaceFluidTransportWorkspace& workspaceInOut, SurfaceFluidSubstepScratch& scratchInOut,
    SurfaceFluidGravityCurrentOutcome& outcomeInOut, SpeculativeFluidWaveScratch& waveScratchInOut,
    core::WorkQueue* workQueue) {
    initializeInjectionGeometryIfNeeded(surfaceGrid, positiveInjections, waveScratchInOut);

    const std::size_t totalPositive = positiveInjections.size();
    const std::uint32_t cellCount = static_cast<std::uint32_t>(geometry.neighborCounts.size());
    if (waveScratchInOut.dirtyCellStamp.size() != cellCount) {
        waveScratchInOut.dirtyCellStamp.assign(cellCount, 0U);
    }

    // Build a contiguous unconsumed batch and cluster spatially close injections so nearby chronological
    // eruptions execute sequentially in one L1 workspace while distant clusters run in parallel without barriers.
    constexpr double clusterProximityBaseRadians = 0.22;
    constexpr std::size_t maximumInjectionsPerCluster = 8U;
    std::vector<std::size_t> batchIndices;
    batchIndices.reserve(maximumBatchSize);
    std::vector<std::size_t> unionParents;
    unionParents.reserve(maximumBatchSize);
    std::vector<std::size_t> unionSizes;
    unionSizes.reserve(maximumBatchSize);

    for (std::size_t index = startCursor; index < totalPositive && batchIndices.size() < maximumBatchSize; ++index) {
        if (injectionConsumedInOut[index] != 0U) {
            continue;
        }
        if (!areExpectedMobileSourceCellsConnected(surfaceGrid, radiusSquaredSquareMeters, positiveInjections[index],
                                                   exposedCrustFraction, geometry, workspaceInOut,
                                                   scratchInOut.cellRetiredRemainingTimeSeconds)) {
            break;
        }
        const std::size_t slot = batchIndices.size();
        const core::Vector3Double center = waveScratchInOut.injectionCenterDirections[index];
        const double radius = waveScratchInOut.injectionSourceRadiusRadians[index];

        std::vector<std::size_t> matchingRoots;
        std::size_t combinedSize = 1U;
        for (std::size_t earlierSlot = 0U; earlierSlot < slot; ++earlierSlot) {
            const std::size_t earlierIndex = batchIndices[earlierSlot];
            const double thresholdAngle =
                clusterProximityBaseRadians + radius + waveScratchInOut.injectionSourceRadiusRadians[earlierIndex];
            const double cosineThreshold = std::cos(std::min(thresholdAngle, 3.0));
            if (core::computeDotProduct(center, waveScratchInOut.injectionCenterDirections[earlierIndex]) >=
                cosineThreshold) {
                const std::size_t root = findRoot(unionParents, earlierSlot);
                if (std::ranges::find(matchingRoots, root) == matchingRoots.end()) {
                    matchingRoots.push_back(root);
                    combinedSize += unionSizes[root];
                }
            }
        }
        if (slot > 0U && combinedSize > maximumInjectionsPerCluster) {
            break;
        }
        batchIndices.push_back(index);
        unionParents.push_back(slot);
        unionSizes.push_back(1U);
        std::size_t mergedRoot = slot;
        for (const std::size_t root : matchingRoots) {
            const std::size_t currentRoot = findRoot(unionParents, root);
            if (currentRoot != mergedRoot) {
                unionParents[currentRoot] = mergedRoot;
                unionSizes[mergedRoot] += unionSizes[currentRoot];
            }
        }
    }
    if (batchIndices.empty()) {
        return 0U;
    }

    std::vector<std::size_t> rootToCluster(batchIndices.size(), std::numeric_limits<std::size_t>::max());
    std::vector<InjectionCluster> clusters;
    clusters.reserve(batchIndices.size());
    for (std::size_t slot = 0U; slot < batchIndices.size(); ++slot) {
        const std::size_t root = findRoot(unionParents, slot);
        std::size_t clusterId = rootToCluster[root];
        if (clusterId == std::numeric_limits<std::size_t>::max()) {
            clusterId = clusters.size();
            rootToCluster[root] = clusterId;
            clusters.push_back(InjectionCluster{.minimumBatchSlot = slot, .maximumBatchSlot = slot});
        }
        auto& cluster = clusters[clusterId];
        cluster.injectionIndices.push_back(batchIndices[slot]);
        cluster.batchSlots.push_back(slot);
        cluster.maximumBatchSlot = slot;
        cluster.totalVolumeCubicMeters += positiveInjections[batchIndices[slot]].emergingFluidVolumeCubicMeters;
    }

    if (waveScratchInOut.clusterResults.size() < clusters.size()) {
        waveScratchInOut.clusterResults.resize(clusters.size());
    }
    std::vector<std::size_t> executionOrder(clusters.size());
    std::iota(executionOrder.begin(), executionOrder.end(), 0U);
    std::ranges::sort(executionOrder, [&](std::size_t leftId, std::size_t rightId) noexcept {
        if (clusters[leftId].totalVolumeCubicMeters != clusters[rightId].totalVolumeCubicMeters) {
            return clusters[leftId].totalVolumeCubicMeters > clusters[rightId].totalVolumeCubicMeters;
        }
        return leftId < rightId;
    });

    const std::size_t workerScratchCount = workQueue != nullptr ? workQueue->threadCount() : 1U;
    if (waveScratchInOut.workerExecutionScratches.size() < workerScratchCount) {
        waveScratchInOut.workerExecutionScratches.resize(workerScratchCount);
    }
    std::vector<std::size_t> freeScratchIndices(workerScratchCount);
    std::iota(freeScratchIndices.begin(), freeScratchIndices.end(), 0U);
    std::mutex scratchPoolMutex;

    const auto dispatchClusterEvaluations = [&](std::span<const std::size_t> clusterIds) {
        const auto runSingleCluster = [&](std::size_t taskIndex) {
            const std::size_t clusterId = clusterIds[taskIndex];
            std::size_t scratchIndex = 0U;
            if (workerScratchCount > 1U) {
                const std::lock_guard lock{scratchPoolMutex};
                scratchIndex = freeScratchIndices.back();
                freeScratchIndices.pop_back();
            }
            runClusteredSpeculativeInjections(
                clusters[clusterId].injectionIndices, startCursor, surfaceGrid, radiusSquaredSquareMeters,
                positiveInjections, maximumSubsteps, safeMaximumSpreadTimeSeconds, exposedCrustFraction, geometry,
                watchlist, injectionConsumedInOut, workspaceInOut, scratchInOut.cellRetiredRemainingTimeSeconds,
                waveScratchInOut.workerExecutionScratches[scratchIndex], waveScratchInOut.clusterResults[clusterId]);
            if (workerScratchCount > 1U) {
                const std::lock_guard lock{scratchPoolMutex};
                freeScratchIndices.push_back(scratchIndex);
            }
        };
        if (workQueue != nullptr && clusterIds.size() >= 2U) {
            workQueue->runBatch(clusterIds.size(), runSingleCluster);
        } else {
            for (std::size_t taskIndex = 0U; taskIndex < clusterIds.size(); ++taskIndex) {
                runSingleCluster(taskIndex);
            }
        }
    };

    dispatchClusterEvaluations(executionOrder);

    // Phase 1: check clusters in ascending minimumBatchSlot order for aborts and inter-cluster 1-ring conflicts.
    const auto validateClusterPrefix = [&](std::size_t upperLimit) -> std::size_t {
        const std::uint32_t checkStamp = ++waveScratchInOut.waveStampCounter;
        std::size_t limit = upperLimit;
        bool stampedAny = false;
        for (std::size_t clusterId = 0U; clusterId < clusters.size(); ++clusterId) {
            if (clusters[clusterId].minimumBatchSlot >= limit) {
                break;
            }
            const auto& result = waveScratchInOut.clusterResults[clusterId];
            if (result.aborted) {
                const std::size_t abortSlot = (result.abortedAtClusterStep < clusters[clusterId].batchSlots.size())
                                                  ? clusters[clusterId].batchSlots[result.abortedAtClusterStep]
                                                  : clusters[clusterId].minimumBatchSlot;
                limit = std::min(limit, abortSlot);
                break;
            }
            if (stampedAny && footprintConflictsWithCommittedWave(geometry, result.localToGlobalCells,
                                                                  waveScratchInOut.dirtyCellStamp, checkStamp)) {
                limit = clusters[clusterId].minimumBatchSlot;
                break;
            }
            for (const std::uint32_t globalCell : result.localToGlobalCells) {
                waveScratchInOut.dirtyCellStamp[globalCell] = checkStamp;
            }
            stampedAny = true;
        }
        return limit;
    };

    std::size_t commitLimit = validateClusterPrefix(batchIndices.size());

    // If an abort/conflict occurred mid-batch, truncate and re-evaluate ONLY the few straddling clusters
    // so the entire clean prefix [0, commitLimit) still commits in this wave without wasting the batch.
    if (commitLimit > 0U && commitLimit < batchIndices.size()) {
        std::vector<std::size_t> straddlingClusters;
        for (std::size_t clusterId = 0U; clusterId < clusters.size(); ++clusterId) {
            if (clusters[clusterId].minimumBatchSlot >= commitLimit) {
                break;
            }
            if (clusters[clusterId].maximumBatchSlot >= commitLimit) {
                auto& cluster = clusters[clusterId];
                std::size_t keepCount = 0U;
                while (keepCount < cluster.batchSlots.size() && cluster.batchSlots[keepCount] < commitLimit) {
                    ++keepCount;
                }
                cluster.injectionIndices.resize(keepCount);
                cluster.batchSlots.resize(keepCount);
                cluster.maximumBatchSlot = cluster.batchSlots.back();
                straddlingClusters.push_back(clusterId);
            }
        }
        if (!straddlingClusters.empty()) {
            dispatchClusterEvaluations(straddlingClusters);
            commitLimit = validateClusterPrefix(commitLimit);
        }
    }

    // Phase 2: enforce unsplit clusters and exact causal closure before next uncommitted injection.
    bool changed = true;
    while (changed && commitLimit > 0U) {
        changed = false;
        for (std::size_t clusterId = 0U; clusterId < clusters.size(); ++clusterId) {
            if (clusters[clusterId].minimumBatchSlot >= commitLimit) {
                break;
            }
            if (clusters[clusterId].maximumBatchSlot >= commitLimit) {
                commitLimit = clusters[clusterId].minimumBatchSlot;
                changed = true;
                break;
            }
        }
        if (changed || commitLimit == 0U) {
            continue;
        }
        std::size_t nextUncommitted = totalPositive;
        if (commitLimit < batchIndices.size()) {
            nextUncommitted = batchIndices[commitLimit];
        } else {
            nextUncommitted = batchIndices[commitLimit - 1U] + 1U;
            while (nextUncommitted < totalPositive && injectionConsumedInOut[nextUncommitted] != 0U) {
                ++nextUncommitted;
            }
        }
        if (nextUncommitted < totalPositive) {
            const double nextRemaining = positiveInjections[nextUncommitted].spreadDurationSeconds;
            for (std::size_t clusterId = 0U; clusterId < clusters.size(); ++clusterId) {
                if (clusters[clusterId].minimumBatchSlot >= commitLimit) {
                    break;
                }
                const double earliestFinish =
                    waveScratchInOut.clusterResults[clusterId].minimumFinalRemainingTimeSeconds;
                if (!(earliestFinish > nextRemaining) ||
                    surfaceFluidRemainingTimesEqual(earliestFinish, nextRemaining)) {
                    commitLimit = clusters[clusterId].minimumBatchSlot;
                    changed = true;
                    break;
                }
            }
        }
    }

    if (commitLimit == 0U) {
        return 0U;
    }

    // Phase 3: commit every cluster completely contained in [0, commitLimit).
    const std::size_t globalSpeciesCount = workspaceInOut.activeSpeciesCount;
    std::vector<SpeculativeUnfinishedRetirement> allUnfinishedRetirements;
    for (std::size_t clusterId = 0U; clusterId < clusters.size(); ++clusterId) {
        if (clusters[clusterId].minimumBatchSlot >= commitLimit) {
            break;
        }
        for (const std::size_t injectionIndex : clusters[clusterId].injectionIndices) {
            injectionConsumedInOut[injectionIndex] = 1U;
        }
        const auto& result = waveScratchInOut.clusterResults[clusterId];
        const std::size_t localSpeciesCount = result.localActiveSpeciesSlots.size();
        for (std::size_t localIndex = 0U; localIndex < result.localToGlobalCells.size(); ++localIndex) {
            const std::uint32_t globalCell = result.localToGlobalCells[localIndex];
            workspaceInOut.thicknessMeters[globalCell] = result.thicknessMeters[localIndex];
            workspaceInOut.freeSurfaceMeters[globalCell] = result.freeSurfaceMeters[localIndex];
            workspaceInOut.temperatureKelvin[globalCell] = result.temperatureKelvin[localIndex];
            workspaceInOut.sourceTemperatureKelvin[globalCell] = result.sourceTemperatureKelvin[localIndex];
            workspaceInOut.cellRheology[globalCell] = result.cellRheology[localIndex];
            double* targetSpecies = workspaceInOut.speciesThicknessMeters.data() +
                                    static_cast<std::size_t>(globalCell) * globalSpeciesCount;
            const double* sourceSpecies = result.localSpeciesThicknessMeters.data() + localIndex * localSpeciesCount;
            for (std::size_t localSlot = 0U; localSlot < localSpeciesCount; ++localSlot) {
                targetSpecies[result.localActiveSpeciesSlots[localSlot]] = sourceSpecies[localSlot];
            }
            if (result.thicknessMeters[localIndex] > 0.0) {
                workspaceInOut.isActive[globalCell] = 1U;
            }
            workspaceInOut.isPendingMobile[globalCell] = result.isPendingMobile[localIndex];
            workspaceInOut.pendingRemainingTimeSeconds[globalCell] = result.pendingRemainingTimeSeconds[localIndex];
            scratchInOut.isMobile[globalCell] = 0U;
            scratchInOut.cellOwnerComponent[globalCell] = -1;
            scratchInOut.cellRetiredRemainingTimeSeconds[globalCell] = result.retiredRemainingTimeSeconds[localIndex];
        }
        outcomeInOut.elapsedSpreadSeconds =
            std::max(outcomeInOut.elapsedSpreadSeconds, result.maximumElapsedSpreadSeconds);
        allUnfinishedRetirements.insert(allUnfinishedRetirements.end(), result.unfinishedRetirements.begin(),
                                        result.unfinishedRetirements.end());
    }

    if (allUnfinishedRetirements.size() > 1U) {
        std::ranges::sort(allUnfinishedRetirements, [](const SpeculativeUnfinishedRetirement& left,
                                                       const SpeculativeUnfinishedRetirement& right) noexcept {
            if (!surfaceFluidRemainingTimesEqual(left.unfinishedRemainingTimeSeconds,
                                                 right.unfinishedRemainingTimeSeconds)) {
                return left.unfinishedRemainingTimeSeconds > right.unfinishedRemainingTimeSeconds;
            }
            return left.firstUnfinishedMobileGlobalCell < right.firstUnfinishedMobileGlobalCell;
        });
    }
    for (const auto& retirement : allUnfinishedRetirements) {
        outcomeInOut.unfinishedMobileFluidVolumeCubicMeters += retirement.unfinishedVolumeCubicMeters;
        outcomeInOut.unfinishedSpreadDurationSeconds =
            std::max(outcomeInOut.unfinishedSpreadDurationSeconds, retirement.unfinishedRemainingTimeSeconds);
        ++outcomeInOut.unfinishedFluidComponentCount;
    }

    return commitLimit;
}

} // namespace derivean::simulation::crustalSurface
