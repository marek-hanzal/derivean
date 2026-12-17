// Cohesive spatial-clustered speculative parallel wave scheduler (745 lines): groups a wide chronological
// batch of surface-fluid injections into spatially separated clusters via geodesic proximity Union-Find,
// evaluates all clusters concurrently in LPT order inside compact per-worker L1 workspaces, and commits
// the maximal conflict-free causally closed chronological prefix with 100% bit-exact sequential equivalence.
#include "crustal-surface/fn/SurfaceFluidSpeculativeWave.hpp"

#include "crustal-surface/fn/SurfaceFluidSpeculativeRunner.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t maximumSpeculativeActiveComponentCells = 2048U;

struct InjectionCluster {
    std::vector<std::size_t> injectionIndices;
    std::vector<std::size_t> batchSlots;
    std::size_t minimumBatchSlot = 0U;
    std::size_t maximumBatchSlot = 0U;
    double estimatedWorkScore = 0.0;
};

[[nodiscard]] bool hasAnyActiveOwnerInOneRing(const SurfaceFluidTransportGeometry& geometry,
                                              std::span<const std::uint32_t> sourceCells,
                                              std::span<const std::int32_t> cellOwnerComponent) noexcept {
    if (cellOwnerComponent.empty()) {
        return false;
    }
    for (const std::uint32_t cellIndex : sourceCells) {
        if (cellOwnerComponent[cellIndex] >= 0) {
            return true;
        }
        const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
        const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            if (cellOwnerComponent[geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex] >= 0) {
                return true;
            }
        }
    }
    return false;
}

template <typename RunTask>
void runLockFreeSpeculativePool(std::size_t taskCount, std::size_t workerScratchCount, core::WorkQueue* workQueue,
                                RunTask&& runTask) {
    if (taskCount == 0U) {
        return;
    }
    if (workQueue == nullptr || taskCount < 2U || workerScratchCount < 2U) {
        for (std::size_t taskIndex = 0U; taskIndex < taskCount; ++taskIndex) {
            runTask(taskIndex, 0U);
        }
        return;
    }
    const std::size_t workerSlots = std::min(taskCount, workerScratchCount);
    std::atomic<std::size_t> nextTaskIndex{0U};
    workQueue->runBatch(workerSlots, [&](std::size_t workerSlot) {
        for (;;) {
            const std::size_t taskIndex = nextTaskIndex.fetch_add(1U, std::memory_order_relaxed);
            if (taskIndex >= taskCount) {
                break;
            }
            runTask(taskIndex, workerSlot);
        }
    });
}

void commitSpeculativeResultCellsToWorkspace(const SpeculativeClusterResult& result,
                                             SurfaceFluidTransportWorkspace& workspaceInOut,
                                             SurfaceFluidSubstepScratch& scratchInOut,
                                             SurfaceFluidGravityCurrentOutcome& outcomeInOut,
                                             std::vector<SpeculativeUnfinishedRetirement>& allUnfinishedRetirements) {
    const std::size_t globalSpeciesCount = workspaceInOut.activeSpeciesCount;
    const std::size_t localSpeciesCount = result.localActiveSpeciesSlots.size();
    for (std::size_t localIndex = 0U; localIndex < result.localToGlobalCells.size(); ++localIndex) {
        const std::uint32_t globalCell = result.localToGlobalCells[localIndex];
        workspaceInOut.thicknessMeters[globalCell] = result.thicknessMeters[localIndex];
        workspaceInOut.freeSurfaceMeters[globalCell] = result.freeSurfaceMeters[localIndex];
        workspaceInOut.temperatureKelvin[globalCell] = result.temperatureKelvin[localIndex];
        workspaceInOut.sourceTemperatureKelvin[globalCell] = result.sourceTemperatureKelvin[localIndex];
        workspaceInOut.cellRheology[globalCell] = result.cellRheology[localIndex];
        double* targetSpecies =
            workspaceInOut.speciesThicknessMeters.data() + static_cast<std::size_t>(globalCell) * globalSpeciesCount;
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
    outcomeInOut.elapsedSpreadSeconds = std::max(outcomeInOut.elapsedSpreadSeconds, result.maximumElapsedSpreadSeconds);
    allUnfinishedRetirements.insert(allUnfinishedRetirements.end(), result.unfinishedRetirements.begin(),
                                    result.unfinishedRetirements.end());
}

void commitCanonicalUnfinishedRetirements(std::vector<SpeculativeUnfinishedRetirement>& allUnfinishedRetirements,
                                          SurfaceFluidGravityCurrentOutcome& outcomeInOut) {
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
}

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
    core::WorkQueue* workQueue, double activeComponentCeilingRemainingSeconds) {
    initializeInjectionGeometryIfNeeded(surfaceGrid, positiveInjections, waveScratchInOut);

    const std::size_t totalPositive = positiveInjections.size();
    const std::uint32_t cellCount = static_cast<std::uint32_t>(geometry.neighborCounts.size());
    if (waveScratchInOut.dirtyCellStamp.size() != cellCount) {
        waveScratchInOut.dirtyCellStamp.assign(cellCount, 0U);
    }
    const bool hasActiveComponentCeiling = activeComponentCeilingRemainingSeconds >= 0.0;
    const std::span<const std::int32_t> activeOwnerSpan =
        hasActiveComponentCeiling ? std::span<const std::int32_t>(scratchInOut.cellOwnerComponent)
                                  : std::span<const std::int32_t>{};

    // Build a contiguous unconsumed batch and cluster spatially close injections so nearby chronological
    // eruptions execute sequentially in one L1 workspace while distant clusters run in parallel without barriers.
    constexpr double clusterProximityBaseRadians = 0.22;
    constexpr std::size_t maximumInjectionsPerCluster = 4U;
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
        const auto& candidateInjection = positiveInjections[index];
        if (hasActiveComponentCeiling &&
            (!(candidateInjection.spreadDurationSeconds > activeComponentCeilingRemainingSeconds) ||
             surfaceFluidRemainingTimesEqual(candidateInjection.spreadDurationSeconds,
                                             activeComponentCeilingRemainingSeconds))) {
            break;
        }
        if (hasActiveComponentCeiling && candidateInjection.distribution != nullptr &&
            hasAnyActiveOwnerInOneRing(geometry, candidateInjection.distribution->sourceCells, activeOwnerSpan)) {
            break;
        }
        if (!areExpectedMobileSourceCellsConnected(surfaceGrid, radiusSquaredSquareMeters, candidateInjection,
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
        const std::size_t injectionIndex = batchIndices[slot];
        cluster.injectionIndices.push_back(injectionIndex);
        cluster.batchSlots.push_back(slot);
        cluster.maximumBatchSlot = slot;
        cluster.estimatedWorkScore += positiveInjections[injectionIndex].emergingFluidVolumeCubicMeters *
                                      std::max(positiveInjections[injectionIndex].spreadDurationSeconds, 1.0);
    }

    if (waveScratchInOut.clusterResults.size() < clusters.size()) {
        waveScratchInOut.clusterResults.resize(clusters.size());
    }
    std::vector<std::size_t> executionOrder(clusters.size());
    std::iota(executionOrder.begin(), executionOrder.end(), 0U);
    std::ranges::sort(executionOrder, [&](std::size_t leftId, std::size_t rightId) noexcept {
        if (clusters[leftId].estimatedWorkScore != clusters[rightId].estimatedWorkScore) {
            return clusters[leftId].estimatedWorkScore > clusters[rightId].estimatedWorkScore;
        }
        return leftId < rightId;
    });

    const std::size_t workerScratchCount = workQueue != nullptr ? workQueue->threadCount() : 1U;
    if (waveScratchInOut.workerExecutionScratches.size() < workerScratchCount) {
        waveScratchInOut.workerExecutionScratches.resize(workerScratchCount);
    }

    const auto dispatchClusterEvaluations = [&](std::span<const std::size_t> clusterIds) {
        runLockFreeSpeculativePool(
            clusterIds.size(), workerScratchCount, workQueue, [&](std::size_t taskIndex, std::size_t workerSlot) {
                const std::size_t clusterId = clusterIds[taskIndex];
                runClusteredSpeculativeInjections(
                    clusters[clusterId].injectionIndices, startCursor, surfaceGrid, radiusSquaredSquareMeters,
                    positiveInjections, maximumSubsteps, safeMaximumSpreadTimeSeconds, exposedCrustFraction, geometry,
                    watchlist, injectionConsumedInOut, workspaceInOut, scratchInOut.cellRetiredRemainingTimeSeconds,
                    activeOwnerSpan, activeComponentCeilingRemainingSeconds,
                    waveScratchInOut.workerExecutionScratches[workerSlot], waveScratchInOut.clusterResults[clusterId]);
            });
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

    // Phase 2: enforce unsplit clusters and exact causal closure before next uncommitted injection or active component.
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
        const bool hasBarrier = (nextUncommitted < totalPositive) || hasActiveComponentCeiling;
        if (hasBarrier) {
            double barrierRemaining = hasActiveComponentCeiling ? activeComponentCeilingRemainingSeconds : -1.0;
            if (nextUncommitted < totalPositive) {
                barrierRemaining =
                    std::max(barrierRemaining, positiveInjections[nextUncommitted].spreadDurationSeconds);
            }
            for (std::size_t clusterId = 0U; clusterId < clusters.size(); ++clusterId) {
                if (clusters[clusterId].minimumBatchSlot >= commitLimit) {
                    break;
                }
                const double earliestFinish =
                    waveScratchInOut.clusterResults[clusterId].minimumFinalRemainingTimeSeconds;
                if (!(earliestFinish > barrierRemaining) ||
                    surfaceFluidRemainingTimesEqual(earliestFinish, barrierRemaining)) {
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
    std::vector<SpeculativeUnfinishedRetirement> allUnfinishedRetirements;
    for (std::size_t clusterId = 0U; clusterId < clusters.size(); ++clusterId) {
        if (clusters[clusterId].minimumBatchSlot >= commitLimit) {
            break;
        }
        for (const std::size_t injectionIndex : clusters[clusterId].injectionIndices) {
            injectionConsumedInOut[injectionIndex] = 1U;
        }
        commitSpeculativeResultCellsToWorkspace(waveScratchInOut.clusterResults[clusterId], workspaceInOut,
                                                scratchInOut, outcomeInOut, allUnfinishedRetirements);
    }
    commitCanonicalUnfinishedRetirements(allUnfinishedRetirements, outcomeInOut);
    return commitLimit;
}

std::size_t advanceSpeculativeActiveComponentsWave(
    std::span<const SurfaceFluidScheduledInjection> positiveInjections, std::size_t nextPendingCursor,
    double safeMaximumSpreadTimeSeconds, double exposedCrustFraction, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidFutureInjectionWatchlist& watchlist, std::span<const std::uint8_t> injectionConsumed,
    SurfaceFluidTransportWorkspace& workspaceInOut, std::vector<SurfaceFluidActiveComponent>& componentsInOut,
    SurfaceFluidSubstepScratch& scratchInOut, std::uint32_t& activeComponentCountInOut,
    SurfaceFluidGravityCurrentOutcome& outcomeInOut, SpeculativeFluidWaveScratch& waveScratchInOut,
    core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = static_cast<std::uint32_t>(geometry.neighborCounts.size());
    if (waveScratchInOut.dirtyCellStamp.size() != cellCount) {
        waveScratchInOut.dirtyCellStamp.assign(cellCount, 0U);
    }

    double waveFloorRemaining = (nextPendingCursor < positiveInjections.size())
                                    ? positiveInjections[nextPendingCursor].spreadDurationSeconds
                                    : 0.0;
    for (std::uint32_t componentIndex = 0U; componentIndex < componentsInOut.size(); ++componentIndex) {
        const auto& component = componentsInOut[componentIndex];
        if (!component.active) {
            continue;
        }
        if (component.inDenseMode || component.speculativeBlocked ||
            component.mobileCells.size() > maximumSpeculativeActiveComponentCells) {
            waveFloorRemaining = std::max(waveFloorRemaining, component.remainingTimeSeconds);
        }
    }

    std::vector<std::uint32_t> candidateComponents;
    candidateComponents.reserve(componentsInOut.size());
    for (std::uint32_t componentIndex = 0U; componentIndex < componentsInOut.size(); ++componentIndex) {
        const auto& component = componentsInOut[componentIndex];
        if (!component.active || component.inDenseMode || component.speculativeBlocked ||
            component.mobileCells.empty() || component.mobileCells.size() > maximumSpeculativeActiveComponentCells ||
            component.remainingSubsteps == 0U || !(component.remainingTimeSeconds > waveFloorRemaining) ||
            (waveFloorRemaining > 0.0 &&
             surfaceFluidRemainingTimesEqual(component.remainingTimeSeconds, waveFloorRemaining))) {
            continue;
        }
        candidateComponents.push_back(componentIndex);
    }
    if (candidateComponents.empty()) {
        return 0U;
    }

    std::ranges::sort(candidateComponents, [&](std::uint32_t leftIndex, std::uint32_t rightIndex) noexcept {
        const auto& left = componentsInOut[leftIndex];
        const auto& right = componentsInOut[rightIndex];
        if (!surfaceFluidRemainingTimesEqual(left.remainingTimeSeconds, right.remainingTimeSeconds)) {
            return left.remainingTimeSeconds > right.remainingTimeSeconds;
        }
        return left.mobileCells.front() < right.mobileCells.front();
    });

    if (waveScratchInOut.clusterResults.size() < candidateComponents.size()) {
        waveScratchInOut.clusterResults.resize(candidateComponents.size());
    }
    std::vector<std::size_t> executionOrder(candidateComponents.size());
    std::iota(executionOrder.begin(), executionOrder.end(), 0U);
    std::ranges::sort(executionOrder, [&](std::size_t leftSlot, std::size_t rightSlot) noexcept {
        const std::size_t leftSize = componentsInOut[candidateComponents[leftSlot]].mobileCells.size();
        const std::size_t rightSize = componentsInOut[candidateComponents[rightSlot]].mobileCells.size();
        if (leftSize != rightSize) {
            return leftSize > rightSize;
        }
        return leftSlot < rightSlot;
    });

    const std::size_t workerScratchCount = workQueue != nullptr ? workQueue->threadCount() : 1U;
    if (waveScratchInOut.workerExecutionScratches.size() < workerScratchCount) {
        waveScratchInOut.workerExecutionScratches.resize(workerScratchCount);
    }

    runLockFreeSpeculativePool(
        executionOrder.size(), workerScratchCount, workQueue, [&](std::size_t taskIndex, std::size_t workerSlot) {
            const std::size_t candidateSlot = executionOrder[taskIndex];
            const std::uint32_t componentIndex = candidateComponents[candidateSlot];
            runSpeculativeExistingFluidComponent(
                componentIndex, componentsInOut[componentIndex], waveFloorRemaining, positiveInjections,
                safeMaximumSpreadTimeSeconds, exposedCrustFraction, geometry, watchlist, injectionConsumed,
                workspaceInOut, scratchInOut.cellRetiredRemainingTimeSeconds, scratchInOut.cellOwnerComponent,
                waveScratchInOut.workerExecutionScratches[workerSlot], waveScratchInOut.clusterResults[candidateSlot]);
        });

    const std::uint32_t checkStamp = ++waveScratchInOut.waveStampCounter;
    std::size_t commitLimit = candidateComponents.size();
    bool stampedAny = false;
    std::size_t firstFailureSlot = candidateComponents.size();
    for (std::size_t candidateSlot = 0U; candidateSlot < candidateComponents.size(); ++candidateSlot) {
        const auto& result = waveScratchInOut.clusterResults[candidateSlot];
        if (result.aborted) {
            componentsInOut[candidateComponents[candidateSlot]].speculativeBlocked = true;
            if (commitLimit == candidateComponents.size()) {
                commitLimit = candidateSlot;
                firstFailureSlot = candidateSlot;
            }
            continue;
        }
        if (commitLimit < candidateComponents.size()) {
            continue;
        }
        if (stampedAny && footprintConflictsWithCommittedWave(geometry, result.localToGlobalCells,
                                                              waveScratchInOut.dirtyCellStamp, checkStamp)) {
            commitLimit = candidateSlot;
            firstFailureSlot = candidateSlot;
            continue;
        }
        for (const std::uint32_t globalCell : result.localToGlobalCells) {
            waveScratchInOut.dirtyCellStamp[globalCell] = checkStamp;
        }
        stampedAny = true;
    }

    // If any candidate aborted or conflicted, enforce causal closure before its start remaining time.
    while (commitLimit > 0U && commitLimit < candidateComponents.size()) {
        const double barrierRemaining = componentsInOut[candidateComponents[commitLimit]].remainingTimeSeconds;
        bool shrunk = false;
        for (std::size_t candidateSlot = 0U; candidateSlot < commitLimit; ++candidateSlot) {
            const double earliestFinish =
                waveScratchInOut.clusterResults[candidateSlot].minimumFinalRemainingTimeSeconds;
            if (!(earliestFinish > barrierRemaining) ||
                surfaceFluidRemainingTimesEqual(earliestFinish, barrierRemaining)) {
                commitLimit = candidateSlot;
                shrunk = true;
                break;
            }
        }
        if (!shrunk) {
            break;
        }
    }

    if (commitLimit == 0U) {
        if (firstFailureSlot < candidateComponents.size()) {
            componentsInOut[candidateComponents[firstFailureSlot]].speculativeBlocked = true;
        } else {
            componentsInOut[candidateComponents[0U]].speculativeBlocked = true;
        }
        return 0U;
    }

    std::vector<SpeculativeUnfinishedRetirement> allUnfinishedRetirements;
    for (std::size_t candidateSlot = 0U; candidateSlot < commitLimit; ++candidateSlot) {
        const std::uint32_t componentIndex = candidateComponents[candidateSlot];
        auto& component = componentsInOut[componentIndex];
        const auto& result = waveScratchInOut.clusterResults[candidateSlot];
        for (const std::uint32_t oldCell : component.mobileCells) {
            scratchInOut.cellOwnerComponent[oldCell] = -1;
            scratchInOut.isMobile[oldCell] = 0U;
        }
        commitSpeculativeResultCellsToWorkspace(result, workspaceInOut, scratchInOut, outcomeInOut,
                                                allUnfinishedRetirements);
        if (result.retired) {
            component.mobileCells.clear();
            component.active = false;
            component.inDenseMode = false;
            component.denseMobileCellCount = 0U;
            if (activeComponentCountInOut > 0U) {
                --activeComponentCountInOut;
            }
        } else {
            component.remainingTimeSeconds = result.finalRemainingTimeSeconds;
            component.remainingSubsteps = result.finalRemainingSubsteps;
            component.totalSubstepsTaken = result.finalTotalSubstepsTaken;
            component.maximumMobileThicknessMeters = result.finalMaximumMobileThicknessMeters;
            component.mobileCells = result.remainingMobileGlobalCells;
            for (const std::uint32_t mobileCell : component.mobileCells) {
                scratchInOut.isMobile[mobileCell] = 1U;
                scratchInOut.cellOwnerComponent[mobileCell] = static_cast<std::int32_t>(componentIndex);
                scratchInOut.cellRetiredRemainingTimeSeconds[mobileCell] = -1.0;
            }
        }
    }
    commitCanonicalUnfinishedRetirements(allUnfinishedRetirements, outcomeInOut);
    return commitLimit;
}

} // namespace derivean::simulation::crustalSurface
