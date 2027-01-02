#pragma once

#include "column-hydrosphere/schema/ColumnHydrosphereStepSummary.hpp"
#include "column-hydrosphere/schema/DepressionMergeTree.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere::detail {

// Reusable scratch buffers for exact Barnes, Callaghan & Wickert (2021) Fill-Spill-Merge routing; every vector is
// fully overwritten before read within a single call so zero cross-step state leaks across invocations.
struct BasinFillSpillMergeWorkspace {
    std::vector<std::uint8_t> nodeIsFull;
    std::vector<std::uint8_t> nodeQueued;
    std::vector<std::uint32_t> nextUnfilledChildOffset;
    std::vector<std::uint32_t> overflowQueue;
    std::vector<double> nodeEffectiveWaterVolume;
    std::vector<world::CompensatedSum> leafVolumeSums;
    std::vector<std::uint32_t> activeOwner;
    std::vector<world::CompensatedSum> runningAreaSums;
    std::vector<world::CompensatedSum> runningRelativeMomentSums;
    std::vector<double> basinMinimumElevationMeters;
    std::vector<std::uint8_t> basinMinimumInitialized;
    std::vector<double> resolvedRelativeLevelMeters;
    std::vector<std::uint8_t> levelResolved;
    std::vector<world::CompensatedSum> rawBasinMassSums;
    std::vector<double> basinNormalizationScale;
    std::vector<double> previousWaterMassKilograms;
    std::vector<double> strandedSeaIceMeltEnergyJoules;
    std::vector<double> unshiftedLoadedElevations;
    std::vector<std::uint8_t> basinCounted;

    void borrowScratchBuffersFromPool(std::size_t minimumColumnCapacity, std::size_t minimumNodeCapacity) noexcept {
        scratchMemory::borrowPooledVector(nodeIsFull, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(nodeQueued, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(nextUnfilledChildOffset, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(overflowQueue, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(nodeEffectiveWaterVolume, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(activeOwner, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(basinMinimumElevationMeters, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(basinMinimumInitialized, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(resolvedRelativeLevelMeters, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(levelResolved, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(basinNormalizationScale, minimumNodeCapacity);
        scratchMemory::borrowPooledVector(previousWaterMassKilograms, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(strandedSeaIceMeltEnergyJoules, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(unshiftedLoadedElevations, minimumColumnCapacity);
        scratchMemory::borrowPooledVector(basinCounted, minimumNodeCapacity);
    }

    void returnScratchBuffersToPool() noexcept {
        scratchMemory::returnPooledVector(nodeIsFull);
        scratchMemory::returnPooledVector(nodeQueued);
        scratchMemory::returnPooledVector(nextUnfilledChildOffset);
        scratchMemory::returnPooledVector(overflowQueue);
        scratchMemory::returnPooledVector(nodeEffectiveWaterVolume);
        scratchMemory::returnPooledVector(activeOwner);
        scratchMemory::returnPooledVector(basinMinimumElevationMeters);
        scratchMemory::returnPooledVector(basinMinimumInitialized);
        scratchMemory::returnPooledVector(resolvedRelativeLevelMeters);
        scratchMemory::returnPooledVector(levelResolved);
        scratchMemory::returnPooledVector(basinNormalizationScale);
        scratchMemory::returnPooledVector(previousWaterMassKilograms);
        scratchMemory::returnPooledVector(strandedSeaIceMeltEnergyJoules);
        scratchMemory::returnPooledVector(unshiftedLoadedElevations);
        scratchMemory::returnPooledVector(basinCounted);
    }
};

inline void resetBasinPropagationWorkspace(BasinFillSpillMergeWorkspace& workspace, std::size_t nodeCount) {
    workspace.nodeIsFull.assign(nodeCount, 0U);
    workspace.nodeQueued.assign(nodeCount, 0U);
    workspace.nextUnfilledChildOffset.assign(nodeCount, 0U);
    workspace.overflowQueue.clear();
}

inline void resetBasinLevelSolverWorkspace(BasinFillSpillMergeWorkspace& workspace, std::size_t nodeCount) {
    workspace.runningAreaSums.assign(nodeCount, world::CompensatedSum{});
    workspace.runningRelativeMomentSums.assign(nodeCount, world::CompensatedSum{});
    workspace.basinMinimumElevationMeters.assign(nodeCount, 0.0);
    workspace.basinMinimumInitialized.assign(nodeCount, 0U);
    workspace.resolvedRelativeLevelMeters.assign(nodeCount, 0.0);
    workspace.levelResolved.assign(nodeCount, 0U);
}

[[nodiscard]] std::uint32_t findActiveBasinOwner(std::vector<std::uint32_t>& activeOwner,
                                                 std::uint32_t nodeIndex) noexcept;

[[nodiscard]] ColumnHydrosphereStepSummary commitBasinWaterLevelsAndIsostasy(
    planetColumns::PlanetColumns& columns, const DepressionMergeTree& mergeTree,
    std::vector<std::uint32_t>& activeOwner, std::span<const double> nodeEffectiveWaterVolume,
    std::span<const double> basinMinimumElevationMeters, std::span<const double> resolvedRelativeLevelMeters,
    double targetTotalWaterMass, double effectiveLoadFactor, double effectiveVolumeFactor,
    bool applyCoupledWaterLoadIsostasy, BasinFillSpillMergeWorkspace& workspace, core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnHydrosphere::detail
