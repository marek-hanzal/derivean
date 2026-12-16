// Cohesive parallel dense/sparse gravity-current substep executor (~270 lines): runs fixed-chunk outflow CFL,
// packed donor scaling, 2-ring collision synchronization, retired-cell cooling, and deterministic cell gather.
#include "crustal-surface/fn/SurfaceFluidSubstepExecution.hpp"

#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t denseCellChunkSize = 2048U;
constexpr std::size_t sparseCellChunkSize = 1024U;

template <typename Callback>
void dispatchFixedChunks(std::size_t chunkCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, callback);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            callback(chunkIndex);
        }
    }
}

void collectSparseUpdatedCells(const SurfaceFluidTransportGeometry& geometry,
                               std::span<const std::uint32_t> mobileCells,
                               const SurfaceFluidDonorScalarState* donorScalars, const double* cellSlotOutflowRates,
                               std::vector<std::uint32_t>& updatedStamp, std::uint32_t substepStampCounter,
                               std::vector<std::uint32_t>& updatedCellsOut) {
    updatedCellsOut.clear();
    for (const std::uint32_t cellIndex : mobileCells) {
        if (updatedStamp[cellIndex] != substepStampCounter) {
            updatedStamp[cellIndex] = substepStampCounter;
            updatedCellsOut.push_back(cellIndex);
        }
        if (donorScalars[cellIndex].scaledSubstepFactor > 0.0) {
            const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                if (cellSlotOutflowRates[baseSlot + slot] > 0.0) {
                    const std::uint32_t neighbor = geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex;
                    if (updatedStamp[neighbor] != substepStampCounter) {
                        updatedStamp[neighbor] = substepStampCounter;
                        updatedCellsOut.push_back(neighbor);
                    }
                }
            }
        }
    }
}

} // namespace

void resetSurfaceFluidDonorScratchForCells(std::span<const std::uint32_t> cells,
                                           std::vector<SurfaceFluidDonorScalarState>& donors,
                                           std::vector<double>& outflowRates) noexcept {
    for (const std::uint32_t cellIndex : cells) {
        donors[cellIndex].scaledSubstepFactor = 0.0;
        outflowRates[cellIndex] = 0.0;
    }
}

void executeDenseSurfaceFluidSubstep(std::uint32_t componentIndex, double segmentEndRemainingSeconds,
                                     double safeMaximumSpreadTimeSeconds, double exposedCrustFraction,
                                     std::size_t denseThreshold, const SurfaceFluidTransportGeometry& geometry,
                                     SurfaceFluidTransportWorkspace& workspace,
                                     std::vector<SurfaceFluidActiveComponent>& components,
                                     SurfaceFluidSubstepScratch& scratch, std::uint32_t& activeComponentCountInOut,
                                     SurfaceFluidGravityCurrentOutcome& outcomeInOut, core::WorkQueue* workQueue) {
    auto& component = components[componentIndex];
    const double remainingDurationSeconds = component.remainingTimeSeconds - segmentEndRemainingSeconds;
    if (!(remainingDurationSeconds > 0.0)) {
        component.remainingTimeSeconds = segmentEndRemainingSeconds;
        return;
    }

    const std::uint32_t cellCount = static_cast<std::uint32_t>(geometry.neighborCounts.size());
    const std::size_t denseChunkCount =
        (static_cast<std::size_t>(cellCount) + denseCellChunkSize - 1U) / denseCellChunkSize;
    const double significantCoolingThicknessFloor = std::max(0.05 * component.maximumMobileThicknessMeters, 0.25);
    const double minimumProgressSeconds =
        std::numeric_limits<double>::epsilon() * std::max(component.remainingTimeSeconds, 1.0);

    scratch.chunkMinimumSubsteps.assign(denseChunkCount, remainingDurationSeconds);
    dispatchFixedChunks(denseChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * denseCellChunkSize);
        const std::uint32_t endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + denseCellChunkSize, cellCount));
        scratch.chunkMinimumSubsteps[chunkIndex] =
            evaluateDenseOutflowRange(beginCell, endCell, geometry, workspace, scratch.isMobile.data(),
                                      remainingDurationSeconds, significantCoolingThicknessFloor, exposedCrustFraction,
                                      scratch.cellSlotOutflowRates.data(), scratch.outflowRates.data());
    });
    double minimumSubstepSeconds = remainingDurationSeconds;
    for (const double value : scratch.chunkMinimumSubsteps) {
        minimumSubstepSeconds = std::min(minimumSubstepSeconds, value);
    }
    if (!(minimumSubstepSeconds > 0.0)) {
        retireFluidComponent(componentIndex, geometry, workspace, components, scratch.isMobile,
                             scratch.cellOwnerComponent, scratch.cellRetiredRemainingTimeSeconds,
                             activeComponentCountInOut, outcomeInOut.unfinishedMobileFluidVolumeCubicMeters,
                             outcomeInOut.unfinishedSpreadDurationSeconds, outcomeInOut.unfinishedFluidComponentCount);
        return;
    }
    const double substepSeconds =
        std::min(remainingDurationSeconds, std::max(minimumSubstepSeconds, minimumProgressSeconds));

    dispatchFixedChunks(denseChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * denseCellChunkSize);
        const std::uint32_t endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + denseCellChunkSize, cellCount));
        computeDenseDonorScaleRange(beginCell, endCell, geometry, workspace, scratch.isMobile.data(),
                                    scratch.outflowRates.data(), substepSeconds, scratch.donorScalars.data());
    });

    scratch.chunkGatherSummaries.assign(denseChunkCount, {});
    dispatchFixedChunks(denseChunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * denseCellChunkSize);
        const std::uint32_t endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + denseCellChunkSize, cellCount));
        scratch.chunkGatherSummaries[chunkIndex] = gatherAndCoolDenseRange(
            beginCell, endCell, geometry, workspace, scratch.isMobile.data(), scratch.cellSlotOutflowRates.data(),
            scratch.donorScalars.data(), exposedCrustFraction, substepSeconds, scratch.nextBuffers,
            workspace.isActive.data());
    });

    workspace.thicknessMeters.swap(scratch.nextBuffers.thicknessMeters);
    workspace.freeSurfaceMeters.swap(scratch.nextBuffers.freeSurfaceMeters);
    workspace.temperatureKelvin.swap(scratch.nextBuffers.temperatureKelvin);
    workspace.sourceTemperatureKelvin.swap(scratch.nextBuffers.sourceTemperatureKelvin);
    workspace.cellRheology.swap(scratch.nextBuffers.cellRheology);
    workspace.speciesThicknessMeters.swap(scratch.nextBuffers.speciesThicknessMeters);
    scratch.isMobile.swap(scratch.nextBuffers.isMobile);

    component.remainingTimeSeconds = (substepSeconds >= remainingDurationSeconds)
                                         ? segmentEndRemainingSeconds
                                         : std::max(0.0, component.remainingTimeSeconds - substepSeconds);
    --component.remainingSubsteps;
    ++component.totalSubstepsTaken;
    outcomeInOut.elapsedSpreadSeconds =
        std::max(outcomeInOut.elapsedSpreadSeconds, safeMaximumSpreadTimeSeconds - component.remainingTimeSeconds);

    std::size_t nextMobileCount = 0U;
    double nextMaximumThickness = 0.0;
    for (const auto& chunkSummary : scratch.chunkGatherSummaries) {
        nextMobileCount += chunkSummary.mobileCellCount;
        nextMaximumThickness = std::max(nextMaximumThickness, chunkSummary.maximumMobileThicknessMeters);
    }
    component.denseMobileCellCount = nextMobileCount;
    component.maximumMobileThicknessMeters = nextMaximumThickness;

    if (nextMobileCount <= denseThreshold) {
        for (auto& donor : scratch.donorScalars) {
            donor.scaledSubstepFactor = 0.0;
        }
        std::ranges::fill(scratch.outflowRates, 0.0);
        component.mobileCells.clear();
        component.mobileCells.reserve(nextMobileCount);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (scratch.isMobile[cellIndex] != 0U) {
                component.mobileCells.push_back(cellIndex);
                scratch.cellOwnerComponent[cellIndex] = static_cast<std::int32_t>(componentIndex);
                scratch.cellRetiredRemainingTimeSeconds[cellIndex] = -1.0;
            } else if (workspace.isActive[cellIndex] != 0U &&
                       scratch.cellRetiredRemainingTimeSeconds[cellIndex] < 0.0) {
                scratch.cellRetiredRemainingTimeSeconds[cellIndex] = component.remainingTimeSeconds;
            }
        }
        component.inDenseMode = false;
        if (nextMobileCount == 0U) {
            component.active = false;
            if (activeComponentCountInOut > 0U) {
                --activeComponentCountInOut;
            }
        }
    }
}

void executeSparseSurfaceFluidSubstep(std::uint32_t componentIndex, double segmentEndRemainingSeconds,
                                      double safeMaximumSpreadTimeSeconds, double exposedCrustFraction,
                                      const SurfaceFluidTransportGeometry& geometry,
                                      SurfaceFluidTransportWorkspace& workspace,
                                      std::vector<SurfaceFluidActiveComponent>& components,
                                      SurfaceFluidSubstepScratch& scratch, std::uint32_t& activeComponentCountInOut,
                                      SurfaceFluidGravityCurrentOutcome& outcomeInOut, core::WorkQueue* workQueue) {
    auto& component = components[componentIndex];
    const double remainingDurationSeconds = component.remainingTimeSeconds - segmentEndRemainingSeconds;
    if (!(remainingDurationSeconds > 0.0)) {
        component.remainingTimeSeconds = segmentEndRemainingSeconds;
        return;
    }

    const std::size_t activeSpeciesCount = workspace.activeSpeciesCount;
    const double significantCoolingThicknessFloor = std::max(0.05 * component.maximumMobileThicknessMeters, 0.25);
    const double minimumProgressSeconds =
        std::numeric_limits<double>::epsilon() * std::max(component.remainingTimeSeconds, 1.0);
    const auto& mobileCells = component.mobileCells;
    const std::size_t mobileChunkCount = (mobileCells.size() + sparseCellChunkSize - 1U) / sparseCellChunkSize;

    scratch.chunkMinimumSubsteps.assign(mobileChunkCount, remainingDurationSeconds);
    dispatchFixedChunks(mobileChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
        const std::size_t begin = chunkIndex * sparseCellChunkSize;
        const std::size_t count = std::min(sparseCellChunkSize, mobileCells.size() - begin);
        scratch.chunkMinimumSubsteps[chunkIndex] = evaluateSparseOutflowRange(
            std::span<const std::uint32_t>(mobileCells.data() + begin, count), geometry, workspace,
            remainingDurationSeconds, significantCoolingThicknessFloor, exposedCrustFraction,
            scratch.cellSlotOutflowRates.data(), scratch.outflowRates.data());
    });
    double minimumSubstepSeconds = remainingDurationSeconds;
    for (const double value : scratch.chunkMinimumSubsteps) {
        minimumSubstepSeconds = std::min(minimumSubstepSeconds, value);
    }
    if (!(minimumSubstepSeconds > 0.0)) {
        resetSurfaceFluidDonorScratchForCells(mobileCells, scratch.donorScalars, scratch.outflowRates);
        retireFluidComponent(componentIndex, geometry, workspace, components, scratch.isMobile,
                             scratch.cellOwnerComponent, scratch.cellRetiredRemainingTimeSeconds,
                             activeComponentCountInOut, outcomeInOut.unfinishedMobileFluidVolumeCubicMeters,
                             outcomeInOut.unfinishedSpreadDurationSeconds, outcomeInOut.unfinishedFluidComponentCount);
        return;
    }
    double substepSeconds = std::min(remainingDurationSeconds, std::max(minimumSubstepSeconds, minimumProgressSeconds));

    dispatchFixedChunks(mobileChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
        const std::size_t begin = chunkIndex * sparseCellChunkSize;
        const std::size_t count = std::min(sparseCellChunkSize, mobileCells.size() - begin);
        computeSparseDonorScaleRange(std::span<const std::uint32_t>(mobileCells.data() + begin, count), geometry,
                                     workspace, scratch.outflowRates.data(), substepSeconds,
                                     scratch.donorScalars.data());
    });

    ++scratch.substepStampCounter;
    collectSparseUpdatedCells(geometry, mobileCells, scratch.donorScalars.data(), scratch.cellSlotOutflowRates.data(),
                              scratch.updatedStamp, scratch.substepStampCounter, scratch.updatedCells);

    // Pre-gather 2-ring collision check: synchronize or merge before writing into any cell adjacent to another
    // live component so two meeting fronts share edge fluxes cleanly at matching timestamps.
    std::uint32_t frontierMergeOther = static_cast<std::uint32_t>(components.size());
    double clampedSubstepSeconds = substepSeconds;
    for (const std::uint32_t cellIndex : scratch.updatedCells) {
        const auto checkOwner = [&](std::int32_t owner) {
            if (owner < 0 || owner == static_cast<std::int32_t>(componentIndex)) {
                return;
            }
            const auto otherIndex = static_cast<std::uint32_t>(owner);
            const double otherRemaining = components[otherIndex].remainingTimeSeconds;
            if (surfaceFluidRemainingTimesEqual(otherRemaining, component.remainingTimeSeconds)) {
                frontierMergeOther = std::min(frontierMergeOther, otherIndex);
            } else if (component.remainingTimeSeconds - clampedSubstepSeconds < otherRemaining) {
                clampedSubstepSeconds =
                    std::min(clampedSubstepSeconds,
                             std::max(component.remainingTimeSeconds - otherRemaining, minimumProgressSeconds));
                segmentEndRemainingSeconds = std::max(segmentEndRemainingSeconds, otherRemaining);
            }
        };
        checkOwner(scratch.cellOwnerComponent[cellIndex]);
        const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
        const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            checkOwner(scratch.cellOwnerComponent[geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex]);
        }
    }
    if (frontierMergeOther < components.size()) {
        resetSurfaceFluidDonorScratchForCells(mobileCells, scratch.donorScalars, scratch.outflowRates);
        mergeFluidComponents(std::min(componentIndex, frontierMergeOther), std::max(componentIndex, frontierMergeOther),
                             components, scratch.cellOwnerComponent, activeComponentCountInOut);
        return;
    }
    if (clampedSubstepSeconds < substepSeconds) {
        substepSeconds = clampedSubstepSeconds;
        dispatchFixedChunks(mobileChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * sparseCellChunkSize;
            const std::size_t count = std::min(sparseCellChunkSize, mobileCells.size() - begin);
            computeSparseDonorScaleRange(std::span<const std::uint32_t>(mobileCells.data() + begin, count), geometry,
                                         workspace, scratch.outflowRates.data(), substepSeconds,
                                         scratch.donorScalars.data());
        });
        ++scratch.substepStampCounter;
        collectSparseUpdatedCells(geometry, mobileCells, scratch.donorScalars.data(),
                                  scratch.cellSlotOutflowRates.data(), scratch.updatedStamp,
                                  scratch.substepStampCounter, scratch.updatedCells);
    }

    for (const std::uint32_t cellIndex : scratch.updatedCells) {
        coolRetiredCellIfNeeded(cellIndex, component.remainingTimeSeconds, geometry, exposedCrustFraction, workspace,
                                scratch.cellOwnerComponent, scratch.cellRetiredRemainingTimeSeconds);
    }

    const std::size_t updatedChunkCount =
        (scratch.updatedCells.size() + sparseCellChunkSize - 1U) / sparseCellChunkSize;
    scratch.chunkGatherSummaries.assign(updatedChunkCount, {});
    dispatchFixedChunks(updatedChunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t begin = chunkIndex * sparseCellChunkSize;
        const std::size_t count = std::min(sparseCellChunkSize, scratch.updatedCells.size() - begin);
        scratch.chunkGatherSummaries[chunkIndex] = gatherAndCoolSparseRange(
            std::span<const std::uint32_t>(scratch.updatedCells.data() + begin, count), geometry, workspace,
            scratch.isMobile.data(), scratch.cellSlotOutflowRates.data(), scratch.donorScalars.data(),
            exposedCrustFraction, substepSeconds, scratch.nextBuffers, workspace.isActive.data());
    });

    dispatchFixedChunks(updatedChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
        const std::size_t begin = chunkIndex * sparseCellChunkSize;
        const std::size_t end = std::min(begin + sparseCellChunkSize, scratch.updatedCells.size());
        for (std::size_t index = begin; index < end; ++index) {
            const std::uint32_t cellIndex = scratch.updatedCells[index];
            workspace.thicknessMeters[cellIndex] = scratch.nextBuffers.thicknessMeters[cellIndex];
            workspace.freeSurfaceMeters[cellIndex] = scratch.nextBuffers.freeSurfaceMeters[cellIndex];
            workspace.temperatureKelvin[cellIndex] = scratch.nextBuffers.temperatureKelvin[cellIndex];
            workspace.sourceTemperatureKelvin[cellIndex] = scratch.nextBuffers.sourceTemperatureKelvin[cellIndex];
            workspace.cellRheology[cellIndex] = scratch.nextBuffers.cellRheology[cellIndex];
            const std::size_t speciesOffset = static_cast<std::size_t>(cellIndex) * activeSpeciesCount;
            std::memcpy(workspace.speciesThicknessMeters.data() + speciesOffset,
                        scratch.nextBuffers.speciesThicknessMeters.data() + speciesOffset,
                        activeSpeciesCount * sizeof(double));
            scratch.isMobile[cellIndex] = scratch.nextBuffers.isMobile[cellIndex];
            scratch.donorScalars[cellIndex].scaledSubstepFactor = 0.0;
            scratch.outflowRates[cellIndex] = 0.0;
        }
    });

    const double nextRemaining = (substepSeconds >= component.remainingTimeSeconds - segmentEndRemainingSeconds)
                                     ? segmentEndRemainingSeconds
                                     : std::max(0.0, component.remainingTimeSeconds - substepSeconds);
    component.remainingTimeSeconds = nextRemaining;
    --component.remainingSubsteps;
    ++component.totalSubstepsTaken;
    outcomeInOut.elapsedSpreadSeconds =
        std::max(outcomeInOut.elapsedSpreadSeconds, safeMaximumSpreadTimeSeconds - nextRemaining);

    double nextMaximumThickness = 0.0;
    for (const auto& chunkSummary : scratch.chunkGatherSummaries) {
        nextMaximumThickness = std::max(nextMaximumThickness, chunkSummary.maximumMobileThicknessMeters);
    }
    component.maximumMobileThicknessMeters = nextMaximumThickness;
    component.mobileCells.clear();

    std::vector<std::uint32_t> postStepMerges;
    for (const std::uint32_t cellIndex : scratch.updatedCells) {
        if (scratch.isMobile[cellIndex] != 0U) {
            const std::int32_t previousOwner = scratch.cellOwnerComponent[cellIndex];
            if (previousOwner >= 0 && previousOwner != static_cast<std::int32_t>(componentIndex)) {
                const auto otherIndex = static_cast<std::uint32_t>(previousOwner);
                if (std::ranges::find(postStepMerges, otherIndex) == postStepMerges.end()) {
                    postStepMerges.push_back(otherIndex);
                }
            }
            scratch.cellOwnerComponent[cellIndex] = static_cast<std::int32_t>(componentIndex);
            scratch.cellRetiredRemainingTimeSeconds[cellIndex] = -1.0;
            component.mobileCells.push_back(cellIndex);
        } else if (scratch.cellOwnerComponent[cellIndex] == static_cast<std::int32_t>(componentIndex)) {
            scratch.cellOwnerComponent[cellIndex] = -1;
            scratch.cellRetiredRemainingTimeSeconds[cellIndex] = nextRemaining;
        }
    }
    std::ranges::sort(component.mobileCells);

    for (const std::uint32_t cellIndex : component.mobileCells) {
        const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
        const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::int32_t owner =
                scratch.cellOwnerComponent[geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex];
            if (owner >= 0 && owner != static_cast<std::int32_t>(componentIndex)) {
                const auto otherIndex = static_cast<std::uint32_t>(owner);
                if (surfaceFluidRemainingTimesEqual(components[otherIndex].remainingTimeSeconds, nextRemaining) &&
                    std::ranges::find(postStepMerges, otherIndex) == postStepMerges.end()) {
                    postStepMerges.push_back(otherIndex);
                }
            }
        }
    }
    if (!postStepMerges.empty()) {
        std::ranges::sort(postStepMerges);
        for (const std::uint32_t otherIndex : postStepMerges) {
            mergeFluidComponents(componentIndex, otherIndex, components, scratch.cellOwnerComponent,
                                 activeComponentCountInOut);
        }
    }
    if (components[componentIndex].mobileCells.empty()) {
        components[componentIndex].active = false;
        if (activeComponentCountInOut > 0U) {
            --activeComponentCountInOut;
        }
    }
}

} // namespace derivean::simulation::crustalSurface
