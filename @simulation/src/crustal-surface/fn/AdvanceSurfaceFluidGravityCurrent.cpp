// Cohesive event-driven L_surface gravity-current scheduler (486 lines): seeds persisted pending mobile cells,
// orchestrates per-component countdown timestamps, spatial-clustered speculative waves, and dynamic edge merging.
#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"

#include "crustal-surface/fn/SurfaceFluidComponentTracker.hpp"
#include "crustal-surface/fn/SurfaceFluidSpeculativeWave.hpp"
#include "crustal-surface/fn/SurfaceFluidSubstepExecution.hpp"
#include "crustal-surface/fn/SurfaceFluidTransportGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

void collectActiveCellsSorted(std::span<const std::uint8_t> isActive, std::vector<std::uint32_t>& activeCellsOut) {
    activeCellsOut.clear();
    const std::uint32_t cellCount = static_cast<std::uint32_t>(isActive.size());
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (isActive[cellIndex] != 0U) {
            activeCellsOut.push_back(cellIndex);
        }
    }
}

[[nodiscard]] std::uint32_t selectEarliestActiveComponent(std::span<const SurfaceFluidActiveComponent> components) {
    std::uint32_t bestComponentIndex = static_cast<std::uint32_t>(components.size());
    for (std::uint32_t index = 0U; index < components.size(); ++index) {
        const auto& candidate = components[index];
        if (!candidate.active) {
            continue;
        }
        if (bestComponentIndex == components.size()) {
            bestComponentIndex = index;
            continue;
        }
        const auto& currentBest = components[bestComponentIndex];
        if (candidate.remainingTimeSeconds > currentBest.remainingTimeSeconds &&
            !surfaceFluidRemainingTimesEqual(candidate.remainingTimeSeconds, currentBest.remainingTimeSeconds)) {
            bestComponentIndex = index;
        } else if (surfaceFluidRemainingTimesEqual(candidate.remainingTimeSeconds, currentBest.remainingTimeSeconds)) {
            const std::uint32_t candidateKey = candidate.mobileCells.empty() ? 0U : candidate.mobileCells.front();
            const std::uint32_t bestKey = currentBest.mobileCells.empty() ? 0U : currentBest.mobileCells.front();
            if (candidateKey < bestKey) {
                bestComponentIndex = index;
            }
        }
    }
    return bestComponentIndex;
}

} // namespace

SurfaceFluidGravityCurrentOutcome advanceSurfaceFluidGravityCurrent(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
    double radiusSquaredSquareMeters, std::span<const SurfaceFluidScheduledInjection> injections,
    std::span<const double> surfaceGravityMetersPerSecondSquared, double maximumSpreadTimeSeconds,
    const CrustalSurfaceConfiguration& configuration, const CrustalSurfaceState& preCommitState,
    SurfaceFluidTransportWorkspace& workspace, core::WorkQueue* workQueue) {
    SurfaceFluidGravityCurrentOutcome outcome{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::size_t activeSpeciesCount = workspace.activeSpeciesCount;
    const double safeMaximumSpreadTimeSeconds = std::max(maximumSpreadTimeSeconds, 0.0);
    const std::uint32_t maximumSubsteps =
        std::max<std::uint32_t>(configuration.maximumSurfaceFluidTransportSubsteps, 1U);

    if (!(safeMaximumSpreadTimeSeconds > 0.0) ||
        (injections.empty() && preCommitState.pendingMobileSurfaceFluid.cells.empty())) {
        std::vector<std::uint8_t> unusedMobile;
        std::vector<std::uint32_t> unusedMobileCells;
        std::size_t unusedMobileCount = 0U;
        double unusedMaximumThickness = 0.0;
        for (const auto& injection : injections) {
            injectScheduledSurfaceFluidSource(surfaceGrid, radiusSquaredSquareMeters, {}, injection, workspace,
                                              unusedMobile, unusedMobileCells, unusedMobileCount,
                                              unusedMaximumThickness, false);
        }
        collectActiveCellsSorted(workspace.isActive, workspace.activeCells);
        return outcome;
    }

    std::vector<SurfaceFluidScheduledInjection> positiveInjections;
    std::vector<const SurfaceFluidScheduledInjection*> zeroDurationInjections;
    positiveInjections.reserve(injections.size());
    for (const auto& injection : injections) {
        const double spreadDuration = (injection.spreadDurationSeconds > 0.0)
                                          ? injection.spreadDurationSeconds
                                          : std::max(0.0, safeMaximumSpreadTimeSeconds - injection.injectTimeSeconds);
        if (spreadDuration > 0.0) {
            SurfaceFluidScheduledInjection copy = injection;
            copy.spreadDurationSeconds = spreadDuration;
            positiveInjections.push_back(copy);
        } else {
            zeroDurationInjections.push_back(&injection);
        }
    }
    std::ranges::stable_sort(positiveInjections, [](const SurfaceFluidScheduledInjection& left,
                                                    const SurfaceFluidScheduledInjection& right) noexcept {
        return left.spreadDurationSeconds > right.spreadDurationSeconds;
    });

    const SurfaceFluidTransportGeometry geometry =
        buildSurfaceFluidTransportGeometry(surfaceGrid, planetRadiusMeters, radiusSquaredSquareMeters,
                                           surfaceGravityMetersPerSecondSquared, preCommitState, workQueue);
    workspace.freeSurfaceMeters = geometry.bedElevationMeters;

    // Defer ~58 MB full-grid dense/sparse substep scratch allocation until a non-speculative substep actually executes.
    SurfaceFluidSubstepScratch scratch{
        .isMobile = std::vector<std::uint8_t>(cellCount, 0U),
        .cellOwnerComponent = std::vector<std::int32_t>(cellCount, -1),
        .cellRetiredRemainingTimeSeconds = std::vector<double>(cellCount, -1.0),
        .breadthFirstSearchStamp = std::vector<std::uint32_t>(cellCount, 0U),
    };

    const std::size_t denseThreshold = static_cast<std::size_t>(cellCount) / 4U;
    const double exposedCrustFraction = configuration.surfaceFluidRadiativeExposedCrustFraction;
    const SurfaceFluidFutureInjectionWatchlist watchlist = buildFutureInjectionWatchlist(geometry, positiveInjections);
    std::vector<std::uint8_t> injectionConsumed(positiveInjections.size(), 0U);
    std::vector<SurfaceFluidActiveComponent> components;
    std::uint32_t activeComponentCount = 0U;
    std::size_t nextPendingCursor = 0U;
    std::vector<std::uint32_t> scratchTouchedMobileCells;
    std::vector<std::uint32_t> scratchUnusedMobileList;
    SpeculativeFluidWaveScratch speculativeWaveScratch{};
    std::size_t speculativeBatchSize = 96U;
    std::size_t ceilingSpeculativeBatchSize = 24U;

    // Seed any carried-over unfinished mobile surface-fluid cells from the previous step or archive restoration
    // before entering the chronological event loop so they resume cleanly with exact species, temperature, and time.
    if (!preCommitState.pendingMobileSurfaceFluid.cells.empty()) {
        struct PendingSeedEntry {
            double remainingTimeSeconds = 0.0;
            std::uint32_t cellIndex = 0U;
        };

        const auto& pendingInventory = preCommitState.pendingMobileSurfaceFluid;
        std::vector<PendingSeedEntry> pendingSeedEntries;
        pendingSeedEntries.reserve(pendingInventory.cells.size());
        for (std::size_t slot = 0U; slot < pendingInventory.cells.size(); ++slot) {
            const auto& pendingCell = pendingInventory.cells[slot];
            if (pendingCell.cellIndex >= cellCount || !(pendingCell.thicknessMeters > 0.0) ||
                slot + 1U >= pendingInventory.speciesEntryOffsets.size()) {
                continue;
            }
            const std::uint32_t cellIndex = pendingCell.cellIndex;
            const std::uint32_t beginOffset = pendingInventory.speciesEntryOffsets[slot];
            const std::uint32_t endOffset = pendingInventory.speciesEntryOffsets[slot + 1U];
            double* cellSpecies =
                workspace.speciesThicknessMeters.data() + static_cast<std::size_t>(cellIndex) * activeSpeciesCount;
            double reconstructedThickness = 0.0;
            for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                const auto& entry = pendingInventory.speciesEntries[entryIndex];
                if (!(entry.thicknessMeters > 0.0)) {
                    continue;
                }
                const auto keyIterator = std::ranges::lower_bound(workspace.activeSpeciesKeys, entry.speciesKey);
                if (keyIterator != workspace.activeSpeciesKeys.end() && *keyIterator == entry.speciesKey) {
                    const auto activeSlot =
                        static_cast<std::size_t>(std::distance(workspace.activeSpeciesKeys.begin(), keyIterator));
                    cellSpecies[activeSlot] += entry.thicknessMeters;
                    reconstructedThickness += entry.thicknessMeters;
                }
            }
            if (!(reconstructedThickness > 0.0)) {
                continue;
            }
            SurfaceFluidRheologyParameters rheology{};
            rheology.solidusTemperatureKelvin = pendingCell.solidusTemperatureKelvin;
            rheology.liquidusTemperatureKelvin = pendingCell.liquidusTemperatureKelvin;
            rheology.lockupCrystalFraction = pendingCell.lockupCrystalFraction;
            rheology.fluidDensityKilogramsPerCubicMeter = pendingCell.fluidDensityKilogramsPerCubicMeter;
            rheology.logLiquidViscosity = pendingCell.naturalLogLiquidViscosityPascalSeconds;
            rheology.specificHeatJoulesPerKilogramKelvin = pendingCell.specificHeatCapacityJoulesPerKilogramKelvin;
            rheology.latentHeatOfFusionJoulesPerKilogram = pendingCell.latentHeatOfFusionJoulesPerKilogram;
            rheology.thermalEmissivity = pendingCell.thermalEmissivity;
            finalizeSurfaceFluidRheology(rheology);

            workspace.thicknessMeters[cellIndex] = reconstructedThickness;
            workspace.freeSurfaceMeters[cellIndex] = geometry.bedElevationMeters[cellIndex] + reconstructedThickness;
            workspace.temperatureKelvin[cellIndex] = pendingCell.temperatureKelvin;
            workspace.sourceTemperatureKelvin[cellIndex] = pendingCell.sourceTemperatureKelvin;
            workspace.cellRheology[cellIndex] = rheology;
            workspace.isActive[cellIndex] = 1U;
            workspace.isPendingMobile[cellIndex] = 0U;
            workspace.pendingRemainingTimeSeconds[cellIndex] = 0.0;

            if (reconstructedThickness > 1.0e-6 && pendingCell.temperatureKelvin > rheology.lockupTemperatureKelvin &&
                pendingCell.remainingSpreadDurationSeconds > 0.0) {
                scratch.isMobile[cellIndex] = 1U;
                pendingSeedEntries.push_back(PendingSeedEntry{
                    .remainingTimeSeconds = pendingCell.remainingSpreadDurationSeconds,
                    .cellIndex = cellIndex,
                });
            } else {
                scratch.cellRetiredRemainingTimeSeconds[cellIndex] =
                    std::max(pendingCell.remainingSpreadDurationSeconds, 0.0);
            }
        }

        if (!pendingSeedEntries.empty()) {
            std::ranges::sort(
                pendingSeedEntries, [](const PendingSeedEntry& left, const PendingSeedEntry& right) noexcept {
                    if (!surfaceFluidRemainingTimesEqual(left.remainingTimeSeconds, right.remainingTimeSeconds)) {
                        return left.remainingTimeSeconds > right.remainingTimeSeconds;
                    }
                    return left.cellIndex < right.cellIndex;
                });
            std::vector<std::uint32_t> groupCells;
            std::size_t groupBegin = 0U;
            while (groupBegin < pendingSeedEntries.size()) {
                const double groupRemainingTime = pendingSeedEntries[groupBegin].remainingTimeSeconds;
                groupCells.clear();
                std::size_t groupEnd = groupBegin;
                while (groupEnd < pendingSeedEntries.size() &&
                       surfaceFluidRemainingTimesEqual(pendingSeedEntries[groupEnd].remainingTimeSeconds,
                                                       groupRemainingTime)) {
                    groupCells.push_back(pendingSeedEntries[groupEnd].cellIndex);
                    ++groupEnd;
                }
                assignInjectedMobileCellsToComponents(
                    groupCells, groupRemainingTime, maximumSubsteps, geometry, workspace, components,
                    scratch.cellOwnerComponent, scratch.cellRetiredRemainingTimeSeconds,
                    scratch.breadthFirstSearchStamp, scratch.breadthFirstSearchStampCounter, activeComponentCount);
                groupBegin = groupEnd;
            }
        }
    }

    const auto injectSelectedIndices = [&](std::span<const std::size_t> selectedIndices, double injectRemainingTime) {
        if (selectedIndices.empty()) {
            return;
        }
        std::uint32_t denseComponentIndex = 0U;
        bool hasSingleDenseComponent = false;
        if (activeComponentCount == 1U) {
            for (std::uint32_t index = 0U; index < components.size(); ++index) {
                if (components[index].active && components[index].inDenseMode) {
                    denseComponentIndex = index;
                    hasSingleDenseComponent = true;
                    break;
                }
            }
        }
        scratchTouchedMobileCells.clear();
        for (const std::size_t injectionIndex : selectedIndices) {
            injectionConsumed[injectionIndex] = 1U;
            const auto& injection = positiveInjections[injectionIndex];
            if (injection.distribution != nullptr && !hasSingleDenseComponent) {
                for (const std::uint32_t sourceCell : injection.distribution->sourceCells) {
                    coolRetiredCellIfNeeded(sourceCell, injectRemainingTime, geometry, exposedCrustFraction, workspace,
                                            scratch.cellOwnerComponent, scratch.cellRetiredRemainingTimeSeconds);
                }
            }
            if (hasSingleDenseComponent) {
                auto& denseComponent = components[denseComponentIndex];
                injectScheduledSurfaceFluidSource(surfaceGrid, radiusSquaredSquareMeters, geometry.bedElevationMeters,
                                                  injection, workspace, scratch.isMobile, scratchUnusedMobileList,
                                                  denseComponent.denseMobileCellCount,
                                                  denseComponent.maximumMobileThicknessMeters, false);
                if (denseComponent.totalSubstepsTaken > 0U &&
                    denseComponent.totalSubstepsTaken < maximumSubsteps * 8U) {
                    denseComponent.remainingSubsteps = maximumSubsteps;
                }
            } else {
                std::size_t dummyMobileCount = 0U;
                double dummyMaximumThickness = 0.0;
                injectScheduledSurfaceFluidSource(surfaceGrid, radiusSquaredSquareMeters, geometry.bedElevationMeters,
                                                  injection, workspace, scratch.isMobile, scratchUnusedMobileList,
                                                  dummyMobileCount, dummyMaximumThickness, false);
                if (injection.distribution != nullptr) {
                    for (const std::uint32_t sourceCell : injection.distribution->sourceCells) {
                        if (scratch.isMobile[sourceCell] != 0U) {
                            scratchTouchedMobileCells.push_back(sourceCell);
                        }
                    }
                }
            }
        }
        if (!hasSingleDenseComponent) {
            assignInjectedMobileCellsToComponents(
                scratchTouchedMobileCells, injectRemainingTime, maximumSubsteps, geometry, workspace, components,
                scratch.cellOwnerComponent, scratch.cellRetiredRemainingTimeSeconds, scratch.breadthFirstSearchStamp,
                scratch.breadthFirstSearchStampCounter, activeComponentCount);
        }
    };

    const auto injectPendingBatchAtTime = [&](double referenceRemainingTime) {
        std::vector<std::size_t> batch;
        for (std::size_t index = nextPendingCursor; index < positiveInjections.size(); ++index) {
            if (injectionConsumed[index] != 0U) {
                continue;
            }
            const double candidateRemaining = positiveInjections[index].spreadDurationSeconds;
            if (candidateRemaining > referenceRemainingTime ||
                surfaceFluidRemainingTimesEqual(candidateRemaining, referenceRemainingTime)) {
                batch.push_back(index);
            } else {
                break;
            }
        }
        injectSelectedIndices(batch, referenceRemainingTime);
    };

    while (true) {
        while (nextPendingCursor < positiveInjections.size() && injectionConsumed[nextPendingCursor] != 0U) {
            ++nextPendingCursor;
        }
        const std::uint32_t bestComponentIndex = activeComponentCount == 0U
                                                     ? static_cast<std::uint32_t>(components.size())
                                                     : selectEarliestActiveComponent(components);
        if (bestComponentIndex == components.size()) {
            if (nextPendingCursor >= positiveInjections.size()) {
                break;
            }
            const std::size_t committedWaveCount = advanceSpeculativeIsolatedFluidWave(
                surfaceGrid, radiusSquaredSquareMeters, positiveInjections, nextPendingCursor, speculativeBatchSize,
                maximumSubsteps, safeMaximumSpreadTimeSeconds, exposedCrustFraction, geometry, watchlist,
                injectionConsumed, workspace, scratch, outcome, speculativeWaveScratch, workQueue);
            if (committedWaveCount > 0U) {
                continue;
            }
            injectPendingBatchAtTime(positiveInjections[nextPendingCursor].spreadDurationSeconds);
            continue;
        }
        auto& component = components[bestComponentIndex];
        if (!component.inDenseMode && component.mobileCells.empty()) {
            component.active = false;
            if (activeComponentCount > 0U) {
                --activeComponentCount;
            }
            continue;
        }
        if (!(component.remainingTimeSeconds > 0.0) || component.remainingSubsteps == 0U) {
            const bool wasDenseMode = component.inDenseMode;
            retireFluidComponent(bestComponentIndex, geometry, workspace, components, scratch.isMobile,
                                 scratch.cellOwnerComponent, scratch.cellRetiredRemainingTimeSeconds,
                                 activeComponentCount, outcome.unfinishedMobileFluidVolumeCubicMeters,
                                 outcome.unfinishedSpreadDurationSeconds, outcome.unfinishedFluidComponentCount);
            if (wasDenseMode) {
                for (auto& donor : scratch.donorScalars) {
                    donor.totalOutflowVolumeCubicMeters = 0.0;
                }
                std::ranges::fill(scratch.outflowRates, 0.0);
            }
            continue;
        }
        if (nextPendingCursor < positiveInjections.size()) {
            const double nextInjectionRemaining = positiveInjections[nextPendingCursor].spreadDurationSeconds;
            const double bestRemaining = component.remainingTimeSeconds;
            if (nextInjectionRemaining > bestRemaining &&
                !surfaceFluidRemainingTimesEqual(nextInjectionRemaining, bestRemaining)) {
                if (!component.inDenseMode) {
                    const std::size_t committedWaveCount = advanceSpeculativeIsolatedFluidWave(
                        surfaceGrid, radiusSquaredSquareMeters, positiveInjections, nextPendingCursor,
                        ceilingSpeculativeBatchSize, maximumSubsteps, safeMaximumSpreadTimeSeconds,
                        exposedCrustFraction, geometry, watchlist, injectionConsumed, workspace, scratch, outcome,
                        speculativeWaveScratch, workQueue, bestRemaining);
                    if (committedWaveCount > 0U) {
                        if (committedWaveCount >= ceilingSpeculativeBatchSize) {
                            ceilingSpeculativeBatchSize = std::min<std::size_t>(ceilingSpeculativeBatchSize * 2U, 64U);
                        }
                        continue;
                    }
                    ceilingSpeculativeBatchSize = std::max<std::size_t>(ceilingSpeculativeBatchSize / 2U, 8U);
                }
                injectPendingBatchAtTime(nextInjectionRemaining);
                continue;
            }
            if (surfaceFluidRemainingTimesEqual(nextInjectionRemaining, bestRemaining)) {
                injectPendingBatchAtTime(nextInjectionRemaining);
                continue;
            }
        }
        if (!component.inDenseMode && activeComponentCount == 1U && component.mobileCells.size() > denseThreshold) {
            component.inDenseMode = true;
            component.denseMobileCellCount = component.mobileCells.size();
            for (const std::uint32_t cellIndex : component.mobileCells) {
                scratch.cellOwnerComponent[cellIndex] = -1;
            }
            component.mobileCells.clear();
            continue;
        }
        if (component.inDenseMode) {
            const double segmentEndRemaining = (nextPendingCursor < positiveInjections.size())
                                                   ? positiveInjections[nextPendingCursor].spreadDurationSeconds
                                                   : 0.0;
            executeDenseSurfaceFluidSubstep(bestComponentIndex, segmentEndRemaining, safeMaximumSpreadTimeSeconds,
                                            exposedCrustFraction, denseThreshold, geometry, workspace, components,
                                            scratch, activeComponentCount, outcome, workQueue);
            continue;
        }
        if (advanceSpeculativeActiveComponentsWave(positiveInjections, nextPendingCursor, safeMaximumSpreadTimeSeconds,
                                                   exposedCrustFraction, geometry, watchlist, injectionConsumed,
                                                   workspace, components, scratch, activeComponentCount, outcome,
                                                   speculativeWaveScratch, workQueue) > 0U) {
            continue;
        }

        double segmentEndRemaining = 0.0;
        std::vector<std::size_t> dueLocalInjections;
        std::uint32_t immediateMergeOther = static_cast<std::uint32_t>(components.size());
        const auto inspectWatchlistCell = [&](std::uint32_t cellIndex) {
            if (watchlist.cellOffsets.empty()) {
                return;
            }
            const std::uint32_t begin = watchlist.cellOffsets[cellIndex];
            const std::uint32_t end = watchlist.cellOffsets[cellIndex + 1U];
            for (std::uint32_t slot = begin; slot < end; ++slot) {
                const std::uint32_t injectionIndex = watchlist.injectionIndices[slot];
                if (injectionConsumed[injectionIndex] != 0U) {
                    continue;
                }
                const double candidateRemaining = positiveInjections[injectionIndex].spreadDurationSeconds;
                if (candidateRemaining > component.remainingTimeSeconds ||
                    surfaceFluidRemainingTimesEqual(candidateRemaining, component.remainingTimeSeconds)) {
                    if (std::ranges::find(dueLocalInjections, injectionIndex) == dueLocalInjections.end()) {
                        dueLocalInjections.push_back(injectionIndex);
                    }
                } else {
                    segmentEndRemaining = std::max(segmentEndRemaining, candidateRemaining);
                }
            }
        };
        for (const std::uint32_t cellIndex : component.mobileCells) {
            inspectWatchlistCell(cellIndex);
            const std::uint8_t neighborCount = geometry.neighborCounts[cellIndex];
            const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * maximumSurfaceFluidNeighborSlots;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex;
                inspectWatchlistCell(neighbor);
                const std::int32_t owner = scratch.cellOwnerComponent[neighbor];
                if (owner >= 0 && owner != static_cast<std::int32_t>(bestComponentIndex)) {
                    const auto otherIndex = static_cast<std::uint32_t>(owner);
                    if (surfaceFluidRemainingTimesEqual(components[otherIndex].remainingTimeSeconds,
                                                        component.remainingTimeSeconds)) {
                        immediateMergeOther = std::min(immediateMergeOther, otherIndex);
                    } else {
                        segmentEndRemaining =
                            std::max(segmentEndRemaining, components[otherIndex].remainingTimeSeconds);
                    }
                }
            }
        }
        if (!dueLocalInjections.empty()) {
            std::ranges::sort(dueLocalInjections);
            injectSelectedIndices(dueLocalInjections, component.remainingTimeSeconds);
            continue;
        }
        if (immediateMergeOther < components.size()) {
            mergeFluidComponents(std::min(bestComponentIndex, immediateMergeOther),
                                 std::max(bestComponentIndex, immediateMergeOther), components,
                                 scratch.cellOwnerComponent, activeComponentCount);
            continue;
        }

        executeSparseSurfaceFluidSubstep(bestComponentIndex, segmentEndRemaining, safeMaximumSpreadTimeSeconds,
                                         exposedCrustFraction, geometry, workspace, components, scratch,
                                         activeComponentCount, outcome, workQueue);
    }

    for (std::size_t index = 0U; index < positiveInjections.size(); ++index) {
        if (injectionConsumed[index] == 0U) {
            ++outcome.unspreadPositiveDurationSourceCount;
            std::size_t unusedMobileCount = 0U;
            double unusedMaximumThickness = 0.0;
            injectScheduledSurfaceFluidSource(
                surfaceGrid, radiusSquaredSquareMeters, geometry.bedElevationMeters, positiveInjections[index],
                workspace, scratch.isMobile, scratchUnusedMobileList, unusedMobileCount, unusedMaximumThickness, false);
        }
    }
    for (const SurfaceFluidScheduledInjection* zeroInjection : zeroDurationInjections) {
        std::size_t unusedMobileCount = 0U;
        double unusedMaximumThickness = 0.0;
        injectScheduledSurfaceFluidSource(surfaceGrid, radiusSquaredSquareMeters, geometry.bedElevationMeters,
                                          *zeroInjection, workspace, scratch.isMobile, scratchUnusedMobileList,
                                          unusedMobileCount, unusedMaximumThickness, false);
    }

    collectActiveCellsSorted(workspace.isActive, workspace.activeCells);
    propagatePendingCarryOverToConnectedActivePatch(geometry, scratch.cellRetiredRemainingTimeSeconds, workspace,
                                                    outcome.unfinishedMobileFluidVolumeCubicMeters);
    return outcome;
}

} // namespace derivean::simulation::crustalSurface
