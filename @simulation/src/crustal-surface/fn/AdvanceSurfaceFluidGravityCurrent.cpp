// Cohesive event-driven L_surface gravity-current scheduler (~375 lines): orchestrates per-component countdown
// timestamps, spatial-clustered speculative parallel waves, dynamic merging on Voronoi contact, and emplacement.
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

    if (!(safeMaximumSpreadTimeSeconds > 0.0) || injections.empty()) {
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

    SurfaceFluidSubstepScratch scratch{
        .nextBuffers =
            {
                .thicknessMeters = std::vector<double>(cellCount, 0.0),
                .freeSurfaceMeters = geometry.bedElevationMeters,
                .temperatureKelvin = std::vector<double>(cellCount, 0.0),
                .sourceTemperatureKelvin = std::vector<double>(cellCount, 0.0),
                .cellRheology = std::vector<SurfaceFluidRheologyParameters>(cellCount),
                .speciesThicknessMeters =
                    std::vector<double>(static_cast<std::size_t>(cellCount) * activeSpeciesCount, 0.0),
                .isMobile = std::vector<std::uint8_t>(cellCount, 0U),
            },
        .cellSlotOutflowRates =
            std::vector<double>(static_cast<std::size_t>(cellCount) * maximumSurfaceFluidNeighborSlots, 0.0),
        .outflowRates = std::vector<double>(cellCount, 0.0),
        .donorScalars = std::vector<SurfaceFluidDonorScalarState>(cellCount),
        .isMobile = std::vector<std::uint8_t>(cellCount, 0U),
        .cellOwnerComponent = std::vector<std::int32_t>(cellCount, -1),
        .cellRetiredRemainingTimeSeconds = std::vector<double>(cellCount, -1.0),
        .updatedStamp = std::vector<std::uint32_t>(cellCount, 0U),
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
        if (nextPendingCursor < positiveInjections.size()) {
            const double nextInjectionRemaining = positiveInjections[nextPendingCursor].spreadDurationSeconds;
            const double bestRemaining = components[bestComponentIndex].remainingTimeSeconds;
            if (nextInjectionRemaining > bestRemaining ||
                surfaceFluidRemainingTimesEqual(nextInjectionRemaining, bestRemaining)) {
                injectPendingBatchAtTime(nextInjectionRemaining);
                continue;
            }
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
                    donor.scaledSubstepFactor = 0.0;
                }
                std::ranges::fill(scratch.outflowRates, 0.0);
            }
            continue;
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
    return outcome;
}

} // namespace derivean::simulation::crustalSurface
