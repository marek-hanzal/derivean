// Cohesive surface-fluid connected-component tracker (406 lines): local future-injection watchlist CSR,
// retired-cell radiative cooling, breadth-first component formation, merging, unfinished retirement, and
// downhill-reachable connected-patch carry-over closure.
#include "crustal-surface/fn/SurfaceFluidComponentTracker.hpp"

#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::crustalSurface {

SurfaceFluidFutureInjectionWatchlist buildFutureInjectionWatchlist(
    const SurfaceFluidTransportGeometry& geometry, std::span<const SurfaceFluidScheduledInjection> positiveInjections) {
    const std::uint32_t cellCount = static_cast<std::uint32_t>(geometry.neighborCounts.size());
    SurfaceFluidFutureInjectionWatchlist watchlist{};
    if (positiveInjections.empty() || cellCount == 0U) {
        return watchlist;
    }

    std::vector<std::uint32_t> counts(cellCount, 0U);
    std::vector<std::uint32_t> visitStamp(cellCount, 0U);
    std::uint32_t stamp = 0U;

    for (std::size_t injectionIndex = 0U; injectionIndex < positiveInjections.size(); ++injectionIndex) {
        const auto* distribution = positiveInjections[injectionIndex].distribution;
        if (distribution == nullptr) {
            continue;
        }
        ++stamp;
        for (const std::uint32_t sourceCell : distribution->sourceCells) {
            if (visitStamp[sourceCell] != stamp) {
                visitStamp[sourceCell] = stamp;
                ++counts[sourceCell];
            }
            const std::uint8_t neighborCount = geometry.neighborCounts[sourceCell];
            const std::size_t baseSlot = static_cast<std::size_t>(sourceCell) * maximumSurfaceFluidNeighborSlots;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex;
                if (visitStamp[neighbor] != stamp) {
                    visitStamp[neighbor] = stamp;
                    ++counts[neighbor];
                }
            }
        }
    }

    watchlist.cellOffsets.resize(static_cast<std::size_t>(cellCount) + 1U, 0U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        watchlist.cellOffsets[cellIndex + 1U] = watchlist.cellOffsets[cellIndex] + counts[cellIndex];
    }
    watchlist.injectionIndices.resize(watchlist.cellOffsets.back(), 0U);
    std::vector<std::uint32_t> writeCursor = watchlist.cellOffsets;

    for (std::size_t injectionIndex = 0U; injectionIndex < positiveInjections.size(); ++injectionIndex) {
        const auto* distribution = positiveInjections[injectionIndex].distribution;
        if (distribution == nullptr) {
            continue;
        }
        ++stamp;
        const auto indexValue = static_cast<std::uint32_t>(injectionIndex);
        for (const std::uint32_t sourceCell : distribution->sourceCells) {
            if (visitStamp[sourceCell] != stamp) {
                visitStamp[sourceCell] = stamp;
                watchlist.injectionIndices[writeCursor[sourceCell]++] = indexValue;
            }
            const std::uint8_t neighborCount = geometry.neighborCounts[sourceCell];
            const std::size_t baseSlot = static_cast<std::size_t>(sourceCell) * maximumSurfaceFluidNeighborSlots;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex;
                if (visitStamp[neighbor] != stamp) {
                    visitStamp[neighbor] = stamp;
                    watchlist.injectionIndices[writeCursor[neighbor]++] = indexValue;
                }
            }
        }
    }
    return watchlist;
}

void coolRetiredCellIfNeeded(std::uint32_t cellIndex, double targetRemainingTimeSeconds,
                             const SurfaceFluidTransportGeometry& geometry, double exposedCrustFraction,
                             SurfaceFluidTransportWorkspace& workspace,
                             std::span<const std::int32_t> cellOwnerComponent,
                             std::span<double> cellRetiredRemainingTimeSeconds) noexcept {
    if (cellOwnerComponent[cellIndex] >= 0 || !(workspace.thicknessMeters[cellIndex] > 0.0)) {
        return;
    }
    const double retiredRemaining = cellRetiredRemainingTimeSeconds[cellIndex];
    if (!(retiredRemaining > targetRemainingTimeSeconds)) {
        return;
    }
    const double idleCoolSeconds = retiredRemaining - targetRemainingTimeSeconds;
    const auto& rheology = workspace.cellRheology[cellIndex];
    workspace.temperatureKelvin[cellIndex] = coolSurfaceFluidRadiatively(
        workspace.temperatureKelvin[cellIndex], geometry.ambientSkinTemperatureKelvin[cellIndex],
        workspace.thicknessMeters[cellIndex], rheology.fluidDensityKilogramsPerCubicMeter,
        rheology.effectiveHeatCapacityJoulesPerKilogramKelvin, rheology.thermalEmissivity, exposedCrustFraction,
        idleCoolSeconds);
    cellRetiredRemainingTimeSeconds[cellIndex] = targetRemainingTimeSeconds;
}

void mergeFluidComponents(std::uint32_t targetIndex, std::uint32_t sourceIndex,
                          std::vector<SurfaceFluidActiveComponent>& components,
                          std::vector<std::int32_t>& cellOwnerComponent, std::uint32_t& activeComponentCountInOut) {
    if (targetIndex == sourceIndex || !components[sourceIndex].active || !components[targetIndex].active) {
        return;
    }
    auto& target = components[targetIndex];
    auto& source = components[sourceIndex];
    for (const std::uint32_t cellIndex : source.mobileCells) {
        cellOwnerComponent[cellIndex] = static_cast<std::int32_t>(targetIndex);
    }
    target.mobileCells.insert(target.mobileCells.end(), source.mobileCells.begin(), source.mobileCells.end());
    std::ranges::sort(target.mobileCells);
    target.mobileCells.erase(std::unique(target.mobileCells.begin(), target.mobileCells.end()),
                             target.mobileCells.end());
    target.remainingTimeSeconds = std::min(target.remainingTimeSeconds, source.remainingTimeSeconds);
    target.remainingSubsteps = std::max(target.remainingSubsteps, source.remainingSubsteps);
    target.totalSubstepsTaken = std::max(target.totalSubstepsTaken, source.totalSubstepsTaken);
    target.maximumMobileThicknessMeters =
        std::max(target.maximumMobileThicknessMeters, source.maximumMobileThicknessMeters);
    target.speculativeBlocked = false;
    source.mobileCells.clear();
    source.active = false;
    source.inDenseMode = false;
    source.speculativeBlocked = false;
    if (activeComponentCountInOut > 0U) {
        --activeComponentCountInOut;
    }
}

void assignInjectedMobileCellsToComponents(
    std::span<const std::uint32_t> touchedMobileCells, double injectRemainingTimeSeconds, std::uint32_t maximumSubsteps,
    const SurfaceFluidTransportGeometry& geometry, const SurfaceFluidTransportWorkspace& workspace,
    std::vector<SurfaceFluidActiveComponent>& components, std::vector<std::int32_t>& cellOwnerComponent,
    std::vector<double>& cellRetiredRemainingTimeSeconds, std::vector<std::uint32_t>& breadthFirstSearchStamp,
    std::uint32_t& breadthFirstSearchStampCounter, std::uint32_t& activeComponentCountInOut) {
    if (touchedMobileCells.empty()) {
        return;
    }

    std::vector<std::uint32_t> uniqueCells(touchedMobileCells.begin(), touchedMobileCells.end());
    std::ranges::sort(uniqueCells);
    uniqueCells.erase(std::unique(uniqueCells.begin(), uniqueCells.end()), uniqueCells.end());

    const std::uint32_t candidateMark = ++breadthFirstSearchStampCounter;
    for (const std::uint32_t cellIndex : uniqueCells) {
        breadthFirstSearchStamp[cellIndex] = candidateMark;
    }
    const std::uint32_t visitedMark = ++breadthFirstSearchStampCounter;

    std::vector<std::uint32_t> queue;
    std::vector<std::uint32_t> groupCells;
    std::vector<std::uint32_t> touchedExistingComponents;

    for (const std::uint32_t seedCell : uniqueCells) {
        if (breadthFirstSearchStamp[seedCell] != candidateMark) {
            continue;
        }
        queue.clear();
        groupCells.clear();
        touchedExistingComponents.clear();
        breadthFirstSearchStamp[seedCell] = visitedMark;
        queue.push_back(seedCell);

        std::size_t head = 0U;
        while (head < queue.size()) {
            const std::uint32_t currentCell = queue[head++];
            groupCells.push_back(currentCell);
            if (cellOwnerComponent[currentCell] >= 0) {
                const auto owner = static_cast<std::uint32_t>(cellOwnerComponent[currentCell]);
                if (components[owner].active &&
                    std::ranges::find(touchedExistingComponents, owner) == touchedExistingComponents.end()) {
                    touchedExistingComponents.push_back(owner);
                }
            }
            const std::uint8_t neighborCount = geometry.neighborCounts[currentCell];
            const std::size_t baseSlot = static_cast<std::size_t>(currentCell) * maximumSurfaceFluidNeighborSlots;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighbor = geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex;
                if (breadthFirstSearchStamp[neighbor] == candidateMark) {
                    breadthFirstSearchStamp[neighbor] = visitedMark;
                    queue.push_back(neighbor);
                } else if (cellOwnerComponent[neighbor] >= 0) {
                    const auto owner = static_cast<std::uint32_t>(cellOwnerComponent[neighbor]);
                    if (components[owner].active &&
                        std::ranges::find(touchedExistingComponents, owner) == touchedExistingComponents.end()) {
                        touchedExistingComponents.push_back(owner);
                    }
                }
            }
        }

        std::ranges::sort(groupCells);
        double groupMaximumThickness = 0.0;
        for (const std::uint32_t cellIndex : groupCells) {
            groupMaximumThickness = std::max(groupMaximumThickness, workspace.thicknessMeters[cellIndex]);
            cellRetiredRemainingTimeSeconds[cellIndex] = -1.0;
        }

        if (touchedExistingComponents.empty()) {
            const auto newIndex = static_cast<std::uint32_t>(components.size());
            for (const std::uint32_t cellIndex : groupCells) {
                cellOwnerComponent[cellIndex] = static_cast<std::int32_t>(newIndex);
            }
            components.push_back(SurfaceFluidActiveComponent{
                .active = true,
                .inDenseMode = false,
                .remainingTimeSeconds = injectRemainingTimeSeconds,
                .remainingSubsteps = maximumSubsteps,
                .totalSubstepsTaken = 0U,
                .denseMobileCellCount = 0U,
                .maximumMobileThicknessMeters = groupMaximumThickness,
                .mobileCells = std::move(groupCells),
            });
            ++activeComponentCountInOut;
        } else {
            std::ranges::sort(touchedExistingComponents);
            const std::uint32_t targetIndex = touchedExistingComponents.front();
            for (std::size_t slot = 1U; slot < touchedExistingComponents.size(); ++slot) {
                mergeFluidComponents(targetIndex, touchedExistingComponents[slot], components, cellOwnerComponent,
                                     activeComponentCountInOut);
            }
            auto& target = components[targetIndex];
            for (const std::uint32_t cellIndex : groupCells) {
                cellOwnerComponent[cellIndex] = static_cast<std::int32_t>(targetIndex);
            }
            target.mobileCells.insert(target.mobileCells.end(), groupCells.begin(), groupCells.end());
            std::ranges::sort(target.mobileCells);
            target.mobileCells.erase(std::unique(target.mobileCells.begin(), target.mobileCells.end()),
                                     target.mobileCells.end());
            target.maximumMobileThicknessMeters = std::max(target.maximumMobileThicknessMeters, groupMaximumThickness);
            target.speculativeBlocked = false;
            if (target.totalSubstepsTaken > 0U && target.totalSubstepsTaken < maximumSubsteps * 8U) {
                target.remainingSubsteps = maximumSubsteps;
            }
        }
    }
}

void retireFluidComponent(std::uint32_t componentIndex, const SurfaceFluidTransportGeometry& geometry,
                          SurfaceFluidTransportWorkspace& workspace,
                          std::vector<SurfaceFluidActiveComponent>& components, std::vector<std::uint8_t>& isMobile,
                          std::vector<std::int32_t>& cellOwnerComponent,
                          std::vector<double>& cellRetiredRemainingTimeSeconds,
                          std::uint32_t& activeComponentCountInOut, double& unfinishedVolumeSumOut,
                          double& unfinishedDurationMaxOut, std::uint32_t& unfinishedComponentCountOut,
                          bool countAsUnfinished) {
    auto& component = components[componentIndex];
    if (!component.active) {
        return;
    }
    const bool hasUnfinishedTime = countAsUnfinished && component.remainingTimeSeconds > 0.0;
    world::CompensatedSum localUnfinishedVolume{};
    bool hadMobileCells = false;

    if (component.inDenseMode) {
        const std::uint32_t cellCount = static_cast<std::uint32_t>(isMobile.size());
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (isMobile[cellIndex] != 0U) {
                hadMobileCells = true;
                if (hasUnfinishedTime) {
                    world::accumulate(localUnfinishedVolume,
                                      workspace.thicknessMeters[cellIndex] * geometry.cellAreaSquareMeters[cellIndex]);
                    workspace.isPendingMobile[cellIndex] = 1U;
                    workspace.pendingRemainingTimeSeconds[cellIndex] = component.remainingTimeSeconds;
                }
                isMobile[cellIndex] = 0U;
                cellOwnerComponent[cellIndex] = -1;
                cellRetiredRemainingTimeSeconds[cellIndex] = component.remainingTimeSeconds;
            }
        }
    } else {
        for (const std::uint32_t cellIndex : component.mobileCells) {
            if (isMobile[cellIndex] != 0U) {
                hadMobileCells = true;
                if (hasUnfinishedTime) {
                    world::accumulate(localUnfinishedVolume,
                                      workspace.thicknessMeters[cellIndex] * geometry.cellAreaSquareMeters[cellIndex]);
                    workspace.isPendingMobile[cellIndex] = 1U;
                    workspace.pendingRemainingTimeSeconds[cellIndex] = component.remainingTimeSeconds;
                }
                isMobile[cellIndex] = 0U;
            }
            if (cellOwnerComponent[cellIndex] == static_cast<std::int32_t>(componentIndex)) {
                cellOwnerComponent[cellIndex] = -1;
            }
            cellRetiredRemainingTimeSeconds[cellIndex] = component.remainingTimeSeconds;
        }
    }

    if (hadMobileCells && hasUnfinishedTime) {
        unfinishedVolumeSumOut += world::combined(localUnfinishedVolume);
        unfinishedDurationMaxOut = std::max(unfinishedDurationMaxOut, component.remainingTimeSeconds);
        ++unfinishedComponentCountOut;
    }

    component.mobileCells.clear();
    component.active = false;
    component.inDenseMode = false;
    component.denseMobileCellCount = 0U;
    if (activeComponentCountInOut > 0U) {
        --activeComponentCountInOut;
    }
}

void propagatePendingCarryOverToConnectedActivePatch(const SurfaceFluidTransportGeometry& geometry,
                                                     std::span<const double> cellRetiredRemainingTimeSeconds,
                                                     SurfaceFluidTransportWorkspace& workspaceInOut,
                                                     double& unfinishedVolumeSumInOut) {
    std::vector<std::uint32_t> pendingMobileSeeds;
    for (const std::uint32_t cellIndex : workspaceInOut.activeCells) {
        if (workspaceInOut.isPendingMobile[cellIndex] != 0U &&
            workspaceInOut.pendingRemainingTimeSeconds[cellIndex] > 0.0 &&
            workspaceInOut.thicknessMeters[cellIndex] > 0.0) {
            pendingMobileSeeds.push_back(cellIndex);
        }
    }
    if (pendingMobileSeeds.empty()) {
        return;
    }

    // Group unfinished mobile seeds into connected mobile components to compute each component's exact maximum
    // free-surface head. By the monotone maximum principle of gravity-current spreading, an unfinished component can
    // never flow over any solidified cell whose bare bed elevation is >= its maximum free surface, while every
    // reachable solidified rim/apron cell with bedElevation < maximumFreeSurface must be carried over to preserve
    // exact pre-commit free surface (bed + solidified thickness), retired cooling time, and thermal quenching mass.
    const std::size_t cellCount = workspaceInOut.isActive.size();
    std::vector<std::uint8_t> isOriginalPendingMobile(cellCount, 0U);
    for (const std::uint32_t seedCell : pendingMobileSeeds) {
        isOriginalPendingMobile[seedCell] = 1U;
    }

    struct PendingMobileComponentHead {
        double maximumFreeSurfaceMeters = 0.0;
        std::vector<std::uint32_t> cells;
    };

    std::vector<std::uint8_t> mobileVisited(cellCount, 0U);
    std::vector<PendingMobileComponentHead> mobileComponents;
    for (const std::uint32_t seedCell : pendingMobileSeeds) {
        if (mobileVisited[seedCell] != 0U) {
            continue;
        }
        PendingMobileComponentHead component{};
        component.maximumFreeSurfaceMeters = workspaceInOut.freeSurfaceMeters[seedCell];
        mobileVisited[seedCell] = 1U;
        component.cells.push_back(seedCell);

        for (std::size_t queueHead = 0U; queueHead < component.cells.size(); ++queueHead) {
            const std::uint32_t currentCell = component.cells[queueHead];
            component.maximumFreeSurfaceMeters =
                std::max(component.maximumFreeSurfaceMeters, workspaceInOut.freeSurfaceMeters[currentCell]);
            const std::uint8_t neighborCount = geometry.neighborCounts[currentCell];
            const std::size_t baseSlot = static_cast<std::size_t>(currentCell) * maximumSurfaceFluidNeighborSlots;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighborCell = geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex;
                if (mobileVisited[neighborCell] == 0U && isOriginalPendingMobile[neighborCell] != 0U) {
                    mobileVisited[neighborCell] = 1U;
                    component.cells.push_back(neighborCell);
                }
            }
        }
        mobileComponents.push_back(std::move(component));
    }

    // Visit highest-head components first so a shared solidified apron always receives the highest reachable head.
    std::ranges::stable_sort(
        mobileComponents, [](const PendingMobileComponentHead& left, const PendingMobileComponentHead& right) noexcept {
            return left.maximumFreeSurfaceMeters > right.maximumFreeSurfaceMeters;
        });

    std::vector<std::uint32_t> carryOverQueue;
    world::CompensatedSum additionalCarryOverVolume{};
    for (const auto& component : mobileComponents) {
        carryOverQueue = component.cells;
        for (std::size_t queueHead = 0U; queueHead < carryOverQueue.size(); ++queueHead) {
            const std::uint32_t currentCell = carryOverQueue[queueHead];
            const double fallbackRemainingTimeSeconds = workspaceInOut.pendingRemainingTimeSeconds[currentCell];
            const std::uint8_t neighborCount = geometry.neighborCounts[currentCell];
            const std::size_t baseSlot = static_cast<std::size_t>(currentCell) * maximumSurfaceFluidNeighborSlots;
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t neighborCell = geometry.outflowNeighborEdges[baseSlot + slot].neighborCellIndex;
                if (workspaceInOut.isActive[neighborCell] == 0U ||
                    !(workspaceInOut.thicknessMeters[neighborCell] > 0.0) ||
                    workspaceInOut.isPendingMobile[neighborCell] != 0U ||
                    !(geometry.bedElevationMeters[neighborCell] < component.maximumFreeSurfaceMeters)) {
                    continue;
                }
                workspaceInOut.isPendingMobile[neighborCell] = 1U;
                const double retiredTimeSeconds = cellRetiredRemainingTimeSeconds[neighborCell];
                workspaceInOut.pendingRemainingTimeSeconds[neighborCell] =
                    (retiredTimeSeconds > 0.0) ? retiredTimeSeconds : fallbackRemainingTimeSeconds;
                world::accumulate(additionalCarryOverVolume, workspaceInOut.thicknessMeters[neighborCell] *
                                                                 geometry.cellAreaSquareMeters[neighborCell]);
                carryOverQueue.push_back(neighborCell);
            }
        }
    }
    unfinishedVolumeSumInOut += world::combined(additionalCarryOverVolume);
}

} // namespace derivean::simulation::crustalSurface
