// Cohesive L1-resident clustered surface-fluid speculative runner (~970 lines): back-links local
// neighbor indices and caches per-cell geometry once on acquisition (zero hash lookups or global geometry
// reads inside the substep loop), compiles fixed-species (1..6 + dynamic) register-unrolled gather/writeback,
// fast-paths uniform-rheology currents, and uses portable Google Highway SIMD radiative cooling (docs/credits.md).
#include "crustal-surface/fn/SurfaceFluidSpeculativeRunner.hpp"

#include "crustal-surface/fn/SurfaceFluidHighwayKernels.hpp"
#include "matter/fn/MaterialTotals.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::uint32_t localHashTableMask = speculativeLocalHashTableSize - 1U;

[[nodiscard]] inline std::uint32_t hashLocalCellIndex(std::uint32_t globalCellIndex) noexcept {
    return (globalCellIndex * 2654435761U) >> 19U;
}

[[nodiscard]] inline std::uint32_t findLocalCell(const SpeculativeExecutionScratch& executionScratch,
                                                 std::uint32_t globalCellIndex) noexcept {
    std::uint32_t slot = hashLocalCellIndex(globalCellIndex) & localHashTableMask;
    while (true) {
        const std::uint32_t key = executionScratch.hashKeys[slot];
        if (key == globalCellIndex) {
            return executionScratch.hashValues[slot];
        }
        if (key == speculativeInvalidLocalCell) {
            return speculativeInvalidLocalCell;
        }
        slot = (slot + 1U) & localHashTableMask;
    }
}

void resetSpeculativeRunState(SpeculativeExecutionScratch& executionScratch,
                              SpeculativeClusterResult& resultOut) noexcept {
    if (!executionScratch.hashTableInitialized) {
        executionScratch.hashKeys.fill(speculativeInvalidLocalCell);
        executionScratch.hashTableInitialized = true;
    } else {
        for (const std::uint32_t slot : executionScratch.insertedHashSlots) {
            executionScratch.hashKeys[slot] = speculativeInvalidLocalCell;
        }
    }
    executionScratch.insertedHashSlots.clear();
    executionScratch.localCellGeometry.clear();
    executionScratch.localNeighbors.clear();
    executionScratch.localOwned.clear();
    executionScratch.localIsMobile.clear();
    executionScratch.localOutflowRates.clear();
    executionScratch.localSlotOutflowRates.clear();
    executionScratch.localDonorScalars.clear();
    executionScratch.localUpdatedStamp.clear();
    executionScratch.localWatchlistMaximumFutureSeconds.clear();
    executionScratch.localWatchlistChecked.clear();
    executionScratch.mobileLocalCells.clear();
    executionScratch.updatedLocalCells.clear();

    resultOut.aborted = true;
    resultOut.minimumFinalRemainingTimeSeconds = 0.0;
    resultOut.maximumElapsedSpreadSeconds = 0.0;
    resultOut.unfinishedRetirements.clear();
    resultOut.localActiveSpeciesSlots.clear();
    resultOut.localToGlobalCells.clear();
    resultOut.thicknessMeters.clear();
    resultOut.freeSurfaceMeters.clear();
    resultOut.temperatureKelvin.clear();
    resultOut.sourceTemperatureKelvin.clear();
    resultOut.cellRheology.clear();
    resultOut.localSpeciesThicknessMeters.clear();
    resultOut.retiredRemainingTimeSeconds.clear();
}

void coolLocalRetiredCell(std::uint32_t localIndex, double targetRemainingTimeSeconds, double exposedCrustFraction,
                          const SpeculativeExecutionScratch& executionScratch,
                          SpeculativeClusterResult& resultOut) noexcept {
    if (executionScratch.localOwned[localIndex] != 0U || !(resultOut.thicknessMeters[localIndex] > 0.0)) {
        return;
    }
    const double retiredRemaining = resultOut.retiredRemainingTimeSeconds[localIndex];
    if (!(retiredRemaining > targetRemainingTimeSeconds)) {
        return;
    }
    const auto& rheology = resultOut.cellRheology[localIndex];
    resultOut.temperatureKelvin[localIndex] =
        coolSurfaceFluidRadiatively(resultOut.temperatureKelvin[localIndex],
                                    executionScratch.localCellGeometry[localIndex].ambientSkinTemperatureKelvin,
                                    resultOut.thicknessMeters[localIndex], rheology.fluidDensityKilogramsPerCubicMeter,
                                    rheology.effectiveHeatCapacityJoulesPerKilogramKelvin, rheology.thermalEmissivity,
                                    exposedCrustFraction, retiredRemaining - targetRemainingTimeSeconds);
    resultOut.retiredRemainingTimeSeconds[localIndex] = targetRemainingTimeSeconds;
}

[[nodiscard]] bool evaluateCellNeighborhoodWatchlist(std::uint32_t localIndex, std::size_t injectionIndex,
                                                     std::size_t startCursor,
                                                     std::span<const std::size_t> clusterExecutedInjections,
                                                     std::span<const SurfaceFluidScheduledInjection> positiveInjections,
                                                     const SurfaceFluidFutureInjectionWatchlist& watchlist,
                                                     std::span<const std::uint8_t> injectionConsumed,
                                                     const SpeculativeExecutionScratch& executionScratch,
                                                     const SpeculativeClusterResult& resultOut,
                                                     double& maximumFutureSecondsOut) noexcept {
    maximumFutureSecondsOut = 0.0;
    if (watchlist.cellOffsets.empty()) {
        return true;
    }
    const auto scanCell = [&](std::uint32_t inspectedGlobalCell) noexcept -> bool {
        const std::uint32_t begin = watchlist.cellOffsets[inspectedGlobalCell];
        const std::uint32_t end = watchlist.cellOffsets[inspectedGlobalCell + 1U];
        for (std::uint32_t slot = begin; slot < end; ++slot) {
            const std::uint32_t watchedIndex = watchlist.injectionIndices[slot];
            if (watchedIndex == injectionIndex || injectionConsumed[watchedIndex] != 0U) {
                continue;
            }
            bool alreadyExecutedInCluster = false;
            for (const std::size_t doneIndex : clusterExecutedInjections) {
                if (watchedIndex == doneIndex) {
                    alreadyExecutedInCluster = true;
                    break;
                }
            }
            if (alreadyExecutedInCluster) {
                continue;
            }
            if (watchedIndex >= startCursor && watchedIndex < injectionIndex) {
                return false;
            }
            maximumFutureSecondsOut =
                std::max(maximumFutureSecondsOut, positiveInjections[watchedIndex].spreadDurationSeconds);
        }
        return true;
    };
    if (!scanCell(resultOut.localToGlobalCells[localIndex])) {
        return false;
    }
    const std::uint8_t neighborCount = executionScratch.localCellGeometry[localIndex].neighborCount;
    const LocalSurfaceFluidNeighborSlot* neighbors =
        executionScratch.localNeighbors.data() +
        static_cast<std::size_t>(localIndex) * maximumSurfaceFluidNeighborSlots;
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        if (!scanCell(neighbors[slot].neighborGlobalIndex)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool areMobileSourceCellsConnected(const SpeculativeExecutionScratch& executionScratch,
                                                 std::size_t acquiredCellCount) {
    if (executionScratch.mobileLocalCells.size() <= 1U) {
        return true;
    }
    std::vector<std::uint8_t> visited(acquiredCellCount, 0U);
    std::vector<std::uint32_t> queue;
    queue.reserve(executionScratch.mobileLocalCells.size());
    visited[executionScratch.mobileLocalCells.front()] = 1U;
    queue.push_back(executionScratch.mobileLocalCells.front());
    for (std::size_t head = 0U; head < queue.size(); ++head) {
        const std::uint32_t currentLocal = queue[head];
        const std::uint8_t neighborCount = executionScratch.localCellGeometry[currentLocal].neighborCount;
        const LocalSurfaceFluidNeighborSlot* neighbors =
            executionScratch.localNeighbors.data() +
            static_cast<std::size_t>(currentLocal) * maximumSurfaceFluidNeighborSlots;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighborLocal = neighbors[slot].neighborLocalIndex;
            if (neighborLocal != speculativeInvalidLocalCell && executionScratch.localIsMobile[neighborLocal] != 0U &&
                visited[neighborLocal] == 0U) {
                visited[neighborLocal] = 1U;
                queue.push_back(neighborLocal);
            }
        }
    }
    return queue.size() == executionScratch.mobileLocalCells.size();
}

template <std::size_t FixedSpeciesCount>
void gatherSpeculativeSubstepCells(std::size_t runtimeSpeciesCount, bool workspaceHasUniformRheology,
                                   double* dynamicIncomingSpeciesScratch, SpeculativeExecutionScratch& executionScratch,
                                   const SpeculativeClusterResult& resultOut) noexcept {
    const std::size_t speciesCount = (FixedSpeciesCount > 0U) ? FixedSpeciesCount : runtimeSpeciesCount;
    const std::size_t updatedCount = executionScratch.updatedLocalCells.size();
    const LocalSurfaceFluidCellGeometry* updatedGeometryData = executionScratch.localCellGeometry.data();
    const LocalSurfaceFluidNeighborSlot* updatedNeighborsData = executionScratch.localNeighbors.data();
    const SurfaceFluidDonorScalarState* donorData = executionScratch.localDonorScalars.data();
    const double* slotOutflowData = executionScratch.localSlotOutflowRates.data();
    const double* speciesData = resultOut.localSpeciesThicknessMeters.data();

    for (std::size_t position = 0U; position < updatedCount; ++position) {
        const std::uint32_t localIndex = executionScratch.updatedLocalCells[position];
        const auto& cellGeometry = updatedGeometryData[localIndex];
        const std::size_t localSlotBase = static_cast<std::size_t>(localIndex) * maximumSurfaceFluidNeighborSlots;
        double outflow = 0.0;
        const double selfFactor = donorData[localIndex].scaledSubstepFactor;
        if (selfFactor > 0.0) {
            const double* ownRates = slotOutflowData + localSlotBase;
            for (std::uint8_t slot = 0U; slot < cellGeometry.neighborCount; ++slot) {
                if (ownRates[slot] > 0.0) {
                    outflow += selfFactor * ownRates[slot];
                }
            }
        }
        const double oldVolume = resultOut.thicknessMeters[localIndex] * cellGeometry.cellAreaSquareMeters;
        const double retainedVolume = std::max(0.0, oldVolume - outflow);

        double inflow = 0.0;
        double incomingEnthalpy = 0.0;
        double incomingSourceEnthalpy = 0.0;
        std::array<double, (FixedSpeciesCount > 0U) ? FixedSpeciesCount : 1U> fixedIncomingSpecies{};
        if constexpr (FixedSpeciesCount == 0U) {
            for (std::size_t localSlot = 0U; localSlot < speciesCount; ++localSlot) {
                dynamicIncomingSpeciesScratch[localSlot] = 0.0;
            }
        }
        bool allRheologiesEqual = true;
        double matchedInflowWeight = 0.0;
        const SurfaceFluidRheologyParameters* referenceRheology =
            (!workspaceHasUniformRheology && retainedVolume > 0.0) ? &resultOut.cellRheology[localIndex] : nullptr;
        WeightedSurfaceFluidRheologyAccumulator incomingRheology{};

        const LocalSurfaceFluidNeighborSlot* neighbors = updatedNeighborsData + localSlotBase;
        for (std::uint8_t slot = 0U; slot < cellGeometry.neighborCount; ++slot) {
            const auto& neighbor = neighbors[slot];
            const std::uint32_t neighborLocal = neighbor.neighborLocalIndex;
            if (neighborLocal == speculativeInvalidLocalCell) {
                continue;
            }
            const auto& neighborDonor = donorData[neighborLocal];
            if (!(neighborDonor.scaledSubstepFactor > 0.0)) {
                continue;
            }
            const double discharge =
                slotOutflowData[static_cast<std::size_t>(neighborLocal) * maximumSurfaceFluidNeighborSlots +
                                neighbor.reverseNeighborSlot];
            if (!(discharge > 0.0)) {
                continue;
            }
            const double transferredVolume = neighborDonor.scaledSubstepFactor * discharge;
            inflow += transferredVolume;
            incomingEnthalpy += transferredVolume * neighborDonor.temperatureKelvin;
            incomingSourceEnthalpy += transferredVolume * neighborDonor.sourceTemperatureKelvin;
            const double volumeOverThickness = transferredVolume * neighborDonor.inverseThicknessPerMeter;
            const double* neighborSpecies = speciesData + static_cast<std::size_t>(neighborLocal) * speciesCount;
            if constexpr (FixedSpeciesCount > 0U) {
                for (std::size_t localSlot = 0U; localSlot < FixedSpeciesCount; ++localSlot) {
                    fixedIncomingSpecies[localSlot] += volumeOverThickness * neighborSpecies[localSlot];
                }
            } else {
                for (std::size_t localSlot = 0U; localSlot < speciesCount; ++localSlot) {
                    dynamicIncomingSpeciesScratch[localSlot] += volumeOverThickness * neighborSpecies[localSlot];
                }
            }
            if (!workspaceHasUniformRheology) {
                const auto& neighborRheology = resultOut.cellRheology[neighborLocal];
                if (allRheologiesEqual) {
                    if (referenceRheology == nullptr) {
                        referenceRheology = &neighborRheology;
                        matchedInflowWeight += transferredVolume;
                    } else if (surfaceFluidRheologyPrimaryFieldsEqual(*referenceRheology, neighborRheology)) {
                        matchedInflowWeight += transferredVolume;
                    } else {
                        allRheologiesEqual = false;
                        if (matchedInflowWeight > 0.0) {
                            accumulateWeightedSurfaceFluidRheology(incomingRheology, *referenceRheology,
                                                                   matchedInflowWeight);
                        }
                        accumulateWeightedSurfaceFluidRheology(incomingRheology, neighborRheology, transferredVolume);
                    }
                } else {
                    accumulateWeightedSurfaceFluidRheology(incomingRheology, neighborRheology, transferredVolume);
                }
            }
        }

        const double inverseCellArea = cellGeometry.inverseCellAreaPerSquareMeter;
        const double retainScale = oldVolume > 0.0 ? (retainedVolume / oldVolume) : 0.0;
        const double newVolume = retainedVolume + inflow;
        double updatedThicknessMeters = 0.0;
        const double* oldSpecies = speciesData + static_cast<std::size_t>(localIndex) * speciesCount;
        if constexpr (FixedSpeciesCount == 1U) {
            updatedThicknessMeters =
                std::max(0.0, oldSpecies[0U] * retainScale + fixedIncomingSpecies[0U] * inverseCellArea);
        } else if constexpr (FixedSpeciesCount > 1U) {
            double* targetSpecies = executionScratch.nextLocalSpecies.data() + position * FixedSpeciesCount;
            for (std::size_t localSlot = 0U; localSlot < FixedSpeciesCount; ++localSlot) {
                const double nextValue = std::max(0.0, oldSpecies[localSlot] * retainScale +
                                                           fixedIncomingSpecies[localSlot] * inverseCellArea);
                targetSpecies[localSlot] = nextValue;
                updatedThicknessMeters += nextValue;
            }
        } else {
            double* targetSpecies = executionScratch.nextLocalSpecies.data() + position * speciesCount;
            for (std::size_t localSlot = 0U; localSlot < speciesCount; ++localSlot) {
                const double nextValue = std::max(0.0, oldSpecies[localSlot] * retainScale +
                                                           dynamicIncomingSpeciesScratch[localSlot] * inverseCellArea);
                targetSpecies[localSlot] = nextValue;
                updatedThicknessMeters += nextValue;
            }
        }

        if (!workspaceHasUniformRheology) {
            const auto& existingRheology = resultOut.cellRheology[localIndex];
            const SurfaceFluidRheologyParameters* activeRheology = &existingRheology;
            std::uint8_t rheologyChanged = 0U;
            if (inflow > 0.0 && newVolume > 0.0) {
                if (allRheologiesEqual && referenceRheology != nullptr) {
                    if (referenceRheology != &existingRheology) {
                        executionScratch.nextRheology[position] = *referenceRheology;
                        activeRheology = &executionScratch.nextRheology[position];
                        rheologyChanged = 1U;
                    }
                } else {
                    SurfaceFluidRheologyParameters blendedRheology = existingRheology;
                    blendSurfaceFluidCellRheology(blendedRheology, retainedVolume, incomingRheology, newVolume);
                    executionScratch.nextRheology[position] = blendedRheology;
                    activeRheology = &executionScratch.nextRheology[position];
                    rheologyChanged = 1U;
                }
            }
            executionScratch.nextRheologyChanged[position] = rheologyChanged;
            executionScratch.nextDensity[position] = activeRheology->fluidDensityKilogramsPerCubicMeter;
            executionScratch.nextEffectiveHeatCapacity[position] =
                activeRheology->effectiveHeatCapacityJoulesPerKilogramKelvin;
            executionScratch.nextEmissivity[position] = activeRheology->thermalEmissivity;
        }
        executionScratch.nextThickness[position] = updatedThicknessMeters;
        executionScratch.nextFreeSurface[position] = cellGeometry.bedElevationMeters + updatedThicknessMeters;
        executionScratch.nextMixedTemperature[position] =
            newVolume > 0.0
                ? ((retainedVolume * resultOut.temperatureKelvin[localIndex] + incomingEnthalpy) / newVolume)
                : resultOut.temperatureKelvin[localIndex];
        executionScratch.nextSourceTemperature[position] =
            newVolume > 0.0
                ? ((retainedVolume * resultOut.sourceTemperatureKelvin[localIndex] + incomingSourceEnthalpy) /
                   newVolume)
                : resultOut.sourceTemperatureKelvin[localIndex];
        executionScratch.nextAmbientTemperature[position] = cellGeometry.ambientSkinTemperatureKelvin;
    }
}

template <std::size_t FixedSpeciesCount>
double commitSpeculativeSubstepCells(std::size_t runtimeSpeciesCount, bool workspaceHasUniformRheology,
                                     const SurfaceFluidRheologyParameters& uniformRheology, double nextRemaining,
                                     SpeculativeExecutionScratch& executionScratch,
                                     SpeculativeClusterResult& resultOut) noexcept {
    const std::size_t speciesCount = (FixedSpeciesCount > 0U) ? FixedSpeciesCount : runtimeSpeciesCount;
    const std::size_t updatedCount = executionScratch.updatedLocalCells.size();
    executionScratch.mobileLocalCells.clear();
    double maximumMobileThicknessMeters = 0.0;
    for (std::size_t position = 0U; position < updatedCount; ++position) {
        const std::uint32_t localIndex = executionScratch.updatedLocalCells[position];
        const double nextThickness = executionScratch.nextThickness[position];
        const double nextTemperature = executionScratch.nextCooledTemperature[position];
        resultOut.thicknessMeters[localIndex] = nextThickness;
        resultOut.freeSurfaceMeters[localIndex] = executionScratch.nextFreeSurface[position];
        resultOut.temperatureKelvin[localIndex] = nextTemperature;
        resultOut.sourceTemperatureKelvin[localIndex] = executionScratch.nextSourceTemperature[position];
        double lockupTemperature = uniformRheology.lockupTemperatureKelvin;
        if (workspaceHasUniformRheology) {
            if (nextThickness > 0.0) {
                resultOut.cellRheology[localIndex] = uniformRheology;
            }
        } else if (executionScratch.nextRheologyChanged[position] != 0U) {
            resultOut.cellRheology[localIndex] = executionScratch.nextRheology[position];
            lockupTemperature = executionScratch.nextRheology[position].lockupTemperatureKelvin;
        } else {
            lockupTemperature = resultOut.cellRheology[localIndex].lockupTemperatureKelvin;
        }
        if constexpr (FixedSpeciesCount == 1U) {
            resultOut.localSpeciesThicknessMeters[localIndex] = nextThickness;
        } else if constexpr (FixedSpeciesCount > 1U) {
            double* targetRow =
                resultOut.localSpeciesThicknessMeters.data() + static_cast<std::size_t>(localIndex) * FixedSpeciesCount;
            const double* sourceRow = executionScratch.nextLocalSpecies.data() + position * FixedSpeciesCount;
            for (std::size_t localSlot = 0U; localSlot < FixedSpeciesCount; ++localSlot) {
                targetRow[localSlot] = sourceRow[localSlot];
            }
        } else if (speciesCount > 0U) {
            std::memcpy(
                resultOut.localSpeciesThicknessMeters.data() + static_cast<std::size_t>(localIndex) * speciesCount,
                executionScratch.nextLocalSpecies.data() + position * speciesCount, speciesCount * sizeof(double));
        }
        executionScratch.localDonorScalars[localIndex].scaledSubstepFactor = 0.0;
        executionScratch.localOutflowRates[localIndex] = 0.0;

        if (nextThickness > 1.0e-6 && nextTemperature > lockupTemperature) {
            executionScratch.localIsMobile[localIndex] = 1U;
            executionScratch.localOwned[localIndex] = 1U;
            resultOut.retiredRemainingTimeSeconds[localIndex] = -1.0;
            executionScratch.mobileLocalCells.push_back(localIndex);
            maximumMobileThicknessMeters = std::max(maximumMobileThicknessMeters, nextThickness);
        } else {
            executionScratch.localIsMobile[localIndex] = 0U;
            if (executionScratch.localOwned[localIndex] != 0U) {
                executionScratch.localOwned[localIndex] = 0U;
                resultOut.retiredRemainingTimeSeconds[localIndex] = nextRemaining;
            }
        }
    }
    return maximumMobileThicknessMeters;
}

} // namespace

void runClusteredSpeculativeInjections(
    std::span<const std::size_t> clusterInjectionIndices, std::size_t startCursor,
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double radiusSquaredSquareMeters,
    std::span<const SurfaceFluidScheduledInjection> positiveInjections, std::uint32_t maximumSubsteps,
    double safeMaximumSpreadTimeSeconds, double exposedCrustFraction, const SurfaceFluidTransportGeometry& geometry,
    const SurfaceFluidFutureInjectionWatchlist& watchlist, std::span<const std::uint8_t> injectionConsumed,
    const SurfaceFluidTransportWorkspace& committedWorkspace,
    std::span<const double> committedRetiredRemainingTimeSeconds, SpeculativeExecutionScratch& executionScratch,
    SpeculativeClusterResult& resultOut) {
    resetSpeculativeRunState(executionScratch, resultOut);
    if (clusterInjectionIndices.empty()) {
        resultOut.aborted = false;
        return;
    }

    const std::size_t globalSpeciesCount = committedWorkspace.activeSpeciesCount;
    bool workspaceHasUniformRheology = true;
    bool uniformRheologyInitialized = false;
    SurfaceFluidRheologyParameters uniformRheology{};
    std::uint32_t substepStamp = 0U;

    const auto ensureLocalSpeciesSlot = [&](std::uint32_t globalSlot) -> std::size_t {
        auto& localSlots = resultOut.localActiveSpeciesSlots;
        const auto iterator = std::ranges::lower_bound(localSlots, globalSlot);
        const auto insertPosition = static_cast<std::size_t>(std::distance(localSlots.begin(), iterator));
        if (iterator != localSlots.end() && *iterator == globalSlot) {
            return insertPosition;
        }
        const std::size_t oldSpeciesCount = localSlots.size();
        const std::size_t newSpeciesCount = oldSpeciesCount + 1U;
        const std::size_t existingCellCount = resultOut.localToGlobalCells.size();
        localSlots.insert(iterator, globalSlot);
        if (existingCellCount == 0U) {
            return insertPosition;
        }
        executionScratch.expandedSpeciesScratch.assign(existingCellCount * newSpeciesCount, 0.0);
        for (std::size_t cellIndex = 0U; cellIndex < existingCellCount; ++cellIndex) {
            const double* oldRow = resultOut.localSpeciesThicknessMeters.data() + cellIndex * oldSpeciesCount;
            double* newRow = executionScratch.expandedSpeciesScratch.data() + cellIndex * newSpeciesCount;
            for (std::size_t slot = 0U; slot < insertPosition; ++slot) {
                newRow[slot] = oldRow[slot];
            }
            for (std::size_t slot = insertPosition; slot < oldSpeciesCount; ++slot) {
                newRow[slot + 1U] = oldRow[slot];
            }
        }
        resultOut.localSpeciesThicknessMeters.swap(executionScratch.expandedSpeciesScratch);
        return insertPosition;
    };

    const auto acquireLocalCell = [&](std::uint32_t globalCellIndex) -> std::uint32_t {
        const std::uint32_t existing = findLocalCell(executionScratch, globalCellIndex);
        if (existing != speculativeInvalidLocalCell) {
            return existing;
        }
        const auto nextLocalIndex = static_cast<std::uint32_t>(resultOut.localToGlobalCells.size());
        if (nextLocalIndex >= speculativeLocalCellCapacityLimit) {
            return speculativeInvalidLocalCell;
        }
        std::uint32_t hashSlot = hashLocalCellIndex(globalCellIndex) & localHashTableMask;
        while (executionScratch.hashKeys[hashSlot] != speculativeInvalidLocalCell) {
            hashSlot = (hashSlot + 1U) & localHashTableMask;
        }
        executionScratch.hashKeys[hashSlot] = globalCellIndex;
        executionScratch.hashValues[hashSlot] = nextLocalIndex;
        executionScratch.insertedHashSlots.push_back(hashSlot);
        resultOut.localToGlobalCells.push_back(globalCellIndex);

        const std::uint8_t neighborCount = geometry.neighborCounts[globalCellIndex];
        executionScratch.localCellGeometry.push_back(LocalSurfaceFluidCellGeometry{
            .cellAreaSquareMeters = geometry.cellAreaSquareMeters[globalCellIndex],
            .inverseCellAreaPerSquareMeter = geometry.inverseCellAreaPerSquareMeter[globalCellIndex],
            .bedElevationMeters = geometry.bedElevationMeters[globalCellIndex],
            .ambientSkinTemperatureKelvin = geometry.ambientSkinTemperatureKelvin[globalCellIndex],
            .ambientSkinFourthPower = geometry.ambientSkinFourthPower[globalCellIndex],
            .clampedGravityMetersPerSecondSquared = geometry.clampedGravityMetersPerSecondSquared[globalCellIndex],
            .neighborCount = neighborCount,
        });

        const std::size_t globalSlotBase = static_cast<std::size_t>(globalCellIndex) * maximumSurfaceFluidNeighborSlots;
        const std::size_t localSlotBase = static_cast<std::size_t>(nextLocalIndex) * maximumSurfaceFluidNeighborSlots;
        executionScratch.localNeighbors.resize(localSlotBase + maximumSurfaceFluidNeighborSlots);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const auto& edge = geometry.outflowNeighborEdges[globalSlotBase + slot];
            const auto& link = geometry.reverseNeighborLinks[globalSlotBase + slot];
            const std::uint32_t neighborGlobal = edge.neighborCellIndex;
            const std::uint32_t reverseSlot =
                static_cast<std::uint32_t>(link.reverseFlatSlotIndex -
                                           static_cast<std::size_t>(neighborGlobal) * maximumSurfaceFluidNeighborSlots);
            const std::uint32_t neighborLocal = findLocalCell(executionScratch, neighborGlobal);
            executionScratch.localNeighbors[localSlotBase + slot] = LocalSurfaceFluidNeighborSlot{
                .neighborLocalIndex = neighborLocal,
                .neighborGlobalIndex = neighborGlobal,
                .reverseNeighborSlot = reverseSlot,
                .edgeWidthOverCenterDistance = edge.edgeWidthOverCenterDistance,
                .edgeWidthMeters = edge.edgeWidthMeters,
                .externalFreeSurfaceMeters = committedWorkspace.freeSurfaceMeters[neighborGlobal],
            };
            if (neighborLocal != speculativeInvalidLocalCell) {
                executionScratch
                    .localNeighbors[static_cast<std::size_t>(neighborLocal) * maximumSurfaceFluidNeighborSlots +
                                    reverseSlot]
                    .neighborLocalIndex = nextLocalIndex;
            }
        }

        const double existingThickness = committedWorkspace.thicknessMeters[globalCellIndex];
        const auto& existingRheology = committedWorkspace.cellRheology[globalCellIndex];
        if (existingThickness > 0.0 && uniformRheologyInitialized &&
            std::memcmp(&existingRheology, &uniformRheology, sizeof(SurfaceFluidRheologyParameters)) != 0) {
            workspaceHasUniformRheology = false;
        }

        resultOut.thicknessMeters.push_back(existingThickness);
        resultOut.freeSurfaceMeters.push_back(committedWorkspace.freeSurfaceMeters[globalCellIndex]);
        resultOut.temperatureKelvin.push_back(committedWorkspace.temperatureKelvin[globalCellIndex]);
        resultOut.sourceTemperatureKelvin.push_back(committedWorkspace.sourceTemperatureKelvin[globalCellIndex]);
        resultOut.cellRheology.push_back(existingRheology);
        resultOut.localSpeciesThicknessMeters.insert(resultOut.localSpeciesThicknessMeters.end(),
                                                     resultOut.localActiveSpeciesSlots.size(), 0.0);
        if (existingThickness > 0.0) {
            const double* committedSpecies = committedWorkspace.speciesThicknessMeters.data() +
                                             static_cast<std::size_t>(globalCellIndex) * globalSpeciesCount;
            for (std::uint32_t globalSlot = 0U; globalSlot < static_cast<std::uint32_t>(globalSpeciesCount);
                 ++globalSlot) {
                const double speciesThickness = committedSpecies[globalSlot];
                if (speciesThickness > 0.0) {
                    const std::size_t localSlot = ensureLocalSpeciesSlot(globalSlot);
                    const std::size_t currentSpeciesCount = resultOut.localActiveSpeciesSlots.size();
                    resultOut
                        .localSpeciesThicknessMeters[static_cast<std::size_t>(nextLocalIndex) * currentSpeciesCount +
                                                     localSlot] = speciesThickness;
                }
            }
        }
        resultOut.retiredRemainingTimeSeconds.push_back(committedRetiredRemainingTimeSeconds[globalCellIndex]);
        executionScratch.localOwned.push_back(0U);
        executionScratch.localIsMobile.push_back(0U);
        executionScratch.localOutflowRates.push_back(0.0);
        executionScratch.localSlotOutflowRates.insert(executionScratch.localSlotOutflowRates.end(),
                                                      maximumSurfaceFluidNeighborSlots, 0.0);
        executionScratch.localDonorScalars.push_back(SurfaceFluidDonorScalarState{});
        executionScratch.localUpdatedStamp.push_back(0U);
        executionScratch.localWatchlistMaximumFutureSeconds.push_back(0.0);
        executionScratch.localWatchlistChecked.push_back(0U);
        return nextLocalIndex;
    };

    std::array<double, maximumIndexedSpeciesKey> stackIncomingSpecies{};
    std::vector<double> overflowIncomingSpecies;
    double* incomingSpeciesScratch = stackIncomingSpecies.data();
    if (globalSpeciesCount > stackIncomingSpecies.size()) {
        overflowIncomingSpecies.resize(globalSpeciesCount, 0.0);
        incomingSpeciesScratch = overflowIncomingSpecies.data();
    }

    double previousFinalRemaining = std::numeric_limits<double>::infinity();
    double minimumFinalRemaining = std::numeric_limits<double>::infinity();
    bool hasExecutedAnyInjection = false;

    for (std::size_t stepInCluster = 0U; stepInCluster < clusterInjectionIndices.size(); ++stepInCluster) {
        const std::size_t injectionIndex = clusterInjectionIndices[stepInCluster];
        const auto& injection = positiveInjections[injectionIndex];
        if (hasExecutedAnyInjection) {
            if (!(previousFinalRemaining > injection.spreadDurationSeconds) ||
                surfaceFluidRemainingTimesEqual(previousFinalRemaining, injection.spreadDurationSeconds)) {
                return;
            }
        }
        if (injection.distribution == nullptr || !(injection.emergingFluidVolumeCubicMeters > 0.0)) {
            previousFinalRemaining = injection.spreadDurationSeconds;
            minimumFinalRemaining = std::min(minimumFinalRemaining, injection.spreadDurationSeconds);
            hasExecutedAnyInjection = true;
            continue;
        }
        if (!uniformRheologyInitialized) {
            uniformRheology = injection.rheology;
            uniformRheologyInitialized = true;
        } else if (workspaceHasUniformRheology &&
                   std::memcmp(&uniformRheology, &injection.rheology, sizeof(SurfaceFluidRheologyParameters)) != 0) {
            workspaceHasUniformRheology = false;
        }

        for (std::uint32_t speciesIndex = 0U; speciesIndex < injection.speciesCount; ++speciesIndex) {
            const std::uint32_t globalSlot = injection.activeSpeciesSlots[speciesIndex];
            if (globalSlot < globalSpeciesCount) {
                (void)ensureLocalSpeciesSlot(globalSlot);
            }
        }
        std::ranges::fill(executionScratch.localWatchlistChecked, 0U);
        executionScratch.mobileLocalCells.clear();

        double remainingTimeSeconds = injection.spreadDurationSeconds;
        const auto& distribution = *injection.distribution;
        double maximumMobileThicknessMeters = 0.0;

        for (std::size_t slot = 0U; slot < distribution.sourceCells.size(); ++slot) {
            const std::uint32_t globalCellIndex = distribution.sourceCells[slot];
            const std::uint32_t localIndex = acquireLocalCell(globalCellIndex);
            if (localIndex == speculativeInvalidLocalCell) {
                return;
            }
            coolLocalRetiredCell(localIndex, remainingTimeSeconds, exposedCrustFraction, executionScratch, resultOut);
            const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[globalCellIndex];
            if (!(cellArea > 0.0)) {
                continue;
            }
            const double addedThickness =
                (injection.emergingFluidVolumeCubicMeters * distribution.sourceWeights[slot]) / cellArea;
            if (!(addedThickness > 0.0)) {
                continue;
            }
            const double existingThickness = resultOut.thicknessMeters[localIndex];
            const double combinedThickness = existingThickness + addedThickness;
            if (!(existingThickness > 0.0)) {
                resultOut.temperatureKelvin[localIndex] = injection.sourceTemperatureKelvin;
                resultOut.sourceTemperatureKelvin[localIndex] = injection.sourceTemperatureKelvin;
                resultOut.cellRheology[localIndex] = injection.rheology;
            } else {
                resultOut.temperatureKelvin[localIndex] = (existingThickness * resultOut.temperatureKelvin[localIndex] +
                                                           addedThickness * injection.sourceTemperatureKelvin) /
                                                          combinedThickness;
                resultOut.sourceTemperatureKelvin[localIndex] =
                    (existingThickness * resultOut.sourceTemperatureKelvin[localIndex] +
                     addedThickness * injection.sourceTemperatureKelvin) /
                    combinedThickness;
                if (!surfaceFluidRheologyPrimaryFieldsEqual(resultOut.cellRheology[localIndex], injection.rheology)) {
                    workspaceHasUniformRheology = false;
                    WeightedSurfaceFluidRheologyAccumulator addedRheology{};
                    accumulateWeightedSurfaceFluidRheology(addedRheology, injection.rheology, addedThickness);
                    blendSurfaceFluidCellRheology(resultOut.cellRheology[localIndex], existingThickness, addedRheology,
                                                  combinedThickness);
                }
            }
            const std::size_t localSpeciesCount = resultOut.localActiveSpeciesSlots.size();
            double* cellSpecies =
                resultOut.localSpeciesThicknessMeters.data() + static_cast<std::size_t>(localIndex) * localSpeciesCount;
            for (std::uint32_t speciesIndex = 0U; speciesIndex < injection.speciesCount; ++speciesIndex) {
                const std::uint32_t globalSlot = injection.activeSpeciesSlots[speciesIndex];
                if (globalSlot < globalSpeciesCount) {
                    const auto iterator = std::ranges::lower_bound(resultOut.localActiveSpeciesSlots, globalSlot);
                    const auto localSlot =
                        static_cast<std::size_t>(std::distance(resultOut.localActiveSpeciesSlots.begin(), iterator));
                    cellSpecies[localSlot] += addedThickness * injection.speciesVolumeFractions[speciesIndex];
                }
            }
            double updatedThickness = 0.0;
            for (std::size_t localSlot = 0U; localSlot < localSpeciesCount; ++localSlot) {
                updatedThickness += cellSpecies[localSlot];
            }
            resultOut.thicknessMeters[localIndex] = updatedThickness;
            resultOut.freeSurfaceMeters[localIndex] =
                executionScratch.localCellGeometry[localIndex].bedElevationMeters + updatedThickness;
            const bool newlyMobile =
                updatedThickness > 1.0e-6 &&
                resultOut.temperatureKelvin[localIndex] > resultOut.cellRheology[localIndex].lockupTemperatureKelvin;
            if (newlyMobile && executionScratch.localIsMobile[localIndex] == 0U) {
                executionScratch.localIsMobile[localIndex] = 1U;
                executionScratch.localOwned[localIndex] = 1U;
                resultOut.retiredRemainingTimeSeconds[localIndex] = -1.0;
                executionScratch.mobileLocalCells.push_back(localIndex);
            }
            if (executionScratch.localIsMobile[localIndex] != 0U) {
                maximumMobileThicknessMeters = std::max(maximumMobileThicknessMeters, updatedThickness);
            }
        }

        if (executionScratch.mobileLocalCells.empty()) {
            previousFinalRemaining = remainingTimeSeconds;
            minimumFinalRemaining = std::min(minimumFinalRemaining, remainingTimeSeconds);
            hasExecutedAnyInjection = true;
            continue;
        }
        if (!areMobileSourceCellsConnected(executionScratch, resultOut.localToGlobalCells.size())) {
            return;
        }

        const std::span<const std::size_t> clusterExecutedInjections = clusterInjectionIndices.first(stepInCluster);
        std::uint32_t remainingSubsteps = maximumSubsteps;
        while (remainingSubsteps > 0U && remainingTimeSeconds > 0.0 && !executionScratch.mobileLocalCells.empty()) {
            double segmentEndRemaining = 0.0;
            for (const std::uint32_t localIndex : executionScratch.mobileLocalCells) {
                if (executionScratch.localWatchlistChecked[localIndex] == 0U) {
                    double maximumFutureSeconds = 0.0;
                    if (!evaluateCellNeighborhoodWatchlist(
                            localIndex, injectionIndex, startCursor, clusterExecutedInjections, positiveInjections,
                            watchlist, injectionConsumed, executionScratch, resultOut, maximumFutureSeconds)) {
                        return;
                    }
                    executionScratch.localWatchlistMaximumFutureSeconds[localIndex] = maximumFutureSeconds;
                    executionScratch.localWatchlistChecked[localIndex] = 1U;
                }
                const double cellFutureSeconds = executionScratch.localWatchlistMaximumFutureSeconds[localIndex];
                if (cellFutureSeconds > remainingTimeSeconds ||
                    (cellFutureSeconds > 0.0 &&
                     surfaceFluidRemainingTimesEqual(cellFutureSeconds, remainingTimeSeconds))) {
                    return;
                }
                segmentEndRemaining = std::max(segmentEndRemaining, cellFutureSeconds);
            }

            const double remainingDurationSeconds = remainingTimeSeconds - segmentEndRemaining;
            if (!(remainingDurationSeconds > 0.0)) {
                if (segmentEndRemaining > 0.0) {
                    return;
                }
                remainingTimeSeconds = segmentEndRemaining;
                continue;
            }

            const double significantCoolingThicknessFloor = std::max(0.05 * maximumMobileThicknessMeters, 0.25);
            const double minimumProgressSeconds =
                std::numeric_limits<double>::epsilon() * std::max(remainingTimeSeconds, 1.0);
            double minimumSubstepSeconds = remainingDurationSeconds;

            const double* freeSurfaceData = resultOut.freeSurfaceMeters.data();
            const LocalSurfaceFluidCellGeometry* cellGeometryData = executionScratch.localCellGeometry.data();
            const LocalSurfaceFluidNeighborSlot* neighborsData = executionScratch.localNeighbors.data();

            for (const std::uint32_t localIndex : executionScratch.mobileLocalCells) {
                const auto& cellGeometry = cellGeometryData[localIndex];
                const auto& rheology =
                    workspaceHasUniformRheology ? uniformRheology : resultOut.cellRheology[localIndex];
                const double thicknessMeters = resultOut.thicknessMeters[localIndex];
                const double temperatureKelvin = resultOut.temperatureKelvin[localIndex];
                const double gravity = cellGeometry.clampedGravityMetersPerSecondSquared;
                const double viscousMobility =
                    computeSurfaceFluidViscousMobility(rheology, thicknessMeters, temperatureKelvin, gravity);
                const double freeSurfaceMeters = freeSurfaceData[localIndex];
                const std::size_t localSlotBase =
                    static_cast<std::size_t>(localIndex) * maximumSurfaceFluidNeighborSlots;
                const LocalSurfaceFluidNeighborSlot* neighbors = neighborsData + localSlotBase;
                double* slotRates = executionScratch.localSlotOutflowRates.data() + localSlotBase;
                double totalRate = 0.0;
                for (std::uint8_t slot = 0U; slot < cellGeometry.neighborCount; ++slot) {
                    const auto& neighbor = neighbors[slot];
                    const double neighborFreeSurface = (neighbor.neighborLocalIndex != speculativeInvalidLocalCell)
                                                           ? freeSurfaceData[neighbor.neighborLocalIndex]
                                                           : neighbor.externalFreeSurfaceMeters;
                    const double headDropMeters = freeSurfaceMeters - neighborFreeSurface;
                    if (headDropMeters > 0.0) {
                        const SurfaceFluidOutflowNeighborEdge edge{
                            .neighborCellIndex = neighbor.neighborGlobalIndex,
                            .edgeWidthMeters = neighbor.edgeWidthMeters,
                            .edgeWidthOverCenterDistance = neighbor.edgeWidthOverCenterDistance,
                        };
                        const double discharge = computeSurfaceFluidEdgeDischarge(viscousMobility, thicknessMeters,
                                                                                  gravity, headDropMeters, edge);
                        slotRates[slot] = discharge;
                        totalRate += discharge;
                    } else {
                        slotRates[slot] = 0.0;
                    }
                }
                executionScratch.localOutflowRates[localIndex] = totalRate;
                updateSurfaceFluidCellSubstepLimit(rheology, cellGeometry.cellAreaSquareMeters, thicknessMeters,
                                                   temperatureKelvin, cellGeometry.ambientSkinFourthPower, totalRate,
                                                   significantCoolingThicknessFloor, exposedCrustFraction,
                                                   minimumSubstepSeconds);
            }

            if (!(minimumSubstepSeconds > 0.0)) {
                break;
            }
            const double substepSeconds =
                std::min(remainingDurationSeconds, std::max(minimumSubstepSeconds, minimumProgressSeconds));

            ++substepStamp;
            executionScratch.updatedLocalCells.clear();
            for (const std::uint32_t localIndex : executionScratch.mobileLocalCells) {
                const double totalRate = executionScratch.localOutflowRates[localIndex];
                const double thicknessMeters = resultOut.thicknessMeters[localIndex];
                if (totalRate > 0.0 && thicknessMeters > 0.0) {
                    const double cellVolume =
                        executionScratch.localCellGeometry[localIndex].cellAreaSquareMeters * thicknessMeters;
                    const double outflowScale = (totalRate * substepSeconds > 0.45 * cellVolume)
                                                    ? ((0.45 * cellVolume) / (totalRate * substepSeconds))
                                                    : 1.0;
                    executionScratch.localDonorScalars[localIndex] = SurfaceFluidDonorScalarState{
                        .scaledSubstepFactor = outflowScale * substepSeconds,
                        .inverseThicknessPerMeter = 1.0 / thicknessMeters,
                        .temperatureKelvin = resultOut.temperatureKelvin[localIndex],
                        .sourceTemperatureKelvin = resultOut.sourceTemperatureKelvin[localIndex],
                    };
                } else {
                    executionScratch.localDonorScalars[localIndex].scaledSubstepFactor = 0.0;
                }
                if (executionScratch.localUpdatedStamp[localIndex] != substepStamp) {
                    executionScratch.localUpdatedStamp[localIndex] = substepStamp;
                    executionScratch.updatedLocalCells.push_back(localIndex);
                }
                if (executionScratch.localDonorScalars[localIndex].scaledSubstepFactor > 0.0) {
                    const std::uint8_t neighborCount = executionScratch.localCellGeometry[localIndex].neighborCount;
                    const std::size_t localSlotBase =
                        static_cast<std::size_t>(localIndex) * maximumSurfaceFluidNeighborSlots;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        if (executionScratch.localSlotOutflowRates[localSlotBase + slot] > 0.0) {
                            std::uint32_t neighborLocal =
                                executionScratch.localNeighbors[localSlotBase + slot].neighborLocalIndex;
                            if (neighborLocal == speculativeInvalidLocalCell) {
                                neighborLocal = acquireLocalCell(
                                    executionScratch.localNeighbors[localSlotBase + slot].neighborGlobalIndex);
                                if (neighborLocal == speculativeInvalidLocalCell) {
                                    return;
                                }
                            }
                            if (executionScratch.localUpdatedStamp[neighborLocal] != substepStamp) {
                                executionScratch.localUpdatedStamp[neighborLocal] = substepStamp;
                                executionScratch.updatedLocalCells.push_back(neighborLocal);
                            }
                        }
                    }
                }
            }

            const std::size_t localSpeciesCount = resultOut.localActiveSpeciesSlots.size();
            const std::size_t updatedCount = executionScratch.updatedLocalCells.size();
            executionScratch.nextThickness.resize(updatedCount);
            executionScratch.nextFreeSurface.resize(updatedCount);
            executionScratch.nextMixedTemperature.resize(updatedCount);
            executionScratch.nextAmbientTemperature.resize(updatedCount);
            executionScratch.nextSourceTemperature.resize(updatedCount);
            executionScratch.nextCooledTemperature.resize(updatedCount);
            if (localSpeciesCount > 1U) {
                executionScratch.nextLocalSpecies.resize(updatedCount * localSpeciesCount);
            }
            if (!workspaceHasUniformRheology) {
                executionScratch.nextDensity.resize(updatedCount);
                executionScratch.nextEffectiveHeatCapacity.resize(updatedCount);
                executionScratch.nextEmissivity.resize(updatedCount);
                executionScratch.nextRheology.resize(updatedCount);
                executionScratch.nextRheologyChanged.resize(updatedCount);
            }

            for (const std::uint32_t localIndex : executionScratch.updatedLocalCells) {
                coolLocalRetiredCell(localIndex, remainingTimeSeconds, exposedCrustFraction, executionScratch,
                                     resultOut);
            }

            switch (localSpeciesCount) {
            case 1U:
                gatherSpeculativeSubstepCells<1U>(1U, workspaceHasUniformRheology, incomingSpeciesScratch,
                                                  executionScratch, resultOut);
                break;
            case 2U:
                gatherSpeculativeSubstepCells<2U>(2U, workspaceHasUniformRheology, incomingSpeciesScratch,
                                                  executionScratch, resultOut);
                break;
            case 3U:
                gatherSpeculativeSubstepCells<3U>(3U, workspaceHasUniformRheology, incomingSpeciesScratch,
                                                  executionScratch, resultOut);
                break;
            case 4U:
                gatherSpeculativeSubstepCells<4U>(4U, workspaceHasUniformRheology, incomingSpeciesScratch,
                                                  executionScratch, resultOut);
                break;
            case 5U:
                gatherSpeculativeSubstepCells<5U>(5U, workspaceHasUniformRheology, incomingSpeciesScratch,
                                                  executionScratch, resultOut);
                break;
            case 6U:
                gatherSpeculativeSubstepCells<6U>(6U, workspaceHasUniformRheology, incomingSpeciesScratch,
                                                  executionScratch, resultOut);
                break;
            default:
                gatherSpeculativeSubstepCells<0U>(localSpeciesCount, workspaceHasUniformRheology,
                                                  incomingSpeciesScratch, executionScratch, resultOut);
                break;
            }

            if (workspaceHasUniformRheology) {
                coolSurfaceFluidRadiativelyUniformVectorized(
                    executionScratch.nextMixedTemperature.data(), executionScratch.nextAmbientTemperature.data(),
                    executionScratch.nextThickness.data(), uniformRheology.fluidDensityKilogramsPerCubicMeter,
                    uniformRheology.effectiveHeatCapacityJoulesPerKilogramKelvin, uniformRheology.thermalEmissivity,
                    updatedCount, exposedCrustFraction, substepSeconds, executionScratch.nextCooledTemperature.data());
            } else {
                coolSurfaceFluidRadiativelyVectorized(
                    executionScratch.nextMixedTemperature.data(), executionScratch.nextAmbientTemperature.data(),
                    executionScratch.nextThickness.data(), executionScratch.nextDensity.data(),
                    executionScratch.nextEffectiveHeatCapacity.data(), executionScratch.nextEmissivity.data(),
                    updatedCount, exposedCrustFraction, substepSeconds, executionScratch.nextCooledTemperature.data());
            }

            const double nextRemaining = (substepSeconds >= remainingDurationSeconds)
                                             ? segmentEndRemaining
                                             : std::max(0.0, remainingTimeSeconds - substepSeconds);
            remainingTimeSeconds = nextRemaining;
            --remainingSubsteps;
            resultOut.maximumElapsedSpreadSeconds =
                std::max(resultOut.maximumElapsedSpreadSeconds, safeMaximumSpreadTimeSeconds - nextRemaining);

            switch (localSpeciesCount) {
            case 1U:
                maximumMobileThicknessMeters = commitSpeculativeSubstepCells<1U>(
                    1U, workspaceHasUniformRheology, uniformRheology, nextRemaining, executionScratch, resultOut);
                break;
            case 2U:
                maximumMobileThicknessMeters = commitSpeculativeSubstepCells<2U>(
                    2U, workspaceHasUniformRheology, uniformRheology, nextRemaining, executionScratch, resultOut);
                break;
            case 3U:
                maximumMobileThicknessMeters = commitSpeculativeSubstepCells<3U>(
                    3U, workspaceHasUniformRheology, uniformRheology, nextRemaining, executionScratch, resultOut);
                break;
            case 4U:
                maximumMobileThicknessMeters = commitSpeculativeSubstepCells<4U>(
                    4U, workspaceHasUniformRheology, uniformRheology, nextRemaining, executionScratch, resultOut);
                break;
            case 5U:
                maximumMobileThicknessMeters = commitSpeculativeSubstepCells<5U>(
                    5U, workspaceHasUniformRheology, uniformRheology, nextRemaining, executionScratch, resultOut);
                break;
            case 6U:
                maximumMobileThicknessMeters = commitSpeculativeSubstepCells<6U>(
                    6U, workspaceHasUniformRheology, uniformRheology, nextRemaining, executionScratch, resultOut);
                break;
            default:
                maximumMobileThicknessMeters =
                    commitSpeculativeSubstepCells<0U>(localSpeciesCount, workspaceHasUniformRheology, uniformRheology,
                                                      nextRemaining, executionScratch, resultOut);
                break;
            }
        }

        if (!executionScratch.mobileLocalCells.empty()) {
            std::ranges::sort(
                executionScratch.mobileLocalCells, [&](std::uint32_t leftLocal, std::uint32_t rightLocal) noexcept {
                    return resultOut.localToGlobalCells[leftLocal] < resultOut.localToGlobalCells[rightLocal];
                });
            world::CompensatedSum unfinishedVolume{};
            const bool hasUnfinishedTime = remainingTimeSeconds > 0.0;
            for (const std::uint32_t localIndex : executionScratch.mobileLocalCells) {
                if (hasUnfinishedTime) {
                    world::accumulate(unfinishedVolume,
                                      resultOut.thicknessMeters[localIndex] *
                                          executionScratch.localCellGeometry[localIndex].cellAreaSquareMeters);
                }
                executionScratch.localIsMobile[localIndex] = 0U;
                executionScratch.localOwned[localIndex] = 0U;
                resultOut.retiredRemainingTimeSeconds[localIndex] = remainingTimeSeconds;
            }
            if (hasUnfinishedTime) {
                resultOut.unfinishedRetirements.push_back(SpeculativeUnfinishedRetirement{
                    .unfinishedVolumeCubicMeters = world::combined(unfinishedVolume),
                    .unfinishedRemainingTimeSeconds = remainingTimeSeconds,
                    .firstUnfinishedMobileGlobalCell =
                        resultOut.localToGlobalCells[executionScratch.mobileLocalCells.front()],
                });
            }
            executionScratch.mobileLocalCells.clear();
        }

        previousFinalRemaining = remainingTimeSeconds;
        minimumFinalRemaining = std::min(minimumFinalRemaining, remainingTimeSeconds);
        hasExecutedAnyInjection = true;
    }

    resultOut.minimumFinalRemainingTimeSeconds = hasExecutedAnyInjection ? minimumFinalRemaining : 0.0;
    resultOut.aborted = false;
}

} // namespace derivean::simulation::crustalSurface
