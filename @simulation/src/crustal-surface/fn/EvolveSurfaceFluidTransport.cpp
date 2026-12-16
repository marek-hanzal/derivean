// Cohesive L_surface multi-species surface fluid transport orchestrator (~290 lines): canonical source ordering,
// read-only permeability/volatile evaluation, joint gravity-current solve, and parallel deterministic commit.
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/SurfaceFluidThermalCommit.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>

namespace derivean::simulation::crustalSurface {

SurfaceFluidTransportSummary evolveSurfaceFluidTransport(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                         const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                                                         const SpeciesPropertyLookup& lookup,
                                                         std::span<const SurfaceFluidSourceRecord> fluidSources,
                                                         std::span<const double> surfaceGravityMetersPerSecondSquared,
                                                         double stepDurationSeconds,
                                                         const CrustalSurfaceConfiguration& configuration,
                                                         CrustalSurfaceState& stateInOut,
                                                         bool decayPriorResidualHeatFlux, core::WorkQueue* workQueue) {
    SurfaceFluidTransportSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquaredSquareMeters = planetRadiusMeters * planetRadiusMeters;

    if (decayPriorResidualHeatFlux) {
        decayResidualSurfaceFluidHeatFlux(lookup, stepDurationSeconds, stateInOut, workQueue);
    }
    if (fluidSources.empty()) {
        summary.anySurfaceCapCompacted = compactSurfaceCapStratigraphy(lookup, stateInOut, workQueue);
        return summary;
    }

    // Canonicalize source ordering so simultaneous permutations A->B vs B->A produce bitwise identical results.
    std::vector<std::size_t> sourceOrder(fluidSources.size());
    std::iota(sourceOrder.begin(), sourceOrder.end(), 0U);
    std::ranges::sort(sourceOrder, [&](std::size_t leftIndex, std::size_t rightIndex) noexcept {
        const auto& left = fluidSources[leftIndex];
        const auto& right = fluidSources[rightIndex];
        const double leftSpread = resolveSurfaceFluidSpreadDurationSeconds(left, stepDurationSeconds);
        const double rightSpread = resolveSurfaceFluidSpreadDurationSeconds(right, stepDurationSeconds);
        if (leftSpread != rightSpread) {
            return leftSpread > rightSpread;
        }
        if (left.mantleColumnIndex != right.mantleColumnIndex) {
            return left.mantleColumnIndex < right.mantleColumnIndex;
        }
        if (left.emergingFluidVolumeCubicMeters != right.emergingFluidVolumeCubicMeters) {
            return left.emergingFluidVolumeCubicMeters < right.emergingFluidVolumeCubicMeters;
        }
        if (left.sourceFluidTemperatureKelvin != right.sourceFluidTemperatureKelvin) {
            return left.sourceFluidTemperatureKelvin < right.sourceFluidTemperatureKelvin;
        }
        if (left.dominantFluidComponent != right.dominantFluidComponent) {
            return left.dominantFluidComponent < right.dominantFluidComponent;
        }
        return left.exsolvedVolatileVolumeCubicMeters < right.exsolvedVolatileVolumeCubicMeters;
    });

    // Pass 1 (strictly read-only on pre-commit stateInOut): evaluate permeability distributions, basal return factors,
    // and volatile condensation deposits against the shared pre-commit snapshot, and collect active refractory species.
    std::vector<SurfaceFluidPermeabilityDistribution> distributions(fluidSources.size());
    std::vector<PendingVolatileCondensationDeposit> pendingVolatileDeposits;
    std::vector<double> basalRetentionByCell;
    std::vector<std::uint32_t> basalTouchedCells;
    std::vector<std::uint8_t> activeSpeciesKeys;
    std::array<SurfaceFluidSpeciesComponent, maximumSurfaceFluidSpeciesCount> scratchSpecies{};
    std::vector<std::array<SurfaceFluidSpeciesComponent, maximumSurfaceFluidSpeciesCount>> resolvedSpeciesBySource(
        fluidSources.size());
    std::vector<std::uint32_t> resolvedSpeciesCountBySource(fluidSources.size(), 0U);
    world::CompensatedSum totalRequestedVolatileVolume{};
    world::CompensatedSum totalRequestedFluidVolume{};
    double maximumSpreadTimeSeconds = 0.0;

    for (const std::size_t sourceIndex : sourceOrder) {
        const auto& record = fluidSources[sourceIndex];
        if (record.mantleColumnIndex >= mapping.mantleColumnCount) {
            continue;
        }
        const std::uint32_t childBegin = mapping.surfaceChildrenOffsetsByMantleColumn[record.mantleColumnIndex];
        const std::uint32_t childEnd = mapping.surfaceChildrenOffsetsByMantleColumn[record.mantleColumnIndex + 1U];
        const std::span<const std::uint32_t> childCells(mapping.surfaceChildrenByMantleColumn.data() + childBegin,
                                                        childEnd - childBegin);
        if (childCells.empty()) {
            continue;
        }

        const double basalReturnFraction = std::clamp(record.basalReturnFraction, 0.0, 0.49);
        if (basalReturnFraction > 0.0) {
            if (basalRetentionByCell.empty()) {
                basalRetentionByCell.assign(cellCount, 1.0);
            }
            const double retentionFactor = 1.0 - basalReturnFraction;
            for (const std::uint32_t childCell : childCells) {
                if (basalRetentionByCell[childCell] == 1.0) {
                    basalTouchedCells.push_back(childCell);
                }
                basalRetentionByCell[childCell] *= retentionFactor;
            }
        }

        distributions[sourceIndex] = distributeBuoyantFluidByPermeability(surfaceGrid, childCells, stateInOut);
        if (record.condensableVolatileComponent != 0U && record.exsolvedVolatileVolumeCubicMeters > 0.0) {
            world::accumulate(totalRequestedVolatileVolume, record.exsolvedVolatileVolumeCubicMeters);
            accumulateExsolvedVolatileCondensation(surfaceGrid, radiusSquaredSquareMeters, distributions[sourceIndex],
                                                   record, stateInOut, pendingVolatileDeposits);
        }

        if (record.emergingFluidVolumeCubicMeters > 0.0 && !distributions[sourceIndex].sourceCells.empty()) {
            const std::uint32_t speciesCount = resolveSourceRefractorySpecies(record, lookup, scratchSpecies);
            resolvedSpeciesBySource[sourceIndex] = scratchSpecies;
            resolvedSpeciesCountBySource[sourceIndex] = speciesCount;
            for (std::uint32_t index = 0U; index < speciesCount; ++index) {
                const std::uint8_t key = scratchSpecies[index].speciesKey;
                if (std::ranges::find(activeSpeciesKeys, key) == activeSpeciesKeys.end()) {
                    activeSpeciesKeys.push_back(key);
                }
            }
            world::accumulate(totalRequestedFluidVolume, record.emergingFluidVolumeCubicMeters);
            maximumSpreadTimeSeconds = std::max(maximumSpreadTimeSeconds,
                                                resolveSurfaceFluidSpreadDurationSeconds(record, stepDurationSeconds));
        }
    }

    if (!basalTouchedCells.empty()) {
        scaleLayerMultiSpeciesCells(stateInOut, lowerCrustLayerIndex, basalTouchedCells, basalRetentionByCell);
    }
    summary.totalRequestedVolatileVolumeCubicMeters = world::combined(totalRequestedVolatileVolume);
    summary.totalCondensedVolatileVolumeCubicMeters = commitAccumulatedVolatileCondensation(
        surfaceGrid, radiusSquaredSquareMeters, pendingVolatileDeposits, stateInOut);
    summary.totalUncondensedVolatileVolumeCubicMeters = std::max(
        0.0, summary.totalRequestedVolatileVolumeCubicMeters - summary.totalCondensedVolatileVolumeCubicMeters);
    summary.totalRequestedFluidVolumeCubicMeters = world::combined(totalRequestedFluidVolume);

    if (!activeSpeciesKeys.empty() && summary.totalRequestedFluidVolumeCubicMeters > 0.0) {
        std::ranges::sort(activeSpeciesKeys);
        const std::size_t activeSpeciesCount = activeSpeciesKeys.size();
        const double lockupFraction = std::clamp(configuration.surfaceFluidLockupCrystalFraction, 0.25, 0.90);

        std::vector<SurfaceFluidScheduledInjection> injections;
        injections.reserve(sourceOrder.size());
        for (const std::size_t sourceIndex : sourceOrder) {
            const std::uint32_t speciesCount = resolvedSpeciesCountBySource[sourceIndex];
            if (speciesCount == 0U) {
                continue;
            }
            const auto& record = fluidSources[sourceIndex];
            const double spreadDuration = resolveSurfaceFluidSpreadDurationSeconds(record, stepDurationSeconds);
            SurfaceFluidScheduledInjection injection{
                .injectTimeSeconds = std::max(0.0, maximumSpreadTimeSeconds - spreadDuration),
                .spreadDurationSeconds = spreadDuration,
                .sourceTemperatureKelvin = std::max(record.sourceFluidTemperatureKelvin, 1.0),
                .emergingFluidVolumeCubicMeters = record.emergingFluidVolumeCubicMeters,
                .rheology = buildSurfaceFluidRecordRheology(record, lockupFraction),
                .speciesCount = speciesCount,
                .distribution = &distributions[sourceIndex],
            };
            for (std::uint32_t index = 0U; index < speciesCount; ++index) {
                const auto& entry = resolvedSpeciesBySource[sourceIndex][index];
                const auto iterator = std::ranges::lower_bound(activeSpeciesKeys, entry.speciesKey);
                injection.activeSpeciesSlots[index] =
                    static_cast<std::uint32_t>(std::distance(activeSpeciesKeys.begin(), iterator));
                injection.speciesVolumeFractions[index] = entry.volumeFraction;
            }
            injections.push_back(injection);
        }

        SurfaceFluidTransportWorkspace workspace{
            .thicknessMeters = std::vector<double>(cellCount, 0.0),
            .temperatureKelvin = std::vector<double>(cellCount, 0.0),
            .sourceTemperatureKelvin = std::vector<double>(cellCount, 0.0),
            .cellRheology = std::vector<SurfaceFluidRheologyParameters>(cellCount),
            .activeSpeciesCount = activeSpeciesCount,
            .speciesThicknessMeters =
                std::vector<double>(static_cast<std::size_t>(cellCount) * activeSpeciesCount, 0.0),
            .isActive = std::vector<std::uint8_t>(cellCount, 0U),
        };

        // Pass 2: solve mobile sources with per-component local CFL budgets and dynamic edge-contact merging
        // on the shared pre-commit topographic elevation snapshot.
        const SurfaceFluidGravityCurrentOutcome transportOutcome =
            advanceSurfaceFluidGravityCurrent(surfaceGrid, planetRadiusMeters, radiusSquaredSquareMeters, injections,
                                              surfaceGravityMetersPerSecondSquared, maximumSpreadTimeSeconds,
                                              configuration, stateInOut, workspace, workQueue);
        summary.unfinishedMobileFluidVolumeCubicMeters = transportOutcome.unfinishedMobileFluidVolumeCubicMeters;
        summary.unfinishedSpreadDurationSeconds = transportOutcome.unfinishedSpreadDurationSeconds;
        summary.unfinishedFluidComponentCount = transportOutcome.unfinishedFluidComponentCount;
        summary.unspreadPositiveDurationSourceCount = transportOutcome.unspreadPositiveDurationSourceCount;

        constexpr std::size_t commitChunkSize = 2048U;
        const std::size_t activeCellCount = workspace.activeCells.size();
        const std::size_t chunkCount = (activeCellCount + commitChunkSize - 1U) / commitChunkSize;
        const auto capSlotLookup =
            buildLayerMultiSpeciesSlotLookup(stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex], cellCount);
        std::vector<world::CompensatedSum> chunkTotalVolumes(chunkCount);
        std::vector<world::CompensatedSum> chunkSpeciesVolumes(chunkCount * activeSpeciesCount);
        std::vector<std::uint32_t> chunkWettedCounts(chunkCount, 0U);
        std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkCapUpdates(chunkCount);

        const auto commitChunk = [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * commitChunkSize;
            const std::size_t end = std::min(begin + commitChunkSize, activeCellCount);
            std::vector<SpeciesThicknessContribution> cellSpeciesContributions(activeSpeciesCount);
            world::CompensatedSum localTotalVolume{};
            std::uint32_t localWettedCount = 0U;
            world::CompensatedSum* localSpeciesSums = chunkSpeciesVolumes.data() + chunkIndex * activeSpeciesCount;
            auto& localCapUpdates = chunkCapUpdates[chunkIndex];

            for (std::size_t index = begin; index < end; ++index) {
                const std::uint32_t cellIndex = workspace.activeCells[index];
                const double depositedThickness = workspace.thicknessMeters[cellIndex];
                const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                if (!(depositedThickness > 0.0) || !(cellArea > 0.0)) {
                    continue;
                }
                const double* cellSpecies =
                    workspace.speciesThicknessMeters.data() + static_cast<std::size_t>(cellIndex) * activeSpeciesCount;
                for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
                    const std::uint8_t key = activeSpeciesKeys[activeSlot];
                    const double speciesThickness = cellSpecies[activeSlot];
                    cellSpeciesContributions[activeSlot] = SpeciesThicknessContribution{
                        .speciesKey = key,
                        .thicknessMeters = speciesThickness,
                    };
                    if (key < maximumIndexedSpeciesKey && speciesThickness > 0.0) {
                        world::accumulate(localSpeciesSums[activeSlot], speciesThickness * cellArea);
                    }
                }
                world::accumulate(localTotalVolume, depositedThickness * cellArea);
                ++localWettedCount;
                const std::uint32_t existingCapSlot =
                    capSlotLookup.empty() ? invalidStratigraphyInventorySlot : capSlotLookup[cellIndex];
                commitDepositedSurfaceFluidCell(workspace.cellRheology[cellIndex], cellSpeciesContributions, cellIndex,
                                                depositedThickness, workspace.sourceTemperatureKelvin[cellIndex],
                                                stepDurationSeconds, stateInOut, localCapUpdates, existingCapSlot,
                                                true);
            }
            chunkTotalVolumes[chunkIndex] = localTotalVolume;
            chunkWettedCounts[chunkIndex] = localWettedCount;
        };

        if (workQueue != nullptr && chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, commitChunk);
        } else {
            for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                commitChunk(chunkIndex);
            }
        }
        applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex],
                                             chunkCapUpdates);

        world::CompensatedSum totalEmplacedFluidVolume{};
        std::array<world::CompensatedSum, maximumIndexedSpeciesKey> emplacedSpeciesSums{};
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            world::accumulate(totalEmplacedFluidVolume, world::combined(chunkTotalVolumes[chunkIndex]));
            summary.wettedCellCount += chunkWettedCounts[chunkIndex];
            for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
                const std::uint8_t key = activeSpeciesKeys[activeSlot];
                if (key < maximumIndexedSpeciesKey) {
                    world::accumulate(
                        emplacedSpeciesSums[key],
                        world::combined(chunkSpeciesVolumes[chunkIndex * activeSpeciesCount + activeSlot]));
                }
            }
        }

        summary.totalEmplacedFluidVolumeCubicMeters = world::combined(totalEmplacedFluidVolume);
        for (std::uint32_t key = 0U; key < maximumIndexedSpeciesKey; ++key) {
            summary.emplacedVolumeBySpeciesCubicMeters[key] = world::combined(emplacedSpeciesSums[key]);
        }
        summary.relativeVolumeConservationError =
            std::abs(summary.totalEmplacedFluidVolumeCubicMeters - summary.totalRequestedFluidVolumeCubicMeters) /
            summary.totalRequestedFluidVolumeCubicMeters;
    }

    // Uniform per-step Surface Cap compaction across all cells (independent of whether a fluid deposit occurred).
    summary.anySurfaceCapCompacted = compactSurfaceCapStratigraphy(lookup, stateInOut, workQueue);
    return summary;
}

} // namespace derivean::simulation::crustalSurface
