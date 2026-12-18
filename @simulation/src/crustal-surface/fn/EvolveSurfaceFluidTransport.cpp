// Cohesive L_surface multi-species surface fluid transport orchestrator (~556 lines): canonical source ordering,
// co-eruption province synchronization, permeability evaluation, joint gravity-current solve, pending carry-over, and
// deterministic commit.
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"

#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"
#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/SurfaceFluidThermalCommit.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <queue>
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
    const bool hasPendingMobileFluid = !stateInOut.pendingMobileSurfaceFluid.cells.empty();
    if (fluidSources.empty() && (!hasPendingMobileFluid || !(stepDurationSeconds > 0.0))) {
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
    world::CompensatedSum priorPendingFluidVolume{};
    double maximumSpreadTimeSeconds = 0.0;

    if (hasPendingMobileFluid) {
        const auto& pendingInventory = stateInOut.pendingMobileSurfaceFluid;
        for (std::size_t slot = 0U; slot < pendingInventory.cells.size(); ++slot) {
            const auto& pendingCell = pendingInventory.cells[slot];
            if (pendingCell.cellIndex >= cellCount || !(pendingCell.thicknessMeters > 0.0) ||
                slot + 1U >= pendingInventory.speciesEntryOffsets.size()) {
                continue;
            }
            const double cellArea =
                radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[pendingCell.cellIndex];
            if (!(cellArea > 0.0)) {
                continue;
            }
            const std::uint32_t beginOffset = pendingInventory.speciesEntryOffsets[slot];
            const std::uint32_t endOffset = pendingInventory.speciesEntryOffsets[slot + 1U];
            double speciesThicknessSum = 0.0;
            for (std::uint32_t entryIndex = beginOffset; entryIndex < endOffset; ++entryIndex) {
                const auto& entry = pendingInventory.speciesEntries[entryIndex];
                if (entry.speciesKey == 0U || !(entry.thicknessMeters > 0.0)) {
                    continue;
                }
                if (std::ranges::find(activeSpeciesKeys, entry.speciesKey) == activeSpeciesKeys.end()) {
                    activeSpeciesKeys.push_back(entry.speciesKey);
                }
                speciesThicknessSum += entry.thicknessMeters;
            }
            if (speciesThicknessSum > 0.0) {
                world::accumulate(priorPendingFluidVolume, speciesThicknessSum * cellArea);
                maximumSpreadTimeSeconds =
                    std::max(maximumSpreadTimeSeconds, std::max(pendingCell.remainingSpreadDurationSeconds, 0.0));
            }
        }
    }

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

        const bool hasBarycentricSupport = mapping.barycentricSupportOffsetsByMantleColumn.size() ==
                                           static_cast<std::size_t>(mapping.mantleColumnCount) + 1U;
        std::span<const std::uint32_t> supportCells = childCells;
        std::span<const double> supportWeights{};
        if (hasBarycentricSupport) {
            const std::uint32_t supportBegin =
                mapping.barycentricSupportOffsetsByMantleColumn[record.mantleColumnIndex];
            const std::uint32_t supportEnd =
                mapping.barycentricSupportOffsetsByMantleColumn[record.mantleColumnIndex + 1U];
            if (supportEnd > supportBegin) {
                supportCells = std::span<const std::uint32_t>(
                    mapping.barycentricSupportCellsByMantleColumn.data() + supportBegin, supportEnd - supportBegin);
                const auto& supportWeightStorage = mapping.areaPreservingSupportWeightsByMantleColumn.size() ==
                                                           mapping.barycentricSupportCellsByMantleColumn.size()
                                                       ? mapping.areaPreservingSupportWeightsByMantleColumn
                                                       : mapping.barycentricSupportWeightsByMantleColumn;
                supportWeights =
                    std::span<const double>(supportWeightStorage.data() + supportBegin, supportEnd - supportBegin);
            }
        }

        const double basalReturnFraction = std::clamp(record.basalReturnFraction, 0.0, 0.49);
        if (basalReturnFraction > 0.0) {
            if (basalRetentionByCell.empty()) {
                basalRetentionByCell.assign(cellCount, 1.0);
            }
            if (!supportWeights.empty()) {
                for (std::size_t supportSlot = 0U; supportSlot < supportCells.size(); ++supportSlot) {
                    const std::uint32_t cellIndex = supportCells[supportSlot];
                    const double weight = std::clamp(supportWeights[supportSlot], 0.0, 1.0);
                    const double weightedReturn = std::clamp(basalReturnFraction * weight, 0.0, 0.49);
                    if (!(weightedReturn > 0.0)) {
                        continue;
                    }
                    if (basalRetentionByCell[cellIndex] == 1.0) {
                        basalTouchedCells.push_back(cellIndex);
                    }
                    basalRetentionByCell[cellIndex] *= (1.0 - weightedReturn);
                }
            } else {
                const double retentionFactor = 1.0 - basalReturnFraction;
                for (const std::uint32_t childCell : childCells) {
                    if (basalRetentionByCell[childCell] == 1.0) {
                        basalTouchedCells.push_back(childCell);
                    }
                    basalRetentionByCell[childCell] *= retentionFactor;
                }
            }
        }

        distributions[sourceIndex] =
            distributeBuoyantFluidByPermeability(surfaceGrid, supportCells, stateInOut, supportWeights);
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

    const bool trackProvenance = isCrustalProvenanceActive(stateInOut.provenanceState, cellCount);
    if (!basalTouchedCells.empty()) {
        scaleLayerMultiSpeciesCells(stateInOut, lowerCrustLayerIndex, basalTouchedCells, basalRetentionByCell);
        if (trackProvenance) {
            for (const std::uint32_t cellIndex : basalTouchedCells) {
                scaleProvenanceReservoirCellAndCreditExit(stateInOut.provenanceState,
                                                          provenanceLowerCrustReservoirIndex, cellIndex,
                                                          basalRetentionByCell[cellIndex], true);
            }
        }
    }
    summary.totalRequestedVolatileVolumeCubicMeters = world::combined(totalRequestedVolatileVolume);
    summary.totalCondensedVolatileVolumeCubicMeters = commitAccumulatedVolatileCondensation(
        surfaceGrid, radiusSquaredSquareMeters, pendingVolatileDeposits, stateInOut, &lookup);
    summary.totalUncondensedVolatileVolumeCubicMeters = std::max(
        0.0, summary.totalRequestedVolatileVolumeCubicMeters - summary.totalCondensedVolatileVolumeCubicMeters);
    summary.totalRequestedFluidVolumeCubicMeters = world::combined(totalRequestedFluidVolume);
    const double totalPriorPendingVolume = world::combined(priorPendingFluidVolume);
    const double totalInputFluidVolume = totalPriorPendingVolume + summary.totalRequestedFluidVolumeCubicMeters;

    if (!activeSpeciesKeys.empty() && totalInputFluidVolume > 0.0) {
        std::ranges::sort(activeSpeciesKeys);
        const std::size_t activeSpeciesCount = activeSpeciesKeys.size();
        const double defaultLockupFraction = std::clamp(configuration.surfaceFluidLockupCrystalFraction, 0.25, 0.90);
        const auto componentLaws = thermodynamics::defaultComponentLaws();

        std::vector<SurfaceFluidScheduledInjection> injections;
        injections.reserve(sourceOrder.size());
        for (const std::size_t sourceIndex : sourceOrder) {
            const std::uint32_t speciesCount = resolvedSpeciesCountBySource[sourceIndex];
            if (speciesCount == 0U) {
                continue;
            }
            const auto& record = fluidSources[sourceIndex];
            // Derive crystal lockup fraction (1 - meltPercolationThreshold) directly from constituent EOS laws.
            double weightedLockupSum = 0.0;
            double weightedFractionSum = 0.0;
            for (std::uint32_t index = 0U; index < speciesCount; ++index) {
                const auto& entry = resolvedSpeciesBySource[sourceIndex][index];
                if (const auto* equation = thermodynamics::findMaterialEquationOfState(componentLaws, entry.speciesKey);
                    equation != nullptr && equation->meltPercolationThreshold > 0.05 &&
                    equation->meltPercolationThreshold < 0.95) {
                    weightedLockupSum += entry.volumeFraction * (1.0 - equation->meltPercolationThreshold);
                    weightedFractionSum += entry.volumeFraction;
                }
            }
            const double sourceLockupFraction = weightedFractionSum > 1.0e-6
                                                    ? std::clamp(weightedLockupSum / weightedFractionSum, 0.25, 0.90)
                                                    : defaultLockupFraction;
            const double spreadDuration = resolveSurfaceFluidSpreadDurationSeconds(record, stepDurationSeconds);
            SurfaceFluidScheduledInjection injection{
                .injectTimeSeconds = std::max(0.0, maximumSpreadTimeSeconds - spreadDuration),
                .spreadDurationSeconds = spreadDuration,
                .sourceTemperatureKelvin = std::max(record.sourceFluidTemperatureKelvin, 1.0),
                .emergingFluidVolumeCubicMeters = record.emergingFluidVolumeCubicMeters,
                .rheology = buildSurfaceFluidRecordRheology(record, sourceLockupFraction),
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

        // Co-inject spatially overlapping positive-duration L_mantle volcanic columns within a 4x timescale window as
        // one simultaneous continuous volcanic province at their volume-weighted mean spread duration. Prevents small
        // inter-column cooling-duration differences from injecting adjacent L_mantle barycentric hats sequentially as
        // isolated cones that evacuate L_mantle vertices and collide into artificial triangular waffle ridges at
        // L_mantle triangle centers, while leaving spatially disjoint or widely staggered eruptions completely
        // decoupled and strictly permutation-invariant.
        if (injections.size() >= 2U) {
            constexpr std::uint32_t invalidInjectionIndex = ~0U;
            constexpr double maximumProvinceDurationRatio = 4.0;
            std::vector<std::uint32_t> parent(injections.size());
            std::iota(parent.begin(), parent.end(), 0U);
            const auto findRoot = [&](std::uint32_t node) noexcept {
                while (parent[node] != node) {
                    parent[node] = parent[parent[node]];
                    node = parent[node];
                }
                return node;
            };
            const auto unite = [&](std::uint32_t firstNode, std::uint32_t secondNode) noexcept {
                const std::uint32_t firstRoot = findRoot(firstNode);
                const std::uint32_t secondRoot = findRoot(secondNode);
                if (firstRoot != secondRoot) {
                    parent[std::max(firstRoot, secondRoot)] = std::min(firstRoot, secondRoot);
                }
            };

            std::vector<std::uint32_t> latestInjectionByCell(cellCount, invalidInjectionIndex);
            for (std::uint32_t injectionIndex = 0U; injectionIndex < injections.size(); ++injectionIndex) {
                const auto& injection = injections[injectionIndex];
                if (!(injection.spreadDurationSeconds > 0.0) || injection.distribution == nullptr) {
                    continue;
                }
                for (const std::uint32_t sourceCell : injection.distribution->sourceCells) {
                    const std::uint32_t previousIndex = latestInjectionByCell[sourceCell];
                    if (previousIndex != invalidInjectionIndex &&
                        injections[previousIndex].spreadDurationSeconds <=
                            maximumProvinceDurationRatio * injection.spreadDurationSeconds) {
                        unite(previousIndex, injectionIndex);
                    }
                    latestInjectionByCell[sourceCell] = injectionIndex;
                }
            }

            std::vector<world::CompensatedSum> provinceVolumeSums(injections.size());
            std::vector<world::CompensatedSum> provinceWeightedDurationSums(injections.size());
            std::vector<std::uint32_t> provinceMemberCounts(injections.size(), 0U);
            for (std::uint32_t injectionIndex = 0U; injectionIndex < injections.size(); ++injectionIndex) {
                const auto& injection = injections[injectionIndex];
                if (!(injection.spreadDurationSeconds > 0.0)) {
                    continue;
                }
                const std::uint32_t root = findRoot(injectionIndex);
                const double volumeWeight = std::max(injection.emergingFluidVolumeCubicMeters, 1.0);
                world::accumulate(provinceVolumeSums[root], volumeWeight);
                world::accumulate(provinceWeightedDurationSums[root], volumeWeight * injection.spreadDurationSeconds);
                ++provinceMemberCounts[root];
            }

            double synchronizedMaximumSpreadTimeSeconds = 0.0;
            if (hasPendingMobileFluid) {
                for (const auto& pendingCell : stateInOut.pendingMobileSurfaceFluid.cells) {
                    if (pendingCell.thicknessMeters > 0.0) {
                        synchronizedMaximumSpreadTimeSeconds =
                            std::max(synchronizedMaximumSpreadTimeSeconds,
                                     std::max(pendingCell.remainingSpreadDurationSeconds, 0.0));
                    }
                }
            }
            for (std::uint32_t injectionIndex = 0U; injectionIndex < injections.size(); ++injectionIndex) {
                auto& injection = injections[injectionIndex];
                if (!(injection.spreadDurationSeconds > 0.0)) {
                    continue;
                }
                const std::uint32_t root = findRoot(injectionIndex);
                if (provinceMemberCounts[root] >= 2U) {
                    const double totalWeight = world::combined(provinceVolumeSums[root]);
                    if (totalWeight > 0.0) {
                        injection.spreadDurationSeconds =
                            world::combined(provinceWeightedDurationSums[root]) / totalWeight;
                    }
                }
                synchronizedMaximumSpreadTimeSeconds =
                    std::max(synchronizedMaximumSpreadTimeSeconds, injection.spreadDurationSeconds);
            }
            maximumSpreadTimeSeconds = synchronizedMaximumSpreadTimeSeconds;
            for (auto& injection : injections) {
                injection.injectTimeSeconds = std::max(0.0, maximumSpreadTimeSeconds - injection.spreadDurationSeconds);
            }
        }

        SurfaceFluidTransportWorkspace workspace{
            .thicknessMeters = std::vector<double>(cellCount, 0.0),
            .temperatureKelvin = std::vector<double>(cellCount, 0.0),
            .sourceTemperatureKelvin = std::vector<double>(cellCount, 0.0),
            .cellRheology = std::vector<SurfaceFluidRheologyParameters>(cellCount),
            .activeSpeciesCount = activeSpeciesCount,
            .activeSpeciesKeys = activeSpeciesKeys,
            .speciesThicknessMeters =
                std::vector<double>(static_cast<std::size_t>(cellCount) * activeSpeciesCount, 0.0),
            .isActive = std::vector<std::uint8_t>(cellCount, 0U),
            .isPendingMobile = std::vector<std::uint8_t>(cellCount, 0U),
            .pendingRemainingTimeSeconds = std::vector<double>(cellCount, 0.0),
        };

        // Pass 2: solve mobile sources and any carried-over pending mobile fluid with per-component monotone
        // flux-limited substeps and dynamic edge-contact merging on the shared pre-commit topographic snapshot.
        const SurfaceFluidGravityCurrentOutcome transportOutcome =
            advanceSurfaceFluidGravityCurrent(surfaceGrid, planetRadiusMeters, radiusSquaredSquareMeters, injections,
                                              surfaceGravityMetersPerSecondSquared, maximumSpreadTimeSeconds,
                                              configuration, stateInOut, workspace, workQueue);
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
                if (workspace.isPendingMobile[cellIndex] != 0U &&
                    workspace.pendingRemainingTimeSeconds[cellIndex] > 0.0) {
                    ++localWettedCount;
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
                // Pass post-cooling temperature so heat already radiated during gravity-current spreading is not
                // double-counted when committing the residual solidification flux into surfaceCap.
                const double postSpreadTemperatureKelvin =
                    workspace.temperatureKelvin[cellIndex] > 0.0
                        ? std::min(workspace.temperatureKelvin[cellIndex], workspace.sourceTemperatureKelvin[cellIndex])
                        : workspace.sourceTemperatureKelvin[cellIndex];
                commitDepositedSurfaceFluidCell(workspace.cellRheology[cellIndex], cellSpeciesContributions, cellIndex,
                                                depositedThickness, postSpreadTemperatureKelvin, stepDurationSeconds,
                                                stateInOut, localCapUpdates, existingCapSlot, true);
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

        // Export any genuinely unfinished mobile cells in ascending cellIndex order without committing them into
        // solidified surfaceCap so continuation and save/load resume cleanly with exact mass & species conservation.
        auto& pendingOut = stateInOut.pendingMobileSurfaceFluid;
        pendingOut.cells.clear();
        pendingOut.speciesEntryOffsets.clear();
        pendingOut.speciesEntries.clear();
        world::CompensatedSum totalPendingOutVolume{};
        double maximumPendingMobileRemainingSeconds = 0.0;
        double maximumPendingAnyRemainingSeconds = 0.0;
        for (const std::uint32_t cellIndex : workspace.activeCells) {
            if (workspace.isPendingMobile[cellIndex] == 0U) {
                continue;
            }
            const double remainingSeconds = workspace.pendingRemainingTimeSeconds[cellIndex];
            const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            if (!(workspace.thicknessMeters[cellIndex] > 0.0) || !(remainingSeconds > 0.0) || !(cellArea > 0.0)) {
                continue;
            }
            const double* cellSpecies =
                workspace.speciesThicknessMeters.data() + static_cast<std::size_t>(cellIndex) * activeSpeciesCount;
            const std::size_t entryBeginIndex = pendingOut.speciesEntries.size();
            double summedSpeciesThickness = 0.0;
            for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
                const double speciesThickness = cellSpecies[activeSlot];
                if (speciesThickness > 0.0) {
                    pendingOut.speciesEntries.push_back(PendingMobileSurfaceFluidSpeciesEntry{
                        .speciesKey = activeSpeciesKeys[activeSlot],
                        .thicknessMeters = speciesThickness,
                    });
                    summedSpeciesThickness += speciesThickness;
                }
            }
            if (!(summedSpeciesThickness > 0.0)) {
                pendingOut.speciesEntries.resize(entryBeginIndex);
                continue;
            }
            if (pendingOut.speciesEntryOffsets.empty()) {
                pendingOut.speciesEntryOffsets.push_back(0U);
            }
            const auto& rheology = workspace.cellRheology[cellIndex];
            pendingOut.cells.push_back(PendingMobileSurfaceFluidCell{
                .cellIndex = cellIndex,
                .thicknessMeters = summedSpeciesThickness,
                .temperatureKelvin = workspace.temperatureKelvin[cellIndex],
                .sourceTemperatureKelvin = workspace.sourceTemperatureKelvin[cellIndex],
                .remainingSpreadDurationSeconds = remainingSeconds,
                .solidusTemperatureKelvin = rheology.solidusTemperatureKelvin,
                .liquidusTemperatureKelvin = rheology.liquidusTemperatureKelvin,
                .lockupCrystalFraction = rheology.lockupCrystalFraction,
                .fluidDensityKilogramsPerCubicMeter = rheology.fluidDensityKilogramsPerCubicMeter,
                .naturalLogLiquidViscosityPascalSeconds = rheology.logLiquidViscosity,
                .specificHeatCapacityJoulesPerKilogramKelvin = rheology.specificHeatJoulesPerKilogramKelvin,
                .latentHeatOfFusionJoulesPerKilogram = rheology.latentHeatOfFusionJoulesPerKilogram,
                .thermalEmissivity = rheology.thermalEmissivity,
                .appliedAiryElevationOffsetMeters = 0.0,
            });
            pendingOut.speciesEntryOffsets.push_back(static_cast<std::uint32_t>(pendingOut.speciesEntries.size()));
            world::accumulate(totalPendingOutVolume, summedSpeciesThickness * cellArea);
            maximumPendingAnyRemainingSeconds = std::max(maximumPendingAnyRemainingSeconds, remainingSeconds);
            if (summedSpeciesThickness > 1.0e-6 &&
                workspace.temperatureKelvin[cellIndex] > rheology.lockupTemperatureKelvin) {
                maximumPendingMobileRemainingSeconds = std::max(maximumPendingMobileRemainingSeconds, remainingSeconds);
            }
        }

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
        summary.unfinishedMobileFluidVolumeCubicMeters = world::combined(totalPendingOutVolume);
        summary.unfinishedSpreadDurationSeconds = (maximumPendingMobileRemainingSeconds > 0.0)
                                                      ? maximumPendingMobileRemainingSeconds
                                                      : maximumPendingAnyRemainingSeconds;
        summary.unfinishedFluidComponentCount =
            pendingOut.cells.empty() ? 0U : std::max(transportOutcome.unfinishedFluidComponentCount, 1U);
        for (std::uint32_t key = 0U; key < maximumIndexedSpeciesKey; ++key) {
            summary.emplacedVolumeBySpeciesCubicMeters[key] = world::combined(emplacedSpeciesSums[key]);
        }
        summary.relativeVolumeConservationError =
            std::abs((summary.totalEmplacedFluidVolumeCubicMeters + summary.unfinishedMobileFluidVolumeCubicMeters) -
                     totalInputFluidVolume) /
            std::max(totalInputFluidVolume, 1.0);

        // Update provenance strictly once across solidified surfaceCap deposits and carried-over mobileSurfaceFluid
        // without zeroing ages or cohorts of resumed pending flows.
        if (trackProvenance) {
            const double eventTimeSeconds = stateInOut.provenanceState.currentElapsedSeconds;
            const auto& mobileMasses = stateInOut.provenanceState.reservoirs[provenanceMobileSurfaceFluidReservoirIndex]
                                           .extractionMassKilograms;
            bool hasPriorPendingProvenance = false;
            if (hasPendingMobileFluid) {
                for (const std::uint32_t cellIndex : workspace.activeCells) {
                    if (mobileMasses[cellIndex] > 0.0) {
                        hasPriorPendingProvenance = true;
                        break;
                    }
                }
            }
            const auto computeCellFluidMassKilograms = [&](std::uint32_t cellIndex) noexcept {
                const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                if (!(cellArea > 0.0) || !(workspace.thicknessMeters[cellIndex] > 0.0)) {
                    return 0.0;
                }
                const double* cellSpecies =
                    workspace.speciesThicknessMeters.data() + static_cast<std::size_t>(cellIndex) * activeSpeciesCount;
                double massKilograms = 0.0;
                for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
                    const double speciesThickness = cellSpecies[activeSlot];
                    if (speciesThickness > 0.0) {
                        massKilograms += speciesThickness * cellArea *
                                         speciesReferenceDensity(lookup, activeSpeciesKeys[activeSlot]);
                    }
                }
                return massKilograms;
            };

            if (!hasPriorPendingProvenance) {
                for (const std::uint32_t cellIndex : workspace.activeCells) {
                    const double cellMassKilograms = computeCellFluidMassKilograms(cellIndex);
                    if (!(cellMassKilograms > 0.0)) {
                        continue;
                    }
                    const bool stayedPending = (workspace.isPendingMobile[cellIndex] != 0U &&
                                                workspace.pendingRemainingTimeSeconds[cellIndex] > 0.0);
                    injectMantleExtractionProvenance(stateInOut.provenanceState,
                                                     stayedPending ? provenanceMobileSurfaceFluidReservoirIndex
                                                                   : provenanceSurfaceCapReservoirIndex,
                                                     cellIndex, cellMassKilograms, eventTimeSeconds, !stayedPending);
                }
            } else {
                std::vector<std::uint8_t> visited(cellCount, 0U);
                std::queue<std::uint32_t> frontier;
                std::vector<std::uint32_t> componentCells;
                std::vector<double> componentCellMasses;
                const double centeredEventTime = eventTimeSeconds - stateInOut.provenanceState.referenceEpochSeconds;

                for (const std::uint32_t seedCell : workspace.activeCells) {
                    if (visited[seedCell] != 0U) {
                        continue;
                    }
                    componentCells.clear();
                    componentCellMasses.clear();
                    visited[seedCell] = 1U;
                    frontier.push(seedCell);
                    while (!frontier.empty()) {
                        const std::uint32_t current = frontier.front();
                        frontier.pop();
                        componentCells.push_back(current);
                        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[current];
                        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[current][slot];
                            if (visited[neighbor] == 0U && workspace.isActive[neighbor] != 0U) {
                                visited[neighbor] = 1U;
                                frontier.push(neighbor);
                            }
                        }
                    }

                    std::ranges::sort(componentCells);
                    ProvenanceMassParcel componentParcel{};
                    world::CompensatedSum componentFinalMassSum{};
                    componentCellMasses.reserve(componentCells.size());
                    for (const std::uint32_t cellIndex : componentCells) {
                        withdrawProvenanceFractionIntoParcel(stateInOut.provenanceState,
                                                             provenanceMobileSurfaceFluidReservoirIndex, cellIndex, 1.0,
                                                             componentParcel);
                        const double cellMass = computeCellFluidMassKilograms(cellIndex);
                        componentCellMasses.push_back(cellMass);
                        world::accumulate(componentFinalMassSum, cellMass);
                    }
                    const double componentFinalMass = world::combined(componentFinalMassSum);
                    if (!(componentFinalMass > 0.0)) {
                        if (componentParcel.massKilograms > 0.0) {
                            creditProvenanceParcelToAblatedExit(stateInOut.provenanceState, componentParcel);
                        }
                        continue;
                    }
                    const double newlyInjectedMass = std::max(0.0, componentFinalMass - componentParcel.massKilograms);
                    if (newlyInjectedMass > 0.0) {
                        const double firstMomentDelta = newlyInjectedMass * centeredEventTime;
                        const double secondMomentDelta = firstMomentDelta * centeredEventTime;
                        componentParcel.massKilograms += newlyInjectedMass;
                        componentParcel.extractionFirstTimeMomentKilogramSeconds += firstMomentDelta;
                        componentParcel.extractionSecondTimeMomentKilogramSecondsSquared += secondMomentDelta;
                        componentParcel.crystallizationFirstTimeMomentKilogramSeconds += firstMomentDelta;
                        componentParcel.crystallizationSecondTimeMomentKilogramSecondsSquared += secondMomentDelta;
                        componentParcel.exposureWeightedTimeSumKilogramSeconds += newlyInjectedMass * eventTimeSeconds;
                    }
                    for (std::size_t index = 0U; index < componentCells.size(); ++index) {
                        const double cellMass = componentCellMasses[index];
                        if (!(cellMass > 0.0)) {
                            continue;
                        }
                        const std::uint32_t cellIndex = componentCells[index];
                        const double shareFraction = cellMass / componentFinalMass;
                        const bool stayedPending = (workspace.isPendingMobile[cellIndex] != 0U &&
                                                    workspace.pendingRemainingTimeSeconds[cellIndex] > 0.0);
                        depositProvenanceParcelIntoReservoir(stateInOut.provenanceState,
                                                             stayedPending ? provenanceMobileSurfaceFluidReservoirIndex
                                                                           : provenanceSurfaceCapReservoirIndex,
                                                             cellIndex, componentParcel, shareFraction, false,
                                                             eventTimeSeconds, !stayedPending);
                    }
                }
            }
        }
    }

    // Uniform per-step Surface Cap compaction across all cells (independent of whether a fluid deposit occurred).
    summary.anySurfaceCapCompacted = compactSurfaceCapStratigraphy(lookup, stateInOut, workQueue);
    return summary;
}

} // namespace derivean::simulation::crustalSurface
