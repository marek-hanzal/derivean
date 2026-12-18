// Cohesive column-to-surface crust differentiation remap and uniform surface-cap compaction (~700 lines):
// Sinkhorn (1964) area-preserving dual-Delaunay deposition, C1 conservative smoothing, mantle-peridotite-only depleted
// harzburgite keel formation ((1-F)/F * rho_prod / rho_res), and burial compaction.
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"

#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/SmoothVoronoiScalarField.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

namespace derivean::simulation::crustalSurface {

DifferentiatedCrustDepositSummary depositNewlyDifferentiatedColumnCrust(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const StratigraphyEvolutionInputs& inputs,
    CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue, const SpeciesPropertyLookup* lookup,
    bool enableDepletedMantleKeelGrowth) {
    DifferentiatedCrustDepositSummary summary{};
    const auto increments = inputs.columnDifferentiatedCrustIncrements;
    if (increments.empty() || mapping.mantleColumnCount == 0U || stateInOut.cellCount == 0U) {
        return summary;
    }

    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquaredSquareMeters = planetRadiusMeters * planetRadiusMeters;
    const std::uint32_t mantleColumnCount = mapping.mantleColumnCount;
    const std::uint32_t surfaceCellCount = stateInOut.cellCount;

    // Sort indices canonically by (targetLayerIndex, mantleColumnIndex, productSpeciesKey) so any caller
    // ordering produces bitwise identical multi-species mixing and exact volume conservation.
    std::vector<std::size_t> orderedIndices(increments.size());
    std::iota(orderedIndices.begin(), orderedIndices.end(), 0U);
    std::ranges::sort(orderedIndices, [&](std::size_t leftIndex, std::size_t rightIndex) noexcept {
        const auto& left = increments[leftIndex];
        const auto& right = increments[rightIndex];
        if (left.targetLayerIndex != right.targetLayerIndex) {
            return left.targetLayerIndex < right.targetLayerIndex;
        }
        if (left.mantleColumnIndex != right.mantleColumnIndex) {
            return left.mantleColumnIndex < right.mantleColumnIndex;
        }
        return left.productSpeciesKey < right.productSpeciesKey;
    });

    const bool hasAreaPreservingSupport =
        mapping.areaPreservingSolidAnglesByMantleColumn.size() == mantleColumnCount &&
        mapping.areaPreservingSupportWeightsByMantleColumn.size() ==
            mapping.barycentricSupportCellsByMantleColumn.size() &&
        mapping.areaPreservingMantleWeights.size() == surfaceCellCount &&
        mapping.barycentricSupportOffsetsByMantleColumn.size() == static_cast<std::size_t>(mantleColumnCount) + 1U &&
        mapping.barycentricMantleColumns.size() == surfaceCellCount;
    const bool hasBarycentricHatSupport =
        hasAreaPreservingSupport ||
        (mapping.barycentricHatSolidAnglesByMantleColumn.size() == mantleColumnCount &&
         mapping.barycentricSupportOffsetsByMantleColumn.size() == static_cast<std::size_t>(mantleColumnCount) + 1U &&
         mapping.barycentricMantleColumns.size() == surfaceCellCount &&
         mapping.barycentricMantleWeights.size() == surfaceCellCount);

    world::CompensatedSum totalRequestedVolume{};
    world::CompensatedSum totalPreFloatVolume{};
    world::CompensatedSum totalPostFloatVolume{};

    struct ColumnSpeciesThicknessSlice {
        std::uint32_t beginEntry = 0U;
        std::uint32_t endEntry = 0U;
    };

    struct ActiveColumnVerificationEntry {
        std::uint32_t columnIndex = 0U;
        double columnTotalThickness = 0.0;
        double groupRequestedVolume = 0.0;
    };

    constexpr std::uint32_t depositChunkSize = 4096U;
    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(surfaceCellCount) + depositChunkSize - 1U) / depositChunkSize);

    std::size_t layerCursor = 0U;
    while (layerCursor < orderedIndices.size()) {
        const std::uint32_t targetLayerIndex = increments[orderedIndices[layerCursor]].targetLayerIndex;
        std::size_t layerEnd = layerCursor + 1U;
        while (layerEnd < orderedIndices.size() &&
               increments[orderedIndices[layerEnd]].targetLayerIndex == targetLayerIndex) {
            ++layerEnd;
        }
        if (targetLayerIndex >= crustalStratigraphyLayerCount) {
            layerCursor = layerEnd;
            continue;
        }

        std::vector<ColumnSpeciesThicknessSlice> columnSlices(mantleColumnCount);
        std::vector<SpeciesThicknessContribution> columnSpeciesThicknesses;
        columnSpeciesThicknesses.reserve(layerEnd - layerCursor);
        std::vector<double> columnMantlePeridotiteKeelThickness(mantleColumnCount, 0.0);
        bool layerHasMantlePeridotiteKeel = false;
        const double fertileMantleDensity =
            lookup != nullptr ? std::max(lookup->defaultMantleDensityKilogramsPerCubicMeter, 1.0) : 3300.0;
        const double residueHarzburgiteDensity =
            std::max(fertileMantleDensity - depletedHarzburgiteDensityDeficitKilogramsPerCubicMeter, 1.0);
        std::vector<ActiveColumnVerificationEntry> activeColumnVerifications;
        if (hasBarycentricHatSupport) {
            activeColumnVerifications.reserve(std::min<std::size_t>(mantleColumnCount, layerEnd - layerCursor));
        }

        std::size_t cursor = layerCursor;
        while (cursor < layerEnd) {
            const std::uint32_t columnIndex = increments[orderedIndices[cursor]].mantleColumnIndex;
            std::size_t groupEnd = cursor + 1U;
            while (groupEnd < layerEnd && increments[orderedIndices[groupEnd]].mantleColumnIndex == columnIndex) {
                ++groupEnd;
            }
            if (columnIndex >= mantleColumnCount) {
                cursor = groupEnd;
                continue;
            }

            // Compute exact compensated normalization area over this mantle column's Sinkhorn (1964) area-preserving
            // support (matches mantleGrid.cellSolidAnglesSteradians to < 1e-13 while conserving exact volume < 1e-15).
            double hatAreaSquareMeters = 0.0;
            if (hasAreaPreservingSupport) {
                hatAreaSquareMeters =
                    radiusSquaredSquareMeters * mapping.areaPreservingSolidAnglesByMantleColumn[columnIndex];
            } else if (hasBarycentricHatSupport) {
                hatAreaSquareMeters =
                    radiusSquaredSquareMeters * mapping.barycentricHatSolidAnglesByMantleColumn[columnIndex];
            } else {
                const std::uint32_t childBegin = mapping.surfaceChildrenOffsetsByMantleColumn[columnIndex];
                const std::uint32_t childEnd = mapping.surfaceChildrenOffsetsByMantleColumn[columnIndex + 1U];
                world::CompensatedSum childAreaSum{};
                for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
                    const std::uint32_t childCell = mapping.surfaceChildrenByMantleColumn[childSlot];
                    const double childArea =
                        radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[childCell];
                    if (childArea > 0.0) {
                        world::accumulate(childAreaSum, childArea);
                    }
                }
                hatAreaSquareMeters = world::combined(childAreaSum);
            }
            if (!(hatAreaSquareMeters > 0.0)) {
                cursor = groupEnd;
                continue;
            }

            std::array<std::uint8_t, maximumIndexedSpeciesKey> speciesKeys{};
            std::array<double, maximumIndexedSpeciesKey> speciesVolumes{};
            std::uint32_t speciesEntryCount = 0U;
            world::CompensatedSum sourceGroupRequestedVolume{};
            double columnKeelVolumeCubicMeters = 0.0;
            for (std::size_t slot = cursor; slot < groupEnd; ++slot) {
                const auto& entry = increments[orderedIndices[slot]];
                if (entry.productSpeciesKey == 0U || entry.productSpeciesKey >= maximumIndexedSpeciesKey ||
                    !(entry.productVolumeCubicMeters > 0.0) || !std::isfinite(entry.productVolumeCubicMeters)) {
                    continue;
                }
                world::accumulate(sourceGroupRequestedVolume, entry.productVolumeCubicMeters);
                if (enableDepletedMantleKeelGrowth && entry.fromMantlePeridotiteMelting) {
                    const double productDensity =
                        entry.productReferenceDensityKilogramsPerCubicMeter > 0.0
                            ? entry.productReferenceDensityKilogramsPerCubicMeter
                            : (lookup != nullptr ? speciesReferenceDensity(*lookup, entry.productSpeciesKey) : 2950.0);
                    const double residueRatio =
                        computeDepletedKeelResidueThicknessRatio(productDensity, residueHarzburgiteDensity);
                    columnKeelVolumeCubicMeters += residueRatio * entry.productVolumeCubicMeters;
                }
                bool merged = false;
                for (std::uint32_t existing = 0U; existing < speciesEntryCount; ++existing) {
                    if (speciesKeys[existing] == entry.productSpeciesKey) {
                        speciesVolumes[existing] += entry.productVolumeCubicMeters;
                        merged = true;
                        break;
                    }
                }
                if (!merged && speciesEntryCount < maximumIndexedSpeciesKey) {
                    speciesKeys[speciesEntryCount] = entry.productSpeciesKey;
                    speciesVolumes[speciesEntryCount] = entry.productVolumeCubicMeters;
                    ++speciesEntryCount;
                }
            }
            if (columnKeelVolumeCubicMeters > 0.0) {
                columnMantlePeridotiteKeelThickness[columnIndex] = columnKeelVolumeCubicMeters / hatAreaSquareMeters;
                layerHasMantlePeridotiteKeel = true;
            }

            const double groupRequestedVolume = world::combined(sourceGroupRequestedVolume);
            if (!(groupRequestedVolume > 0.0) || speciesEntryCount == 0U) {
                cursor = groupEnd;
                continue;
            }
            world::accumulate(totalRequestedVolume, groupRequestedVolume);

            const auto beginEntry = static_cast<std::uint32_t>(columnSpeciesThicknesses.size());
            double columnTotalThickness = 0.0;
            for (std::uint32_t entryIndex = 0U; entryIndex < speciesEntryCount; ++entryIndex) {
                const double speciesDeltaThickness = speciesVolumes[entryIndex] / hatAreaSquareMeters;
                columnSpeciesThicknesses.push_back(SpeciesThicknessContribution{
                    .speciesKey = speciesKeys[entryIndex],
                    .thicknessMeters = speciesDeltaThickness,
                });
                columnTotalThickness += speciesDeltaThickness;
            }
            columnSlices[columnIndex] = ColumnSpeciesThicknessSlice{
                .beginEntry = beginEntry,
                .endEntry = static_cast<std::uint32_t>(columnSpeciesThicknesses.size()),
            };

            if (hasBarycentricHatSupport) {
                activeColumnVerifications.push_back(ActiveColumnVerificationEntry{
                    .columnIndex = columnIndex,
                    .columnTotalThickness = columnTotalThickness,
                    .groupRequestedVolume = groupRequestedVolume,
                });
            }

            cursor = groupEnd;
        }

        if (columnSpeciesThicknesses.empty()) {
            layerCursor = layerEnd;
            continue;
        }

        if (hasBarycentricHatSupport && !activeColumnVerifications.empty()) {
            constexpr std::size_t verificationChunkSize = 256U;
            const std::size_t verificationChunkCount = std::max<std::size_t>(
                1U, (activeColumnVerifications.size() + verificationChunkSize - 1U) / verificationChunkSize);
            std::vector<double> chunkMaximumErrors(verificationChunkCount, 0.0);
            const auto verifyChunk = [&](std::size_t chunkIndex) noexcept {
                const std::size_t begin = chunkIndex * verificationChunkSize;
                const std::size_t end = std::min(begin + verificationChunkSize, activeColumnVerifications.size());
                double localMaximumError = 0.0;
                for (std::size_t index = begin; index < end; ++index) {
                    const auto& item = activeColumnVerifications[index];
                    const std::uint32_t supportBegin =
                        mapping.barycentricSupportOffsetsByMantleColumn[item.columnIndex];
                    const std::uint32_t supportEnd =
                        mapping.barycentricSupportOffsetsByMantleColumn[item.columnIndex + 1U];
                    world::CompensatedSum groupPreFloatVolume{};
                    for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                        const std::uint32_t cellIndex = mapping.barycentricSupportCellsByMantleColumn[supportSlot];
                        const double weight = hasAreaPreservingSupport
                                                  ? mapping.areaPreservingSupportWeightsByMantleColumn[supportSlot]
                                                  : mapping.barycentricSupportWeightsByMantleColumn[supportSlot];
                        const double cellArea =
                            radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                        world::accumulate(groupPreFloatVolume, weight * item.columnTotalThickness * cellArea);
                    }
                    const double groupDepositedPreFloat = world::combined(groupPreFloatVolume);
                    localMaximumError =
                        std::max(localMaximumError, std::abs(groupDepositedPreFloat - item.groupRequestedVolume) /
                                                        item.groupRequestedVolume);
                }
                chunkMaximumErrors[chunkIndex] = localMaximumError;
            };
            if (workQueue != nullptr && verificationChunkCount >= 2U) {
                workQueue->runBatch(verificationChunkCount, verifyChunk);
            } else {
                for (std::size_t chunkIndex = 0U; chunkIndex < verificationChunkCount; ++chunkIndex) {
                    verifyChunk(chunkIndex);
                }
            }
            for (double chunkError : chunkMaximumErrors) {
                summary.maximumSourceRelativeErrorBeforeFloat =
                    std::max(summary.maximumSourceRelativeErrorBeforeFloat, chunkError);
            }
        }

        const auto& targetInventory = stateInOut.layerMultiSpeciesInventories[targetLayerIndex];
        const auto& targetInventoryCells = targetInventory.cellIndices;
        std::vector<StratigraphyChunkInventory> chunkInventories(chunkCount);
        std::vector<double> chunkPreFloatVolumes(chunkCount, 0.0);
        std::vector<double> chunkPostFloatVolumes(chunkCount, 0.0);

        // Gather C0-smooth barycentric contributions per active species, apply 8 conservative area-weighted smoothing
        // passes to remove L_mantle triangle-edge gradient creases while conserving exact species volume (< 1e-15),
        // then commit into the target stratigraphic layer in parallel fixed chunks (1T == NT bitwise).
        std::vector<std::uint8_t> activeSpeciesKeys;
        std::array<std::uint8_t, maximumIndexedSpeciesKey> speciesToSlot{};
        speciesToSlot.fill(255U);
        for (const auto& contribution : columnSpeciesThicknesses) {
            if (contribution.speciesKey < maximumIndexedSpeciesKey && contribution.thicknessMeters > 0.0 &&
                speciesToSlot[contribution.speciesKey] == 255U) {
                speciesToSlot[contribution.speciesKey] = static_cast<std::uint8_t>(activeSpeciesKeys.size());
                activeSpeciesKeys.push_back(contribution.speciesKey);
            }
        }
        std::ranges::sort(activeSpeciesKeys);
        speciesToSlot.fill(255U);
        for (std::size_t slotIndex = 0U; slotIndex < activeSpeciesKeys.size(); ++slotIndex) {
            speciesToSlot[activeSpeciesKeys[slotIndex]] = static_cast<std::uint8_t>(slotIndex);
        }

        const std::size_t activeSpeciesCount = activeSpeciesKeys.size();
        std::vector<std::vector<double>> incomingThicknessBySpecies(activeSpeciesCount,
                                                                    std::vector<double>(surfaceCellCount, 0.0));
        std::vector<double> incomingMantlePeridotiteKeelThickness;
        if (layerHasMantlePeridotiteKeel) {
            incomingMantlePeridotiteKeelThickness.assign(surfaceCellCount, 0.0);
        }
        const auto gatherRawChunk = [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * depositChunkSize);
            const std::uint32_t endCell =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + depositChunkSize, surfaceCellCount));
            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                if (hasBarycentricHatSupport) {
                    const auto& stencilColumns = mapping.barycentricMantleColumns[cellIndex];
                    const auto& stencilWeights = hasAreaPreservingSupport
                                                     ? mapping.areaPreservingMantleWeights[cellIndex]
                                                     : mapping.barycentricMantleWeights[cellIndex];
                    for (std::size_t corner = 0U; corner < 3U; ++corner) {
                        const double weight = stencilWeights[corner];
                        if (!(weight > 0.0)) {
                            continue;
                        }
                        const std::uint32_t mantleColumn = stencilColumns[corner];
                        const auto slice = columnSlices[mantleColumn];
                        for (std::uint32_t entryIndex = slice.beginEntry; entryIndex < slice.endEntry; ++entryIndex) {
                            const auto& contribution = columnSpeciesThicknesses[entryIndex];
                            const double weightedThickness = weight * contribution.thicknessMeters;
                            const std::uint8_t speciesSlot = speciesToSlot[contribution.speciesKey];
                            if (weightedThickness > 0.0 && speciesSlot < activeSpeciesCount) {
                                incomingThicknessBySpecies[speciesSlot][cellIndex] += weightedThickness;
                            }
                        }
                        if (layerHasMantlePeridotiteKeel && columnMantlePeridotiteKeelThickness[mantleColumn] > 0.0) {
                            incomingMantlePeridotiteKeelThickness[cellIndex] +=
                                weight * columnMantlePeridotiteKeelThickness[mantleColumn];
                        }
                    }
                } else {
                    const std::uint32_t parentColumn = mapping.parentMantleColumnBySurfaceCell[cellIndex];
                    const auto slice = columnSlices[parentColumn];
                    for (std::uint32_t entryIndex = slice.beginEntry; entryIndex < slice.endEntry; ++entryIndex) {
                        const auto& contribution = columnSpeciesThicknesses[entryIndex];
                        const std::uint8_t speciesSlot = speciesToSlot[contribution.speciesKey];
                        if (contribution.thicknessMeters > 0.0 && speciesSlot < activeSpeciesCount) {
                            incomingThicknessBySpecies[speciesSlot][cellIndex] += contribution.thicknessMeters;
                        }
                    }
                    if (layerHasMantlePeridotiteKeel && columnMantlePeridotiteKeelThickness[parentColumn] > 0.0) {
                        incomingMantlePeridotiteKeelThickness[cellIndex] +=
                            columnMantlePeridotiteKeelThickness[parentColumn];
                    }
                }
            }
        };
        if (workQueue != nullptr && chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, gatherRawChunk);
        } else {
            for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                gatherRawChunk(chunkIndex);
            }
        }
        if (hasBarycentricHatSupport && surfaceGrid.subdivisionLevel > mapping.mantleSubdivisionLevel) {
            for (std::size_t speciesSlot = 0U; speciesSlot < activeSpeciesCount; ++speciesSlot) {
                smoothVoronoiScalarFieldConservatively(surfaceGrid, incomingThicknessBySpecies[speciesSlot], 8U, 0.75,
                                                       workQueue);
            }
            if (layerHasMantlePeridotiteKeel) {
                smoothVoronoiScalarFieldConservatively(surfaceGrid, incomingMantlePeridotiteKeelThickness, 8U, 0.75,
                                                       workQueue);
            }
        }

        const auto commitChunk = [&](std::size_t chunkIndex) {
            const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * depositChunkSize);
            const std::uint32_t endCell =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + depositChunkSize, surfaceCellCount));
            auto& localChunk = chunkInventories[chunkIndex];
            std::size_t inventoryCursor = findStratigraphyInventoryCursorStart(targetInventoryCells, beginCell);
            std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> incomingContributions{};
            world::CompensatedSum localPreFloatVolume{};
            world::CompensatedSum localPostFloatVolume{};

            for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
                const std::uint32_t existingSlot =
                    advanceStratigraphyInventoryCursor(targetInventoryCells, inventoryCursor, cellIndex);
                const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                if (!(cellArea > 0.0)) {
                    preservePriorInventorySlotToChunk(targetInventory, cellIndex, existingSlot, localChunk);
                    continue;
                }
                std::uint32_t contributionCount = 0U;
                double cellTotalDeltaThickness = 0.0;
                for (std::size_t speciesSlot = 0U; speciesSlot < activeSpeciesCount; ++speciesSlot) {
                    const double thickness = incomingThicknessBySpecies[speciesSlot][cellIndex];
                    if (thickness > 0.0) {
                        incomingContributions[contributionCount++] = SpeciesThicknessContribution{
                            .speciesKey = activeSpeciesKeys[speciesSlot],
                            .thicknessMeters = thickness,
                        };
                        cellTotalDeltaThickness += thickness;
                    }
                }
                if (contributionCount == 0U) {
                    preservePriorInventorySlotToChunk(targetInventory, cellIndex, existingSlot, localChunk);
                    continue;
                }

                const double beforeThickness =
                    std::max(static_cast<double>(stateInOut.layerThicknessMeters[targetLayerIndex][cellIndex]), 0.0);
                mixLayerMultiSpeciesCompositionIntoChunk(
                    stateInOut, targetLayerIndex, cellIndex, beforeThickness,
                    std::span<const SpeciesThicknessContribution>(incomingContributions.data(), contributionCount),
                    localChunk, existingSlot, true);
                const double afterThickness =
                    std::max(static_cast<double>(stateInOut.layerThicknessMeters[targetLayerIndex][cellIndex]), 0.0);
                if (lookup != nullptr) {
                    const bool trackCellProvenance =
                        isCrustalProvenanceActive(stateInOut.provenanceState, surfaceCellCount);
                    if (trackCellProvenance) {
                        double addedMassKilograms = 0.0;
                        for (std::uint32_t contributionIndex = 0U; contributionIndex < contributionCount;
                             ++contributionIndex) {
                            const auto& entry = incomingContributions[contributionIndex];
                            addedMassKilograms +=
                                entry.thicknessMeters * cellArea * speciesReferenceDensity(*lookup, entry.speciesKey);
                        }
                        const std::uint32_t targetProvenanceReservoir =
                            provenanceReservoirIndexForStratigraphyLayer(targetLayerIndex);
                        if (targetProvenanceReservoir < provenanceSolidLayerReservoirCount) {
                            injectMantleExtractionProvenance(stateInOut.provenanceState, targetProvenanceReservoir,
                                                             cellIndex, addedMassKilograms,
                                                             stateInOut.provenanceState.currentElapsedSeconds,
                                                             targetLayerIndex == surfaceCapLayerIndex);
                        }
                    }
                }
                // Depleted harzburgite mantle keel grows STRICTLY from mantle peridotite partial melting
                // (fromMantlePeridotiteMelting == true) using ((1 - F) / F) * (rho_prod / rho_res), never from
                // intracrustal basalt -> felsic anatexis (F03).
                if (layerHasMantlePeridotiteKeel && cellIndex < stateInOut.depletedMantleKeelThicknessMeters.size()) {
                    const double addedKeelMeters = incomingMantlePeridotiteKeelThickness[cellIndex];
                    if (addedKeelMeters > 0.0) {
                        const double currentKeelMeters =
                            std::max(static_cast<double>(stateInOut.depletedMantleKeelThicknessMeters[cellIndex]), 0.0);
                        stateInOut.depletedMantleKeelThicknessMeters[cellIndex] = static_cast<float>(
                            std::min(currentKeelMeters + addedKeelMeters, maximumDepletedMantleKeelThicknessMeters));
                    }
                }
                world::accumulate(localPreFloatVolume, cellTotalDeltaThickness * cellArea);
                world::accumulate(localPostFloatVolume, (afterThickness - beforeThickness) * cellArea);
            }
            chunkPreFloatVolumes[chunkIndex] = world::combined(localPreFloatVolume);
            chunkPostFloatVolumes[chunkIndex] = world::combined(localPostFloatVolume);
        };

        if (workQueue != nullptr && chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, commitChunk);
        } else {
            for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
                commitChunk(chunkIndex);
            }
        }

        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            world::accumulate(totalPreFloatVolume, chunkPreFloatVolumes[chunkIndex]);
            world::accumulate(totalPostFloatVolume, chunkPostFloatVolumes[chunkIndex]);
        }

        assembleStratigraphyChunkInventories(stateInOut.layerMultiSpeciesInventories[targetLayerIndex],
                                             chunkInventories, workQueue);
        layerCursor = layerEnd;
    }

    summary.requestedVolumeCubicMeters = world::combined(totalRequestedVolume);
    summary.depositedVolumeBeforeFloatStorageCubicMeters = world::combined(totalPreFloatVolume);
    summary.depositedVolumeAfterFloatStorageCubicMeters = world::combined(totalPostFloatVolume);
    if (summary.requestedVolumeCubicMeters > 0.0) {
        summary.maximumSourceRelativeErrorAfterFloat =
            std::abs(summary.depositedVolumeAfterFloatStorageCubicMeters - summary.requestedVolumeCubicMeters) /
            summary.requestedVolumeCubicMeters;
    }
    return summary;
}

bool compactSurfaceCapStratigraphy(const SpeciesPropertyLookup& lookup, CrustalSurfaceState& stateInOut,
                                   core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = stateInOut.cellCount;
    const float thresholdMeters = static_cast<float>(surfaceCapBurialTransferThresholdMeters);
    const auto& capThicknesses = stateInOut.layerThicknessMeters[surfaceCapLayerIndex];
    bool hasAnyCandidate = false;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (capThicknesses[cellIndex] > thresholdMeters) {
            hasAnyCandidate = true;
            break;
        }
    }
    if (!hasAnyCandidate) {
        return false;
    }

    const auto& capCells = stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex].cellIndices;
    const auto& lowerCells = stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices;
    const auto& upperCells = stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex].cellIndices;
    const bool trackProvenance = isCrustalProvenanceActive(stateInOut.provenanceState, cellCount);
    const bool trackLayerBoundWater =
        stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex].size() == cellCount &&
        stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex].size() == cellCount &&
        stateInOut.layerBoundWaterMassPerSquareMeter[upperCrustLayerIndex].size() == cellCount;

    constexpr std::uint32_t chunkSize = 4096U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkCapUpdates(chunkCount);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkLowerUpdates(chunkCount);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkUpperUpdates(chunkCount);
    std::vector<std::uint8_t> chunkCompacted(chunkCount, 0U);

    const auto compactChunk = [&](std::size_t chunkIndex) {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + chunkSize, cellCount));
        std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, beginCell);
        std::size_t lowerCursor = findStratigraphyInventoryCursorStart(lowerCells, beginCell);
        std::size_t upperCursor = findStratigraphyInventoryCursorStart(upperCells, beginCell);
        const auto advanceSlot = advanceStratigraphyInventoryCursor;

        auto& capUpdates = chunkCapUpdates[chunkIndex];
        auto& lowerUpdates = chunkLowerUpdates[chunkIndex];
        auto& upperUpdates = chunkUpperUpdates[chunkIndex];
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> capSpecies{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> buriedLowerSpecies{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> buriedUpperSpecies{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> retainedSpecies{};

        const auto isVolatileCapSpecies = [&](std::uint8_t speciesKey) noexcept -> bool {
            if (speciesKey == 0U || speciesKey >= maximumIndexedSpeciesKey || lookup.equations[speciesKey] == nullptr) {
                return false;
            }
            const auto& equation = *lookup.equations[speciesKey];
            return equation.conservedChemicalFamily == thermodynamics::volatileChemicalFamily ||
                   equation.conservedChemicalFamily == thermodynamics::hydrousChemicalFamily ||
                   equation.volatileCondensationTemperatureKelvin > 0.0;
        };

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double existingCap = std::max(static_cast<double>(capThicknesses[cellIndex]), 0.0);
            if (!(existingCap > surfaceCapBurialTransferThresholdMeters)) {
                continue;
            }
            const std::uint32_t capSlot = advanceSlot(capCells, capCursor, cellIndex);
            const std::uint32_t speciesCount =
                readLayerSpeciesThicknesses(stateInOut, surfaceCapLayerIndex, cellIndex, capSpecies, capSlot, true);

            // Exclude all volatile chemical-family species (sulfur, future water/ice) from lithification burial into
            // continental upperCrust or mafic lowerCrust; evaluate the compaction threshold strictly on non-volatile
            // solid surface-cap constituents and route each non-volatile species by its own EOS classification.
            double nonVolatileThicknessMeters = 0.0;
            for (std::uint32_t index = 0U; index < speciesCount; ++index) {
                if (!isVolatileCapSpecies(capSpecies[index].speciesKey)) {
                    nonVolatileThicknessMeters += capSpecies[index].thicknessMeters;
                }
            }
            if (!(nonVolatileThicknessMeters > surfaceCapBurialTransferThresholdMeters)) {
                continue;
            }

            const double nonVolatileBuriedFraction = std::clamp(
                (nonVolatileThicknessMeters - surfaceCapBurialTransferThresholdMeters) / nonVolatileThicknessMeters,
                0.0, 1.0);
            const double nonVolatileRetainedFraction = 1.0 - nonVolatileBuriedFraction;
            std::uint32_t buriedLowerCount = 0U;
            std::uint32_t buriedUpperCount = 0U;
            std::uint32_t retainedCount = 0U;
            double priorCapMassPerArea = 0.0;
            double buriedLowerMassPerArea = 0.0;
            double buriedUpperMassPerArea = 0.0;
            for (std::uint32_t index = 0U; index < speciesCount; ++index) {
                const std::uint8_t key = capSpecies[index].speciesKey;
                const double thickness = capSpecies[index].thicknessMeters;
                if (!(thickness > 0.0)) {
                    continue;
                }
                const double speciesDensity = speciesReferenceDensity(lookup, key);
                priorCapMassPerArea += thickness * speciesDensity;
                if (isVolatileCapSpecies(key)) {
                    retainedSpecies[retainedCount++] = SpeciesThicknessContribution{
                        .speciesKey = key,
                        .thicknessMeters = thickness,
                    };
                    continue;
                }
                const double buriedThickness = thickness * nonVolatileBuriedFraction;
                const double retainedThickness = thickness * nonVolatileRetainedFraction;
                if (retainedThickness > 0.0) {
                    retainedSpecies[retainedCount++] = SpeciesThicknessContribution{
                        .speciesKey = key,
                        .thicknessMeters = retainedThickness,
                    };
                }
                if (buriedThickness > 0.0) {
                    if (isSpeciesBuoyantEndmember(lookup, key, lookup.defaultMantleDensityKilogramsPerCubicMeter)) {
                        buriedUpperSpecies[buriedUpperCount++] = SpeciesThicknessContribution{
                            .speciesKey = key,
                            .thicknessMeters = buriedThickness,
                        };
                        buriedUpperMassPerArea += buriedThickness * speciesDensity;
                    } else {
                        buriedLowerSpecies[buriedLowerCount++] = SpeciesThicknessContribution{
                            .speciesKey = key,
                            .thicknessMeters = buriedThickness,
                        };
                        buriedLowerMassPerArea += buriedThickness * speciesDensity;
                    }
                }
            }

            if (buriedLowerCount > 0U) {
                const double existingLower = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][cellIndex]), 0.0);
                const std::uint32_t lowerSlot = advanceSlot(lowerCells, lowerCursor, cellIndex);
                mixLayerMultiSpeciesCompositionIntoBuffer(
                    stateInOut, lowerCrustLayerIndex, cellIndex, existingLower,
                    std::span<const SpeciesThicknessContribution>(buriedLowerSpecies.data(), buriedLowerCount),
                    lowerUpdates, lowerSlot, true);
            }
            if (buriedUpperCount > 0U) {
                const double existingUpper = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][cellIndex]), 0.0);
                const std::uint32_t upperSlot = advanceSlot(upperCells, upperCursor, cellIndex);
                mixLayerMultiSpeciesCompositionIntoBuffer(
                    stateInOut, upperCrustLayerIndex, cellIndex, existingUpper,
                    std::span<const SpeciesThicknessContribution>(buriedUpperSpecies.data(), buriedUpperCount),
                    upperUpdates, upperSlot, true);
            }
            commitLayerSpeciesComposition(
                stateInOut, surfaceCapLayerIndex, cellIndex,
                std::span<const SpeciesThicknessContribution>(retainedSpecies.data(), retainedCount), capUpdates,
                capSlot != invalidStratigraphyInventorySlot);
            if (priorCapMassPerArea > 0.0) {
                const double toLowerMassFraction = std::clamp(buriedLowerMassPerArea / priorCapMassPerArea, 0.0, 1.0);
                const double toUpperMassFraction =
                    std::clamp(buriedUpperMassPerArea / priorCapMassPerArea, 0.0, 1.0 - toLowerMassFraction);
                if (trackProvenance) {
                    splitProvenanceSurfaceCapCompactionInCell(stateInOut.provenanceState, cellIndex,
                                                              toLowerMassFraction, toUpperMassFraction);
                }
                if (trackLayerBoundWater) {
                    const double capWaterPerArea =
                        std::max(static_cast<double>(
                                     stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex][cellIndex]),
                                 0.0);
                    if (capWaterPerArea > 0.0) {
                        const double toLowerWater = capWaterPerArea * toLowerMassFraction;
                        const double toUpperWater = capWaterPerArea * toUpperMassFraction;
                        const double retainedWater = std::max(0.0, capWaterPerArea - toLowerWater - toUpperWater);
                        stateInOut.layerBoundWaterMassPerSquareMeter[surfaceCapLayerIndex][cellIndex] =
                            static_cast<float>(retainedWater);
                        if (toLowerWater > 0.0) {
                            stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex]
                                                                        [cellIndex] = static_cast<float>(
                                std::max(
                                    static_cast<double>(
                                        stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex][cellIndex]),
                                    0.0) +
                                toLowerWater);
                        }
                        if (toUpperWater > 0.0) {
                            stateInOut.layerBoundWaterMassPerSquareMeter[upperCrustLayerIndex]
                                                                        [cellIndex] = static_cast<float>(
                                std::max(
                                    static_cast<double>(
                                        stateInOut.layerBoundWaterMassPerSquareMeter[upperCrustLayerIndex][cellIndex]),
                                    0.0) +
                                toUpperWater);
                        }
                    }
                }
            }
            chunkCompacted[chunkIndex] = 1U;
        }
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, compactChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            compactChunk(chunkIndex);
        }
    }

    const bool anyCellCompacted = std::ranges::any_of(chunkCompacted, [](std::uint8_t flag) {
        return flag != 0U;
    });
    if (anyCellCompacted) {
        applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex],
                                             chunkCapUpdates);
        applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex],
                                             chunkLowerUpdates);
        applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex],
                                             chunkUpperUpdates);
    }
    return anyCellCompacted;
}

} // namespace derivean::simulation::crustalSurface
