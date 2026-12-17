// Cohesive column-to-surface crust differentiation remap and uniform surface-cap compaction (~417 lines):
// C0-smooth conservative dual-Delaunay barycentric hat deposition and multi-species proportional burial compaction.
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/MaterialTotals.hpp"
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
    CrustalSurfaceState& stateInOut) {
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

    const bool hasBarycentricHatSupport =
        mapping.barycentricHatSolidAnglesByMantleColumn.size() == mantleColumnCount &&
        mapping.barycentricSupportOffsetsByMantleColumn.size() == static_cast<std::size_t>(mantleColumnCount) + 1U &&
        mapping.barycentricMantleColumns.size() == surfaceCellCount &&
        mapping.barycentricMantleWeights.size() == surfaceCellCount;

    world::CompensatedSum totalRequestedVolume{};
    world::CompensatedSum totalPreFloatVolume{};
    world::CompensatedSum totalPostFloatVolume{};

    struct ColumnSpeciesThicknessSlice {
        std::uint32_t beginEntry = 0U;
        std::uint32_t endEntry = 0U;
    };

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

            // Compute exact compensated normalization area over this mantle column's smooth C0 barycentric hat support.
            double hatAreaSquareMeters = 0.0;
            if (hasBarycentricHatSupport) {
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
            for (std::size_t slot = cursor; slot < groupEnd; ++slot) {
                const auto& entry = increments[orderedIndices[slot]];
                if (entry.productSpeciesKey == 0U || entry.productSpeciesKey >= maximumIndexedSpeciesKey ||
                    !(entry.productVolumeCubicMeters > 0.0) || !std::isfinite(entry.productVolumeCubicMeters)) {
                    continue;
                }
                world::accumulate(sourceGroupRequestedVolume, entry.productVolumeCubicMeters);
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
                const std::uint32_t supportBegin = mapping.barycentricSupportOffsetsByMantleColumn[columnIndex];
                const std::uint32_t supportEnd = mapping.barycentricSupportOffsetsByMantleColumn[columnIndex + 1U];
                world::CompensatedSum groupPreFloatVolume{};
                for (std::uint32_t supportSlot = supportBegin; supportSlot < supportEnd; ++supportSlot) {
                    const std::uint32_t cellIndex = mapping.barycentricSupportCellsByMantleColumn[supportSlot];
                    const double weight = mapping.barycentricSupportWeightsByMantleColumn[supportSlot];
                    const double cellArea =
                        radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
                    world::accumulate(groupPreFloatVolume, weight * columnTotalThickness * cellArea);
                }
                const double groupDepositedPreFloat = world::combined(groupPreFloatVolume);
                summary.maximumSourceRelativeErrorBeforeFloat =
                    std::max(summary.maximumSourceRelativeErrorBeforeFloat,
                             std::abs(groupDepositedPreFloat - groupRequestedVolume) / groupRequestedVolume);
            }

            cursor = groupEnd;
        }

        if (columnSpeciesThicknesses.empty()) {
            layerCursor = layerEnd;
            continue;
        }

        const auto targetSlotLookup = buildLayerMultiSpeciesSlotLookup(
            stateInOut.layerMultiSpeciesInventories[targetLayerIndex], surfaceCellCount);
        std::vector<StratigraphyCellSpeciesUpdate> layerUpdates;
        std::array<double, maximumIndexedSpeciesKey> cellSpeciesThicknesses{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> incomingContributions{};

        // Gather C0-smooth barycentric contributions from all 3 surrounding mantle columns in one single pass per cell,
        // eliminating coarse L_mantle Voronoi polygon seams while conserving exact species volume globally &
        // per-source.
        for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
            const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            if (!(cellArea > 0.0)) {
                continue;
            }
            std::uint32_t activeSpeciesMask = 0U;
            if (hasBarycentricHatSupport) {
                const auto& stencilColumns = mapping.barycentricMantleColumns[cellIndex];
                const auto& stencilWeights = mapping.barycentricMantleWeights[cellIndex];
                for (std::size_t corner = 0U; corner < 3U; ++corner) {
                    const double weight = stencilWeights[corner];
                    if (!(weight > 0.0)) {
                        continue;
                    }
                    const auto slice = columnSlices[stencilColumns[corner]];
                    for (std::uint32_t entryIndex = slice.beginEntry; entryIndex < slice.endEntry; ++entryIndex) {
                        const auto& contribution = columnSpeciesThicknesses[entryIndex];
                        const double weightedThickness = weight * contribution.thicknessMeters;
                        if (!(weightedThickness > 0.0)) {
                            continue;
                        }
                        const std::uint32_t bit = std::uint32_t{1U} << contribution.speciesKey;
                        if ((activeSpeciesMask & bit) == 0U) {
                            cellSpeciesThicknesses[contribution.speciesKey] = weightedThickness;
                            activeSpeciesMask |= bit;
                        } else {
                            cellSpeciesThicknesses[contribution.speciesKey] += weightedThickness;
                        }
                    }
                }
            } else {
                const std::uint32_t parentColumn = mapping.parentMantleColumnBySurfaceCell[cellIndex];
                const auto slice = columnSlices[parentColumn];
                for (std::uint32_t entryIndex = slice.beginEntry; entryIndex < slice.endEntry; ++entryIndex) {
                    const auto& contribution = columnSpeciesThicknesses[entryIndex];
                    if (!(contribution.thicknessMeters > 0.0)) {
                        continue;
                    }
                    const std::uint32_t bit = std::uint32_t{1U} << contribution.speciesKey;
                    if ((activeSpeciesMask & bit) == 0U) {
                        cellSpeciesThicknesses[contribution.speciesKey] = contribution.thicknessMeters;
                        activeSpeciesMask |= bit;
                    } else {
                        cellSpeciesThicknesses[contribution.speciesKey] += contribution.thicknessMeters;
                    }
                }
            }
            if (activeSpeciesMask == 0U) {
                continue;
            }

            std::uint32_t contributionCount = 0U;
            double cellTotalDeltaThickness = 0.0;
            std::uint32_t remainingMask = activeSpeciesMask;
            while (remainingMask != 0U) {
                const auto speciesKey = static_cast<std::uint32_t>(std::countr_zero(remainingMask));
                remainingMask &= remainingMask - 1U;
                const double thickness = cellSpeciesThicknesses[speciesKey];
                if (thickness > 0.0) {
                    incomingContributions[contributionCount++] = SpeciesThicknessContribution{
                        .speciesKey = static_cast<std::uint8_t>(speciesKey),
                        .thicknessMeters = thickness,
                    };
                    cellTotalDeltaThickness += thickness;
                }
            }
            if (contributionCount == 0U) {
                continue;
            }

            const double beforeThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[targetLayerIndex][cellIndex]), 0.0);
            const std::uint32_t existingSlot =
                targetSlotLookup.empty() ? invalidStratigraphyInventorySlot : targetSlotLookup[cellIndex];
            mixLayerMultiSpeciesCompositionIntoBuffer(
                stateInOut, targetLayerIndex, cellIndex, beforeThickness,
                std::span<const SpeciesThicknessContribution>(incomingContributions.data(), contributionCount),
                layerUpdates, existingSlot, true);
            const double afterThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[targetLayerIndex][cellIndex]), 0.0);
            world::accumulate(totalPreFloatVolume, cellTotalDeltaThickness * cellArea);
            world::accumulate(totalPostFloatVolume, (afterThickness - beforeThickness) * cellArea);
        }

        applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[targetLayerIndex], layerUpdates);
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
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> buriedSpecies{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> retainedSpecies{};

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double existingCap = std::max(static_cast<double>(capThicknesses[cellIndex]), 0.0);
            if (!(existingCap > surfaceCapBurialTransferThresholdMeters)) {
                continue;
            }
            const double buriedFraction =
                std::clamp((existingCap - surfaceCapBurialTransferThresholdMeters) / existingCap, 0.0, 1.0);
            const double retainedFraction = 1.0 - buriedFraction;
            const std::uint8_t capPrimaryKey = stateInOut.layerPrimarySpeciesKeys[surfaceCapLayerIndex][cellIndex];
            std::uint32_t burialLayer = lowerCrustLayerIndex;
            if (capPrimaryKey < maximumIndexedSpeciesKey && lookup.equations[capPrimaryKey] != nullptr) {
                const auto& equation = *lookup.equations[capPrimaryKey];
                const bool isBuoyantEndmember = equation.referenceDensityKilogramsPerCubicMeter <
                                                    lookup.defaultMantleDensityKilogramsPerCubicMeter &&
                                                equation.partialMeltProductComponent == 0U &&
                                                equation.metamorphicProductComponent == 0U;
                if (isBuoyantEndmember) {
                    burialLayer = upperCrustLayerIndex;
                }
            }

            const std::uint32_t capSlot = advanceSlot(capCells, capCursor, cellIndex);
            const std::uint32_t speciesCount =
                readLayerSpeciesThicknesses(stateInOut, surfaceCapLayerIndex, cellIndex, capSpecies, capSlot, true);
            for (std::uint32_t index = 0U; index < speciesCount; ++index) {
                buriedSpecies[index] = SpeciesThicknessContribution{
                    .speciesKey = capSpecies[index].speciesKey,
                    .thicknessMeters = capSpecies[index].thicknessMeters * buriedFraction,
                };
                retainedSpecies[index] = SpeciesThicknessContribution{
                    .speciesKey = capSpecies[index].speciesKey,
                    .thicknessMeters = capSpecies[index].thicknessMeters * retainedFraction,
                };
            }

            const double existingTarget =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[burialLayer][cellIndex]), 0.0);
            const std::uint32_t targetSlot = (burialLayer == upperCrustLayerIndex)
                                                 ? advanceSlot(upperCells, upperCursor, cellIndex)
                                                 : advanceSlot(lowerCells, lowerCursor, cellIndex);
            auto& targetUpdates = (burialLayer == upperCrustLayerIndex) ? upperUpdates : lowerUpdates;
            mixLayerMultiSpeciesCompositionIntoBuffer(
                stateInOut, burialLayer, cellIndex, existingTarget,
                std::span<const SpeciesThicknessContribution>(buriedSpecies.data(), speciesCount), targetUpdates,
                targetSlot, true);
            commitLayerSpeciesComposition(
                stateInOut, surfaceCapLayerIndex, cellIndex,
                std::span<const SpeciesThicknessContribution>(retainedSpecies.data(), speciesCount), capUpdates,
                capSlot != invalidStratigraphyInventorySlot);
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
