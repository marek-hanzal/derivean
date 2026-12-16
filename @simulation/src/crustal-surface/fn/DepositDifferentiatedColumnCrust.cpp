// Cohesive column-to-surface crust differentiation remap and uniform surface-cap compaction (~302 lines):
// conservative child-area weighting and full multi-species proportional burial compaction into lower/upper crust.
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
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
    if (increments.empty()) {
        return summary;
    }

    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquaredSquareMeters = planetRadiusMeters * planetRadiusMeters;

    // Sort indices canonically by (mantleColumnIndex, targetLayerIndex, productSpeciesKey) so any caller
    // ordering produces bitwise identical multi-species mixing and exact volume conservation.
    std::vector<std::size_t> orderedIndices(increments.size());
    std::iota(orderedIndices.begin(), orderedIndices.end(), 0U);
    std::ranges::sort(orderedIndices, [&](std::size_t leftIndex, std::size_t rightIndex) noexcept {
        const auto& left = increments[leftIndex];
        const auto& right = increments[rightIndex];
        if (left.mantleColumnIndex != right.mantleColumnIndex) {
            return left.mantleColumnIndex < right.mantleColumnIndex;
        }
        if (left.targetLayerIndex != right.targetLayerIndex) {
            return left.targetLayerIndex < right.targetLayerIndex;
        }
        return left.productSpeciesKey < right.productSpeciesKey;
    });

    world::CompensatedSum totalRequestedVolume{};
    world::CompensatedSum totalPreFloatVolume{};
    world::CompensatedSum totalPostFloatVolume{};
    std::array<std::vector<StratigraphyCellSpeciesUpdate>, crustalStratigraphyLayerCount> layerSpeciesUpdates{};
    std::array<std::vector<std::uint32_t>, crustalStratigraphyLayerCount> layerSlotLookups{};
    for (std::uint32_t layerIndex = 0U; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        layerSlotLookups[layerIndex] =
            buildLayerMultiSpeciesSlotLookup(stateInOut.layerMultiSpeciesInventories[layerIndex], stateInOut.cellCount);
    }

    std::size_t cursor = 0U;
    while (cursor < orderedIndices.size()) {
        const auto& groupHead = increments[orderedIndices[cursor]];
        const std::uint32_t columnIndex = groupHead.mantleColumnIndex;
        const std::uint32_t targetLayerIndex = groupHead.targetLayerIndex;
        std::size_t groupEnd = cursor + 1U;
        while (groupEnd < orderedIndices.size() &&
               increments[orderedIndices[groupEnd]].mantleColumnIndex == columnIndex &&
               increments[orderedIndices[groupEnd]].targetLayerIndex == targetLayerIndex) {
            ++groupEnd;
        }

        if (columnIndex >= mapping.mantleColumnCount || targetLayerIndex >= crustalStratigraphyLayerCount) {
            cursor = groupEnd;
            continue;
        }

        const std::uint32_t childBegin = mapping.surfaceChildrenOffsetsByMantleColumn[columnIndex];
        const std::uint32_t childEnd = mapping.surfaceChildrenOffsetsByMantleColumn[columnIndex + 1U];
        world::CompensatedSum childAreaSum{};
        for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
            const std::uint32_t childCell = mapping.surfaceChildrenByMantleColumn[childSlot];
            const double childArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[childCell];
            if (childArea > 0.0) {
                world::accumulate(childAreaSum, childArea);
            }
        }
        const double totalChildAreaSquareMeters = world::combined(childAreaSum);
        if (!(totalChildAreaSquareMeters > 0.0)) {
            cursor = groupEnd;
            continue;
        }

        // Accumulate all distinct product species volumes targeting this (columnIndex, targetLayerIndex) jointly.
        std::array<std::uint8_t, maximumIndexedSpeciesKey> speciesKeys{};
        std::array<double, maximumIndexedSpeciesKey> speciesVolumes{};
        std::uint32_t speciesEntryCount = 0U;
        world::CompensatedSum sourceGroupRequestedVolume{};
        for (std::size_t slot = cursor; slot < groupEnd; ++slot) {
            const auto& entry = increments[orderedIndices[slot]];
            if (entry.productSpeciesKey == 0U || !(entry.productVolumeCubicMeters > 0.0) ||
                !std::isfinite(entry.productVolumeCubicMeters)) {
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

        // Normalized child-area weights w_i = A_i / sum(A_j) satisfy sum(w_i) == 1 identically,
        // giving uniform thickness h_s = (V_s * w_i) / A_i = V_s / sum(A_j) and exact sum(h_s * A_i) == V_s.
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> incomingContributions{};
        double groupTotalDeltaThickness = 0.0;
        for (std::uint32_t entryIndex = 0U; entryIndex < speciesEntryCount; ++entryIndex) {
            const double speciesDeltaThickness = speciesVolumes[entryIndex] / totalChildAreaSquareMeters;
            incomingContributions[entryIndex] = SpeciesThicknessContribution{
                .speciesKey = speciesKeys[entryIndex],
                .thicknessMeters = speciesDeltaThickness,
            };
            groupTotalDeltaThickness += speciesDeltaThickness;
        }
        const std::span<const SpeciesThicknessContribution> incomingSpan(incomingContributions.data(),
                                                                         speciesEntryCount);

        world::CompensatedSum groupPreFloatVolume{};
        world::CompensatedSum groupPostFloatVolume{};
        const auto& targetSlotLookup = layerSlotLookups[targetLayerIndex];
        for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
            const std::uint32_t childCell = mapping.surfaceChildrenByMantleColumn[childSlot];
            const double childArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[childCell];
            if (!(childArea > 0.0)) {
                continue;
            }
            const double beforeThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[targetLayerIndex][childCell]), 0.0);
            const std::uint32_t existingSlot =
                targetSlotLookup.empty() ? invalidStratigraphyInventorySlot : targetSlotLookup[childCell];
            mixLayerMultiSpeciesCompositionIntoBuffer(stateInOut, targetLayerIndex, childCell, beforeThickness,
                                                      incomingSpan, layerSpeciesUpdates[targetLayerIndex], existingSlot,
                                                      true);
            const double afterThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[targetLayerIndex][childCell]), 0.0);
            world::accumulate(groupPreFloatVolume, groupTotalDeltaThickness * childArea);
            world::accumulate(groupPostFloatVolume, (afterThickness - beforeThickness) * childArea);
        }

        const double groupDepositedPreFloat = world::combined(groupPreFloatVolume);
        const double groupDepositedPostFloat = world::combined(groupPostFloatVolume);
        world::accumulate(totalPreFloatVolume, groupDepositedPreFloat);
        world::accumulate(totalPostFloatVolume, groupDepositedPostFloat);
        summary.maximumSourceRelativeErrorBeforeFloat =
            std::max(summary.maximumSourceRelativeErrorBeforeFloat,
                     std::abs(groupDepositedPreFloat - groupRequestedVolume) / groupRequestedVolume);
        summary.maximumSourceRelativeErrorAfterFloat =
            std::max(summary.maximumSourceRelativeErrorAfterFloat,
                     std::abs(groupDepositedPostFloat - groupRequestedVolume) / groupRequestedVolume);

        cursor = groupEnd;
    }

    for (std::uint32_t layerIndex = 0U; layerIndex < crustalStratigraphyLayerCount; ++layerIndex) {
        applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[layerIndex],
                                             layerSpeciesUpdates[layerIndex]);
    }

    summary.requestedVolumeCubicMeters = world::combined(totalRequestedVolume);
    summary.depositedVolumeBeforeFloatStorageCubicMeters = world::combined(totalPreFloatVolume);
    summary.depositedVolumeAfterFloatStorageCubicMeters = world::combined(totalPostFloatVolume);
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
