#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionPointers.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionStack.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/fn/PoreFluidSolutePartition.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

void copyUnmutatedColumnStratigraphyWithPointers(
    const ColumnStratigraphyState& snapshot, const detail::StratigraphicLayerAdvectionReadPointers* snapshotLayers,
    std::uint32_t snapshotLayerCount, ColumnStratigraphyState& destination,
    const detail::StratigraphicLayerAdvectionWritePointers* destinationLayers, std::uint32_t destinationLayerCount,
    std::size_t columnIndex) noexcept {
    const std::uint32_t sourceActiveCount =
        std::min(static_cast<std::uint32_t>(snapshot.activeUnitCount[columnIndex]), snapshotLayerCount);
    const std::uint32_t copyLimit = std::min(sourceActiveCount, destinationLayerCount);
    const std::uint32_t previousDestinationActive =
        std::min(static_cast<std::uint32_t>(destination.activeUnitCount[columnIndex]), destinationLayerCount);
    for (std::uint32_t unitIndex = 0U; unitIndex < copyLimit; ++unitIndex) {
        detail::copyStratigraphicHorizonSlotViaPointers(snapshotLayers[unitIndex], destinationLayers[unitIndex],
                                                        columnIndex);
    }
    const StratigraphicHorizonUnit emptyUnit{};
    for (std::uint32_t clearIndex = copyLimit; clearIndex < previousDestinationActive; ++clearIndex) {
        detail::writeStratigraphicHorizonUnitViaPointers(destinationLayers[clearIndex], columnIndex, emptyUnit);
    }
    destination.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(copyLimit);
}

ColumnAdvectionStratigraphyOutput applyConservativeStratigraphyAdvectionForColumnWithPointers(
    ColumnStratigraphyState& destination, const detail::StratigraphicLayerAdvectionWritePointers* destinationLayers,
    std::uint32_t destinationLayerCount, const ColumnStratigraphyState& snapshot,
    const detail::StratigraphicLayerAdvectionReadPointers* snapshotLayers, std::uint32_t snapshotLayerCount,
    std::size_t columnIndex, const SelfRetentionAdvectionFractions& selfRetention,
    std::span<const IncomingAdvectedStackContribution> incomingContributions) noexcept {
    ColumnAdvectionStratigraphyOutput output{};
    if (columnIndex >= snapshot.activeUnitCount.size() || destinationLayerCount == 0U) {
        return output;
    }
    const std::uint32_t slotLimit = std::min(maximumStratigraphicUnitsPerColumn, destinationLayerCount);
    const std::uint32_t selfActiveCount =
        std::min(static_cast<std::uint32_t>(snapshot.activeUnitCount[columnIndex]), snapshotLayerCount);

    // Reusable per-thread pool-indexed stack avoids per-column memset while keeping 100% deterministic accumulation
    // and deferring capacity compaction to one single pass right before finalizing surviving output layers.
    thread_local detail::WorkingHorizonAccumulatorStack workingStack{};
    workingStack.reset();

    const double retainedBasalt = std::clamp(selfRetention.retainedBasaltFraction, 0.0, 1.0);
    const double retainedFelsic = std::clamp(selfRetention.retainedFelsicFraction, 0.0, 1.0);
    const double retainedIron = std::clamp(selfRetention.retainedIronFraction, 0.0, 1.0);
    const double retainedVolatile = std::clamp(selfRetention.retainedVolatileAndCarbonateFraction, 0.0, 1.0);
    const double subductFraction = std::clamp(selfRetention.subductedCarbonateAndFluidFraction, 0.0, 1.0);
    for (std::uint32_t unitIndex = 0U; unitIndex < selfActiveCount; ++unitIndex) {
        const auto& sourceLayer = snapshotLayers[unitIndex];
        if (subductFraction > 0.0) {
            output.subductedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceLayer.carbonateCarbonDioxideMassPerArea[columnIndex]) * subductFraction;
            output.subductedEvaporiteMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceLayer.evaporiteMassPerArea[columnIndex]) * subductFraction;
            output.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceLayer.poreFluidMassPerArea[columnIndex]) * subductFraction;
            output.subductedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceLayer.dissolvedCarbonateSoluteMassPerArea[columnIndex]) * subductFraction;
            output.subductedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceLayer.dissolvedSilicaAndIronSoluteMassPerArea[columnIndex]) * subductFraction;
            output.subductedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceLayer.dissolvedHaliteSaltsSoluteMassPerArea[columnIndex]) * subductFraction;
        }
        const auto retainedSlice = detail::buildScaledStratigraphicSliceFromLayerPointers(
            sourceLayer, columnIndex, retainedBasalt, retainedFelsic, retainedIron, retainedVolatile);
        if (retainedSlice.totalBulkMassPerArea > 0.0 && workingStack.count < slotLimit) {
            workingStack.pushScaledSlice(retainedSlice, sourceLayer, columnIndex, true);
        }
    }

    for (const auto& contribution : incomingContributions) {
        if (contribution.donorColumnIndex >= snapshot.activeUnitCount.size()) {
            continue;
        }
        const std::uint32_t donorColumn = contribution.donorColumnIndex;
        const std::uint32_t donorActiveCount =
            std::min(static_cast<std::uint32_t>(snapshot.activeUnitCount[donorColumn]), snapshotLayerCount);
        const double areaRatio = std::max(0.0, contribution.areaRatioDonorToReceiver);
        const double basaltScale = std::max(0.0, contribution.basaltFractionOfDonor) * areaRatio;
        const double felsicScale = std::max(0.0, contribution.felsicFractionOfDonor) * areaRatio;
        const double ironScale = std::max(0.0, contribution.ironFractionOfDonor) * areaRatio;
        const double volatileScale = std::max(0.0, contribution.volatileAndCarbonateFractionOfDonor) * areaRatio;
        if (!(basaltScale > 0.0) && !(felsicScale > 0.0) && !(ironScale > 0.0) && !(volatileScale > 0.0)) {
            continue;
        }

        if (contribution.accreteOntoTopAsOffscrapedVeneer) {
            detail::WorkingHorizonAccumulator veneerAccumulator{};
            bool hasVeneer = false;
            for (std::uint32_t donorUnitIndex = 0U; donorUnitIndex < donorActiveCount; ++donorUnitIndex) {
                const auto& donorLayer = snapshotLayers[donorUnitIndex];
                const auto slice = detail::buildScaledStratigraphicSliceFromLayerPointers(
                    donorLayer, donorColumn, basaltScale, felsicScale, ironScale, volatileScale);
                if (slice.totalBulkMassPerArea > 0.0) {
                    veneerAccumulator.accumulateScaledSlice(slice, donorLayer, donorColumn, !hasVeneer);
                    hasVeneer = true;
                }
            }
            if (hasVeneer) {
                const HorizonDominantLithology veneerLithology = veneerAccumulator.evaluateDominantLithology();
                veneerAccumulator.dominantLithology = veneerLithology;
                const bool sedimentOverBasement =
                    workingStack.count > 0U && workingStack.slotAt(workingStack.count - 1U).isCrystallineDominated() &&
                    !veneerAccumulator.isCrystallineDominated();
                const bool openWedgeHorizon =
                    sedimentOverBasement ||
                    (workingStack.count > 0U &&
                     veneerAccumulator.bulkThicknessSum >= minimumDistinctHorizonOpeningThicknessMeters &&
                     workingStack.slotAt(workingStack.count - 1U).dominantLithology != veneerLithology);
                if (openWedgeHorizon) {
                    veneerAccumulator.basalUnconformitySharpness = 0.75F;
                }
                workingStack.pushVeneerAccumulator(veneerAccumulator, openWedgeHorizon);
            }
            continue;
        }

        const std::uint32_t existingCountBeforeNeighbor = workingStack.count;
        bool donorSeenSedimentaryHorizon = false;
        std::uint32_t donorSupracrustalIndex = 0U;
        for (std::uint32_t donorUnitIndex = 0U; donorUnitIndex < donorActiveCount; ++donorUnitIndex) {
            const auto& donorLayer = snapshotLayers[donorUnitIndex];
            const auto slice = detail::buildScaledStratigraphicSliceFromLayerPointers(
                donorLayer, donorColumn, basaltScale, felsicScale, ironScale, volatileScale);
            if (!(slice.totalBulkMassPerArea > 0.0)) {
                continue;
            }
            const bool sliceIsSedimentary = !slice.isCrystallineDominated;
            if (sliceIsSedimentary) {
                donorSeenSedimentaryHorizon = true;
            }
            if (existingCountBeforeNeighbor == 0U) {
                workingStack.pushScaledSlice(slice, donorLayer, donorColumn, true);
                continue;
            }
            // Donor plutonic/basal crystalline horizons (below all sediments in the donor) remain strictly inside the
            // receiver's basal crystalline zone, never inverting above or mixing into marine/continental cover.
            if (!sliceIsSedimentary && !donorSeenSedimentaryHorizon) {
                workingStack.mergeBasalCrystallineSlice(slice, donorLayer, donorColumn);
                continue;
            }
            const std::uint32_t firstSedimentSlot = workingStack.findFirstSedimentarySlot();
            if (firstSedimentSlot >= workingStack.count) {
                workingStack.pushScaledSlice(slice, donorLayer, donorColumn, true);
                ++donorSupracrustalIndex;
                continue;
            }
            const std::uint32_t receiverSupracrustalCount = workingStack.count - firstSedimentSlot;
            if (donorSupracrustalIndex >= receiverSupracrustalCount) {
                const auto& currentTop = workingStack.slotAt(workingStack.count - 1U);
                const bool distinctUpperFormation =
                    slice.bulkThicknessMeters >= minimumDistinctHorizonOpeningThicknessMeters &&
                    currentTop.dominantLithology != slice.dominantLithology;
                workingStack.pushScaledSlice(slice, donorLayer, donorColumn, distinctUpperFormation);
            } else {
                workingStack.slotAt(firstSedimentSlot + donorSupracrustalIndex)
                    .accumulateScaledSlice(slice, donorLayer, donorColumn, false);
            }
            ++donorSupracrustalIndex;
        }
    }

    // Single end-of-column compaction down to <= slotLimit (16) directly on WorkingHorizonAccumulator merge keys.
    workingStack.compactToSlotLimit(slotLimit);

    const std::uint32_t previousDestinationActive =
        std::min(static_cast<std::uint32_t>(destination.activeUnitCount[columnIndex]), destinationLayerCount);
    std::uint32_t writeIndex = 0U;
    for (std::uint32_t unitIndex = 0U; unitIndex < workingStack.count; ++unitIndex) {
        StratigraphicHorizonUnit finalized = workingStack.slotAt(unitIndex).finalizeUnit();
        if (finalized.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0 ||
            computeHorizonDissolvedSoluteMassPerAreaKilogramsPerSquareMeter(finalized) > 0.0) {
            const auto sanitized = sanitizeUnitPoreFluidAndSolutesConservatively(finalized);
            output.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter +=
                sanitized.releasedPoreFluidMassPerAreaKilogramsPerSquareMeter;
            output.subductedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +=
                sanitized.releasedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
            output.subductedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
                sanitized.releasedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
            output.subductedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
                sanitized.releasedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
        }
        const double totalMass = computeHorizonTotalSolidMassPerAreaKilogramsPerSquareMeter(finalized) +
                                 std::max(0.0, finalized.poreFluidMassPerAreaKilogramsPerSquareMeter) +
                                 computeHorizonDissolvedSoluteMassPerAreaKilogramsPerSquareMeter(finalized);
        if (totalMass > 0.0) {
            detail::writeStratigraphicHorizonUnitViaPointers(destinationLayers[writeIndex], columnIndex, finalized);
            ++writeIndex;
        }
    }
    const StratigraphicHorizonUnit emptyUnit{};
    for (std::uint32_t clearIndex = writeIndex; clearIndex < previousDestinationActive; ++clearIndex) {
        detail::writeStratigraphicHorizonUnitViaPointers(destinationLayers[clearIndex], columnIndex, emptyUnit);
    }
    destination.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(writeIndex);
    return output;
}

ColumnAdvectionStratigraphyOutput applyConservativeStratigraphyAdvectionForColumn(
    ColumnStratigraphyState& destination, const ColumnStratigraphyState& snapshot, std::size_t columnIndex,
    const SelfRetentionAdvectionFractions& selfRetention,
    std::span<const IncomingAdvectedStackContribution> incomingContributions) noexcept {
    std::array<detail::StratigraphicLayerAdvectionWritePointers, maximumStratigraphicUnitsPerColumn>
        destinationLayers{};
    std::array<detail::StratigraphicLayerAdvectionReadPointers, maximumStratigraphicUnitsPerColumn> snapshotLayers{};
    const std::uint32_t destinationLayerCount =
        detail::buildAdvectionLayerPointerTable<false>(destination, destinationLayers);
    const std::uint32_t snapshotLayerCount = detail::buildAdvectionLayerPointerTable<true>(snapshot, snapshotLayers);
    return applyConservativeStratigraphyAdvectionForColumnWithPointers(
        destination, destinationLayers.data(), destinationLayerCount, snapshot, snapshotLayers.data(),
        snapshotLayerCount, columnIndex, selfRetention, incomingContributions);
}

} // namespace derivean::simulation::columnStratigraphy
