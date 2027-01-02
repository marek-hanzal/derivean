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
    const std::uint8_t selfConstituentMask = selfRetention.selfConstituentMask;
    for (std::uint32_t unitIndex = 0U; unitIndex < selfActiveCount; ++unitIndex) {
        const auto& sourceLayer = snapshotLayers[unitIndex];
        if (subductFraction > 0.0) {
            if ((selfConstituentMask & stratigraphyConstituentCarbonateBit) != 0U) {
                output.subductedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter +=
                    std::max(0.0, sourceLayer.carbonateCarbonDioxideMassPerArea[columnIndex]) * subductFraction;
            }
            if ((selfConstituentMask & stratigraphyConstituentEvaporiteBit) != 0U) {
                output.subductedEvaporiteMassPerAreaKilogramsPerSquareMeter +=
                    std::max(0.0, sourceLayer.evaporiteMassPerArea[columnIndex]) * subductFraction;
            }
            if ((selfConstituentMask & stratigraphyConstituentPoreFluidBit) != 0U) {
                output.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter +=
                    std::max(0.0, sourceLayer.poreFluidMassPerArea[columnIndex]) * subductFraction;
            }
            if ((selfConstituentMask & stratigraphyConstituentDissolvedSoluteBit) != 0U) {
                output.subductedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +=
                    std::max(0.0, sourceLayer.dissolvedCarbonateSoluteMassPerArea[columnIndex]) * subductFraction;
                output.subductedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
                    std::max(0.0, sourceLayer.dissolvedSilicaAndIronSoluteMassPerArea[columnIndex]) * subductFraction;
                output.subductedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
                    std::max(0.0, sourceLayer.dissolvedHaliteSaltsSoluteMassPerArea[columnIndex]) * subductFraction;
            }
        }
        const auto retainedSlice = detail::buildScaledStratigraphicSliceFromLayerPointers(
            sourceLayer, columnIndex, retainedBasalt, retainedFelsic, retainedIron, retainedVolatile,
            selfConstituentMask);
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

        const std::uint8_t donorConstituentMask = contribution.donorConstituentMask;
        if (contribution.accreteOntoTopAsOffscrapedVeneer) {
            detail::WorkingHorizonAccumulator veneerAccumulator{};
            bool hasVeneer = false;
            for (std::uint32_t donorUnitIndex = 0U; donorUnitIndex < donorActiveCount; ++donorUnitIndex) {
                const auto& donorLayer = snapshotLayers[donorUnitIndex];
                const auto slice = detail::buildScaledStratigraphicSliceFromLayerPointers(
                    donorLayer, donorColumn, basaltScale, felsicScale, ironScale, volatileScale, donorConstituentMask);
                if (slice.totalBulkMassPerArea > 0.0) {
                    if (!hasVeneer) {
                        veneerAccumulator.initializeFromScaledSlice(slice, donorLayer, donorColumn);
                        hasVeneer = true;
                    } else {
                        veneerAccumulator.accumulateScaledSlice(slice, donorLayer, donorColumn, false);
                    }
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
        std::uint32_t cachedFirstSedimentSlot = detail::advectionWorkingStackCapacity;
        for (std::uint32_t donorUnitIndex = 0U; donorUnitIndex < donorActiveCount; ++donorUnitIndex) {
            const auto& donorLayer = snapshotLayers[donorUnitIndex];
            const auto slice = detail::buildScaledStratigraphicSliceFromLayerPointers(
                donorLayer, donorColumn, basaltScale, felsicScale, ironScale, volatileScale, donorConstituentMask);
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
                cachedFirstSedimentSlot = detail::advectionWorkingStackCapacity;
                continue;
            }
            if (cachedFirstSedimentSlot >= detail::advectionWorkingStackCapacity) {
                cachedFirstSedimentSlot = workingStack.findFirstSedimentarySlot();
            }
            const std::uint32_t firstSedimentSlot = cachedFirstSedimentSlot;
            if (firstSedimentSlot >= workingStack.count) {
                const bool willCompact = workingStack.count >= detail::advectionWorkingStackCapacity;
                workingStack.pushScaledSlice(slice, donorLayer, donorColumn, true);
                if (willCompact || !sliceIsSedimentary) {
                    cachedFirstSedimentSlot = detail::advectionWorkingStackCapacity;
                }
                ++donorSupracrustalIndex;
                continue;
            }
            const std::uint32_t receiverSupracrustalCount = workingStack.count - firstSedimentSlot;
            if (donorSupracrustalIndex >= receiverSupracrustalCount) {
                const auto& currentTop = workingStack.slotAt(workingStack.count - 1U);
                const bool distinctUpperFormation =
                    slice.bulkThicknessMeters >= minimumDistinctHorizonOpeningThicknessMeters &&
                    currentTop.dominantLithology != slice.dominantLithology;
                const bool willCompact =
                    distinctUpperFormation && (workingStack.count >= detail::advectionWorkingStackCapacity);
                workingStack.pushScaledSlice(slice, donorLayer, donorColumn, distinctUpperFormation);
                if (willCompact || (!distinctUpperFormation && !sliceIsSedimentary)) {
                    cachedFirstSedimentSlot = detail::advectionWorkingStackCapacity;
                }
            } else {
                workingStack.slotAt(firstSedimentSlot + donorSupracrustalIndex)
                    .accumulateScaledSlice(slice, donorLayer, donorColumn, false);
                if (!sliceIsSedimentary && donorSupracrustalIndex == 0U) {
                    cachedFirstSedimentSlot = detail::advectionWorkingStackCapacity;
                }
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
        if (workingStack.slotAt(unitIndex).finalizeAndWriteDirectlyToLayerPointers(destinationLayers[writeIndex],
                                                                                   columnIndex, output)) {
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
