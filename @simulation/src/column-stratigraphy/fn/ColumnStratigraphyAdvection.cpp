#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionStack.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyMerge.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "column-stratigraphy/fn/PoreFluidSolutePartition.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

ColumnAdvectionStratigraphyOutput applyConservativeStratigraphyAdvectionForColumn(
    ColumnStratigraphyState& destination, const ColumnStratigraphyState& snapshot, std::size_t columnIndex,
    const SelfRetentionAdvectionFractions& selfRetention,
    std::span<const IncomingAdvectedStackContribution> incomingContributions) noexcept {
    ColumnAdvectionStratigraphyOutput output{};
    if (columnIndex >= snapshot.activeUnitCount.size() || destination.layers.empty()) {
        return output;
    }
    const std::uint32_t slotLimit =
        std::min(maximumStratigraphicUnitsPerColumn, static_cast<std::uint32_t>(destination.layers.size()));
    const std::uint32_t selfActiveCount = std::min(static_cast<std::uint32_t>(snapshot.activeUnitCount[columnIndex]),
                                                   static_cast<std::uint32_t>(snapshot.layers.size()));

    // Reusable per-thread accumulator array eliminates a 4.8 KB per-column memset while remaining 100% deterministic
    // because every opened slot is explicitly reset before accumulation.
    thread_local std::array<detail::WorkingHorizonAccumulator, maximumStratigraphicUnitsPerColumn> workingStack{};
    std::uint32_t workingCount = 0U;

    const double retainedBasalt = std::clamp(selfRetention.retainedBasaltFraction, 0.0, 1.0);
    const double retainedFelsic = std::clamp(selfRetention.retainedFelsicFraction, 0.0, 1.0);
    const double retainedIron = std::clamp(selfRetention.retainedIronFraction, 0.0, 1.0);
    const double retainedVolatile = std::clamp(selfRetention.retainedVolatileAndCarbonateFraction, 0.0, 1.0);
    const double subductFraction = std::clamp(selfRetention.subductedCarbonateAndFluidFraction, 0.0, 1.0);
    for (std::uint32_t unitIndex = 0U; unitIndex < selfActiveCount; ++unitIndex) {
        const StratigraphicHorizonUnit sourceUnit = readStratigraphicHorizonUnit(snapshot, columnIndex, unitIndex);
        if (subductFraction > 0.0) {
            output.subductedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceUnit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter) * subductFraction;
            output.subductedEvaporiteMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceUnit.evaporiteMassPerAreaKilogramsPerSquareMeter) * subductFraction;
            output.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceUnit.poreFluidMassPerAreaKilogramsPerSquareMeter) * subductFraction;
            output.subductedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceUnit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter) * subductFraction;
            output.subductedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceUnit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter) *
                subductFraction;
            output.subductedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceUnit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter) *
                subductFraction;
        }
        const StratigraphicHorizonUnit retainedUnit = scaleStratigraphicUnitForTransfer(
            sourceUnit, retainedBasalt, retainedFelsic, retainedIron, retainedVolatile);
        const auto retainedSummary = evaluateHorizonMassAndThickness(retainedUnit);
        if (retainedSummary.totalBulkMassPerAreaKilogramsPerSquareMeter > 0.0 && workingCount < slotLimit) {
            workingStack[workingCount].reset();
            workingStack[workingCount].accumulateUnit(retainedUnit, retainedSummary, true);
            ++workingCount;
        }
    }

    for (const auto& contribution : incomingContributions) {
        if (contribution.donorColumnIndex >= snapshot.activeUnitCount.size()) {
            continue;
        }
        const std::uint32_t donorActiveCount =
            std::min(static_cast<std::uint32_t>(snapshot.activeUnitCount[contribution.donorColumnIndex]),
                     static_cast<std::uint32_t>(snapshot.layers.size()));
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
                const StratigraphicHorizonUnit donorUnit =
                    readStratigraphicHorizonUnit(snapshot, contribution.donorColumnIndex, donorUnitIndex);
                const StratigraphicHorizonUnit slice =
                    scaleStratigraphicUnitForTransfer(donorUnit, basaltScale, felsicScale, ironScale, volatileScale);
                const auto sliceSummary = evaluateHorizonMassAndThickness(slice);
                if (sliceSummary.totalBulkMassPerAreaKilogramsPerSquareMeter > 0.0) {
                    veneerAccumulator.accumulateUnit(slice, sliceSummary, !hasVeneer);
                    hasVeneer = true;
                }
            }
            if (hasVeneer) {
                StratigraphicHorizonUnit combinedVeneer = veneerAccumulator.finalizeUnit();
                const auto veneerSummary = evaluateHorizonMassAndThickness(combinedVeneer);
                const bool sedimentOverBasement = workingCount > 0U &&
                                                  workingStack[workingCount - 1U].isCrystallineDominated() &&
                                                  !isCrystallineDominatedUnit(combinedVeneer);
                const bool openWedgeHorizon =
                    sedimentOverBasement ||
                    (workingCount > 0U &&
                     veneerSummary.bulkThicknessMeters >= minimumDistinctHorizonOpeningThicknessMeters &&
                     workingStack[workingCount - 1U].dominantLithology != veneerSummary.dominantLithology);
                if (openWedgeHorizon) {
                    combinedVeneer.basalUnconformitySharpness = 0.75F;
                }
                detail::pushUnitIntoAccumulatorStack(workingStack, workingCount, slotLimit, combinedVeneer,
                                                     veneerSummary, openWedgeHorizon);
            }
            continue;
        }

        const std::uint32_t existingCountBeforeNeighbor = workingCount;
        bool donorSeenSedimentaryHorizon = false;
        std::uint32_t donorSupracrustalIndex = 0U;
        for (std::uint32_t donorUnitIndex = 0U; donorUnitIndex < donorActiveCount; ++donorUnitIndex) {
            const StratigraphicHorizonUnit donorUnit =
                readStratigraphicHorizonUnit(snapshot, contribution.donorColumnIndex, donorUnitIndex);
            const StratigraphicHorizonUnit slice =
                scaleStratigraphicUnitForTransfer(donorUnit, basaltScale, felsicScale, ironScale, volatileScale);
            const auto sliceSummary = evaluateHorizonMassAndThickness(slice);
            if (!(sliceSummary.totalBulkMassPerAreaKilogramsPerSquareMeter > 0.0)) {
                continue;
            }
            const bool sliceIsSedimentary = !isCrystallineDominatedUnit(slice);
            if (sliceIsSedimentary) {
                donorSeenSedimentaryHorizon = true;
            }
            if (existingCountBeforeNeighbor == 0U) {
                detail::pushUnitIntoAccumulatorStack(workingStack, workingCount, slotLimit, slice, sliceSummary, true);
                continue;
            }
            // Donor plutonic/basal crystalline horizons (below all sediments in the donor) remain strictly inside the
            // receiver's basal crystalline zone, never inverting above or mixing into marine/continental cover.
            if (!sliceIsSedimentary && !donorSeenSedimentaryHorizon) {
                detail::mergeBasalCrystallineSliceIntoAccumulatorStack(workingStack, workingCount, slotLimit, slice,
                                                                       sliceSummary);
                continue;
            }
            const std::uint32_t firstSedimentSlot =
                detail::findFirstSedimentaryAccumulatorSlot(workingStack, workingCount);
            if (firstSedimentSlot >= workingCount) {
                detail::pushUnitIntoAccumulatorStack(workingStack, workingCount, slotLimit, slice, sliceSummary, true);
                ++donorSupracrustalIndex;
                continue;
            }
            const std::uint32_t receiverSupracrustalCount = workingCount - firstSedimentSlot;
            if (donorSupracrustalIndex >= receiverSupracrustalCount) {
                const auto& currentTop = workingStack[workingCount - 1U];
                const bool distinctUpperFormation =
                    sliceSummary.bulkThicknessMeters >= minimumDistinctHorizonOpeningThicknessMeters &&
                    currentTop.dominantLithology != sliceSummary.dominantLithology;
                detail::pushUnitIntoAccumulatorStack(workingStack, workingCount, slotLimit, slice, sliceSummary,
                                                     distinctUpperFormation);
            } else {
                workingStack[firstSedimentSlot + donorSupracrustalIndex].accumulateUnit(slice, sliceSummary, false);
            }
            ++donorSupracrustalIndex;
        }
    }

    const std::uint32_t previousDestinationActive =
        std::min(static_cast<std::uint32_t>(destination.activeUnitCount[columnIndex]),
                 static_cast<std::uint32_t>(destination.layers.size()));
    std::uint32_t writeIndex = 0U;
    for (std::uint32_t unitIndex = 0U; unitIndex < workingCount; ++unitIndex) {
        StratigraphicHorizonUnit finalized = workingStack[unitIndex].finalizeUnit();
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
            writeStratigraphicHorizonUnit(destination, columnIndex, writeIndex, finalized);
            ++writeIndex;
        }
    }
    for (std::uint32_t clearIndex = writeIndex; clearIndex < previousDestinationActive; ++clearIndex) {
        clearStratigraphicHorizonSlot(destination, columnIndex, clearIndex);
    }
    destination.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(writeIndex);
    return output;
}

} // namespace derivean::simulation::columnStratigraphy
