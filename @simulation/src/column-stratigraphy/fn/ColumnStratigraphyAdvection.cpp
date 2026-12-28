#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionAccumulator.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyMerge.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy {
namespace {

using detail::WorkingHorizonAccumulator;

void compactAccumulatorStackAtCapacity(std::array<WorkingHorizonAccumulator, maximumStratigraphicUnitsPerColumn>& stack,
                                       std::uint32_t& count) noexcept {
    if (count < 2U) {
        return;
    }
    const std::uint32_t lastCandidateLower = count >= 3U ? (count - 3U) : 0U;
    std::uint32_t bestLower = 0U;
    double bestCost = 1.0e30;
    for (std::uint32_t lowerIndex = 0U; lowerIndex <= lastCandidateLower; ++lowerIndex) {
        const StratigraphicHorizonUnit lowerUnit = stack[lowerIndex].finalizeUnit();
        const StratigraphicHorizonUnit upperUnit = stack[lowerIndex + 1U].finalizeUnit();
        const double cost = evaluateAdjacentUnitMergeCost(lowerUnit, upperUnit, lowerIndex);
        if (cost < bestCost) {
            bestCost = cost;
            bestLower = lowerIndex;
        }
    }
    const StratigraphicHorizonUnit merged =
        mergeStratigraphicHorizonUnits(stack[bestLower].finalizeUnit(), stack[bestLower + 1U].finalizeUnit(), true);
    WorkingHorizonAccumulator replacement{};
    replacement.preserveOlderProvenance = true;
    replacement.accumulateUnit(merged, evaluateHorizonMassAndThickness(merged), true);
    stack[bestLower] = replacement;
    for (std::uint32_t shiftIndex = bestLower + 1U; shiftIndex + 1U < count; ++shiftIndex) {
        stack[shiftIndex] = stack[shiftIndex + 1U];
    }
    --count;
}

void pushUnitIntoAccumulatorStack(std::array<WorkingHorizonAccumulator, maximumStratigraphicUnitsPerColumn>& stack,
                                  std::uint32_t& count, std::uint32_t slotLimit,
                                  const StratigraphicHorizonUnit& incoming,
                                  const HorizonMassAndThicknessSummary& incomingSummary, bool appendOnTop) noexcept {
    if (count == 0U) {
        stack[0U].reset();
        stack[0U].accumulateUnit(incoming, incomingSummary, true);
        count = 1U;
        return;
    }
    if (!appendOnTop) {
        stack[count - 1U].accumulateUnit(incoming, incomingSummary, false);
        return;
    }
    if (count >= slotLimit) {
        compactAccumulatorStackAtCapacity(stack, count);
    }
    if (count < slotLimit) {
        stack[count].reset();
        stack[count].accumulateUnit(incoming, incomingSummary, true);
        ++count;
    } else {
        stack[count - 1U].accumulateUnit(incoming, incomingSummary, false);
    }
}

} // namespace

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
    thread_local std::array<WorkingHorizonAccumulator, maximumStratigraphicUnitsPerColumn> workingStack{};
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
            output.subductedPoreFluidMassPerAreaKilogramsPerSquareMeter +=
                std::max(0.0, sourceUnit.poreFluidMassPerAreaKilogramsPerSquareMeter) * subductFraction;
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
            WorkingHorizonAccumulator veneerAccumulator{};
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
                pushUnitIntoAccumulatorStack(workingStack, workingCount, slotLimit, combinedVeneer, veneerSummary,
                                             openWedgeHorizon);
            }
            continue;
        }

        const std::uint32_t existingCountBeforeNeighbor = workingCount;
        for (std::uint32_t donorUnitIndex = 0U; donorUnitIndex < donorActiveCount; ++donorUnitIndex) {
            const StratigraphicHorizonUnit donorUnit =
                readStratigraphicHorizonUnit(snapshot, contribution.donorColumnIndex, donorUnitIndex);
            const StratigraphicHorizonUnit slice =
                scaleStratigraphicUnitForTransfer(donorUnit, basaltScale, felsicScale, ironScale, volatileScale);
            const auto sliceSummary = evaluateHorizonMassAndThickness(slice);
            if (!(sliceSummary.totalBulkMassPerAreaKilogramsPerSquareMeter > 0.0)) {
                continue;
            }
            if (existingCountBeforeNeighbor == 0U) {
                pushUnitIntoAccumulatorStack(workingStack, workingCount, slotLimit, slice, sliceSummary, true);
                continue;
            }
            const bool sliceIsSedimentary = !isCrystallineDominatedUnit(slice);
            if (donorActiveCount > existingCountBeforeNeighbor && donorUnitIndex >= existingCountBeforeNeighbor) {
                const auto& currentTop = workingStack[workingCount - 1U];
                const bool sedimentOverBasement = currentTop.isCrystallineDominated() && sliceIsSedimentary;
                const bool buoyantFelsicOverMaficBasement =
                    currentTop.dominantLithology == HorizonDominantLithology::CrystallineMafic &&
                    sliceSummary.dominantLithology == HorizonDominantLithology::CrystallineFelsic;
                const bool distinctUpperFormation =
                    sedimentOverBasement || buoyantFelsicOverMaficBasement ||
                    (sliceSummary.bulkThicknessMeters >= minimumDistinctHorizonOpeningThicknessMeters &&
                     currentTop.dominantLithology != sliceSummary.dominantLithology);
                pushUnitIntoAccumulatorStack(workingStack, workingCount, slotLimit, slice, sliceSummary,
                                             distinctUpperFormation);
                continue;
            }
            const std::uint32_t mappedSlot = donorActiveCount > 1U
                                                 ? std::min(existingCountBeforeNeighbor - 1U,
                                                            static_cast<std::uint32_t>(std::llround(
                                                                static_cast<double>(donorUnitIndex) *
                                                                static_cast<double>(existingCountBeforeNeighbor - 1U) /
                                                                static_cast<double>(donorActiveCount - 1U))))
                                                 : 0U;
            if (sliceIsSedimentary && workingStack[mappedSlot].isCrystallineDominated()) {
                std::uint32_t upperSedimentSlot = workingCount;
                for (std::uint32_t candidate = mappedSlot + 1U; candidate < workingCount; ++candidate) {
                    if (!workingStack[candidate].isCrystallineDominated()) {
                        upperSedimentSlot = candidate;
                        break;
                    }
                }
                if (upperSedimentSlot < workingCount) {
                    workingStack[upperSedimentSlot].accumulateUnit(slice, sliceSummary, false);
                } else {
                    pushUnitIntoAccumulatorStack(workingStack, workingCount, slotLimit, slice, sliceSummary, true);
                }
                continue;
            }
            workingStack[mappedSlot].accumulateUnit(slice, sliceSummary, false);
        }
    }

    const std::uint32_t previousDestinationActive =
        std::min(static_cast<std::uint32_t>(destination.activeUnitCount[columnIndex]),
                 static_cast<std::uint32_t>(destination.layers.size()));
    for (std::uint32_t unitIndex = 0U; unitIndex < workingCount; ++unitIndex) {
        writeStratigraphicHorizonUnit(destination, columnIndex, unitIndex, workingStack[unitIndex].finalizeUnit());
    }
    for (std::uint32_t clearIndex = workingCount; clearIndex < previousDestinationActive; ++clearIndex) {
        clearStratigraphicHorizonSlot(destination, columnIndex, clearIndex);
    }
    destination.activeUnitCount[columnIndex] = static_cast<std::uint8_t>(workingCount);
    return output;
}

} // namespace derivean::simulation::columnStratigraphy
