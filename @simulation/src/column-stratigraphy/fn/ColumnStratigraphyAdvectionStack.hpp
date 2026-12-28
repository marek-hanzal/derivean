#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionAccumulator.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyMerge.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"

#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy::detail {

[[nodiscard]] inline std::uint32_t findFirstSedimentaryAccumulatorSlot(
    const std::array<WorkingHorizonAccumulator, maximumStratigraphicUnitsPerColumn>& stack,
    std::uint32_t count) noexcept {
    for (std::uint32_t slotIndex = 0U; slotIndex < count; ++slotIndex) {
        if (!stack[slotIndex].isCrystallineDominated()) {
            return slotIndex;
        }
    }
    return count;
}

inline void compactAccumulatorStackAtCapacity(
    std::array<WorkingHorizonAccumulator, maximumStratigraphicUnitsPerColumn>& stack, std::uint32_t& count) noexcept {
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

inline void insertUnitAtAccumulatorSlot(
    std::array<WorkingHorizonAccumulator, maximumStratigraphicUnitsPerColumn>& stack, std::uint32_t& count,
    std::uint32_t slotLimit, std::uint32_t insertSlot, const StratigraphicHorizonUnit& incoming,
    const HorizonMassAndThicknessSummary& incomingSummary) noexcept {
    if (count >= slotLimit) {
        compactAccumulatorStackAtCapacity(stack, count);
    }
    const std::uint32_t clampedSlot = std::min(insertSlot, count);
    if (count < slotLimit) {
        for (std::uint32_t shiftIndex = count; shiftIndex > clampedSlot; --shiftIndex) {
            stack[shiftIndex] = stack[shiftIndex - 1U];
        }
        stack[clampedSlot].reset();
        stack[clampedSlot].accumulateUnit(incoming, incomingSummary, true);
        ++count;
    } else if (count > 0U) {
        stack[std::min(clampedSlot, count - 1U)].accumulateUnit(incoming, incomingSummary, false);
    }
}

inline void mergeBasalCrystallineSliceIntoAccumulatorStack(
    std::array<WorkingHorizonAccumulator, maximumStratigraphicUnitsPerColumn>& stack, std::uint32_t& count,
    std::uint32_t slotLimit, const StratigraphicHorizonUnit& slice,
    const HorizonMassAndThicknessSummary& sliceSummary) noexcept {
    std::uint32_t firstSedimentSlot = findFirstSedimentaryAccumulatorSlot(stack, count);
    if (firstSedimentSlot == 0U) {
        insertUnitAtAccumulatorSlot(stack, count, slotLimit, 0U, slice, sliceSummary);
        return;
    }
    std::uint32_t matchingSlot = firstSedimentSlot;
    for (std::uint32_t candidate = 0U; candidate < firstSedimentSlot; ++candidate) {
        if (stack[candidate].dominantLithology == sliceSummary.dominantLithology) {
            matchingSlot = candidate;
            if (sliceSummary.dominantLithology != HorizonDominantLithology::CrystallineFelsic) {
                break;
            }
        }
    }
    if (matchingSlot < firstSedimentSlot) {
        stack[matchingSlot].accumulateUnit(slice, sliceSummary, false);
        return;
    }
    if (sliceSummary.dominantLithology == HorizonDominantLithology::CrystallineFelsic ||
        sliceSummary.dominantLithology == HorizonDominantLithology::CrystallineMafic) {
        if (count >= slotLimit) {
            compactAccumulatorStackAtCapacity(stack, count);
            firstSedimentSlot = findFirstSedimentaryAccumulatorSlot(stack, count);
        }
        const std::uint32_t insertSlot =
            sliceSummary.dominantLithology == HorizonDominantLithology::CrystallineMafic ? 0U : firstSedimentSlot;
        insertUnitAtAccumulatorSlot(stack, count, slotLimit, insertSlot, slice, sliceSummary);
        return;
    }
    stack[0U].accumulateUnit(slice, sliceSummary, false);
}

inline void pushUnitIntoAccumulatorStack(
    std::array<WorkingHorizonAccumulator, maximumStratigraphicUnitsPerColumn>& stack, std::uint32_t& count,
    std::uint32_t slotLimit, const StratigraphicHorizonUnit& incoming,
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

} // namespace derivean::simulation::columnStratigraphy::detail
