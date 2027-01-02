#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionAccumulator.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy::detail {

// Generous local stack capacity allowing all incoming donor horizons to accumulate cleanly before performing a single
// end-of-column compaction pass down to maximumStratigraphicUnitsPerColumn (16).
inline constexpr std::uint32_t advectionWorkingStackCapacity = 48U;

[[nodiscard]] inline double evaluateWorkingHorizonMergeCost(const WorkingHorizonMergeKey& lowerKey,
                                                            const WorkingHorizonMergeKey& upperKey,
                                                            std::uint32_t lowerIndex) noexcept {
    double cost = 0.20 * static_cast<double>(lowerIndex);
    if (lowerKey.isCrystalline != upperKey.isCrystalline) {
        cost += 8.0;
    } else if (!lowerKey.isCrystalline) {
        cost += 1.0;
    }
    if (lowerKey.dominantLithology != upperKey.dominantLithology) {
        cost += 2.5;
    }
    cost += std::abs(static_cast<double>(lowerKey.porosityFraction - upperKey.porosityFraction));
    cost += std::abs(static_cast<double>(lowerKey.cementationFraction - upperKey.cementationFraction));
    cost += 2.5 * static_cast<double>(upperKey.basalUnconformitySharpness);
    return cost;
}

// Pool-indexed working horizon stack: insertions and compactions shift 1-byte indices instead of copying 288-byte
// accumulators, and compaction evaluates 5-scalar merge keys directly without finalizeUnit() or trigonometry.
struct WorkingHorizonAccumulatorStack {
    std::array<WorkingHorizonAccumulator, advectionWorkingStackCapacity> pool{};
    std::array<std::uint8_t, advectionWorkingStackCapacity> order{};
    std::uint64_t usedPoolMask = 0ULL;
    std::uint32_t count = 0U;

    void reset() noexcept {
        usedPoolMask = 0ULL;
        count = 0U;
    }

    [[nodiscard]] WorkingHorizonAccumulator& slotAt(std::uint32_t position) noexcept {
        return pool[order[position]];
    }

    [[nodiscard]] const WorkingHorizonAccumulator& slotAt(std::uint32_t position) const noexcept {
        return pool[order[position]];
    }

    [[nodiscard]] std::uint8_t allocateUninitializedPoolSlot() noexcept {
        const auto freeSlot = static_cast<std::uint8_t>(std::countr_zero(~usedPoolMask));
        usedPoolMask |= (1ULL << freeSlot);
        return freeSlot;
    }

    void releasePoolSlot(std::uint8_t poolSlot) noexcept {
        usedPoolMask &= ~(1ULL << poolSlot);
    }

    [[nodiscard]] std::uint32_t findFirstSedimentarySlot() const noexcept {
        for (std::uint32_t slotIndex = 0U; slotIndex < count; ++slotIndex) {
            if (!slotAt(slotIndex).isCrystallineDominated()) {
                return slotIndex;
            }
        }
        return count;
    }

    void compactToSlotLimit(std::uint32_t slotLimit) noexcept {
        if (count <= slotLimit || count < 2U) {
            return;
        }
        std::array<WorkingHorizonMergeKey, advectionWorkingStackCapacity> keys{};
        for (std::uint32_t slotIndex = 0U; slotIndex < count; ++slotIndex) {
            keys[slotIndex] = slotAt(slotIndex).evaluateMergeKey();
        }
        while (count > slotLimit && count >= 2U) {
            const std::uint32_t lastCandidateLower = count >= 3U ? (count - 3U) : 0U;
            std::uint32_t bestLower = 0U;
            double bestCost = 1.0e30;
            for (std::uint32_t lowerIndex = 0U; lowerIndex <= lastCandidateLower; ++lowerIndex) {
                const double cost =
                    evaluateWorkingHorizonMergeCost(keys[lowerIndex], keys[lowerIndex + 1U], lowerIndex);
                if (cost < bestCost) {
                    bestCost = cost;
                    bestLower = lowerIndex;
                }
            }
            const std::uint8_t removedPoolSlot = order[bestLower + 1U];
            slotAt(bestLower).mergeFrom(pool[removedPoolSlot], true);
            releasePoolSlot(removedPoolSlot);
            for (std::uint32_t shiftIndex = bestLower + 1U; shiftIndex + 1U < count; ++shiftIndex) {
                order[shiftIndex] = order[shiftIndex + 1U];
                keys[shiftIndex] = keys[shiftIndex + 1U];
            }
            --count;
            keys[bestLower] = slotAt(bestLower).evaluateMergeKey();
        }
    }

    void insertScaledSliceAtSlot(std::uint32_t insertSlot, const ScaledStratigraphicSlice& slice,
                                 const StratigraphicLayerAdvectionReadPointers& layer,
                                 std::size_t sourceColumnIndex) noexcept {
        if (count >= advectionWorkingStackCapacity) {
            compactToSlotLimit(advectionWorkingStackCapacity - 1U);
        }
        const std::uint32_t clampedSlot = std::min(insertSlot, count);
        if (count < advectionWorkingStackCapacity) {
            const std::uint8_t freshSlot = allocateUninitializedPoolSlot();
            for (std::uint32_t shiftIndex = count; shiftIndex > clampedSlot; --shiftIndex) {
                order[shiftIndex] = order[shiftIndex - 1U];
            }
            order[clampedSlot] = freshSlot;
            pool[freshSlot].initializeFromScaledSlice(slice, layer, sourceColumnIndex);
            ++count;
        } else if (count > 0U) {
            slotAt(std::min(clampedSlot, count - 1U)).accumulateScaledSlice(slice, layer, sourceColumnIndex, false);
        }
    }

    void mergeBasalCrystallineSlice(const ScaledStratigraphicSlice& slice,
                                    const StratigraphicLayerAdvectionReadPointers& layer,
                                    std::size_t sourceColumnIndex) noexcept {
        const std::uint32_t firstSedimentSlot = findFirstSedimentarySlot();
        if (firstSedimentSlot == 0U) {
            insertScaledSliceAtSlot(0U, slice, layer, sourceColumnIndex);
            return;
        }
        std::uint32_t matchingSlot = firstSedimentSlot;
        for (std::uint32_t candidate = 0U; candidate < firstSedimentSlot; ++candidate) {
            if (slotAt(candidate).dominantLithology == slice.dominantLithology) {
                matchingSlot = candidate;
                if (slice.dominantLithology != HorizonDominantLithology::CrystallineFelsic) {
                    break;
                }
            }
        }
        if (matchingSlot < firstSedimentSlot) {
            slotAt(matchingSlot).accumulateScaledSlice(slice, layer, sourceColumnIndex, false);
            return;
        }
        if (slice.dominantLithology == HorizonDominantLithology::CrystallineFelsic ||
            slice.dominantLithology == HorizonDominantLithology::CrystallineMafic) {
            const std::uint32_t insertSlot =
                slice.dominantLithology == HorizonDominantLithology::CrystallineMafic ? 0U : firstSedimentSlot;
            insertScaledSliceAtSlot(insertSlot, slice, layer, sourceColumnIndex);
            return;
        }
        slotAt(0U).accumulateScaledSlice(slice, layer, sourceColumnIndex, false);
    }

    void pushScaledSlice(const ScaledStratigraphicSlice& slice, const StratigraphicLayerAdvectionReadPointers& layer,
                         std::size_t sourceColumnIndex, bool appendOnTop) noexcept {
        if (count == 0U) {
            const std::uint8_t freshSlot = allocateUninitializedPoolSlot();
            order[0U] = freshSlot;
            pool[freshSlot].initializeFromScaledSlice(slice, layer, sourceColumnIndex);
            count = 1U;
            return;
        }
        if (!appendOnTop) {
            slotAt(count - 1U).accumulateScaledSlice(slice, layer, sourceColumnIndex, false);
            return;
        }
        if (count >= advectionWorkingStackCapacity) {
            compactToSlotLimit(advectionWorkingStackCapacity - 1U);
        }
        if (count < advectionWorkingStackCapacity) {
            const std::uint8_t freshSlot = allocateUninitializedPoolSlot();
            order[count] = freshSlot;
            pool[freshSlot].initializeFromScaledSlice(slice, layer, sourceColumnIndex);
            ++count;
        } else {
            slotAt(count - 1U).accumulateScaledSlice(slice, layer, sourceColumnIndex, false);
        }
    }

    void pushVeneerAccumulator(WorkingHorizonAccumulator& veneer, bool openWedgeHorizon) noexcept {
        if (count == 0U) {
            const std::uint8_t freshSlot = allocateUninitializedPoolSlot();
            order[0U] = freshSlot;
            pool[freshSlot] = veneer;
            count = 1U;
            return;
        }
        if (!openWedgeHorizon) {
            slotAt(count - 1U).mergeFrom(veneer, false);
            return;
        }
        if (count >= advectionWorkingStackCapacity) {
            compactToSlotLimit(advectionWorkingStackCapacity - 1U);
        }
        if (count < advectionWorkingStackCapacity) {
            const std::uint8_t freshSlot = allocateUninitializedPoolSlot();
            order[count] = freshSlot;
            pool[freshSlot] = veneer;
            ++count;
        } else {
            slotAt(count - 1U).mergeFrom(veneer, false);
        }
    }
};

} // namespace derivean::simulation::columnStratigraphy::detail
