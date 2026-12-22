#pragma once

#include "surface-flow-patch/schema/SeamFluxHistoryPage.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

[[nodiscard]] inline bool areSeamFluxViewsEqual(const SurfaceFlowSeamFluxView& left,
                                                const SurfaceFlowSeamFluxView& right) noexcept {
    if (left.canonicalSubstepIndex != right.canonicalSubstepIndex || left.edgeSlotCount != right.edgeSlotCount ||
        left.isExplicitZero != right.isExplicitZero) {
        return false;
    }
    if (left.isExplicitZero) {
        return true;
    }
    return std::ranges::equal(left.edgeVolumeFluxesCubicMeters, right.edgeVolumeFluxesCubicMeters) &&
           std::ranges::equal(left.edgeMassFluxesKilograms, right.edgeMassFluxesKilograms) &&
           std::ranges::equal(left.edgeBulkEnthalpyFluxesJoules, right.edgeBulkEnthalpyFluxesJoules) &&
           std::ranges::equal(left.edgeSkinEnthalpyFluxesJoules, right.edgeSkinEnthalpyFluxesJoules);
}

[[nodiscard]] inline std::size_t findSeamFluxEntryIndexInPage(const SeamFluxHistoryPage& page,
                                                              std::uint64_t canonicalSubstepIndex) noexcept {
    std::size_t low = 0U;
    std::size_t high = page.entries.size();
    while (low < high) {
        const std::size_t middle = low + (high - low) / 2U;
        if (page.entries[middle].lastCanonicalSubstepIndex < canonicalSubstepIndex) {
            low = middle + 1U;
        } else {
            high = middle;
        }
    }
    return low;
}

} // namespace derivean::engine::surfaceFlowPatch
