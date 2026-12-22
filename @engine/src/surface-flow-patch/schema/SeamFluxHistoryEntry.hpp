#pragma once

#include <cstdint>

namespace derivean::engine::surfaceFlowPatch {

// Compact metadata entry inside one seam-flux history page.
// Nonzero substeps occupy one entry pointing into the page's contiguous payloadDoubles slab; consecutive explicit-zero
// substeps with matching edgeSlotCount compress losslessly into a single [first, last] interval with zero doubles.
struct SeamFluxHistoryEntry {
    std::uint64_t firstCanonicalSubstepIndex = 0U;
    std::uint64_t lastCanonicalSubstepIndex = 0U;
    std::uint32_t edgeSlotCount = 0U;
    std::uint32_t payloadDoubleOffset = 0U;
    bool isExplicitZero = false;

    [[nodiscard]] constexpr std::uint64_t substepSpanCount() const noexcept {
        return (lastCanonicalSubstepIndex >= firstCanonicalSubstepIndex)
                   ? (lastCanonicalSubstepIndex - firstCanonicalSubstepIndex + 1U)
                   : 0U;
    }
};

} // namespace derivean::engine::surfaceFlowPatch
