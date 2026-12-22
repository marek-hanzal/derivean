#pragma once

#include "surface-flow-patch/schema/SeamFluxHistoryEntry.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// One contiguous seam-flux page holding up to surfaceFlowSeamHistoryRecordsPerPage entries and one flat payload slab.
// Sealed pages are strictly immutable and shared read-only via std::shared_ptr<const SeamFluxHistoryPage>.
struct SeamFluxHistoryPage {
    std::uint64_t pageIdentity = 0U;
    std::uint64_t firstCanonicalSubstepIndex = 0U;
    std::uint64_t lastCanonicalSubstepIndex = 0U;
    std::uint64_t logicalSubstepCount = 0U;
    std::vector<SeamFluxHistoryEntry> entries{};
    std::vector<double> payloadDoubles{};
};

} // namespace derivean::engine::surfaceFlowPatch
