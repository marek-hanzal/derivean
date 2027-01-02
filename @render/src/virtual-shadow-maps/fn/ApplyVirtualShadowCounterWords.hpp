#pragma once

#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapTelemetry.hpp"

#include <array>
#include <cstdint>

namespace derivean::render::virtualShadowMaps {

// Applies asynchronous GPU counter words monotonically by frame index so out-of-order ring readbacks or uninitialized
// transfer slots can never regress telemetry or overwrite pending dirty/deferred page wakeups.
inline bool applyVirtualShadowCounterWords(
    VirtualShadowMapTelemetry& telemetry, std::uint32_t& lastHarvestedFrameIndex,
    std::uint32_t& lastHarvestedDirtyOrDeferredCount,
    const std::array<std::uint32_t, virtualShadowCounterWordCount>& counterWords) noexcept {
    const std::uint32_t harvestedFrameIndex = counterWords[6U];
    if (harvestedFrameIndex <= lastHarvestedFrameIndex) {
        return false;
    }
    telemetry.requestedPageCount = counterWords[0U];
    telemetry.cachedHitPageCount = counterWords[1U];
    telemetry.renderedDirtyPageCount = counterWords[2U];
    telemetry.allocatedPhysicalPages = counterWords[3U];
    telemetry.evictedPhysicalPages = counterWords[4U];
    telemetry.pendingBudgetDeferredPages = counterWords[5U];
    lastHarvestedFrameIndex = harvestedFrameIndex;
    lastHarvestedDirtyOrDeferredCount = counterWords[2U] + counterWords[5U];
    telemetry.pageCacheHitRate =
        (telemetry.requestedPageCount > 0U)
            ? (static_cast<double>(telemetry.cachedHitPageCount) / static_cast<double>(telemetry.requestedPageCount))
            : 1.0;
    return true;
}

} // namespace derivean::render::virtualShadowMaps
