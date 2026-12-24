#pragma once

#include "column-hydrosphere/fn/OceanWavePatchCacheInternal.hpp"

#include <cstdint>
#include <memory>

namespace derivean::simulation::columnHydrosphere::detail {

// Acquires an immutable synthesized 64x64 two-scale ocean wave patch from the process-wide thread-safe shared cache.
// Concurrent misses for the same OceanWavePatchCacheKey are deduplicated via single-flight coordination so each new
// simulation tick synthesizes each active tile exactly once across all worker threads and GPU field export.
[[nodiscard]] std::shared_ptr<const OceanWaveSynthesizedPatch> acquireSharedOceanWaveSynthesizedPatch(
    const OceanWavePatchCacheKey& key) noexcept;

// Returns the monotonic count of unique patch syntheses executed by the shared cache (for cache-deduplication checks).
[[nodiscard]] std::uint64_t readSharedOceanWavePatchSynthesisCount() noexcept;

} // namespace derivean::simulation::columnHydrosphere::detail
