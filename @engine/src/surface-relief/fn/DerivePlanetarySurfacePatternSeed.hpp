#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Derives a persistent world-fixed spherical surface pattern seed strictly from planetSeed so solidified cooling
// plates, sea-ice floes, and ocean wave fields stay deterministically anchored across simulation revisions.
[[nodiscard]] inline std::uint64_t derivePlanetarySurfacePatternSeed(std::uint64_t planetSeed) noexcept {
    return 0x4D41474D413031ULL ^ planetSeed;
}

} // namespace derivean::engine::surfaceExplorer
