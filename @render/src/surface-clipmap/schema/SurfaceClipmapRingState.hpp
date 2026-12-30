#pragma once

#include <cstdint>

namespace derivean::render::world {

struct SurfaceClipmapDirtyRectangle {
    std::uint32_t ringIndex = 0U;
    std::uint32_t originTexelX = 0U;
    std::uint32_t originTexelY = 0U;
    std::uint32_t widthTexels = 0U;
    std::uint32_t heightTexels = 0U;
};

// Lightweight GPU-backed toroidal ring metadata (zero CPU texel mirrors; terrain height, emission, and matte albedo
// are baked directly on GPU from the shared ColumnContextClipmap).
struct SurfaceClipmapRingState {
    std::int64_t originGridX = 0;
    std::int64_t originGridY = 0;
    double baseElevationMeters = 0.0;
    bool initialized = false;
    bool hasEmission = false;
};

} // namespace derivean::render::world
