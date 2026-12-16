#pragma once

#include <cstdint>
#include <vector>

namespace derivean::render::world {

struct SurfaceClipmapDirtyRectangle {
    std::uint32_t ringIndex = 0U;
    std::uint32_t originTexelX = 0U;
    std::uint32_t originTexelY = 0U;
    std::uint32_t widthTexels = 0U;
    std::uint32_t heightTexels = 0U;
};

struct SurfaceClipmapRingState {
    std::int64_t originGridX = 0;
    std::int64_t originGridY = 0;
    double baseElevationMeters = 0.0;
    bool initialized = false;
    bool hasEmission = false;
    // Set when high-speed clipmap sampling observed a cold cascade tile so the ring self-heals once warm.
    bool builtWithNonBlockingFallback = false;
    // Row-major four-channel half-precision texels: (relativeHeightMeters, emissionRed, emissionGreen, emissionBlue).
    std::vector<std::uint16_t> texelsHalfFloat;
    // Row-major four-channel unsigned byte texels: gamma-2 encoded linear matte albedo (red, green, blue, 255).
    std::vector<std::uint8_t> albedoRgba8;
};

} // namespace derivean::render::world
