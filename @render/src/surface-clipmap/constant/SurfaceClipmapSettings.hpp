#pragma once

#include <array>
#include <cstdint>

namespace derivean::render::world {

// Concentric multi-scale terrain heightfield and thermal emission clipmap constants (Losasso & Hoppe 2004,
// see docs/credits.md). Half-extents cover [256 m, 4,096 m, 65,536 m, 1,048,576 m] around the observer.
inline constexpr std::uint32_t surfaceClipmapRingCount = 4U;
inline constexpr std::uint32_t surfaceClipmapResolution = 128U;
inline constexpr std::uint32_t surfaceClipmapResolutionMask = surfaceClipmapResolution - 1U;
static_assert((surfaceClipmapResolution & surfaceClipmapResolutionMask) == 0U);

inline constexpr std::array<double, surfaceClipmapRingCount> surfaceClipmapTexelSpacingsMeters{
    4.0,
    64.0,
    1024.0,
    16384.0,
};

inline constexpr float surfaceClipmapEmissionMinimumTemperatureKelvin = 650.0f;
inline constexpr float surfaceClipmapMaximumHalfFloatValue = 60000.0f;
inline constexpr double surfaceClipmapBaseElevationRebaseThresholdMeters = 4000.0;

} // namespace derivean::render::world
