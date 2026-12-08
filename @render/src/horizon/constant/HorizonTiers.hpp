#pragma once

#include <cstdint>

namespace derivean::render::world {

inline constexpr std::uint32_t kNearHorizonSubdivision = 48U;
inline constexpr std::uint32_t kNearHorizonSubdivisionMultiplier = kNearHorizonSubdivision * kNearHorizonSubdivision;
inline constexpr float kHorizonParentBlendStartAltitudeMeters = 350000.0f;
inline constexpr float kHorizonCoarseAltitudeMeters = 400000.0f;

} // namespace derivean::render::world
