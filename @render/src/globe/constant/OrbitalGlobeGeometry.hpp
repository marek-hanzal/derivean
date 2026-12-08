#pragma once

#include <cstdint>

namespace derivean::render::world {

inline constexpr float kOrbitalGlobeRadialReliefScale = 0.000032f;
inline constexpr std::uint32_t kOrbitalGlobeSubdivision = 2U;
inline constexpr std::uint32_t kOrbitalGlobeSubdivisionMultiplier = kOrbitalGlobeSubdivision * kOrbitalGlobeSubdivision;

} // namespace derivean::render::world
