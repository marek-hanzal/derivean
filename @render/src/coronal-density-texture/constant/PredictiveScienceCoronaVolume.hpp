#pragma once

#include <cstdint>

namespace derivean::render::world {

// Predictive Science Inc. final 2020 eclipse model, converted to a Carrington grid.
// The resource manifest records the input, conversion, units and checksums.
inline constexpr char coronalDensityResourcePath[] = "volume/corona/psi-2020-electron-density.r16f";
inline constexpr std::uint32_t coronalDensityRadiusSampleCount = 96;
inline constexpr std::uint32_t coronalDensityColatitudeSampleCount = 128;
inline constexpr std::uint32_t coronalDensityLongitudeSampleCount = 256;
inline constexpr float coronalDensityMinimumSolarRadii = 1.05f;
inline constexpr float coronalDensityMaximumSolarRadii = 5.0f;
inline constexpr float coronalDensityReferenceElectronsPerCubicMeter = 1.0e12f;

} // namespace derivean::render::world
