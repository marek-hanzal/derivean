#pragma once

#include <cstdint>

namespace derivean::engine::horizonEnvelopePyramid {

// Band C (60..220+ km) curved spherical horizon envelope pyramid defaults in SI units.
inline constexpr double defaultHorizonInnerRadiusMeters = 60000.0;
inline constexpr double defaultHorizonOuterRadiusMeters = 220000.0;
inline constexpr double defaultPlanetaryReferenceRadiusMeters = 6371000.0;
inline constexpr std::uint32_t defaultHorizonAzimuthSectorCount = 32U;
inline constexpr double defaultSolarDiscAngularRadiusRadians = 0.00465;

// Relief-span thresholds transitioning dominant cell height from area mean to ridge/trough envelope preservation.
inline constexpr double ridgeProminenceBlendStartMeters = 15.0;
inline constexpr double ridgeProminenceBlendEndMeters = 120.0;

} // namespace derivean::engine::horizonEnvelopePyramid
