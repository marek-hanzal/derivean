#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

// Sharper bare-bedrock and glaciated alpine ridge crease floors paired with primary 95 m angular rock crags and
// secondary 24 m strike-aligned fractured bedrock cuesta ribs (Davis, Suppe & Dahlen 1983; Scholz 2002; Roering,
// Kirchner & Dietrich 1999; Perlin 2002; docs/credits.md).
inline constexpr double tectonicRidgeBareCreaseFloor = 0.052;
inline constexpr double tectonicRidgeGlacierCreaseTightening = 0.020;

// Primary 95 m angular faceted rock-crag octave strictly gated on active alpine ridges and brittle fault escarpments.
inline constexpr double tectonicCragWavelengthMeters = 95.0;
inline constexpr double tectonicCragInverseWavelengthMeters = 1.0 / tectonicCragWavelengthMeters;
inline constexpr double tectonicCragAmplitudeMeters = 42.0;
inline constexpr double tectonicCragCreaseFloorSquared = 0.015;
inline constexpr double tectonicCragMeanOffset = 0.585;
inline constexpr double tectonicCragFacetBevelWeight = 0.28;
inline constexpr std::uint64_t tectonicCragSeedSalt = 0x7A41D90E3C62F819ULL;

// Secondary 28 m strike-aligned fractured bedrock crag / cuesta rib octave active on exposed steep alpine ridges,
// brittle fault scarps, and fractured rocky shield outcrops (suppressed on smooth plains, flat cratons, and soil
// hills).
inline constexpr double tectonicSecondaryCragWavelengthMeters = 28.0;
inline constexpr double tectonicSecondaryCragInverseWavelengthMeters = 1.0 / tectonicSecondaryCragWavelengthMeters;
inline constexpr double tectonicSecondaryCragAmplitudeMeters = 5.5;
inline constexpr double tectonicSecondaryCragCreaseFloorSquared = 0.028;
inline constexpr double tectonicSecondaryCragMeanOffset = 0.560;
inline constexpr double tectonicSecondaryCragCuestaBevelWeight = 0.36;
inline constexpr double tectonicSecondaryCragPolarityWarpRatio = 0.22;
inline constexpr std::uint64_t tectonicSecondaryCragSeedSalt = 0x3E7B9C15A248D60BULL;
inline constexpr double tectonicSecondaryCragMaskLowerBound = 0.34;
inline constexpr double tectonicSecondaryCragMaskUpperBound = 0.72;
inline constexpr double tectonicRockyShieldCragDamageLowerBound = 0.12;
inline constexpr double tectonicRockyShieldCragDamageUpperBound = 0.40;
inline constexpr double tectonicRockyShieldCragSlopeLowerBound = 0.008;
inline constexpr double tectonicRockyShieldCragSlopeUpperBound = 0.025;
inline constexpr double tectonicRockyShieldCragAmplitudeMeters = 2.2;

} // namespace derivean::engine::surfaceExplorer
