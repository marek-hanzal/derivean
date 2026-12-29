#pragma once

#include <array>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Point-evaluated 3D scalar distance and 100% data-driven solid/pore-fluid physical and optical attribution sampled
// from a planet-anchored StratifiedMatterVolumeTile.
struct StratifiedContinuumVolumeSample {
    double blendWeight = 0.0;
    double signedDistanceMeters = 1.0;
    std::uint32_t materialPropertyRowIndex = 0U;
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    std::uint8_t volumetricMatterClassTag = 1U;
    double porosityFraction = 0.2;
    double cementationFraction = 0.5;
    double brittleDamageFraction = 0.0;
    double temperatureKelvin = 293.15;
    double saturationFraction = 0.0;
    double wetDarkeningReflectanceFactor = 1.0;
    std::array<double, 3U> dryDiffuseAlbedoRedGreenBlue{0.35, 0.32, 0.28};
    double drySurfaceRoughness = 0.86;
    std::array<double, 3U> precipitateAlbedoRedGreenBlue{0.44, 0.38, 0.30};
    double precipitateAlbedoBlendScale = 0.25;
    double precipitateRoughnessDelta = -0.08;
    bool hasCoveringSpan = false;
};

} // namespace derivean::engine::stratifiedContinuum
