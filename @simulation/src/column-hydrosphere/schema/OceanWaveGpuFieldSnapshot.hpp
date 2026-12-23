#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnHydrosphere {

// Authoritative CPU-synthesized two-scale 64x64 directional JONSWAP ocean wave field snapshot for GPU sampling.
// Each texel packs (etaNormalized, hilbertNormalized, dEtaNormalized/du [m^-1], dEtaNormalized/dv [m^-1]) as
// IEEE-754 binary16 RGBA in row-major [verticalRow * gridResolution + horizontalColumn] order.
struct OceanWaveGpuFieldSnapshot {
    static constexpr std::size_t gridResolution = 64U;

    bool active = false;
    std::uint64_t planetSeed = 0U;
    std::uint8_t dominantFaceIndex = 0U;
    core::Vector3Double faceNormalWorldUnit{};
    core::Vector3Double faceHorizontalTangentWorldUnit{};
    core::Vector3Double faceVerticalTangentWorldUnit{};
    core::Vector3Double dominantWindDirectionWorldUnit{};
    double stereographicScaledRadiusMeters = 0.0;
    double swellPatchLengthMeters = 256.0;
    double chopPatchLengthMeters = 41.3;
    double swellRootVarianceMeters = 0.0;
    double chopRootVarianceMeters = 0.0;
    double boundedStokesSteepnessCoefficient = 0.0;
    double significantWaveHeightMeters = 0.0;
    double capillaryRippleSlopeScale = 0.0;
    double swellSlopeVariance = 0.0;
    double chopSlopeVariance = 0.0;
    double dominantWindAngleRadians = 0.0;
    double peakWavenumberRadiansPerMeter = 0.0;
    double seaIceWaveDampingFactor = 1.0;
    double elapsedSeconds = 0.0;
    std::array<std::uint16_t, gridResolution * gridResolution * 4U> swellTileHalfFloatRgba{};
    std::array<std::uint16_t, gridResolution * gridResolution * 4U> chopTileHalfFloatRgba{};
};

} // namespace derivean::simulation::columnHydrosphere
