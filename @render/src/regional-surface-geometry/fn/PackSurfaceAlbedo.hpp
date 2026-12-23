#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Quantized voxel surface (bit 29 = 1, bit 30 = 0): IEEE-754 exponent in [64, 127].
inline constexpr std::uint32_t safeSurfaceAlbedoExponentTagBits = 0x20000000U;
// Continuous liquid wave mesh (bit 30 = 1, bit 29 = 0): IEEE-754 exponent in [128, 191].
inline constexpr std::uint32_t continuousLiquidWaterMeshTagBits = 0x40000000U;
inline constexpr std::uint32_t liquidWaterFractionBitShift = 27U;
inline constexpr std::uint32_t liquidWaterFractionBitMask = 3U;

// Quantizes a continuous [0, 1] open liquid water fraction into the 2 safe-float tag bits [27..28].
[[nodiscard]] inline std::uint32_t quantizeSurfaceLiquidWaterFraction(float liquidWaterFraction) noexcept {
    const float clampedFraction =
        std::isfinite(liquidWaterFraction) ? std::clamp(liquidWaterFraction, 0.0f, 1.0f) : 0.0f;
    return static_cast<std::uint32_t>(std::lround(clampedFraction * 3.0f)) & liquidWaterFractionBitMask;
}

// Packs linear sRGB matte diffuse albedo into 9-bit sqrt-encoded channels [0..26], 2-bit optical liquid water fraction
// [27..28], and surface mesh mode tag (bit 29 for quantized voxel surfaces, bit 30 for continuous liquid wave meshes).
// Every combination has sign bit 0 and IEEE-754 exponent in [64, 191] (strictly finite positive normal float).
[[nodiscard]] inline float packSurfaceMatteAlbedoToSafeFloat(glm::vec3 linearAlbedoRgb,
                                                             float liquidWaterFraction = 0.0f,
                                                             bool continuousLiquidWaveMesh = false) noexcept {
    const auto encodeChannel = [](float value) noexcept -> std::uint32_t {
        const float clamped = std::clamp(value, 0.0f, 1.0f);
        return static_cast<std::uint32_t>(std::lround(std::sqrt(clamped) * 511.0f)) & 511U;
    };
    const std::uint32_t waterTag = quantizeSurfaceLiquidWaterFraction(liquidWaterFraction);
    const std::uint32_t exponentTagBits =
        continuousLiquidWaveMesh ? continuousLiquidWaterMeshTagBits : safeSurfaceAlbedoExponentTagBits;
    const std::uint32_t packed = exponentTagBits | (waterTag << liquidWaterFractionBitShift) |
                                 encodeChannel(linearAlbedoRgb.r) | (encodeChannel(linearAlbedoRgb.g) << 9U) |
                                 (encodeChannel(linearAlbedoRgb.b) << 18U);
    return std::bit_cast<float>(packed);
}

// Mirrors PlanetSurface.vert.slang unpackSurfaceMatteAlbedo for exact linear RGB matte albedo interpolation.
[[nodiscard]] inline glm::vec3 unpackSurfaceMatteAlbedoFromSafeFloat(float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    constexpr float inverseChannelMaximum = 1.0f / 511.0f;
    const glm::vec3 encoded{
        static_cast<float>(bits & 511U) * inverseChannelMaximum,
        static_cast<float>((bits >> 9U) & 511U) * inverseChannelMaximum,
        static_cast<float>((bits >> 18U) & 511U) * inverseChannelMaximum,
    };
    return encoded * encoded;
}

[[nodiscard]] inline std::uint32_t readPackedSurfaceLiquidWaterTag(float packedWord) noexcept {
    return (std::bit_cast<std::uint32_t>(packedWord) >> liquidWaterFractionBitShift) & liquidWaterFractionBitMask;
}

[[nodiscard]] inline float unpackSurfaceLiquidWaterFractionFromSafeFloat(float packedWord) noexcept {
    return static_cast<float>(readPackedSurfaceLiquidWaterTag(packedWord)) * (1.0f / 3.0f);
}

[[nodiscard]] inline bool isPackedSurfaceContinuousLiquidWaterMesh(float packedWord) noexcept {
    return (std::bit_cast<std::uint32_t>(packedWord) & continuousLiquidWaterMeshTagBits) != 0U;
}

// Determines whether a surface cell belongs to the continuous liquid wave mesh (open ocean water and breaking
// whitecap crests) rather than a quantized voxel surface (rock, beaches, magma, or sea-ice floes). Independent of
// breakingWaveFoamFraction so whitecap crests stay smooth with zero stair walls while Fresnel attenuates with foam.
[[nodiscard]] inline bool isContinuousLiquidWaterMesh(bool hasWater, double effectiveWaterDepthMeters,
                                                      float seaIceBlendWeight = 0.0f) noexcept {
    const double clampedIce =
        std::isfinite(seaIceBlendWeight) ? std::clamp(static_cast<double>(seaIceBlendWeight), 0.0, 1.0) : 0.0;
    return hasWater && std::isfinite(effectiveWaterDepthMeters) && effectiveWaterDepthMeters >= 0.06 &&
           clampedIce < 0.05;
}

// Evaluates authoritative open liquid water optical fraction [0, 1] from local liquid depth, sea-ice cover, and
// breaking whitecap foam: dry rock, magma, sea-ice floes, and thick foam stay strictly 0.0.
[[nodiscard]] inline float computeLiquidWaterSurfaceFraction(bool hasWater, double effectiveWaterDepthMeters,
                                                             float seaIceBlendWeight = 0.0f,
                                                             float breakingFoamFraction = 0.0f) noexcept {
    if (!hasWater || !std::isfinite(effectiveWaterDepthMeters) || !(effectiveWaterDepthMeters > 0.0)) {
        return 0.0f;
    }
    const double normalizedDepth = std::clamp(effectiveWaterDepthMeters / 0.08, 0.0, 1.0);
    const double depthSmoothstep = normalizedDepth * normalizedDepth * (3.0 - 2.0 * normalizedDepth);
    const double clampedIce =
        std::isfinite(seaIceBlendWeight) ? std::clamp(static_cast<double>(seaIceBlendWeight), 0.0, 1.0) : 0.0;
    const double clampedFoam =
        std::isfinite(breakingFoamFraction) ? std::clamp(static_cast<double>(breakingFoamFraction), 0.0, 1.0) : 0.0;
    return static_cast<float>(std::clamp(depthSmoothstep * (1.0 - clampedIce) * (1.0 - clampedFoam), 0.0, 1.0));
}

} // namespace derivean::render::world
