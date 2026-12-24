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
inline constexpr std::uint32_t snowIceCoverBitShift = 24U;
inline constexpr std::uint32_t snowIceCoverBitMask = 7U;
inline constexpr std::uint32_t liquidWaterFractionBitShift = 27U;
inline constexpr std::uint32_t liquidWaterFractionBitMask = 3U;

// Quantizes a continuous [0, 1] snow/ice cover fraction into the 3 safe-float tag bits [24..26].
[[nodiscard]] inline std::uint32_t quantizeSurfaceSnowIceCover(float snowIceCover) noexcept {
    const float clampedCover = std::isfinite(snowIceCover) ? std::clamp(snowIceCover, 0.0f, 1.0f) : 0.0f;
    return static_cast<std::uint32_t>(std::lround(clampedCover * 7.0f)) & snowIceCoverBitMask;
}

// Quantizes a continuous [0, 1] open liquid water fraction into the 2 safe-float tag bits [27..28].
[[nodiscard]] inline std::uint32_t quantizeSurfaceLiquidWaterFraction(float liquidWaterFraction) noexcept {
    const float clampedFraction =
        std::isfinite(liquidWaterFraction) ? std::clamp(liquidWaterFraction, 0.0f, 1.0f) : 0.0f;
    return static_cast<std::uint32_t>(std::lround(clampedFraction * 3.0f)) & liquidWaterFractionBitMask;
}

// Packs linear sRGB matte diffuse albedo into 8-bit sqrt-encoded channels [0..23], 3-bit snow/ice cover [24..26],
// 2-bit optical liquid water fraction [27..28], and surface mesh mode tag (bit 29 for quantized voxel surfaces,
// bit 30 for continuous liquid wave meshes). Every combination has sign bit 0 and IEEE-754 exponent in [64, 191]
// (strictly finite positive normal float).
[[nodiscard]] inline float packSurfaceMatteAlbedoToSafeFloat(glm::vec3 linearAlbedoRgb,
                                                             float liquidWaterFraction = 0.0f,
                                                             bool continuousLiquidWaveMesh = false,
                                                             float snowIceCover = 0.0f) noexcept {
    const auto encodeChannel = [](float value) noexcept -> std::uint32_t {
        const float clamped = std::clamp(value, 0.0f, 1.0f);
        return static_cast<std::uint32_t>(std::lround(std::sqrt(clamped) * 255.0f)) & 255U;
    };
    const std::uint32_t snowIceTag = quantizeSurfaceSnowIceCover(snowIceCover);
    const std::uint32_t waterTag = quantizeSurfaceLiquidWaterFraction(liquidWaterFraction);
    const std::uint32_t exponentTagBits =
        continuousLiquidWaveMesh ? continuousLiquidWaterMeshTagBits : safeSurfaceAlbedoExponentTagBits;
    const std::uint32_t packed = exponentTagBits | (waterTag << liquidWaterFractionBitShift) |
                                 (snowIceTag << snowIceCoverBitShift) | encodeChannel(linearAlbedoRgb.r) |
                                 (encodeChannel(linearAlbedoRgb.g) << 8U) | (encodeChannel(linearAlbedoRgb.b) << 16U);
    return std::bit_cast<float>(packed);
}

// Mirrors SurfaceAttributeUnpacking.slang unpackSurfaceMatteAlbedo for exact linear RGB matte albedo interpolation.
[[nodiscard]] inline glm::vec3 unpackSurfaceMatteAlbedoFromSafeFloat(float packedWord) noexcept {
    const std::uint32_t bits = std::bit_cast<std::uint32_t>(packedWord);
    constexpr float inverseChannelMaximum = 1.0f / 255.0f;
    const glm::vec3 encoded{
        static_cast<float>(bits & 255U) * inverseChannelMaximum,
        static_cast<float>((bits >> 8U) & 255U) * inverseChannelMaximum,
        static_cast<float>((bits >> 16U) & 255U) * inverseChannelMaximum,
    };
    return encoded * encoded;
}

[[nodiscard]] inline std::uint32_t readPackedSurfaceSnowIceCoverTag(float packedWord) noexcept {
    return (std::bit_cast<std::uint32_t>(packedWord) >> snowIceCoverBitShift) & snowIceCoverBitMask;
}

[[nodiscard]] inline float unpackSurfaceSnowIceCoverFromSafeFloat(float packedWord) noexcept {
    return static_cast<float>(readPackedSurfaceSnowIceCoverTag(packedWord)) * (1.0f / 7.0f);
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
