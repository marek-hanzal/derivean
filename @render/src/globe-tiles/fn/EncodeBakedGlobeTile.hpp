#pragma once

#include "arithmetic/fn/EncodeHalfFloat.hpp"
#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/schema/BakedGlobeTileData.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::world {

struct UnpackedGlobeTexelSample {
    float surfaceElevationMeters = 0.0f;
    float bedrockElevationMeters = 0.0f;
    float skinTemperatureKelvin = 0.0f;
    float liquidWaterMask = 0.0f;
    float dryLandMask = 1.0f;
    glm::vec3 linearMatteAlbedoRgb{0.14f, 0.125f, 0.105f};
};

[[nodiscard]] inline std::uint8_t encodeGlobeSquareRootAlbedoChannel(float linearValue) noexcept {
    const float clamped = std::clamp(std::isfinite(linearValue) ? linearValue : 0.0f, 0.0f, 1.0f);
    return static_cast<std::uint8_t>(std::clamp(std::sqrt(clamped) * 255.0f + 0.5f, 0.0f, 255.0f));
}

[[nodiscard]] inline std::uint8_t encodeGlobeUnitMaskByte(float maskValue) noexcept {
    const float clamped = std::clamp(std::isfinite(maskValue) ? maskValue : 0.0f, 0.0f, 1.0f);
    return static_cast<std::uint8_t>(std::clamp(clamped * 255.0f + 0.5f, 0.0f, 255.0f));
}

// Packs unpacked per-texel terrain samples into gamma-2 RGBA8 albedo+landMask and per-tile-rebased RGBA16F
// (surfaceElevationDelta, bedrockElevationDelta, skinTemperatureKelvin, liquidWaterMask) GPU atlas buffers.
inline void encodeBakedGlobeTileTexels(std::span<const UnpackedGlobeTexelSample> unpackedSamples,
                                       float baseElevationMeters, BakedGlobeTileData& bakedTileOut) noexcept {
    bakedTileOut.baseElevationMeters = baseElevationMeters;
    const std::size_t texelCount = std::min<std::size_t>(unpackedSamples.size(), globeTileTexelCountPerSlice);
    for (std::size_t texelIndex = 0U; texelIndex < texelCount; ++texelIndex) {
        const UnpackedGlobeTexelSample& sample = unpackedSamples[texelIndex];
        const std::size_t channelBase = texelIndex * 4U;
        bakedTileOut.albedoAndDryLandMaskRgba8[channelBase + 0U] =
            encodeGlobeSquareRootAlbedoChannel(sample.linearMatteAlbedoRgb.r);
        bakedTileOut.albedoAndDryLandMaskRgba8[channelBase + 1U] =
            encodeGlobeSquareRootAlbedoChannel(sample.linearMatteAlbedoRgb.g);
        bakedTileOut.albedoAndDryLandMaskRgba8[channelBase + 2U] =
            encodeGlobeSquareRootAlbedoChannel(sample.linearMatteAlbedoRgb.b);
        bakedTileOut.albedoAndDryLandMaskRgba8[channelBase + 3U] = encodeGlobeUnitMaskByte(sample.dryLandMask);

        bakedTileOut.elevationThermalWaterHalf4[channelBase + 0U] = core::encodeSinglePrecisionToHalfBits(
            sample.surfaceElevationMeters - baseElevationMeters, globeTileMaximumHalfFloatMagnitude);
        bakedTileOut.elevationThermalWaterHalf4[channelBase + 1U] = core::encodeSinglePrecisionToHalfBits(
            sample.bedrockElevationMeters - baseElevationMeters, globeTileMaximumHalfFloatMagnitude);
        bakedTileOut.elevationThermalWaterHalf4[channelBase + 2U] =
            core::encodeSinglePrecisionToHalfBits(sample.skinTemperatureKelvin, globeTileMaximumHalfFloatMagnitude);
        bakedTileOut.elevationThermalWaterHalf4[channelBase + 3U] =
            core::encodeSinglePrecisionToHalfBits(sample.liquidWaterMask, 1.0f);
    }
}

} // namespace derivean::render::world
