#pragma once

#include "arithmetic/fn/EncodeHalfFloat.hpp"
#include "globe-tiles/constant/GlobeTileSettings.hpp"
#include "globe-tiles/schema/BakedGlobeTileData.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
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

static_assert(sizeof(UnpackedGlobeTexelSample) == 32U);

[[nodiscard]] inline std::uint8_t encodeGlobeSquareRootAlbedoChannel(float linearValue) noexcept {
    const float clamped = std::clamp(std::isfinite(linearValue) ? linearValue : 0.0f, 0.0f, 1.0f);
    return static_cast<std::uint8_t>(std::clamp(std::sqrt(clamped) * 255.0f + 0.5f, 0.0f, 255.0f));
}

[[nodiscard]] inline std::uint8_t encodeGlobeUnitMaskByte(float maskValue) noexcept {
    const float clamped = std::clamp(std::isfinite(maskValue) ? maskValue : 0.0f, 0.0f, 1.0f);
    return static_cast<std::uint8_t>(std::clamp(clamped * 255.0f + 0.5f, 0.0f, 255.0f));
}

// Packs unpacked per-texel terrain samples into gamma-2 RGBA8 albedo+landMask and per-tile-rebased RGBA16F
// (surfaceElevationDelta, bedrockElevationDelta, skinTemperatureKelvin, liquidWaterMask) GPU atlas buffers using
// Google Highway 1.4.0 SIMD (Sqrt + DemoteTo float16; see docs/credits.md).
inline void encodeBakedGlobeTileTexels(std::span<const UnpackedGlobeTexelSample> unpackedSamples,
                                       float baseElevationMeters, BakedGlobeTileData& bakedTileOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    bakedTileOut.baseElevationMeters = baseElevationMeters;
    const std::size_t texelCount = std::min<std::size_t>(unpackedSamples.size(), globeTileTexelCountPerSlice);
    if (texelCount == 0U) {
        return;
    }

    const highway::FixedTag<float, 4> floatQuadTag;
    const highway::FixedTag<hwy::float16_t, 4> halfQuadTag;
    const highway::FixedTag<std::int32_t, 4> integerQuadTag;

    alignas(16) const std::array<float, 4U> elevationRebaseArray{baseElevationMeters, baseElevationMeters, 0.0f, 0.0f};
    alignas(16) const std::array<float, 4U> halfLowerLimits{-globeTileMaximumHalfFloatMagnitude,
                                                            -globeTileMaximumHalfFloatMagnitude,
                                                            -globeTileMaximumHalfFloatMagnitude, -1.0f};
    alignas(16) const std::array<float, 4U> halfUpperLimits{globeTileMaximumHalfFloatMagnitude,
                                                            globeTileMaximumHalfFloatMagnitude,
                                                            globeTileMaximumHalfFloatMagnitude, 1.0f};
    const auto elevationRebase = highway::Load(floatQuadTag, elevationRebaseArray.data());
    const auto halfMinimum = highway::Load(floatQuadTag, halfLowerLimits.data());
    const auto halfMaximum = highway::Load(floatQuadTag, halfUpperLimits.data());
    const auto zero = highway::Zero(floatQuadTag);
    const auto one = highway::Set(floatQuadTag, 1.0f);
    const auto byteScale = highway::Set(floatQuadTag, 255.0f);
    const auto halfRounding = highway::Set(floatQuadTag, 0.5f);

    std::uint8_t* albedoDestination = bakedTileOut.albedoAndDryLandMaskRgba8.data();
    std::uint16_t* halfDestination = bakedTileOut.elevationThermalWaterHalf4.data();

    for (std::size_t texelIndex = 0U; texelIndex < texelCount; ++texelIndex) {
        const auto* rawFloats = reinterpret_cast<const float*>(&unpackedSamples[texelIndex]);
        const std::size_t channelBase = texelIndex * 4U;

        // First 4 floats: (surfaceElevationMeters, bedrockElevationMeters, skinTemperatureKelvin, liquidWaterMask)
        const auto rawElevationThermal = highway::LoadU(floatQuadTag, rawFloats);
        const auto finiteElevationThermal = highway::IfThenElseZero(highway::IsFinite(rawElevationThermal),
                                                                    highway::Sub(rawElevationThermal, elevationRebase));
        const auto clampedElevationThermal = highway::Clamp(finiteElevationThermal, halfMinimum, halfMaximum);
        const auto encodedHalfQuad = highway::DemoteTo(halfQuadTag, clampedElevationThermal);
        highway::StoreU(encodedHalfQuad, halfQuadTag, reinterpret_cast<hwy::float16_t*>(halfDestination + channelBase));

        // Second 4 floats: (dryLandMask, albedo.r, albedo.g, albedo.b)
        const auto rawMaskAndAlbedo = highway::LoadU(floatQuadTag, rawFloats + 4U);
        const auto clampedUnit =
            highway::Clamp(highway::IfThenElseZero(highway::IsFinite(rawMaskAndAlbedo), rawMaskAndAlbedo), zero, one);
        const auto squareRootUnit = highway::Sqrt(clampedUnit);
        const auto quantizedSquareRoot =
            highway::ConvertTo(integerQuadTag, highway::MulAdd(squareRootUnit, byteScale, halfRounding));
        const auto quantizedLinear =
            highway::ConvertTo(integerQuadTag, highway::MulAdd(clampedUnit, byteScale, halfRounding));

        alignas(16) std::array<std::int32_t, 4U> squareRootLanes{};
        alignas(16) std::array<std::int32_t, 4U> linearLanes{};
        highway::Store(quantizedSquareRoot, integerQuadTag, squareRootLanes.data());
        highway::Store(quantizedLinear, integerQuadTag, linearLanes.data());
        albedoDestination[channelBase + 0U] = static_cast<std::uint8_t>(std::clamp(squareRootLanes[1], 0, 255));
        albedoDestination[channelBase + 1U] = static_cast<std::uint8_t>(std::clamp(squareRootLanes[2], 0, 255));
        albedoDestination[channelBase + 2U] = static_cast<std::uint8_t>(std::clamp(squareRootLanes[3], 0, 255));
        albedoDestination[channelBase + 3U] = static_cast<std::uint8_t>(std::clamp(linearLanes[0], 0, 255));
    }
}

} // namespace derivean::render::world
