#pragma once

#include "arithmetic/fn/EncodeHalfFloat.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Converts a finite IEEE-754 binary32 scalar clamped within surface clipmap half-precision bounds into binary16 bits.
[[nodiscard]] inline std::uint16_t encodeSinglePrecisionToHalfBits(float value) noexcept {
    return core::encodeSinglePrecisionToHalfBits(value, surfaceClipmapMaximumHalfFloatValue);
}

// Packs one surface clipmap texel (4 binary16 elevation+emission channels + 4 gamma-2 RGBA8 matte albedo bytes) using
// Google Highway 1.4.0 SIMD (Sqrt + DemoteTo float16; see docs/credits.md).
inline void encodeClipmapTexelChannelsSimd(float relativeElevationMeters, const glm::vec3& emissionRadiance,
                                           const glm::vec3& matteAlbedoRgb, std::uint16_t* destinationFourHalfs,
                                           std::uint8_t* destinationAlbedoFourBytes) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<float, 4> floatQuadTag;
    const highway::FixedTag<hwy::float16_t, 4> halfQuadTag;
    const highway::FixedTag<std::int32_t, 4> integerQuadTag;

    alignas(16) const std::array<float, 4U> rawHalfChannels{relativeElevationMeters, emissionRadiance.r,
                                                            emissionRadiance.g, emissionRadiance.b};
    const auto halfVector = highway::Load(floatQuadTag, rawHalfChannels.data());
    const auto finiteHalf = highway::IfThenElseZero(highway::IsFinite(halfVector), halfVector);
    const auto clampedHalf =
        highway::Clamp(finiteHalf, highway::Set(floatQuadTag, -surfaceClipmapMaximumHalfFloatValue),
                       highway::Set(floatQuadTag, surfaceClipmapMaximumHalfFloatValue));
    const auto demotedHalf = highway::DemoteTo(halfQuadTag, clampedHalf);
    highway::StoreU(demotedHalf, halfQuadTag, reinterpret_cast<hwy::float16_t*>(destinationFourHalfs));

    alignas(16) const std::array<float, 4U> rawAlbedoChannels{matteAlbedoRgb.r, matteAlbedoRgb.g, matteAlbedoRgb.b,
                                                              1.0f};
    const auto albedoVector = highway::Load(floatQuadTag, rawAlbedoChannels.data());
    const auto clampedAlbedo = highway::Clamp(highway::IfThenElseZero(highway::IsFinite(albedoVector), albedoVector),
                                              highway::Zero(floatQuadTag), highway::Set(floatQuadTag, 1.0f));
    const auto quantizedAlbedo = highway::ConvertTo(integerQuadTag, highway::MulAdd(highway::Sqrt(clampedAlbedo),
                                                                                    highway::Set(floatQuadTag, 255.0f),
                                                                                    highway::Set(floatQuadTag, 0.5f)));
    alignas(16) std::array<std::int32_t, 4U> albedoBytes{};
    highway::Store(quantizedAlbedo, integerQuadTag, albedoBytes.data());
    destinationAlbedoFourBytes[0] = static_cast<std::uint8_t>(std::clamp(albedoBytes[0], 0, 255));
    destinationAlbedoFourBytes[1] = static_cast<std::uint8_t>(std::clamp(albedoBytes[1], 0, 255));
    destinationAlbedoFourBytes[2] = static_cast<std::uint8_t>(std::clamp(albedoBytes[2], 0, 255));
    destinationAlbedoFourBytes[3] = 255U;
}

} // namespace derivean::render::world
