#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Packs linear sRGB matte diffuse albedo into 9-bit sqrt-encoded channels tagged with bit 29
// (IEEE-754 finite positive normal float exponent 64..79; never NaN, Inf, or subnormal).
[[nodiscard]] inline float packSurfaceMatteAlbedoToSafeFloat(glm::vec3 linearAlbedoRgb) noexcept {
    const auto encodeChannel = [](float value) noexcept -> std::uint32_t {
        const float clamped = std::clamp(value, 0.0f, 1.0f);
        return static_cast<std::uint32_t>(std::lround(std::sqrt(clamped) * 511.0f)) & 511U;
    };
    const std::uint32_t packed = 0x20000000U | encodeChannel(linearAlbedoRgb.r) |
                                 (encodeChannel(linearAlbedoRgb.g) << 9U) | (encodeChannel(linearAlbedoRgb.b) << 18U);
    return std::bit_cast<float>(packed);
}

} // namespace derivean::render::world
