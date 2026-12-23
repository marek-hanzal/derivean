#pragma once

#include "arithmetic/fn/EncodeHalfFloat.hpp"
#include "surface-clipmap/constant/SurfaceClipmapSettings.hpp"

#include <cstdint>

namespace derivean::render::world {

// Converts a finite IEEE-754 binary32 scalar clamped within surface clipmap half-precision bounds into binary16 bits.
[[nodiscard]] inline std::uint16_t encodeSinglePrecisionToHalfBits(float value) noexcept {
    return core::encodeSinglePrecisionToHalfBits(value, surfaceClipmapMaximumHalfFloatValue);
}

} // namespace derivean::render::world
