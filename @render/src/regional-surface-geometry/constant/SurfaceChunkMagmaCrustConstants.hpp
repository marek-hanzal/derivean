#pragma once

#include "regional-surface-geometry/fn/PackSurfaceChunkLayerCover.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Zero-byte chunk-level melt-crust header packed into the final heightfield albedo padding slot (291 / tail.w),
// preserving exact 239-word heightfield stride and safe positive normal float tag (bit 30 = 1, bits 31,29 = 0).
// Bits [0..11]: globally quantized base bulk temperature in 2 K steps (0..8190 K).
// Bits [12..27]: four 4-bit corner temperature offsets (NW, NE, SW, SE) above base bulk.
// Bit [28]: 0 selects 2 K corner step (0..30 K chunk span), 1 selects 16 K corner step (0..240 K chunk span).
inline constexpr std::size_t surfaceChunkMagmaCrustAlbedoSlot = 291U;
inline constexpr std::uint32_t surfaceChunkMagmaCrustTemperatureMask = 0x0FFFU;
inline constexpr std::uint32_t surfaceChunkMagmaCrustCornerMask = 0x0FU;
inline constexpr std::uint32_t surfaceChunkMagmaCrustWideStepBit = 1U << 28U;
inline constexpr float surfaceChunkMagmaCrustBaseStepKelvin = 2.0f;
inline constexpr float surfaceChunkMagmaCrustFineCornerStepKelvin = 2.0f;
inline constexpr float surfaceChunkMagmaCrustWideCornerStepKelvin = 16.0f;
inline constexpr float surfaceChunkMagmaCrustAuthoritativeWeightThreshold = 0.98f;

static_assert(isValidHeightfieldPaddingSlot(surfaceChunkMagmaCrustAlbedoSlot));

} // namespace derivean::render::world
