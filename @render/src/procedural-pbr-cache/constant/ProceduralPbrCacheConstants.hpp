#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::render::proceduralPbrCache {

inline constexpr std::uint32_t proceduralPbrTileResolution = 512U;
inline constexpr std::uint32_t proceduralPbrMipLevelCount = 10U;
// 22 full-mip 512x512 RGBA8_UNORM pairs (Albedo+Height and Normal+Roughness+AO) = 58.67 MiB + 0.50 MiB mip scratch
// buffers = 59.17 MiB (62.04 MB), strictly <= 64 MB under both binary MiB and SI MB accounting while dynamically
// mapping all 28 continuous surface matter classes (up to 18 active per region + 4 progressive streaming headroom
// slots).
inline constexpr std::uint32_t proceduralPbrSlotCapacity = 22U;
inline constexpr std::uint32_t proceduralPbrMatterClassCount = 28U;
inline constexpr std::uint32_t proceduralPbrUniformRowCapacity = 32U;
inline constexpr std::uint32_t proceduralPbrActiveWorkingSetLimit = 18U;
inline constexpr std::uint32_t proceduralPbrBakeThreadGroupSize = 8U;
inline constexpr std::uint32_t proceduralPbrDownsampleThreadGroupSize = 16U;
inline constexpr std::uint32_t proceduralPbrMaximumProgressiveBakesPerFrame = 4U;

// Exact sum of texels per 512x512 slice across all 10 mip levels: 512^2 + 256^2 + ... + 1^2 = 349,525.
inline constexpr std::uint32_t proceduralPbrFullMipChainTexelsPerSlice = 349'525U;
inline constexpr std::uint32_t proceduralPbrMipTwoExtent = proceduralPbrTileResolution >> 2U;
inline constexpr std::uint32_t proceduralPbrMipSixExtent = proceduralPbrTileResolution >> 6U;
inline constexpr std::uint32_t proceduralPbrScratchTexelByteStride = 32U;
inline constexpr std::uint32_t proceduralPbrScratchBufferABytes =
    proceduralPbrMipTwoExtent * proceduralPbrMipTwoExtent * proceduralPbrScratchTexelByteStride;
inline constexpr std::uint32_t proceduralPbrScratchBufferBBytes =
    proceduralPbrMipSixExtent * proceduralPbrMipSixExtent * proceduralPbrScratchTexelByteStride;
inline constexpr std::size_t proceduralPbrMaximumAllowedGpuBytes = 64ULL * 1024ULL * 1024ULL;
inline constexpr std::uint32_t proceduralPbrInvalidSlotIndex = 0xFFFFFFFFU;

} // namespace derivean::render::proceduralPbrCache
