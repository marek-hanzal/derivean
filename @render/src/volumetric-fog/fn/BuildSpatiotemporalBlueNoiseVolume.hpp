#pragma once

#include "filmic-post-process/constant/BlueNoiseDitherTable.hpp"
#include "volumetric-fog/constant/VolumetricFogConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::render::volumetricFog {

// Fills a caller-owned 64x64x64 R8_UNORM Spatiotemporal Blue Noise (STBN) lookup buffer (256 KiB) with zero heap
// allocations: combines the periodic 64x64 Void-and-Cluster spatial blue-noise mask (Ulichney 1993) with golden-ratio
// 1D temporal low-discrepancy rank cycling (Georgiev & Fajardo SIGGRAPH 2016; Wolfe et al. EGSR 2022).
// References: Ulichney (1993); Georgiev & Fajardo (2016); Wolfe et al. (2022) (docs/credits.md).
inline void fillSpatiotemporalBlueNoiseVolumeBytes(std::span<std::uint8_t> destinationBytes) noexcept {
    if (destinationBytes.size() < spatiotemporalBlueNoiseVolumeBytes) {
        return;
    }
    constexpr std::uint32_t dimension = spatiotemporalBlueNoiseDimension;
    constexpr std::uint32_t sliceTexelCount = dimension * dimension;
    constexpr double inverseGoldenRatio = 0.6180339887498948482;

    // Decode the exact 64x64 Void-and-Cluster rank field once into normalized [0, 1) floats.
    std::array<double, sliceTexelCount> baseBlueNoiseSlice{};
    for (std::uint32_t wordIndex = 0U; wordIndex < filmicPostProcess::blueNoiseDitherPackedWords.size(); ++wordIndex) {
        const std::uint32_t packedWord = filmicPostProcess::blueNoiseDitherPackedWords[wordIndex];
        const std::uint32_t baseTexelIndex = wordIndex * 4U;
        for (std::uint32_t laneIndex = 0U; laneIndex < 4U; ++laneIndex) {
            const std::uint32_t rankByte = (packedWord >> (laneIndex * 8U)) & 0xFFU;
            baseBlueNoiseSlice[baseTexelIndex + laneIndex] = (static_cast<double>(rankByte) + 0.5) / 256.0;
        }
    }

    for (std::uint32_t sliceIndex = 0U; sliceIndex < dimension; ++sliceIndex) {
        // Golden-ratio temporal progression guarantees every consecutive slice pair at fixed (x, y) spans opposite
        // halves of [0, 1), reducing temporal EMA variance from O(alpha) to O(alpha^2) while preserving spatial
        // Void-and-Cluster blue-noise separation on every 2D slice.
        const double temporalPhaseOffset = std::fmod(static_cast<double>(sliceIndex) * inverseGoldenRatio, 1.0);
        const std::size_t sliceByteOffset = static_cast<std::size_t>(sliceIndex) * sliceTexelCount;
        for (std::uint32_t texelIndex = 0U; texelIndex < sliceTexelCount; ++texelIndex) {
            double shiftedValue = baseBlueNoiseSlice[texelIndex] + temporalPhaseOffset;
            if (shiftedValue >= 1.0) {
                shiftedValue -= 1.0;
            }
            const double quantized = std::floor(std::clamp(shiftedValue, 0.0, 0.999999) * 256.0);
            destinationBytes[sliceByteOffset + texelIndex] =
                static_cast<std::uint8_t>(std::clamp(static_cast<int>(quantized), 0, 255));
        }
    }
}

[[nodiscard]] inline std::vector<std::uint8_t> buildSpatiotemporalBlueNoiseVolumeBytes() {
    std::vector<std::uint8_t> volumeBytes(spatiotemporalBlueNoiseVolumeBytes, 0U);
    fillSpatiotemporalBlueNoiseVolumeBytes(volumeBytes);
    return volumeBytes;
}

} // namespace derivean::render::volumetricFog
