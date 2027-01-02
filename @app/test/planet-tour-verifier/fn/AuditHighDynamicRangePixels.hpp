#pragma once

#include "planet-tour-verifier/schema/HighDynamicRangeBufferAudit.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>
#include <string>
#include <string_view>

namespace derivean::application::planetTour {

namespace detail {

struct DecodedFloatChannel {
    float finiteValue = 0.0f;
    bool isNotANumber = false;
    bool isInfinity = false;
    bool isNegative = false;
};

[[nodiscard]] inline DecodedFloatChannel decodeUnsignedMiniFloat(std::uint32_t rawBits,
                                                                 std::uint32_t mantissaBits) noexcept {
    const std::uint32_t mantissaMask = (1U << mantissaBits) - 1U;
    const std::uint32_t exponent = (rawBits >> mantissaBits) & 0x1FU;
    const std::uint32_t mantissa = rawBits & mantissaMask;
    if (exponent == 31U) {
        return DecodedFloatChannel{
            .finiteValue = 0.0f,
            .isNotANumber = mantissa != 0U,
            .isInfinity = mantissa == 0U,
            .isNegative = false,
        };
    }
    if (exponent == 0U) {
        const float value =
            mantissa == 0U ? 0.0f : std::ldexp(static_cast<float>(mantissa), -14 - static_cast<int>(mantissaBits));
        return DecodedFloatChannel{.finiteValue = value};
    }
    const std::uint32_t implicitBit = 1U << mantissaBits;
    const float value = std::ldexp(static_cast<float>(implicitBit | mantissa),
                                   static_cast<int>(exponent) - 15 - static_cast<int>(mantissaBits));
    return DecodedFloatChannel{.finiteValue = value};
}

[[nodiscard]] inline DecodedFloatChannel decodeBinary16Channel(std::uint16_t rawHalfBits) noexcept {
    const std::uint32_t exponent = (static_cast<std::uint32_t>(rawHalfBits) >> 10U) & 0x1FU;
    const std::uint32_t mantissa = static_cast<std::uint32_t>(rawHalfBits) & 0x03FFU;
    if (exponent == 31U) {
        return DecodedFloatChannel{
            .finiteValue = 0.0f,
            .isNotANumber = mantissa != 0U,
            .isInfinity = mantissa == 0U,
            .isNegative = false,
        };
    }
    const float value = engine::surfaceExplorer::decodeBinary16ToFloat(rawHalfBits);
    return DecodedFloatChannel{
        .finiteValue = value,
        .isNotANumber = std::isnan(value),
        .isInfinity = std::isinf(value),
        .isNegative = value < 0.0f,
    };
}

[[nodiscard]] inline std::string_view highDynamicRangeFormatName(SDL_GPUTextureFormat format) noexcept {
    switch (format) {
    case SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT:
        return "R11G11B10_UFLOAT";
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT:
        return "R16G16B16A16_FLOAT";
    default:
        return "UNSUPPORTED";
    }
}

[[nodiscard]] inline std::size_t highDynamicRangeBytesPerPixel(SDL_GPUTextureFormat format) noexcept {
    switch (format) {
    case SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT:
        return 4U;
    case SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT:
        return 8U;
    default:
        return 0U;
    }
}

} // namespace detail

// Audits an in-memory downloaded HDR texture slice (with optional D3D12/Metal row alignment stride) at the exact bit
// level, counting every NaN, +/-Inf, negative channel, non-zero pixel, peak finite radiance, and mean linear luminance.
[[nodiscard]] inline HighDynamicRangeBufferAudit auditHighDynamicRangePixelBuffer(
    std::span<const std::uint8_t> rawPixelBytes, SDL_GPUTextureFormat textureFormat, std::uint32_t widthPixels,
    std::uint32_t heightPixels, std::size_t rowStrideBytes, std::string_view bufferLabel) noexcept {
    HighDynamicRangeBufferAudit audit{};
    audit.bufferLabel = std::string(bufferLabel);
    audit.pixelFormatName = std::string(detail::highDynamicRangeFormatName(textureFormat));
    audit.widthPixels = widthPixels;
    audit.heightPixels = heightPixels;
    audit.present = true;

    const std::size_t bytesPerPixel = detail::highDynamicRangeBytesPerPixel(textureFormat);
    const std::size_t minimumRowBytes = static_cast<std::size_t>(widthPixels) * bytesPerPixel;
    if (bytesPerPixel == 0U || widthPixels == 0U || heightPixels == 0U || rowStrideBytes < minimumRowBytes ||
        rawPixelBytes.size() < rowStrideBytes * static_cast<std::size_t>(heightPixels)) {
        return audit;
    }

    audit.totalPixelCount = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
    double luminanceAccumulator = 0.0;
    std::size_t finitePixelCount = 0U;

    for (std::uint32_t rowIndex = 0U; rowIndex < heightPixels; ++rowIndex) {
        const std::uint8_t* const rowPointer =
            rawPixelBytes.data() + static_cast<std::size_t>(rowIndex) * rowStrideBytes;
        for (std::uint32_t columnIndex = 0U; columnIndex < widthPixels; ++columnIndex) {
            const std::uint8_t* const pixelPointer = rowPointer + static_cast<std::size_t>(columnIndex) * bytesPerPixel;
            detail::DecodedFloatChannel red{};
            detail::DecodedFloatChannel green{};
            detail::DecodedFloatChannel blue{};
            detail::DecodedFloatChannel alpha{};

            if (textureFormat == SDL_GPU_TEXTUREFORMAT_R11G11B10_UFLOAT) {
                std::uint32_t packedWord = 0U;
                std::memcpy(&packedWord, pixelPointer, sizeof(packedWord));
                red = detail::decodeUnsignedMiniFloat(packedWord & 0x7FFU, 6U);
                green = detail::decodeUnsignedMiniFloat((packedWord >> 11U) & 0x7FFU, 6U);
                blue = detail::decodeUnsignedMiniFloat((packedWord >> 22U) & 0x3FFU, 5U);
            } else {
                std::uint16_t halfChannels[4]{};
                std::memcpy(halfChannels, pixelPointer, sizeof(halfChannels));
                red = detail::decodeBinary16Channel(halfChannels[0]);
                green = detail::decodeBinary16Channel(halfChannels[1]);
                blue = detail::decodeBinary16Channel(halfChannels[2]);
                alpha = detail::decodeBinary16Channel(halfChannels[3]);
            }

            const bool pixelHasNotANumber =
                red.isNotANumber || green.isNotANumber || blue.isNotANumber || alpha.isNotANumber;
            const bool pixelHasInfinity = red.isInfinity || green.isInfinity || blue.isInfinity || alpha.isInfinity;
            const bool pixelHasNegative = red.isNegative || green.isNegative || blue.isNegative;
            if (pixelHasNotANumber) {
                ++audit.notANumberPixelCount;
            }
            if (pixelHasInfinity) {
                ++audit.infinityPixelCount;
            }
            if (pixelHasNegative) {
                ++audit.negativeChannelPixelCount;
            }
            if (!pixelHasNotANumber && !pixelHasInfinity) {
                const double peakChannel =
                    static_cast<double>(std::max({red.finiteValue, green.finiteValue, blue.finiteValue}));
                audit.maximumFiniteRadiance = std::max(audit.maximumFiniteRadiance, peakChannel);
                const double luminance = 0.2126 * static_cast<double>(red.finiteValue) +
                                         0.7152 * static_cast<double>(green.finiteValue) +
                                         0.0722 * static_cast<double>(blue.finiteValue);
                luminanceAccumulator += luminance;
                ++finitePixelCount;
                if (red.finiteValue != 0.0f || green.finiteValue != 0.0f || blue.finiteValue != 0.0f) {
                    ++audit.nonZeroPixelCount;
                }
            }
        }
    }

    audit.meanLuminance = finitePixelCount > 0U ? (luminanceAccumulator / static_cast<double>(finitePixelCount)) : 0.0;
    audit.readbackSucceeded = true;
    return audit;
}

} // namespace derivean::application::planetTour
