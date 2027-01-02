#pragma once

#include "device/fn/SwapchainColorSpaceNegotiation.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::render::device {

// Exact SMPTE ST 2084:2014 / ITU-R BT.2100-2 PQ EOTF and OETF constants (docs/credits.md).
inline constexpr double smpteSt2084ExponentM1 = 2610.0 / 16384.0;
inline constexpr double smpteSt2084ExponentM2 = (2523.0 / 4096.0) * 128.0;
inline constexpr double smpteSt2084CoefficientC1 = 3424.0 / 4096.0;
inline constexpr double smpteSt2084CoefficientC2 = (2413.0 / 4096.0) * 32.0;
inline constexpr double smpteSt2084CoefficientC3 = (2392.0 / 4096.0) * 32.0;
inline constexpr double smpteSt2084ReferencePeakNits = 10000.0;

[[nodiscard]] inline double encodeNitsToPqSt2084Reference(double luminanceNits) noexcept {
    if (!std::isfinite(luminanceNits) || luminanceNits <= 0.0) {
        return 0.0;
    }
    const double normalizedLinear = std::clamp(luminanceNits / smpteSt2084ReferencePeakNits, 0.0, 1.0);
    const double powerM1 = std::pow(normalizedLinear, smpteSt2084ExponentM1);
    const double numerator = smpteSt2084CoefficientC1 + smpteSt2084CoefficientC2 * powerM1;
    const double denominator = 1.0 + smpteSt2084CoefficientC3 * powerM1;
    return std::clamp(std::pow(numerator / denominator, smpteSt2084ExponentM2), 0.0, 1.0);
}

[[nodiscard]] inline double decodePqSt2084ToNitsReference(double encodedPqSignal) noexcept {
    if (!std::isfinite(encodedPqSignal) || encodedPqSignal <= 0.0) {
        return 0.0;
    }
    const double clampedSignal = std::clamp(encodedPqSignal, 0.0, 1.0);
    const double inversePowerM2 = std::pow(clampedSignal, 1.0 / smpteSt2084ExponentM2);
    const double numerator = std::max(inversePowerM2 - smpteSt2084CoefficientC1, 0.0);
    const double denominator = std::max(smpteSt2084CoefficientC2 - smpteSt2084CoefficientC3 * inversePowerM2, 1.0e-12);
    const double normalizedLinear = std::pow(numerator / denominator, 1.0 / smpteSt2084ExponentM1);
    return normalizedLinear * smpteSt2084ReferencePeakNits;
}

[[nodiscard]] inline std::uint8_t encodeLinearUnitToSrgbByte(double linearUnitValue) noexcept {
    if (!std::isfinite(linearUnitValue) || linearUnitValue <= 0.0) {
        return 0U;
    }
    const double clampedLinear = std::clamp(linearUnitValue, 0.0, 1.0);
    const double encodedSrgb =
        (clampedLinear <= 0.0031308) ? (12.92 * clampedLinear) : (1.055 * std::pow(clampedLinear, 1.0 / 2.4) - 0.055);
    return static_cast<std::uint8_t>(std::lround(std::clamp(encodedSrgb, 0.0, 1.0) * 255.0));
}

template <typename DecodeLinearRec709Pixel>
[[nodiscard]] inline std::unique_ptr<SDL_Surface, decltype(&SDL_DestroySurface)> convertMappedHdrBufferToRgb24Surface(
    const void* mappedPixels, std::uint32_t widthPixels, std::uint32_t heightPixels, std::uint64_t rowStridePixels,
    std::size_t sourceBytesPerPixel, DecodeLinearRec709Pixel&& decodePixel) noexcept {
    std::unique_ptr<SDL_Surface, decltype(&SDL_DestroySurface)> surface(
        SDL_CreateSurface(static_cast<int>(widthPixels), static_cast<int>(heightPixels), SDL_PIXELFORMAT_RGB24),
        SDL_DestroySurface);
    if (!surface || mappedPixels == nullptr) {
        return {nullptr, SDL_DestroySurface};
    }
    const auto* sourceBytes = static_cast<const std::uint8_t*>(mappedPixels);
    const std::size_t sourceRowStrideBytes = static_cast<std::size_t>(rowStridePixels) * sourceBytesPerPixel;
    for (std::uint32_t rowIndex = 0U; rowIndex < heightPixels; ++rowIndex) {
        const std::uint8_t* sourceRowBytes = sourceBytes + rowIndex * sourceRowStrideBytes;
        auto* destinationRow = static_cast<std::uint8_t*>(surface->pixels) + rowIndex * surface->pitch;
        for (std::uint32_t columnIndex = 0U; columnIndex < widthPixels; ++columnIndex) {
            const std::array<double, 3U> linearRec709 = decodePixel(sourceRowBytes, columnIndex);
            destinationRow[columnIndex * 3U + 0U] = encodeLinearUnitToSrgbByte(linearRec709[0U]);
            destinationRow[columnIndex * 3U + 1U] = encodeLinearUnitToSrgbByte(linearRec709[1U]);
            destinationRow[columnIndex * 3U + 2U] = encodeLinearUnitToSrgbByte(linearRec709[2U]);
        }
    }
    return surface;
}

// Converts an extended linear RGBA16F readback buffer (1.0 = SDR paper white) into an sRGB RGB24 SDL_Surface.
[[nodiscard]] inline std::unique_ptr<SDL_Surface, decltype(&SDL_DestroySurface)> convertRgba16FloatBufferToRgb24Surface(
    const void* mappedPixels, std::uint32_t widthPixels, std::uint32_t heightPixels,
    std::uint64_t rowStridePixels) noexcept {
    return convertMappedHdrBufferToRgb24Surface(
        mappedPixels, widthPixels, heightPixels, rowStridePixels, 8ULL,
        [](const std::uint8_t* sourceRowBytes, std::uint32_t columnIndex) noexcept -> std::array<double, 3U> {
            const auto* sourceHalfWords = reinterpret_cast<const std::uint16_t*>(sourceRowBytes);
            const std::size_t halfOffset = static_cast<std::size_t>(columnIndex) * 4ULL;
            return {
                static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(sourceHalfWords[halfOffset + 0U])),
                static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(sourceHalfWords[halfOffset + 1U])),
                static_cast<double>(engine::surfaceExplorer::decodeBinary16ToFloat(sourceHalfWords[halfOffset + 2U])),
            };
        });
}

// Converts an HDR10 R10G10B10A2_UNORM (Rec.2020 PQ) readback buffer into an sRGB RGB24 SDL_Surface anchored at
// the active SDR paper-white luminance (defaulting to defaultReferenceSdrPaperWhiteNits when unspecified or <= 0).
[[nodiscard]] inline std::unique_ptr<SDL_Surface, decltype(&SDL_DestroySurface)> convertHdr10PqBufferToRgb24Surface(
    const void* mappedPixels, std::uint32_t widthPixels, std::uint32_t heightPixels, std::uint64_t rowStridePixels,
    float paperWhiteLuminanceNits = defaultReferenceSdrPaperWhiteNits) noexcept {
    const double effectivePaperWhiteNits = (std::isfinite(paperWhiteLuminanceNits) && paperWhiteLuminanceNits > 0.0f)
                                               ? static_cast<double>(paperWhiteLuminanceNits)
                                               : static_cast<double>(defaultReferenceSdrPaperWhiteNits);
    const double inversePaperWhiteNits = 1.0 / effectivePaperWhiteNits;
    return convertMappedHdrBufferToRgb24Surface(
        mappedPixels, widthPixels, heightPixels, rowStridePixels, 4ULL,
        [inversePaperWhiteNits](const std::uint8_t* sourceRowBytes,
                                std::uint32_t columnIndex) noexcept -> std::array<double, 3U> {
            const auto* sourceWords = reinterpret_cast<const std::uint32_t*>(sourceRowBytes);
            const std::uint32_t packedPixel = sourceWords[columnIndex];
            const double linearRec2020Red =
                decodePqSt2084ToNitsReference(static_cast<double>(packedPixel & 0x3FFU) / 1023.0) *
                inversePaperWhiteNits;
            const double linearRec2020Green =
                decodePqSt2084ToNitsReference(static_cast<double>((packedPixel >> 10U) & 0x3FFU) / 1023.0) *
                inversePaperWhiteNits;
            const double linearRec2020Blue =
                decodePqSt2084ToNitsReference(static_cast<double>((packedPixel >> 20U) & 0x3FFU) / 1023.0) *
                inversePaperWhiteNits;
            return {
                1.660491 * linearRec2020Red - 0.587641 * linearRec2020Green - 0.072850 * linearRec2020Blue,
                -0.124550 * linearRec2020Red + 1.132900 * linearRec2020Green - 0.008349 * linearRec2020Blue,
                -0.018151 * linearRec2020Red - 0.100579 * linearRec2020Green + 1.118730 * linearRec2020Blue,
            };
        });
}

} // namespace derivean::render::device
