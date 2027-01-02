#pragma once

#include "device/fn/ConvertHighDynamicRangeReadback.hpp"
#include "device/fn/SwapchainColorSpaceNegotiation.hpp"
#include "device/schema/DisplayOutputMode.hpp"

#include <SDL3/SDL_pixels.h>
#include <algorithm>
#include <cmath>

namespace derivean::render::device {

// Decodes a normalized sRGB signal component [0, 1] into linear Rec.709 light (IEC 61966-2-1; docs/credits.md).
[[nodiscard]] inline double decodeSrgbSignalToLinear(double srgbSignal) noexcept {
    if (!std::isfinite(srgbSignal) || srgbSignal <= 0.0) {
        return 0.0;
    }
    const double clampedSignal = std::clamp(srgbSignal, 0.0, 1.0);
    return (clampedSignal <= 0.04045) ? (clampedSignal / 12.92) : std::pow((clampedSignal + 0.055) / 1.055, 2.4);
}

// Encodes an sRGB backdrop clear color into the active swapchain display color space (SDR sRGB, Apple EDR linear
// Rec.709 anchored at 1.0 = SDR paper white, or HDR10 ST.2084 PQ Rec.2020 scaled by clamped paper-white luminance).
[[nodiscard]] inline SDL_FColor resolveBackdropClearColorForDisplayOutput(
    SDL_FColor srgbBackdropColor, DisplayOutputMode displayOutputMode,
    float paperWhiteLuminanceNits = defaultReferenceSdrPaperWhiteNits) noexcept {
    if (displayOutputMode == DisplayOutputMode::StandardDynamicRange) {
        return srgbBackdropColor;
    }
    const double linearRed = decodeSrgbSignalToLinear(static_cast<double>(srgbBackdropColor.r));
    const double linearGreen = decodeSrgbSignalToLinear(static_cast<double>(srgbBackdropColor.g));
    const double linearBlue = decodeSrgbSignalToLinear(static_cast<double>(srgbBackdropColor.b));
    if (displayOutputMode == DisplayOutputMode::AppleExtendedDynamicRange) {
        return {static_cast<float>(linearRed), static_cast<float>(linearGreen), static_cast<float>(linearBlue),
                srgbBackdropColor.a};
    }
    const float clampedPaperWhiteLuminanceNits =
        std::isfinite(paperWhiteLuminanceNits)
            ? std::clamp(paperWhiteLuminanceNits, minimumSdrPaperWhiteNits, maximumSdrPaperWhiteNits)
            : defaultReferenceSdrPaperWhiteNits;
    const double paperWhiteNits = static_cast<double>(clampedPaperWhiteLuminanceNits);
    // ITU-R BT.2087-0 Rec.709 -> Rec.2020 linear primary matrix (docs/credits.md).
    const double rec2020RedNits =
        (0.627404 * linearRed + 0.329282 * linearGreen + 0.043313 * linearBlue) * paperWhiteNits;
    const double rec2020GreenNits =
        (0.069097 * linearRed + 0.919540 * linearGreen + 0.011361 * linearBlue) * paperWhiteNits;
    const double rec2020BlueNits =
        (0.016391 * linearRed + 0.088013 * linearGreen + 0.895596 * linearBlue) * paperWhiteNits;
    return {
        static_cast<float>(encodeNitsToPqSt2084Reference(rec2020RedNits)),
        static_cast<float>(encodeNitsToPqSt2084Reference(rec2020GreenNits)),
        static_cast<float>(encodeNitsToPqSt2084Reference(rec2020BlueNits)),
        srgbBackdropColor.a,
    };
}

} // namespace derivean::render::device
