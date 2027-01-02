#include "device/fn/AnalyzeSurfaceLuminance.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::render::device {

SurfaceLuminanceMetrics analyzeRgb24SurfaceLuminance(const SDL_Surface& surface) noexcept {
    SurfaceLuminanceMetrics metrics{};
    if (surface.pixels == nullptr || surface.w <= 0 || surface.h <= 0 || surface.format != SDL_PIXELFORMAT_RGB24) {
        return metrics;
    }
    metrics.widthPixels = static_cast<std::uint32_t>(surface.w);
    metrics.heightPixels = static_cast<std::uint32_t>(surface.h);
    const auto* byteRows = static_cast<const std::uint8_t*>(surface.pixels);
    double sumLuminance = 0.0;
    double sumLuminanceSquared = 0.0;
    std::uint64_t darkPixelCount = 0U;
    const std::uint64_t totalPixels = static_cast<std::uint64_t>(surface.w) * static_cast<std::uint64_t>(surface.h);
    for (int rowIndex = 0; rowIndex < surface.h; ++rowIndex) {
        const std::uint8_t* pixelRow = byteRows + static_cast<std::size_t>(rowIndex) * surface.pitch;
        for (int columnIndex = 0; columnIndex < surface.w; ++columnIndex) {
            const std::uint8_t* pixel = pixelRow + static_cast<std::size_t>(columnIndex) * 3U;
            const double luminance = (0.2126 * static_cast<double>(pixel[0]) + 0.7152 * static_cast<double>(pixel[1]) +
                                      0.0722 * static_cast<double>(pixel[2])) /
                                     255.0;
            sumLuminance += luminance;
            sumLuminanceSquared += luminance * luminance;
            if (luminance < 0.015) {
                ++darkPixelCount;
            }
        }
    }
    const double inverseCount = 1.0 / static_cast<double>(totalPixels);
    metrics.meanLuminance = sumLuminance * inverseCount;
    const double variance =
        std::max(0.0, sumLuminanceSquared * inverseCount - metrics.meanLuminance * metrics.meanLuminance);
    metrics.standardDeviationLuminance = std::sqrt(variance);
    metrics.darkPixelFraction = static_cast<double>(darkPixelCount) * inverseCount;
    metrics.passesNonBlankCheck =
        metrics.meanLuminance > 0.04 && metrics.meanLuminance < 0.96 && metrics.standardDeviationLuminance > 0.025;
    return metrics;
}

} // namespace derivean::render::device
