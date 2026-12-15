#pragma once

#include <SDL3/SDL.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::application::test {

struct PixelRgbSample {
    double red = 0.0;
    double green = 0.0;
    double blue = 0.0;
    double luminance = 0.0;
};

inline PixelRgbSample sampleBoxRgb(const SDL_Surface& surface, int centerX, int centerY, int halfExtent) {
    PixelRgbSample sum{};
    std::size_t count = 0U;
    const int minimumRow = std::max(0, centerY - halfExtent);
    const int maximumRow = std::min(surface.h - 1, centerY + halfExtent);
    const int minimumColumn = std::max(0, centerX - halfExtent);
    const int maximumColumn = std::min(surface.w - 1, centerX + halfExtent);
    for (int row = minimumRow; row <= maximumRow; ++row) {
        const auto* pixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = minimumColumn; column <= maximumColumn; ++column) {
            const double red = pixels[column * 3 + 0];
            const double green = pixels[column * 3 + 1];
            const double blue = pixels[column * 3 + 2];
            sum.red += red;
            sum.green += green;
            sum.blue += blue;
            sum.luminance += 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            ++count;
        }
    }
    if (count > 0U) {
        const double inverse = 1.0 / static_cast<double>(count);
        sum.red *= inverse;
        sum.green *= inverse;
        sum.blue *= inverse;
        sum.luminance *= inverse;
    }
    return sum;
}

inline double sampleAnnulusMeanLuminance(const SDL_Surface& surface, int centerX, int centerY,
                                         double minimumRadiusPixels, double maximumRadiusPixels) {
    double sum = 0.0;
    std::size_t count = 0U;
    const int radiusLimit = static_cast<int>(std::ceil(maximumRadiusPixels));
    const int minimumRow = std::max(0, centerY - radiusLimit);
    const int maximumRow = std::min(surface.h - 1, centerY + radiusLimit);
    const int minimumColumn = std::max(0, centerX - radiusLimit);
    const int maximumColumn = std::min(surface.w - 1, centerX + radiusLimit);
    for (int row = minimumRow; row <= maximumRow; ++row) {
        const auto* pixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = minimumColumn; column <= maximumColumn; ++column) {
            const double distance =
                std::hypot(static_cast<double>(column - centerX), static_cast<double>(row - centerY));
            if (distance >= minimumRadiusPixels && distance <= maximumRadiusPixels) {
                sum +=
                    0.2126 * pixels[column * 3 + 0] + 0.7152 * pixels[column * 3 + 1] + 0.0722 * pixels[column * 3 + 2];
                ++count;
            }
        }
    }
    return count > 0U ? (sum / static_cast<double>(count)) : 0.0;
}

} // namespace derivean::application::test
