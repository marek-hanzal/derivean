#pragma once

#include "device/schema/SurfaceLuminanceMetrics.hpp"

#include <SDL3/SDL.h>

namespace derivean::render::device {

// Computes Rec.709 luminance mean, standard deviation, and dark-pixel share for an RGB24 SDL_Surface.
[[nodiscard]] SurfaceLuminanceMetrics analyzeRgb24SurfaceLuminance(const SDL_Surface& surface) noexcept;

} // namespace derivean::render::device
