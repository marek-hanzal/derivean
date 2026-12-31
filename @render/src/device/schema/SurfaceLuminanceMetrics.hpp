#pragma once

#include <cstdint>

namespace derivean::render::device {

struct SurfaceLuminanceMetrics {
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    double meanLuminance = 0.0;
    double standardDeviationLuminance = 0.0;
    double darkPixelFraction = 1.0;
    bool passesNonBlankCheck = false;
};

} // namespace derivean::render::device
