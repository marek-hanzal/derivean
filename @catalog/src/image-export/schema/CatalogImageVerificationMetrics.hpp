#pragma once

#include <cstdint>

namespace derivean::catalog {

struct CatalogImageVerificationMetrics {
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    double meanLuminance = 0.0;
    double standardDeviationLuminance = 0.0;
    double darkPixelFraction = 0.0;
    bool passesNonBlankCheck = false;
};

} // namespace derivean::catalog
