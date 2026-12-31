#pragma once

#include "device/fn/AnalyzeSurfaceLuminance.hpp"
#include "device/fn/WriteSurfacePngFile.hpp"
#include "image-export/schema/CatalogImageVerificationMetrics.hpp"

#include <SDL3/SDL.h>
#include <filesystem>
#include <string>

namespace derivean::catalog {

[[nodiscard]] inline CatalogImageVerificationMetrics analyzeCatalogSurfacePixels(const SDL_Surface& surface) noexcept {
    const render::device::SurfaceLuminanceMetrics sharedMetrics = render::device::analyzeRgb24SurfaceLuminance(surface);
    return CatalogImageVerificationMetrics{
        .widthPixels = sharedMetrics.widthPixels,
        .heightPixels = sharedMetrics.heightPixels,
        .meanLuminance = sharedMetrics.meanLuminance,
        .standardDeviationLuminance = sharedMetrics.standardDeviationLuminance,
        .darkPixelFraction = sharedMetrics.darkPixelFraction,
        .passesNonBlankCheck = sharedMetrics.passesNonBlankCheck,
    };
}

[[nodiscard]] inline bool writeCatalogSurfaceToPngFile(SDL_Surface* surface, const std::filesystem::path& outputPath,
                                                       std::string& errorMessageOut) {
    return render::device::writeSurfaceToPngFile(surface, outputPath, &errorMessageOut);
}

} // namespace derivean::catalog
