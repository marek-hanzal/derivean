#pragma once

#include "device/fn/AnalyzeSurfaceLuminance.hpp"
#include "device/fn/WriteSurfacePngFile.hpp"
#include "image-export/schema/CatalogImageVerificationMetrics.hpp"

#include <SDL3/SDL.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <format>
#include <string>
#include <string_view>

namespace derivean::catalog {

[[nodiscard]] inline std::string formatCatalogTimestampForFilename() {
    const auto nowPoint = std::chrono::system_clock::now();
    const auto millisecondsPart =
        std::chrono::duration_cast<std::chrono::milliseconds>(nowPoint.time_since_epoch()).count() % 1000LL;
    const auto nowTime = std::chrono::system_clock::to_time_t(nowPoint);
    std::tm calendarTime{};
#if defined(_WIN32)
    localtime_s(&calendarTime, &nowTime);
#else
    localtime_r(&nowTime, &calendarTime);
#endif
    return std::format("{:04d}{:02d}{:02d}_{:02d}{:02d}{:02d}_{:03d}", calendarTime.tm_year + 1900,
                       calendarTime.tm_mon + 1, calendarTime.tm_mday, calendarTime.tm_hour, calendarTime.tm_min,
                       calendarTime.tm_sec, static_cast<int>(millisecondsPart >= 0 ? millisecondsPart : 0));
}

[[nodiscard]] inline std::filesystem::path allocateUniqueCatalogScreenshotPath(
    const std::filesystem::path& outputDirectory, std::string_view specimenIdentifier) {
    const std::string timestamp = formatCatalogTimestampForFilename();
    const std::string baseStem = std::format("{}_{}", specimenIdentifier, timestamp);
    std::error_code filesystemError;
    std::filesystem::path candidatePath = outputDirectory / (baseStem + ".png");
    if (!std::filesystem::exists(candidatePath, filesystemError)) {
        return candidatePath;
    }
    for (std::uint32_t suffixIndex = 1U; suffixIndex < 1000U; ++suffixIndex) {
        candidatePath = outputDirectory / std::format("{}_{:02}.png", baseStem, suffixIndex);
        if (!std::filesystem::exists(candidatePath, filesystemError)) {
            return candidatePath;
        }
    }
    return candidatePath;
}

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
