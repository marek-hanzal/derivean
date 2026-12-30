#pragma once

#include "frame-capture/service/PresentedFrame.hpp"

#include <SDL3/SDL.h>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <filesystem>
#include <format>
#include <fstream>
#include <memory>
#include <string>
#include <string_view>

namespace derivean::application::catalog {

struct CatalogImageVerificationMetrics {
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;
    double meanLuminance = 0.0;
    double standardDeviationLuminance = 0.0;
    double darkPixelFraction = 0.0;
    bool passesNonBlankCheck = false;
};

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
    CatalogImageVerificationMetrics metrics{};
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

[[nodiscard]] inline bool writeCatalogSurfaceToPngFile(SDL_Surface* surface, const std::filesystem::path& outputPath,
                                                       std::string& errorMessageOut) {
    if (surface == nullptr) {
        errorMessageOut = "Surface handle was null.";
        return false;
    }
    std::error_code filesystemError;
    if (outputPath.has_parent_path()) {
        std::filesystem::create_directories(outputPath.parent_path(), filesystemError);
        if (filesystemError) {
            errorMessageOut = std::format("Could not create directory: {}", filesystemError.message());
            return false;
        }
    }
    std::unique_ptr<SDL_IOStream, decltype(&SDL_CloseIO)> encodedStream(SDL_IOFromDynamicMem(), SDL_CloseIO);
    if (!encodedStream || !SDL_SavePNG_IO(surface, encodedStream.get(), false)) {
        errorMessageOut = std::format("PNG encoding failed: {}", SDL_GetError());
        return false;
    }
    const Sint64 encodedSize = SDL_GetIOSize(encodedStream.get());
    const SDL_PropertiesID streamProperties = SDL_GetIOProperties(encodedStream.get());
    const auto* encodedBytes = static_cast<const char*>(
        SDL_GetPointerProperty(streamProperties, SDL_PROP_IOSTREAM_DYNAMIC_MEMORY_POINTER, nullptr));
    if (encodedSize <= 0 || encodedBytes == nullptr) {
        errorMessageOut = "Encoded PNG stream was empty.";
        return false;
    }
    std::filesystem::path temporaryPath = outputPath;
    temporaryPath += ".part";
    {
        std::ofstream outputStream(temporaryPath, std::ios::binary);
        outputStream.write(encodedBytes, encodedSize);
        outputStream.close();
        if (!outputStream) {
            errorMessageOut = "Could not write PNG output file.";
            std::filesystem::remove(temporaryPath, filesystemError);
            return false;
        }
    }
    std::filesystem::rename(temporaryPath, outputPath, filesystemError);
    if (filesystemError) {
        errorMessageOut = std::format("Could not finalize PNG file: {}", filesystemError.message());
        std::filesystem::remove(temporaryPath, filesystemError);
        return false;
    }
    return true;
}

} // namespace derivean::application::catalog
