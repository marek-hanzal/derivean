#include "device/fn/WriteSurfacePngFile.hpp"

#include <SDL3/SDL_surface.h>
#include <cstdint>
#include <format>
#include <fstream>
#include <memory>

namespace derivean::render::device {

bool writeSurfaceToPngFile(SDL_Surface* surface, const std::filesystem::path& outputPath,
                           std::string* errorMessageOut) try {
    const auto reportError = [&](std::string message) {
        if (errorMessageOut != nullptr) {
            *errorMessageOut = std::move(message);
        }
        return false;
    };

    if (surface == nullptr) {
        return reportError("Surface handle was null.");
    }
    std::error_code filesystemError;
    if (outputPath.has_parent_path()) {
        std::filesystem::create_directories(outputPath.parent_path(), filesystemError);
        if (filesystemError) {
            return reportError(std::format("Could not create directory: {}", filesystemError.message()));
        }
    }

    // SDL_SavePNG can report success on a short file write. Encode in memory and verify full write before publishing.
    std::unique_ptr<SDL_IOStream, decltype(&SDL_CloseIO)> encodedStream(SDL_IOFromDynamicMem(), SDL_CloseIO);
    if (!encodedStream || !SDL_SavePNG_IO(surface, encodedStream.get(), false)) {
        return reportError(std::format("PNG encoding failed: {}", SDL_GetError()));
    }
    const Sint64 encodedSizeBytes = SDL_GetIOSize(encodedStream.get());
    const SDL_PropertiesID streamProperties = SDL_GetIOProperties(encodedStream.get());
    const auto* encodedBytes = static_cast<const char*>(
        SDL_GetPointerProperty(streamProperties, SDL_PROP_IOSTREAM_DYNAMIC_MEMORY_POINTER, nullptr));
    if (encodedSizeBytes <= 0 || encodedBytes == nullptr) {
        return reportError("Encoded PNG stream was empty.");
    }

    std::filesystem::path temporaryPath = outputPath;
    temporaryPath += ".part";
    {
        std::ofstream outputStream(temporaryPath, std::ios::binary);
        outputStream.write(encodedBytes, encodedSizeBytes);
        outputStream.close();
        const std::uintmax_t writtenSizeBytes = std::filesystem::file_size(temporaryPath, filesystemError);
        if (!outputStream || filesystemError || writtenSizeBytes != static_cast<std::uintmax_t>(encodedSizeBytes)) {
            std::filesystem::remove(temporaryPath, filesystemError);
            return reportError("Could not write complete PNG output file.");
        }
    }
    std::filesystem::rename(temporaryPath, outputPath, filesystemError);
    if (filesystemError) {
        std::filesystem::remove(temporaryPath, filesystemError);
        return reportError(std::format("Could not finalize PNG file: {}", filesystemError.message()));
    }
    return true;
} catch (const std::exception& failure) {
    if (errorMessageOut != nullptr) {
        *errorMessageOut = failure.what();
    }
    return false;
}

} // namespace derivean::render::device
