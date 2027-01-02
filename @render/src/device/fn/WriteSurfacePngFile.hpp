#pragma once

#include <filesystem>
#include <string>

struct SDL_Surface;

namespace derivean::render::device {

// Encodes an SDL_Surface to PNG in memory, writes completely to a temporary sibling file, and atomically renames.
[[nodiscard]] bool writeSurfaceToPngFile(SDL_Surface* surface, const std::filesystem::path& outputPath,
                                         std::string* errorMessageOut = nullptr);

} // namespace derivean::render::device
