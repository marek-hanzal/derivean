#include "planet/fn/PlanetSlot.hpp"
#include <SDL3/SDL_error.h>
#include <SDL3/SDL_filesystem.h>
#include <algorithm>
#include <memory>

namespace derivean::application {
namespace {
constexpr std::size_t maximumSlotNameLength = 32;

bool slotCharacter(char character) {
    return (character >= 'a' && character <= 'z') || (character >= '0' && character <= '9') || character == '-' ||
           character == '_';
}

std::expected<std::filesystem::path, std::string> prepareNamedDirectory(const std::filesystem::path& directory) {
    auto namedDirectory = directory / "mcp-planets";
    std::error_code error;
    std::filesystem::create_directory(namedDirectory, error);
    if (error) {
        return std::unexpected("Could not create the named planet slot directory: " + error.message());
    }
    return namedDirectory;
}
} // namespace

std::expected<PlanetSlotDirectories, std::string> preparePlanetSlotDirectories() {
    const std::unique_ptr<char, decltype(&SDL_free)> preferences(SDL_GetPrefPath("Marek Hanzal", "DeRivean"), SDL_free);
    if (!preferences) {
        return std::unexpected(std::string("Could not locate planet storage: ") + SDL_GetError());
    }
    const std::string_view path(preferences.get());
    auto directory = std::filesystem::path(std::u8string(path.begin(), path.end()));
    auto namedDirectory = prepareNamedDirectory(directory);
    return PlanetSlotDirectories{std::move(directory), std::move(namedDirectory)};
}

std::expected<std::filesystem::path, std::string> planetSlot(const PlanetSlotDirectories& directories,
                                                             std::optional<std::string_view> name) {
    if (!name) {
        return directories.userDirectory / "planet.drvplanet";
    }
    if (name->empty() || name->size() > maximumSlotNameLength || !std::ranges::all_of(*name, slotCharacter)) {
        return std::unexpected(
            "A planet slot name must have 1–32 lowercase ASCII letters, digits, hyphens or underscores.");
    }
    if (!directories.namedDirectory) {
        return std::unexpected(directories.namedDirectory.error());
    }
    return *directories.namedDirectory / ("slot-" + std::string(*name) + ".drvplanet");
}

std::filesystem::path surfaceFlowSidecarPath(const std::filesystem::path& planetPath) {
    std::filesystem::path sidecar = planetPath;
    sidecar.replace_extension(".sflow");
    return sidecar;
}
} // namespace derivean::application
