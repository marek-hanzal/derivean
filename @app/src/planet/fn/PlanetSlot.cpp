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
} // namespace

std::expected<std::filesystem::path, std::string> planetSlot(std::optional<std::string_view> name) {
    if (!name) {
        return std::filesystem::path("planet.drvplanet");
    }
    if (name->empty() || name->size() > maximumSlotNameLength || !std::ranges::all_of(*name, slotCharacter)) {
        return std::unexpected(
            "A planet slot name must have 1–32 lowercase ASCII letters, digits, hyphens or underscores.");
    }
    return std::filesystem::path("mcp-planets") / ("slot-" + std::string(*name) + ".drvplanet");
}

std::expected<std::filesystem::path, std::string> resolvePlanetSlot(const std::filesystem::path& slot, bool saving) {
    const std::unique_ptr<char, decltype(&SDL_free)> preferences(SDL_GetPrefPath("Marek Hanzal", "DeRivean"), SDL_free);
    if (!preferences) {
        return std::unexpected(std::string("Could not locate planet storage: ") + SDL_GetError());
    }
    const std::string_view path(preferences.get());
    const auto destination = std::filesystem::path(std::u8string(path.begin(), path.end())) / slot;
    if (saving && slot.has_parent_path()) {
        std::error_code error;
        std::filesystem::create_directory(destination.parent_path(), error);
        if (error) {
            return std::unexpected("Could not create the named planet slot directory: " + error.message());
        }
    }
    return destination;
}
} // namespace derivean::application
