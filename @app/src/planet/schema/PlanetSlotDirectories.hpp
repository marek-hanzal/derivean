#pragma once
#include <expected>
#include <filesystem>
#include <string>

namespace derivean::application {
struct PlanetSlotDirectories {
    std::filesystem::path userDirectory;
    std::expected<std::filesystem::path, std::string> namedDirectory;
};
} // namespace derivean::application
