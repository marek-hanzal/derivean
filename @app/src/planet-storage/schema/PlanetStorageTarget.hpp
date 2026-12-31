#pragma once

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>

namespace derivean::application {

struct PlanetStorageTarget {
    std::optional<std::string> slotName{};
    std::optional<std::filesystem::path> archivePath{};
    std::optional<std::uint64_t> checkpointStep{};
};

} // namespace derivean::application
