#pragma once

#include "planet-storage/schema/DiscoveredPlanetArchive.hpp"
#include "planet-storage/schema/PlanetStorageTarget.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace derivean::application {

struct ResolvedPlanetStoragePaths {
    std::filesystem::path archivePath{};
    std::optional<std::filesystem::path> slotSessionPath{};
    bool usesNamedSlot = false;
};

[[nodiscard]] std::filesystem::path resolvePlanetStorageDirectory(
    const std::optional<std::filesystem::path>& overrideDirectory = std::nullopt);

[[nodiscard]] std::expected<ResolvedPlanetStoragePaths, std::string> resolvePlanetStoragePaths(
    const PlanetStorageTarget& target, const std::optional<std::filesystem::path>& overrideDirectory = std::nullopt);

[[nodiscard]] std::filesystem::path resolveSessionPathForArchive(
    const ResolvedPlanetStoragePaths& resolvedPaths, const std::array<std::uint8_t, 32>& planetIdentityHash,
    const std::optional<std::filesystem::path>& overrideDirectory = std::nullopt);

[[nodiscard]] std::vector<DiscoveredPlanetArchive> discoverAvailablePlanetArchives(
    const std::optional<std::filesystem::path>& overrideDirectory = std::nullopt);

} // namespace derivean::application
