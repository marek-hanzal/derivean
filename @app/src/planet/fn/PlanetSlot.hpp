#pragma once
#include "planet/schema/PlanetSlotDirectories.hpp"
#include <optional>
#include <string_view>

namespace derivean::application {
// Prepare the per-user folders during startup, before accepting commands or presenting frames.
[[nodiscard]] std::expected<PlanetSlotDirectories, std::string> preparePlanetSlotDirectories();
[[nodiscard]] std::expected<std::filesystem::path, std::string> planetSlot(const PlanetSlotDirectories& directories,
                                                                           std::optional<std::string_view> name);
[[nodiscard]] std::filesystem::path surfaceFlowSidecarPath(const std::filesystem::path& planetPath);
} // namespace derivean::application
