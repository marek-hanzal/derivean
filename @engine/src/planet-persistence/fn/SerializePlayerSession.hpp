#pragma once

#include "planet-persistence/schema/PlayerSessionState.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <string>

namespace derivean::engine::planetPersistence {

// Atomically persists mutable player camera, 3D explorer position, and future live 3D edit deltas to a separate
// `.drvsession` file without ever modifying the immutable `.drvplanet` archive.
[[nodiscard]] std::expected<void, std::string> savePlayerSession(const std::filesystem::path& sessionPath,
                                                                 const PlayerSessionState& sessionState);

// Loads and validates a separate `.drvsession` file, optionally verifying its planetIdentityHash binding.
[[nodiscard]] std::expected<PlayerSessionState, std::string> loadPlayerSession(
    const std::filesystem::path& sessionPath,
    const std::optional<std::array<std::uint8_t, 32>>& expectedPlanetIdentityHash = std::nullopt);

} // namespace derivean::engine::planetPersistence
