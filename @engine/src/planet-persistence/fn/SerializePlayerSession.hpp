#pragma once

#include "planet-persistence/schema/PlayerSessionState.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetPersistence {

// Encodes a validated player session payload with its trailing CRC-32 checksum into a standalone byte buffer.
[[nodiscard]] std::vector<std::uint8_t> encodePlayerSessionBytes(const PlayerSessionState& sessionState);

// Decodes and validates a player session payload directly from a zero-copy byte span.
[[nodiscard]] std::expected<PlayerSessionState, std::string> decodePlayerSessionBytes(
    std::span<const std::uint8_t> encodedBytes,
    const std::optional<std::array<std::uint8_t, 32>>& expectedPlanetIdentityHash = std::nullopt);

// Atomically persists mutable player camera, 3D explorer position, and future live 3D edit deltas to a separate
// `.drvsession` file without ever modifying the immutable `.drvplanet` archive.
[[nodiscard]] std::expected<void, std::string> savePlayerSession(const std::filesystem::path& sessionPath,
                                                                 const PlayerSessionState& sessionState);

// Loads and validates a separate `.drvsession` file via zero-copy memory mapping, optionally verifying its
// `planetIdentityHash` binding.
[[nodiscard]] std::expected<PlayerSessionState, std::string> loadPlayerSession(
    const std::filesystem::path& sessionPath,
    const std::optional<std::array<std::uint8_t, 32>>& expectedPlanetIdentityHash = std::nullopt);

} // namespace derivean::engine::planetPersistence
