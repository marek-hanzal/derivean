#pragma once

#include "planet-run/schema/Configuration.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPersistence {

// NIST FIPS 180-4 SHA-256 digest used for canonical immutable planet identity hashing.
[[nodiscard]] std::array<std::uint8_t, 32> computeSha256Digest(std::span<const std::uint8_t> bytes) noexcept;

// Lowercase 64-character hexadecimal representation of a 256-bit digest.
[[nodiscard]] std::string formatSha256Hexadecimal(const std::array<std::uint8_t, 32>& digest);

// Canonical SHA-256 identity binding a planet archive and separate player session files to exact
// immutable planetary genesis configuration and simulation/initialization versions.
[[nodiscard]] std::array<std::uint8_t, 32> computePlanetIdentityHash(const planetRun::Configuration& configuration,
                                                                     std::uint32_t simulationVersion,
                                                                     std::uint32_t initializationVersion);

// Standard CRC-32/ISO-HDLC checksum (polynomial 0xEDB88320, widened to 64 bits), using slicing-by-8 and
// exact GF(2) parallel combine across core::WorkQueue (bit-identical between 1T and NT).
[[nodiscard]] std::uint64_t computeArchiveChecksum(std::span<const std::uint8_t> bytes,
                                                   core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::planetPersistence
