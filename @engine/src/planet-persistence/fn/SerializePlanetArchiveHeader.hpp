#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-persistence/schema/PlanetArchiveCheckpointEntry.hpp"
#include "planet-persistence/schema/PlanetArchiveHeader.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetPersistence {

struct PlanetArchiveFooter {
    std::uint64_t checkpointIndexOffsetBytes = 0U;
    std::uint32_t checkpointCount = 0U;
    std::uint32_t reservedPadding = 0U;
    std::uint64_t indexTableChecksum = 0U;
    std::array<char, 8> footerMagic = planetArchiveFooterMagic;
};

[[nodiscard]] std::array<std::uint8_t, planetArchiveHeaderByteSize> encodePlanetArchiveHeader(
    const PlanetArchiveHeader& header);

[[nodiscard]] std::expected<PlanetArchiveHeader, std::string> decodeAndValidatePlanetArchiveHeader(
    std::span<const std::uint8_t> headerBytes);

[[nodiscard]] std::vector<std::uint8_t> encodeCheckpointIndexTable(
    std::span<const PlanetArchiveCheckpointEntry> checkpoints);

[[nodiscard]] std::expected<std::vector<PlanetArchiveCheckpointEntry>, std::string> decodeCheckpointIndexTable(
    std::span<const std::uint8_t> tableBytes, std::uint32_t expectedCheckpointCount,
    std::uint64_t maximumPayloadEndOffsetBytes, std::uint64_t minimumPayloadOffsetBytes = planetArchiveHeaderByteSize);

[[nodiscard]] std::array<std::uint8_t, planetArchiveFooterByteSize> encodePlanetArchiveFooter(
    const PlanetArchiveFooter& footer);

[[nodiscard]] std::expected<PlanetArchiveFooter, std::string> decodeAndValidatePlanetArchiveFooter(
    std::span<const std::uint8_t> footerBytes);

} // namespace derivean::engine::planetPersistence
