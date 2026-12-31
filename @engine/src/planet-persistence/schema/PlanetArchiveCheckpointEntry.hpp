#pragma once

#include <cstdint>

namespace derivean::engine::planetPersistence {

// Fixed-size O(1) random-seek checkpoint index entry stored in the archive checkpoint table.
struct PlanetArchiveCheckpointEntry {
    std::uint64_t step = 0U;
    std::uint64_t revision = 0U;
    double ageYears = 0.0;
    std::uint64_t compressedOffsetBytes = 0U;
    std::uint64_t compressedSizeBytes = 0U;
    std::uint64_t uncompressedSizeBytes = 0U;
    std::uint64_t checksum = 0U;
    std::uint64_t entryFlags = 0U;

    bool operator==(const PlanetArchiveCheckpointEntry&) const = default;
};

} // namespace derivean::engine::planetPersistence
