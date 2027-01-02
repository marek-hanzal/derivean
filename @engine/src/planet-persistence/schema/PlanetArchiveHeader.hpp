#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-run/constant/PlanetSimulationVersion.hpp"
#include "planet-run/schema/Configuration.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::planetPersistence {

// Canonical fixed-size header stored at byte offset 0 of an immutable `.drvplanet` binary archive.
struct PlanetArchiveHeader {
    std::array<char, 8> formatMagic = planetArchiveFormatMagic;
    std::uint32_t formatVersion = planetArchiveFormatVersion;
    std::uint32_t simulationVersion = planetRun::planetSimulationVersion;
    std::uint32_t initializationVersion = simulation::planetColumns::planetColumnsInitializationVersion;
    std::uint32_t surfaceRefinements = 6U;
    std::uint64_t seed = 42U;
    std::uint64_t stepCount = 4568U;
    std::uint64_t checkpointIntervalMegayears = defaultCheckpointIntervalMegayears;
    std::array<std::uint8_t, 32> planetIdentityHash{};
    planetRun::Configuration configuration{};
    std::uint64_t checkpointIndexOffsetBytes = 0U;
    std::uint32_t checkpointCount = 0U;
    std::uint32_t headerFlags = 0U;
    std::uint64_t dictionaryOffsetBytes = 0U;
    std::uint64_t dictionarySizeBytes = 0U;
    std::uint64_t dictionaryChecksum = 0U;

    bool operator==(const PlanetArchiveHeader&) const = default;
};

} // namespace derivean::engine::planetPersistence
