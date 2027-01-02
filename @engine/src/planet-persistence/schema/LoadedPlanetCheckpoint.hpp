#pragma once

#include "planet-persistence/schema/PlanetArchiveCheckpointEntry.hpp"
#include "planet-persistence/schema/PlanetArchiveHeader.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <memory>

namespace derivean::engine::planetPersistence {

struct PlanetCheckpointLoadTimings {
    double inspectMilliseconds = 0.0;
    double readAndChecksumMilliseconds = 0.0;
    double decompressMilliseconds = 0.0;
    double deserializeMilliseconds = 0.0;
    double gridAcquireMilliseconds = 0.0;
    double validateMilliseconds = 0.0;
    bool usedMemoryMappedZeroCopy = false;
    bool usedArchiveDictionary = false;
    std::uint64_t zeroCopyMappedReadBytes = 0U;
};

struct LoadedPlanetCheckpoint {
    PlanetArchiveHeader header{};
    PlanetArchiveCheckpointEntry entry{};
    planetRun::Configuration configuration{};
    std::shared_ptr<const planetRun::Snapshot> snapshot{};
    double loadDurationMilliseconds = 0.0;
    PlanetCheckpointLoadTimings timings{};
};

} // namespace derivean::engine::planetPersistence
