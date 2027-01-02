#pragma once

#include "planet-persistence/constant/PlanetArchiveConstants.hpp"
#include "planet-run/schema/Configuration.hpp"

#include <cstddef>
#include <cstdint>
#include <filesystem>

namespace derivean::engine::planetPersistence {

struct PlanetGenerationRequest {
    planetRun::Configuration configuration{};
    std::uint64_t checkpointIntervalMegayears = defaultCheckpointIntervalMegayears;
    int compressionLevel = defaultArchiveCompressionLevel;
    std::size_t workerThreadCount = 0U;
    std::filesystem::path outputArchivePath{};
    bool printProgress = false;
    bool enableArchiveDictionary = true;
};

} // namespace derivean::engine::planetPersistence
