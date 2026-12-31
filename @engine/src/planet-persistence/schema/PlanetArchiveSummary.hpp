#pragma once

#include "planet-persistence/schema/PlanetArchiveCheckpointEntry.hpp"
#include "planet-persistence/schema/PlanetArchiveHeader.hpp"

#include <cstdint>
#include <filesystem>
#include <vector>

namespace derivean::engine::planetPersistence {

struct PlanetArchiveSummary {
    std::filesystem::path archivePath{};
    PlanetArchiveHeader header{};
    std::vector<PlanetArchiveCheckpointEntry> checkpoints{};
    std::uint64_t totalFileSizeBytes = 0U;
};

} // namespace derivean::engine::planetPersistence
