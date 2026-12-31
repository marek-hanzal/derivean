#pragma once

#include "planet-persistence/schema/PlanetArchiveCheckpointEntry.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::planetPersistence {

struct CapturedPlanetCheckpoint {
    PlanetArchiveCheckpointEntry entry{};
    std::vector<std::uint8_t> compressedPayload{};
};

} // namespace derivean::engine::planetPersistence
