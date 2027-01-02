#pragma once

#include "planet-persistence/schema/PlanetArchiveCheckpointEntry.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::engine::planetPersistence {

struct CapturedPlanetCheckpoint {
    PlanetArchiveCheckpointEntry entry{};
    std::shared_ptr<const std::vector<std::uint8_t>> compressedPayload{};
    std::uint64_t dictionaryChecksum = 0U;
};

} // namespace derivean::engine::planetPersistence
