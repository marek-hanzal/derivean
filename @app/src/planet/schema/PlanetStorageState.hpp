#pragma once

#include "planet-persistence/schema/SurfaceEditDeltaRecord.hpp"
#include "planet-persistence/service/DeepTimeCheckpointRecorder.hpp"
#include "planet-storage/schema/PlanetStorageOutcome.hpp"

#include <filesystem>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::application {

struct PlanetStorageState {
    std::shared_ptr<engine::planetPersistence::DeepTimeCheckpointRecorder> checkpointRecorder =
        std::make_shared<engine::planetPersistence::DeepTimeCheckpointRecorder>();
    std::optional<std::filesystem::path> storageDirectoryOverride{};
    std::optional<PlanetStorageOutcome> lastStorageOutcome{};
    std::vector<engine::planetPersistence::SurfaceEditDeltaRecord> liveSurfaceEditDeltas{};
    std::uint64_t storageGeneration = 0U;
};

} // namespace derivean::application
