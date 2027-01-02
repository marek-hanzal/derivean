#pragma once

#include "planet-storage/schema/DiscoveredPlanetArchive.hpp"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::application::ui {

struct HudArchiveBrowserState {
    bool visible = false;
    bool hasSavedArchives = false;
    bool archiveAvailabilityLoaded = false;
    std::uint64_t lastObservedStorageGeneration = 0U;
    std::vector<DiscoveredPlanetArchive> archives{};
    std::size_t selectedArchiveIndex = 0U;
    std::optional<std::uint64_t> selectedCheckpointStep{};
};

} // namespace derivean::application::ui
