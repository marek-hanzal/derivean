#pragma once

#include "planet-persistence/schema/PlanetArchiveSummary.hpp"

#include <optional>
#include <string>

namespace derivean::application {

struct DiscoveredPlanetArchive {
    std::string displayName{};
    std::optional<std::string> slotName{};
    engine::planetPersistence::PlanetArchiveSummary summary{};
};

} // namespace derivean::application
