#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/PlanetArchetypePin.hpp"
#include "terrain-archetypes/schema/PlanetArchetypeSummary.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::engine::terrainArchetypes {

// Planet-wide archetype coverage report and spatially separated representative map pins (including Fallback coverage).
struct PlanetArchetypeCatalog {
    std::uint64_t revision = 0U;
    std::uint32_t totalColumnCount = 0U;
    std::uint32_t fallbackColumnCount = 0U;
    double fallbackCoverageFraction = 0.0;
    std::array<PlanetArchetypeSummary, archetypeIdentifierCount> summaries{};
    std::vector<PlanetArchetypePin> pins;

    bool operator==(const PlanetArchetypeCatalog&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
