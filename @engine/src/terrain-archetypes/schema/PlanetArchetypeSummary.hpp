#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Per-archetype planetary coverage and representative pin summary entry.
struct PlanetArchetypeSummary {
    ArchetypeIdentifier identifier = ArchetypeIdentifier::Fallback;
    std::uint32_t columnCount = 0U;
    double coverageFraction = 0.0;
    std::uint32_t pinCount = 0U;

    bool operator==(const PlanetArchetypeSummary&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
