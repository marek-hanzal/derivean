#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

namespace derivean::engine::surfaceInspection {

// One regional archetype blend entry (observer-layer projection of RegionalArchetypeWeights).
struct SurfaceInspectionArchetypeWeight {
    terrainArchetypes::ArchetypeIdentifier identifier = terrainArchetypes::ArchetypeIdentifier::Fallback;
    double weight = 0.0;

    [[nodiscard]] bool operator==(const SurfaceInspectionArchetypeWeight&) const = default;
};

} // namespace derivean::engine::surfaceInspection
