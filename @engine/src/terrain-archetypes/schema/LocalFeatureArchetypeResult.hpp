#pragma once

#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"

namespace derivean::engine::terrainArchetypes {

// Paired volume and fluid channel outputs produced by Layer 3 local feature evaluation.
struct LocalFeatureArchetypeResult {
    ArchetypeVolumeSample volume{};
    ArchetypeFluidSample fluid{};

    bool operator==(const LocalFeatureArchetypeResult&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
