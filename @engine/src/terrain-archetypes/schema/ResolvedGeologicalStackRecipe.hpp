#pragma once

#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"

namespace derivean::engine::terrainArchetypes {

// Resolved data-driven 3D Geological VolumeStack activation state and blend weight for a terrain column.
struct ResolvedGeologicalStackRecipe {
    GeologicalStackRecipe recipe{};
    float activeWeight = 0.0f;
    bool active = false;

    bool operator==(const ResolvedGeologicalStackRecipe&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
