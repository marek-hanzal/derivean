#pragma once

#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"

namespace derivean::engine::terrainArchetypes {

// Composed output of the 3-layer terrain archetype hierarchy (World -> Region -> Local).
// Near-field organic/granular micro-surface relief is synthesized 100% on GPU by @render/src/gpu-surfels/.
struct ArchetypeCompositeSample {
    RegionalArchetypeWeights regionalWeights{};
    ArchetypeVolumeSample volume{};
    ArchetypeFluidSample fluid{};

    bool operator==(const ArchetypeCompositeSample&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
