#pragma once

#include "terrain-archetypes/schema/ArchetypeFluidSample.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"

#include <vector>

namespace derivean::engine::terrainArchetypes {

// Full composed output of the 4-layer terrain archetype hierarchy (World -> Region -> Local -> Micro).
struct ArchetypeCompositeSample {
    RegionalArchetypeWeights regionalWeights{};
    ArchetypeVolumeSample volume{};
    ArchetypeFluidSample fluid{};
    std::vector<ArchetypeInstanceRecord> instances;

    bool operator==(const ArchetypeCompositeSample&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
