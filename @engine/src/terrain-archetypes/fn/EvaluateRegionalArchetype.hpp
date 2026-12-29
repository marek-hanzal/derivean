#pragma once

#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeTileRevisionSignature.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

namespace derivean::engine::terrainArchetypes {

// Computes split structural vs surficial revision hashes so local snowfall, rain, or thermal shifts invalidate only
// surficial tile state without forcing static bedrock structure rebuilds.
[[nodiscard]] ArchetypeTileRevisionSignature computeArchetypeTileRevisionSignature(
    const WorldArchetypeContext& worldContext) noexcept;

// Layer 2 (Region): classifies authoritative physical column state into normalized multi-vector Era-1 archetype
// weights. Pass includeRevisionSignature = false in per-vertex tile compilation loops that do not read the hash.
[[nodiscard]] RegionalArchetypeWeights evaluateRegionalArchetype(const WorldArchetypeContext& worldContext,
                                                                 const ArchetypeDebugSettings& debugSettings = {},
                                                                 bool includeRevisionSignature = true) noexcept;

} // namespace derivean::engine::terrainArchetypes
