#pragma once

#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeTileRevisionSignature.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

namespace derivean::engine::terrainArchetypes {

// Computes split structural vs surficial revision hashes so local snowfall, rain, or thermal shifts invalidate only
// surficial tile state without forcing static bedrock structure rebuilds.
[[nodiscard]] ArchetypeTileRevisionSignature computeArchetypeTileRevisionSignature(
    const WorldArchetypeContext& worldContext) noexcept;

// Evaluates the deterministic Regional -> Meso -> Site multiscale geometric context for a world column context.
[[nodiscard]] multiscaleField::MultiscaleFieldContext evaluateWorldArchetypeMultiscaleField(
    const WorldArchetypeContext& worldContext) noexcept;

// Layer 2 (Region): classifies authoritative physical column state and multiscale field context into normalized
// multi-vector archetype weights. Pass includeRevisionSignature = false in hot clipmap loops that skip the hash.
[[nodiscard]] RegionalArchetypeWeights evaluateRegionalArchetype(
    const WorldArchetypeContext& worldContext, const multiscaleField::MultiscaleFieldContext& multiscaleContext,
    const ArchetypeDebugSettings& debugSettings = {}, bool includeRevisionSignature = true) noexcept;

// Convenience overload evaluating MultiscaleFieldContext on-demand from worldContext before scoring archetypes.
[[nodiscard]] RegionalArchetypeWeights evaluateRegionalArchetype(const WorldArchetypeContext& worldContext,
                                                                 const ArchetypeDebugSettings& debugSettings = {},
                                                                 bool includeRevisionSignature = true) noexcept;

} // namespace derivean::engine::terrainArchetypes
