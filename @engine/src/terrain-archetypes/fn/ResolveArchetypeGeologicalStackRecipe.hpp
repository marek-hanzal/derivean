#pragma once

#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/ResolvedGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {

// Data-driven resolver mapping an archetype identifier and world column state to its active 3D Geological VolumeStack
// recipe. Unmigrated archetypes remain inactive by default until their dedicated recipe migration flips them on; an
// explicit recipe override on WorldArchetypeContext enables deterministic opt-in evaluation across Band A and Band B.
[[nodiscard]] inline ResolvedGeologicalStackRecipe resolveArchetypeGeologicalStackRecipe(
    ArchetypeIdentifier primaryIdentifier, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights) noexcept {
    if (worldContext.hasGeologicalStackRecipeOverride) {
        const float overrideWeight =
            regionalWeights.isFallback
                ? 1.0f
                : std::clamp(regionalWeights.weights[archetypeIdentifierIndex(primaryIdentifier)], 0.0f, 1.0f);
        return ResolvedGeologicalStackRecipe{
            .recipe = worldContext.geologicalStackRecipeOverride,
            .activeWeight = overrideWeight > 1.0e-5f ? overrideWeight : 1.0f,
            .active = true,
        };
    }

    if (regionalWeights.isFallback || primaryIdentifier == ArchetypeIdentifier::Fallback ||
        primaryIdentifier == ArchetypeIdentifier::MoltenSilicateOcean ||
        primaryIdentifier == ArchetypeIdentifier::LiquidWaterOcean) {
        return ResolvedGeologicalStackRecipe{};
    }

    const float primaryWeight =
        std::clamp(regionalWeights.weights[archetypeIdentifierIndex(primaryIdentifier)], 0.0f, 1.0f);
    if (!(primaryWeight > 1.0e-5f) || !std::isfinite(primaryWeight)) {
        return ResolvedGeologicalStackRecipe{};
    }

    // Progressive per-archetype recipe activation table (populated by downstream archetype migrations #602/#603).
    switch (primaryIdentifier) {
    case ArchetypeIdentifier::OrogenicFoldBelt:
    case ArchetypeIdentifier::StratifiedFluvialIncision:
    case ArchetypeIdentifier::GlacialCryosphereTrough:
    case ArchetypeIdentifier::JointedArenitePillarField:
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
    case ArchetypeIdentifier::HumusCanopyFloor:
    case ArchetypeIdentifier::BolideImpactField:
    default:
        return ResolvedGeologicalStackRecipe{};
    }
}

} // namespace derivean::engine::terrainArchetypes
