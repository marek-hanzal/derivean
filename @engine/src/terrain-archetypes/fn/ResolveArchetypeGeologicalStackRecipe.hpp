#pragma once

#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactSlumps.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeProfile.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereProfile.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorProfile.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteProfile.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionProfile.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/ResolvedGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {

// Data-driven resolver mapping an archetype identifier and world column state to its active 3D Geological VolumeStack
// recipe. Migrated flagship archetypes activate their dedicated physical mechanism recipes across Band A and Band B;
// explicit recipe overrides on WorldArchetypeContext remain honored for targeted verification.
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

    switch (primaryIdentifier) {
    case ArchetypeIdentifier::OrogenicFoldBelt: {
        GeologicalStackRecipe recipe = foldedThrustBedrockRecipe;
        recipe.stratigraphicReferenceTopOffsetMeters = 720.0;
        return ResolvedGeologicalStackRecipe{
            .recipe = recipe,
            .activeWeight = primaryWeight,
            .active = true,
        };
    }
    case ArchetypeIdentifier::StratifiedFluvialIncision: {
        GeologicalStackRecipe recipe = stratifiedEscarpmentRecipe;
        const double incisionVigor = detail::computeStratifiedIncisionVigor(worldContext);
        recipe.stratigraphicReferenceTopOffsetMeters = 535.0 * incisionVigor;
        return ResolvedGeologicalStackRecipe{
            .recipe = recipe,
            .activeWeight = primaryWeight,
            .active = true,
        };
    }
    case ArchetypeIdentifier::JointedArenitePillarField: {
        GeologicalStackRecipe recipe = jointedBlockyBedrockRecipe;
        const double pillarVigor = detail::computeJointedAreniteVigor(worldContext);
        recipe.stratigraphicReferenceTopOffsetMeters = 80.0 * pillarVigor;
        recipe.basalArchApertureHeightMeters = 24.0;
        recipe.basalArchSpanWidthMeters = 18.0;
        recipe.basalArchCellSpacingMeters = 58.0;
        recipe.basalArchFloorClearanceMeters = 12.0;
        return ResolvedGeologicalStackRecipe{
            .recipe = recipe,
            .activeWeight = primaryWeight,
            .active = true,
        };
    }
    case ArchetypeIdentifier::GlacialCryosphereTrough: {
        GeologicalStackRecipe recipe = cryosphereScouredBedrockRecipe;
        const double glacialVigor = detail::computeGlacialCryosphereVigor(worldContext);
        recipe.stratigraphicReferenceTopOffsetMeters = 680.0 * glacialVigor;
        return ResolvedGeologicalStackRecipe{
            .recipe = recipe,
            .activeWeight = primaryWeight,
            .active = true,
        };
    }
    case ArchetypeIdentifier::CarbonateCascadeTerrace: {
        GeologicalStackRecipe recipe = precipitatedCarbonateTerraceRecipe;
        const double cascadeVigor = detail::computeCarbonateCascadeVigor(worldContext);
        recipe.stratigraphicReferenceTopOffsetMeters = 180.0 * cascadeVigor;
        return ResolvedGeologicalStackRecipe{
            .recipe = recipe,
            .activeWeight = primaryWeight,
            .active = true,
        };
    }
    case ArchetypeIdentifier::HumusCanopyFloor: {
        GeologicalStackRecipe recipe = mantledHillslopeRecipe;
        const double humusVigor = detail::computeHumusCanopyFloorVigor(worldContext);
        recipe.stratigraphicReferenceTopOffsetMeters = 90.0 * humusVigor;
        return ResolvedGeologicalStackRecipe{
            .recipe = recipe,
            .activeWeight = primaryWeight,
            .active = true,
        };
    }
    case ArchetypeIdentifier::BolideImpactField: {
        GeologicalStackRecipe recipe = impactFracturedBedrockRecipe;
        const double bolideVigor = detail::computeBolideImpactVigor(worldContext);
        recipe.stratigraphicReferenceTopOffsetMeters = 280.0 * bolideVigor;
        return ResolvedGeologicalStackRecipe{
            .recipe = recipe,
            .activeWeight = primaryWeight,
            .active = true,
        };
    }
    default:
        return ResolvedGeologicalStackRecipe{};
    }
}

} // namespace derivean::engine::terrainArchetypes
