#pragma once

#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactSlumps.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeProfile.hpp"
#include "terrain-archetypes/fn/InternalGeologicalStackRecipeBlend.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereProfile.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorProfile.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteProfile.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionProfile.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/ResolvedGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {
namespace detail {

[[nodiscard]] inline bool buildSingleArchetypeGeologicalStackRecipe(ArchetypeIdentifier identifier,
                                                                    const WorldArchetypeContext& worldContext,
                                                                    GeologicalStackRecipe& recipeOut) noexcept {
    switch (identifier) {
    case ArchetypeIdentifier::OrogenicFoldBelt:
        recipeOut = foldedThrustBedrockRecipe;
        recipeOut.stratigraphicReferenceTopOffsetMeters = 720.0;
        return true;
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        recipeOut = stratifiedEscarpmentRecipe;
        recipeOut.stratigraphicReferenceTopOffsetMeters = 535.0 * computeStratifiedIncisionVigor(worldContext);
        return true;
    case ArchetypeIdentifier::JointedArenitePillarField:
        recipeOut = jointedBlockyBedrockRecipe;
        recipeOut.stratigraphicReferenceTopOffsetMeters = 80.0 * computeJointedAreniteVigor(worldContext);
        recipeOut.basalArchApertureHeightMeters = 24.0;
        recipeOut.basalArchSpanWidthMeters = 18.0;
        recipeOut.basalArchCellSpacingMeters = 58.0;
        recipeOut.basalArchFloorClearanceMeters = 12.0;
        return true;
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        recipeOut = cryosphereScouredBedrockRecipe;
        recipeOut.stratigraphicReferenceTopOffsetMeters = 680.0 * computeGlacialCryosphereVigor(worldContext);
        return true;
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        recipeOut = precipitatedCarbonateTerraceRecipe;
        recipeOut.stratigraphicReferenceTopOffsetMeters = 180.0 * computeCarbonateCascadeVigor(worldContext);
        return true;
    case ArchetypeIdentifier::HumusCanopyFloor:
        recipeOut = mantledHillslopeRecipe;
        recipeOut.stratigraphicReferenceTopOffsetMeters = 90.0 * computeHumusCanopyFloorVigor(worldContext);
        return true;
    case ArchetypeIdentifier::BolideImpactField:
        recipeOut = impactFracturedBedrockRecipe;
        recipeOut.stratigraphicReferenceTopOffsetMeters = 280.0 * computeBolideImpactVigor(worldContext);
        return true;
    default:
        return false;
    }
}

} // namespace detail

// Data-driven resolver mapping regional land archetype weights and world column state to a smoothly blended 3D
// Geological VolumeStack recipe. Keeps activeWeight = totalLandVolumeStackWeight across land-to-land transitions so
// mixed land boundaries remain 100% VolumeStack with continuous parameter interpolation.
[[nodiscard]] inline ResolvedGeologicalStackRecipe resolveArchetypeGeologicalStackRecipe(
    ArchetypeIdentifier primaryIdentifier, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights) noexcept {
    if (worldContext.hasGeologicalStackRecipeOverride && worldContext.geologicalStackRecipeOverride != nullptr) {
        const float overrideWeight =
            regionalWeights.isFallback
                ? 1.0f
                : std::clamp(regionalWeights.weights[archetypeIdentifierIndex(primaryIdentifier)], 0.0f, 1.0f);
        return ResolvedGeologicalStackRecipe{
            .recipe = *worldContext.geologicalStackRecipeOverride,
            .activeWeight = overrideWeight > 1.0e-5f ? overrideWeight : 1.0f,
            .active = true,
        };
    }

    if (regionalWeights.isFallback) {
        return ResolvedGeologicalStackRecipe{};
    }

    constexpr std::array<ArchetypeIdentifier, 7U> landVolumeStackArchetypes{{
        ArchetypeIdentifier::OrogenicFoldBelt,
        ArchetypeIdentifier::StratifiedFluvialIncision,
        ArchetypeIdentifier::JointedArenitePillarField,
        ArchetypeIdentifier::GlacialCryosphereTrough,
        ArchetypeIdentifier::CarbonateCascadeTerrace,
        ArchetypeIdentifier::HumusCanopyFloor,
        ArchetypeIdentifier::BolideImpactField,
    }};

    const float primaryWeight =
        std::clamp(regionalWeights.weights[archetypeIdentifierIndex(primaryIdentifier)], 0.0f, 1.0f);
    if (primaryWeight >= 0.999f) {
        GeologicalStackRecipe singleRecipe{};
        if (detail::buildSingleArchetypeGeologicalStackRecipe(primaryIdentifier, worldContext, singleRecipe)) {
            return ResolvedGeologicalStackRecipe{
                .recipe = singleRecipe,
                .activeWeight = 1.0f,
                .active = true,
            };
        }
        return ResolvedGeologicalStackRecipe{};
    }

    double totalLandWeight = 0.0;
    std::uint32_t activeLandCount = 0U;
    ArchetypeIdentifier soleActiveLand = ArchetypeIdentifier::Fallback;
    for (const ArchetypeIdentifier identifier : landVolumeStackArchetypes) {
        const float candidateWeight = regionalWeights.weights[archetypeIdentifierIndex(identifier)];
        if (std::isfinite(candidateWeight) && candidateWeight > 1.0e-5f) {
            totalLandWeight += static_cast<double>(candidateWeight);
            soleActiveLand = identifier;
            ++activeLandCount;
        }
    }
    if (!(totalLandWeight > 1.0e-5)) {
        return ResolvedGeologicalStackRecipe{};
    }

    const float activeWeight = static_cast<float>(std::clamp(totalLandWeight, 0.0, 1.0));
    if (activeLandCount == 1U) {
        GeologicalStackRecipe singleRecipe{};
        static_cast<void>(
            detail::buildSingleArchetypeGeologicalStackRecipe(soleActiveLand, worldContext, singleRecipe));
        return ResolvedGeologicalStackRecipe{
            .recipe = singleRecipe,
            .activeWeight = activeWeight,
            .active = true,
        };
    }

    GeologicalStackRecipe blendedRecipe = detail::makeZeroGeologicalStackRecipe();
    const double inverseTotalLandWeight = 1.0 / totalLandWeight;
    double weightedJointSetCount = 0.0;
    for (const ArchetypeIdentifier identifier : landVolumeStackArchetypes) {
        const float candidateWeight = regionalWeights.weights[archetypeIdentifierIndex(identifier)];
        if (!std::isfinite(candidateWeight) || !(candidateWeight > 1.0e-5f)) {
            continue;
        }
        GeologicalStackRecipe componentRecipe{};
        if (detail::buildSingleArchetypeGeologicalStackRecipe(identifier, worldContext, componentRecipe)) {
            const double normalizedWeight = static_cast<double>(candidateWeight) * inverseTotalLandWeight;
            detail::accumulateWeightedGeologicalStackRecipe(componentRecipe, normalizedWeight, blendedRecipe);
            weightedJointSetCount += normalizedWeight * static_cast<double>(componentRecipe.conjugateJointSetCount);
        }
    }
    blendedRecipe.conjugateJointSetCount =
        static_cast<std::uint32_t>(std::clamp(std::lround(weightedJointSetCount), 0L, 3L));
    return ResolvedGeologicalStackRecipe{
        .recipe = blendedRecipe,
        .activeWeight = activeWeight,
        .active = true,
    };
}

} // namespace derivean::engine::terrainArchetypes
