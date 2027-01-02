#pragma once

#include "terrain-archetypes/constant/RegionalArchetypeCompositionTable.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactSlumps.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeProfile.hpp"
#include "terrain-archetypes/fn/InternalColumnarCoolingRecipeModulation.hpp"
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
#include <cmath>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {
namespace detail {

[[nodiscard]] inline double resolveRegionalArchetypeVigor(ArchetypeIdentifier identifier,
                                                          const WorldArchetypeContext& worldContext) noexcept {
    switch (identifier) {
    case ArchetypeIdentifier::StratifiedFluvialIncision:
        return computeStratifiedIncisionVigor(worldContext);
    case ArchetypeIdentifier::JointedArenitePillarField:
        return computeJointedAreniteVigor(worldContext);
    case ArchetypeIdentifier::GlacialCryosphereTrough:
        return computeGlacialCryosphereVigor(worldContext);
    case ArchetypeIdentifier::CarbonateCascadeTerrace:
        return computeCarbonateCascadeVigor(worldContext);
    case ArchetypeIdentifier::HumusCanopyFloor:
        return computeHumusCanopyFloorVigor(worldContext);
    case ArchetypeIdentifier::BolideImpactField:
        return computeBolideImpactVigor(worldContext);
    default:
        return 1.0;
    }
}

[[nodiscard]] inline bool buildSingleArchetypeGeologicalStackRecipe(ArchetypeIdentifier identifier,
                                                                    const WorldArchetypeContext& worldContext,
                                                                    GeologicalStackRecipe& recipeOut) noexcept {
    const RegionalArchetypeComposition& composition = lookupRegionalArchetypeComposition(identifier);
    if (!composition.isLandVolumeStackArchetype || composition.baseGeologicalStackRecipe == nullptr) {
        return false;
    }
    recipeOut = *composition.baseGeologicalStackRecipe;
    const double vigorScale =
        composition.scaleReferenceTopOffsetByVigor ? resolveRegionalArchetypeVigor(identifier, worldContext) : 1.0;
    recipeOut.stratigraphicReferenceTopOffsetMeters =
        composition.stratigraphicReferenceTopOffsetBaseMeters * vigorScale;
    if (composition.basalArchApertureHeightMeters > 0.0) {
        recipeOut.basalArchApertureHeightMeters = composition.basalArchApertureHeightMeters;
        recipeOut.basalArchSpanWidthMeters = composition.basalArchSpanWidthMeters;
        recipeOut.basalArchCellSpacingMeters = composition.basalArchCellSpacingMeters;
        recipeOut.basalArchFloorClearanceMeters = composition.basalArchFloorClearanceMeters;
    }
    applyDataDrivenColumnarCoolingModulation(worldContext, recipeOut);
    return true;
}

} // namespace detail

// Fast active-weight query matching resolveArchetypeGeologicalStackRecipe(...).activeWeight bit-for-bit without
// constructing or blending GeologicalStackRecipe payloads when only macro-coupling activation is required.
[[nodiscard]] inline float resolveArchetypeGeologicalStackActiveWeight(
    ArchetypeIdentifier primaryIdentifier, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights) noexcept {
    if (worldContext.hasGeologicalStackRecipeOverride && worldContext.geologicalStackRecipeOverride != nullptr) {
        const float overrideWeight =
            regionalWeights.isFallback
                ? 1.0f
                : std::clamp(regionalWeights.weights[archetypeIdentifierIndex(primaryIdentifier)], 0.0f, 1.0f);
        return overrideWeight > 1.0e-5f ? overrideWeight : 1.0f;
    }
    if (regionalWeights.isFallback) {
        return 0.0f;
    }
    const float primaryWeight =
        std::clamp(regionalWeights.weights[archetypeIdentifierIndex(primaryIdentifier)], 0.0f, 1.0f);
    if (primaryWeight >= 0.999f) {
        const RegionalArchetypeComposition& composition = lookupRegionalArchetypeComposition(primaryIdentifier);
        return (composition.isLandVolumeStackArchetype && composition.baseGeologicalStackRecipe != nullptr) ? 1.0f
                                                                                                            : 0.0f;
    }
    double totalLandWeight = 0.0;
    for (const RegionalArchetypeComposition& composition : regionalArchetypeCompositionTable) {
        if (!composition.isLandVolumeStackArchetype || composition.baseGeologicalStackRecipe == nullptr) {
            continue;
        }
        const float candidateWeight = regionalWeights.weights[archetypeIdentifierIndex(composition.identifier)];
        if (std::isfinite(candidateWeight) && candidateWeight > 1.0e-5f) {
            totalLandWeight += static_cast<double>(candidateWeight);
        }
    }
    return totalLandWeight > 1.0e-5 ? static_cast<float>(std::clamp(totalLandWeight, 0.0, 1.0)) : 0.0f;
}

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
    for (const RegionalArchetypeComposition& composition : regionalArchetypeCompositionTable) {
        if (!composition.isLandVolumeStackArchetype) {
            continue;
        }
        const float candidateWeight = regionalWeights.weights[archetypeIdentifierIndex(composition.identifier)];
        if (std::isfinite(candidateWeight) && candidateWeight > 1.0e-5f) {
            totalLandWeight += static_cast<double>(candidateWeight);
            soleActiveLand = composition.identifier;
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
    for (const RegionalArchetypeComposition& composition : regionalArchetypeCompositionTable) {
        if (!composition.isLandVolumeStackArchetype) {
            continue;
        }
        const float candidateWeight = regionalWeights.weights[archetypeIdentifierIndex(composition.identifier)];
        if (!std::isfinite(candidateWeight) || !(candidateWeight > 1.0e-5f)) {
            continue;
        }
        GeologicalStackRecipe componentRecipe{};
        if (detail::buildSingleArchetypeGeologicalStackRecipe(composition.identifier, worldContext, componentRecipe)) {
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
