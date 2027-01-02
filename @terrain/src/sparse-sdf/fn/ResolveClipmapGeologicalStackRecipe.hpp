#pragma once

#include "branchless-math/fn/BranchlessClassification.hpp"
#include "branchless-math/fn/BranchlessSelection.hpp"
#include "terrain-archetypes/constant/RegionalArchetypeCompositionTable.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/ResolvedGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::terrain::sparseSdf::detail {

// Resolves a GeologicalStackRecipe for ColumnContextClipmap interning by quantizing the top-2 land archetype blend
// weights onto an 8-step simplex and bucketing continuous per-column stratigraphy/columnar offsets so smooth
// mesoscale transitions never saturate the 512-slot GPU recipe epoch while keeping cell activeWeight unquantized.
[[nodiscard]] inline engine::terrainArchetypes::ResolvedGeologicalStackRecipe resolveClipmapGeologicalStackRecipe(
    engine::terrainArchetypes::ArchetypeIdentifier primaryIdentifier,
    const engine::terrainArchetypes::WorldArchetypeContext& worldContext,
    const engine::terrainArchetypes::RegionalArchetypeWeights& regionalWeights) noexcept {
    using namespace engine::terrainArchetypes;

    if ((worldContext.hasGeologicalStackRecipeOverride && worldContext.geologicalStackRecipeOverride != nullptr) ||
        regionalWeights.isFallback) {
        return resolveArchetypeGeologicalStackRecipe(primaryIdentifier, worldContext, regionalWeights);
    }

    double totalLandWeight = 0.0;
    std::uint8_t firstIdentifierByte = static_cast<std::uint8_t>(ArchetypeIdentifier::Fallback);
    double firstWeight = 0.0;
    std::uint8_t secondIdentifierByte = static_cast<std::uint8_t>(ArchetypeIdentifier::Fallback);
    double secondWeight = 0.0;
    for (const RegionalArchetypeComposition& composition : regionalArchetypeCompositionTable) {
        if (!composition.isLandVolumeStackArchetype) {
            continue;
        }
        const float rawWeight = regionalWeights.weights[archetypeIdentifierIndex(composition.identifier)];
        const bool weightIsActive = engine::branchlessMath::isFiniteFloatBranchless(rawWeight) & (rawWeight > 1.0e-5f);
        const double candidateWeight =
            engine::branchlessMath::selectBranchlessDouble(weightIsActive, static_cast<double>(rawWeight), 0.0);
        totalLandWeight += candidateWeight;
        engine::branchlessMath::updateTopTwoCandidatesBranchlessUint8Double(
            static_cast<std::uint8_t>(composition.identifier), candidateWeight, firstIdentifierByte, firstWeight,
            secondIdentifierByte, secondWeight);
    }
    const auto firstIdentifier = static_cast<ArchetypeIdentifier>(firstIdentifierByte);
    const auto secondIdentifier = static_cast<ArchetypeIdentifier>(secondIdentifierByte);
    if (!(totalLandWeight > 1.0e-5) || firstIdentifier == ArchetypeIdentifier::Fallback) {
        return ResolvedGeologicalStackRecipe{};
    }

    constexpr int blendQuantizationStepCount = 8;
    constexpr double inverseBlendQuantizationSteps = 1.0 / static_cast<double>(blendQuantizationStepCount);
    int secondSteps = 0;
    if (secondIdentifier != ArchetypeIdentifier::Fallback && secondWeight > 1.0e-5) {
        const double pairWeightSum = firstWeight + secondWeight;
        secondSteps = std::clamp(static_cast<int>(std::lround((secondWeight / pairWeightSum) *
                                                              static_cast<double>(blendQuantizationStepCount))),
                                 0, blendQuantizationStepCount / 2);
    }

    ResolvedGeologicalStackRecipe resolved{};
    if (secondSteps == 0) {
        if (!engine::terrainArchetypes::detail::buildSingleArchetypeGeologicalStackRecipe(firstIdentifier, worldContext,
                                                                                          resolved.recipe)) {
            return ResolvedGeologicalStackRecipe{};
        }
        resolved.active = true;
    } else {
        const double firstNormalizedWeight =
            static_cast<double>(blendQuantizationStepCount - secondSteps) * inverseBlendQuantizationSteps;
        const double secondNormalizedWeight = static_cast<double>(secondSteps) * inverseBlendQuantizationSteps;
        GeologicalStackRecipe firstComponentRecipe{};
        GeologicalStackRecipe secondComponentRecipe{};
        const bool firstBuilt = engine::terrainArchetypes::detail::buildSingleArchetypeGeologicalStackRecipe(
            firstIdentifier, worldContext, firstComponentRecipe);
        const bool secondBuilt = engine::terrainArchetypes::detail::buildSingleArchetypeGeologicalStackRecipe(
            secondIdentifier, worldContext, secondComponentRecipe);
        if (!firstBuilt && !secondBuilt) {
            return ResolvedGeologicalStackRecipe{};
        }
        resolved.recipe = engine::terrainArchetypes::detail::makeZeroGeologicalStackRecipe();
        double weightedJointSetCount = 0.0;
        if (firstBuilt) {
            engine::terrainArchetypes::detail::accumulateWeightedGeologicalStackRecipe(
                firstComponentRecipe, firstNormalizedWeight, resolved.recipe);
            weightedJointSetCount +=
                firstNormalizedWeight * static_cast<double>(firstComponentRecipe.conjugateJointSetCount);
        }
        if (secondBuilt) {
            engine::terrainArchetypes::detail::accumulateWeightedGeologicalStackRecipe(
                secondComponentRecipe, secondNormalizedWeight, resolved.recipe);
            weightedJointSetCount +=
                secondNormalizedWeight * static_cast<double>(secondComponentRecipe.conjugateJointSetCount);
        }
        resolved.recipe.conjugateJointSetCount =
            static_cast<std::uint32_t>(std::clamp(std::lround(weightedJointSetCount), 0L, 3L));
        resolved.active = true;
    }
    resolved.activeWeight = static_cast<float>(std::clamp(totalLandWeight, 0.0, 1.0));

    const double rawTopOffsetMeters = resolved.recipe.stratigraphicReferenceTopOffsetMeters;
    const double positiveTopOffsetMeters =
        engine::branchlessMath::sanitizeNonNegativeBranchlessDouble(rawTopOffsetMeters);
    const double fineBucketOffsetMeters =
        engine::branchlessMath::maximumBranchlessDouble(32.0, std::round(positiveTopOffsetMeters / 32.0) * 32.0);
    const double coarseBucketOffsetMeters = std::round(positiveTopOffsetMeters / 64.0) * 64.0;
    const double activeBucketOffsetMeters = engine::branchlessMath::selectBranchlessDouble(
        positiveTopOffsetMeters < 128.0, fineBucketOffsetMeters, coarseBucketOffsetMeters);
    resolved.recipe.stratigraphicReferenceTopOffsetMeters =
        engine::branchlessMath::selectBranchlessDouble(positiveTopOffsetMeters > 0.0, activeBucketOffsetMeters, 0.0);

    if (resolved.recipe.columnarCoolingJointWeight > 0.0) {
        resolved.recipe.columnarCoolingJointWeight =
            std::round(std::clamp(resolved.recipe.columnarCoolingJointWeight, 0.0, 1.0) * 4.0) / 4.0;
        resolved.recipe.columnarCoolingCellRadiusMeters =
            std::round(std::max(resolved.recipe.columnarCoolingCellRadiusMeters, 0.0) * 8.0) / 8.0;
        resolved.recipe.columnarCoolingFanTiltStrength =
            std::round(std::clamp(resolved.recipe.columnarCoolingFanTiltStrength, 0.0, 1.0) * 8.0) / 8.0;
        resolved.recipe.columnarStepFractureSpacingMeters =
            std::round(std::max(resolved.recipe.columnarStepFractureSpacingMeters, 0.0) * 4.0) / 4.0;
        resolved.recipe.talusDepositThicknessMeters =
            std::round(std::max(resolved.recipe.talusDepositThicknessMeters, 0.0) * 4.0) / 4.0;
        resolved.recipe.embeddedMegablockWeight =
            std::round(std::clamp(resolved.recipe.embeddedMegablockWeight, 0.0, 1.0) * 8.0) / 8.0;
    }

    return resolved;
}

} // namespace derivean::terrain::sparseSdf::detail
