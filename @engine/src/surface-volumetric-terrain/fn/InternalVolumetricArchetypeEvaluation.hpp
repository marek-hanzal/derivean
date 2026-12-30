#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeMatter.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainMatterSample.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/InternalGeologicalStackRecipeBlend.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedBolideTileCraterList.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

[[nodiscard]] constexpr bool isLandArchetypeIdentifier(terrainArchetypes::ArchetypeIdentifier identifier) noexcept {
    return identifier != terrainArchetypes::ArchetypeIdentifier::Fallback &&
           identifier != terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean &&
           identifier != terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean;
}

// Evaluates Layer 1 (Regional) + Layer 2 (VolumeChannel) of the terrain-archetypes hierarchy directly from a raw SCVT
// WorldArchetypeContext. For pure 3D VolumeStack land columns, evaluates the analytical macro corner elevation ONCE
// (eliminating the former double anchor evaluation of evaluateLocalFeatureArchetype + land corner sample).
inline void applyAuthoritativeArchetypeToVolumetricColumn(
    const terrainArchetypes::WorldArchetypeContext& archetypeContext, double sculptingLevelOfDetailWeight,
    VolumetricTerrainColumnContext& contextInOut,
    const terrainArchetypes::PreparedBolideTileCraterList* preparedBolideCraters = nullptr) noexcept {
    constexpr terrainArchetypes::ArchetypeDebugSettings volumeOnlyDebugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    static_cast<void>(sculptingLevelOfDetailWeight);
    const terrainArchetypes::RegionalArchetypeWeights regionalWeights =
        terrainArchetypes::evaluateRegionalArchetype(archetypeContext, volumeOnlyDebugSettings, false);

    contextInOut.primaryArchetype = regionalWeights.primaryIdentifier;
    contextInOut.isArchetypeFallbackGrey =
        regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::Fallback;
    contextInOut.archetypeWorldContext = archetypeContext;
    contextInOut.archetypeRegionalWeights = regionalWeights;
    contextInOut.archetypePrimaryMatterClass = 0U;
    contextInOut.archetypeSecondaryMatterClass = 0U;
    contextInOut.archetypeSecondaryMatterBlend = 0.0f;
    contextInOut.archetypeStratigraphicBandPhase = 0.5f;
    contextInOut.archetypeThreeDimensionalDetailAmplitudeMeters = 0.0f;
    const terrainArchetypes::ResolvedGeologicalStackRecipe resolvedStackRecipe =
        terrainArchetypes::resolveArchetypeGeologicalStackRecipe(regionalWeights.primaryIdentifier, archetypeContext,
                                                                 regionalWeights);
    contextInOut.hasGeologicalStackRecipe = resolvedStackRecipe.active;
    contextInOut.geologicalStackRecipeWeight = resolvedStackRecipe.activeWeight;
    contextInOut.geologicalStackRecipe = resolvedStackRecipe.recipe;
    contextInOut.geologicalColumnMacroCoupling = {};

    if (contextInOut.isArchetypeFallbackGrey) {
        contextInOut.archetypeLinearAlbedoRgb = contextInOut.matteAlbedoRgb =
            terrainArchetypes::fallbackLinearAlbedoRgb;
        contextInOut.archetypeRoughness = contextInOut.opticalProperties.roughness =
            terrainArchetypes::fallbackSurfaceRoughness;
        contextInOut.archetypeTemperatureKelvin = contextInOut.surfaceTemperatureKelvin;
        contextInOut.archetypeMoltenCrustWeight = 0.0f;
        contextInOut.archetypeWetnessFraction = contextInOut.opticalProperties.wetness = 0.0f;
        contextInOut.opticalProperties.snowIceCover = 0.0f;
        contextInOut.solidBedElevationMeters = archetypeContext.solidSeabedElevationMeters;
        return;
    }

    // Fast single-evaluation anchor path for pure 3D VolumeStack land columns (cuts 49-anchor eval cost in half).
    if (resolvedStackRecipe.active && resolvedStackRecipe.activeWeight >= 0.999f && !archetypeContext.hasWater &&
        isLandArchetypeIdentifier(regionalWeights.primaryIdentifier)) {
        terrainArchetypes::ArchetypeCachedPointSample anchorCachedPoint{};
        const terrainArchetypes::ArchetypeLandCornerElevationSample cornerSample =
            terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
                archetypeContext.unitDirection, archetypeContext, regionalWeights, 1.0,
                contextInOut.voxelFilterWidthMeters, &anchorCachedPoint, preparedBolideCraters, nullptr, false);
        contextInOut.solidBedElevationMeters =
            cornerSample.valid ? cornerSample.solidBedElevationMeters : archetypeContext.solidSeabedElevationMeters;
        contextInOut.archetypeThreeDimensionalDetailAmplitudeMeters =
            cornerSample.valid ? std::max(0.0f, cornerSample.threeDimensionalDetailAmplitudeMeters) : 0.0f;
        if (archetypeContext.hasGeologicalStackRecipeOverride) {
            contextInOut.geologicalColumnMacroCoupling.localMacroReliefMeters =
                contextInOut.solidBedElevationMeters - archetypeContext.elevationMeters;
        } else {
            contextInOut.geologicalColumnMacroCoupling =
                terrainArchetypes::detail::extractGeologicalColumnMacroCoupling(
                    anchorCachedPoint, contextInOut.solidBedElevationMeters, archetypeContext.elevationMeters);
        }
        const glm::vec3 baseLithologyAlbedo = terrainArchetypes::detail::evaluateDataDrivenLithologyAlbedoRgb(
            archetypeContext.basaltFraction, archetypeContext.felsicFraction, archetypeContext.carbonateFraction,
            archetypeContext.biogenicCarbonateFraction);
        contextInOut.archetypeLinearAlbedoRgb = contextInOut.matteAlbedoRgb = baseLithologyAlbedo;
        contextInOut.archetypeRoughness = contextInOut.opticalProperties.roughness = 0.78f;
        contextInOut.archetypeTemperatureKelvin = contextInOut.surfaceTemperatureKelvin;
        contextInOut.archetypeMoltenCrustWeight = 0.0f;
        contextInOut.archetypeWetnessFraction = contextInOut.opticalProperties.wetness = 0.0f;
        contextInOut.opticalProperties.snowIceCover = 0.0f;
        return;
    }

    const terrainArchetypes::ArchetypeLodContext volumetricLodContext{
        .lodLevel =
            contextInOut.voxelFilterWidthMeters <= 0.5 ? 0U : (contextInOut.voxelFilterWidthMeters <= 1.0 ? 1U : 2U),
        .tileEdgeMeters = contextInOut.voxelFilterWidthMeters * 64.0,
        .distanceToObserverMeters = 0.0,
        .horizontalFilterWidthMeters = contextInOut.voxelFilterWidthMeters,
        .metersPerPixel = 0.05,
    };
    const terrainArchetypes::LocalFeatureArchetypeResult localFeature =
        terrainArchetypes::evaluateLocalFeatureArchetype(archetypeContext.worldPositionMeters, archetypeContext,
                                                         regionalWeights, volumetricLodContext,
                                                         volumeOnlyDebugSettings);

    if (contextInOut.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean) {
        const float bulkTemperatureKelvin = localFeature.fluid.hasFluid
                                                ? localFeature.fluid.fluidTemperatureKelvin
                                                : static_cast<float>(archetypeContext.surfaceTemperatureKelvin);
        contextInOut.archetypeLinearAlbedoRgb = contextInOut.matteAlbedoRgb = localFeature.volume.linearAlbedoRgb;
        contextInOut.archetypeRoughness = contextInOut.opticalProperties.roughness = localFeature.volume.roughness;
        contextInOut.archetypeTemperatureKelvin = bulkTemperatureKelvin;
        contextInOut.surfaceTemperatureKelvin = localFeature.volume.temperatureKelvin;
        contextInOut.archetypeMoltenCrustWeight = localFeature.volume.moltenCrustWeight;
        contextInOut.archetypeWetnessFraction = contextInOut.opticalProperties.wetness = 0.0f;
        contextInOut.hasAuthoritativeMoltenSurface = true;
        contextInOut.moltenSuppressionWeight = 0.0;
        contextInOut.solidBedElevationMeters =
            archetypeContext.solidSeabedElevationMeters - localFeature.volume.signedDistanceMeters;
        return;
    }

    if (contextInOut.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean) {
        contextInOut.archetypeLinearAlbedoRgb = localFeature.volume.linearAlbedoRgb;
        contextInOut.archetypeRoughness = localFeature.volume.roughness;
        contextInOut.archetypeTemperatureKelvin = localFeature.volume.temperatureKelvin;
        contextInOut.archetypeMoltenCrustWeight = 0.0f;
        contextInOut.archetypeWetnessFraction = localFeature.volume.wetnessFraction;
        if (archetypeContext.hasWater && !contextInOut.consolidatedSeaIce) {
            contextInOut.solidBedElevationMeters = clampVolumetricSubmergedBedElevationMeters(
                archetypeContext.solidSeabedElevationMeters, archetypeContext.waterSurfaceReferenceElevationMeters);
            contextInOut.matteAlbedoRgb = localFeature.volume.linearAlbedoRgb;
            contextInOut.opticalProperties.roughness = localFeature.volume.roughness;
            contextInOut.opticalProperties.wetness = localFeature.volume.wetnessFraction;
            contextInOut.opticalProperties.snowIceCover = 0.0f;
        }
        return;
    }

    contextInOut.solidBedElevationMeters =
        archetypeContext.solidSeabedElevationMeters - localFeature.volume.signedDistanceMeters;
    contextInOut.geologicalColumnMacroCoupling.localMacroReliefMeters =
        contextInOut.solidBedElevationMeters - archetypeContext.elevationMeters;
    if (resolvedStackRecipe.active && !archetypeContext.hasGeologicalStackRecipeOverride &&
        (regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::BolideImpactField ||
         regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::GlacialCryosphereTrough ||
         regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::CarbonateCascadeTerrace ||
         regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::HumusCanopyFloor)) {
        terrainArchetypes::ArchetypeCachedPointSample anchorCachedPoint{};
        (void)terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
            archetypeContext.unitDirection, archetypeContext, regionalWeights, 1.0, contextInOut.voxelFilterWidthMeters,
            &anchorCachedPoint, preparedBolideCraters, nullptr, false);
        contextInOut.geologicalColumnMacroCoupling = terrainArchetypes::detail::extractGeologicalColumnMacroCoupling(
            anchorCachedPoint, contextInOut.solidBedElevationMeters, archetypeContext.elevationMeters);
    }
    contextInOut.archetypeLinearAlbedoRgb = contextInOut.matteAlbedoRgb = localFeature.volume.linearAlbedoRgb;
    contextInOut.archetypeRoughness = contextInOut.opticalProperties.roughness = localFeature.volume.roughness;
    contextInOut.archetypeTemperatureKelvin = contextInOut.surfaceTemperatureKelvin =
        localFeature.volume.temperatureKelvin;
    contextInOut.archetypeMoltenCrustWeight = 0.0f;
    contextInOut.archetypeWetnessFraction = contextInOut.opticalProperties.wetness =
        localFeature.volume.wetnessFraction;
    contextInOut.opticalProperties.snowIceCover = localFeature.volume.snowIceCoverFraction;
    contextInOut.archetypePrimaryMatterClass = localFeature.volume.primaryMatterClass;
    contextInOut.archetypeSecondaryMatterClass = localFeature.volume.secondaryMatterClass;
    contextInOut.archetypeSecondaryMatterBlend = localFeature.volume.secondaryMatterBlend;
    contextInOut.archetypeStratigraphicBandPhase = localFeature.volume.stratigraphicBandPhase;
    contextInOut.archetypeThreeDimensionalDetailAmplitudeMeters =
        std::max(0.0f, localFeature.volume.threeDimensionalDetailAmplitudeMeters);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
