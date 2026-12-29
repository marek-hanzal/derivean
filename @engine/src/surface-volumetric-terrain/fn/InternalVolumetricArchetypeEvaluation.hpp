#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainMatterSample.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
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
// WorldArchetypeContext without allocating micro-clutter vectors or routing through legacy SurfaceMaterialSample
// stacks.
inline void applyAuthoritativeArchetypeToVolumetricColumn(
    const terrainArchetypes::WorldArchetypeContext& archetypeContext, double sculptingLevelOfDetailWeight,
    VolumetricTerrainColumnContext& contextInOut) noexcept {
    constexpr terrainArchetypes::ArchetypeDebugSettings volumeOnlyDebugSettings{
        .enableMicroLayer = false,
        .enableInstanceChannel = false,
    };
    static_cast<void>(sculptingLevelOfDetailWeight);
    const terrainArchetypes::ArchetypeLodContext volumetricLodContext{
        .lodLevel =
            contextInOut.voxelFilterWidthMeters <= 0.5 ? 0U : (contextInOut.voxelFilterWidthMeters <= 1.0 ? 1U : 2U),
        .tileEdgeMeters = contextInOut.voxelFilterWidthMeters * 64.0,
        .distanceToObserverMeters = 0.0,
        .horizontalFilterWidthMeters = contextInOut.voxelFilterWidthMeters,
        .metersPerPixel = 0.05,
    };
    const terrainArchetypes::RegionalArchetypeWeights regionalWeights =
        terrainArchetypes::evaluateRegionalArchetype(archetypeContext, volumeOnlyDebugSettings, false);
    const terrainArchetypes::LocalFeatureArchetypeResult localFeature =
        terrainArchetypes::evaluateLocalFeatureArchetype(archetypeContext.worldPositionMeters, archetypeContext,
                                                         regionalWeights, volumetricLodContext,
                                                         volumeOnlyDebugSettings);

    contextInOut.primaryArchetype = regionalWeights.primaryIdentifier;
    contextInOut.isArchetypeFallbackGrey =
        regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::Fallback;
    contextInOut.archetypeWorldContext = archetypeContext;
    contextInOut.archetypeRegionalWeights = regionalWeights;
    contextInOut.archetypeSnowIceCoverFraction = 0.0f;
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
        // LiquidWaterOcean: VolumeChannel emits the solid seabed so TileFluidRenderer renders liquid ocean above; keep
        // consolidated sea-ice freeboard intact for polar live-overlay parity.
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

    // Regional land archetype branch: wavelength-Nyquist macro relief plus true 3D Dual Contouring amplitude envelope.
    contextInOut.solidBedElevationMeters =
        archetypeContext.solidSeabedElevationMeters - localFeature.volume.signedDistanceMeters;
    contextInOut.geologicalColumnMacroCoupling.localMacroReliefMeters =
        contextInOut.solidBedElevationMeters - archetypeContext.elevationMeters;
    if (resolvedStackRecipe.active &&
        (regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::BolideImpactField ||
         regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::GlacialCryosphereTrough ||
         regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::CarbonateCascadeTerrace ||
         regionalWeights.primaryIdentifier == terrainArchetypes::ArchetypeIdentifier::HumusCanopyFloor)) {
        terrainArchetypes::ArchetypeCachedPointSample anchorCachedPoint{};
        (void)terrainArchetypes::evaluateArchetypeLandCornerElevationSample(
            archetypeContext.unitDirection, archetypeContext, regionalWeights, 1.0, contextInOut.voxelFilterWidthMeters,
            &anchorCachedPoint, nullptr, nullptr, false);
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
    contextInOut.archetypeSnowIceCoverFraction = contextInOut.opticalProperties.snowIceCover =
        localFeature.volume.snowIceCoverFraction;
    contextInOut.archetypePrimaryMatterClass = localFeature.volume.primaryMatterClass;
    contextInOut.archetypeSecondaryMatterClass = localFeature.volume.secondaryMatterClass;
    contextInOut.archetypeSecondaryMatterBlend = localFeature.volume.secondaryMatterBlend;
    contextInOut.archetypeStratigraphicBandPhase = localFeature.volume.stratigraphicBandPhase;
    contextInOut.archetypeThreeDimensionalDetailAmplitudeMeters =
        std::max(0.0f, localFeature.volume.threeDimensionalDetailAmplitudeMeters);
}

inline void blendInterpolatedColumnArchetypeFields(const std::array<const VolumetricTerrainColumnContext*, 4U>& corners,
                                                   const std::array<double, 4U>& weights,
                                                   const VolumetricTerrainColumnContext& dominant,
                                                   VolumetricTerrainColumnContext& outputInOut) noexcept {
    const auto blendFloat = [&](auto memberPointer) noexcept -> float {
        return static_cast<float>(weights[0U] * static_cast<double>(corners[0U]->*memberPointer) +
                                  weights[1U] * static_cast<double>(corners[1U]->*memberPointer) +
                                  weights[2U] * static_cast<double>(corners[2U]->*memberPointer) +
                                  weights[3U] * static_cast<double>(corners[3U]->*memberPointer));
    };
    outputInOut.primaryArchetype = dominant.primaryArchetype;
    outputInOut.isArchetypeFallbackGrey = dominant.isArchetypeFallbackGrey;
    outputInOut.archetypeLinearAlbedoRgb =
        outputInOut.isArchetypeFallbackGrey
            ? terrainArchetypes::fallbackLinearAlbedoRgb
            : static_cast<float>(weights[0U]) * corners[0U]->archetypeLinearAlbedoRgb +
                  static_cast<float>(weights[1U]) * corners[1U]->archetypeLinearAlbedoRgb +
                  static_cast<float>(weights[2U]) * corners[2U]->archetypeLinearAlbedoRgb +
                  static_cast<float>(weights[3U]) * corners[3U]->archetypeLinearAlbedoRgb;
    outputInOut.archetypeRoughness = outputInOut.isArchetypeFallbackGrey
                                         ? terrainArchetypes::fallbackSurfaceRoughness
                                         : blendFloat(&VolumetricTerrainColumnContext::archetypeRoughness);
    outputInOut.archetypeTemperatureKelvin = blendFloat(&VolumetricTerrainColumnContext::archetypeTemperatureKelvin);
    outputInOut.archetypeMoltenCrustWeight = blendFloat(&VolumetricTerrainColumnContext::archetypeMoltenCrustWeight);
    outputInOut.archetypeWetnessFraction = blendFloat(&VolumetricTerrainColumnContext::archetypeWetnessFraction);
    outputInOut.archetypeSnowIceCoverFraction =
        blendFloat(&VolumetricTerrainColumnContext::archetypeSnowIceCoverFraction);
    outputInOut.archetypeSecondaryMatterBlend =
        blendFloat(&VolumetricTerrainColumnContext::archetypeSecondaryMatterBlend);
    outputInOut.archetypeStratigraphicBandPhase =
        blendFloat(&VolumetricTerrainColumnContext::archetypeStratigraphicBandPhase);
    outputInOut.archetypeThreeDimensionalDetailAmplitudeMeters =
        std::max({corners[0U]->archetypeThreeDimensionalDetailAmplitudeMeters,
                  corners[1U]->archetypeThreeDimensionalDetailAmplitudeMeters,
                  corners[2U]->archetypeThreeDimensionalDetailAmplitudeMeters,
                  corners[3U]->archetypeThreeDimensionalDetailAmplitudeMeters});
    outputInOut.hasGeologicalStackRecipe = dominant.hasGeologicalStackRecipe;
    outputInOut.geologicalStackRecipe = dominant.geologicalStackRecipe;
    outputInOut.geologicalStackRecipeWeight = blendFloat(&VolumetricTerrainColumnContext::geologicalStackRecipeWeight);
    outputInOut.geologicalColumnMacroCoupling = terrainArchetypes::detail::blendGeologicalColumnMacroCouplings(
        {corners[0U]->geologicalColumnMacroCoupling, corners[1U]->geologicalColumnMacroCoupling,
         corners[2U]->geologicalColumnMacroCoupling, corners[3U]->geologicalColumnMacroCoupling},
        weights);
}

inline void applyLandArchetypeSurfaceMatter(
    const VolumetricTerrainColumnContext& column, const glm::dvec3& planetFixedSurfaceMeters,
    const glm::dvec3& surfaceDirectionUnit, double macroSurfaceElevationMeters, glm::dvec3 pointChartMeters,
    glm::dvec3 outwardUnitNormal, VolumetricTerrainMatterSample& sampleInOut,
    const terrainArchetypes::ArchetypeThreeDimensionalColumnCache* archetypeColumnCache = nullptr) noexcept {
    const glm::dvec3 queryWorld = planetFixedSurfaceMeters + surfaceDirectionUnit * pointChartMeters.y;
    const glm::dvec3 worldNormalCandidate = outwardUnitNormal.x * column.chartEastUnit +
                                            outwardUnitNormal.y * surfaceDirectionUnit +
                                            outwardUnitNormal.z * column.chartSouthUnit;
    const double worldNormalLength = glm::length(worldNormalCandidate);
    const glm::dvec3 worldNormalUnit = (std::isfinite(worldNormalLength) && worldNormalLength > 1.0e-9)
                                           ? (worldNormalCandidate / worldNormalLength)
                                           : surfaceDirectionUnit;
    const double upwardNormalCosine = std::clamp(outwardUnitNormal.y, -1.0, 1.0);
    const terrainArchetypes::ArchetypeThreeDimensionalDetailSample detailSample =
        terrainArchetypes::evaluateArchetypeThreeDimensionalSurfaceMatterCached(
            core::Vector3Double{queryWorld.x, queryWorld.y, queryWorld.z}, pointChartMeters.y,
            macroSurfaceElevationMeters, core::Vector3Double{worldNormalUnit.x, worldNormalUnit.y, worldNormalUnit.z},
            upwardNormalCosine, column.archetypeWorldContext, column.archetypeRegionalWeights,
            column.voxelFilterWidthMeters, archetypeColumnCache);

    sampleInOut.surfaceTemperatureKelvin = column.archetypeTemperatureKelvin;
    sampleInOut.authoritativeMoltenPlate = false;
    if (detailSample.hasMaterialOverride) {
        sampleInOut.mineralogyAlbedoRgb = detailSample.linearAlbedoRgb;
        sampleInOut.roughness = detailSample.roughness;
        sampleInOut.wetness = detailSample.wetnessFraction;
        sampleInOut.primaryMatterClass = detailSample.primaryMatterClass;
        sampleInOut.secondaryMatterClass = detailSample.secondaryMatterClass;
        sampleInOut.secondaryMatterBlend = detailSample.secondaryMatterBlend;
        sampleInOut.stratigraphicBandPhase = detailSample.stratigraphicBandPhase;
    } else {
        sampleInOut.mineralogyAlbedoRgb = column.archetypeLinearAlbedoRgb;
        sampleInOut.roughness = column.archetypeRoughness;
        sampleInOut.wetness = column.archetypeWetnessFraction;
        sampleInOut.primaryMatterClass = column.archetypePrimaryMatterClass;
        sampleInOut.secondaryMatterClass = column.archetypeSecondaryMatterClass;
        sampleInOut.secondaryMatterBlend = column.archetypeSecondaryMatterBlend;
        sampleInOut.stratigraphicBandPhase = column.archetypeStratigraphicBandPhase;
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
