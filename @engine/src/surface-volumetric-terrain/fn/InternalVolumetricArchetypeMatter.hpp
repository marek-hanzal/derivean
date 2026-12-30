#pragma once

#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainMatterSample.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/InternalGeologicalStackRecipeBlend.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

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
    outputInOut.archetypeSecondaryMatterBlend =
        blendFloat(&VolumetricTerrainColumnContext::archetypeSecondaryMatterBlend);
    outputInOut.archetypeStratigraphicBandPhase =
        blendFloat(&VolumetricTerrainColumnContext::archetypeStratigraphicBandPhase);
    outputInOut.archetypeThreeDimensionalDetailAmplitudeMeters =
        std::max({corners[0U]->archetypeThreeDimensionalDetailAmplitudeMeters,
                  corners[1U]->archetypeThreeDimensionalDetailAmplitudeMeters,
                  corners[2U]->archetypeThreeDimensionalDetailAmplitudeMeters,
                  corners[3U]->archetypeThreeDimensionalDetailAmplitudeMeters});
    outputInOut.geologicalStackRecipeWeight = blendFloat(&VolumetricTerrainColumnContext::geologicalStackRecipeWeight);
    outputInOut.hasGeologicalStackRecipe = outputInOut.geologicalStackRecipeWeight > 1.0e-5f;
    if (outputInOut.hasGeologicalStackRecipe) {
        const std::array<const terrainArchetypes::GeologicalStackRecipe*, 4U> cornerRecipes{
            corners[0U]->hasGeologicalStackRecipe ? &corners[0U]->geologicalStackRecipe : nullptr,
            corners[1U]->hasGeologicalStackRecipe ? &corners[1U]->geologicalStackRecipe : nullptr,
            corners[2U]->hasGeologicalStackRecipe ? &corners[2U]->geologicalStackRecipe : nullptr,
            corners[3U]->hasGeologicalStackRecipe ? &corners[3U]->geologicalStackRecipe : nullptr,
        };
        const std::array<double, 4U> recipeWeights{
            weights[0U] * static_cast<double>(corners[0U]->geologicalStackRecipeWeight),
            weights[1U] * static_cast<double>(corners[1U]->geologicalStackRecipeWeight),
            weights[2U] * static_cast<double>(corners[2U]->geologicalStackRecipeWeight),
            weights[3U] * static_cast<double>(corners[3U]->geologicalStackRecipeWeight),
        };
        outputInOut.geologicalStackRecipe = terrainArchetypes::detail::blendWeightedGeologicalStackRecipes(
            cornerRecipes, recipeWeights, dominant.geologicalStackRecipe);
    } else {
        outputInOut.geologicalStackRecipe = dominant.geologicalStackRecipe;
    }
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
