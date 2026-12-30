#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeEvaluation.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricMineralogyAlbedo.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"

#include <algorithm>

namespace derivean::engine::surfaceVolumetricTerrain {

double evaluateVolumetricTerrainSignedDistanceMeters(
    const VolumetricTerrainColumnContext& column, glm::dvec3 pointChartMeters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState) noexcept {
    if (column.hasGeologicalStackRecipe && column.geologicalStackRecipeWeight > 1.0e-5f &&
        !column.overriddenByLiveSurfaceEdit && !column.hasAuthoritativeMoltenSurface) {
        const terrainArchetypes::OwnedGeologicalColumnStack preparedStack =
            prepareVolumetricGeologicalColumnStack(column, stratigraphyState);
        const detail::PreparedVolumetricColumn prepared =
            detail::prepareVolumetricColumn(column, &preparedStack.columnStack);
        return detail::evaluatePreparedVolumetricSignedDistanceMeters(column, prepared, pointChartMeters);
    }
    return detail::evaluateVolumetricTerrainLayers(column, pointChartMeters).signedDistanceMeters;
}

VolumetricTerrainMatterSample evaluateVolumetricTerrainMatterPrepared(
    const VolumetricTerrainColumnContext& column, const detail::PreparedVolumetricColumn& prepared,
    glm::dvec3 pointChartMeters, glm::dvec3 outwardUnitNormal,
    const terrainArchetypes::ArchetypeThreeDimensionalColumnCache* archetypeColumnCache, bool evaluateSignedDistance,
    detail::VolumetricBrickGeologicalStackCache* brickStackCache,
    const terrainArchetypes::detail::PreparedColumnVolumeStackInvariants* columnInvariants,
    std::size_t precomputedColumnSlot) noexcept {
    VolumetricTerrainMatterSample sample{};
    if (!column.overriddenByLiveSurfaceEdit && !column.hasAuthoritativeMoltenSurface &&
        column.moltenSuppressionWeight >= 0.5 && prepared.geologicalColumnStack != nullptr &&
        prepared.geologicalStackRecipe != nullptr && prepared.geologicalStackWeight > 1.0e-5) {
        if (prepared.geologicalStackWeight < 0.999 && detail::isLandArchetypeIdentifier(column.primaryArchetype) &&
            !column.isArchetypeFallbackGrey) {
            detail::applyLandArchetypeSurfaceMatter(column, prepared.planetFixedSurfaceMeters,
                                                    prepared.surfaceDirectionUnit, prepared.solidBedElevationMeters,
                                                    pointChartMeters, outwardUnitNormal, sample, archetypeColumnCache);
        }
        detail::applyVolumetricGeologicalStackSurfaceMatter(
            column, prepared.planetFixedSurfaceMeters, prepared.surfaceDirectionUnit, prepared.solidBedElevationMeters,
            prepared.macroGradientEast, prepared.macroGradientSouth, prepared.cosineSlope, pointChartMeters,
            outwardUnitNormal, *prepared.geologicalColumnStack, *prepared.geologicalStackRecipe,
            prepared.geologicalStackWeight, sample, brickStackCache, columnInvariants, precomputedColumnSlot);
        if (prepared.stratifiedContinuumTileCount > 0U && (!column.hasWater || column.consolidatedSeaIce)) {
            detail::applyStratifiedTileMaterialAttribution(prepared.stratifiedContinuumTiles,
                                                           prepared.stratifiedContinuumTileCount,
                                                           prepared.surfaceDirectionUnit, pointChartMeters.y, sample);
        }
        return sample;
    }
    if (!evaluateSignedDistance && !column.overriddenByLiveSurfaceEdit &&
        detail::isLandArchetypeIdentifier(column.primaryArchetype) && !column.isArchetypeFallbackGrey &&
        !column.hasAuthoritativeMoltenSurface && column.moltenSuppressionWeight >= 0.5) {
        detail::applyLandArchetypeSurfaceMatter(column, prepared.planetFixedSurfaceMeters,
                                                prepared.surfaceDirectionUnit, prepared.solidBedElevationMeters,
                                                pointChartMeters, outwardUnitNormal, sample, archetypeColumnCache);
        if (prepared.stratifiedContinuumTileCount > 0U && (!column.hasWater || column.consolidatedSeaIce)) {
            detail::applyStratifiedTileMaterialAttribution(prepared.stratifiedContinuumTiles,
                                                           prepared.stratifiedContinuumTileCount,
                                                           prepared.surfaceDirectionUnit, pointChartMeters.y, sample);
        }
        return sample;
    }

    const detail::VolumetricTerrainLayerBreakdown layers =
        detail::evaluatePreparedVolumetricLayers(prepared, pointChartMeters, true);
    const std::uint8_t bedrockClass = detail::resolveBedrockMatterClass(column, layers.bedResistance);
    sample.signedDistanceMeters = layers.signedDistanceMeters;
    sample.stratigraphicBandPhase = static_cast<float>(layers.stratigraphicBandPhase);
    sample.surfaceTemperatureKelvin = column.surfaceTemperatureKelvin;
    const float submergedWetnessRetention =
        column.hasWater
            ? static_cast<float>(1.0 - simulation::math::evaluateSmoothStep(
                                           0.15, 0.35, column.waterSurfaceElevationMeters - pointChartMeters.y))
            : 1.0f;
    sample.wetness = column.opticalProperties.wetness * submergedWetnessRetention;
    sample.roughness = detail::resolveBedrockRoughness(bedrockClass, column.opticalProperties.roughness);
    sample.primaryMatterClass = bedrockClass;
    sample.secondaryMatterClass = bedrockClass;
    sample.mineralogyAlbedoRgb = column.matteAlbedoRgb;

    if (column.overriddenByLiveSurfaceEdit) {
        const bool retainedCryosphereSurface =
            column.consolidatedSeaIce && column.opticalProperties.snowIceCover >= volumetricConsolidatedSeaIceThreshold;
        sample.primaryMatterClass = retainedCryosphereSurface ? volumetricMatterSnowFirn : bedrockClass;
        sample.secondaryMatterClass = retainedCryosphereSurface ? volumetricMatterGlacialBlueIce : bedrockClass;
        sample.secondaryMatterBlend = 0.0f;
        sample.mineralogyAlbedoRgb = column.matteAlbedoRgb;
        sample.roughness = column.opticalProperties.roughness;
        sample.wetness = 0.0f;
        sample.authoritativeMoltenPlate = false;
        return sample;
    }
    if (column.isArchetypeFallbackGrey || column.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::Fallback) {
        sample.primaryMatterClass = sample.secondaryMatterClass = volumetricMatterIgneousGranite;
        sample.secondaryMatterBlend = sample.wetness = 0.0f;
        sample.mineralogyAlbedoRgb = terrainArchetypes::fallbackLinearAlbedoRgb;
        sample.roughness = terrainArchetypes::fallbackSurfaceRoughness;
        sample.surfaceTemperatureKelvin = column.archetypeTemperatureKelvin;
        sample.authoritativeMoltenPlate = false;
        if (prepared.stratifiedContinuumTileCount > 0U && (!column.hasWater || column.consolidatedSeaIce)) {
            detail::applyStratifiedTileMaterialAttribution(prepared.stratifiedContinuumTiles,
                                                           prepared.stratifiedContinuumTileCount,
                                                           prepared.surfaceDirectionUnit, pointChartMeters.y, sample);
        }
        return sample;
    }
    if (column.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean ||
        column.hasAuthoritativeMoltenSurface || column.moltenSuppressionWeight < 0.5) {
        sample.primaryMatterClass = volumetricMatterMoltenSilicateCrust;
        sample.secondaryMatterClass = volumetricMatterMaficCrystalline;
        sample.secondaryMatterBlend = std::clamp(1.0f - column.archetypeMoltenCrustWeight, 0.0f, 1.0f);
        sample.mineralogyAlbedoRgb = column.archetypeLinearAlbedoRgb;
        sample.roughness = column.archetypeRoughness;
        sample.wetness = 0.0f;
        sample.surfaceTemperatureKelvin = column.archetypeTemperatureKelvin;
        sample.authoritativeMoltenPlate = true;
        return sample;
    }
    if (column.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean) {
        sample.primaryMatterClass = volumetricMatterMaficCrystalline;
        sample.secondaryMatterClass = volumetricMatterCarbonateLimestone;
        sample.secondaryMatterBlend = 0.0f;
        sample.mineralogyAlbedoRgb = column.archetypeLinearAlbedoRgb;
        sample.roughness = column.archetypeRoughness;
        sample.wetness = column.archetypeWetnessFraction;
        sample.surfaceTemperatureKelvin = column.archetypeTemperatureKelvin;
        sample.authoritativeMoltenPlate = false;
        return sample;
    }

    detail::applyLandArchetypeSurfaceMatter(column, prepared.planetFixedSurfaceMeters, prepared.surfaceDirectionUnit,
                                            prepared.solidBedElevationMeters, pointChartMeters, outwardUnitNormal,
                                            sample, archetypeColumnCache);
    if (prepared.stratifiedContinuumTileCount > 0U && (!column.hasWater || column.consolidatedSeaIce)) {
        detail::applyStratifiedTileMaterialAttribution(prepared.stratifiedContinuumTiles,
                                                       prepared.stratifiedContinuumTileCount,
                                                       prepared.surfaceDirectionUnit, pointChartMeters.y, sample);
    }
    return sample;
}

VolumetricTerrainMatterSample evaluateVolumetricTerrainMatter(
    const VolumetricTerrainColumnContext& column, glm::dvec3 pointChartMeters, glm::dvec3 outwardUnitNormal,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState) noexcept {
    if (column.hasGeologicalStackRecipe && column.geologicalStackRecipeWeight > 1.0e-5f) {
        const terrainArchetypes::OwnedGeologicalColumnStack preparedStack =
            prepareVolumetricGeologicalColumnStack(column, stratigraphyState);
        const detail::PreparedVolumetricColumn prepared =
            detail::prepareVolumetricColumn(column, &preparedStack.columnStack);
        return evaluateVolumetricTerrainMatterPrepared(column, prepared, pointChartMeters, outwardUnitNormal);
    }
    const detail::PreparedVolumetricColumn prepared = detail::prepareVolumetricColumn(column);
    return evaluateVolumetricTerrainMatterPrepared(column, prepared, pointChartMeters, outwardUnitNormal);
}

} // namespace derivean::engine::surfaceVolumetricTerrain
