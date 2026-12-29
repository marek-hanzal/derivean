#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeEvaluation.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricMineralogyAlbedo.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"

#include <algorithm>
#include <glm/common.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {

double evaluateVolumetricTerrainSignedDistanceMeters(const VolumetricTerrainColumnContext& column,
                                                     glm::dvec3 pointChartMeters) noexcept {
    return detail::evaluateVolumetricTerrainLayers(column, pointChartMeters).signedDistanceMeters;
}

VolumetricTerrainMatterSample evaluateVolumetricTerrainMatterPrepared(
    const VolumetricTerrainColumnContext& column, const detail::PreparedVolumetricColumn& prepared,
    glm::dvec3 pointChartMeters, glm::dvec3 outwardUnitNormal,
    const terrainArchetypes::ArchetypeThreeDimensionalColumnCache* archetypeColumnCache,
    bool evaluateSignedDistance) noexcept {
    using namespace surfaceExplorer;

    VolumetricTerrainMatterSample sample{};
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
    const double horizontalSlope = std::hypot(column.macroGradientEast, column.macroGradientSouth);
    const std::uint8_t bedrockClass = detail::resolveBedrockMatterClass(column, layers.bedResistance);
    const glm::vec3 bedrockAlbedo = detail::computeStratifiedBedrockAlbedoRgb(
        column, bedrockClass, layers.bedResistance, layers.stratigraphicBandPhase, horizontalSlope);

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
    sample.mineralogyAlbedoRgb = bedrockAlbedo;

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
    if (detail::isLandArchetypeIdentifier(column.primaryArchetype)) {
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
    if (prepared.stratifiedContinuumTileCount > 0U && !column.overriddenByLiveSurfaceEdit &&
        !column.hasAuthoritativeMoltenSurface && (!column.hasWater || column.consolidatedSeaIce)) {
        detail::applyStratifiedTileMaterialAttribution(prepared.stratifiedContinuumTiles,
                                                       prepared.stratifiedContinuumTileCount,
                                                       prepared.surfaceDirectionUnit, pointChartMeters.y, sample);
        return sample;
    }
    if (column.hasWater && !column.consolidatedSeaIce) {
        return sample;
    }

    const double upwardNormal = std::clamp(outwardUnitNormal.y, -1.0, 1.0);
    const bool aboveSnowRepose = upwardNormal >= volumetricSnowReposeMinimumUpwardNormal;
    const bool inGlacierVolume =
        column.consolidatedSeaIce ||
        (layers.glacierThicknessMeters > 0.05 && pointChartMeters.y >= prepared.solidBedElevationMeters - 0.15) ||
        (column.glacialBlueIceThicknessMeters > 0.05 && column.layerStack.glacialBlueIceFraction > 0.45f &&
         pointChartMeters.y >= prepared.solidBedElevationMeters - 0.15);
    if (inGlacierVolume) {
        const bool snowCappedGlacierTop =
            aboveSnowRepose &&
            (layers.snowLayerThicknessMeters > 0.03 || column.layerStack.snowBlanketFraction > 0.48f) &&
            column.layerStack.glacialBlueIceFraction < 0.55f;
        if (snowCappedGlacierTop) {
            const float blueIceSurfaceTint = static_cast<float>(simulation::math::evaluateSmoothStep(
                0.34, 0.56, static_cast<double>(column.layerStack.glacialBlueIceFraction)));
            sample.primaryMatterClass = volumetricMatterSnowFirn;
            sample.secondaryMatterClass = volumetricMatterGlacialBlueIce;
            sample.secondaryMatterBlend = std::clamp(blueIceSurfaceTint * 0.65f, 0.0f, 0.65f);
            sample.mineralogyAlbedoRgb =
                glm::mix(alpineFineSnowpackAlbedoRgb, compactedGlacialBlueIceAlbedoRgb, blueIceSurfaceTint * 0.45f);
            sample.roughness = alpineFineSnowpackRoughness;
        } else {
            sample.primaryMatterClass = volumetricMatterGlacialBlueIce;
            sample.secondaryMatterClass = volumetricMatterSnowFirn;
            sample.secondaryMatterBlend = 0.25f;
            sample.mineralogyAlbedoRgb = compactedGlacialBlueIceAlbedoRgb;
            sample.roughness = compactedGlacialBlueIceRoughness;
        }
        sample.wetness = 0.0f;
        return sample;
    }
    const bool hasSnowBlanketMaterial =
        (layers.snowLayerThicknessMeters > 0.025 &&
         layers.depthBelowSnowTopMeters <= layers.snowLayerThicknessMeters + 0.14) ||
        (column.snowBlanketThicknessMeters > 0.025 && column.layerStack.snowBlanketFraction > 0.46f &&
         pointChartMeters.y >= prepared.solidBedElevationMeters - 0.20);
    if (hasSnowBlanketMaterial && aboveSnowRepose) {
        sample.primaryMatterClass = volumetricMatterSnowFirn;
        sample.secondaryMatterClass = bedrockClass;
        const float edgeTaper = static_cast<float>(simulation::math::evaluateSmoothStep(
            volumetricSnowReposeMinimumUpwardNormal, volumetricSnowSheddingUpperUpwardNormal, upwardNormal));
        sample.secondaryMatterBlend = std::clamp(1.0f - edgeTaper, 0.0f, 0.45f);
        sample.mineralogyAlbedoRgb = glm::mix(bedrockAlbedo, alpineFineSnowpackAlbedoRgb, 0.65f + 0.35f * edgeTaper);
        sample.roughness = alpineFineSnowpackRoughness;
        sample.wetness = 0.0f;
        return sample;
    }

    const double exposedBedrockShare = std::clamp<double>(column.opticalProperties.exposedBedrockStrata, 0.0, 1.0);
    const double vegetationSlopeRetention = 1.0 - simulation::math::evaluateSmoothStep(0.48, 0.72, horizontalSlope);
    const double vegetationDrive = std::clamp(static_cast<double>(column.layerStack.vegetationCoverFraction) *
                                                  (1.0 - 0.75 * exposedBedrockShare) * vegetationSlopeRetention,
                                              0.0, 1.0);
    if (column.layerStack.vegetationRegime != surfaceVegetationRegimeNone && vegetationDrive > 0.42 &&
        upwardNormal > 0.52 && pointChartMeters.y >= prepared.solidBedElevationMeters - 0.45) {
        const float edgeBlend = static_cast<float>(simulation::math::evaluateSmoothStep(0.42, 0.62, vegetationDrive));
        const glm::vec3 turfAlbedo = detail::resolveSoilMantleAlbedoRgb(column, volumetricMatterOrganicTurfMoss, 0.0);
        sample.primaryMatterClass = volumetricMatterOrganicTurfMoss;
        sample.secondaryMatterClass = bedrockClass;
        sample.secondaryMatterBlend = std::clamp(1.0f - edgeBlend, 0.0f, 0.48f);
        sample.mineralogyAlbedoRgb = glm::mix(bedrockAlbedo, turfAlbedo, 0.55f + 0.45f * edgeBlend);
        sample.roughness = vegetationGroundcoverRoughness;
        return sample;
    }

    const double soilSlopeRetention = 1.0 - simulation::math::evaluateSmoothStep(0.55, 0.85, horizontalSlope);
    const double soilCoverDrive = std::clamp(static_cast<double>(column.layerStack.soilCoverFraction) *
                                                 (1.0 - 0.65 * exposedBedrockShare) * soilSlopeRetention,
                                             0.0, 1.0);
    const bool hasDeepSimulationSoil =
        column.layerStack.soilRegime != surfaceSoilRegimeNone && layers.effectiveSoilThicknessMeters > 0.18;
    const bool hasSurficialSoilCover = column.layerStack.soilRegime != surfaceSoilRegimeNone &&
                                       (soilCoverDrive > 0.42 || (hasDeepSimulationSoil && soilCoverDrive > 0.25));
    if (hasSurficialSoilCover) {
        const double denominatorThickness = std::max(layers.effectiveSoilThicknessMeters, 0.35);
        const double relativeDepth = layers.depthBelowSoilTopMeters / denominatorThickness;
        const bool exposedBedrockFloor = relativeDepth >= 0.80 || upwardNormal < 0.45;
        if (!exposedBedrockFloor) {
            std::uint8_t soilClass = volumetricMatterSoilClayLoam;
            if (column.layerStack.soilRegime == surfaceSoilRegimeAeolianBeachSand ||
                column.processPoint.sandAccumulationPotential > 0.55f) {
                soilClass = volumetricMatterSandAeolian;
            }
            const glm::vec3 mantleAlbedo = detail::resolveSoilMantleAlbedoRgb(column, soilClass, 0.0);
            const float horizontalEdgeBlend =
                hasDeepSimulationSoil
                    ? 1.0f
                    : static_cast<float>(simulation::math::evaluateSmoothStep(0.42, 0.62, soilCoverDrive));
            const glm::vec3 blendedMantleAlbedo =
                glm::mix(bedrockAlbedo, mantleAlbedo, 0.35f + 0.65f * horizontalEdgeBlend);
            sample.primaryMatterClass = soilClass;
            sample.secondaryMatterClass = bedrockClass;
            sample.secondaryMatterBlend =
                std::clamp(std::max(static_cast<float>(relativeDepth * 0.55), 1.0f - horizontalEdgeBlend), 0.0f, 0.65f);
            sample.mineralogyAlbedoRgb = blendedMantleAlbedo;
            sample.roughness = organicHumusSoilRoughness;
            return sample;
        }
    }

    if (layers.talusWeight > 0.42 && upwardNormal > 0.32) {
        sample.primaryMatterClass = volumetricMatterTalusScree;
        sample.secondaryMatterClass = bedrockClass;
        sample.secondaryMatterBlend = static_cast<float>(std::clamp(1.0 - layers.talusWeight, 0.15, 0.65));
        sample.mineralogyAlbedoRgb = glm::mix(bedrockAlbedo * 0.86f, weatheredMaficRegolithAlbedoRgb, 0.25f);
        sample.roughness = 0.89f;
        return sample;
    }

    return sample;
}

VolumetricTerrainMatterSample evaluateVolumetricTerrainMatter(const VolumetricTerrainColumnContext& column,
                                                              glm::dvec3 pointChartMeters,
                                                              glm::dvec3 outwardUnitNormal) noexcept {
    const detail::PreparedVolumetricColumn prepared = detail::prepareVolumetricColumn(column);
    return evaluateVolumetricTerrainMatterPrepared(column, prepared, pointChartMeters, outwardUnitNormal);
}

} // namespace derivean::engine::surfaceVolumetricTerrain
