#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricMineralogyAlbedo.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"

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
    const detail::StratigraphicWaveTable* strataTable) noexcept {
    using namespace surfaceExplorer;
    const detail::VolumetricTerrainLayerBreakdown layers =
        detail::evaluatePreparedVolumetricLayers(prepared, pointChartMeters, true, strataTable);
    const std::uint8_t bedrockClass = detail::resolveBedrockMatterClass(column, layers.bedResistance);
    const glm::vec3 bedrockAlbedo = detail::computeStratifiedBedrockAlbedoRgb(
        column, bedrockClass, layers.bedResistance, layers.stratigraphicBandPhase, layers.fractureCarveWeight);

    VolumetricTerrainMatterSample sample{};
    sample.signedDistanceMeters = layers.signedDistanceMeters;
    sample.stratigraphicBandPhase = static_cast<float>(layers.stratigraphicBandPhase);
    sample.surfaceTemperatureKelvin = column.surfaceTemperatureKelvin;
    sample.wetness = column.opticalProperties.wetness;
    sample.roughness = detail::resolveBedrockRoughness(bedrockClass, column.opticalProperties.roughness);
    sample.primaryMatterClass = bedrockClass;
    sample.secondaryMatterClass = bedrockClass;
    sample.mineralogyAlbedoRgb = bedrockAlbedo;

    if (column.hasAuthoritativeMoltenSurface || column.moltenSuppressionWeight < 0.5) {
        sample.primaryMatterClass = volumetricMatterMoltenVolcanicCrust;
        sample.secondaryMatterClass = volumetricMatterBasaltMafic;
        sample.secondaryMatterBlend = static_cast<float>(std::clamp(column.moltenSuppressionWeight, 0.0, 1.0));
        sample.mineralogyAlbedoRgb = column.matteAlbedoRgb;
        sample.roughness = column.opticalProperties.roughness;
        sample.wetness = 0.0f;
        sample.authoritativeMoltenPlate = true;
        return sample;
    }

    const double upwardNormal = std::clamp(outwardUnitNormal.y, -1.0, 1.0);
    const bool aboveSnowRepose = upwardNormal >= volumetricSnowReposeMinimumUpwardNormal;

    const bool inGlacierVolume =
        column.consolidatedSeaIce ||
        (layers.glacierThicknessMeters > 0.05 && pointChartMeters.y >= column.solidBedElevationMeters - 0.15);
    if (inGlacierVolume) {
        const bool snowCappedGlacierTop = aboveSnowRepose && layers.snowLayerThicknessMeters > 0.03 &&
                                          column.layerStack.glacialBlueIceFraction < 0.55f &&
                                          layers.glacierCrevasseFraction < 0.20;
        if (snowCappedGlacierTop) {
            sample.primaryMatterClass = volumetricMatterSnowFirn;
            sample.secondaryMatterClass = volumetricMatterGlacialBlueIce;
            sample.secondaryMatterBlend = std::clamp(column.layerStack.glacialBlueIceFraction, 0.0f, 0.65f);
            sample.mineralogyAlbedoRgb = glm::mix(alpineFineSnowpackAlbedoRgb, compactedGlacialBlueIceAlbedoRgb,
                                                  sample.secondaryMatterBlend * 0.55f);
            sample.roughness = alpineFineSnowpackRoughness;
        } else {
            sample.primaryMatterClass = volumetricMatterGlacialBlueIce;
            sample.secondaryMatterClass = volumetricMatterSnowFirn;
            sample.secondaryMatterBlend =
                static_cast<float>(std::clamp(0.25 * (1.0 - layers.glacierCrevasseFraction), 0.0, 0.45));
            const float crevasseDeepening = 1.0f - 0.25f * static_cast<float>(layers.glacierCrevasseFraction);
            sample.mineralogyAlbedoRgb = compactedGlacialBlueIceAlbedoRgb * crevasseDeepening;
            sample.roughness = compactedGlacialBlueIceRoughness;
        }
        sample.wetness = 0.0f;
        return sample;
    }

    if (layers.snowLayerThicknessMeters > 0.025 && aboveSnowRepose &&
        layers.depthBelowSnowTopMeters <= layers.snowLayerThicknessMeters + 0.14) {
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

    if (layers.effectiveSoilThicknessMeters > 0.06) {
        const double relativeDepth = layers.depthBelowSoilTopMeters / layers.effectiveSoilThicknessMeters;
        const bool insideDeepCrackOrBedrockFloor =
            layers.crackCarveFraction >= 0.52 || relativeDepth >= 0.80 || upwardNormal < 0.45;
        if (!insideDeepCrackOrBedrockFloor) {
            std::uint8_t soilClass = volumetricMatterSoilClayLoam;
            if (column.layerStack.vegetationCoverFraction > 0.35f && layers.crackCarveFraction < 0.15) {
                soilClass = volumetricMatterOrganicTurfMoss;
            } else if (column.layerStack.soilRegime == surfaceSoilRegimeAeolianBeachSand ||
                       column.processPoint.sandAccumulationPotential > 0.55f) {
                soilClass = volumetricMatterSandAeolian;
            }
            const glm::vec3 mantleAlbedo = detail::resolveSoilMantleAlbedoRgb(column, soilClass);
            const float crackEdgeDarken = static_cast<float>(std::clamp(layers.crackCarveFraction * 1.4, 0.0, 0.75));
            sample.primaryMatterClass = soilClass;
            sample.secondaryMatterClass = bedrockClass;
            sample.secondaryMatterBlend = std::clamp(static_cast<float>(relativeDepth * 0.55), 0.0f, 0.65f);
            sample.mineralogyAlbedoRgb = glm::mix(mantleAlbedo, volumetricDarkCrackClayWallAlbedoRgb, crackEdgeDarken);
            sample.roughness = soilClass == volumetricMatterOrganicTurfMoss ? vegetationGroundcoverRoughness
                                                                            : organicHumusSoilRoughness;
            return sample;
        }
        if (layers.crackCarveFraction > 0.25 && relativeDepth < 0.92) {
            sample.primaryMatterClass = bedrockClass;
            sample.secondaryMatterClass = volumetricMatterSoilClayLoam;
            sample.secondaryMatterBlend = static_cast<float>(std::clamp(1.0 - relativeDepth, 0.15, 0.75));
            sample.mineralogyAlbedoRgb =
                glm::mix(bedrockAlbedo * 0.72f, volumetricDarkCrackClayWallAlbedoRgb, sample.secondaryMatterBlend);
            sample.roughness = 0.92f;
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
    const detail::PreparedVolumetricColumn prepared =
        detail::prepareVolumetricColumn(column, {pointChartMeters.x, pointChartMeters.z});
    return evaluateVolumetricTerrainMatterPrepared(column, prepared, pointChartMeters, outwardUnitNormal);
}

} // namespace derivean::engine::surfaceVolumetricTerrain
