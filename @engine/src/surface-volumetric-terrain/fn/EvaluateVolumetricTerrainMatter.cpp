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
    const double horizontalSlope = std::hypot(column.macroGradientEast, column.macroGradientSouth);
    const std::uint8_t bedrockClass = detail::resolveBedrockMatterClass(column, layers.bedResistance);
    const glm::vec3 bedrockAlbedo = detail::computeStratifiedBedrockAlbedoRgb(
        column, bedrockClass, layers.bedResistance, layers.stratigraphicBandPhase, layers.fractureCarveWeight,
        horizontalSlope);

    VolumetricTerrainMatterSample sample{};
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

    if (column.hasAuthoritativeMoltenSurface || column.moltenSuppressionWeight < 0.5) {
        sample.primaryMatterClass = volumetricMatterMoltenSilicateCrust;
        sample.secondaryMatterClass = volumetricMatterMaficCrystalline;
        sample.secondaryMatterBlend = static_cast<float>(std::clamp(column.moltenSuppressionWeight, 0.0, 1.0));
        sample.mineralogyAlbedoRgb = column.matteAlbedoRgb;
        sample.roughness = column.opticalProperties.roughness;
        sample.wetness = 0.0f;
        sample.authoritativeMoltenPlate = true;
        return sample;
    }

    const double upwardNormal = std::clamp(outwardUnitNormal.y, -1.0, 1.0);
    const bool aboveSnowRepose = upwardNormal >= volumetricSnowReposeMinimumUpwardNormal;
    bool patchVariationComputed = false;
    double macroPatchVariation = 0.0;
    double mediumPatchVariation = 0.0;
    const auto ensurePatchVariation = [&]() noexcept {
        if (patchVariationComputed) {
            return;
        }
        macroPatchVariation = detail::evaluateScaledVolumetricGradientNoise(
            prepared.planetFixedSurfaceMeters, 28.0, prepared.planetSeed ^ 0x510E527FADE682D1ULL);
        mediumPatchVariation = detail::evaluateScaledVolumetricGradientNoise(
            prepared.planetFixedSurfaceMeters + glm::dvec3{11.7, -4.9, -8.3}, 9.5,
            prepared.planetSeed ^ 0x9B05688C2B3E6C1FULL);
        patchVariationComputed = true;
    };
    const auto modulateOrganicCover = [&](double baseDrive, double amplitude) noexcept {
        const double window = simulation::math::evaluateSmoothStep(0.03, 0.22, baseDrive) *
                              (1.0 - simulation::math::evaluateSmoothStep(0.84, 0.99, baseDrive));
        if (window <= 0.0) {
            return std::clamp(baseDrive, 0.0, 1.0);
        }
        ensurePatchVariation();
        return std::clamp(baseDrive + (0.65 * macroPatchVariation + 0.35 * mediumPatchVariation) * amplitude * window,
                          0.0, 1.0);
    };

    const bool inGlacierVolume =
        column.consolidatedSeaIce ||
        (layers.glacierThicknessMeters > 0.05 && pointChartMeters.y >= prepared.solidBedElevationMeters - 0.15) ||
        (column.glacialBlueIceThicknessMeters > 0.05 && column.layerStack.glacialBlueIceFraction > 0.45f &&
         pointChartMeters.y >= prepared.solidBedElevationMeters - 0.15);
    if (inGlacierVolume) {
        const bool snowCappedGlacierTop =
            aboveSnowRepose &&
            (layers.snowLayerThicknessMeters > 0.03 || column.layerStack.snowBlanketFraction > 0.48f) &&
            column.layerStack.glacialBlueIceFraction < 0.55f && layers.glacierCrevasseFraction < 0.20;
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
            sample.secondaryMatterBlend =
                static_cast<float>(std::clamp(0.25 * (1.0 - layers.glacierCrevasseFraction), 0.0, 0.45));
            const float crevasseDeepening = 1.0f - 0.25f * static_cast<float>(layers.glacierCrevasseFraction);
            sample.mineralogyAlbedoRgb = compactedGlacialBlueIceAlbedoRgb * crevasseDeepening;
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
    const double vegetationDrive =
        modulateOrganicCover(static_cast<double>(column.layerStack.vegetationCoverFraction) *
                                 (1.0 - 0.75 * exposedBedrockShare) * vegetationSlopeRetention,
                             0.09);
    if (column.layerStack.vegetationRegime != surfaceVegetationRegimeNone && vegetationDrive > 0.42 &&
        upwardNormal > 0.52 && layers.crackCarveFraction < 0.18 &&
        pointChartMeters.y >= prepared.solidBedElevationMeters - 0.45) {
        ensurePatchVariation();
        const float edgeBlend = static_cast<float>(simulation::math::evaluateSmoothStep(0.42, 0.62, vegetationDrive));
        const glm::vec3 turfAlbedo =
            detail::resolveSoilMantleAlbedoRgb(column, volumetricMatterOrganicTurfMoss, macroPatchVariation);
        sample.primaryMatterClass = volumetricMatterOrganicTurfMoss;
        sample.secondaryMatterClass = bedrockClass;
        sample.secondaryMatterBlend = std::clamp(1.0f - edgeBlend, 0.0f, 0.48f);
        sample.mineralogyAlbedoRgb = glm::mix(bedrockAlbedo, turfAlbedo, 0.55f + 0.45f * edgeBlend);
        sample.roughness = vegetationGroundcoverRoughness;
        return sample;
    }

    const double soilSlopeRetention = 1.0 - simulation::math::evaluateSmoothStep(0.55, 0.85, horizontalSlope);
    const double soilCoverDrive = modulateOrganicCover(static_cast<double>(column.layerStack.soilCoverFraction) *
                                                           (1.0 - 0.65 * exposedBedrockShare) * soilSlopeRetention,
                                                       0.13);
    const bool hasDeepSimulationSoil =
        column.layerStack.soilRegime != surfaceSoilRegimeNone && layers.effectiveSoilThicknessMeters > 0.18;
    const bool hasSurficialSoilCover = column.layerStack.soilRegime != surfaceSoilRegimeNone &&
                                       (soilCoverDrive > 0.42 || (hasDeepSimulationSoil && soilCoverDrive > 0.25));
    if (hasSurficialSoilCover) {
        const double denominatorThickness = std::max(layers.effectiveSoilThicknessMeters, 0.35);
        const double relativeDepth = layers.depthBelowSoilTopMeters / denominatorThickness;
        const bool insideDeepCrackOrBedrockFloor =
            layers.crackCarveFraction >= 0.52 || relativeDepth >= 0.80 || upwardNormal < 0.45;
        if (!insideDeepCrackOrBedrockFloor) {
            std::uint8_t soilClass = volumetricMatterSoilClayLoam;
            if (column.layerStack.soilRegime == surfaceSoilRegimeAeolianBeachSand ||
                column.processPoint.sandAccumulationPotential > 0.55f) {
                soilClass = volumetricMatterSandAeolian;
            }
            ensurePatchVariation();
            const glm::vec3 mantleAlbedo = detail::resolveSoilMantleAlbedoRgb(column, soilClass, macroPatchVariation);
            const float horizontalEdgeBlend =
                hasDeepSimulationSoil
                    ? 1.0f
                    : static_cast<float>(simulation::math::evaluateSmoothStep(0.42, 0.62, soilCoverDrive));
            const glm::vec3 blendedMantleAlbedo =
                glm::mix(bedrockAlbedo, mantleAlbedo, 0.35f + 0.65f * horizontalEdgeBlend);
            const float crackEdgeDarken = static_cast<float>(std::clamp(layers.crackCarveFraction * 1.4, 0.0, 0.75));
            sample.primaryMatterClass = soilClass;
            sample.secondaryMatterClass = bedrockClass;
            sample.secondaryMatterBlend =
                std::clamp(std::max(static_cast<float>(relativeDepth * 0.55), 1.0f - horizontalEdgeBlend), 0.0f, 0.65f);
            sample.mineralogyAlbedoRgb =
                glm::mix(blendedMantleAlbedo, volumetricDarkCrackClayWallAlbedoRgb, crackEdgeDarken);
            sample.roughness = organicHumusSoilRoughness;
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
    const detail::PreparedVolumetricColumn prepared = detail::prepareVolumetricColumn(column);
    return evaluateVolumetricTerrainMatterPrepared(column, prepared, pointChartMeters, outwardUnitNormal);
}

} // namespace derivean::engine::surfaceVolumetricTerrain
