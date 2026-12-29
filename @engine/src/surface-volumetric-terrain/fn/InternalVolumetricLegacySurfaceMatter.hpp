#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricMineralogyAlbedo.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainMatterSample.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Classifies cryosphere (glacier blue ice, snow firn), organic turf, clay/aeolian soil, and talus scree overlays on
// legacy non-archetype volumetric terrain columns.
inline void applyLegacyVolumetricSurficialMatter(const VolumetricTerrainColumnContext& column,
                                                 const PreparedVolumetricColumn& prepared,
                                                 const VolumetricTerrainLayerBreakdown& layers,
                                                 glm::dvec3 pointChartMeters, glm::dvec3 outwardUnitNormal,
                                                 std::uint8_t bedrockClass, const glm::vec3& bedrockAlbedo,
                                                 double horizontalSlope,
                                                 VolumetricTerrainMatterSample& sampleInOut) noexcept {
    using namespace surfaceExplorer;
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
            sampleInOut.primaryMatterClass = volumetricMatterSnowFirn;
            sampleInOut.secondaryMatterClass = volumetricMatterGlacialBlueIce;
            sampleInOut.secondaryMatterBlend = std::clamp(blueIceSurfaceTint * 0.65f, 0.0f, 0.65f);
            sampleInOut.mineralogyAlbedoRgb =
                glm::mix(alpineFineSnowpackAlbedoRgb, compactedGlacialBlueIceAlbedoRgb, blueIceSurfaceTint * 0.45f);
            sampleInOut.roughness = alpineFineSnowpackRoughness;
        } else {
            sampleInOut.primaryMatterClass = volumetricMatterGlacialBlueIce;
            sampleInOut.secondaryMatterClass = volumetricMatterSnowFirn;
            sampleInOut.secondaryMatterBlend = 0.25f;
            sampleInOut.mineralogyAlbedoRgb = compactedGlacialBlueIceAlbedoRgb;
            sampleInOut.roughness = compactedGlacialBlueIceRoughness;
        }
        sampleInOut.wetness = 0.0f;
        return;
    }
    const bool hasSnowBlanketMaterial =
        (layers.snowLayerThicknessMeters > 0.025 &&
         layers.depthBelowSnowTopMeters <= layers.snowLayerThicknessMeters + 0.14) ||
        (column.snowBlanketThicknessMeters > 0.025 && column.layerStack.snowBlanketFraction > 0.46f &&
         pointChartMeters.y >= prepared.solidBedElevationMeters - 0.20);
    if (hasSnowBlanketMaterial && aboveSnowRepose) {
        sampleInOut.primaryMatterClass = volumetricMatterSnowFirn;
        sampleInOut.secondaryMatterClass = bedrockClass;
        const float edgeTaper = static_cast<float>(simulation::math::evaluateSmoothStep(
            volumetricSnowReposeMinimumUpwardNormal, volumetricSnowSheddingUpperUpwardNormal, upwardNormal));
        sampleInOut.secondaryMatterBlend = std::clamp(1.0f - edgeTaper, 0.0f, 0.45f);
        sampleInOut.mineralogyAlbedoRgb =
            glm::mix(bedrockAlbedo, alpineFineSnowpackAlbedoRgb, 0.65f + 0.35f * edgeTaper);
        sampleInOut.roughness = alpineFineSnowpackRoughness;
        sampleInOut.wetness = 0.0f;
        return;
    }

    const double exposedBedrockShare = std::clamp<double>(column.opticalProperties.exposedBedrockStrata, 0.0, 1.0);
    const double vegetationSlopeRetention = 1.0 - simulation::math::evaluateSmoothStep(0.48, 0.72, horizontalSlope);
    const double vegetationDrive = std::clamp(static_cast<double>(column.layerStack.vegetationCoverFraction) *
                                                  (1.0 - 0.75 * exposedBedrockShare) * vegetationSlopeRetention,
                                              0.0, 1.0);
    if (column.layerStack.vegetationRegime != surfaceVegetationRegimeNone && vegetationDrive > 0.42 &&
        upwardNormal > 0.52 && pointChartMeters.y >= prepared.solidBedElevationMeters - 0.45) {
        const float edgeBlend = static_cast<float>(simulation::math::evaluateSmoothStep(0.42, 0.62, vegetationDrive));
        const glm::vec3 turfAlbedo = resolveSoilMantleAlbedoRgb(column, volumetricMatterOrganicTurfMoss, 0.0);
        sampleInOut.primaryMatterClass = volumetricMatterOrganicTurfMoss;
        sampleInOut.secondaryMatterClass = bedrockClass;
        sampleInOut.secondaryMatterBlend = std::clamp(1.0f - edgeBlend, 0.0f, 0.48f);
        sampleInOut.mineralogyAlbedoRgb = glm::mix(bedrockAlbedo, turfAlbedo, 0.55f + 0.45f * edgeBlend);
        sampleInOut.roughness = vegetationGroundcoverRoughness;
        return;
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
            const glm::vec3 mantleAlbedo = resolveSoilMantleAlbedoRgb(column, soilClass, 0.0);
            const float horizontalEdgeBlend =
                hasDeepSimulationSoil
                    ? 1.0f
                    : static_cast<float>(simulation::math::evaluateSmoothStep(0.42, 0.62, soilCoverDrive));
            const glm::vec3 blendedMantleAlbedo =
                glm::mix(bedrockAlbedo, mantleAlbedo, 0.35f + 0.65f * horizontalEdgeBlend);
            sampleInOut.primaryMatterClass = soilClass;
            sampleInOut.secondaryMatterClass = bedrockClass;
            sampleInOut.secondaryMatterBlend =
                std::clamp(std::max(static_cast<float>(relativeDepth * 0.55), 1.0f - horizontalEdgeBlend), 0.0f, 0.65f);
            sampleInOut.mineralogyAlbedoRgb = blendedMantleAlbedo;
            sampleInOut.roughness = organicHumusSoilRoughness;
            return;
        }
    }

    if (layers.talusWeight > 0.42 && upwardNormal > 0.32) {
        sampleInOut.primaryMatterClass = volumetricMatterTalusScree;
        sampleInOut.secondaryMatterClass = bedrockClass;
        sampleInOut.secondaryMatterBlend = static_cast<float>(std::clamp(1.0 - layers.talusWeight, 0.15, 0.65));
        sampleInOut.mineralogyAlbedoRgb = glm::mix(bedrockAlbedo * 0.86f, weatheredMaficRegolithAlbedoRgb, 0.25f);
        sampleInOut.roughness = 0.89f;
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
