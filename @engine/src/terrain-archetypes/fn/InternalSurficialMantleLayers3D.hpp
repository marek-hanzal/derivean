#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/StratigraphicHorizonSample.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

inline void blendSurficialMantleLayer(double coverWeight, std::uint8_t layerDepositKind, std::uint8_t layerMatterClass,
                                      const glm::vec3& layerAlbedoRgb, float layerRoughness,
                                      GeologicalFieldSample& sampleInOut) noexcept {
    if (!(coverWeight > 1.0e-4)) {
        return;
    }
    const float clampedWeight = static_cast<float>(std::clamp(coverWeight, 0.0, 1.0));
    sampleInOut.mantleCoverWeight = std::max(sampleInOut.mantleCoverWeight, clampedWeight);
    if (coverWeight > 0.35) {
        sampleInOut.surficialDepositKind = layerDepositKind;
        sampleInOut.secondaryMatterClass = sampleInOut.primaryMatterClass;
        sampleInOut.primaryMatterClass = layerMatterClass;
        sampleInOut.secondaryMatterBlend = std::clamp(1.0f - clampedWeight, 0.0f, 1.0f);
    }
    sampleInOut.linearAlbedoRgb = glm::mix(sampleInOut.linearAlbedoRgb, layerAlbedoRgb, clampedWeight);
    sampleInOut.roughness = std::lerp(sampleInOut.roughness, layerRoughness, clampedWeight);
}

[[nodiscard]] inline double applySurfaceMantleCapLayer(double rawThicknessMeters, double fullOpticalThicknessMeters,
                                                       double outerBandMeters, std::uint8_t layerDepositKind,
                                                       std::uint8_t layerMatterClass, const glm::vec3& layerAlbedoRgb,
                                                       float layerRoughness, GeologicalFieldSample& sampleInOut,
                                                       bool computeOptics) noexcept {
    if (!(rawThicknessMeters > 1.0e-4)) {
        return 0.0;
    }
    const double previousSignedDistanceMeters = sampleInOut.signedDistanceMeters;
    const double surfaceBandGate =
        1.0 - evaluateHermiteSmoothStep(rawThicknessMeters + 0.40, rawThicknessMeters + outerBandMeters,
                                        std::abs(previousSignedDistanceMeters));
    const double effectiveDeltaMeters = rawThicknessMeters * surfaceBandGate;
    sampleInOut.signedDistanceMeters -= effectiveDeltaMeters;
    if (!computeOptics) {
        return 0.0;
    }
    const double opticalDepthMask =
        evaluateHermiteSmoothStep(-(rawThicknessMeters + 0.75), -0.05, previousSignedDistanceMeters);
    const double coverWeight =
        evaluateHermiteSmoothStep(0.02, fullOpticalThicknessMeters, effectiveDeltaMeters) * opticalDepthMask;
    blendSurficialMantleLayer(coverWeight, layerDepositKind, layerMatterClass, layerAlbedoRgb, layerRoughness,
                              sampleInOut);
    return coverWeight;
}

// Pass 5b helper: 3D root-bound soil/humus mantle cap with organic forest-floor mottling and stratified O->A->B bank
// exposure (Roering et al. 1999; Schaetzl et al. 1989; Bonan 2008; docs/credits.md).
inline void depositSoilAndTurfMantleLayer3D(const core::Vector3Double& worldPositionMeters, double localMacroSlope,
                                            double localTemperatureKelvin, double fluidExclusion,
                                            const PreparedGeologicalColumnStack& preparedColumn,
                                            const GeologicalStackRecipe& recipe, const ArchetypeLodContext& lodContext,
                                            GeologicalFieldSample& sampleInOut, bool computeOptics) noexcept {
    const double soilRecipeCapMeters = sanitizeNonNegativeDouble(recipe.soilMantleCapThicknessMeters);
    const double retentionFactor =
        sanitizeClampedUnitDouble(preparedColumn.localSoilMantleRetentionFactor) * fluidExclusion;
    if (!(soilRecipeCapMeters > 1.0e-4) || !(retentionFactor > 1.0e-4) ||
        !(preparedColumn.soilThicknessMeters > 0.01) ||
        localTemperatureKelvin < geologicalStackSoilThermalLowerKelvin ||
        localTemperatureKelvin > geologicalStackSoilThermalUpperKelvin) {
        return;
    }
    const double stratificationContrast = sanitizeClampedUnitDouble(recipe.soilHorizonStratificationContrast);
    const double soilSlopeRetention = stratificationContrast > 0.01
                                          ? (1.0 - evaluateHermiteSmoothStep(1.25, 3.20, localMacroSlope))
                                          : (1.0 - evaluateHermiteSmoothStep(0.28, 0.98, localMacroSlope));
    const double soilMoistureSupply =
        evaluateHermiteSmoothStep(0.01, 0.24, preparedColumn.soilThicknessMeters) *
        (0.55 + 0.45 * std::max(sanitizeClampedUnitDouble(preparedColumn.poreMoistureFraction),
                                preparedColumn.vegetationCoverFactor));
    const double baseSoilThicknessMeters = std::min(soilRecipeCapMeters, preparedColumn.soilThicknessMeters) *
                                           soilSlopeRetention * soilMoistureSupply * retentionFactor;
    const double lipMarginGate = evaluateHermiteSmoothStep(0.22, 0.55, localMacroSlope) *
                                 (1.0 - evaluateHermiteSmoothStep(0.95, 1.85, localMacroSlope));
    const double lipVerticalWindow =
        1.0 - evaluateHermiteSmoothStep(0.05, std::max(0.35, baseSoilThicknessMeters + 0.25),
                                        std::abs(sampleInOut.signedDistanceMeters));
    const double turfLipOverhangMeters =
        sanitizeNonNegativeDouble(recipe.soilMantleLipOverhangMeters) * lipMarginGate * lipVerticalWindow *
        retentionFactor * std::max(preparedColumn.vegetationCoverFactor, 0.50 * preparedColumn.poreMoistureFraction) *
        evaluateThreeDimensionalLodGate(lodContext);
    const float floraWeight = static_cast<float>(std::clamp(
        preparedColumn.vegetationCoverFactor * evaluateHermiteSmoothStep(271.8, 274.8, localTemperatureKelvin), 0.0,
        1.0));
    glm::vec3 soilAlbedoRgb =
        glm::mix(surfaceExplorer::organicHumusSoilAlbedoRgb, surfaceExplorer::humidMeadowGrassAlbedoRgb, floraWeight);
    float soilRoughness = std::lerp(surfaceExplorer::organicHumusSoilRoughness,
                                    surfaceExplorer::vegetationGroundcoverRoughness, floraWeight);
    std::uint8_t soilMatterClass = floraWeight > 0.35f ? surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss
                                                       : surfaceVolumetricTerrain::volumetricMatterSoilClayLoam;

    if (computeOptics && stratificationContrast > 0.01) {
        const double mesoNoise =
            0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(worldPositionMeters, 14.0,
                                                         preparedColumn.planetSeed ^ 0x534F494C31ULL);
        const double fineNoise = 0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(
                                                 worldPositionMeters, 4.5, preparedColumn.planetSeed ^ 0x534F494C32ULL);
        const glm::vec3 espressoHumusRgb = surfaceExplorer::organicHumusSoilAlbedoRgb * 0.72f;
        const glm::vec3 emeraldBryophyteRgb = glm::mix(
            glm::vec3{0.054f, 0.132f, 0.042f}, glm::vec3{0.118f, 0.174f, 0.052f}, static_cast<float>(fineNoise));
        const double litterPocketWeight = evaluateHermiteSmoothStep(0.32, 0.76, 0.60 * mesoNoise + 0.40 * fineNoise);
        const glm::vec3 mottledCanopyFloorRgb =
            glm::mix(emeraldBryophyteRgb, espressoHumusRgb, static_cast<float>(0.52 * litterPocketWeight));
        const double cutBankSubsoilWeight =
            evaluateHermiteSmoothStep(0.45, 1.15, localMacroSlope) * stratificationContrast;
        const double deepRegolithWeight =
            evaluateHermiteSmoothStep(0.95, 1.85, localMacroSlope) * stratificationContrast;
        constexpr glm::vec3 illuvialSubsoilOchreRgb{0.215f, 0.130f, 0.070f};
        constexpr glm::vec3 weatheredUmberRegolithRgb{0.140f, 0.114f, 0.088f};
        soilAlbedoRgb =
            glm::mix(soilAlbedoRgb, mottledCanopyFloorRgb, static_cast<float>(stratificationContrast * floraWeight));
        soilAlbedoRgb =
            glm::mix(soilAlbedoRgb, illuvialSubsoilOchreRgb, static_cast<float>(0.80 * cutBankSubsoilWeight));
        soilAlbedoRgb =
            glm::mix(soilAlbedoRgb, weatheredUmberRegolithRgb, static_cast<float>(0.55 * deepRegolithWeight));
        soilRoughness = std::lerp(soilRoughness, 0.88f, static_cast<float>(cutBankSubsoilWeight));
        if (cutBankSubsoilWeight > 0.45) {
            soilMatterClass = surfaceVolumetricTerrain::volumetricMatterSoilClayLoam;
        }
    }

    (void)applySurfaceMantleCapLayer(baseSoilThicknessMeters + turfLipOverhangMeters, 0.18, 2.5,
                                     surficialDepositKindSoilMantle, soilMatterClass, soilAlbedoRgb, soilRoughness,
                                     sampleInOut, computeOptics);
}

// Pass 5c helper: thermally gated 3D compacted glacial ice/firn mantle with brittle tensile blue-ice crevasse V-slots
// (Warren 1982 compacted glacial blue-ice optics; Wiscombe & Warren 1980 fine snowpack; docs/credits.md).
[[nodiscard]] inline double depositCryosphereIceMantleLayer3D(
    const core::Vector3Double& worldPositionMeters, double localMacroSlope, double localTemperatureKelvin,
    double fluidExclusion, const PreparedGeologicalColumnStack& preparedColumn, const GeologicalStackRecipe& recipe,
    const ArchetypeLodContext& lodContext, GeologicalFieldSample& sampleInOut, bool computeOptics,
    bool suppressCrevasseCarving) noexcept {
    const double iceCapMeters = sanitizeNonNegativeDouble(recipe.cryosphereIceMantleThicknessMeters);
    if (!(iceCapMeters > 1.0e-4) || !(fluidExclusion > 1.0e-4) ||
        localTemperatureKelvin >= snowFreezingUpperTemperatureKelvin) {
        return 0.0;
    }
    const double availableIceMeters =
        std::max(preparedColumn.snowThicknessMeters,
                 evaluateHermiteSmoothStep(10.0, 120.0, preparedColumn.glacialErosionDepthMeters) * 2.4);
    if (!(availableIceMeters > 1.0e-4)) {
        return 0.0;
    }
    const double thermalRetention =
        1.0 - evaluateHermiteSmoothStep(snowFreezingFullTemperatureKelvin, snowFreezingUpperTemperatureKelvin,
                                        localTemperatureKelvin);
    const double iceColumnGate = sanitizeClampedUnitDouble(preparedColumn.localCryosphereIceMask);
    // Exposed mountain crags shed snow on steep faces, while glacier-tongue crevasse walls stay 100% solid glacial ice.
    const double slopeRetention = std::lerp(1.0 - evaluateHermiteSmoothStep(0.58, 1.32, localMacroSlope), 1.0,
                                            evaluateHermiteSmoothStep(0.45, 0.85, iceColumnGate));
    const double debrisAttenuation =
        1.0 - 0.85 * sanitizeClampedUnitDouble(preparedColumn.localSurfaceDebrisCoverFraction);
    const double rawIceThicknessMeters = std::min(iceCapMeters, availableIceMeters) * thermalRetention *
                                         slopeRetention * iceColumnGate * debrisAttenuation * fluidExclusion;
    if (!(rawIceThicknessMeters > 1.0e-4)) {
        return 0.0;
    }

    const double macroCrevasseStrain = sanitizeClampedUnitDouble(preparedColumn.localCryosphereCrevasseStrain);
    double crevasseProximity = macroCrevasseStrain;
    const double crevasseApertureMeters = sanitizeNonNegativeDouble(recipe.cryosphereCrevasseApertureMeters);
    const double crevasseZoneMask = evaluateHermiteSmoothStep(0.24, 0.65, macroCrevasseStrain);
    const double crevasseNyquist = evaluateWavelengthNyquistWeight(22.0, lodContext.horizontalFilterWidthMeters) *
                                   evaluateThreeDimensionalLodGate(lodContext) * crevasseZoneMask;
    double crevasseCarveMeters = 0.0;
    if (crevasseApertureMeters > 1.0e-4 && crevasseNyquist > 1.0e-4) {
        const double strikeMeters = core::computeDotProduct(worldPositionMeters, preparedColumn.strikeAxisUnit);
        const double dipMeters = core::computeDotProduct(worldPositionMeters, preparedColumn.dipAxisUnit);
        const double warpMeters = 3.5 * evaluateSmoothLatticeNoiseSigned(worldPositionMeters, 34.0,
                                                                         preparedColumn.planetSeed ^ 0x4352455635ULL);
        const double spacingMeters = 22.0;
        const double cycle = (dipMeters + 0.30 * strikeMeters + warpMeters) / spacingMeters;
        const double planeDistanceMeters = std::abs(cycle - std::round(cycle)) * spacingMeters;
        const double halfAperture = 0.5 * crevasseApertureMeters * crevasseNyquist;
        const double slotProximity =
            1.0 - evaluateHermiteSmoothStep(0.0, std::max(2.6 * halfAperture, 0.60), planeDistanceMeters);
        crevasseProximity = std::max(crevasseProximity, slotProximity * crevasseNyquist);
        if (!suppressCrevasseCarving && planeDistanceMeters < halfAperture) {
            crevasseCarveMeters = std::min(0.45 * rawIceThicknessMeters, 1.8 * (halfAperture - planeDistanceMeters));
        }
    }

    glm::vec3 cryosphereAlbedoRgb = snowCapLinearAlbedoRgb;
    float cryosphereRoughness = snowCapSurfaceRoughness;
    std::uint8_t depositKind = surficialDepositKindSnowMantle;
    std::uint8_t matterClass = surfaceVolumetricTerrain::volumetricMatterSnowFirn;
    if (computeOptics && crevasseProximity > 0.14) {
        constexpr glm::vec3 deepSapphireIceRgb{0.095f, 0.27f, 0.52f};
        constexpr glm::vec3 glacialTurquoiseIceRgb{0.36f, 0.58f, 0.72f};
        const float blueBlend = static_cast<float>(evaluateHermiteSmoothStep(0.24, 0.80, crevasseProximity));
        const glm::vec3 blueIceRgb = glm::mix(glacialTurquoiseIceRgb, deepSapphireIceRgb, blueBlend);
        cryosphereAlbedoRgb = glm::mix(snowCapLinearAlbedoRgb, blueIceRgb, blueBlend);
        cryosphereRoughness = std::lerp(snowCapSurfaceRoughness, 0.24f, blueBlend);
        if (blueBlend > 0.38f) {
            depositKind = surficialDepositKindGlacialIce;
            matterClass = surfaceVolumetricTerrain::volumetricMatterGlacialBlueIce;
        }
    }

    const double coverWeight =
        applySurfaceMantleCapLayer(rawIceThicknessMeters, snowCapFullOpticalThicknessMeters, 3.8, depositKind,
                                   matterClass, cryosphereAlbedoRgb, cryosphereRoughness, sampleInOut, computeOptics);
    if (crevasseCarveMeters > 1.0e-4) {
        sampleInOut.signedDistanceMeters += crevasseCarveMeters;
        sampleInOut.fractureProximity =
            std::max(sampleInOut.fractureProximity, static_cast<float>(std::clamp(crevasseProximity, 0.0, 1.0)));
    }
    return coverWeight;
}

} // namespace derivean::engine::terrainArchetypes::detail
