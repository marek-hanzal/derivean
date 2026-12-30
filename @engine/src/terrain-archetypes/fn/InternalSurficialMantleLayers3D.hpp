#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>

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
                                                       bool computeOptics,
                                                       double* surfaceBandGateOut = nullptr) noexcept {
    if (!(rawThicknessMeters > 1.0e-4)) {
        if (surfaceBandGateOut != nullptr) {
            *surfaceBandGateOut = 0.0;
        }
        return 0.0;
    }
    const double previousSignedDistanceMeters = sampleInOut.signedDistanceMeters;
    const double surfaceBandGate =
        1.0 - evaluateHermiteSmoothStep(rawThicknessMeters + 0.40, rawThicknessMeters + outerBandMeters,
                                        std::abs(previousSignedDistanceMeters));
    if (surfaceBandGateOut != nullptr) {
        *surfaceBandGateOut = surfaceBandGate;
    }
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

// Pass 5c helper: thermally gated 3D compacted glacial ice/firn mantle with brittle tensile blue-ice crevasse V-slots
// projected onto hoisted constant planet-fixed axes so Band B never cancels horizontal crevasse phase (Warren 1982;
// Wiscombe & Warren 1980; docs/credits.md).
[[nodiscard]] inline double depositCryosphereIceMantleLayer3D(
    const core::Vector3Double& worldPositionMeters, const core::Vector3Double& sphereMeters, double localMacroSlope,
    double localTemperatureKelvin, double fluidExclusion, const PreparedGeologicalColumnStack& preparedColumn,
    const PreparedGeologicalRecipeConstants& constants, GeologicalFieldSample& sampleInOut, bool computeOptics,
    bool suppressCrevasseCarving, GeologicalDomainWarpLatticeCache* latticeCache = nullptr) noexcept {
    if (!(constants.cryosphereIceCapMeters > 1.0e-4) || !(fluidExclusion > 1.0e-4) ||
        localTemperatureKelvin >= snowFreezingUpperTemperatureKelvin) {
        return 0.0;
    }
    const double availableIceMeters = std::max(
        static_cast<double>(preparedColumn.snowThicknessMeters),
        evaluateHermiteSmoothStep(10.0, 120.0, static_cast<double>(preparedColumn.glacialErosionDepthMeters)) * 2.4);
    if (!(availableIceMeters > 1.0e-4)) {
        return 0.0;
    }
    const double thermalRetention =
        1.0 - evaluateHermiteSmoothStep(snowFreezingFullTemperatureKelvin, snowFreezingUpperTemperatureKelvin,
                                        localTemperatureKelvin);
    const double iceColumnGate = sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localCryosphereIceMask));
    const double slopeRetention = std::lerp(1.0 - evaluateHermiteSmoothStep(0.58, 1.32, localMacroSlope), 1.0,
                                            evaluateHermiteSmoothStep(0.45, 0.85, iceColumnGate));
    const double debrisAttenuation =
        1.0 - 0.85 * sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localSurfaceDebrisCoverFraction));
    const double rawIceThicknessMeters = std::min(constants.cryosphereIceCapMeters, availableIceMeters) *
                                         thermalRetention * slopeRetention * iceColumnGate * debrisAttenuation *
                                         fluidExclusion;
    if (!(rawIceThicknessMeters > 1.0e-4)) {
        return 0.0;
    }

    const double macroCrevasseStrain =
        sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localCryosphereCrevasseStrain));
    double crevasseProximity = macroCrevasseStrain;
    const double crevasseZoneMask = evaluateHermiteSmoothStep(0.24, 0.65, macroCrevasseStrain);
    const double crevasseNyquist = constants.crevasseNyquistBase * crevasseZoneMask;
    double crevasseCarveMeters = 0.0;
    if (constants.cryosphereCrevasseApertureMeters > 1.0e-4 && crevasseNyquist > 1.0e-4) {
        const double warpMeters = 3.5 * evaluateSmoothLatticeNoiseSignedCached(
                                            worldPositionMeters, 34.0, preparedColumn.planetSeed ^ 0x4352455635ULL,
                                            latticeCache != nullptr ? &latticeCache->snowCrevasseCache : nullptr);
        constexpr double spacingMeters = 22.0;
        constexpr double inverseSpacingMeters = 1.0 / spacingMeters;
        const double halfAperture = 0.5 * constants.cryosphereCrevasseApertureMeters * crevasseNyquist;
        const double proximityBand = std::max(2.6 * halfAperture, 0.60);
        const std::size_t axisCount = preparedColumn.constantDipAxisCount > 0U
                                          ? std::min<std::size_t>(preparedColumn.constantDipAxisCount, 3U)
                                          : 1U;
        double weightedSlotProximity = 0.0;
        double weightedCarveMeters = 0.0;
        for (std::size_t bindingIndex = 0U; bindingIndex < axisCount; ++bindingIndex) {
            const double axisWeight =
                preparedColumn.constantDipAxisCount > 0U ? preparedColumn.constantDipAxisWeights[bindingIndex] : 1.0;
            if (!(axisWeight > 1.0e-6)) {
                continue;
            }
            const core::Vector3Double& dipAxis = preparedColumn.constantDipAxisCount > 0U
                                                     ? preparedColumn.constantDipAxes[bindingIndex]
                                                     : preparedColumn.dipAxisUnit;
            const core::Vector3Double& strikeAxis = preparedColumn.constantDipAxisCount > 0U
                                                        ? preparedColumn.constantStrikeAxes[bindingIndex]
                                                        : preparedColumn.strikeAxisUnit;
            const double dipMeters = core::computeDotProduct(sphereMeters, dipAxis);
            const double strikeMeters = core::computeDotProduct(sphereMeters, strikeAxis);
            const double cycle = (dipMeters + 0.30 * strikeMeters + warpMeters) * inverseSpacingMeters;
            const double planeDistanceMeters = std::abs(cycle - std::round(cycle)) * spacingMeters;
            weightedSlotProximity +=
                axisWeight * (1.0 - evaluateHermiteSmoothStep(0.0, proximityBand, planeDistanceMeters));
            if (!suppressCrevasseCarving && planeDistanceMeters < halfAperture) {
                weightedCarveMeters +=
                    axisWeight * std::min(0.45 * rawIceThicknessMeters, 1.8 * (halfAperture - planeDistanceMeters));
            }
        }
        crevasseProximity = std::max(crevasseProximity, weightedSlotProximity * crevasseNyquist);
        crevasseCarveMeters = weightedCarveMeters;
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

    double iceSurfaceBandGate = 0.0;
    const double coverWeight = applySurfaceMantleCapLayer(
        rawIceThicknessMeters, snowCapFullOpticalThicknessMeters, 3.8, depositKind, matterClass, cryosphereAlbedoRgb,
        cryosphereRoughness, sampleInOut, computeOptics, &iceSurfaceBandGate);
    const double gatedCrevasseCarveMeters = crevasseCarveMeters * iceSurfaceBandGate;
    if (gatedCrevasseCarveMeters > 1.0e-4) {
        sampleInOut.signedDistanceMeters += gatedCrevasseCarveMeters;
        sampleInOut.fractureProximity =
            std::max(sampleInOut.fractureProximity, static_cast<float>(std::clamp(crevasseProximity, 0.0, 1.0)));
    }
    return coverWeight;
}

} // namespace derivean::engine::terrainArchetypes::detail
