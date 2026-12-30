#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnInvariants.hpp"
#include "terrain-archetypes/fn/InternalGeologicalDomainWarp3D.hpp"
#include "terrain-archetypes/fn/InternalGeologicalRecipeConstants.hpp"
#include "terrain-archetypes/fn/InternalSoilMantleLayer3D.hpp"
#include "terrain-archetypes/fn/InternalSurficialMantleLayers3D.hpp"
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

namespace derivean::engine::terrainArchetypes {

// Pass 5: Deposits 3D surficial layers directly over carved, fractured bedrock: ~35 deg gravitational talus cones
// (Carson & Kirkby 1972; Selby 1993), 3D soil/humus cap with overhanging turf lip (Roering et al. 1999), and
// lapse-rate-gated snow or compacted glacial ice/firn mantle (Wiscombe & Warren 1980; Warren 1982; docs/credits.md).
inline void depositSurficialMantle3DPrepared(
    const core::Vector3Double& worldPositionMeters, double radialLengthMeters, const core::Vector3Double& sphereMeters,
    double bedrockSignedDistanceMeters, const core::Vector3Double& safeGradientUnit, double upwardNormalComponent,
    double horizontalNormalComponent, const StratigraphicHorizonSample& horizonSample, float fractureProximity,
    const PreparedGeologicalColumnStack& preparedColumn, const detail::PreparedGeologicalRecipeConstants& constants,
    GeologicalFieldSample& sampleInOut, bool computeOptics = true, bool suppressCrevasseCarving = false,
    bool suppressNonIceMantle = false, detail::GeologicalDomainWarpLatticeCache* latticeCache = nullptr,
    const detail::PreparedColumnVolumeStackInvariants* columnInvariants = nullptr) noexcept {
    constexpr double environmentalLapseRateKelvinPerMeter = 0.0065;
    const double localMacroSlope =
        upwardNormalComponent > 1.0e-4 ? (horizontalNormalComponent / upwardNormalComponent) : 100.0;
    const double relativeElevationMeters =
        (radialLengthMeters - preparedColumn.planetRadiusMeters) - preparedColumn.baseMacroElevationMeters;
    const double localTemperatureKelvin =
        std::max(50.0, static_cast<double>(preparedColumn.surfaceTemperatureKelvin) -
                           environmentalLapseRateKelvinPerMeter * relativeElevationMeters);
    const double localFluidMask =
        detail::sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localSurfaceFluidMask));
    const double fluidExclusion = columnInvariants != nullptr
                                      ? columnInvariants->fluidExclusion
                                      : (1.0 - detail::evaluateHermiteSmoothStep(0.04, 0.28, localFluidMask));

    sampleInOut.signedDistanceMeters = detail::sanitizeFiniteDouble(bedrockSignedDistanceMeters, 0.0);
    sampleInOut.mantleCoverWeight = 0.0f;
    sampleInOut.surficialDepositKind = surficialDepositKindNone;
    sampleInOut.primaryMatterClass = horizonSample.primaryMatterClass;
    sampleInOut.secondaryMatterClass = horizonSample.secondaryMatterClass;
    sampleInOut.secondaryMatterBlend = horizonSample.secondaryMatterBlend;
    sampleInOut.linearAlbedoRgb = horizonSample.linearAlbedoRgb;
    sampleInOut.roughness = horizonSample.roughness;
    sampleInOut.temperatureKelvin = static_cast<float>(localTemperatureKelvin);

    // 5a. Exact unit-gradient ~35 deg angle-of-repose 3D talus scree wedge beneath steep cliff faces.
    if (!suppressNonIceMantle && constants.talusBudget > 1.0e-4 && fluidExclusion > 1.0e-4 &&
        localMacroSlope > constants.reposeSlopeTangent && horizontalNormalComponent > constants.sineRepose + 1.0e-4) {
        const double steepnessGate = detail::evaluateHermiteSmoothStep(
            constants.reposeSlopeTangent, 1.45 * constants.reposeSlopeTangent, localMacroSlope);
        const double clastSupply =
            0.85 +
            0.30 *
                std::max({detail::sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.effectiveBrittleDamage)),
                          static_cast<double>(fractureProximity),
                          detail::sanitizeClampedUnitDouble(
                              static_cast<double>(preparedColumn.localSurfaceDebrisCoverFraction))});
        const double wallShedding = constants.talusBenchPeriod > 1.0
                                        ? (1.0 - detail::evaluateHermiteSmoothStep(1.15, 1.85, localMacroSlope))
                                        : 1.0;
        const double maxTalusBaseMeters =
            constants.talusBudget * steepnessGate * wallShedding * clastSupply * fluidExclusion;
        if (maxTalusBaseMeters > 1.0e-4 && std::abs(sampleInOut.signedDistanceMeters) < maxTalusBaseMeters + 3.5) {
            const double coneScale =
                0.88 + 0.12 * detail::evaluateSmoothLatticeNoiseSignedCached(
                                  worldPositionMeters, 26.0, preparedColumn.planetSeed ^ 0x54414C555335ULL,
                                  latticeCache != nullptr ? &latticeCache->talusCache : nullptr);
            const double talusMeters = maxTalusBaseMeters * coneScale;
            const double talusBandGate =
                talusMeters > 1.0e-4
                    ? (1.0 - detail::evaluateHermiteSmoothStep(talusMeters + 1.5, talusMeters + 3.5,
                                                               std::abs(sampleInOut.signedDistanceMeters)))
                    : 0.0;
            if (talusMeters > 1.0e-4 && talusBandGate > 1.0e-6) {
                const double talusHeight = constants.talusBenchPeriod > 1.0
                                               ? std::clamp(relativeElevationMeters, -18.0, 18.0)
                                               : relativeElevationMeters;
                const double inverseHorizontal = 1.0 / horizontalNormalComponent;
                const double sineDifference =
                    horizontalNormalComponent * constants.cosineRepose - upwardNormalComponent * constants.sineRepose;
                const double reposePlane =
                    (constants.sineRepose * inverseHorizontal) * sampleInOut.signedDistanceMeters +
                    (sineDifference * inverseHorizontal) * talusHeight - 0.20 * talusMeters;
                const double cappedTalus = std::max(reposePlane, sampleInOut.signedDistanceMeters - talusMeters);
                const double unionSignedDistance =
                    detail::evaluatePolynomialSmoothMinimum(sampleInOut.signedDistanceMeters, cappedTalus, 0.18);
                const double talusAddition =
                    std::max(0.0, sampleInOut.signedDistanceMeters - unionSignedDistance) * talusBandGate;
                if (talusAddition > 1.0e-4) {
                    sampleInOut.signedDistanceMeters -= talusAddition;
                    if (computeOptics) {
                        const double weight =
                            detail::evaluateHermiteSmoothStep(0.02, std::max(0.25, 0.45 * talusMeters), talusAddition);
                        detail::blendSurficialMantleLayer(
                            weight, surficialDepositKindTalus, surfaceVolumetricTerrain::volumetricMatterTalusScree,
                            glm::mix(horizonSample.linearAlbedoRgb * 0.86f,
                                     surfaceExplorer::weatheredMaficRegolithAlbedoRgb, 0.25f),
                            0.90f, sampleInOut);
                    }
                }
            }
        }
    }

    // 5b. 3D SurfaceMantleCap soil/humus blanket + root-bound overhanging turf lip on weathered moderate slopes.
    if (!suppressNonIceMantle) {
        detail::depositSoilAndTurfMantleLayer3D(worldPositionMeters, localMacroSlope, localTemperatureKelvin,
                                                fluidExclusion, preparedColumn, constants, sampleInOut, computeOptics,
                                                latticeCache);
    }

    // 5c. Thermally gated 3D compacted glacial ice/firn mantle (with crevasse blue ice) OR leeward/ledge snow mantle.
    double snowIceCoverWeight = 0.0;
    if (constants.cryosphereIceCapMeters > 1.0e-4) {
        snowIceCoverWeight = detail::depositCryosphereIceMantleLayer3D(
            worldPositionMeters, sphereMeters, localMacroSlope, localTemperatureKelvin, fluidExclusion, preparedColumn,
            constants, sampleInOut, computeOptics, suppressCrevasseCarving, latticeCache);
    } else if (!suppressNonIceMantle) {
        const double availableSnowMeters =
            std::max(static_cast<double>(preparedColumn.snowThicknessMeters),
                     detail::evaluateHermiteSmoothStep(15.0, 140.0,
                                                       static_cast<double>(preparedColumn.glacialErosionDepthMeters)) *
                         0.75);
        if (constants.snowRecipeCapMeters > 1.0e-4 && availableSnowMeters > 1.0e-4 && fluidExclusion > 1.0e-4 &&
            localTemperatureKelvin < snowFreezingUpperTemperatureKelvin) {
            const double thermalRetention =
                1.0 - detail::evaluateHermiteSmoothStep(snowFreezingFullTemperatureKelvin,
                                                        snowFreezingUpperTemperatureKelvin, localTemperatureKelvin);
            const double maxSnowCapMeters =
                std::min(constants.snowRecipeCapMeters, availableSnowMeters) * thermalRetention * fluidExclusion;
            if (maxSnowCapMeters > 1.0e-4 && std::abs(sampleInOut.signedDistanceMeters) < maxSnowCapMeters + 2.8) {
                const double slopeRetention =
                    1.0 - detail::evaluateHermiteSmoothStep(snowCapSheddingSlopeLowerGradient,
                                                            snowCapSheddingSlopeUpperGradient, localMacroSlope);
                const double hardLedgeShelter =
                    detail::evaluateHermiteSmoothStep(geologicalStackHardBedHardnessThreshold, 0.88,
                                                      static_cast<double>(horizonSample.layerHardness)) *
                    detail::evaluateHermiteSmoothStep(0.35, 0.70, upwardNormalComponent);
                const double windLeewardFactor =
                    1.0 +
                    0.35 *
                        detail::sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.windAnisotropyStrength)) *
                        std::clamp(core::computeDotProduct(safeGradientUnit, preparedColumn.prevailingWindAxisUnit),
                                   -1.0, 1.0);
                const double driftNoise = detail::evaluateSmoothLatticeNoiseSignedCached(
                    worldPositionMeters, 16.0, preparedColumn.planetSeed ^ 0x534E4F574452ULL,
                    latticeCache != nullptr ? &latticeCache->snowCrevasseCache : nullptr);
                const double rawSnowMeters =
                    maxSnowCapMeters * std::clamp(std::max(slopeRetention, 0.45 * hardLedgeShelter) *
                                                      (0.70 + 0.30 * driftNoise) * windLeewardFactor,
                                                  0.0, 1.0);
                snowIceCoverWeight = detail::applySurfaceMantleCapLayer(
                    rawSnowMeters, snowCapFullOpticalThicknessMeters, 2.8, surficialDepositKindSnowMantle,
                    surfaceVolumetricTerrain::volumetricMatterSnowFirn, snowCapLinearAlbedoRgb, snowCapSurfaceRoughness,
                    sampleInOut, computeOptics);
            }
        }
    }

    if (!computeOptics) {
        return;
    }

    // 5d. Transported angular moraine / breccia / cobble-bar surficial debris attribution over shallow slopes.
    const double debrisCover =
        detail::sanitizeClampedUnitDouble(static_cast<double>(preparedColumn.localSurfaceDebrisCoverFraction)) *
        fluidExclusion;
    if (!suppressNonIceMantle && debrisCover > 0.08) {
        const double debrisWeight = detail::evaluateHermiteSmoothStep(0.08, 0.55, debrisCover);
        const bool isWetCobbleBar = static_cast<double>(preparedColumn.localSurfaceFluidWetness) > 0.42 &&
                                    localTemperatureKelvin >= wetnessFreezingFloorTemperatureKelvin;
        const glm::vec3 debrisRgb = isWetCobbleBar
                                        ? glm::vec3{0.16f, 0.14f, 0.12f}
                                        : glm::mix(horizonSample.linearAlbedoRgb * 0.72f,
                                                   surfaceExplorer::darkFracturedGneissAlbedoRgb * 0.62f, 0.48f);
        detail::blendSurficialMantleLayer(debrisWeight, surficialDepositKindTalus,
                                          surfaceVolumetricTerrain::volumetricMatterTalusScree, debrisRgb,
                                          isWetCobbleBar ? 0.34f : 0.90f, sampleInOut);
        snowIceCoverWeight *= (1.0 - debrisWeight);
    }

    // 5e. Lekner & Dorf (1988) wet-surface darkening + continuous precipitate-clarity submerged aquatic bed scattering.
    double effectiveWetness = 0.0;
    if (localTemperatureKelvin >= wetnessFreezingFloorTemperatureKelvin &&
        localTemperatureKelvin < liquidWaterSupercriticalCutoffKelvin) {
        const double combinedWetSource = std::max(static_cast<double>(preparedColumn.liveWetnessFraction),
                                                  static_cast<double>(preparedColumn.localSurfaceFluidWetness));
        effectiveWetness = std::clamp(combinedWetSource * (1.0 - snowIceCoverWeight), 0.0, 1.0);
        if (effectiveWetness > 1.0e-4) {
            sampleInOut.linearAlbedoRgb =
                surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(sampleInOut.linearAlbedoRgb, effectiveWetness);
            sampleInOut.roughness =
                std::max(wetSurfaceMinimumRoughness,
                         sampleInOut.roughness - wetSurfaceRoughnessReduction * static_cast<float>(effectiveWetness));
        }
        if (localFluidMask > 0.05) {
            const float submergedBlend =
                static_cast<float>(detail::evaluateHermiteSmoothStep(0.05, 0.75, localFluidMask));
            const float clarityBlend = static_cast<float>(constants.precipitateAquaticClarityWeight);
            const glm::vec3 aquaticBedTintRgb =
                glm::mix(glm::vec3{0.075f, 0.145f, 0.118f}, glm::vec3{0.085f, 0.44f, 0.49f}, clarityBlend);
            sampleInOut.linearAlbedoRgb =
                glm::mix(sampleInOut.linearAlbedoRgb, aquaticBedTintRgb, 0.78f * submergedBlend);
            sampleInOut.roughness = std::lerp(sampleInOut.roughness, 0.08f, submergedBlend);
            effectiveWetness = std::max(effectiveWetness, static_cast<double>(submergedBlend));
        }
    }
    sampleInOut.linearAlbedoRgb = detail::sanitizeLinearAlbedoRgb(sampleInOut.linearAlbedoRgb);
    sampleInOut.roughness = std::clamp(sampleInOut.roughness, 0.06f, 0.98f);
    sampleInOut.wetness = static_cast<float>(effectiveWetness);
}

} // namespace derivean::engine::terrainArchetypes
