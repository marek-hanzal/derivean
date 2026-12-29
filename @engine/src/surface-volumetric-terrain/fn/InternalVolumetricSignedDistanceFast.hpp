#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricPlanetBasis.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/schema/ArchetypeThreeDimensionalColumnCache.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Elevation-constant sine/cosine pairs precomputed once per vertical Y slice (19 levels per brick) so 19^3 corner
// evaluations replace per-corner periodic trigonometric calls with exact angle-addition multiply-adds.
struct HoistedElevationAngleBasis {
    double elevationMeters = 0.0;
    double talusVerticalOneSine = 0.0;
    double talusVerticalOneCosine = 1.0;
    double talusVerticalTwoSine = 0.0;
    double talusVerticalTwoCosine = 1.0;
};

[[nodiscard]] inline HoistedElevationAngleBasis buildHoistedElevationAngleBasis(double elevationMeters) noexcept {
    const double talusOneAngle = 0.85 * elevationMeters;
    const double talusTwoAngle = 1.05 * elevationMeters;
    return HoistedElevationAngleBasis{
        .elevationMeters = elevationMeters,
        .talusVerticalOneSine = fastVolumetricSineRadians(talusOneAngle),
        .talusVerticalOneCosine = fastVolumetricCosineRadians(talusOneAngle),
        .talusVerticalTwoSine = fastVolumetricSineRadians(talusTwoAngle),
        .talusVerticalTwoCosine = fastVolumetricCosineRadians(talusTwoAngle),
    };
}

// Column-constant planet-fixed geometric and trigonometric projections precomputed once per column before sweeping Y.
struct HoistedColumnVerticalProjection {
    double talusPhaseOneSine = 0.0;
    double talusPhaseOneCosine = 1.0;
    double talusPhaseTwoSine = 0.0;
    double talusPhaseTwoCosine = 1.0;
    double constantSurfaceShiftMeters = 0.0;
    core::Vector3Double macroWorldGradientUnit{0.0, 1.0, 0.0};
};

[[nodiscard]] inline HoistedColumnVerticalProjection buildHoistedColumnVerticalProjection(
    const PreparedVolumetricColumn& prepared, const glm::dvec3& chartEastUnit = {1.0, 0.0, 0.0},
    const glm::dvec3& chartSouthUnit = {0.0, 0.0, 1.0}) noexcept {
    const double glacierShiftMeters =
        prepared.glacierEffectiveThicknessMeters > 0.02
            ? (prepared.glacierEffectiveThicknessMeters * std::max(0.25, prepared.cosineSlope))
            : 0.0;
    HoistedColumnVerticalProjection projection{
        .constantSurfaceShiftMeters = -glacierShiftMeters,
        .macroWorldGradientUnit = computeVolumetricMacroWorldGradientUnit(
            prepared.surfaceDirectionUnit, chartEastUnit, chartSouthUnit, prepared.macroGradientEast,
            prepared.macroGradientSouth, prepared.cosineSlope),
    };
    if (prepared.sculptingWeight <= 1.0e-6) {
        return projection;
    }
    if (prepared.talusWeight > 1.0e-3) {
        const std::uint64_t talusSeed = prepared.planetSeed ^ 0xBB67AE8584CAA73BULL;
        const double talusPhaseOne = glm::dot(prepared.planetFixedSurfaceMeters, volumetricTalusCleavageVectorOne) +
                                     static_cast<double>(talusSeed & 0xFFFFULL) * 0.0001;
        const double talusPhaseTwo = glm::dot(prepared.planetFixedSurfaceMeters, volumetricTalusCleavageVectorTwo) +
                                     static_cast<double>((talusSeed >> 16U) & 0xFFFFULL) * 0.0001;
        projection.talusPhaseOneSine = fastVolumetricSineRadians(talusPhaseOne);
        projection.talusPhaseOneCosine = fastVolumetricCosineRadians(talusPhaseOne);
        projection.talusPhaseTwoSine = fastVolumetricSineRadians(talusPhaseTwo);
        projection.talusPhaseTwoCosine = fastVolumetricCosineRadians(talusPhaseTwo);
    }
    return projection;
}

// Pure macro scalar signed distance evaluator without stratified continuum tile blending so callers with hoisted
// stratified column blends can combine macro and tile distances without repeating 19x sphere projections.
[[nodiscard]] inline double evaluatePreparedVolumetricMacroSignedDistanceFast(
    const PreparedVolumetricColumn& prepared, const HoistedColumnVerticalProjection& projection,
    const HoistedElevationAngleBasis& level) noexcept {
    const double elevationOffsetMeters = level.elevationMeters - prepared.solidBedElevationMeters;
    if (prepared.hasThreeDimensionalLandArchetype) {
        double signedDistance = elevationOffsetMeters * prepared.cosineSlope;
        if (prepared.archetypeThreeDimensionalDetailAmplitudeMeters > 1.0e-5) {
            const glm::dvec3 queryWorld =
                prepared.planetFixedSurfaceMeters + prepared.surfaceDirectionUnit * level.elevationMeters;
            signedDistance += terrainArchetypes::evaluateArchetypeThreeDimensionalSignedDistanceDelta(
                core::Vector3Double{queryWorld.x, queryWorld.y, queryWorld.z}, level.elevationMeters,
                prepared.solidBedElevationMeters, prepared.archetypeWorldContext, prepared.archetypeRegionalWeights,
                prepared.archetypeHorizontalFilterWidthMeters);
        }
        return signedDistance;
    }
    if (prepared.sculptingWeight <= 1.0e-6) {
        return elevationOffsetMeters;
    }

    const double baseDistance = elevationOffsetMeters * prepared.cosineSlope;
    double signedDistance = baseDistance + projection.constantSurfaceShiftMeters;

    if (prepared.talusWeight > 1.0e-3 && std::abs(baseDistance) < 0.95) {
        const double talusAttachment = 1.0 - simulation::math::evaluateSmoothStep(0.25, 0.95, std::abs(baseDistance));
        if (talusAttachment > 1.0e-4) {
            const double waveOne = std::abs(projection.talusPhaseOneSine * level.talusVerticalOneCosine +
                                            projection.talusPhaseOneCosine * level.talusVerticalOneSine);
            const double waveTwo = std::abs(projection.talusPhaseTwoSine * level.talusVerticalTwoCosine +
                                            projection.talusPhaseTwoCosine * level.talusVerticalTwoSine);
            const double facet = 1.0 - 0.5 * (waveOne + waveTwo);
            const double clastRelief = std::clamp(facet * facet, 0.0, 1.0);
            signedDistance -=
                prepared.talusWeight * talusAttachment * (0.08 + volumetricMaximumTalusReliefMeters * clastRelief);
        }
    }

    if (prepared.snowThicknessScaleMeters > 0.005) {
        const double rockUpwardNormalEstimate = prepared.cosineSlope;
        const double snowReposeWeight = simulation::math::evaluateSmoothStep(
            volumetricSnowSheddingLowerUpwardNormal, volumetricSnowSheddingUpperUpwardNormal, rockUpwardNormalEstimate);
        const double snowAttachment =
            1.0 - simulation::math::evaluateSmoothStep(0.10, 1.05, std::max(0.0, signedDistance));
        const double snowLayerThicknessMeters = prepared.snowThicknessScaleMeters * snowReposeWeight * snowAttachment;
        if (snowLayerThicknessMeters > 0.005) {
            signedDistance -= snowLayerThicknessMeters * std::max(0.35, rockUpwardNormalEstimate);
        }
    }

    return signedDistance;
}

// Fast scalar-only signed distance evaluator matching evaluatePreparedVolumetricLayers().signedDistanceMeters without
// allocating or evaluating per-corner periodic trigonometry during the 19^3 Dual Contouring corner sweep.
[[nodiscard]] inline double evaluatePreparedVolumetricSignedDistanceFast(
    const PreparedVolumetricColumn& prepared, const HoistedColumnVerticalProjection& projection,
    const HoistedElevationAngleBasis& level) noexcept {
    const double macroSignedDistance = evaluatePreparedVolumetricMacroSignedDistanceFast(prepared, projection, level);
    return blendSignedDistanceWithStratifiedTiles(prepared.stratifiedContinuumTiles,
                                                  prepared.stratifiedContinuumTileCount, prepared.surfaceDirectionUnit,
                                                  level.elevationMeters, macroSignedDistance);
}

// Fast scalar-only column macro distance using precomputed 2D archetype caches and exact zero-crossing + AO stencil
// envelope skipping (outside |base| > maxDelta + 3*h, sign and adjacent AO probes are guaranteed unaffected).
[[nodiscard]] inline double evaluateHoistedVolumetricColumnMacroDistanceFast(
    const PreparedVolumetricColumn& prepared, const HoistedColumnVerticalProjection& projection,
    const HoistedElevationAngleBasis& level,
    const terrainArchetypes::ArchetypeThreeDimensionalColumnCache& archetypeCache,
    bool activeLandThreeDimensionalDetail, bool flatBypass, double minimumActiveY, double maximumActiveY,
    double envelopePaddingMeters) noexcept {
    const double elevationMeters = level.elevationMeters;
    const double elevationOffset = elevationMeters - prepared.solidBedElevationMeters;
    if (flatBypass) {
        return prepared.hasThreeDimensionalLandArchetype ? (elevationOffset * prepared.cosineSlope) : elevationOffset;
    }
    const double slopedDistance = elevationOffset * prepared.cosineSlope;
    if (elevationMeters < minimumActiveY || elevationMeters > maximumActiveY) {
        return slopedDistance;
    }
    if (prepared.geologicalColumnStack != nullptr && prepared.geologicalStackRecipe != nullptr &&
        prepared.geologicalStackWeight > 1.0e-5) {
        const glm::dvec3 queryWorld =
            prepared.planetFixedSurfaceMeters + prepared.surfaceDirectionUnit * elevationMeters;
        return evaluateVolumetricGeologicalStackSignedDistanceMeters(
            core::Vector3Double{queryWorld.x, queryWorld.y, queryWorld.z}, slopedDistance,
            projection.macroWorldGradientUnit, *prepared.geologicalColumnStack, *prepared.geologicalStackRecipe,
            prepared.geologicalStackWeight, prepared.archetypeHorizontalFilterWidthMeters);
    }
    if (activeLandThreeDimensionalDetail) {
        const double windowWeight = 1.0 - simulation::math::evaluateSmoothStep(archetypeCache.surfaceWindowInnerMeters,
                                                                               archetypeCache.surfaceWindowOuterMeters,
                                                                               std::abs(elevationOffset));
        if (std::abs(slopedDistance) > archetypeCache.maximumDeltaBoundMeters * windowWeight + envelopePaddingMeters) {
            return slopedDistance;
        }
        const glm::dvec3 queryWorld =
            prepared.planetFixedSurfaceMeters + prepared.surfaceDirectionUnit * elevationMeters;
        return slopedDistance + terrainArchetypes::evaluateArchetypeThreeDimensionalSignedDistanceDeltaCached(
                                    {queryWorld.x, queryWorld.y, queryWorld.z}, elevationMeters,
                                    prepared.solidBedElevationMeters, archetypeCache);
    }
    return prepared.hasThreeDimensionalLandArchetype
               ? slopedDistance
               : evaluatePreparedVolumetricMacroSignedDistanceFast(prepared, projection, level);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
