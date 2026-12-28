#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricPlanetBasis.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct VolumetricTerrainLayerBreakdown {
    double signedDistanceMeters = 1.0;
    double stratigraphicCoordinateMeters = 0.0;
    double bedResistance = 0.5;
    double stratigraphicBandPhase = 0.5;
    double cliffWeight = 0.0;
    double fractureCarveWeight = 0.0;
    double talusWeight = 0.0;
    double effectiveSoilThicknessMeters = 0.0;
    double depthBelowSoilTopMeters = 0.0;
    double crackCarveFraction = 0.0;
    double glacierThicknessMeters = 0.0;
    double glacierCrevasseFraction = 0.0;
    double snowLayerThicknessMeters = 0.0;
    double depthBelowSnowTopMeters = 0.0;
    double rockUpwardNormalEstimate = 1.0;
};

// Evaluates the authoritative 3D volumetric terrain signed distance and surficial layers (StratifiedMatterVolume
// multi-span solids, brittle fracture clefts, talus scree, cohesive clay desiccation cracks, glacier crevasses, and
// repose-limited snowpack) with zero tacked-on 1D periodic contour waves.
[[nodiscard]] inline VolumetricTerrainLayerBreakdown evaluatePreparedVolumetricLayers(
    const PreparedVolumetricColumn& prepared, glm::dvec3 pointChartMeters, bool computeMetadata = true) noexcept {
    VolumetricTerrainLayerBreakdown layers{};
    const double elevationMeters = pointChartMeters.y;
    const double elevationOffsetMeters = elevationMeters - prepared.solidBedElevationMeters;
    layers.effectiveSoilThicknessMeters = prepared.effectiveSoilThicknessMeters;
    layers.depthBelowSoilTopMeters = std::max(0.0, prepared.solidBedElevationMeters - elevationMeters);
    layers.bedResistance = std::clamp(prepared.bedResistance, 0.0, 1.0);
    layers.stratigraphicBandPhase = std::clamp(0.5 + 0.5 * prepared.compositionBias, 0.0, 1.0);
    layers.cliffWeight = prepared.cliffWeight;
    layers.rockUpwardNormalEstimate = prepared.cosineSlope;
    if (computeMetadata) {
        layers.stratigraphicCoordinateMeters =
            elevationMeters + prepared.beddingDipOffsetMeters + prepared.tectonicFoldWarpMeters;
    }
    if (prepared.sculptingWeight <= 1.0e-6) {
        layers.signedDistanceMeters = blendSignedDistanceWithStratifiedTiles(
            prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount, prepared.surfaceDirectionUnit,
            elevationMeters, elevationOffsetMeters);
        return layers;
    }

    const double baseDistance = elevationOffsetMeters * prepared.cosineSlope;
    double signedDistance = baseDistance;

    if (prepared.fractureActivity > 1.0e-3) {
        const double fractureAttachment = 1.0 - simulation::math::evaluateSmoothStep(-0.10, 0.35, baseDistance);
        if (fractureAttachment > 1.0e-4) {
            const VolumetricPlanetBasisProjection basis =
                projectPlanetFixedBasis(prepared.planetFixedSurfaceMeters, prepared.surfaceDirectionUnit);
            const double verticalWarp = 0.22 * fastVolumetricSineRadians(0.38 * elevationMeters);
            const double axisZeroCoordinate =
                basis.axisZeroMeters + prepared.fractureHorizontalWarpMeters + verticalWarp;
            const double axisOneCoordinate = basis.axisOneMeters - 0.75 * prepared.fractureHorizontalWarpMeters +
                                             0.45 * elevationMeters - 0.75 * verticalWarp;
            const double axisTwoCoordinate = basis.axisTwoMeters + 0.60 * prepared.fractureHorizontalWarpMeters -
                                             0.35 * elevationMeters + 0.60 * verticalWarp;
            const double cleftFactor =
                evaluatePlanetFixedFractureCleftFactor(axisZeroCoordinate, axisOneCoordinate, axisTwoCoordinate,
                                                       basis.weightZero, basis.weightOne, basis.weightTwo);
            layers.fractureCarveWeight = cleftFactor * prepared.fractureActivity * fractureAttachment;
            signedDistance += layers.fractureCarveWeight * volumetricMaximumFractureCarveDepthMeters;
        }
    }

    layers.talusWeight = prepared.talusWeight;
    if (prepared.talusWeight > 1.0e-3) {
        const double talusAttachment = 1.0 - simulation::math::evaluateSmoothStep(0.25, 0.95, std::abs(baseDistance));
        if (talusAttachment > 1.0e-4) {
            const double clastRelief = evaluateAngularTalusRubbleField(
                prepared.planetFixedSurfaceMeters, elevationMeters, prepared.planetSeed ^ 0xBB67AE8584CAA73BULL);
            signedDistance -=
                prepared.talusWeight * talusAttachment * (0.08 + volumetricMaximumTalusReliefMeters * clastRelief);
        }
    }

    layers.crackCarveFraction = prepared.clayCrackCarveFraction;
    if (prepared.clayCrackCarveDepthMeters > 0.0) {
        signedDistance += prepared.clayCrackCarveDepthMeters * prepared.cosineSlope;
    }

    layers.glacierThicknessMeters = prepared.glacierThicknessMeters;
    layers.glacierCrevasseFraction = prepared.glacierCrevasseFraction;
    if (prepared.glacierEffectiveThicknessMeters > 0.02) {
        signedDistance -= prepared.glacierEffectiveThicknessMeters * std::max(0.25, prepared.cosineSlope);
    }

    if (prepared.snowThicknessScaleMeters > 0.005) {
        const double snowReposeWeight = simulation::math::evaluateSmoothStep(volumetricSnowSheddingLowerUpwardNormal,
                                                                             volumetricSnowSheddingUpperUpwardNormal,
                                                                             layers.rockUpwardNormalEstimate);
        const double snowAttachment =
            1.0 - simulation::math::evaluateSmoothStep(0.10, 1.05, std::max(0.0, signedDistance));
        layers.snowLayerThicknessMeters = prepared.snowThicknessScaleMeters * snowReposeWeight * snowAttachment;
        if (layers.snowLayerThicknessMeters > 0.005) {
            const double snowTopElevationMeters =
                prepared.solidBedElevationMeters + prepared.glacierThicknessMeters + layers.snowLayerThicknessMeters;
            layers.depthBelowSnowTopMeters = std::max(0.0, snowTopElevationMeters - elevationMeters);
            signedDistance -= layers.snowLayerThicknessMeters * std::max(0.35, layers.rockUpwardNormalEstimate);
        }
    }

    layers.signedDistanceMeters =
        blendSignedDistanceWithStratifiedTiles(prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount,
                                               prepared.surfaceDirectionUnit, elevationMeters, signedDistance);
    return layers;
}

[[nodiscard]] inline VolumetricTerrainLayerBreakdown evaluateVolumetricTerrainLayers(
    const VolumetricTerrainColumnContext& column, glm::dvec3 pointChartMeters) noexcept {
    const PreparedVolumetricColumn prepared = prepareVolumetricColumn(column);
    return evaluatePreparedVolumetricLayers(prepared, pointChartMeters);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
