#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricPlanetBasis.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "vector/schema/Vector3Double.hpp"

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
    double talusWeight = 0.0;
    double effectiveSoilThicknessMeters = 0.0;
    double depthBelowSoilTopMeters = 0.0;
    double glacierThicknessMeters = 0.0;
    double snowLayerThicknessMeters = 0.0;
    double depthBelowSnowTopMeters = 0.0;
    double rockUpwardNormalEstimate = 1.0;
};

// Evaluates the authoritative 3D volumetric terrain signed distance and surficial layers (StratifiedMatterVolume
// multi-span solids, talus scree, glacier ice, and repose-limited snowpack) with zero periodic waffle clefts or
// procedural Voronoi cracks.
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
    if (prepared.hasThreeDimensionalLandArchetype) {
        double signedDistance = elevationOffsetMeters * prepared.cosineSlope;
        if (prepared.archetypeThreeDimensionalDetailAmplitudeMeters > 1.0e-5 &&
            prepared.archetypeWorldContext != nullptr && prepared.archetypeRegionalWeights != nullptr) {
            const glm::dvec3 queryWorld =
                prepared.planetFixedSurfaceMeters + prepared.surfaceDirectionUnit * elevationMeters;
            signedDistance += terrainArchetypes::evaluateArchetypeThreeDimensionalSignedDistanceDelta(
                core::Vector3Double{queryWorld.x, queryWorld.y, queryWorld.z}, elevationMeters,
                prepared.solidBedElevationMeters, *prepared.archetypeWorldContext, *prepared.archetypeRegionalWeights,
                prepared.archetypeHorizontalFilterWidthMeters);
        }
        layers.signedDistanceMeters = blendSignedDistanceWithStratifiedTiles(
            prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount, prepared.surfaceDirectionUnit,
            elevationMeters, signedDistance);
        return layers;
    }
    if (prepared.sculptingWeight <= 1.0e-6) {
        layers.signedDistanceMeters = blendSignedDistanceWithStratifiedTiles(
            prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount, prepared.surfaceDirectionUnit,
            elevationMeters, elevationOffsetMeters);
        return layers;
    }

    const double baseDistance = elevationOffsetMeters * prepared.cosineSlope;
    double signedDistance = baseDistance;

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

    layers.glacierThicknessMeters = prepared.glacierThicknessMeters;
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

// Unified prepared-column signed distance query routing active 3D VolumeStack columns through the exact 5-pass stack
// (with stratified tile blending) so player foot support, multi-span arch air-clearance, and Jolt collision agree.
[[nodiscard]] inline double evaluatePreparedVolumetricSignedDistanceMeters(const VolumetricTerrainColumnContext& column,
                                                                           const PreparedVolumetricColumn& prepared,
                                                                           glm::dvec3 pointChartMeters) noexcept {
    if (prepared.geologicalColumnStack != nullptr && prepared.geologicalStackRecipe != nullptr &&
        prepared.geologicalStackWeight > 1.0e-5) {
        const core::Vector3Double macroGradientUnit = computeVolumetricMacroWorldGradientUnit(
            prepared.surfaceDirectionUnit, column.chartEastUnit, column.chartSouthUnit, prepared.macroGradientEast,
            prepared.macroGradientSouth, prepared.cosineSlope);
        const double baseSignedDistance =
            (pointChartMeters.y - prepared.solidBedElevationMeters) * prepared.cosineSlope;
        const glm::dvec3 queryWorld =
            prepared.planetFixedSurfaceMeters + prepared.surfaceDirectionUnit * pointChartMeters.y;
        const double stackDistance = evaluateVolumetricGeologicalStackSignedDistanceMeters(
            core::Vector3Double{queryWorld.x, queryWorld.y, queryWorld.z}, baseSignedDistance, macroGradientUnit,
            *prepared.geologicalColumnStack, *prepared.geologicalStackRecipe, prepared.geologicalStackWeight,
            prepared.archetypeHorizontalFilterWidthMeters);
        return blendSignedDistanceWithStratifiedTiles(prepared.stratifiedContinuumTiles,
                                                      prepared.stratifiedContinuumTileCount,
                                                      prepared.surfaceDirectionUnit, pointChartMeters.y, stackDistance);
    }
    return evaluatePreparedVolumetricLayers(prepared, pointChartMeters, false).signedDistanceMeters;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
