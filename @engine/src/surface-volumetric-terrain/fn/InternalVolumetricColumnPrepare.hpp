#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricArchetypeEvaluation.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricRegionalCoupling.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Compact column-hoisted 3D sculpting state precomputed once per planet-fixed column to eliminate redundant per-Y
// smoothstep and slope recomputation during 18^3 Dual Contouring brick sampling.
struct PreparedVolumetricColumn {
    glm::dvec3 planetFixedSurfaceMeters{0.0, 0.0, 0.0};
    glm::dvec3 surfaceDirectionUnit{0.0, 1.0, 0.0};
    double solidBedElevationMeters = 0.0;
    double macroGradientEast = 0.0;
    double macroGradientSouth = 0.0;
    double cosineSlope = 1.0;
    double sineSlope = 0.0;
    double beddingDipOffsetMeters = 0.0;
    double tectonicFoldWarpMeters = 0.0;
    double compositionBias = 0.0;
    double bedResistance = 0.5;
    double cliffWeight = 0.0;
    double fractureActivity = 0.0;
    double talusWeight = 0.0;
    double effectiveSoilThicknessMeters = 0.0;
    double glacierThicknessMeters = 0.0;
    double glacierEffectiveThicknessMeters = 0.0;
    double snowThicknessScaleMeters = 0.0;
    double activeUndercutExtentMeters = 0.5;
    double activeOverhangExtentMeters = 0.5;
    double sculptingWeight = 1.0;
    bool isArchetypeFallbackGrey = false;
    bool hasThreeDimensionalLandArchetype = false;
    double archetypeHorizontalFilterWidthMeters = 0.25;
    double archetypeThreeDimensionalDetailAmplitudeMeters = 0.0;
    const terrainArchetypes::GeologicalStackRecipe* geologicalStackRecipe = nullptr;
    const terrainArchetypes::PreparedGeologicalColumnStack* geologicalColumnStack = nullptr;
    double geologicalStackWeight = 0.0;
    terrainArchetypes::WorldArchetypeContext archetypeWorldContext{};
    terrainArchetypes::RegionalArchetypeWeights archetypeRegionalWeights{};
    StratifiedTilePointerArray stratifiedContinuumTiles{};
    std::uint8_t stratifiedContinuumTileCount = 0U;
    std::uint64_t planetSeed = volumetricDefaultPlanetSeed;
};

[[nodiscard]] inline PreparedVolumetricColumn prepareVolumetricColumn(
    const VolumetricTerrainColumnContext& column,
    const terrainArchetypes::PreparedGeologicalColumnStack* preparedGeologicalStack = nullptr) noexcept {
    PreparedVolumetricColumn prepared{};
    prepared.planetFixedSurfaceMeters = column.planetFixedSurfaceMeters;
    prepared.surfaceDirectionUnit = column.surfaceDirectionUnit;
    prepared.solidBedElevationMeters = column.solidBedElevationMeters;
    for (std::uint8_t index = 0U; index < column.stratifiedContinuumTiles.tileCount; ++index) {
        const auto& tile = column.stratifiedContinuumTiles.tiles[index];
        if (tile && tile->active) {
            prepared.stratifiedContinuumTiles[prepared.stratifiedContinuumTileCount++] = tile.get();
        }
    }
    prepared.macroGradientEast = column.macroGradientEast;
    prepared.macroGradientSouth = column.macroGradientSouth;
    const double abyssalSculptSuppression =
        (column.hasWater && !column.consolidatedSeaIce)
            ? (1.0 - simulation::math::evaluateSmoothStep(volumetricAbyssalSeabedBlendStartDepthMeters,
                                                          volumetricOpaqueSeabedMaximumDepthMeters,
                                                          column.waterDepthMeters))
            : 1.0;
    const double liveEditSculptSuppression = column.overriddenByLiveSurfaceEdit ? 0.0 : 1.0;
    prepared.isArchetypeFallbackGrey = column.isArchetypeFallbackGrey;
    prepared.hasThreeDimensionalLandArchetype = !column.overriddenByLiveSurfaceEdit &&
                                                !column.isArchetypeFallbackGrey &&
                                                isLandArchetypeIdentifier(column.primaryArchetype);
    const double horizontalSlope = std::hypot(column.macroGradientEast, column.macroGradientSouth);
    prepared.cosineSlope = 1.0 / std::sqrt(1.0 + horizontalSlope * horizontalSlope);
    prepared.sineSlope = horizontalSlope * prepared.cosineSlope;
    prepared.planetSeed = column.planetSeed != 0U ? column.planetSeed : volumetricDefaultPlanetSeed;

    if (column.hasGeologicalStackRecipe && column.geologicalStackRecipeWeight > 1.0e-5f &&
        preparedGeologicalStack != nullptr && !column.overriddenByLiveSurfaceEdit &&
        !column.hasAuthoritativeMoltenSurface) {
        prepared.sculptingWeight = 0.0;
        prepared.geologicalStackRecipe = &column.geologicalStackRecipe;
        prepared.geologicalColumnStack = preparedGeologicalStack;
        prepared.geologicalStackWeight = std::clamp(static_cast<double>(column.geologicalStackRecipeWeight), 0.0, 1.0);
        prepared.archetypeWorldContext = column.archetypeWorldContext;
        prepared.archetypeRegionalWeights = column.archetypeRegionalWeights;
        prepared.archetypeHorizontalFilterWidthMeters = std::max(column.voxelFilterWidthMeters, 0.25);
        const GeologicalStackVerticalExtent stackExtent = computeGeologicalVolumeStackVerticalExtentMeters(
            column.geologicalStackRecipe, prepared.archetypeHorizontalFilterWidthMeters, prepared.cosineSlope);
        prepared.activeUndercutExtentMeters = stackExtent.undercutMeters;
        prepared.activeOverhangExtentMeters = stackExtent.overhangMeters;
        expandColumnExtentsForStratifiedTiles(prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount,
                                              prepared.solidBedElevationMeters, prepared.activeUndercutExtentMeters,
                                              prepared.activeOverhangExtentMeters);
        return prepared;
    }

    if (prepared.hasThreeDimensionalLandArchetype) {
        prepared.sculptingWeight = 0.0;
        prepared.archetypeWorldContext = column.archetypeWorldContext;
        prepared.archetypeRegionalWeights = column.archetypeRegionalWeights;
        prepared.archetypeHorizontalFilterWidthMeters = std::max(column.voxelFilterWidthMeters, 0.25);
        prepared.archetypeThreeDimensionalDetailAmplitudeMeters =
            std::max(0.0, static_cast<double>(column.archetypeThreeDimensionalDetailAmplitudeMeters));
        const double inverseCosineSlope = 1.0 / std::max(prepared.cosineSlope, 0.25);
        const double detailExtentMeters =
            std::min(prepared.archetypeThreeDimensionalDetailAmplitudeMeters * inverseCosineSlope,
                     computeLandArchetypeVerticalWindowCeilingMeters(column.primaryArchetype));
        prepared.activeUndercutExtentMeters = 0.50 + detailExtentMeters;
        prepared.activeOverhangExtentMeters = 0.50 + detailExtentMeters;
        expandColumnExtentsForStratifiedTiles(prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount,
                                              prepared.solidBedElevationMeters, prepared.activeUndercutExtentMeters,
                                              prepared.activeOverhangExtentMeters);
        return prepared;
    }

    // Raw grey Fallback and Era-1 ocean archetypes emit pure VolumeChannel SDF without procedural rock/talus/snow.
    const double archetypeSculptingSuppression =
        (column.isArchetypeFallbackGrey ||
         column.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean ||
         column.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::LiquidWaterOcean)
            ? 0.0
            : 1.0;
    prepared.sculptingWeight =
        std::clamp(column.sculptingLevelOfDetailWeight * column.moltenSuppressionWeight * abyssalSculptSuppression *
                       liveEditSculptSuppression * archetypeSculptingSuppression,
                   0.0, 1.0);

    // Keep material soil thickness independent of LOD sculpting weight so soil/vegetation shading stays seamless
    // across the 64 m -> 128 m LOD boundary and 1,536 m heightfield handoff.
    const double soilSlopeRetention =
        1.0 - simulation::math::evaluateSmoothStep(volumetricSoilSheddingLowerSlope, volumetricSoilSheddingUpperSlope,
                                                   horizontalSlope);
    prepared.effectiveSoilThicknessMeters = column.soilThicknessMeters * soilSlopeRetention;
    if (prepared.sculptingWeight <= 1.0e-6) {
        expandColumnExtentsForStratifiedTiles(prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount,
                                              prepared.solidBedElevationMeters, prepared.activeUndercutExtentMeters,
                                              prepared.activeOverhangExtentMeters);
        return prepared;
    }

    prepared.beddingDipOffsetMeters = column.beddingDipOffsetMeters;
    prepared.tectonicFoldWarpMeters = column.tectonicFoldWarpMeters;
    const VolumetricBedrockSculptingDrives rockDrives =
        computeVolumetricBedrockSculptingDrives(column, horizontalSlope, prepared.sculptingWeight);
    prepared.compositionBias = rockDrives.compositionBias;
    prepared.bedResistance = rockDrives.bedResistance;
    prepared.cliffWeight = rockDrives.cliffWeight;
    prepared.fractureActivity = prepared.stratifiedContinuumTileCount > 0U ? 0.0 : rockDrives.fractureActivity;
    prepared.talusWeight = rockDrives.talusWeight;

    const double glacierSlopeRetention =
        1.0 - simulation::math::evaluateSmoothStep(volumetricGlacierSheddingLowerSlope,
                                                   volumetricGlacierSheddingUpperSlope, horizontalSlope);
    prepared.glacierThicknessMeters =
        column.glacialBlueIceThicknessMeters * glacierSlopeRetention * prepared.sculptingWeight;
    prepared.glacierEffectiveThicknessMeters = prepared.glacierThicknessMeters;

    prepared.snowThicknessScaleMeters = column.snowBlanketThicknessMeters * prepared.sculptingWeight;
    const double inverseCosineSlope = 1.0 / std::max(prepared.cosineSlope, 0.25);
    prepared.activeUndercutExtentMeters = 0.35;
    prepared.activeOverhangExtentMeters =
        0.35 + prepared.talusWeight * (0.08 + volumetricMaximumTalusReliefMeters) * inverseCosineSlope +
        prepared.glacierThicknessMeters + prepared.snowThicknessScaleMeters;
    expandColumnExtentsForStratifiedTiles(prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount,
                                          prepared.solidBedElevationMeters, prepared.activeUndercutExtentMeters,
                                          prepared.activeOverhangExtentMeters);
    return prepared;
}

[[nodiscard]] inline PreparedVolumetricColumn mixPreparedVolumetricColumns(const PreparedVolumetricColumn& first,
                                                                           const PreparedVolumetricColumn& second,
                                                                           double fraction) noexcept {
    const auto mixScalar = [fraction](double lowerValue, double upperValue) noexcept {
        return lowerValue + fraction * (upperValue - lowerValue);
    };
    PreparedVolumetricColumn output = fraction < 0.5 ? first : second;
    output.planetFixedSurfaceMeters =
        first.planetFixedSurfaceMeters + fraction * (second.planetFixedSurfaceMeters - first.planetFixedSurfaceMeters);
    const glm::dvec3 blendedDirection =
        first.surfaceDirectionUnit + fraction * (second.surfaceDirectionUnit - first.surfaceDirectionUnit);
    const double directionLength = glm::length(blendedDirection);
    if (directionLength > 1.0e-12) {
        output.surfaceDirectionUnit = blendedDirection / directionLength;
    }
    output.solidBedElevationMeters = mixScalar(first.solidBedElevationMeters, second.solidBedElevationMeters);
    output.macroGradientEast = mixScalar(first.macroGradientEast, second.macroGradientEast);
    output.macroGradientSouth = mixScalar(first.macroGradientSouth, second.macroGradientSouth);
    output.cosineSlope = mixScalar(first.cosineSlope, second.cosineSlope);
    output.sineSlope = mixScalar(first.sineSlope, second.sineSlope);
    output.beddingDipOffsetMeters = mixScalar(first.beddingDipOffsetMeters, second.beddingDipOffsetMeters);
    output.tectonicFoldWarpMeters = mixScalar(first.tectonicFoldWarpMeters, second.tectonicFoldWarpMeters);
    output.compositionBias = mixScalar(first.compositionBias, second.compositionBias);
    output.bedResistance = mixScalar(first.bedResistance, second.bedResistance);
    output.fractureActivity = mixScalar(first.fractureActivity, second.fractureActivity);
    output.talusWeight = mixScalar(first.talusWeight, second.talusWeight);
    output.effectiveSoilThicknessMeters =
        mixScalar(first.effectiveSoilThicknessMeters, second.effectiveSoilThicknessMeters);
    output.glacierEffectiveThicknessMeters =
        mixScalar(first.glacierEffectiveThicknessMeters, second.glacierEffectiveThicknessMeters);
    output.snowThicknessScaleMeters = mixScalar(first.snowThicknessScaleMeters, second.snowThicknessScaleMeters);
    output.sculptingWeight = mixScalar(first.sculptingWeight, second.sculptingWeight);
    output.archetypeHorizontalFilterWidthMeters =
        mixScalar(first.archetypeHorizontalFilterWidthMeters, second.archetypeHorizontalFilterWidthMeters);
    output.archetypeThreeDimensionalDetailAmplitudeMeters = std::max(
        first.archetypeThreeDimensionalDetailAmplitudeMeters, second.archetypeThreeDimensionalDetailAmplitudeMeters);
    output.geologicalStackWeight = mixScalar(first.geologicalStackWeight, second.geologicalStackWeight);
    output.activeUndercutExtentMeters = std::max(first.activeUndercutExtentMeters, second.activeUndercutExtentMeters);
    output.activeOverhangExtentMeters = std::max(first.activeOverhangExtentMeters, second.activeOverhangExtentMeters);
    mergeStratifiedTilePointers(output.stratifiedContinuumTiles, output.stratifiedContinuumTileCount,
                                first.stratifiedContinuumTiles, first.stratifiedContinuumTileCount);
    mergeStratifiedTilePointers(output.stratifiedContinuumTiles, output.stratifiedContinuumTileCount,
                                second.stratifiedContinuumTiles, second.stratifiedContinuumTileCount);
    return output;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
