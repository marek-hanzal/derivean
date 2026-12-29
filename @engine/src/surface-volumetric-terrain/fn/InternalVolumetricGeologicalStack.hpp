#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainMatterSample.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {

// Hoists one PreparedGeologicalColumnStack per 2D (east, south) corner column of the 19x19 VolumetricTerrainColumnGrid
// whenever at least one corner activates a GeologicalStackRecipe (zero allocations when inactive; zero per-voxel or
// per-vertex heap allocations during inner 19^3 Dual Contouring evaluation).
inline void prepareVolumetricColumnGridGeologicalStacks(
    VolumetricTerrainColumnGrid& columnGridInOut,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr) {
    columnGridInOut.hasActiveGeologicalVolumeStack = false;
    columnGridInOut.cornerGeologicalColumnStacks.clear();
    if (!columnGridInOut.valid || columnGridInOut.cornerColumns.empty()) {
        return;
    }

    bool anyActiveCorner = false;
    for (const VolumetricTerrainColumnContext& corner : columnGridInOut.cornerColumns) {
        if (corner.hasGeologicalStackRecipe && corner.geologicalStackRecipeWeight > 1.0e-5f &&
            !corner.overriddenByLiveSurfaceEdit && !corner.hasAuthoritativeMoltenSurface) {
            anyActiveCorner = true;
            break;
        }
    }
    if (!anyActiveCorner) {
        return;
    }

    columnGridInOut.hasActiveGeologicalVolumeStack = true;
    columnGridInOut.cornerGeologicalColumnStacks.resize(columnGridInOut.cornerColumns.size());
    for (std::size_t slot = 0U; slot < columnGridInOut.cornerColumns.size(); ++slot) {
        const VolumetricTerrainColumnContext& corner = columnGridInOut.cornerColumns[slot];
        if (!corner.hasGeologicalStackRecipe || !(corner.geologicalStackRecipeWeight > 1.0e-5f)) {
            continue;
        }
        columnGridInOut.cornerGeologicalColumnStacks[slot] =
            terrainArchetypes::prepareGeologicalColumnStack(corner.archetypeWorldContext, stratigraphyState);
    }
}

namespace detail {

[[nodiscard]] inline terrainArchetypes::ArchetypeLodContext makeVolumetricGeologicalLodContext(
    double horizontalFilterWidthMeters) noexcept {
    const double safeFilter = std::max(horizontalFilterWidthMeters, 0.25);
    const std::uint32_t level = safeFilter <= 0.5 ? 0U : (safeFilter <= 1.0 ? 1U : (safeFilter <= 2.0 ? 2U : 3U));
    return {level, safeFilter * 64.0, 0.0, safeFilter, 0.05};
}

struct GeologicalStackVerticalExtent {
    double undercutMeters = 0.5;
    double overhangMeters = 0.5;
};

[[nodiscard]] inline GeologicalStackVerticalExtent computeGeologicalVolumeStackVerticalExtentMeters(
    const terrainArchetypes::GeologicalStackRecipe& recipe, double horizontalFilterWidthMeters, double cosineSlope,
    double solidBedElevationMeters = 0.0, double baseMacroElevationMeters = 0.0) noexcept {
    const auto& sanitize = terrainArchetypes::detail::sanitizeNonNegativeDouble;
    const double threeDimensionalGate =
        terrainArchetypes::detail::evaluateThreeDimensionalFilterGate(horizontalFilterWidthMeters);
    const double softRecess = sanitize(recipe.softLayerRecessDepthMeters);
    const double hardProtrusion = sanitize(recipe.hardLedgeProtrusionMeters);
    const double mantleThickness =
        sanitize(recipe.talusDepositThicknessMeters) + sanitize(recipe.soilMantleCapThicknessMeters) +
        sanitize(recipe.soilMantleLipOverhangMeters) + sanitize(recipe.snowAccumulationThicknessMeters);
    const double envelopeCeilingMeters = std::max(sanitize(recipe.overhangEnvelopeVerticalMeters), 4.0);
    const double archHeightMeters = sanitize(recipe.basalArchApertureHeightMeters);
    const double heightAboveArchSillMeters =
        solidBedElevationMeters - (baseMacroElevationMeters + sanitize(recipe.basalArchFloorClearanceMeters));
    const double archUndercutExtentMeters =
        (archHeightMeters > 0.5 && heightAboveArchSillMeters > 10.0)
            ? std::clamp(heightAboveArchSillMeters + 2.0, 0.0, 44.0) * threeDimensionalGate
            : 0.0;
    const double inverseCosineSlope = 1.0 / std::max(cosineSlope, 0.25);
    const double undercutSignedDistanceMeters = (1.68 * softRecess + 1.0) * threeDimensionalGate;
    const double overhangSignedDistanceMeters = 1.25 * hardProtrusion * threeDimensionalGate + mantleThickness;
    const double undercutCore =
        std::min(undercutSignedDistanceMeters * inverseCosineSlope, envelopeCeilingMeters + 4.0);
    return {0.50 + std::max(undercutCore, archUndercutExtentMeters),
            0.50 + std::min(overhangSignedDistanceMeters * inverseCosineSlope, envelopeCeilingMeters + 6.0)};
}

[[nodiscard]] inline core::Vector3Double computeVolumetricMacroWorldGradientUnit(
    const glm::dvec3& surfaceDirectionUnit, const glm::dvec3& chartEastUnit, const glm::dvec3& chartSouthUnit,
    double macroGradientEast, double macroGradientSouth, double /*cosineSlope*/) noexcept {
    // Project chart slope strictly orthogonal to surfaceDirectionUnit so distant chart rebases never leak radial tilt.
    const glm::dvec3 rawSlopeWorld = macroGradientEast * chartEastUnit + macroGradientSouth * chartSouthUnit;
    const glm::dvec3 tangentSlopeWorld =
        rawSlopeWorld - glm::dot(rawSlopeWorld, surfaceDirectionUnit) * surfaceDirectionUnit;
    const glm::dvec3 rawWorldGradient = surfaceDirectionUnit - tangentSlopeWorld;
    const double length = glm::length(rawWorldGradient);
    if (std::isfinite(length) && length > 1.0e-9) {
        const glm::dvec3 unit = rawWorldGradient / length;
        return core::Vector3Double{unit.x, unit.y, unit.z};
    }
    return core::Vector3Double{surfaceDirectionUnit.x, surfaceDirectionUnit.y, surfaceDirectionUnit.z};
}

[[nodiscard]] inline double evaluateVolumetricGeologicalStackSignedDistanceMeters(
    const core::Vector3Double& worldPositionMeters, double baseSignedDistanceMeters,
    const core::Vector3Double& baseWorldGradientUnit,
    const terrainArchetypes::PreparedGeologicalColumnStack& preparedColumn,
    const terrainArchetypes::GeologicalStackRecipe& recipe, double blendWeight,
    double horizontalFilterWidthMeters) noexcept {
    const terrainArchetypes::ArchetypeLodContext lodContext =
        makeVolumetricGeologicalLodContext(horizontalFilterWidthMeters);
    const double stackSignedDistanceMeters = terrainArchetypes::evaluateGeologicalVolumeStackSignedDistanceMeters(
        worldPositionMeters, baseSignedDistanceMeters, baseWorldGradientUnit, preparedColumn, recipe, lodContext);
    return blendWeight >= 0.999 ? stackSignedDistanceMeters
                                : std::lerp(baseSignedDistanceMeters, stackSignedDistanceMeters, blendWeight);
}

[[nodiscard]] inline glm::dvec3 evaluateVolumetricGeologicalStackChartGradient(
    const glm::dvec3& planetFixedSurfaceMeters, const glm::dvec3& surfaceDirectionUnit, const glm::dvec3& chartEastUnit,
    const glm::dvec3& chartSouthUnit, double queryElevationMeters, double solidBedElevationMeters,
    double macroGradientEast, double macroGradientSouth, double cosineSlope,
    const terrainArchetypes::PreparedGeologicalColumnStack& preparedColumn,
    const terrainArchetypes::GeologicalStackRecipe& recipe, double blendWeight, double horizontalFilterWidthMeters,
    double normalStepMeters) noexcept {
    const core::Vector3Double baseWorldGradientUnit = computeVolumetricMacroWorldGradientUnit(
        surfaceDirectionUnit, chartEastUnit, chartSouthUnit, macroGradientEast, macroGradientSouth, cosineSlope);
    const terrainArchetypes::ArchetypeLodContext lodContext =
        makeVolumetricGeologicalLodContext(horizontalFilterWidthMeters);

    const auto sampleTotalSignedDistance = [&](double offsetEast, double offsetElevation,
                                               double offsetSouth) noexcept -> double {
        const double shiftedElevation = queryElevationMeters + offsetElevation;
        const glm::dvec3 shiftedWorld = planetFixedSurfaceMeters + offsetEast * chartEastUnit +
                                        offsetSouth * chartSouthUnit + shiftedElevation * surfaceDirectionUnit;
        const double shiftedBed =
            solidBedElevationMeters + offsetEast * macroGradientEast + offsetSouth * macroGradientSouth;
        const double baseSignedDistance = (shiftedElevation - shiftedBed) * cosineSlope;
        const double stackSignedDistance = terrainArchetypes::evaluateGeologicalVolumeStackSignedDistanceMeters(
            core::Vector3Double{shiftedWorld.x, shiftedWorld.y, shiftedWorld.z}, baseSignedDistance,
            baseWorldGradientUnit, preparedColumn, recipe, lodContext);
        return blendWeight >= 0.999 ? stackSignedDistance
                                    : std::lerp(baseSignedDistance, stackSignedDistance, blendWeight);
    };

    // Exact 4-tap tetrahedral central difference (O(h^2) accuracy with 33% fewer VolumeStack evaluations than 6-tap).
    const double distanceZero = sampleTotalSignedDistance(normalStepMeters, -normalStepMeters, -normalStepMeters);
    const double distanceOne = sampleTotalSignedDistance(-normalStepMeters, -normalStepMeters, normalStepMeters);
    const double distanceTwo = sampleTotalSignedDistance(-normalStepMeters, normalStepMeters, -normalStepMeters);
    const double distanceThree = sampleTotalSignedDistance(normalStepMeters, normalStepMeters, normalStepMeters);
    return glm::dvec3{
        distanceZero - distanceOne - distanceTwo + distanceThree,
        -distanceZero - distanceOne + distanceTwo + distanceThree,
        -distanceZero + distanceOne - distanceTwo + distanceThree,
    };
}

inline void applyVolumetricGeologicalStackSurfaceMatter(
    const VolumetricTerrainColumnContext& column, const glm::dvec3& planetFixedSurfaceMeters,
    const glm::dvec3& surfaceDirectionUnit, double macroSurfaceElevationMeters, double macroGradientEast,
    double macroGradientSouth, double cosineSlope, const glm::dvec3& pointChartMeters,
    const glm::dvec3& outwardUnitNormal, const terrainArchetypes::PreparedGeologicalColumnStack& preparedColumn,
    const terrainArchetypes::GeologicalStackRecipe& recipe, double blendWeight,
    VolumetricTerrainMatterSample& sampleInOut) noexcept {
    const glm::dvec3 queryWorld = planetFixedSurfaceMeters + surfaceDirectionUnit * pointChartMeters.y;
    const core::Vector3Double worldPosition{queryWorld.x, queryWorld.y, queryWorld.z};
    const double baseSignedDistance = (pointChartMeters.y - macroSurfaceElevationMeters) * cosineSlope;
    const core::Vector3Double baseWorldGradientUnit =
        computeVolumetricMacroWorldGradientUnit(surfaceDirectionUnit, column.chartEastUnit, column.chartSouthUnit,
                                                macroGradientEast, macroGradientSouth, cosineSlope);
    const terrainArchetypes::ArchetypeLodContext lodContext =
        makeVolumetricGeologicalLodContext(column.voxelFilterWidthMeters);

    const terrainArchetypes::GeologicalFieldSample fieldSample = terrainArchetypes::evaluateGeologicalVolumeStack3D(
        worldPosition, baseSignedDistance, baseWorldGradientUnit, preparedColumn, recipe, lodContext);

    // Upside-down overhang ceilings expose bare carved bedrock rather than surficial snow/soil/talus cover.
    const bool overhangCeilingExposed =
        outwardUnitNormal.y < -0.05 && fieldSample.surficialDepositKind != terrainArchetypes::surficialDepositKindNone;
    terrainArchetypes::GeologicalFieldSample resolvedField = fieldSample;
    if (overhangCeilingExposed) {
        terrainArchetypes::GeologicalStackRecipe bareBedrockRecipe = recipe;
        bareBedrockRecipe.talusDepositThicknessMeters = 0.0;
        bareBedrockRecipe.soilMantleCapThicknessMeters = 0.0;
        bareBedrockRecipe.soilMantleLipOverhangMeters = 0.0;
        bareBedrockRecipe.snowAccumulationThicknessMeters = 0.0;
        resolvedField = terrainArchetypes::evaluateGeologicalVolumeStack3D(
            worldPosition, baseSignedDistance, baseWorldGradientUnit, preparedColumn, bareBedrockRecipe, lodContext);
    }

    const float weight = static_cast<float>(std::clamp(blendWeight, 0.0, 1.0));
    const float stratigraphicHeightOffsetMeters =
        static_cast<float>(resolvedField.stratigraphicHeightMeters - pointChartMeters.y);
    sampleInOut.signedDistanceMeters =
        weight >= 0.999f ? resolvedField.signedDistanceMeters
                         : std::lerp(sampleInOut.signedDistanceMeters, resolvedField.signedDistanceMeters, blendWeight);
    sampleInOut.stratigraphicHeightOffsetMeters = stratigraphicHeightOffsetMeters * weight;
    sampleInOut.fractureProximity = resolvedField.fractureProximity * weight;
    sampleInOut.layerHardness = std::lerp(0.5f, resolvedField.layerHardness, weight);
    sampleInOut.mantleCoverWeight = resolvedField.mantleCoverWeight * weight;
    sampleInOut.dominantHorizonIndex = resolvedField.dominantHorizonIndex;
    sampleInOut.authoritativeMoltenPlate = false;

    if (weight >= 0.999f) {
        sampleInOut.primaryMatterClass = resolvedField.primaryMatterClass;
        sampleInOut.secondaryMatterClass = resolvedField.secondaryMatterClass;
        sampleInOut.secondaryMatterBlend = resolvedField.secondaryMatterBlend;
        sampleInOut.stratigraphicBandPhase = resolvedField.stratigraphicBandPhase;
        sampleInOut.mineralogyAlbedoRgb = resolvedField.linearAlbedoRgb;
        sampleInOut.roughness = resolvedField.roughness;
        sampleInOut.wetness = resolvedField.wetness;
        sampleInOut.surfaceTemperatureKelvin = resolvedField.temperatureKelvin;
    } else {
        sampleInOut.mineralogyAlbedoRgb =
            glm::mix(sampleInOut.mineralogyAlbedoRgb, resolvedField.linearAlbedoRgb, weight);
        sampleInOut.roughness = std::lerp(sampleInOut.roughness, resolvedField.roughness, weight);
        sampleInOut.wetness = std::lerp(sampleInOut.wetness, resolvedField.wetness, weight);
        sampleInOut.stratigraphicBandPhase =
            std::lerp(sampleInOut.stratigraphicBandPhase, resolvedField.stratigraphicBandPhase, weight);
        sampleInOut.surfaceTemperatureKelvin =
            std::lerp(sampleInOut.surfaceTemperatureKelvin, resolvedField.temperatureKelvin, weight);
        if (weight >= 0.5f) {
            sampleInOut.primaryMatterClass = resolvedField.primaryMatterClass;
            sampleInOut.secondaryMatterClass = resolvedField.secondaryMatterClass;
            sampleInOut.secondaryMatterBlend = resolvedField.secondaryMatterBlend;
        }
    }
}

} // namespace detail
} // namespace derivean::engine::surfaceVolumetricTerrain
