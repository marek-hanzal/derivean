#pragma once

#include "surface-volumetric-terrain/fn/InternalVolumetricBrickStackCache.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnGridStacks.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainMatterSample.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/GeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

[[nodiscard]] inline core::Vector3Double computeVolumetricMacroWorldGradientUnit(
    const glm::dvec3& surfaceDirectionUnit, const glm::dvec3& chartEastUnit, const glm::dvec3& chartSouthUnit,
    double macroGradientEast, double macroGradientSouth, double /*cosineSlope*/) noexcept {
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
    double normalStepMeters, VolumetricBrickGeologicalStackCache* brickStackCache = nullptr,
    const terrainArchetypes::detail::PreparedColumnVolumeStackInvariants* precomputedInvariants = nullptr,
    std::size_t precomputedColumnSlot = volumetricBrickColumnSlotCount) noexcept {
    const core::Vector3Double baseWorldGradientUnit = computeVolumetricMacroWorldGradientUnit(
        surfaceDirectionUnit, chartEastUnit, chartSouthUnit, macroGradientEast, macroGradientSouth, cosineSlope);
    const std::array<glm::dvec3, 4U> tapOffsets{{
        {normalStepMeters, -normalStepMeters, -normalStepMeters},
        {-normalStepMeters, -normalStepMeters, normalStepMeters},
        {-normalStepMeters, normalStepMeters, -normalStepMeters},
        {normalStepMeters, normalStepMeters, normalStepMeters},
    }};
    std::array<core::Vector3Double, 4U> tapPositions{};
    std::array<double, 4U> tapBaseDistances{};
    for (std::size_t tapIndex = 0U; tapIndex < 4U; ++tapIndex) {
        const glm::dvec3& offset = tapOffsets[tapIndex];
        const double shiftedElevation = queryElevationMeters + offset.y;
        const glm::dvec3 shiftedWorld = planetFixedSurfaceMeters + offset.x * chartEastUnit +
                                        offset.z * chartSouthUnit + shiftedElevation * surfaceDirectionUnit;
        const double shiftedBed =
            solidBedElevationMeters + offset.x * macroGradientEast + offset.z * macroGradientSouth;
        tapPositions[tapIndex] = {shiftedWorld.x, shiftedWorld.y, shiftedWorld.z};
        tapBaseDistances[tapIndex] = (shiftedElevation - shiftedBed) * cosineSlope;
    }
    std::array<double, 4U> stackDistances{};
    if (brickStackCache != nullptr) {
        const auto* slotEntry = brickStackCache->findColumnRecipeEntry(precomputedColumnSlot);
        const auto& recipeEntry = slotEntry != nullptr
                                      ? *slotEntry
                                      : brickStackCache->acquireRecipeEntry(recipe, horizontalFilterWidthMeters);
        const double upwardNormal =
            std::clamp(core::computeDotProduct(baseWorldGradientUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
        const double horizontalNormal = std::sqrt(std::max(0.0, 1.0 - upwardNormal * upwardNormal));
        terrainArchetypes::evaluateGeologicalVolumeStackSignedDistanceBatch4Prepared(
            tapPositions, tapBaseDistances, baseWorldGradientUnit, upwardNormal, horizontalNormal, preparedColumn,
            recipeEntry.constants, recipeEntry.lodContext, &brickStackCache->latticeCache, stackDistances,
            precomputedInvariants);
    } else {
        const terrainArchetypes::ArchetypeLodContext lodContext =
            makeVolumetricGeologicalLodContext(horizontalFilterWidthMeters);
        terrainArchetypes::evaluateGeologicalVolumeStackSignedDistanceBatch4(
            tapPositions, tapBaseDistances, baseWorldGradientUnit, preparedColumn, recipe, lodContext, stackDistances);
    }
    std::array<double, 4U> blendedDistances{};
    for (std::size_t tapIndex = 0U; tapIndex < 4U; ++tapIndex) {
        blendedDistances[tapIndex] = blendWeight >= 0.999
                                         ? stackDistances[tapIndex]
                                         : std::lerp(tapBaseDistances[tapIndex], stackDistances[tapIndex], blendWeight);
    }
    return glm::dvec3{
        blendedDistances[0U] - blendedDistances[1U] - blendedDistances[2U] + blendedDistances[3U],
        -blendedDistances[0U] - blendedDistances[1U] + blendedDistances[2U] + blendedDistances[3U],
        -blendedDistances[0U] + blendedDistances[1U] - blendedDistances[2U] + blendedDistances[3U],
    };
}

inline void applyVolumetricGeologicalStackSurfaceMatter(
    const VolumetricTerrainColumnContext& column, const glm::dvec3& planetFixedSurfaceMeters,
    const glm::dvec3& surfaceDirectionUnit, double macroSurfaceElevationMeters, double macroGradientEast,
    double macroGradientSouth, double cosineSlope, const glm::dvec3& pointChartMeters,
    const glm::dvec3& outwardUnitNormal, const terrainArchetypes::PreparedGeologicalColumnStack& preparedColumn,
    const terrainArchetypes::GeologicalStackRecipe& recipe, double blendWeight,
    VolumetricTerrainMatterSample& sampleInOut, VolumetricBrickGeologicalStackCache* brickStackCache = nullptr,
    const terrainArchetypes::detail::PreparedColumnVolumeStackInvariants* precomputedInvariants = nullptr,
    std::size_t precomputedColumnSlot = volumetricBrickColumnSlotCount) noexcept {
    const glm::dvec3 queryWorld = planetFixedSurfaceMeters + surfaceDirectionUnit * pointChartMeters.y;
    const core::Vector3Double worldPosition{queryWorld.x, queryWorld.y, queryWorld.z};
    const double baseSignedDistance = (pointChartMeters.y - macroSurfaceElevationMeters) * cosineSlope;
    const core::Vector3Double baseWorldGradientUnit =
        computeVolumetricMacroWorldGradientUnit(surfaceDirectionUnit, column.chartEastUnit, column.chartSouthUnit,
                                                macroGradientEast, macroGradientSouth, cosineSlope);
    const bool suppressNonIceMantle = outwardUnitNormal.y < -0.05;
    terrainArchetypes::GeologicalFieldSample resolvedField{};
    if (brickStackCache != nullptr) {
        const auto* slotEntry = brickStackCache->findColumnRecipeEntry(precomputedColumnSlot);
        const auto& recipeEntry = slotEntry != nullptr
                                      ? *slotEntry
                                      : brickStackCache->acquireRecipeEntry(recipe, column.voxelFilterWidthMeters);
        const double upwardNormal =
            std::clamp(core::computeDotProduct(baseWorldGradientUnit, preparedColumn.radialUpUnit), -1.0, 1.0);
        const double horizontalNormal = std::sqrt(std::max(0.0, 1.0 - upwardNormal * upwardNormal));
        const double radialLengthMeters = preparedColumn.planetRadiusMeters + pointChartMeters.y;
        const core::Vector3Double sphereMeters{
            surfaceDirectionUnit.x * preparedColumn.planetRadiusMeters,
            surfaceDirectionUnit.y * preparedColumn.planetRadiusMeters,
            surfaceDirectionUnit.z * preparedColumn.planetRadiusMeters,
        };
        terrainArchetypes::detail::PreparedColumnVolumeStackInvariants vertexInvariants{};
        const terrainArchetypes::detail::PreparedColumnVolumeStackInvariants* activeInvariants = precomputedInvariants;
        if (activeInvariants == nullptr) {
            vertexInvariants = terrainArchetypes::detail::prepareColumnVolumeStackInvariants(
                preparedColumn, recipeEntry.constants, &sphereMeters);
            activeInvariants = &vertexInvariants;
        }
        resolvedField = terrainArchetypes::evaluateGeologicalVolumeStack3DPrepared(
            worldPosition, radialLengthMeters, sphereMeters, baseSignedDistance, baseWorldGradientUnit, upwardNormal,
            horizontalNormal, preparedColumn, recipeEntry.constants, recipeEntry.lodContext,
            &brickStackCache->latticeCache, activeInvariants, suppressNonIceMantle);
    } else {
        const terrainArchetypes::ArchetypeLodContext lodContext =
            makeVolumetricGeologicalLodContext(column.voxelFilterWidthMeters);
        resolvedField = terrainArchetypes::evaluateGeologicalVolumeStack3D(worldPosition, baseSignedDistance,
                                                                           baseWorldGradientUnit, preparedColumn,
                                                                           recipe, lodContext, suppressNonIceMantle);
    }

    const float weight = static_cast<float>(std::clamp(blendWeight, 0.0, 1.0));
    const bool fullOverride = weight >= 0.999f;
    sampleInOut.signedDistanceMeters =
        fullOverride ? resolvedField.signedDistanceMeters
                     : std::lerp(sampleInOut.signedDistanceMeters, resolvedField.signedDistanceMeters, blendWeight);
    sampleInOut.stratigraphicBandPhase =
        fullOverride ? resolvedField.stratigraphicBandPhase
                     : std::lerp(sampleInOut.stratigraphicBandPhase, resolvedField.stratigraphicBandPhase, weight);
    sampleInOut.stratigraphicHeightOffsetMeters =
        static_cast<float>(resolvedField.stratigraphicHeightMeters - pointChartMeters.y) * weight;
    sampleInOut.fractureProximity =
        fullOverride ? resolvedField.fractureProximity
                     : std::lerp(sampleInOut.fractureProximity, resolvedField.fractureProximity, weight);
    sampleInOut.layerHardness = fullOverride
                                    ? resolvedField.layerHardness
                                    : std::lerp(sampleInOut.layerHardness, resolvedField.layerHardness, weight);
    sampleInOut.mantleCoverWeight =
        fullOverride ? resolvedField.mantleCoverWeight
                     : std::lerp(sampleInOut.mantleCoverWeight, resolvedField.mantleCoverWeight, weight);
    sampleInOut.mineralogyAlbedoRgb =
        fullOverride ? resolvedField.linearAlbedoRgb
                     : glm::mix(sampleInOut.mineralogyAlbedoRgb, resolvedField.linearAlbedoRgb, weight);
    sampleInOut.roughness =
        fullOverride ? resolvedField.roughness : std::lerp(sampleInOut.roughness, resolvedField.roughness, weight);
    sampleInOut.wetness =
        fullOverride ? resolvedField.wetness : std::lerp(sampleInOut.wetness, resolvedField.wetness, weight);
    sampleInOut.surfaceTemperatureKelvin =
        fullOverride ? resolvedField.temperatureKelvin
                     : std::lerp(sampleInOut.surfaceTemperatureKelvin, resolvedField.temperatureKelvin, weight);
    if (weight >= 0.5f) {
        sampleInOut.primaryMatterClass = resolvedField.primaryMatterClass;
        sampleInOut.secondaryMatterClass = resolvedField.secondaryMatterClass;
        sampleInOut.secondaryMatterBlend = resolvedField.secondaryMatterBlend;
        sampleInOut.dominantHorizonIndex = resolvedField.dominantHorizonIndex;
    }
    sampleInOut.authoritativeMoltenPlate = false;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
