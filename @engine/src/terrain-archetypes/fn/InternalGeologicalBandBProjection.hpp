#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline ArchetypeLodContext makeBandBGeologicalLodContext(double horizontalFilterWidthMeters) noexcept {
    const double safeFilter = std::max(sanitizeNonNegativeDouble(horizontalFilterWidthMeters), 0.25);
    const std::uint32_t level = safeFilter <= 0.5 ? 0U : (safeFilter <= 1.0 ? 1U : (safeFilter <= 2.0 ? 2U : 3U));
    return ArchetypeLodContext{
        .lodLevel = level,
        .tileEdgeMeters = safeFilter * 64.0,
        .distanceToObserverMeters = 0.0,
        .horizontalFilterWidthMeters = safeFilter,
        .metersPerPixel = 0.05,
    };
}

// Evaluates Band B surface projection (Pass 1-3 minus overhang undercut + Pass 5 mantle) once per vertex during Pass 1
// elevation sampling, updating outer elevation + 3D overhang amplitude and caching GeologicalFieldSample for Pass 3
// vertex packing so Band B matches Band A's outer rock surface height and stratigraphic coordinates seamlessly.
inline void applyBandBGeologicalSurfaceProjectionToCornerSample(
    const core::Vector3Double& unitDirection, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, double safeFilterWidthMeters,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, double& solidBedElevationInOut,
    float& detailAmplitudeInOut, const ArchetypeCachedPointSample* macroPointSample,
    ArchetypeCachedPointSample* cachedPointOut) noexcept {
    const ResolvedGeologicalStackRecipe resolved =
        resolveArchetypeGeologicalStackRecipe(regionalWeights.primaryIdentifier, worldContext, regionalWeights);
    if (!resolved.active || !(resolved.activeWeight > 1.0e-5f)) {
        return;
    }

    PreparedGeologicalColumnStack preparedColumn = prepareGeologicalColumnStack(worldContext, stratigraphyState);
    const GeologicalColumnMacroCoupling macroCoupling =
        macroPointSample != nullptr
            ? extractGeologicalColumnMacroCoupling(*macroPointSample, solidBedElevationInOut,
                                                   preparedColumn.baseMacroElevationMeters)
            : GeologicalColumnMacroCoupling{.localMacroReliefMeters =
                                                solidBedElevationInOut - preparedColumn.baseMacroElevationMeters};
    applyGeologicalColumnMacroCoupling(macroCoupling, preparedColumn);

    const double planetRadiusMeters =
        (std::isfinite(worldContext.planetRadiusMeters) && worldContext.planetRadiusMeters > 0.0)
            ? worldContext.planetRadiusMeters
            : defaultPlanetRadiusMeters;
    const double macroSlope = sanitizeNonNegativeDouble(worldContext.localSlopeGradient);
    const double cosineSlope = 1.0 / std::sqrt(1.0 + macroSlope * macroSlope);
    const double sineSlope = macroSlope * cosineSlope;
    const core::Vector3Double macroNormalUnit =
        sanitizeUnitDirectionVector(core::addVectors(core::scaleVector(preparedColumn.radialUpUnit, cosineSlope),
                                                     core::scaleVector(preparedColumn.dipAxisUnit, sineSlope)));

    const core::Vector3Double surfaceWorldPositionMeters =
        core::scaleVector(unitDirection, planetRadiusMeters + solidBedElevationInOut);
    const ArchetypeLodContext lodContext = makeBandBGeologicalLodContext(safeFilterWidthMeters);
    GeologicalFieldSample projectedSample{};
    if (cachedPointOut != nullptr) {
        projectedSample = evaluateGeologicalSurfaceProjection(surfaceWorldPositionMeters, macroNormalUnit,
                                                              preparedColumn, resolved.recipe, lodContext);
    } else {
        projectedSample.signedDistanceMeters = evaluateGeologicalSurfaceProjectionSignedDistanceMeters(
            surfaceWorldPositionMeters, macroNormalUnit, preparedColumn, resolved.recipe, lodContext);
    }

    const double outerElevationDeltaMeters = -projectedSample.signedDistanceMeters / std::max(cosineSlope, 0.35);
    const double weight = static_cast<double>(resolved.activeWeight);
    solidBedElevationInOut += outerElevationDeltaMeters * weight;

    const double threeDimensionalGate = evaluateThreeDimensionalFilterGate(safeFilterWidthMeters);
    const bool hasActiveCliffOrOverride =
        worldContext.hasGeologicalStackRecipeOverride || detailAmplitudeInOut > 0.05f || macroSlope > 0.35;
    if (hasActiveCliffOrOverride) {
        const double stackOverhangAmplitudeMeters =
            (sanitizeNonNegativeDouble(resolved.recipe.hardLedgeProtrusionMeters) +
             sanitizeNonNegativeDouble(resolved.recipe.softLayerRecessDepthMeters) +
             sanitizeNonNegativeDouble(resolved.recipe.carbonateRimstoneLipOverhangMeters)) *
            threeDimensionalGate * weight;
        detailAmplitudeInOut =
            std::max(detailAmplitudeInOut, static_cast<float>(std::max(0.0, stackOverhangAmplitudeMeters)));
    }

    if (cachedPointOut != nullptr) {
        cachedPointOut->hasGeologicalFieldSample = true;
        cachedPointOut->geologicalStackWeight = resolved.activeWeight;
        cachedPointOut->geologicalStackCachedUpwardCosine = cosineSlope;
        cachedPointOut->geologicalStackRecipe = resolved.recipe;
        cachedPointOut->geologicalColumnMacroCoupling = macroCoupling;
        cachedPointOut->geologicalFieldSample = projectedSample;
        if (std::abs(outerElevationDeltaMeters * weight) > 1.0e-4) {
            const core::Vector3Double shiftedPositionMeters =
                core::scaleVector(unitDirection, planetRadiusMeters + solidBedElevationInOut);
            cachedPointOut->geologicalFieldSample = evaluateGeologicalSurfaceProjection(
                shiftedPositionMeters, macroNormalUnit, preparedColumn, resolved.recipe, lodContext);
        }
    }
}

struct BandBGeologicalMatterOverlay {
    bool active = false;
    float stratigraphicHeightOffsetMeters = 0.0f;
};

// Reuses Pass-1 cached Band B GeologicalFieldSample (refreshing only when finite-difference normal diverges sharply
// from coarse SCVT slope) and blends authoritative stratigraphy optics and warped stratigraphicHeightOffsetMeters.
[[nodiscard]] inline BandBGeologicalMatterOverlay applyBandBGeologicalSurfaceMatterToVertex(
    const core::Vector3Double& worldPositionMeters, double fineElevationMeters, const glm::vec3& fineNormalChart,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double vertexSpacingMeters, const ArchetypeCachedPointSample* cachedPoint,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, glm::vec3& linearAlbedoRgbInOut,
    float& roughnessInOut, float& wetnessInOut, float& snowIceCoverInOut, float& temperatureKelvinInOut,
    float& stratigraphicBandPhaseInOut, std::uint8_t& primaryMatterClassInOut, std::uint8_t& secondaryMatterClassInOut,
    float& secondaryMatterBlendInOut) noexcept {
    GeologicalFieldSample fieldSample{};
    float activeWeight = 0.0f;
    const double fineUpwardCosine = std::clamp(static_cast<double>(fineNormalChart.y), -1.0, 1.0);

    if (cachedPoint != nullptr && cachedPoint->hasGeologicalFieldSample &&
        cachedPoint->geologicalStackWeight > 1.0e-5f) {
        activeWeight = cachedPoint->geologicalStackWeight;
        if (std::abs(fineUpwardCosine - cachedPoint->geologicalStackCachedUpwardCosine) < 0.14) {
            fieldSample = cachedPoint->geologicalFieldSample;
        } else {
            PreparedGeologicalColumnStack preparedColumn =
                prepareGeologicalColumnStack(worldContext, stratigraphyState);
            applyGeologicalColumnMacroCoupling(cachedPoint->geologicalColumnMacroCoupling, preparedColumn);
            const double sineSlope = std::sqrt(std::max(0.0, 1.0 - fineUpwardCosine * fineUpwardCosine));
            const core::Vector3Double normalWorldUnit = sanitizeUnitDirectionVector(
                core::addVectors(core::scaleVector(preparedColumn.radialUpUnit, fineUpwardCosine),
                                 core::scaleVector(preparedColumn.dipAxisUnit, sineSlope)));
            fieldSample = evaluateGeologicalSurfaceProjection(worldPositionMeters, normalWorldUnit, preparedColumn,
                                                              cachedPoint->geologicalStackRecipe,
                                                              makeBandBGeologicalLodContext(vertexSpacingMeters));
        }
    } else {
        const ResolvedGeologicalStackRecipe resolved =
            resolveArchetypeGeologicalStackRecipe(regionalWeights.primaryIdentifier, worldContext, regionalWeights);
        if (!resolved.active || !(resolved.activeWeight > 1.0e-5f)) {
            return BandBGeologicalMatterOverlay{};
        }
        activeWeight = resolved.activeWeight;
        PreparedGeologicalColumnStack preparedColumn = prepareGeologicalColumnStack(worldContext, stratigraphyState);
        if (cachedPoint != nullptr && cachedPoint->valid) {
            applyGeologicalColumnMacroCoupling(
                extractGeologicalColumnMacroCoupling(*cachedPoint, fineElevationMeters,
                                                     preparedColumn.baseMacroElevationMeters),
                preparedColumn);
        } else {
            preparedColumn.localMacroReliefMeters = fineElevationMeters - preparedColumn.baseMacroElevationMeters;
        }
        const double sineSlope = std::sqrt(std::max(0.0, 1.0 - fineUpwardCosine * fineUpwardCosine));
        const core::Vector3Double normalWorldUnit = sanitizeUnitDirectionVector(
            core::addVectors(core::scaleVector(preparedColumn.radialUpUnit, fineUpwardCosine),
                             core::scaleVector(preparedColumn.dipAxisUnit, sineSlope)));
        fieldSample =
            evaluateGeologicalSurfaceProjection(worldPositionMeters, normalWorldUnit, preparedColumn, resolved.recipe,
                                                makeBandBGeologicalLodContext(vertexSpacingMeters));
    }

    const float weight = std::clamp(activeWeight, 0.0f, 1.0f);
    const float fieldSnowCover = (fieldSample.surficialDepositKind == surficialDepositKindSnowMantle ||
                                  fieldSample.surficialDepositKind == surficialDepositKindGlacialIce)
                                     ? fieldSample.mantleCoverWeight
                                     : 0.0f;
    if (weight >= 0.999f) {
        linearAlbedoRgbInOut = fieldSample.linearAlbedoRgb;
        roughnessInOut = fieldSample.roughness;
        wetnessInOut = fieldSample.wetness;
        snowIceCoverInOut = fieldSnowCover;
        temperatureKelvinInOut = fieldSample.temperatureKelvin;
        stratigraphicBandPhaseInOut = fieldSample.stratigraphicBandPhase;
        primaryMatterClassInOut = fieldSample.primaryMatterClass;
        secondaryMatterClassInOut = fieldSample.secondaryMatterClass;
        secondaryMatterBlendInOut = fieldSample.secondaryMatterBlend;
    } else {
        linearAlbedoRgbInOut = glm::mix(linearAlbedoRgbInOut, fieldSample.linearAlbedoRgb, weight);
        roughnessInOut = std::lerp(roughnessInOut, fieldSample.roughness, weight);
        wetnessInOut = std::lerp(wetnessInOut, fieldSample.wetness, weight);
        snowIceCoverInOut = std::lerp(snowIceCoverInOut, fieldSnowCover, weight);
        temperatureKelvinInOut = std::lerp(temperatureKelvinInOut, fieldSample.temperatureKelvin, weight);
        stratigraphicBandPhaseInOut =
            std::lerp(stratigraphicBandPhaseInOut, fieldSample.stratigraphicBandPhase, weight);
        if (weight >= 0.5f) {
            primaryMatterClassInOut = fieldSample.primaryMatterClass;
            secondaryMatterClassInOut = fieldSample.secondaryMatterClass;
            secondaryMatterBlendInOut = fieldSample.secondaryMatterBlend;
        }
    }

    return BandBGeologicalMatterOverlay{
        .active = true,
        .stratigraphicHeightOffsetMeters =
            static_cast<float>(fieldSample.stratigraphicHeightMeters - fineElevationMeters) * weight,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
