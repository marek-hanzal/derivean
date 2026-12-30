#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBandBMemoCache.hpp"
#include "terrain-archetypes/fn/InternalGeologicalColumnMacroCoupling.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/schema/ArchetypeCachedPointSample.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/GeologicalFieldSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Reconstructs the world-space surface unit normal from chart-space finite-difference fineNormalChart while preserving
// full 360-degree horizontal azimuth (never collapsing slope aspect onto +dipAxisUnit).
[[nodiscard]] inline core::Vector3Double reconstructBandBWorldNormalUnit(
    const glm::vec3& fineNormalChart, const core::Vector3Double& radialUpUnit,
    const core::Vector3Double* chartEastUnit = nullptr, const core::Vector3Double* chartSouthUnit = nullptr) noexcept {
    const double normalEast = sanitizeFiniteDouble(static_cast<double>(fineNormalChart.x), 0.0);
    const double normalUp = std::clamp(sanitizeFiniteDouble(static_cast<double>(fineNormalChart.y), 1.0), -1.0, 1.0);
    const double normalSouth = sanitizeFiniteDouble(static_cast<double>(fineNormalChart.z), 0.0);
    if (normalEast * normalEast + normalSouth * normalSouth <= 1.0e-12) {
        return normalUp >= 0.0 ? radialUpUnit : core::scaleVector(radialUpUnit, -1.0);
    }
    core::Vector3Double eastAxis{};
    core::Vector3Double southAxis{};
    if (chartEastUnit != nullptr && chartSouthUnit != nullptr) {
        eastAxis = *chartEastUnit;
        southAxis = *chartSouthUnit;
    } else {
        core::Vector3Double northAxis{};
        core::computeLocalEastNorthTangents(radialUpUnit, eastAxis, northAxis);
        southAxis = core::scaleVector(northAxis, -1.0);
    }
    const core::Vector3Double rawNormal = core::addVectors(
        core::scaleVector(radialUpUnit, normalUp),
        core::addVectors(core::scaleVector(eastAxis, normalEast), core::scaleVector(southAxis, normalSouth)));
    return sanitizeUnitDirectionVector(rawNormal);
}

// Evaluates Band B scalar surface projection ONCE during Pass 1 elevation sampling, updating outer elevation + 3D
// overhang amplitude and caching lightweight column coupling metadata for Pass 3 vertex packing without running optics.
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

    BandBThreadLocalMemoCache& memo = acquireBandBMemoCache();
    const SharedColumnHorizonProfile& sharedProfile = memo.acquireHorizonProfile(worldContext, stratigraphyState);
    PreparedGeologicalColumnStack preparedColumn = memo.acquireBaseColumnStack(worldContext, sharedProfile);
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

    const double radialLengthMeters = planetRadiusMeters + solidBedElevationInOut;
    const core::Vector3Double sphereMeters = core::scaleVector(unitDirection, planetRadiusMeters);
    const core::Vector3Double surfaceWorldPositionMeters = core::scaleVector(unitDirection, radialLengthMeters);
    ArchetypeLodContext lodContext{};
    const PreparedGeologicalRecipeConstants& constants =
        memo.acquireRecipeConstants(resolved.recipe, safeFilterWidthMeters, lodContext);
    const PreparedColumnVolumeStackInvariants& invariants = memo.acquireInvariants(preparedColumn, constants);
    const double projectedSignedDistanceMeters = evaluateGeologicalSurfaceProjectionSignedDistancePrepared(
        surfaceWorldPositionMeters, radialLengthMeters, sphereMeters, macroNormalUnit, preparedColumn, constants,
        lodContext, &memo.latticeCache, &invariants);

    const double outerElevationDeltaMeters = -projectedSignedDistanceMeters / std::max(cosineSlope, 0.35);
    const double weight = static_cast<double>(resolved.activeWeight);
    solidBedElevationInOut += outerElevationDeltaMeters * weight;

    const double threeDimensionalGate = evaluateThreeDimensionalFilterGate(safeFilterWidthMeters);
    const bool hasActiveCliffOrOverride =
        worldContext.hasGeologicalStackRecipeOverride || detailAmplitudeInOut > 0.05f || macroSlope > 0.35;
    if (hasActiveCliffOrOverride) {
        const double stackOverhangAmplitudeMeters =
            (sanitizeNonNegativeDouble(resolved.recipe.hardLedgeProtrusionMeters) +
             sanitizeNonNegativeDouble(resolved.recipe.softLayerRecessDepthMeters) +
             sanitizeNonNegativeDouble(resolved.recipe.precipitateTerraceLipOverhangMeters)) *
            threeDimensionalGate * weight;
        detailAmplitudeInOut =
            std::max(detailAmplitudeInOut, static_cast<float>(std::max(0.0, stackOverhangAmplitudeMeters)));
    }

    if (cachedPointOut != nullptr) {
        cachedPointOut->hasGeologicalFieldSample = true;
        cachedPointOut->geologicalStackWeight = resolved.activeWeight;
        cachedPointOut->geologicalColumnMacroCoupling = macroCoupling;
    }
}

struct BandBGeologicalMatterOverlay {
    bool active = false;
    float stratigraphicHeightOffsetMeters = 0.0f;
};

// Runs full Band B surface projection optics EXACTLY ONCE per vertex in Pass 3 using the real azimuth-preserving
// finite-difference surface normal (reusing memoized horizons, column stack, recipe constants, and lattice caches).
[[nodiscard]] inline BandBGeologicalMatterOverlay applyBandBGeologicalSurfaceMatterToVertex(
    const core::Vector3Double& worldPositionMeters, double fineElevationMeters, const glm::vec3& fineNormalChart,
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    double vertexSpacingMeters, const ArchetypeCachedPointSample* cachedPoint,
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState, glm::vec3& linearAlbedoRgbInOut,
    float& roughnessInOut, float& wetnessInOut, float& snowIceCoverInOut, float& temperatureKelvinInOut,
    float& stratigraphicBandPhaseInOut, std::uint8_t& primaryMatterClassInOut, std::uint8_t& secondaryMatterClassInOut,
    float& secondaryMatterBlendInOut, const core::Vector3Double* chartEastUnit = nullptr,
    const core::Vector3Double* chartSouthUnit = nullptr) noexcept {
    const ResolvedGeologicalStackRecipe resolved =
        resolveArchetypeGeologicalStackRecipe(regionalWeights.primaryIdentifier, worldContext, regionalWeights);
    if (!resolved.active || !(resolved.activeWeight > 1.0e-5f)) {
        return BandBGeologicalMatterOverlay{};
    }

    BandBThreadLocalMemoCache& memo = acquireBandBMemoCache();
    const SharedColumnHorizonProfile& sharedProfile = memo.acquireHorizonProfile(worldContext, stratigraphyState);
    PreparedGeologicalColumnStack preparedColumn = memo.acquireBaseColumnStack(worldContext, sharedProfile);
    if (cachedPoint != nullptr && cachedPoint->hasGeologicalFieldSample) {
        applyGeologicalColumnMacroCoupling(cachedPoint->geologicalColumnMacroCoupling, preparedColumn);
    } else if (cachedPoint != nullptr && cachedPoint->valid) {
        applyGeologicalColumnMacroCoupling(
            extractGeologicalColumnMacroCoupling(*cachedPoint, fineElevationMeters,
                                                 preparedColumn.baseMacroElevationMeters),
            preparedColumn);
    } else {
        preparedColumn.localMacroReliefMeters =
            static_cast<float>(fineElevationMeters - preparedColumn.baseMacroElevationMeters);
    }

    const core::Vector3Double normalWorldUnit =
        reconstructBandBWorldNormalUnit(fineNormalChart, preparedColumn.radialUpUnit, chartEastUnit, chartSouthUnit);
    const double radialLengthMeters =
        core::finitePosition(worldPositionMeters) ? core::computeVectorLength(worldPositionMeters) : 0.0;
    const core::Vector3Double sphereMeters =
        radialLengthMeters > 1.0
            ? core::scaleVector(worldPositionMeters, preparedColumn.planetRadiusMeters / radialLengthMeters)
            : core::Vector3Double{0.0, 0.0, 0.0};
    ArchetypeLodContext lodContext{};
    const PreparedGeologicalRecipeConstants& constants =
        memo.acquireRecipeConstants(resolved.recipe, vertexSpacingMeters, lodContext);
    const PreparedColumnVolumeStackInvariants& invariants = memo.acquireInvariants(preparedColumn, constants);
    const GeologicalFieldSample fieldSample = evaluateGeologicalSurfaceProjectionPrepared(
        worldPositionMeters, radialLengthMeters, sphereMeters, normalWorldUnit, preparedColumn, constants, lodContext,
        &memo.latticeCache, &invariants);

    const float weight = std::clamp(resolved.activeWeight, 0.0f, 1.0f);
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
