// Cohesive planetary point evaluation owner combining multiscale relief, geological optics, craters, basalt crust,
// macro ocean/sea-ice, and regional ponded water into UnifiedCrustalPointEvaluation (271 lines).
#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "surface-relief/fn/EvaluateGeologicalSurfaceOptics.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "surface-relief/fn/InternalPlanetaryOverlayLayerStack.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Lightweight sampling hint retained for explorer, bolide, and chunk callers without procedural cascade overrides.
struct RegionalCascadeSamplingOptions {
    double anchorDistanceMeters = 0.0;
    bool forceAuthoritativeStageB = false;
    bool allowNonBlockingVisualFallback = false;
    bool allowStageCVisualDetail = false;
};

} // namespace derivean::engine::regionalCrustCascade

namespace derivean::engine::surfaceExplorer {

enum class PlanetaryCascadeEvaluationMode : std::uint8_t {
    BaseOnly = 0U,
    StageBOnly = 1U,
    StageAOnly = 2U,
    StageBToStageA = 3U,
    StageAToBase = 4U,
    StageCOnly = 5U,
    StageCToStageB = 6U,
};

struct DualStagePlanetaryPointEvaluation {
    UnifiedCrustalPointEvaluation primary{};
    UnifiedCrustalPointEvaluation secondary{};
    bool hasDistinctSecondary = false;
};

inline constexpr std::uint64_t regionalCascadePresenceHashSeed = 14695981039346656037ULL;

struct PlanetaryCascadeTileFootprint {
    struct Entry {
        std::uint64_t packedTileKey = 0U;
        bool present = false;
    };

    std::vector<Entry> entries;
    bool observedInconsistentPresence = false;

    void finalize(std::vector<std::uint64_t>& touchedKeysOut, std::uint64_t& presenceHashOut,
                  bool& anyMissingOut) const {
        touchedKeysOut.clear();
        presenceHashOut = regionalCascadePresenceHashSeed;
        anyMissingOut = false;
    }

    [[nodiscard]] std::uint64_t computePresenceHash() const noexcept {
        return regionalCascadePresenceHashSeed;
    }
};

inline void applyImpactCraterCatalogEvaluation(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    UnifiedCrustalPointEvaluation& evaluationInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr, bool elevationOnly = false) noexcept {
    if (!relief.hasImpactCraters || !relief.grid || !relief.impactCatalog || !relief.impactSpatialIndex) {
        return;
    }
    applyAuthoritativeImpactCraterOverlay(*relief.grid, *relief.impactCatalog, *relief.impactSpatialIndex, direction,
                                          nearestCellIndex, evaluationInOut.elevationMeters,
                                          elevationOnly ? nullptr : &evaluationInOut.matteAlbedoRgb,
                                          elevationOnly ? nullptr : &evaluationInOut.impactCraterOptical,
                                          regionalImpactCraters, preLocatedVertices, preLocatedWeights);
}

// Smooth 5-octave log-linear Nyquist pre-filter across 64 m..2,048 m 3D mesh spacing: retains full 1.0 regional relief
// on near-field 3D chunks and volumetric bricks (<= 64 m), keeps mid-distance 1,024 m chunks active within the local
// cached regional footprint, and zeroes out >= 2,048 m far-horizon chunks so camera yaw sweeps never trigger cold
// synchronous regional tile solves (<= 0.30 per-octave step, sealed by 160 m skirts).
[[nodiscard]] inline double computeThreeDimensionalMeshRegionalFilterWidthMeters(double meshSpacingMeters) noexcept {
    constexpr double fullReliefSpacingCeilingMeters = 64.0;
    constexpr double zeroReliefSpacingFloorMeters = 2'048.0;
    if (!std::isfinite(meshSpacingMeters) || meshSpacingMeters <= fullReliefSpacingCeilingMeters) {
        return 0.0;
    }
    if (meshSpacingMeters >= zeroReliefSpacingFloorMeters) {
        return regionalLandscape::filterWidthAttenuationEndMeters;
    }
    const double octaveFraction = std::log2(meshSpacingMeters / fullReliefSpacingCeilingMeters) /
                                  std::log2(zeroReliefSpacingFloorMeters / fullReliefSpacingCeilingMeters);
    return std::lerp(regionalLandscape::filterWidthAttenuationStartMeters,
                     regionalLandscape::filterWidthAttenuationEndMeters, octaveFraction);
}

inline void applyPlanetaryCrustCratersAndHydrosphere(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& barycentricWeights, float surfaceTemperatureKelvin,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const std::array<std::uint32_t, 3U>* vertexCellIndices, bool elevationOnly, double filterWidthMeters,
    UnifiedCrustalPointEvaluation& evaluationInOut,
    const std::array<SurfaceProcessPointSample, 3U>* cachedProcessCorners = nullptr) noexcept {
    const double macroBaseElevationMeters = evaluationInOut.elevationMeters;
    const double temperatureKelvin = static_cast<double>(surfaceTemperatureKelvin);
    glm::vec3* mutableAlbedo = elevationOnly ? nullptr : &evaluationInOut.matteAlbedoRgb;
    const glm::dvec3 directionUnit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    SurfaceProcessPointSample resolvedProcessSample{};
    bool hasResolvedProcessSample = false;
    MultiscaleLandformEvaluation& landformEvaluation = (evaluationInOut.landformEvaluation = {});
    if (relief.processFields.valid && vertexCellIndices != nullptr) {
        landformEvaluation = applyMultiscaleLandformRelief(
            MultiscaleLandformReliefInputs{
                .processFields = &relief.processFields,
                .cellPlasticDamages = relief.cellPlasticDamages,
                .cellLiquidMassFractions = relief.cellLiquidMassFractions,
                .hydrosphere = &relief.hydrosphere,
                .hasAuthoritativeSurfaceWater = relief.hasAuthoritativeSurfaceWater,
                .vertexCellIndices = *vertexCellIndices,
                .barycentricWeights = barycentricWeights,
                .surfaceDirectionUnit = directionUnit,
                .planetRadiusMeters = relief.referenceRadiusMeters,
                .planetSeed = relief.planetSeed,
                .surfaceTemperatureKelvin = temperatureKelvin,
                .cachedProcessCorners = cachedProcessCorners,
                .cellDirections =
                    relief.grid ? std::span(relief.grid->cellDirections) : std::span<const core::Vector3Double>{},
                // Smooth 5-octave log-linear Nyquist rolloff across 64 m..2,048 m chunks (1.0 <= 64 m, 0.0 >= 2,048 m),
                // while forwarding raw un-remapped mesh spacing to the 16 m mesoscale Nyquist band (8..96 m).
                .filterWidthMeters = computeThreeDimensionalMeshRegionalFilterWidthMeters(filterWidthMeters),
                .mesoscaleFilterWidthMeters = filterWidthMeters,
            },
            evaluationInOut.elevationMeters, &resolvedProcessSample, &hasResolvedProcessSample);
    }
    if (!elevationOnly && vertexCellIndices != nullptr) {
        if (!relief.cellOpticalProperties.empty() && !relief.processFields.valid) {
            evaluationInOut.opticalProperties = interpolateTriangleSurfaceOpticalProperties(
                relief.cellOpticalProperties, *vertexCellIndices, barycentricWeights);
        }
        if (relief.processFields.valid) {
            SurfaceProcessPointSample opticsSample{};
            const SurfaceProcessPointSample* activeSample = hasResolvedProcessSample ? &resolvedProcessSample : nullptr;
            if (activeSample == nullptr && cachedProcessCorners != nullptr) {
                opticsSample = interpolateSurfaceProcessCornerSamples(*cachedProcessCorners, barycentricWeights, false);
                activeSample = &opticsSample;
            }
            applyGeologicalSurfaceOpticsOverlay(
                relief.processFields, relief.cellPlasticDamages, relief.cellLiquidMassFractions, &relief.hydrosphere,
                relief.hasAuthoritativeSurfaceWater, *vertexCellIndices, barycentricWeights, directionUnit,
                relief.referenceRadiusMeters, relief.planetSeed, evaluationInOut.elevationMeters,
                macroBaseElevationMeters, temperatureKelvin, filterWidthMeters, evaluationInOut.matteAlbedoRgb,
                &evaluationInOut.opticalProperties, activeSample, landformEvaluation.combinedSlopeMagnitude,
                landformEvaluation.applied ? &landformEvaluation : nullptr, &evaluationInOut.layerStack);
        }
    }
    bool skipAbyssalBasaltCrust =
        relief.hasSolidifiedBasaltCrust && vertexCellIndices != nullptr &&
        isDeepSubmergedAbyssalHydrosphereBed(&relief.hydrosphere, relief.hasAuthoritativeSurfaceWater,
                                             *vertexCellIndices, barycentricWeights, evaluationInOut.elevationMeters);
    bool appliedCratersDuringProbe = false;
    if (skipAbyssalBasaltCrust && relief.hasImpactCraters &&
        (regionalImpactCraters == nullptr || !regionalImpactCraters->valid ||
         !regionalImpactCraters->macroCraters.empty() || !regionalImpactCraters->mesoscaleCraters.empty() ||
         regionalImpactCraters->hoistedEndBandIndex < simulation::crustalImpacts::mesoscaleBandCount)) {
        UnifiedCrustalPointEvaluation craterProbe = evaluationInOut;
        applyImpactCraterCatalogEvaluation(relief, direction, nearestCellIndex, craterProbe, regionalImpactCraters,
                                           vertexCellIndices, &barycentricWeights, true);
        skipAbyssalBasaltCrust =
            isDeepSubmergedAbyssalHydrosphereBed(&relief.hydrosphere, relief.hasAuthoritativeSurfaceWater,
                                                 *vertexCellIndices, barycentricWeights, craterProbe.elevationMeters);
        if (skipAbyssalBasaltCrust) {
            evaluationInOut.elevationMeters = craterProbe.elevationMeters;
            appliedCratersDuringProbe = true;
        }
    }
    if (relief.hasSolidifiedBasaltCrust && vertexCellIndices != nullptr && !skipAbyssalBasaltCrust) {
        const glm::vec3 preBasaltAlbedo = evaluationInOut.matteAlbedoRgb;
        applySolidifiedBasaltCrustOverlay(relief.cellSolidifiedBasaltCrustWeight, *vertexCellIndices,
                                          barycentricWeights, directionUnit, relief.referenceRadiusMeters,
                                          relief.planetSeed, evaluationInOut.elevationMeters, mutableAlbedo,
                                          filterWidthMeters, relief.cellLiquidMassFractions);
        if (!elevationOnly) {
            evaluationInOut.layerStack = applySolidifiedBasaltOverlayToSurfaceMaterialLayerStack(
                evaluationInOut.layerStack, relief.cellSolidifiedBasaltCrustWeight, *vertexCellIndices,
                barycentricWeights, preBasaltAlbedo, evaluationInOut.matteAlbedoRgb);
            if (evaluationInOut.opticalProperties.snowIceCover > 0.0f) {
                evaluationInOut.matteAlbedoRgb = glm::mix(evaluationInOut.matteAlbedoRgb, preBasaltAlbedo,
                                                          evaluationInOut.opticalProperties.snowIceCover);
            }
        }
    }
    if (!appliedCratersDuringProbe) {
        applyImpactCraterCatalogEvaluation(relief, direction, nearestCellIndex, evaluationInOut, regionalImpactCraters,
                                           vertexCellIndices, &barycentricWeights, elevationOnly);
    }
    if (relief.hasAuthoritativeSurfaceWater && vertexCellIndices != nullptr) {
        applyOceanAndSeaIceSurfaceOverlay(
            relief.hydrosphere, *vertexCellIndices, barycentricWeights, directionUnit, relief.referenceRadiusMeters,
            relief.planetSeed, temperatureKelvin, evaluationInOut.elevationMeters, mutableAlbedo, filterWidthMeters,
            &evaluationInOut.oceanSurfaceDecomposition, elevationOnly ? nullptr : &evaluationInOut.opticalProperties);
        if (!evaluationInOut.oceanSurfaceDecomposition.hasWater && landformEvaluation.hasRegionalLakeSurface) {
            const double effectiveRegionalLakeDepthMeters = computeEffectiveRegionalPondedWaterDepthMeters(
                landformEvaluation.hasRegionalLakeSurface, landformEvaluation.regionalLakeSurfaceElevationMeters,
                evaluationInOut.elevationMeters);
            if (effectiveRegionalLakeDepthMeters > 0.0) {
                applyRegionalPondedWaterSurfaceOverlay(effectiveRegionalLakeDepthMeters, temperatureKelvin,
                                                       evaluationInOut.elevationMeters, mutableAlbedo,
                                                       &evaluationInOut.oceanSurfaceDecomposition,
                                                       elevationOnly ? nullptr : &evaluationInOut.opticalProperties);
            }
        }
    }
    if (!elevationOnly) {
        evaluationInOut.opticalProperties = sanitizeSurfaceOpticalProperties(
            evaluationInOut.opticalProperties, evaluationInOut.effectiveTemperatureKelvin);
        evaluationInOut.layerStack = finalizePlanetaryOverlaySurfaceMaterialLayerStack(
            evaluationInOut.layerStack, appliedCratersDuringProbe, evaluationInOut.impactCraterOptical,
            evaluationInOut.oceanSurfaceDecomposition, evaluationInOut.opticalProperties);
    }
}

[[nodiscard]] inline UnifiedCrustalPointEvaluation evaluatePlanetarySurfacePointWithCascade(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& /*vertexDamages*/,
    const std::array<double, 3U>& /*vertexSlopes*/, const std::array<double, 3U>& barycentricWeights,
    float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* /*cascadeOptions*/ = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const std::array<std::uint32_t, 3U>* vertexCellIndices = nullptr, bool elevationOnly = false,
    double filterWidthMeters = 0.25,
    const std::array<SurfaceProcessPointSample, 3U>* cachedProcessCorners = nullptr) noexcept {
    auto evaluated = evaluateLinearColumnSurfacePoint(vertexElevations, barycentricWeights, surfaceTemperatureKelvin,
                                                      fallbackAlbedo);
    applyPlanetaryCrustCratersAndHydrosphere(relief, direction, nearestCellIndex, barycentricWeights,
                                             surfaceTemperatureKelvin, regionalImpactCraters, vertexCellIndices,
                                             elevationOnly, filterWidthMeters, evaluated, cachedProcessCorners);
    return evaluated;
}

[[nodiscard]] inline DualStagePlanetaryPointEvaluation evaluatePlanetarySurfaceDualStagePoint(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& vertexDamages,
    const std::array<double, 3U>& vertexSlopes, const std::array<double, 3U>& barycentricWeights,
    float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo, PlanetaryCascadeEvaluationMode /*evaluationMode*/,
    bool /*cacheOnlyNonBlocking*/, PlanetaryCascadeTileFootprint* /*footprint*/ = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const std::array<std::uint32_t, 3U>* vertexCellIndices = nullptr, bool elevationOnly = false,
    double filterWidthMeters = 0.25,
    const std::array<SurfaceProcessPointSample, 3U>* cachedProcessCorners = nullptr) noexcept {
    const auto primary = evaluatePlanetarySurfacePointWithCascade(
        relief, direction, nearestCellIndex, vertexElevations, vertexDamages, vertexSlopes, barycentricWeights,
        surfaceTemperatureKelvin, fallbackAlbedo, nullptr, regionalImpactCraters, vertexCellIndices, elevationOnly,
        filterWidthMeters, cachedProcessCorners);
    return {.primary = primary, .secondary = primary, .hasDistinctSecondary = false};
}

} // namespace derivean::engine::surfaceExplorer
