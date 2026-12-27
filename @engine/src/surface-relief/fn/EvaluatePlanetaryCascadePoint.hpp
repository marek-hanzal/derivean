#pragma once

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

#include <algorithm>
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

[[nodiscard]] inline bool isDeepSubmergedAbyssalBed(const PlanetarySurfaceRelief& relief,
                                                    const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                    const std::array<double, 3U>& barycentricWeights,
                                                    double bedElevationMeters) noexcept {
    return isDeepSubmergedAbyssalHydrosphereBed(&relief.hydrosphere, relief.hasAuthoritativeSurfaceWater,
                                                vertexCellIndices, barycentricWeights, bedElevationMeters);
}

inline void applyPlanetaryCrustCratersAndHydrosphere(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& barycentricWeights, float surfaceTemperatureKelvin,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const std::array<std::uint32_t, 3U>* vertexCellIndices, bool elevationOnly, double filterWidthMeters,
    UnifiedCrustalPointEvaluation& evaluationInOut,
    const std::array<SurfaceProcessPointSample, 3U>* cachedProcessCorners = nullptr) noexcept {
    const double macroBaseElevationMeters = evaluationInOut.elevationMeters;
    const glm::dvec3 directionUnit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
    SurfaceProcessPointSample resolvedProcessSample{};
    bool hasResolvedProcessSample = false;
    MultiscaleLandformEvaluation& landformEvaluation = evaluationInOut.landformEvaluation;
    landformEvaluation = {};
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
                .surfaceTemperatureKelvin = static_cast<double>(surfaceTemperatureKelvin),
                .cachedProcessCorners = cachedProcessCorners,
                .cellDirections = relief.grid ? std::span<const core::Vector3Double>(relief.grid->cellDirections)
                                              : std::span<const core::Vector3Double>{},
                // 3D meshes need >= 4*h anti-aliasing against the 488 m regional grid: exact 1.0 through 8 km chunks
                // (0..32 km), smooth rolloff at 16 km, and exact 0.0 for aliased >= 32 km horizon chunks.
                .filterWidthMeters = 4.0 * filterWidthMeters,
            },
            evaluationInOut.elevationMeters, &resolvedProcessSample, &hasResolvedProcessSample);
    }
    if (!elevationOnly && vertexCellIndices != nullptr) {
        if (!relief.cellOpticalProperties.empty() && !relief.processFields.valid) {
            evaluationInOut.opticalProperties = interpolateTriangleSurfaceOpticalProperties(
                relief.cellOpticalProperties, *vertexCellIndices, barycentricWeights);
        }
        if (relief.processFields.valid) {
            SurfaceProcessPointSample opticsProcessSample{};
            const SurfaceProcessPointSample* activeProcessSample = nullptr;
            if (hasResolvedProcessSample) {
                activeProcessSample = &resolvedProcessSample;
            } else if (cachedProcessCorners != nullptr) {
                opticsProcessSample =
                    interpolateSurfaceProcessCornerSamples(*cachedProcessCorners, barycentricWeights, false);
                activeProcessSample = &opticsProcessSample;
            }
            applyGeologicalSurfaceOpticsOverlay(
                relief.processFields, relief.cellPlasticDamages, relief.cellLiquidMassFractions, &relief.hydrosphere,
                relief.hasAuthoritativeSurfaceWater, *vertexCellIndices, barycentricWeights, directionUnit,
                relief.referenceRadiusMeters, relief.planetSeed, evaluationInOut.elevationMeters,
                macroBaseElevationMeters, static_cast<double>(surfaceTemperatureKelvin), filterWidthMeters,
                evaluationInOut.matteAlbedoRgb, &evaluationInOut.opticalProperties, activeProcessSample,
                landformEvaluation.combinedSlopeMagnitude, landformEvaluation.applied ? &landformEvaluation : nullptr,
                &evaluationInOut.layerStack);
        }
    }
    bool skipAbyssalBasaltCrust =
        relief.hasSolidifiedBasaltCrust && vertexCellIndices != nullptr &&
        isDeepSubmergedAbyssalBed(relief, *vertexCellIndices, barycentricWeights, evaluationInOut.elevationMeters);
    bool appliedCratersDuringProbe = false;
    if (skipAbyssalBasaltCrust && relief.hasImpactCraters &&
        (regionalImpactCraters == nullptr || !regionalImpactCraters->valid ||
         !regionalImpactCraters->macroCraters.empty() || !regionalImpactCraters->mesoscaleCraters.empty() ||
         regionalImpactCraters->hoistedEndBandIndex < simulation::crustalImpacts::mesoscaleBandCount)) {
        UnifiedCrustalPointEvaluation craterProbe = evaluationInOut;
        applyImpactCraterCatalogEvaluation(relief, direction, nearestCellIndex, craterProbe, regionalImpactCraters,
                                           vertexCellIndices, &barycentricWeights, true);
        skipAbyssalBasaltCrust =
            isDeepSubmergedAbyssalBed(relief, *vertexCellIndices, barycentricWeights, craterProbe.elevationMeters);
        if (skipAbyssalBasaltCrust) {
            evaluationInOut.elevationMeters = craterProbe.elevationMeters;
            appliedCratersDuringProbe = true;
        }
    }
    if (relief.hasSolidifiedBasaltCrust && vertexCellIndices != nullptr && !skipAbyssalBasaltCrust) {
        const glm::vec3 preBasaltAlbedo = evaluationInOut.matteAlbedoRgb;
        applySolidifiedBasaltCrustOverlay(relief.cellSolidifiedBasaltCrustWeight, *vertexCellIndices,
                                          barycentricWeights, directionUnit, relief.referenceRadiusMeters,
                                          relief.planetSeed, evaluationInOut.elevationMeters,
                                          elevationOnly ? nullptr : &evaluationInOut.matteAlbedoRgb, filterWidthMeters,
                                          relief.cellLiquidMassFractions);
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
            relief.planetSeed, static_cast<double>(surfaceTemperatureKelvin), evaluationInOut.elevationMeters,
            elevationOnly ? nullptr : &evaluationInOut.matteAlbedoRgb, filterWidthMeters,
            &evaluationInOut.oceanSurfaceDecomposition, elevationOnly ? nullptr : &evaluationInOut.opticalProperties);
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
