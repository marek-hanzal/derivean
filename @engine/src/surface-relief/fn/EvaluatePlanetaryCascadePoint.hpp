#pragma once

#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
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

[[nodiscard]] inline UnifiedCrustalPointEvaluation evaluatePlanetarySurfacePointWithCascade(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& /*vertexDamages*/,
    const std::array<double, 3U>& /*vertexHorizons*/, const std::array<double, 3U>& /*vertexSlopes*/,
    const std::array<CellStratigraphySummary, 3U>& /*vertexStratigraphy*/,
    const std::array<double, 3U>& barycentricWeights, float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* /*cascadeOptions*/ = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const std::array<std::uint32_t, 3U>* vertexCellIndices = nullptr, bool elevationOnly = false,
    double filterWidthMeters = 0.25) noexcept {
    auto evaluated = evaluateLinearColumnSurfacePoint(vertexElevations, barycentricWeights, surfaceTemperatureKelvin,
                                                      fallbackAlbedo);
    if (relief.hasSolidifiedBasaltCrust && vertexCellIndices != nullptr) {
        applySolidifiedBasaltCrustOverlay(
            relief.cellSolidifiedBasaltCrustWeight, *vertexCellIndices, barycentricWeights,
            glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ},
            relief.referenceRadiusMeters, relief.planetSeed, evaluated.elevationMeters,
            elevationOnly ? nullptr : &evaluated.matteAlbedoRgb, filterWidthMeters, relief.cellLiquidMassFractions,
            relief.cellMeltPercolationThresholds);
    }
    applyImpactCraterCatalogEvaluation(relief, direction, nearestCellIndex, evaluated, regionalImpactCraters,
                                       vertexCellIndices, &barycentricWeights, elevationOnly);
    if (relief.hasAuthoritativeSurfaceWater && vertexCellIndices != nullptr) {
        applyOceanAndSeaIceSurfaceOverlay(
            relief.hydrosphere, *vertexCellIndices, barycentricWeights,
            glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ},
            relief.referenceRadiusMeters, relief.planetSeed, static_cast<double>(surfaceTemperatureKelvin),
            evaluated.elevationMeters, elevationOnly ? nullptr : &evaluated.matteAlbedoRgb, filterWidthMeters,
            &evaluated.oceanSurfaceDecomposition);
    }
    return evaluated;
}

[[nodiscard]] inline DualStagePlanetaryPointEvaluation evaluatePlanetarySurfaceDualStagePoint(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& /*vertexDamages*/,
    const std::array<double, 3U>& /*vertexHorizons*/, const std::array<double, 3U>& /*vertexSlopes*/,
    const std::array<CellStratigraphySummary, 3U>& /*vertexStratigraphy*/,
    const std::array<double, 3U>& barycentricWeights, float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo,
    PlanetaryCascadeEvaluationMode /*evaluationMode*/, bool /*cacheOnlyNonBlocking*/,
    PlanetaryCascadeTileFootprint* /*footprint*/ = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const std::array<std::uint32_t, 3U>* vertexCellIndices = nullptr, bool elevationOnly = false,
    double filterWidthMeters = 0.25) noexcept {
    auto primary = evaluateLinearColumnSurfacePoint(vertexElevations, barycentricWeights, surfaceTemperatureKelvin,
                                                    fallbackAlbedo);
    if (relief.hasSolidifiedBasaltCrust && vertexCellIndices != nullptr) {
        applySolidifiedBasaltCrustOverlay(
            relief.cellSolidifiedBasaltCrustWeight, *vertexCellIndices, barycentricWeights,
            glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ},
            relief.referenceRadiusMeters, relief.planetSeed, primary.elevationMeters,
            elevationOnly ? nullptr : &primary.matteAlbedoRgb, filterWidthMeters, relief.cellLiquidMassFractions,
            relief.cellMeltPercolationThresholds);
    }
    applyImpactCraterCatalogEvaluation(relief, direction, nearestCellIndex, primary, regionalImpactCraters,
                                       vertexCellIndices, &barycentricWeights, elevationOnly);
    if (relief.hasAuthoritativeSurfaceWater && vertexCellIndices != nullptr) {
        applyOceanAndSeaIceSurfaceOverlay(
            relief.hydrosphere, *vertexCellIndices, barycentricWeights,
            glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ},
            relief.referenceRadiusMeters, relief.planetSeed, static_cast<double>(surfaceTemperatureKelvin),
            primary.elevationMeters, elevationOnly ? nullptr : &primary.matteAlbedoRgb, filterWidthMeters,
            &primary.oceanSurfaceDecomposition);
    }
    return DualStagePlanetaryPointEvaluation{
        .primary = primary,
        .secondary = primary,
        .hasDistinctSecondary = false,
    };
}

} // namespace derivean::engine::surfaceExplorer
