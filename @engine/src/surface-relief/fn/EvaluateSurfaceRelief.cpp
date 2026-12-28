#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"

namespace derivean::engine::surfaceExplorer {

SurfaceMaterialSample sampleSurfaceReliefWithHint(
    const SurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    double* continuousElevationOut, const regionalCrustCascade::RegionalCascadeSamplingOptions* cascadeOptions,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters, bool elevationOnly,
    const SingleDelaunayTriangleRegion* singleTriangleRegion, double filterWidthMeters) noexcept {
    double elevationMeters = surfaceVoxelColumnElevationMeters(relief.reference);
    SurfaceMaterialSample sample{
        .column = relief.reference,
        .surfaceTemperatureKelvin = 0.0f,
        .matteAlbedoRgb = defaultMatteSurfaceAlbedoRgb,
        .layerStack = {.mineralSubstrateAlbedoRgb = defaultMatteSurfaceAlbedoRgb},
    };
    if (relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) {
        sample = samplePlanetarySurfaceWithHint(*relief.planetaryCells, surfaceDirection, hintTriangleIndex,
                                                &elevationMeters, cascadeOptions, regionalImpactCraters, elevationOnly,
                                                singleTriangleRegion, filterWidthMeters);
    }
    const bool usePhotometricAreaAverage = cascadeOptions != nullptr && cascadeOptions->allowNonBlockingVisualFallback;
    compositeSurfaceReliefOverlays(relief, surfaceDirection, usePhotometricAreaAverage, true, sample, elevationMeters);
    if (continuousElevationOut != nullptr) {
        *continuousElevationOut = elevationMeters;
    }
    return sample;
}

DualStageSurfaceMaterialSample sampleSurfaceReliefDualStageWithHint(
    const SurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    PlanetaryCascadeEvaluationMode evaluationMode, bool cacheOnlyNonBlocking, PlanetaryCascadeTileFootprint* footprint,
    bool includeDepositedBolideVoxels, const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    bool elevationOnly) {
    DualStageSurfaceMaterialSample result{};
    if (relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) {
        result = samplePlanetarySurfaceDualStageWithHint(*relief.planetaryCells, surfaceDirection, hintTriangleIndex,
                                                         evaluationMode, cacheOnlyNonBlocking, footprint,
                                                         regionalImpactCraters, elevationOnly);
    } else {
        result.primary.column = relief.reference;
        result.primary.matteAlbedoRgb = defaultMatteSurfaceAlbedoRgb;
        result.primary.layerStack.mineralSubstrateAlbedoRgb = defaultMatteSurfaceAlbedoRgb;
        result.primaryElevationMeters = surfaceVoxelColumnElevationMeters(relief.reference);
        result.secondary = result.primary;
        result.secondaryElevationMeters = result.primaryElevationMeters;
    }
    if (hasAnyActiveSurfaceReliefOverlay(relief)) {
        compositeSurfaceReliefOverlays(relief, surfaceDirection, false, includeDepositedBolideVoxels, result.primary,
                                       result.primaryElevationMeters);
        if (result.hasDistinctSecondary) {
            compositeSurfaceReliefOverlays(relief, surfaceDirection, false, includeDepositedBolideVoxels,
                                           result.secondary, result.secondaryElevationMeters);
        } else {
            result.secondary = result.primary;
            result.secondaryElevationMeters = result.primaryElevationMeters;
        }
    }
    return result;
}

SurfaceVoxelColumn sampleSurfaceVoxelColumn(const SurfaceRelief& relief, glm::dvec3 surfaceDirection) noexcept {
    if (hasAnyActiveSurfaceReliefOverlay(relief)) {
        std::uint32_t hint = invalidDelaunayTriangleHint;
        return sampleSurfaceReliefWithHint(relief, surfaceDirection, hint, nullptr, nullptr, nullptr, true).column;
    }
    return relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells)
               ? readPlanetarySurfaceVoxelColumn(*relief.planetaryCells, surfaceDirection)
               : relief.reference;
}

double sampleSurfaceReliefElevationMeters(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                          double /*radiusMeters*/) noexcept {
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    double continuousElevationMeters = 0.0;
    static_cast<void>(sampleSurfaceReliefWithHint(relief, surfaceDirection, triangleHint, &continuousElevationMeters,
                                                  nullptr, nullptr, true));
    return continuousElevationMeters;
}

} // namespace derivean::engine::surfaceExplorer
