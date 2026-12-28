#pragma once

#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "regional-landscape/fn/MesoscaleTileBlendSet.hpp"
#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"
#include "surface-relief/fn/EvaluateImpactCraterOpticalOverlay.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "surface-relief/fn/InterpolateBaseSurfaceRelief.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/schema/SurfaceMaterialSample.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world::detail {

// Samples coarse beam-averaged surface relief for exposure metering: preserves macro impact basins, water/sea-ice
// decomposition, local flow, Wien photometric magma mean, and live bolide/seismic incandescence while skipping
// sub-beam mesoscale crater synthesis and zero-mean micro-Voronoi basalt relief.
[[nodiscard]] inline engine::surfaceExplorer::SurfaceMaterialSample sampleExposureGroundSurface(
    const engine::surfaceExplorer::SurfaceRelief& relief, const glm::dvec3& hitWorldDirection,
    std::uint32_t& localTriangleHint, double filterWidthMeters, double& sampledElevationMetersOut) noexcept {
    using namespace engine::surfaceExplorer;
    double elevationMeters = surfaceVoxelColumnElevationMeters(relief.reference);
    SurfaceMaterialSample sample{
        .column = relief.reference,
        .surfaceTemperatureKelvin = 0.0f,
        .matteAlbedoRgb = defaultMatteSurfaceAlbedoRgb,
    };
    if (relief.planetaryCells && hasValidPlanetarySurfaceRelief(*relief.planetaryCells)) {
        const PlanetarySurfaceRelief& planetary = *relief.planetaryCells;
        if (!planetary.interpolateDelaunay) {
            const double coarseExposureFilterWidthMeters =
                std::max(filterWidthMeters, engine::regionalLandscape::mesoscaleFilterWidthEndMeters);
            sample = samplePlanetarySurfaceWithHint(planetary, hitWorldDirection, localTriangleHint, &elevationMeters,
                                                    nullptr, nullptr, false, nullptr, coarseExposureFilterWidthMeters);
        } else {
            const auto located =
                locatePlanetaryDelaunayTriangleWithHint(planetary, hitWorldDirection, localTriangleHint, false);
            auto evaluated = evaluateLinearColumnSurfacePoint(located.vertexElevations, located.barycentricWeights,
                                                              located.surfaceTemperatureKelvin, located.fallbackAlbedo);
            if (planetary.hasImpactCraters && planetary.grid && planetary.impactCatalog &&
                planetary.impactSpatialIndex && planetary.impactSpatialIndex->hasAnyActiveCraters) {
                const auto craterSample = simulation::crustalImpacts::evaluateMacroImpactCratersAtDirection(
                    *planetary.impactCatalog, *planetary.impactSpatialIndex, located.direction,
                    located.nearestCellIndex, filterWidthMeters, false, false);
                evaluated.elevationMeters += craterSample.elevationDeltaMeters;
                if (craterSample.exposedOpticalExcavationDepthMeters > 0.0 || craterSample.wallTalusFraction > 0.0 ||
                    craterSample.ejectaThicknessMeters > 0.0 || craterSample.ejectaRayIntensity > 0.0 ||
                    craterSample.brecciaDamageBoost > 0.0 || craterSample.boulderCoverage > 0.0 ||
                    craterSample.regolithRoughnessVariation != 0.0) {
                    applyImpactCraterOpticalOverlay(craterSample.exposedOpticalExcavationDepthMeters,
                                                    craterSample.wallTalusFraction, craterSample.ejectaThicknessMeters,
                                                    craterSample.ejectaRayIntensity, craterSample.brecciaDamageBoost,
                                                    craterSample.boulderCoverage,
                                                    craterSample.regolithRoughnessVariation, evaluated.matteAlbedoRgb);
                }
            }
            if (planetary.hasAuthoritativeSurfaceWater) {
                applyOceanAndSeaIceSurfaceOverlay(
                    planetary.hydrosphere, located.vertexCellIndices, located.barycentricWeights,
                    glm::dvec3{located.direction.coordinateX, located.direction.coordinateY,
                               located.direction.coordinateZ},
                    planetary.referenceRadiusMeters, planetary.planetSeed,
                    static_cast<double>(located.surfaceTemperatureKelvin), evaluated.elevationMeters,
                    &evaluated.matteAlbedoRgb, filterWidthMeters, &evaluated.oceanSurfaceDecomposition);
            }
            elevationMeters = evaluated.elevationMeters;
            sample = buildPlanetaryMaterialSample(planetary, evaluated, located);
        }
    }
    if (hasAnyActiveSurfaceReliefOverlay(relief)) {
        compositeSurfaceReliefOverlays(relief, hitWorldDirection, true, true, sample, elevationMeters);
    }
    sampledElevationMetersOut = elevationMeters;
    return sample;
}

} // namespace derivean::render::world::detail
