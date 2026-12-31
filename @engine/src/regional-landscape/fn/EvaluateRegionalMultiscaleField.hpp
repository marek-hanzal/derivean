#pragma once

#include "multiscale-field/fn/BuildPlanetaryTruthSample.hpp"
#include "multiscale-field/fn/EvaluateMultiscaleFieldContext.hpp"
#include "multiscale-field/schema/MultiscaleFieldContext.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "regional-landscape/fn/RegionalTileForcingHelpers.hpp"
#include "regional-landscape/schema/RegionalLandscapeQueryContext.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::regionalLandscape::detail {

// Evaluates the pure on-demand Regional -> Meso -> Site multiscale context at a unit sphere direction from
// authoritative Voronoi columns, process fields, and hydrosphere state with zero persistent memory overhead.
[[nodiscard]] inline multiscaleField::MultiscaleFieldContext evaluateRegionalSampleMultiscaleField(
    const world::voronoiSphere::VoronoiSphereGrid& grid, const simulation::planetColumns::PlanetColumns& sourceColumns,
    const RegionalLandscapeQueryContext& queryContext, const glm::dvec3& unitDirection, double planetRadiusMeters,
    std::uint64_t planetSeed) noexcept {
    const core::Vector3Double unitNormal = multiscaleField::detail::resolveSurfaceUnitNormal(
        core::Vector3Double{unitDirection.x, unitDirection.y, unitDirection.z}, core::Vector3Double{0.0, 1.0, 0.0});
    const double safeRadiusMeters = (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0)
                                        ? planetRadiusMeters
                                        : multiscaleField::referencePlanetRadiusMeters;
    const core::Vector3Double surfacePointMeters = core::scaleVector(unitNormal, safeRadiusMeters);

    const auto located = world::voronoiSphere::locateDelaunayBarycentric(grid, unitNormal);
    std::array<surfaceExplorer::SurfaceProcessPointSample, 3U> cornerSamples{};
    std::array<glm::dvec3, 3U> cornerDirections{};
    for (std::size_t cornerIndex = 0U; cornerIndex < 3U; ++cornerIndex) {
        const std::uint32_t cellIndex = located.vertexCellIndices[cornerIndex];
        cornerSamples[cornerIndex] = surfaceExplorer::gatherSurfaceProcessCornerSample(
            *queryContext.processFields, queryContext.cellPlasticDamages, cellIndex);
        const core::Vector3Double& cellDirection = grid.cellDirections[cellIndex];
        cornerDirections[cornerIndex] = {cellDirection.coordinateX, cellDirection.coordinateY,
                                         cellDirection.coordinateZ};
    }

    const glm::dvec3 glmUnitNormal{unitNormal.coordinateX, unitNormal.coordinateY, unitNormal.coordinateZ};
    const surfaceExplorer::SurfaceProcessPointSample processSample =
        surfaceExplorer::interpolateSurfaceProcessCornerSamples(cornerSamples, located.barycentricWeights, true,
                                                                &cornerDirections, &glmUnitNormal);
    const double macroElevationMeters = interpolateColumnDouble(
        sourceColumns.elevationMeters, located.vertexCellIndices, located.barycentricWeights, 0.0);
    const double surfaceTemperatureKelvin = interpolateColumnDouble(
        sourceColumns.surfaceTemperatureKelvin, located.vertexCellIndices, located.barycentricWeights, 288.15);

    double waterDepthMeters = 0.0;
    double seaLevelReferenceMeters = std::isfinite(queryContext.processFields->referenceBaseElevationMeters)
                                         ? queryContext.processFields->referenceBaseElevationMeters
                                         : 0.0;
    if (queryContext.hasAuthoritativeSurfaceWater && queryContext.hydrosphere != nullptr &&
        queryContext.hydrosphere->cellWaterDepthMeters.size() == grid.totalCellCount &&
        queryContext.hydrosphere->cellWaterSurfaceElevationMeters.size() == grid.totalCellCount) {
        const surfaceExplorer::detail::ResolvedHydrosphereWetBasin wetBasin =
            surfaceExplorer::detail::resolveHydrosphereWetBasin(*queryContext.hydrosphere, located.vertexCellIndices,
                                                                located.barycentricWeights, false);
        if (wetBasin.valid) {
            seaLevelReferenceMeters = wetBasin.localWaterSurfaceElevationMeters;
            waterDepthMeters = std::max(0.0, wetBasin.localWaterSurfaceElevationMeters - macroElevationMeters);
        }
    }

    const double elevationAboveSeaLevelMeters = macroElevationMeters - seaLevelReferenceMeters;
    const multiscaleField::PlanetaryTruthSample truthSample =
        multiscaleField::buildPlanetaryTruthSampleFromProcessSample(
            processSample, elevationAboveSeaLevelMeters, surfaceTemperatureKelvin, waterDepthMeters, unitNormal);
    return multiscaleField::evaluateMultiscaleFieldContext(truthSample, surfacePointMeters, planetSeed);
}

} // namespace derivean::engine::regionalLandscape::detail
