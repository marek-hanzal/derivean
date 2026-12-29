#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::terrainArchetypes {

WorldArchetypeContext buildWorldArchetypeContextFromSurfaceVoxelColumn(
    const surfaceExplorer::SurfaceVoxelColumn& voxelColumn, const core::Vector3Double& unitDirection,
    double planetRadiusMeters, const WorldArchetypeContext* baseColumnContext,
    const LiveArchetypeEvents& liveEvents) noexcept {
    WorldArchetypeContext context = baseColumnContext != nullptr ? *baseColumnContext : WorldArchetypeContext{};
    const double resolvedRadiusMeters = (std::isfinite(planetRadiusMeters) && planetRadiusMeters > 0.0)
                                            ? planetRadiusMeters
                                            : defaultPlanetRadiusMeters;
    context.planetRadiusMeters = resolvedRadiusMeters;
    context.unitDirection = detail::sanitizeUnitDirectionVector(unitDirection);
    context.elevationMeters = surfaceExplorer::surfaceVoxelColumnElevationMeters(voxelColumn);
    context.worldPositionMeters =
        core::scaleVector(context.unitDirection, resolvedRadiusMeters + context.elevationMeters);
    return applyLiveArchetypeEvents(context, liveEvents);
}

WorldArchetypeContext buildWorldArchetypeContextFromSurfaceMaterialSample(
    const surfaceExplorer::SurfaceMaterialSample& materialSample, const core::Vector3Double& unitDirection,
    double planetRadiusMeters, const LiveArchetypeEvents& liveEvents) noexcept {
    WorldArchetypeContext context =
        buildWorldArchetypeContextFromSurfaceVoxelColumn(materialSample.column, unitDirection, planetRadiusMeters);
    context.columnIndex = materialSample.nearestColumnIndex;
    const double temperatureKelvin = detail::sanitizeFiniteDouble(materialSample.surfaceTemperatureKelvin, 0.0);
    context.surfaceTemperatureKelvin = temperatureKelvin > 0.0 ? temperatureKelvin : defaultSurfaceTemperatureKelvin;
    context.surfaceLiquidFraction = detail::sanitizeClampedUnitDouble(materialSample.liquidMassFraction);
    if (materialSample.oceanSurfaceDecomposition.hasWater) {
        context.elevationMeters = detail::sanitizeFiniteDouble(
            materialSample.oceanSurfaceDecomposition.solidBedElevationMeters, context.elevationMeters);
        context.worldPositionMeters =
            core::scaleVector(context.unitDirection, context.planetRadiusMeters + context.elevationMeters);
        context.waterDepthMeters =
            detail::sanitizeNonNegativeDouble(materialSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters);
        context.surfaceIceFraction =
            detail::sanitizeClampedUnitDouble(materialSample.oceanSurfaceDecomposition.seaIceConcentrationFraction);
    }
    context.poreMoistureFraction = detail::sanitizeClampedUnitDouble(materialSample.opticalProperties.wetness);
    const double snowFraction =
        std::max(detail::sanitizeClampedUnitDouble(materialSample.layerStack.snowBlanketFraction),
                 detail::sanitizeClampedUnitDouble(materialSample.opticalProperties.snowIceCover));
    if (context.waterDepthMeters < liquidWaterMinimumDepthMeters && snowFraction > 0.0) {
        context.snowMassKilogramsPerSquareMeter =
            snowFraction * snowCapFullOpticalThicknessMeters * snowPackBulkDensityKilogramsPerCubicMeter;
    }
    context.soilThicknessMeters = detail::sanitizeClampedUnitDouble(materialSample.layerStack.soilCoverFraction);
    if (materialSample.layerStack.lithologyFamily == surfaceExplorer::surfaceLithologyFamilyBasaltMafic) {
        context.basaltFraction = 1.0;
    } else if (materialSample.layerStack.lithologyFamily == surfaceExplorer::surfaceLithologyFamilyGraniteFelsic) {
        context.felsicFraction = 1.0;
    } else if (materialSample.layerStack.lithologyFamily == surfaceExplorer::surfaceLithologyFamilyLimestoneCarbonate) {
        context.carbonateFraction = 1.0;
    }
    return applyLiveArchetypeEvents(context, liveEvents);
}

} // namespace derivean::engine::terrainArchetypes
