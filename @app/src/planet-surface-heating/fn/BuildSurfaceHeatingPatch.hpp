#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"
#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-heating/schema/SurfaceHeatingPatch.hpp"
#include "post-impact-surface-patch/constant/PostImpactColumnWidth.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

namespace derivean::application {

[[nodiscard]] inline render::world::SurfaceHeatingPatch buildSurfaceHeatingPatch(
    const engine::surfaceExplorer::SurfaceExplorer& site, const SurfaceCoolingReadings& readings) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::postImpact;
    render::world::SurfaceHeatingPatch patch{{site.east, site.up, site.south, snapSurfaceFootprintWidthCells(postImpactColumnWidthMeters),
        makeSurfaceVoxelColumn(readings.referenceVolumeChangeCubicMetersPerSquareMeter, surfaceRadiusMeters), {}}, {}};
    if (readings.planet) {
        patch.relief.regions = buildRegionalSurfaceRelief(*readings.planet, surfaceRadiusMeters);
        patch.relief.reference = readRegionalSurfaceColumn(*patch.relief.regions, site.up);
    }
    const double referenceVolume = readings.referenceVolumeChangeCubicMetersPerSquareMeter;
    for (std::size_t column = 0; column < readings.patch.columns.size(); ++column) {
        const auto& source = readings.patch.columns[column];
        const double volume = patch.relief.regions ?
            patch.relief.reference.volumeChangeCubicMetersPerSquareMeter + (source.volumeChangeCubicMetersPerSquareMeter - referenceVolume) :
            source.volumeChangeCubicMetersPerSquareMeter;
        patch.relief.columns[column] = makeSurfaceVoxelColumn(volume, surfaceRadiusMeters);
        patch.emission[column] = render::world::computeSurfaceEmissionRadiance(source.surfaceTemperatureKelvin);
    }
    return patch;
}

} // namespace derivean::application
