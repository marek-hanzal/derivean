#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"
#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-heating/schema/SurfaceHeatingPatch.hpp"
#include "post-impact-surface-patch/constant/PostImpactColumnWidth.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

namespace derivean::application {

[[nodiscard]] inline render::world::SurfaceHeatingPatch buildSurfaceHeatingPatch(
    const engine::surfaceExplorer::SurfaceExplorer& site, const SurfaceCoolingReadings& readings) {
    using namespace engine::surfaceExplorer;
    using namespace simulation::postImpact;
    render::world::SurfaceHeatingPatch patch{{site.east, site.up, site.south, snapSurfaceFootprintWidthCells(postImpactColumnWidthMeters),
        makeSurfaceVoxelColumn(readings.referenceVolumeChangeCubicMetersPerSquareMeter, surfaceRadiusMeters), {}}, {}};
    for (std::size_t column = 0; column < readings.patch.columns.size(); ++column) {
        const auto& source = readings.patch.columns[column];
        patch.relief.columns[column] = makeSurfaceVoxelColumn(source.volumeChangeCubicMetersPerSquareMeter, surfaceRadiusMeters);
        patch.emission[column] = render::world::computeSurfaceEmissionRadiance(source.surfaceTemperatureKelvin);
    }
    return patch;
}

} // namespace derivean::application
