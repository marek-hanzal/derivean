#pragma once

#include "lid-voxel-column/fn/MakeLidVoxelColumn.hpp"
#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"
#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-heating/schema/SurfaceHeatingPatch.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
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
    double regionalTemperatureKelvin = readings.referenceTemperatureKelvin;
    double regionalFreeVolume = readings.referenceVolumeChangeCubicMetersPerSquareMeter;
    double substrateVolumeChangeCubicMetersPerSquareMeter = 0.0;
    if (readings.planet) {
        patch.relief.regions = buildRegionalSurfaceRelief(*readings.planet, surfaceRadiusMeters);
        const auto region = locatePostImpactPlanetRegion({site.up.x, site.up.y, site.up.z});
        patch.relief.reference = patch.relief.regions->columns[region];
        regionalTemperatureKelvin = readings.planet->surfaceTemperaturesKelvin[region];
        regionalFreeVolume = readings.planet->surfaceContraction[region].volumeChangeCubicMetersPerSquareMeter;
        if (readings.planet->lidTransport) {
            substrateVolumeChangeCubicMetersPerSquareMeter =
                readings.planet->lidTransport->substrateVolumeChangeCubicMetersPerSquareMeter[region];
        }
    }
    const double referenceVolume = readings.referenceVolumeChangeCubicMetersPerSquareMeter;
    for (std::size_t column = 0; column < readings.patch.columns.size(); ++column) {
        const auto& source = readings.patch.columns[column];
        const double freeVolume = patch.relief.regions ?
            regionalFreeVolume + (source.volumeChangeCubicMetersPerSquareMeter - referenceVolume) :
            source.volumeChangeCubicMetersPerSquareMeter;
        patch.relief.columns[column] = makeLidVoxelColumn(
            freeVolume, source.solidDepthMeters, substrateVolumeChangeCubicMetersPerSquareMeter, surfaceRadiusMeters);
        // A column without an experimental temperature difference shows the planet's own material temperature.
        const double temperatureKelvin = source.surfaceTemperatureKelvin == readings.referenceTemperatureKelvin ?
            regionalTemperatureKelvin : source.surfaceTemperatureKelvin;
        patch.emission[column] = render::world::computeSurfaceEmissionRadiance(temperatureKelvin);
    }
    return patch;
}

} // namespace derivean::application
