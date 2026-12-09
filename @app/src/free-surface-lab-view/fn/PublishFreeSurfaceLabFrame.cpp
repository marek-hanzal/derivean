#include "free-surface-lab-view/fn/PublishFreeSurfaceLabFrame.hpp"

#include "free-surface-lab-view/fn/BuildFreeSurfaceLabFaces.hpp"
#include "free-surface-hydroelastic/constant/FreeSurfaceHydroelasticFixture.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"
#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "ui/service/DiagnosticHud.hpp"

namespace derivean::application::freeSurfaceLab {

bool publishFreeSurfaceLabFrame(ui::DiagnosticHud& inspector,
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state, FreeSurfaceLabReading reading,
    const freeSurfaceThermalOnset::FreeSurfaceThermalOnsetHistory& thermalOnset,
    const simulation::liveCoolingLid::LiveCoolingLidState& liveLid,
    std::vector<render::world::SurfaceVoxelFace>& faces, std::array<glm::vec3, channelCellCount>& cellEmissions) {
    using namespace simulation::conductiveLayerColumn;
    using namespace simulation::layeredCoolingChannel;
    const auto surface = readLayeredChannelSurface(state, channelMassPerMeter, channelGeometry.referenceDepthMeters);
    faces = buildFreeSurfaceLabFaces(surface);
    constexpr std::size_t centerCell = channelCellCount / 2;
    for (std::size_t cell = 0; cell < cellEmissions.size(); ++cell) {
        const auto temperature = reading.covered ? std::optional{preparedLidTemperatureKelvin} :
            readRadiatingBoundaryKelvin(state.columns[cell].front(), columnProperties);
        if (!temperature) return false;
        cellEmissions[cell] = render::world::computeSurfaceEmissionRadiance(*temperature);
        if (cell == centerCell) reading.surfaceTemperatureKelvin = *temperature;
    }
    reading.surfaceOffsetsMeters = surface.cellSurfaceOffsetsMeters;
    reading.centerLayers = state.columns[centerCell];
    reading.columnProperties = &columnProperties;
    reading.centerDepthMeters = channelGeometry.referenceDepthMeters + surface.cellSurfaceOffsetsMeters[centerCell];
    reading.peakFlowMetersPerSecond = measurePeakMobileSpeedMetersPerSecond(state);
    inspector.publishFreeSurfaceLab(reading);
    inspector.publishFreeSurfaceThermalOnset(thermalOnset, liveLid, reading.elapsedSeconds);
    return true;
}

} // namespace derivean::application::freeSurfaceLab
