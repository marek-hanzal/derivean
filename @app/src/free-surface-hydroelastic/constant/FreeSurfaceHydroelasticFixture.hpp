#pragma once

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

namespace derivean::application::freeSurfaceLab {

// Prepared geometry for a short mechanical trial with the solid and liquid phases held adiabatic.
inline constexpr double preparedLidThicknessMeters = engine::surfaceExplorer::surfaceVoxelHeightMeters;
inline constexpr double preparedLidTemperatureKelvin = 1200.0;
// See the thermal diffusion estimate for the live pressure trial in docs/architecture.md.
inline constexpr double coveredTrialDurationSeconds = 4.0;
inline constexpr simulation::freeSurfaceChannel::FreeSurfaceChannelGeometry coveredLiquidGeometry{
    channelGeometry.cellLengthMeters, channelGeometry.widthMeters, channelGeometry.referenceDepthMeters - preparedLidThicknessMeters,
    channelGeometry.densityKilogramsPerCubicMeter, channelGeometry.gravityMetersPerSecondSquared,
};

} // namespace derivean::application::freeSurfaceLab
