#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"
#include "world/schema/PlanetAtmosphericRenderingState.hpp"

#include <algorithm>

namespace derivean::render::world {

[[nodiscard]] inline PlanetAtmosphericRenderingState extractPlanetAtmosphericRenderingState(
    const simulation::planetColumns::PlanetColumns& columns, double meanSurfaceTemperatureKelvin) noexcept {
    if (columns.parameters.enableAtmosphere && columns.atmosphere.surfacePressurePascals > 0.0) {
        return PlanetAtmosphericRenderingState{
            .surfaceAtmosphericPressureScale =
                columns.atmosphere.surfacePressurePascals / simulation::columnAtmosphere::standardAtmospherePascals,
            .atmosphericScaleHeightMeters = std::clamp(columns.atmosphere.scaleHeightMeters, 1000.0, 250'000.0),
            .atmosphericOptics = computeAtmosphericOpticalUniformsFromPlanet(
                columns.atmosphere, columns.parameters.surfaceGravityMetersPerSecondSquared,
                meanSurfaceTemperatureKelvin),
        };
    }
    return PlanetAtmosphericRenderingState{};
}

} // namespace derivean::render::world
