#pragma once

#include "world/schema/AtmosphericOpticalUniforms.hpp"

namespace derivean::render::world {

// Authoritative planetary atmosphere rendering parameters extracted from committed PlanetColumns.
struct PlanetAtmosphericRenderingState {
    double surfaceAtmosphericPressureScale = 0.0;
    double atmosphericScaleHeightMeters = 8400.0;
    AtmosphericOpticalUniforms atmosphericOptics{};
};

} // namespace derivean::render::world
