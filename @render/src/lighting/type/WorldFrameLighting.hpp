#pragma once

#include "lighting/type/SkyLightingState.hpp"

namespace derivean::render::world {

struct WorldFrameLighting {
    SkyLightingState skyLight;
    double solarIrradianceScale;
    float surfaceAtmosphericOpticalDepthScale;
};

} // namespace derivean::render::world
