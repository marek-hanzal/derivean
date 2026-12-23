#pragma once

#include "world/fn/PhysicalCameraExposure.hpp"

namespace derivean::render::world {

// Atmospheric optical transmittance, diffuse sky irradiance, solar/thermal skyglow, and bounded overcast exposure
// ceiling precomputed once per frame for planet-surface physical camera exposure metering.
struct SurfaceExposureAtmosphereProbe {
    double meteredSkyLuminance = 0.0;
    double atmosphericDirectSunTransmission = 1.0;
    double atmosphericDiffuseSkyIrradiance = 0.0;
    float maximumCameraExposureScale = nominalCameraExposureScale;
};

} // namespace derivean::render::world
