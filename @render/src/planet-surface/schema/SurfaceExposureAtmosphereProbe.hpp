#pragma once

namespace derivean::render::world {

// Atmospheric optical transmittance, diffuse sky irradiance, and lower-boundary thermal skyglow
// precomputed once per frame for planet-surface physical camera exposure metering.
struct SurfaceExposureAtmosphereProbe {
    double meteredSkyLuminance = 0.0;
    double atmosphericDirectSunTransmission = 1.0;
    double atmosphericDiffuseSkyIrradiance = 0.0;
};

} // namespace derivean::render::world
