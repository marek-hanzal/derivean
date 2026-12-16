#pragma once

#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

// Authoritative planet-wide optical and thermal telemetry driving physical Lunar Earthshine.
struct PlanetEarthshineState {
    double globalMeanSurfaceTemperatureKelvin = 288.0;
    double meanSurfaceBondAlbedo = 0.14;
    math::Vector3Double meanSurfaceReflectanceRgb{0.14, 0.14, 0.15};
    math::Vector3Double meanThermalEmissionLinearRgb{0.0, 0.0, 0.0};
    double hotIncandescentSurfaceFraction = 0.0;
};

// Packed physical Lunar Earthshine chromaticity and linear illumination strength on the Moon.
struct LunarEarthshineState {
    math::Vector3Double colorLinearRgb{0.0, 0.0, 0.0};
    double strength = 0.0;
};

} // namespace derivean::simulation::astronomy
