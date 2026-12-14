#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::render {
// Irradiance at normal incidence per linear sRGB channel, with neutral illumination.
// The half-response is the radiance for which the strongest channel maps to 0.5 before encoding.
struct ThermalLighting {
    double emissivity;
    double irradianceWattsPerSquareMeter;
    world::Vector3Double towardLight;
    double halfResponseWattsPerSquareMeterSteradian;
    double reflectionExposure = 1;
};
} // namespace derivean::render
