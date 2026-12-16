#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Pure live astronomical lunar + solar degree-2 tidal forcing and local solar irradiance.
struct LocalAstronomicalTidalForcing {
    double equilibriumTidalBulgeMeters = 0.0;
    double lunarTidalPotentialScale = 0.0;
    double solarTidalPotentialScale = 0.0;
    glm::dvec3 moonDirectionUnit{1.0, 0.0, 0.0};
    glm::dvec3 sunDirectionUnit{0.0, 0.0, 1.0};
    double solarIrradianceWattsPerSquareMeter = 0.0;
    double subsolarIrradianceWattsPerSquareMeter = 0.0;
};

} // namespace derivean::engine::surfaceFlowPatch
