#pragma once

#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

// Authoritative instantaneous state of a rare seed-driven Galactic Supernova or its expanding
// Sedov-Taylor supernova remnant ring (SNR) in IAU J2000 Galactic coordinates.
struct GalacticSupernovaState {
    math::Vector3Double galacticDirectionUnit{1.0, 0.0, 0.0};
    math::Vector3Double colorLinearRgb{0.80, 0.91, 1.12};
    double outburstIntensity = 0.0;
    double remnantIntensity = 0.0;
    double remnantAngularRadiusRadians = 0.0;
    double filamentPhaseRadians = 0.0;
    double elapsedSinceCollapseSeconds = -1.0;
    double galacticLatitudeRadians = 0.0;
    bool active = false;
};

} // namespace derivean::simulation::astronomy
