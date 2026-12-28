#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::brittleDiscontinuity {

// Evaluated cross-cutting sheet or cylindrical intrusive body and surrounding contact-cementation aureole.
struct CrossCuttingIntrusionBody {
    double intrusionOccupancyFraction = 0.0;
    double contactAureoleFraction = 0.0;
    double contactCementationBoost = 0.0;
    double signedWallDistanceMeters = 1.0e9;
    glm::dvec3 wallNormalUnitDirection{0.0, 0.0, 0.0};
    bool isCylindricalConduit = false;
};

} // namespace derivean::engine::brittleDiscontinuity
