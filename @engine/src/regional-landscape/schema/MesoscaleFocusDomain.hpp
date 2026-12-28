#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::regionalLandscape {

// Optional landing-zone spatial focus window scoping 16 m mesoscale stratified refinement with a C^2 quintic smooth
// handoff back to the ~500 m regional surface across [innerFullRadiusMeters, outerHandoffRadiusMeters].
// When active == false, 16 m mesoscale refinement is planet-global (observer-independent) within the fine filter band.
struct MesoscaleFocusDomain {
    bool active = false;
    glm::dvec3 centerUnitDirection{0.0, 1.0, 0.0};
    double innerFullRadiusMeters = 8'000.0;
    double outerHandoffRadiusMeters = 12'000.0;
};

} // namespace derivean::engine::regionalLandscape
