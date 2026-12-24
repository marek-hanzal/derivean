#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring {

// Directed Hermite crossing point and outward unit normal along one sign-changing grid edge (Ju et al. 2002).
struct HermiteEdgeCrossing {
    glm::dvec3 positionMeters{};
    glm::dvec3 unitNormal{0.0, 1.0, 0.0};
    bool valid = false;
};

} // namespace derivean::engine::dualContouring
