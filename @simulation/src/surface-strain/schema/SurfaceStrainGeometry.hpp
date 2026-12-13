#pragma once

#include "surface-strain/schema/SurfaceStrainStencil.hpp"

#include <vector>

namespace derivean::simulation::planet {

struct SurfaceStrainGeometry {
    double radiusMeters{};
    std::vector<SurfaceStrainStencil> stencils;
};

} // namespace derivean::simulation::planet
