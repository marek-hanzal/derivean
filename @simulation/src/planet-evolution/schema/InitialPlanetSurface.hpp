#pragma once

#include "crustal-surface/schema/CrustalSurfaceState.hpp"

#include <vector>

namespace derivean::simulation::planetEvolution {

struct InitialPlanetSurface {
    crustalSurface::CrustalSurfaceState crustalSurface;
    std::vector<double> columnSkinTemperaturesKelvin;
};

} // namespace derivean::simulation::planetEvolution
