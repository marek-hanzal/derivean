#pragma once

#include "granular-surface-fixture/schema/AxialCell.hpp"
#include "granular-surface/schema/GranularSurfaceFace.hpp"
#include "granular-surface/schema/GranularSurfaceState.hpp"

#include <vector>

namespace derivean::simulation::granularSurfaceLab {

struct GranularSurfaceLab {
    std::vector<AxialCell> cells;
    std::vector<granularSurface::GranularSurfaceFace> faces;
    granularSurface::GranularSurfaceState initial;
};

} // namespace derivean::simulation::granularSurfaceLab
