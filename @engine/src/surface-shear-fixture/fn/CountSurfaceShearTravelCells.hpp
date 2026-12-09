#pragma once

#include "surface-shear-fixture/constant/SurfaceShearFixtureDimensions.hpp"

namespace derivean::engine::surfaceExplorer {

// Keep subcell travel in the mechanical state. Only complete steps relocate occupancy.
[[nodiscard]] inline int countSurfaceShearTravelCells(double travelMeters) noexcept {
    return static_cast<int>(travelMeters / shearSpecimenWidthMeters);
}

} // namespace derivean::engine::surfaceExplorer
