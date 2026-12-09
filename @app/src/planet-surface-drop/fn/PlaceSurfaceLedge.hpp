#pragma once

#include "post-impact-ledge/schema/PostImpactLedgeReading.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

namespace derivean::application {

inline void placeSurfaceLedge(const simulation::postImpact::PostImpactLedgeReading& ledge,
    engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    if (!ledge.solid) {
        relief.dropPlacement.reset();
        return;
    }
    // Six cells west of the shear fixture keep the inventories disjoint.
    relief.dropPlacement = engine::surfaceExplorer::SurfaceDropPlacement{
        {-6, relief.columnWidthCells / 2 - 1}, ledge.fall && ledge.fall->landed ? 0 : 1};
}

} // namespace derivean::application
