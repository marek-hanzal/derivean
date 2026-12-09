#pragma once

#include "post-impact-ledge/schema/PostImpactLedgeReading.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-strip-fixture/constant/SurfaceStripFixtureDimensions.hpp"

namespace derivean::application {

inline void placeSurfaceStrip(const simulation::postImpact::PostImpactLedgeReading& strip,
    engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    if (!strip.solid) {
        relief.stripPlacement.reset();
        return;
    }
    // Keep the strip clear of the separate shear fixture over its entire run.
    relief.stripPlacement = engine::surfaceExplorer::SurfaceStripPlacement{
        {9, relief.columnWidthCells / 2 - engine::surfaceExplorer::surfaceStripWidthCells},
        strip.fall && strip.fall->landed ? 0 : 1};
}

} // namespace derivean::application
