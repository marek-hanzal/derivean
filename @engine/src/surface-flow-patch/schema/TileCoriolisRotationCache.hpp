#pragma once

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Per-tile cached Arakawa C-grid Coriolis rotation factors keyed by spin rate, substep duration, and tile side.
// Avoids recomputing identical trigonometric factors across every internal edge on consecutive canonical substeps.
struct TileCoriolisRotationCache {
    double spinAngularVelocityRadiansPerSecond = 0.0;
    double substepSeconds = 0.0;
    std::uint32_t gridSideCells = 0U;
    std::vector<double> edgeCosineFactors;
    std::vector<double> edgeSineFactors;
};

} // namespace derivean::engine::surfaceFlowPatch
