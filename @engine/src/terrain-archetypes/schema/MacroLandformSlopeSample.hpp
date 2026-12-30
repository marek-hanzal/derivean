#pragma once

namespace derivean::engine::terrainArchetypes::detail {

// Finite-difference macro terrain slope gradient and upward normal cosine on the planetary tangent plane.
struct MacroLandformSlopeSample {
    double macroSlopeGradient = 0.0;
    double macroUpwardNormalCosine = 1.0;
};

} // namespace derivean::engine::terrainArchetypes::detail
