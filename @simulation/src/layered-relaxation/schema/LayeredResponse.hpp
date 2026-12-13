#pragma once

namespace derivean::simulation::planet {

// Mean rates per wall area for pressure drops at the surface and base.
// Thickness uses upper * surfaceDrop - basal * basalDrop. Base motion
// uses common * (surfaceDrop + basalDrop) + basal * basalDrop.
// The basal excess can be negative on a permeable wall.
struct LayeredResponse {
    double upperMetersPerPascalSecond{};
    double basalMetersPerPascalSecond{};
    double commonMetersPerPascalSecond{};
};

} // namespace derivean::simulation::planet
