#pragma once

namespace derivean::simulation::gravity {

// Integrates G times mean enclosed mass times its change divided by radius squared.
// Densities are uniform inside this shell before and after the conservative exchange.
[[nodiscard]] double computeShellRedistributionWorkJoules(
    double innerRadiusMeters,
    double outerRadiusMeters,
    double meanDensityKilogramsPerCubicMeter,
    double densityChangeKilogramsPerCubicMeter,
    double meanEnclosedMassAtInnerRadiusKilograms,
    double enclosedMassChangeAtInnerRadiusKilograms
) noexcept;

} // namespace derivean::simulation::gravity
