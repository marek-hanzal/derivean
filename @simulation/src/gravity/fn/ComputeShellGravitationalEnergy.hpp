#pragma once

namespace derivean::simulation::gravity {

[[nodiscard]] double computeShellGravitationalEnergyJoules(
    double innerRadiusMeters,
    double outerRadiusMeters,
    double densityKilogramsPerCubicMeter,
    double enclosedMassAtInnerRadiusKilograms
) noexcept;

} // namespace derivean::simulation::gravity
