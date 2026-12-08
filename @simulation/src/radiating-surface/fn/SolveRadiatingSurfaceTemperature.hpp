#pragma once

namespace derivean::simulation::radiatingSurface {

// Resistance includes the physical conduction path and the implicit cell's response to a surface flux.
[[nodiscard]] double solveRadiatingSurfaceTemperature(
    double availableTemperatureKelvin, double resistance, double emissivity
) noexcept;

} // namespace derivean::simulation::radiatingSurface
