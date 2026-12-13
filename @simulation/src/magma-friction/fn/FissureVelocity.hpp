#pragma once

#include <optional>

namespace derivean::simulation::planet {

// Mean upward speed of a gas-free Newtonian liquid in a long, uniform slot.
// The signed driving gradient includes buoyancy. Width is the full wall separation.
// Zero width or nonpositive drive stops ascent. Reject invalid inputs or an
// unrepresentable positive speed. Density and viscosity must be positive.
[[nodiscard]] std::optional<double> fissureVelocityMetersPerSecond(double pressureGradientPascalsPerMeter,
                                                                   double widthMeters,
                                                                   double densityKilogramsPerCubicMeter,
                                                                   double viscosityPascalSeconds) noexcept;

} // namespace derivean::simulation::planet
