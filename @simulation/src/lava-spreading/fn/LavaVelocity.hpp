#pragma once

#include <optional>

namespace derivean::simulation::planet {

// Positive head difference along the channel. The free surface falls towards the receiver.
[[nodiscard]] std::optional<double> lavaVelocityMetersPerSecond(double depthMeters, double distanceMeters,
                                                                double headMeters, double gravityMetersPerSecondSquared,
                                                                double densityKilogramsPerCubicMeter,
                                                                double viscosityPascalSeconds, bool covered) noexcept;

} // namespace derivean::simulation::planet
