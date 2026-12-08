#pragma once

namespace derivean::simulation::planet {

// Conservative host/GPU wave-speed ceiling derived from actual planetary atmosphere state,
// pending outgassing, solar forcing, and compressible Riemann expansion bounds (#384).
struct AtmosphereDynamicsWaveSpeedBound {
    double referenceTemperatureKelvin = 0.0;
    double requiredWindSpeedAllowanceMetersPerSecond = 0.0;
    double observedMaximumWindSpeedMetersPerSecond = 0.0;
    double riemannExpansionWindBoundMetersPerSecond = 0.0;
    double thermalContrastWindBoundMetersPerSecond = 0.0;
};

} // namespace derivean::simulation::planet
