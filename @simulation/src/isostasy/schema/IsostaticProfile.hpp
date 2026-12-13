#pragma once

namespace derivean::simulation::planet {

// Fixed radii and radial gravity magnitudes at the undisturbed interfaces.
struct IsostaticProfile {
    double surfaceRadiusMeters{};
    double basalRadiusMeters{};
    double surfaceDensityKilogramsPerCubicMeter{};
    double basalDensityKilogramsPerCubicMeter{};
    double surfaceGravityMetersPerSecondSquared{};
    double basalGravityMetersPerSecondSquared{};
};

} // namespace derivean::simulation::planet
