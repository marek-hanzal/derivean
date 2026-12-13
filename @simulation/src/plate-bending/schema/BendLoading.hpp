#pragma once

namespace derivean::simulation::planet {

// Section across a dry contact. Forces are per metre of strike.
struct BendLoading {
    double compressionPascals{};
    double connectedFraction{};
    double thicknessMeters{};
    double stepHeightMeters{};
    double viscosityPascalSeconds{};
    double densityContrastKilogramsPerCubicMeter{};
    double densityKilogramsPerCubicMeter{};
    double gravityMetersPerSecondSquared{};
    double shorteningMeters{};
    double slidingMeters{};
    double durationSeconds{};
    double bendRadiusMeters{};
    double reachMeters{};
};

} // namespace derivean::simulation::planet
