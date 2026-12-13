#pragma once

namespace derivean::simulation::planet {

struct HydrostaticSample {
    double enclosedMassKilograms{};
    double gravityMetersPerSecondSquared{};
    double pressurePascals{};
    double referenceDensityKilogramsPerCubicMeter{};
};

} // namespace derivean::simulation::planet
