#pragma once

namespace derivean::simulation::planet {

// The first shell starts at the centre. Subsequent shells share the previous outer boundary.
struct HydrostaticShell {
    double outerRadiusMeters{};
    double outerEnclosedMassKilograms{};
    double outerPressurePascals{};
    double referenceDensityKilogramsPerCubicMeter{};
};

} // namespace derivean::simulation::planet
