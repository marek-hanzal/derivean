#pragma once

namespace derivean::simulation::planet {

// The first shell starts at the centre. Subsequent shells share the previous outer boundary.
struct HydrostaticShell {
    double outerRadiusMeters{};
    double outerEnclosedMassKilograms{};
    double outerPressurePascals{};
    double referenceDensityKilogramsPerCubicMeter{};

    bool operator==(const HydrostaticShell&) const = default;
};

} // namespace derivean::simulation::planet
