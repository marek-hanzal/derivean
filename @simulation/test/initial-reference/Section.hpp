#pragma once

namespace derivean::simulation::test::initialReference {
// Cumulative integrals at a pressure interface, from the center outward.
struct Section {
    double pressurePascals;
    double radiusMeters;
    double massKilograms;
    double internalEnergyJoules;
    double gravitationalEnergyJoules;
};
} // namespace derivean::simulation::test::initialReference
