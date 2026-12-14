#pragma once

namespace derivean::simulation::test::hydrostaticReference {
// With x = cube root of the enclosed mass fraction, r/x has a finite positive central limit.
struct ShootingState {
    double reducedRadiusMeters;
    double pressurePascals;
    double internalEnergyJoules{};
    double gravitationalEnergyJoules{};
};
} // namespace derivean::simulation::test::hydrostaticReference
