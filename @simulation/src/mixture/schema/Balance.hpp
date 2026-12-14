#pragma once

namespace derivean::simulation::thermodynamics::mixture {
struct Balance {
    double volumeCubicMeters;
    double internalEnergyJoules;
    double absoluteContributionsJoules;
    double entropyJoulesPerKelvin;
};
} // namespace derivean::simulation::thermodynamics::mixture
