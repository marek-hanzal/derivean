#pragma once

namespace derivean::simulation::iron {
struct MolarState {
    double gibbsEnergyJoules;
    double volumeCubicMeters;
    double entropyJoulesPerKelvin;
};
} // namespace derivean::simulation::iron
