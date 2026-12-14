#pragma once

namespace derivean::simulation::forsterite {
struct MolarState {
    double gibbsJoulesPerMole;
    double entropyJoulesPerMoleKelvin;
    double volumeCubicMetersPerMole;
    double periclaseMoles = 0.;
};
} // namespace derivean::simulation::forsterite
