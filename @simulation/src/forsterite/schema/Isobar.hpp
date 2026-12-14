#pragma once

namespace derivean::simulation::forsterite {
// At 2163 K. The temperature derivative of volume and heat capacity are constant on each branch.
struct Isobar {
    double gibbsJoulesPerMole;
    double entropyJoulesPerMoleKelvin;
    double volumeCubicMetersPerMole;
    double expansionCubicMetersPerMoleKelvin;
};
} // namespace derivean::simulation::forsterite
