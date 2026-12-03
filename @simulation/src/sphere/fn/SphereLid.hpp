#pragma once

#include <cstddef>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::sim {
struct LidHeat {
    double boundaryM{};   // effective mantle boundary-layer thickness at the end of the interval
    double meanEnergy{};  // J/m² conducted from mantle to lid during the interval
};

double lithosphereDepthAt(const planet::Planet& planet, std::size_t cell);
void stepSphereLid(planet::Planet& planet, std::size_t cell, double surfaceKelvin,
                   double energyJm2, double seconds, double localMantleKelvin = 1500.0,
                   double plumeExcessK = 0.0);

// Remaining lid after unstable cold mantle sinks beneath the crust.
// Optional chemicalDensityKgM3 (< 0 for depleted cratonic harzburgite; Conrad & Molnar 1997 Eq. 61).
double unstableLidAfter(double thicknessM, double crustDepthM, double contrastK, double viscosityPaS, double seconds,
                        double chemicalDensityKgM3 = 0.0);

} // namespace derivean::sim
