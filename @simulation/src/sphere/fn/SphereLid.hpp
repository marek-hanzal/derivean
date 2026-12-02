#pragma once

#include <cstddef>

namespace derivean::sim {

struct SpherePlanet;

struct LidHeat {
    double boundaryM{};   // effective mantle boundary-layer thickness at the end of the interval
    double meanEnergy{};  // J/m² conducted from mantle to lid during the interval
};

double lithosphereDepthAt(const SpherePlanet& planet, std::size_t cell);
void stepSphereLid(SpherePlanet& planet, std::size_t cell, double surfaceKelvin,
                   double energyJm2, double seconds, double localMantleKelvin = 1500.0,
                   double plumeExcessK = 0.0);

// Remaining lid after unstable cold mantle sinks beneath the crust.
double unstableLidAfter(double thicknessM, double crustDepthM, double contrastK, double viscosityPaS, double seconds);

} // namespace derivean::sim
