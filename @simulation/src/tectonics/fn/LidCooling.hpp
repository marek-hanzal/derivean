#pragma once

#include "tectonics/type/TectonicsContext.hpp"

#include <cstddef>

namespace derivean::tectonics {

struct LidHeat {
    double boundaryM{};   // effective mantle boundary-layer thickness at the end of the interval
    double meanEnergy{};  // J/m² conducted from mantle to lid during the interval
};

double lithosphereDepthAt(const rheology::LidState& lid, double lithosphereM, std::size_t cell);
void stepLid(const LidStepView& view, std::size_t cell, double surfaceKelvin,
             double energyJm2, double seconds, double localMantleKelvin = 1500.0,
             double plumeExcessK = 0.0);

// Remaining lid after unstable cold mantle sinks beneath the crust.
// Optional chemicalDensityKgM3 (< 0 for depleted cratonic harzburgite; Conrad & Molnar 1997 Eq. 61).
double unstableLidAfter(double thicknessM, double crustDepthM, double contrastK, double viscosityPaS, double seconds,
                        double chemicalDensityKgM3 = 0.0);

} // namespace derivean::tectonics
