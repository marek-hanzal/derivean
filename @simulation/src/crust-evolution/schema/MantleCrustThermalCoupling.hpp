#pragma once

#include <span>

namespace derivean::simulation::crustEvolution {

// Live mutable candidate upper-mantle mass, enthalpy, and BSE-equivalent radiogenic reservoirs coupled atomically
// to crustal evolution so vertical extraction/recycling and horizontal asthenospheric return flow conserve
// total silicate mass, total enthalpy, and total radiogenic inventory identically.
struct MantleCrustThermalCoupling {
    double lowerMantleColumnMassKilogramsPerSquareMeter = 0.0;
    double instantaneousRadiogenicPowerWattsPerKilogram = 0.0;
    std::span<double> upperMantleColumnMassesKilogramsPerSquareMeter;
    std::span<double> upperMantleEnthalpiesJoulesPerSquareMeter;
    std::span<double> upperMantleRadiogenicMassesPerSquareMeter;
    std::span<const double> lowerMantleRadiogenicMassesPerSquareMeter;
};

} // namespace derivean::simulation::crustEvolution
