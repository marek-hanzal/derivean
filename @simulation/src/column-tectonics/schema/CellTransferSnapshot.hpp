#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Aligned pre-commit column limiters, intensive scalars, and specific energies built in Fused Cell Pass 3.
struct alignas(64) CellTransferSnapshot {
    double basaltOutLimiter = 1.0;
    double felsicOutLimiter = 1.0;
    double surfaceIronOutLimiter = 1.0;
    double keelOutLimiter = 1.0;
    double inLimiter = 1.0;
    double spreadDonorLimiter = 1.0;
    double spreadReceiverLimiter = 1.0;
    double crustSpecificEnergyJoulesPerKilogram = 0.0;
    double mantleSpecificEnergyJoulesPerKilogram = 0.0;
    double crustTemperatureKelvin = 0.0;
    double crustAgeSeconds = 0.0;
    double relaxedCrustalMassPerAreaKilogramsPerSquareMeter = 0.0;
    double lithosphereThicknessMeters = 0.0;
    double brittleDamage = 0.0;
    double lithosphereFabric = 0.0;
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double surfaceIronMassKilograms = 0.0;
    std::uint8_t activeLithologyMask = 0U;
    std::uint8_t activeStratigraphyConstituentMask = 0x3FU;
};

} // namespace derivean::simulation::columnTectonics
