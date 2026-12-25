#pragma once

namespace derivean::simulation::columnTectonics {

// Immutable pre-commit column limiters and specific energies built in Fused Cell Pass 3 for zero-division Pass 4.
struct CellTransferSnapshot {
    double basaltOutLimiter = 1.0;
    double felsicOutLimiter = 1.0;
    double surfaceIronOutLimiter = 1.0;
    double keelOutLimiter = 1.0;
    double inLimiter = 1.0;
    double spreadDonorLimiter = 1.0;
    double spreadReceiverLimiter = 1.0;
    double keelVolumePerFelsicMassCubicMetersPerKilogram = 0.0;
    double crustSpecificEnergyJoulesPerKilogram = 0.0;
    double mantleSpecificEnergyJoulesPerKilogram = 0.0;
    double crustAgeSeconds = 0.0;
    double relaxedMassPerCrustMass = 1.0;
    double lithosphereThicknessMeters = 0.0;
    double brittleDamage = 0.0;
    double lithosphereFabric = 0.0;
    double inverseAreaPerSquareMeter = 1.0;
    double coarsePerSilicateMass = 0.0;
    double finePerSilicateMass = 0.0;
    double soilPerSilicateMass = 0.0;
    double vegetationCarbonPerSilicateMass = 0.0;
    double carbonatePerSilicateMass = 0.0;
    double biogenicCarbonatePerSilicateMass = 0.0;
    double sedimentLithificationFraction = 0.0;
    double evaporiteVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
    double maficEdificeVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
    double felsicEdificeVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
    double glacialErosionVolumePerSilicateMassCubicMetersPerKilogram = 0.0;
};

} // namespace derivean::simulation::columnTectonics
