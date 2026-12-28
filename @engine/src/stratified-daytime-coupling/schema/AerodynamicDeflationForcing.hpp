#pragma once

#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

namespace derivean::engine::stratifiedDaytimeCoupling {

// Aerodynamic wind-shear forcing for Bagnold/Shao-Lu + Fecan, Marticorena & Bergametti (1999)
// moisture-stiffened top-span deflation and conservative downwind granular transport.
struct AerodynamicDeflationForcing {
    bool enableAerodynamicDeflation = false;
    double meanWindVelocityEastMetersPerSecond = 0.0;
    double meanWindVelocityNorthMetersPerSecond = 0.0;

    // Optional localized rotational vortex wind superposition (Rankine-like smooth radial core).
    bool enableLocalizedVortexField = false;
    double vortexCenterEastMeters = 0.0;
    double vortexCenterNorthMeters = 0.0;
    double vortexCoreRadiusMeters = 10.0;
    double vortexPeakTangentialSpeedMetersPerSecond = 0.0;

    double airDensityKilogramsPerCubicMeter = defaultSurfaceAirDensityKilogramsPerCubicMeter;
    double surfaceDragCoefficient = defaultAerodynamicDragCoefficient;
    double clayMassFractionPercent = defaultClayMassFractionPercent;
    double cementationShearCouplingFactor = defaultCementationShearCouplingFactor;
    double saltationTransportEfficiency = defaultAerodynamicSaltationEfficiency;
    bool synchronizeCoupledSurfaceFlowBeds = true;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
