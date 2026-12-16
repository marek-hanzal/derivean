#pragma once

#include "chronology/constant/JulianTime.hpp"

#include <cstdint>

namespace derivean::simulation::crustalSurface {

struct CrustalSurfaceConfiguration {
    bool enablePlateSolver = true;
    bool enableStratigraphyAdvection = true;
    bool enableSurfaceFluidTransport = true;
    bool enableImpactBombardment = true;

    // Maximum intact lithosphere-to-asthenosphere viscosity ratio for thin-shell rigidity and SPD conditioning
    // (Moresi & Solomatov 1998; Tackley 2000).
    double maximumLithosphereToAsthenosphereViscosityRatio = 1.0e4;
    // Maximum fractional yield-strength weakening at unit plastic damage D = 1 (Bercovici & Ricard 2014).
    double maximumDamageYieldWeakeningFraction = 0.90;
    // Exponent controlling grain-size-reduction creep softening at unit damage D = 1.
    double maximumDamageViscosityReductionExponent = 0.85;
    // Characteristic finite plastic strain for mature shear-zone damage accumulation (Lavier et al. 2000).
    double damageAccumulationStrainScale = 0.015;
    // Reference thermal grain-growth healing timescale at reference mid-lithosphere temperature [s].
    double damageHealingReferenceTimescaleSeconds = 60.0e6 * chronology::secondsPerJulianYear;
    double damageHealingReferenceTemperatureKelvin = 950.0;
    double damageHealingActivationEnergyJoulesPerMole = 1.8e5;

    // Slab-pull negative-buoyancy coupling efficiency (Forsyth & Uyeda 1975).
    double slabPullCouplingFactor = 1.0;

    // Picard visco-plastic nonlinear iteration and inexact multigrid PCG tolerances (Eisenstat & Walker 1996).
    std::uint32_t maximumPicardIterations = 5U;
    double picardRelativeVelocityTolerance = 2.0e-2;
    std::uint32_t maximumLinearSolverIterations = 24U;
    double linearSolverRelativeTolerance = 1.0e-3;

    // Upwind 2D stratigraphic advection Courant limit and substep bound.
    double maximumAdvectionCourantNumber = 0.35;
    std::uint32_t maximumAdvectionSubsteps = 32U;

    // Surface mobile fluid gravity-current maximum substeps per source event (physical lockup terminates earlier).
    std::uint32_t maximumSurfaceFluidTransportSubsteps = 96U;
    double surfaceFluidLockupCrystalFraction = 0.55;
    double surfaceFluidRadiativeExposedCrustFraction = 0.12;
};

} // namespace derivean::simulation::crustalSurface
