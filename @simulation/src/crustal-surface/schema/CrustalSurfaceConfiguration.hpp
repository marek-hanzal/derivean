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
    // (Moresi & Solomatov 1998; Tackley 2000; Coltice et al. 2012: keeps solid plate interiors rigid even over a
    // hot early 1e18 Pa*s asthenosphere so plastic yielding localizes cleanly into narrow plate boundaries).
    double maximumLithosphereToAsthenosphereViscosityRatio = 5.0e5;
    // Planetary-scale fault-network effective yield strength scale relative to intact laboratory dry Byerlee envelope
    // (Moresi & Solomatov 1998; Tackley 2000; Coltice et al. 2012: keeps intact plate interiors rigid while localizing
    // plastic rupture strictly along high-stress plate boundaries).
    double lithosphericYieldStrengthScaleFactor = 0.55;
    // Maximum fractional yield-strength weakening at unit plastic damage D = 1 (Bercovici & Ricard 2014).
    double maximumDamageYieldWeakeningFraction = 0.94;
    // Exponent controlling grain-size-reduction creep softening at unit damage D = 1.
    double maximumDamageViscosityReductionExponent = 0.94;
    // Characteristic finite plastic strain for mature shear-zone damage accumulation (Lavier et al. 2000).
    double damageAccumulationStrainScale = 0.010;
    // Reference thermal grain-growth healing timescale at 950 K [s] (Bercovici & Ricard 2014: rapidly heals sub-yield
    // plate interiors to D ~ 0 while maintaining sharp weak mylonite zones along active plate boundaries).
    double damageHealingReferenceTimescaleSeconds = 40.0e6 * chronology::secondsPerJulianYear;
    double damageHealingReferenceTemperatureKelvin = 950.0;
    double damageHealingActivationEnergyJoulesPerMole = 1.8e5;

    // Slab-pull / lithospheric negative-buoyancy transmission efficiency to the surface plate (Forsyth & Uyeda 1975;
    // Conrad & Lithgow-Bertelloni 2002).
    double slabPullCouplingFactor = 0.62;

    // Picard visco-plastic nonlinear iteration and inexact multigrid PCG tolerances (Eisenstat & Walker 1996).
    std::uint32_t maximumPicardIterations = 10U;
    double picardRelativeVelocityTolerance = 2.0e-2;
    std::uint32_t maximumLinearSolverIterations = 32U;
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
