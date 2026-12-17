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
    // Planetary-scale oceanic fault-network effective yield strength scale relative to intact laboratory dry Byerlee
    // envelope (Moresi & Solomatov 1998; Tackley 2000; Lenardic et al. 2003; Coltice et al. 2012): keeps hydrated
    // oceanic lithosphere yieldable along subduction/transform boundaries even at mature Earth convective speeds while
    // cold depleted cratonic keels receive Jordan (1978) strengthening in PopulateThinShellInputs.
    double lithosphericYieldStrengthScaleFactor = 0.45;
    // Maximum fractional yield-strength weakening at unit plastic damage D = 1 (Bercovici & Ricard 2014).
    double maximumDamageYieldWeakeningFraction = 0.94;
    // Exponent controlling grain-size-reduction creep softening at unit damage D = 1.
    double maximumDamageViscosityReductionExponent = 0.94;
    // Characteristic finite plastic strain for mature shear-zone damage accumulation (Lavier et al. 2000).
    double damageAccumulationStrainScale = 0.012;
    // Reference thermal grain-growth healing timescale at 1000 K [s] (Bercovici & Ricard 2014: heals inactive
    // sub-yield plate interiors while keeping mature 2-5 cm/yr plate boundaries sharp and localized over ~100 Myr).
    double damageHealingReferenceTimescaleSeconds = 110.0e6 * chronology::secondsPerJulianYear;
    double damageHealingReferenceTemperatureKelvin = 1000.0;
    double damageHealingActivationEnergyJoulesPerMole = 1.8e5;

    // Slab-pull / lithospheric negative-buoyancy transmission efficiency to the surface plate (Forsyth & Uyeda 1975;
    // Conrad & Lithgow-Bertelloni 2002: 70-85% of plate driving torque on mature subducting plates).
    double slabPullCouplingFactor = 0.78;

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
