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
    // Planetary-scale hydrated oceanic fault-network effective yield strength scale relative to intact laboratory dry
    // Byerlee envelope (Moresi & Solomatov 1998; Tackley 2000; Lenardic et al. 2003; Coltice et al. 2012): seawater
    // pore pressure and serpentinized outer-rise faults weaken oceanic lithosphere (mu_eff ~ 0.08) so realistic 7-10 km
    // oceanic basalt plates break and subduct cleanly under convective drag without artificial basalt plateaus, while
    // cold dehydrated felsic cratons carry higher Jordan (1978) / Pollack (1986) strength in PopulateThinShellInputs.
    double lithosphericYieldStrengthScaleFactor = 0.115;
    // Maximum fractional yield-strength weakening at unit plastic damage D = 1 (Bercovici & Ricard 2014).
    double maximumDamageYieldWeakeningFraction = 0.968;
    // Exponent controlling grain-size-reduction creep softening at unit damage D = 1.
    double maximumDamageViscosityReductionExponent = 0.965;
    // Characteristic finite plastic strain for mature shear-zone damage localization (Bercovici & Ricard 2014;
    // Lavier, Buck & Poliakov 2000).
    double damageAccumulationStrainScale = 0.12;
    // Reference thermal grain-growth healing timescale at 1000 K [s] (Bercovici & Ricard 2014: heals inactive
    // sub-yield plate interiors while keeping active 2-5 cm/yr rifts, trenches, and transforms localized and sharp).
    double damageHealingReferenceTimescaleSeconds = 82.0e6 * chronology::secondsPerJulianYear;
    double damageHealingReferenceTemperatureKelvin = 1000.0;
    double damageHealingActivationEnergyJoulesPerMole = 1.8e5;

    // Slab-pull / lithospheric negative-buoyancy transmission efficiency to the surface plate (Forsyth & Uyeda 1975;
    // Conrad & Lithgow-Bertelloni 2002: 70-85% of plate driving torque on mature subducting plates).
    double slabPullCouplingFactor = 0.85;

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
