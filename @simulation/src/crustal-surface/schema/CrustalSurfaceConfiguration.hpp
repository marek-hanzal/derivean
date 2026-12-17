#pragma once

#include "chronology/constant/JulianTime.hpp"

#include <cstdint>

namespace derivean::simulation::crustalSurface {

struct CrustalSurfaceConfiguration {
    bool enablePlateSolver = true;
    bool enableStratigraphyAdvection = true;
    bool enableSurfaceFluidTransport = true;
    bool enableImpactBombardment = true;

    // Single authoritative maximum intact lithosphere-to-asthenosphere viscosity ratio enforced consistently across
    // PopulateThinShellInputs and EvaluateThinShellRheology (Moresi & Solomatov 1998; Tackley 2000; Coltice et al.
    // 2012): keeps solid oceanic plates at ~1e23 Pa*s (above the continuous-time thermal-lid spinodal stability
    // threshold) while preserving SPD multigrid PCG conditioning.
    double maximumLithosphereToAsthenosphereViscosityRatio = 1.0e5;
    // Planetary-scale hydrated oceanic fault-network effective yield strength scale relative to intact laboratory dry
    // Byerlee envelope (Moresi & Solomatov 1998; Tackley 2000; Lenardic et al. 2003; Coltice et al. 2012): combined
    // with Andersonian Mohr-Coulomb tension/compression asymmetry (0.40x extension, 0.70x strike-slip, 1.00x thrust in
    // EvaluateThinShellRheology) and healed oceanic interiors (D << 1), 0.15 keeps intact oceanic plate rigidity above
    // ridge push and spinodal-stable while sustaining active mobile-lid subduction, rifts, and transforms across 200+
    // Myr.
    double lithosphericYieldStrengthScaleFactor = 0.15;
    // Maximum fractional yield-strength weakening at unit plastic damage D = 1 (Bercovici & Ricard 2014): scaled
    // consistently with the 1e5 intact viscosity ratio so mature D -> 1 trenches and rifts remain mobile while intact
    // interiors (D << 1) retain full rigidity.
    double maximumDamageYieldWeakeningFraction = 0.980;
    // Exponent controlling grain-size-reduction creep softening at unit damage D = 1.
    double maximumDamageViscosityReductionExponent = 0.980;
    // Characteristic finite plastic strain for mature shear-zone damage localization (Bercovici & Ricard 2014;
    // Lavier, Buck & Poliakov 2000).
    double damageAccumulationStrainScale = 0.12;
    // Reference thermal grain-growth healing timescale at oceanic mid-lithosphere temperature [s] (Bercovici &
    // Ricard 2014): referenced to the physical solid-lid mid-lithosphere temperature (~940 K = 0.5 * (260 K + 1622 K)),
    // yielding ~40 Myr healing of early inactive oceanic damage and ~127 Myr at cooler 895 K mature plates while
    // keeping active 1-8 cm/yr trenches, rifts, and transforms sharply localized (D ~ 0.90-0.98) across 200+ Myr.
    double damageHealingReferenceTimescaleSeconds = 40.0e6 * chronology::secondsPerJulianYear;
    double damageHealingReferenceTemperatureKelvin = 940.0;
    double damageHealingActivationEnergyJoulesPerMole = 1.8e5;

    // Slab-pull / lithospheric negative-buoyancy transmission efficiency to the surface plate (Forsyth & Uyeda 1975;
    // Conrad & Lithgow-Bertelloni 2002: 70-85% of plate driving torque on mature subducting plates).
    double slabPullCouplingFactor = 0.85;

    // Picard visco-plastic nonlinear iteration and inexact multigrid PCG tolerances (Eisenstat & Walker 1996).
    std::uint32_t maximumPicardIterations = 10U;
    double picardRelativeVelocityTolerance = 2.0e-2;
    std::uint32_t maximumLinearSolverIterations = 32U;
    double linearSolverRelativeTolerance = 1.0e-3;
    // Rebuild the complete multigrid preconditioner hierarchy when the prior Picard solve took at least this many
    // linear PCG iterations (0 forces a fresh complete rebuild on every Picard iteration).
    std::uint32_t preconditionerRebuildIterationThreshold = 20U;

    // Upwind 2D stratigraphic advection Courant limit and substep bound.
    double maximumAdvectionCourantNumber = 0.35;
    std::uint32_t maximumAdvectionSubsteps = 128U;

    // Surface mobile fluid gravity-current maximum substeps per source event (physical lockup terminates earlier).
    std::uint32_t maximumSurfaceFluidTransportSubsteps = 96U;
    double surfaceFluidLockupCrystalFraction = 0.55;
    double surfaceFluidRadiativeExposedCrustFraction = 0.12;
};

} // namespace derivean::simulation::crustalSurface
