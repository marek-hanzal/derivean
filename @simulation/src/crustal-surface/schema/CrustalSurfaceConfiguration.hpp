#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "planet-initialization/schema/PhysicsStage.hpp"

#include <cstdint>

namespace derivean::simulation::crustalSurface {

struct CrustalSurfaceConfiguration {
    planetInitialization::PhysicsStage physicsStage = planetInitialization::PhysicsStage::FullImpacts;
    bool enablePlateSolver = true;
    bool enableStratigraphyAdvection = true;
    bool enableSurfaceFluidTransport = true;
    bool enableSubductionAndContinents = true;
    bool enableImpactBombardment = true;

    // Single authoritative maximum intact lithosphere-to-asthenosphere viscosity ratio enforced consistently across
    // PopulateThinShellInputs and EvaluateThinShellRheology (Moresi & Solomatov 1998; Tackley 2000; Coltice et al.
    // 2012): keeps solid oceanic plates at ~1e23 Pa*s (above the continuous-time thermal-lid spinodal stability
    // threshold) while preserving SPD multigrid PCG conditioning.
    double maximumLithosphereToAsthenosphereViscosityRatio = 1.0e5;
    // Explicit physical fault-zone pore-fluid pressure ratio lambda = p_f / (rho * g * z) entering the 2D
    // depth-integrated Andersonian Mohr-Coulomb brittle envelope over [0, H_lith] (Hubbert & Rubey 1959; Byerlee 1978;
    // Moresi & Solomatov 1998; Tackley 2000; Coltice et al. 2012): lambda = 0.85 represents mature overpressured
    // plate-boundary fault gouge (1 - lambda = 0.15) with regime-separated brittle vs isotropic ductile integration in
    // PopulateThinShellInputs. By contrast, 3D EvaluateLithosphericStrengthProfile evaluates intact host rock
    // (default lambda = 0.0) for unfractured magmatic dike barrier resistance (Lister & Kerr 1991).
    double lithosphericPorePressureRatio = 0.85;
    // Maximum fractional yield-strength weakening at unit plastic damage D = 1 (Bercovici & Ricard 2014): scaled
    // consistently with the 1e5 intact viscosity ratio so mature D -> 1 trenches and rifts remain mobile while intact
    // interiors (D << 1) retain full rigidity.
    double maximumDamageYieldWeakeningFraction = 0.980;
    // Exponent controlling grain-size-reduction creep softening at unit damage D = 1.
    double maximumDamageViscosityReductionExponent = 0.980;
    // Characteristic finite mylonitic shear strain (~0.95) scaling intact-envelope visco-plastic damage work density
    // W_d = sigma_y_intact * damageStrainScale for mature shear-zone damage localization (Bercovici & Ricard 2012
    // PEPI Eq. 40; Bercovici & Ricard 2014; Lavier, Buck & Poliakov 2000).
    double damageAccumulationStrainScale = 0.95;
    // Reference thermal grain-growth healing timescale at oceanic mid-lithosphere temperature [s] (Bercovici &
    // Ricard 2012, 2014): unpinned quiet plate interiors (coarse grains, low/moderate damage) heal rapidly at 35 Myr
    // at 940 K, while mature mylonitic plate boundaries (D -> 1) experience secondary-phase pyroxene Zener pinning
    // Z(D) = (1 - zeta * D^3)^2, preserving weak-zone inheritance across 200+ Myr without keeping plate interiors soft.
    double damageHealingReferenceTimescaleSeconds = 35.0e6 * chronology::secondsPerJulianYear;
    double damageHealingReferenceTemperatureKelvin = 940.0;
    double damageHealingActivationEnergyJoulesPerMole = 1.8e5;
    double damageZenerPinningStrength = 0.90;

    // Depth-integrated thermal lithospheric ridge-push potential coupling (Turcotte & Schubert 2014 Eq. 6.382; physical
    // default 1.0, explicitly decoupled from trench slab pull).
    double ridgePushCouplingFactor = 1.0;
    // Slab-pull / lithospheric negative-buoyancy transmission efficiency to the surface plate (Forsyth & Uyeda 1975;
    // Conrad & Lithgow-Bertelloni 2002: 70-85% of plate driving torque on mature subducting plates; strictly governs
    // trench slab pull without scaling ridge push).
    double slabPullCouplingFactor = 0.85;

    // Picard visco-plastic nonlinear iteration and inexact multigrid PCG tolerances (Eisenstat & Walker 1996).
    std::uint32_t maximumPicardIterations = 16U;
    double picardRelativeVelocityTolerance = 2.0e-2;
    std::uint32_t maximumLinearSolverIterations = 32U;
    double linearSolverRelativeTolerance = 1.0e-3;
    // Rebuild the complete multigrid preconditioner hierarchy when the prior Picard solve took at least this many
    // linear PCG iterations (0 forces a fresh complete rebuild on every Picard iteration).
    std::uint32_t preconditionerRebuildIterationThreshold = 20U;

    // Upwind 2D stratigraphic advection Courant limit and substep bound.
    double maximumAdvectionCourantNumber = 0.35;
    std::uint32_t maximumAdvectionSubsteps = 128U;

    // Surface mobile fluid gravity-current numerical runaway safety cap per source event (physical radiative lockup
    // terminates flows naturally well below this ceiling; 512 avoids prematurely stranding extreme Hadean flood
    // sheets).
    std::uint32_t maximumSurfaceFluidTransportSubsteps = 512U;
    double surfaceFluidLockupCrystalFraction = 0.55;
    double surfaceFluidRadiativeExposedCrustFraction = 0.12;
};

} // namespace derivean::simulation::crustalSurface
