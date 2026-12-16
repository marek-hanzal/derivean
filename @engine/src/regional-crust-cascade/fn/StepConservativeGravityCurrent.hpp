#pragma once

#include "regional-crust-cascade/fn/StepConservativeDryHillslope.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Optional thermo-viscous radiative cooling & conservative margin solidification into raised dark quenched-crust
// levees (Griffiths & Fink 1992; Kerr, Griffiths & Cashman 2006; Roscoe 1952 Einstein-Roscoe crystal suspension
// rheology; see docs/credits.md). When nullptr, pure isothermal conservative gravity-current flow is evaluated.
struct ThermoViscousSolidificationState {
    double ambientTemperatureKelvin = 280.0;
    double solidusTemperatureKelvin = 1'320.0;
    double liquidusTemperatureKelvin = 1'520.0;
    double thermalEmissivity = 0.92;
    double radiativeCoolingDurationSeconds = 1'200.0;
    std::vector<float>* intactElevationMetersInOut = nullptr;
    std::vector<float>* fluidTemperatureKelvinInOut = nullptr;
    std::vector<float>* quenchedCrustFractionInOut = nullptr;
};

// Material-agnostic conservative finite-volume gravity-current relaxation step (Huppert 1982 lubrication limit capped
// by shallow-water inertial discharge, extended with Griffiths & Fink 1992 / Kerr et al. 2006 Stefan-Boltzmann margin
// cooling, Einstein-Roscoe crystal-fraction viscosity lockup, and conservative margin solidification into
// intactElevationMeters). Total volume (intact + granular + mobileFluid) is conserved identically across interior
// faces.
void stepConservativeSurfaceFluidGravityCurrent(
    std::uint32_t sideCells, double gravityMetersPerSecondSquared, double stepDurationSeconds,
    std::span<const float> cellSpacingMetersU, std::span<const float> cellSpacingMetersV,
    std::span<const float> cellAreaSquareMeters, std::span<const float> fluidDensityKilogramsPerCubicMeter,
    std::span<const float> effectiveViscosityPascalSeconds, std::vector<float>& elevationMetersInOut,
    std::vector<float>& emplacedFluidThicknessMetersInOut, ConservativeHillslopeScratch& scratch,
    core::WorkQueue* workQueue = nullptr, ThermoViscousSolidificationState* solidification = nullptr);

} // namespace derivean::engine::regionalCrustCascade
