#pragma once

#include "column-thermal/constant/ColumnThermalConstants.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/schema/ImplicitTwoNodeParameters.hpp"
#include "column-thermal/schema/ImplicitTwoNodeResult.hpp"

namespace derivean::simulation::columnThermal {

// C-infinity smooth rheological solid-to-liquid mobility transition centered at Costa et al. (2009) percolation
// threshold (phi_c = 0.40, width 0.08; routed to canonical rheology::smoothMeltMobilityFactor).
[[nodiscard]] double smoothMeltMobilityFactor(double liquidFraction) noexcept;

// Karki & Stixrude (2010) / Lebrun et al. (2013) Eq. 12 liquid silicate melt viscosity [Pa*s] (~0.0011 Pa*s at 4000 K,
// ~0.0064 Pa*s at 2400 K, ~0.024 Pa*s at 2000 K, ~0.51 Pa*s at 1600 K).
[[nodiscard]] double computeLiquidSilicateViscosityPascalSeconds(double temperatureKelvin) noexcept;

// Solomatov (2000) / Lebrun et al. (2013) Eq. 8 turbulent high-Rayleigh convective prefactor C_turb [W/(m^2*K^(4/3))]
// such that convective heat flux q_conv = C_turb * (Delta T)^(4/3) and conductance h_turb = C_turb * (Delta T)^(1/3).
[[nodiscard]] double computeTurbulentMagmaConvectivePrefactor(double thermalConductivityWattsPerMeterKelvin,
                                                              double densityKilogramsPerCubicMeter,
                                                              double specificHeatCapacityJoulesPerKilogramKelvin,
                                                              double thermalExpansionCoefficientPerKelvin,
                                                              double surfaceGravityMetersPerSecondSquared,
                                                              double temperatureKelvin) noexcept;

// Self-consistent turbulent magma-ocean boundary-layer temperature drop Delta T = T_interior - T_skin [K] balancing
// outgoing radiation against Solomatov (2000) turbulent convection: eps_eff * sigma * T_skin^4 - q_down = C_turb *
// (T_interior - T_skin)^(4/3).
[[nodiscard]] double solveTurbulentMagmaBoundaryTemperatureDropKelvin(
    double interiorTemperatureKelvin, double turbulentConvectivePrefactor, double effectiveEmissivity,
    double downwellingFluxWattsPerSquareMeter) noexcept;

// Parameterized mantle-convection equilibrium oceanic thermal lithosphere thickness from olivine Arrhenius creep:
//   delta_eq,ocean(T_m) = delta_ref * exp((E* / (3 R)) * (1 / T_m - 1 / T_ref))
// (Turcotte & Schubert 2014 Ch. 6; Karato & Wu 1993 E* = 300 kJ/mol).
[[nodiscard]] double computeEquilibriumLithosphereThicknessMeters(double mantleTemperatureKelvin) noexcept;

// Unified column equilibrium thermal lithosphere thickness incorporating chemically stabilized sub-Moho cratonic keel
// roots (Jordan 1978; Lee, Luffi & Chin 2011): H_eq = min(H_L,max, max(H_eq,ocean(T_m), H_crust + H_keel)).
[[nodiscard]] double computeColumnEquilibriumLithosphereThicknessMeters(double mantleTemperatureKelvin,
                                                                        double totalCrustThicknessMeters,
                                                                        double cratonicKeelThicknessMeters) noexcept;

// Exact C-infinity smooth analytical plate-model evolution for H_L^2 (Turcotte & Schubert 2014 Ch. 4):
//   Solid regime:  d(H^2)/dt = pi * kappa * (1 - H^2 / H_eq^2)
//   Molten regime: smooth convective erosion toward minimumLithosphereThicknessMeters weighted by melt mobility.
// Eliminates both the H == H_eq slope kink and any discontinuous teleportation at phi == 0.40.
[[nodiscard]] double advanceLithosphereThicknessMetersSmoothWithMobility(double currentThicknessMeters,
                                                                         double equilibriumThicknessMeters,
                                                                         double mobility,
                                                                         double durationSeconds) noexcept;

[[nodiscard]] double advanceLithosphereThicknessMetersSmooth(double currentThicknessMeters,
                                                             double equilibriumThicknessMeters, double liquidFraction,
                                                             double durationSeconds) noexcept;

struct ColumnLithosphereThermalUpdate {
    double lithosphereThicknessMeters = planetColumns::minimumLithosphereThicknessMeters;
    double cratonicKeelThicknessMeters = 0.0;
};

// Coupled crust-and-mantle thermal lithosphere & cratonic keel evolution respecting separate crust and upper-mantle
// rheological lock-up thresholds (Costa et al. 2009; Solomatov 2000; Jordan 1978): prevents solid mantle lithosphere
// from growing into a liquid magma ocean, prevents localized shallow crustal melt from wiping a thick cold sub-Moho
// mantle lid, and erodes cratonic keels consistently whenever mantle remelting erodes the lithospheric root.
[[nodiscard]] ColumnLithosphereThermalUpdate advanceColumnLithosphereAndKeelSmooth(
    double currentLithosphereThicknessMeters, double currentCratonicKeelThicknessMeters,
    double totalCrustThicknessMeters, double mantleTemperatureKelvin, double crustLiquidFraction,
    double mantleLiquidFraction, double durationSeconds) noexcept;

// Unconditionally stable implicit Backward-Euler solver with midpoint Picard conductance update across both crust and
// upper-mantle melt lock-up and turbulent boundary-layer temperature evolution. Guarantees exact energy conservation to
// machine precision and smooth transition through solidification.
[[nodiscard]] ImplicitTwoNodeResult solveImplicitTwoNodeThermalStep(
    double initialMantleEnergyJoules, double initialCrustEnergyJoules, double initialLiquidFraction,
    const ImplicitTwoNodeParameters& parameters) noexcept;

} // namespace derivean::simulation::columnThermal
