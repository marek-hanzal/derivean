#pragma once

#include <cstdint>

namespace derivean::simulation::thermalEvolution {

// Cosmic microwave background equilibrium temperature (Fixsen 2009, ApJ 707, 916-920: 2.72548 +/- 0.00057 K).
// See docs/credits.md#planetary-thermal-evolution-v6.
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin = 2.72548;

inline constexpr std::uint32_t defaultMaximumAdaptiveSubsteps = 128U;
inline constexpr double defaultMaximumRelativeTemperatureChangePerSubstep = 0.03;
inline constexpr double defaultNewtonRelativeTolerance = 1.0e-11;
inline constexpr std::uint32_t defaultMaximumNewtonIterations = 64U;
inline constexpr double defaultConjugateGradientRelativeTolerance = 1.0e-13;
inline constexpr std::uint32_t defaultMaximumConjugateGradientIterations = 1024U;
inline constexpr double defaultEnergyBalanceRelativeTolerance = 1.0e-10;

// Effective turbulent silicate magma-ocean thermal boundary-layer skin thickness [m] (model-prescribed 10 mm scale
// motivated by Solomatov 2000; Elkins-Tanton 2012; Lebrun et al. 2013): yields incandescent radiative equilibrium
// T_skin ~ 1,455 K (~234 kW/m^2) for a 2,040 K magma ocean. Once the outer shell cools below rheological lock-up, the
// conductive solid lid thickness grows physically via the exact whole-cell Stefan enthalpy-deficit integral
// delta_lid = H_cell * f_crust = 2 * h_half * f_crust from a resolution-independent quench-crust floor up to the cell
// geometric half-thickness (r_outer - r_centroid), matching Turcotte & Schubert (2014) Ch. 4 half-space cooling.
inline constexpr double defaultMoltenConvectiveSkinMeters = 0.010;
inline constexpr double defaultMinimumSolidChillCrustMeters = 1.0;

// Soft-turbulence high-Rayleigh magma-ocean convective heat-flux prefactor Nu = 0.089 * Ra^(1/3) (Priestley 1959;
// Siggia 1994; Solomatov 2000 Eq. 11; Lebrun et al. 2013 Eq. 4): thickness-independent turbulent radial transport
// active smoothly above Costa et al. (2009) rheological lock-up on super-adiabatic, chemically miscible interfaces.
inline constexpr double magmaOceanTurbulentConvectionPrefactor = 0.089;
inline constexpr double magmaOceanChemicalStratificationReferenceContrastKelvin = 1000.0;
inline constexpr double magmaOceanCriticalChemicalBuoyancyRatio = 1.0;

} // namespace derivean::simulation::thermalEvolution
