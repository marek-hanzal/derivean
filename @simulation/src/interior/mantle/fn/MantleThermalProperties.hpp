#pragma once

#include "interior/type/PlanetInteriorConfiguration.hpp"

namespace derivean::simulation::interior {

// Static interior property formulas, initial-state seeding helpers, and GPU uniform evaluators.
// All time evolution runs strictly on the GPU (@render/shader/simulation/InteriorThermalCommon.slang).

// Returns total BSE mantle areal heat capacity C_tot = rho_m * c_p,m * H_m [J / (m^2 * K)].
double computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns true when 2-layer Rayleigh-Benard mantle convection is active (splits C_tot into f_u and 1 - f_u).
bool isTwoLayerMantleConvectionActive(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns active upper-mantle heat capacity fraction f_u in (0, 1] (1.0 in 1-layer homogeneous mode).
double computeActiveUpperMantleHeatCapacityFraction(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns initial reference temperature [K] of the upper asthenosphere (T_m0 + offset in 2-layer mode, T_m0 in 1-layer).
double computeUpperMantleInitialReferenceTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept;

// Returns initial reference temperature [K] of the deep lower mantle so f_u*T_u0 + (1-f_u)*T_l0 == T_m0 identically.
double computeLowerMantleInitialReferenceTemperatureKelvin(
    const PlanetInteriorConfiguration& configuration
) noexcept;

} // namespace derivean::simulation::interior
