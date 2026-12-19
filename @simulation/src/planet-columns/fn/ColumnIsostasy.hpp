#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::planetColumns {

// Recomputes basalt/felsic thicknesses and exact Airy + Pratt isostatic elevation (zero solid-angle mean).
void computeColumnIsostasy(PlanetColumns& columns) noexcept;

// Exact depth-integrated lithospheric Gravitational Potential Energy U_GPE [N/m] integrated strictly across the
// lithospheric column [0, H_L] (Turcotte & Schubert 2014 Ch. 6 Eq. 6.382; Artyushkov 1973; Fleitout & Froidevaux 1982):
//   1. Lithospheric thermal anomaly:  +0.5 * rho_m * g * alpha_V * (T_m - T_ref) * H_L^2
//   2. Linear conductive lid cooling: -1/6 * rho_m * g * alpha_V * max(0, T_m - T_s) * H_L^2 (ridge push)
//   3. Airy crustal & cratonic GPE:   +0.5 * g * sum_k Delta_rho_k * (1 - Delta_rho_k / rho_m) * H_k^2
// Sub-lithospheric asthenospheric buoyancy (z > H_L) drives mantle convection v_m (Engine 2) and couples to plates via
// basal shear traction rather than being double-counted as an in-plane rigid-sheet stress resultant.
[[nodiscard]] inline double computeColumnLithosphericGpeNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, double referenceMantleTemperatureKelvin) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = mantleThermalExpansionCoefficientPerKelvin;
    constexpr double compensationDepth = isostaticCompensationDepthMeters;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double coolingContrast = std::max(0.0, mantleTemperature - columns.surfaceTemperatureKelvin[columnIndex]);
    const double lithosphereThickness = std::min(columns.lithosphereThicknessMeters[columnIndex], compensationDepth);
    const double lithosphereSquared = lithosphereThickness * lithosphereThickness;

    const double thermalLithospherePotential =
        0.5 * mantleDensity * gravity * alpha * (mantleTemperature - referenceMantleTemperatureKelvin) *
            lithosphereSquared -
        (1.0 / 6.0) * mantleDensity * gravity * alpha * coolingContrast * lithosphereSquared;

    const double basaltDeficit = mantleDensity - referenceBasaltDensityKilogramsPerCubicMeter;
    const double felsicDeficit = mantleDensity - referenceFelsicDensityKilogramsPerCubicMeter;
    const double keelDeficit = cratonicKeelDensityDeficitKilogramsPerCubicMeter;
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double keelThickness = columns.cratonicKeelThicknessMeters[columnIndex];

    const double crustalSpreadingPotential =
        0.5 * gravity *
        (basaltDeficit * (1.0 - basaltDeficit / mantleDensity) * basaltThickness * basaltThickness +
         felsicDeficit * (1.0 - felsicDeficit / mantleDensity) * felsicThickness * felsicThickness +
         keelDeficit * (1.0 - keelDeficit / mantleDensity) * keelThickness * keelThickness);
    return thermalLithospherePotential + crustalSpreadingPotential;
}

} // namespace derivean::simulation::planetColumns
