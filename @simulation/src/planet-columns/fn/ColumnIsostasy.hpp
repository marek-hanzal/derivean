#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::planetColumns {

// Recomputes basalt/felsic thicknesses and exact Airy + Pratt isostatic elevation (zero solid-angle mean).
void computeColumnIsostasy(PlanetColumns& columns) noexcept;

// C-infinity smooth softplus excess above a strength-supported continental plateau thickness H_eq [m]:
//   softplus(x, s) = s * log(1 + exp(x / s)), strictly smooth and >= 0 everywhere.
[[nodiscard]] inline double smoothExcessAboveThresholdMeters(double valueMeters, double thresholdMeters,
                                                             double smoothingWidthMeters) noexcept {
    const double scaled = (valueMeters - thresholdMeters) / std::max(smoothingWidthMeters, 1.0);
    if (scaled > 30.0) {
        return valueMeters - thresholdMeters;
    }
    if (scaled < -30.0) {
        return 0.0;
    }
    return smoothingWidthMeters * std::log1p(std::exp(scaled));
}

// Exact depth-integrated lithospheric Gravitational Potential Energy U_GPE [N/m] integrated strictly across the
// lithospheric column [0, H_L] (Turcotte & Schubert 2014 Ch. 6 Eq. 6.382; Artyushkov 1973; Fleitout & Froidevaux 1982;
// Jordan 1978; Molnar & Lyon-Caen 1988).
// Under Jordan's (1978) Isopycnic Hypothesis, chemically depleted cratonic keels neutralize the negative conductive-lid
// thermal density excess pointwise without creating an unphysical outward explosion. When
// supportPassiveMarginEquilibrium is true (thin-viscous-sheet plate velocity solver), cold <=35 km continental crust is
// supported internally by brittle Byerlee lithospheric strength (Molnar & Lyon-Caen 1988) so only overthickened >35 km
// orogens drive viscous spreading.
[[nodiscard]] inline double computeColumnLithosphericGpeNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, double referenceMantleTemperatureKelvin,
    bool supportPassiveMarginEquilibrium = false) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = mantleThermalExpansionCoefficientPerKelvin;
    constexpr double compensationDepth = isostaticCompensationDepthMeters;
    constexpr double supportedContinentalPlateauMeters = 35'000.0;
    constexpr double plateauTransitionWidthMeters = 5'000.0;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double coolingContrast = std::max(0.0, mantleTemperature - columns.surfaceTemperatureKelvin[columnIndex]);
    const double lithosphereThickness = std::min(columns.lithosphereThicknessMeters[columnIndex], compensationDepth);
    const double lithosphereSquared = lithosphereThickness * lithosphereThickness;

    const double plumeLithospherePotential = 0.5 * mantleDensity * gravity * alpha *
                                             (mantleTemperature - referenceMantleTemperatureKelvin) *
                                             lithosphereSquared;
    const double conductiveLidDeficit =
        (1.0 / 6.0) * mantleDensity * gravity * alpha * coolingContrast * lithosphereSquared;

    // Jordan (1978) isopycnic keel neutralization: depleted harzburgite keel cancels local negative thermal lid GPE
    // smoothly up to neutral buoyancy (never overshooting into artificial outward keel repulsion).
    const double keelDeficit = cratonicKeelDensityDeficitKilogramsPerCubicMeter;
    const double effectiveKeelDepth = std::min(columns.cratonicKeelThicknessMeters[columnIndex], lithosphereThickness);
    const double rawKeelNeutralization =
        0.5 * gravity * keelDeficit * (1.0 - keelDeficit / mantleDensity) * effectiveKeelDepth * effectiveKeelDepth;
    const double netConductiveLidDeficit =
        conductiveLidDeficit > 0.0
            ? (conductiveLidDeficit * (1.0 - rawKeelNeutralization / (rawKeelNeutralization + conductiveLidDeficit)))
            : 0.0;

    const double basaltDeficit = mantleDensity - referenceBasaltDensityKilogramsPerCubicMeter;
    const double felsicDeficit = mantleDensity - referenceFelsicDensityKilogramsPerCubicMeter;
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double rawFelsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double spreadingFelsicThickness =
        supportPassiveMarginEquilibrium
            ? smoothExcessAboveThresholdMeters(rawFelsicThickness, supportedContinentalPlateauMeters,
                                               plateauTransitionWidthMeters)
            : rawFelsicThickness;

    const double crustalSpreadingPotential =
        0.5 * gravity *
        (basaltDeficit * (1.0 - basaltDeficit / mantleDensity) * basaltThickness * basaltThickness +
         felsicDeficit * (1.0 - felsicDeficit / mantleDensity) * spreadingFelsicThickness * spreadingFelsicThickness);
    return plumeLithospherePotential - netConductiveLidDeficit + crustalSpreadingPotential;
}

} // namespace derivean::simulation::planetColumns
