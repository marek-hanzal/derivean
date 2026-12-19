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

// Coupled continental conductive + radiogenic brittle upper-crust lid thickness [m] and Anderson (1905) / Byerlee
// (1978) / Molnar & Lyon-Caen (1988) integrated normal-faulting lithospheric support force F_support [N/m] down to the
// quartz brittle-ductile transition (623 K; Kohlstedt, Evans & Mackwell 1995; Jaupart & Mareschal 2003).
struct ContinentalBrittleSupport {
    double brittleCrustThicknessMeters = 0.0;
    double integratedSupportForceNewtonsPerMeter = 0.0;
};

[[nodiscard]] inline ContinentalBrittleSupport computeContinentalBrittleSupport(const PlanetColumns& columns,
                                                                                std::uint32_t columnIndex) noexcept {
    constexpr double quartzBrittleDuctileTransitionKelvin = 623.0;
    constexpr double continentalRadiogenicWattsPerCubicMeter = 0.8e-6;
    constexpr double continentalConductivityWattsPerMeterKelvin = 2.5;
    constexpr double frictionCoefficient = 0.60;
    constexpr double rockCohesionPascals = 20.0e6;
    constexpr double felsicDensity = referenceFelsicDensityKilogramsPerCubicMeter;

    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    if (!(felsicThickness > 1.0) || surfaceTemperature >= quartzBrittleDuctileTransitionKelvin) {
        return {};
    }

    const double thermalLidMeters = std::max(columns.lithosphereThicknessMeters[columnIndex] +
                                                 0.40 * columns.cratonicKeelThicknessMeters[columnIndex],
                                             1000.0);
    const double mantleContrastKelvin =
        std::max(0.0, columns.mantleTemperatureKelvin[columnIndex] - surfaceTemperature);
    const double surfaceGeothermKelvinPerMeter =
        (mantleContrastKelvin / thermalLidMeters) +
        (continentalRadiogenicWattsPerCubicMeter * felsicThickness) / continentalConductivityWattsPerMeterKelvin;
    const double quadraticCoefficient =
        continentalRadiogenicWattsPerCubicMeter / (2.0 * continentalConductivityWattsPerMeterKelvin);
    const double deltaTemperature = quartzBrittleDuctileTransitionKelvin - surfaceTemperature;

    double brittleThicknessMeters = felsicThickness;
    if (surfaceGeothermKelvinPerMeter > 1.0e-9) {
        const double discriminant = surfaceGeothermKelvinPerMeter * surfaceGeothermKelvinPerMeter -
                                    4.0 * quadraticCoefficient * deltaTemperature;
        if (discriminant > 0.0) {
            // Numerically stable Citardauq root of a*z^2 - g_0*z + deltaT = 0.
            brittleThicknessMeters =
                (2.0 * deltaTemperature) / (surfaceGeothermKelvinPerMeter + std::sqrt(discriminant));
        }
    }
    brittleThicknessMeters = std::clamp(brittleThicknessMeters, 0.0, felsicThickness);

    const double inverseHypotenuse = 1.0 / std::sqrt(1.0 + frictionCoefficient * frictionCoefficient);
    const double sineFriction = frictionCoefficient * inverseHypotenuse;
    const double cosineFriction = inverseHypotenuse;
    const double cohesionInterceptPascals = (2.0 * rockCohesionPascals * cosineFriction) / (1.0 + sineFriction);
    const double normalFaultFactor = (2.0 * sineFriction) / (1.0 + sineFriction);
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0);
    const double supportForce =
        cohesionInterceptPascals * brittleThicknessMeters +
        0.5 * normalFaultFactor * felsicDensity * gravity * brittleThicknessMeters * brittleThicknessMeters;
    return ContinentalBrittleSupport{
        .brittleCrustThicknessMeters = brittleThicknessMeters,
        .integratedSupportForceNewtonsPerMeter = supportForce,
    };
}

// Exact depth-integrated lithospheric Gravitational Potential Energy U_GPE [N/m] integrated strictly across the
// lithospheric column [0, H_L] (Turcotte & Schubert 2014 Ch. 6 Eq. 6.382; Artyushkov 1973; Fleitout & Froidevaux 1982;
// Jordan 1978; Molnar & Lyon-Caen 1988).
// Under Jordan's (1978) Isopycnic Hypothesis, chemically depleted cratonic keels neutralize the negative conductive-lid
// thermal density excess pointwise without creating an unphysical outward explosion. When
// supportPassiveMarginEquilibrium is true (thin-viscous-sheet plate velocity solver), continental crust is supported
// internally up to its exact integrated Byerlee brittle force F_support (Molnar & Lyon-Caen 1988) so only overthickened
// orogens exceeding brittle strength drive viscous spreading, scaling naturally with planet gravity and thermal age.
[[nodiscard]] inline double computeColumnLithosphericGpeNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, double referenceMantleTemperatureKelvin,
    bool supportPassiveMarginEquilibrium = false) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double alpha = mantleThermalExpansionCoefficientPerKelvin;
    constexpr double compensationDepth = isostaticCompensationDepthMeters;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double coolingContrast = std::max(0.0, mantleTemperature - columns.surfaceTemperatureKelvin[columnIndex]);
    const double lithosphereThickness = std::min(columns.lithosphereThicknessMeters[columnIndex], compensationDepth);
    const double lithosphereSquared = lithosphereThickness * lithosphereThickness;

    // Exact integral of Pratt mantle pressure anomaly Delta p(z) = rho_m g alpha (T_m - T_ref) (Z_c - z) over [0, H_L]:
    //   int_0^{H_L} Delta p(z) dz = rho_m g alpha (T_m - T_ref) H_L (Z_c - 0.5 H_L)
    const double plumeLithospherePotential = mantleDensity * gravity * alpha *
                                             (mantleTemperature - referenceMantleTemperatureKelvin) *
                                             lithosphereThickness * (compensationDepth - 0.5 * lithosphereThickness);
    const double conductiveLidDeficit =
        (1.0 / 6.0) * mantleDensity * gravity * alpha * coolingContrast * lithosphereSquared;

    // Jordan (1978) isopycnic keel neutralization: smooth C-infinity excess above exact linear cancellation
    // (cancels ~97% at exact isopycnic equilibrium rawKeel == conductiveLidDeficit without reversing sign).
    const double keelDeficit = cratonicKeelDensityDeficitKilogramsPerCubicMeter;
    const double effectiveKeelDepth = std::min(columns.cratonicKeelThicknessMeters[columnIndex], lithosphereThickness);
    const double rawKeelNeutralization =
        0.5 * gravity * keelDeficit * (1.0 - keelDeficit / mantleDensity) * effectiveKeelDepth * effectiveKeelDepth;
    const double netConductiveLidDeficit =
        conductiveLidDeficit > 0.0
            ? smoothExcessAboveThresholdMeters(conductiveLidDeficit, rawKeelNeutralization, 0.05 * conductiveLidDeficit)
            : 0.0;

    const double basaltDeficit = mantleDensity - referenceBasaltDensityKilogramsPerCubicMeter;
    const double felsicDeficit = mantleDensity - referenceFelsicDensityKilogramsPerCubicMeter;
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    const double basaltPotential =
        0.5 * gravity * basaltDeficit * (1.0 - basaltDeficit / mantleDensity) * basaltThickness * basaltThickness;
    const double felsicFactor = 0.5 * gravity * felsicDeficit * (1.0 - felsicDeficit / mantleDensity);
    const double rawFelsicPotential = felsicFactor * felsicThickness * felsicThickness;
    const double basaltFelsicCrossPotential = gravity * basaltDeficit *
                                              (referenceFelsicDensityKilogramsPerCubicMeter / mantleDensity) *
                                              basaltThickness * felsicThickness;

    const double rawCrustalFelsicPotential = rawFelsicPotential + basaltFelsicCrossPotential;
    double effectiveFelsicPotential = rawCrustalFelsicPotential;
    if (supportPassiveMarginEquilibrium) {
        if (rawCrustalFelsicPotential > 0.0) {
            const auto support = computeContinentalBrittleSupport(columns, columnIndex);
            const double supportForce = support.integratedSupportForceNewtonsPerMeter;
            const double transitionWidth = std::max(0.15 * supportForce, 1.0);
            effectiveFelsicPotential =
                smoothExcessAboveThresholdMeters(rawCrustalFelsicPotential, supportForce, transitionWidth);
        } else {
            effectiveFelsicPotential = 0.0;
        }
    }

    return plumeLithospherePotential - netConductiveLidDeficit + basaltPotential + effectiveFelsicPotential;
}

// Exact analytic crustal thickness stiffness H_b * (dU_GPE/dH_b) + H_f * (dU_GPE/dH_f) [N/m] for Kaus, Muhlhaus & May
// (2010, PEPI) implicit free-surface/GPE stabilization of the thin-viscous-sheet velocity solve (eliminates explicit
// gravity-current overshoot on thickened orogens without altering rigid-rotation invariance or supported cratons).
[[nodiscard]] inline double computeColumnCrustalGpeStiffnessNewtonsPerMeter(
    const PlanetColumns& columns, std::uint32_t columnIndex, bool supportPassiveMarginEquilibrium = true) noexcept {
    constexpr double mantleDensity = referenceMantleDensityKilogramsPerCubicMeter;
    const double gravity = columns.parameters.surfaceGravityMetersPerSecondSquared;

    const double basaltDeficit = mantleDensity - referenceBasaltDensityKilogramsPerCubicMeter;
    const double felsicDeficit = mantleDensity - referenceFelsicDensityKilogramsPerCubicMeter;
    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];

    const double basaltFactor = 0.5 * gravity * basaltDeficit * (1.0 - basaltDeficit / mantleDensity);
    const double felsicFactor = 0.5 * gravity * felsicDeficit * (1.0 - felsicDeficit / mantleDensity);
    const double crossFactor = gravity * basaltDeficit * (referenceFelsicDensityKilogramsPerCubicMeter / mantleDensity);

    double plateauSlopeWeight = 1.0;
    if (supportPassiveMarginEquilibrium) {
        const double rawPotential =
            felsicFactor * felsicThickness * felsicThickness + crossFactor * basaltThickness * felsicThickness;
        if (!(rawPotential > 0.0)) {
            plateauSlopeWeight = 0.0;
        } else {
            const auto support = computeContinentalBrittleSupport(columns, columnIndex);
            const double supportForce = support.integratedSupportForceNewtonsPerMeter;
            const double transitionWidth = std::max(0.15 * supportForce, 1.0);
            const double scaled = (rawPotential - supportForce) / transitionWidth;
            if (scaled > 30.0) {
                plateauSlopeWeight = 1.0;
            } else if (scaled < -30.0) {
                plateauSlopeWeight = 0.0;
            } else {
                plateauSlopeWeight = 1.0 / (1.0 + std::exp(-scaled));
            }
        }
    }

    const double basaltSlope =
        2.0 * basaltFactor * basaltThickness + plateauSlopeWeight * crossFactor * felsicThickness;
    const double felsicSlope =
        plateauSlopeWeight * (2.0 * felsicFactor * felsicThickness + crossFactor * basaltThickness);
    return std::max(0.0, basaltThickness * basaltSlope + felsicThickness * felsicSlope);
}

} // namespace derivean::simulation::planetColumns
