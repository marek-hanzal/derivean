#pragma once

#include "crust-evolution/fn/EvaluateCrustStratigraphy.hpp"
#include "crust-evolution/schema/CrustCellState.hpp"
#include "crust-evolution/schema/CrustColumnStratigraphy.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/fn/EvaluateTrenchFlexuralDistribution.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyCellState.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::planetaryIsostasy {

[[nodiscard]] inline double computeSolidMantleDynamicSupportWeight(double mantleMeltFraction,
                                                                   bool enableDynamicTopography) noexcept {
    if (!enableDynamicTopography || !std::isfinite(mantleMeltFraction)) {
        return 0.0;
    }
    const double lockupFraction = secularThermal::magmaOceanRheologicalLockupMeltFraction;
    const double transitionWidth = lockupFraction - dynamicTopographyFullSupportMeltFraction;
    if (transitionWidth <= 0.0) {
        return mantleMeltFraction <= lockupFraction ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((lockupFraction - mantleMeltFraction) / transitionWidth, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// Pure per-cell equilibrium Airy + Pratt + convective dynamic topography + conservative thin-shell trench flexure
// evaluator using precomputed column stratigraphy (Airy 1855; Pratt 1855; Parsons & Sclater 1977; Hager et al. 1985;
// Stein & Stein 1992; Conrad & Hager 1999; Brotchie & Silvester 1969; Turcotte 1974; Turcotte & Schubert 2014 Ch. 2-4,
// 6). Continuous through g = 0: Airy/Pratt/dynamic hydrostatic ratios cancel g in the g -> 0+ limit, while supported
// spherical membrane loads (R > 0, T_e > 0) retain restoring stiffness k_i = rho_m * g + E * T_e / R^2 > 0. An
// unsupported static load (k_i == 0, i.e. planar R = 0 or molten T_e = 0 at g = 0) yields -infinity so planetary
// callers reject it atomically rather than silently discarding unbalanced force.
[[nodiscard]] inline PlanetaryIsostasyCellState evaluateColumnEquilibriumIsostasyFromStratigraphy(
    const secularThermal::SecularThermalCellState& thermalCell, const crustEvolution::CrustCellState& crustCell,
    const crustEvolution::CrustColumnStratigraphy& stratigraphy, double meanMantlePotentialTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double distributedTrenchSlabPullForceNewtons,
    double cellAreaSquareMeters, bool enableDynamicTopography, bool enableIsostaticRelief = true,
    double planetRadiusMeters = 0.0) noexcept {
    PlanetaryIsostasyCellState result{};
    result.mohoDepthMeters = stratigraphy.effectiveCrustThicknessMeters;

    if (!enableIsostaticRelief || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0) {
        return result;
    }
    const double referenceDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    const double thermalExpansivity = secularThermal::mantleThermalExpansivityPerKelvin;

    // Exact Airy compositional column balance: H_crust - M_crust / rho_mantle (Airy 1855; Turcotte & Schubert 2014).
    result.airyCrustalBuoyancyMeters =
        stratigraphy.effectiveCrustThicknessMeters - (stratigraphy.totalCrustMassPerSquareMeter / referenceDensity);

    // Thermal Pratt contraction of both the cooled crustal column (at simulated crustMeanTemperatureKelvin) and the
    // sub-crustal conductive mantle lithosphere (Pratt 1855; Parsons & Sclater 1977; Stein & Stein 1992).
    double crustThermalContractionMeters = 0.0;
    if (stratigraphy.effectiveCrustThicknessMeters > 0.0 &&
        std::isfinite(thermalCell.mantlePotentialTemperatureKelvin)) {
        const bool hasCrustTemperature =
            std::isfinite(crustCell.crustMeanTemperatureKelvin) && crustCell.crustMeanTemperatureKelvin > 0.0;
        const bool hasSurfaceTemperature = std::isfinite(thermalCell.surfaceTemperatureKelvin);
        if (hasCrustTemperature || hasSurfaceTemperature) {
            const double effectiveCrustTemperatureKelvin =
                hasCrustTemperature
                    ? crustCell.crustMeanTemperatureKelvin
                    : 0.5 * (thermalCell.mantlePotentialTemperatureKelvin + thermalCell.surfaceTemperatureKelvin);
            const double crustTemperatureDropKelvin =
                std::max(0.0, thermalCell.mantlePotentialTemperatureKelvin - effectiveCrustTemperatureKelvin);
            crustThermalContractionMeters =
                thermalExpansivity * crustTemperatureDropKelvin * stratigraphy.effectiveCrustThicknessMeters;
        }
    }
    const double subCrustMantleContractionMeters = 0.5 * thermalExpansivity *
                                                   stratigraphy.subCrustTemperatureDropKelvin *
                                                   stratigraphy.subCrustMantleThicknessMeters;
    result.thermalPrattSubsidenceMeters = -(crustThermalContractionMeters + subCrustMantleContractionMeters);

    // Upper-mantle convective dynamic topography scaled by solid-mantle viscous support weight (Hager et al. 1985;
    // Ricard et al. 1993).
    const double dynamicSupportWeight =
        computeSolidMantleDynamicSupportWeight(thermalCell.mantleMeltFraction, enableDynamicTopography);
    if (dynamicSupportWeight > 0.0 && std::isfinite(thermalCell.mantlePotentialTemperatureKelvin) &&
        std::isfinite(meanMantlePotentialTemperatureKelvin)) {
        result.dynamicTopographyMeters =
            dynamicSupportWeight * dynamicTopographyAdmittanceFactor * thermalExpansivity *
            upperMantleDynamicTopographyDepthMeters *
            (thermalCell.mantlePotentialTemperatureKelvin - meanMantlePotentialTemperatureKelvin);
    }

    // Self-consistent thin-shell / Winkler subduction trench depression without non-conservative depth clamping
    // (Conrad & Hager 1999; Brotchie & Silvester 1969; Turcotte 1974; Turcotte & Schubert 2014 Ch. 3 §3.17).
    // Uses mantissa/exponent scaling via frexp/ldexp so representable quotients avoid intermediate A * k or 2 * F
    // overflow and subnormal rounding bias, while unsupported k_i == 0 or unrepresentable quotients emit -infinity.
    // Simultaneous F = 0 and k_i = 0 (0/0 at g = 0 with T_e = 0) defines zero trench equilibrium depression; planetary
    // surface elevation remains continuous across g -> 0+ because viscoelastic rebound freezes via tau_iso ~ 1/g ->
    // inf.
    if (std::isfinite(distributedTrenchSlabPullForceNewtons) && distributedTrenchSlabPullForceNewtons > 0.0 &&
        std::isfinite(cellAreaSquareMeters) && cellAreaSquareMeters > 0.0) {
        const double effectiveElasticThicknessMeters = computeEffectiveElasticLithosphereThicknessMeters(
            thermalCell.surfaceTemperatureKelvin, thermalCell.mantlePotentialTemperatureKelvin,
            stratigraphy.totalLithosphereThicknessMeters);
        const double restoringStiffnessNewtonsPerCubicMeter = computeFlexuralRestoringStiffnessNewtonsPerCubicMeter(
            effectiveElasticThicknessMeters, surfaceGravityMetersPerSecondSquared, planetRadiusMeters);
        double depressionMeters = std::numeric_limits<double>::infinity();
        if (std::isfinite(restoringStiffnessNewtonsPerCubicMeter) && restoringStiffnessNewtonsPerCubicMeter > 0.0) {
            int multiplierExponent = 0;
            int forceExponent = 0;
            int stiffnessExponent = 0;
            int areaExponent = 0;
            const double multiplierMantissa = std::frexp(subductionTrenchFlexuralLoadMultiplier, &multiplierExponent);
            const double forceMantissa = std::frexp(distributedTrenchSlabPullForceNewtons, &forceExponent);
            const double stiffnessMantissa = std::frexp(restoringStiffnessNewtonsPerCubicMeter, &stiffnessExponent);
            const double areaMantissa = std::frexp(cellAreaSquareMeters, &areaExponent);
            const double scaledQuotient = (multiplierMantissa * forceMantissa) / (stiffnessMantissa * areaMantissa);
            depressionMeters =
                std::ldexp(scaledQuotient, multiplierExponent + forceExponent - stiffnessExponent - areaExponent);
        }
        if (!std::isfinite(depressionMeters) || depressionMeters <= 0.0) {
            result.trenchFlexureMeters = -std::numeric_limits<double>::infinity();
        } else {
            result.trenchFlexureMeters = -depressionMeters;
        }
    }

    result.equilibriumElevationMeters = result.airyCrustalBuoyancyMeters + result.thermalPrattSubsidenceMeters +
                                        result.dynamicTopographyMeters + result.trenchFlexureMeters;
    result.surfaceElevationMeters = result.equilibriumElevationMeters;
    return result;
}

[[nodiscard]] inline PlanetaryIsostasyCellState evaluateColumnEquilibriumIsostasy(
    const secularThermal::SecularThermalCellState& thermalCell, const crustEvolution::CrustCellState& crustCell,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double distributedTrenchSlabPullForceNewtons, double cellAreaSquareMeters, bool enableDynamicTopography,
    bool enableIsostaticRelief = true, double planetRadiusMeters = 0.0) noexcept {
    const crustEvolution::CrustColumnStratigraphy stratigraphy = crustEvolution::evaluateCrustColumnStratigraphy(
        crustCell, thermalCell.mantlePotentialTemperatureKelvin, thermalCell.surfaceTemperatureKelvin,
        thermalCell.thermalLithosphereThicknessMeters, surfaceGravityMetersPerSecondSquared);
    return evaluateColumnEquilibriumIsostasyFromStratigraphy(
        thermalCell, crustCell, stratigraphy, meanMantlePotentialTemperatureKelvin,
        surfaceGravityMetersPerSecondSquared, distributedTrenchSlabPullForceNewtons, cellAreaSquareMeters,
        enableDynamicTopography, enableIsostaticRelief, planetRadiusMeters);
}

// Viscoelastic asthenospheric isostatic relaxation timescale scales inversely with surface gravity
// tau_iso(g) = tau_iso_n * (g_n / g) (Turcotte & Schubert 2014 Ch. 6 §6.10 Eq. 6.105; Cathles 1975; Peltier 2004).
// Diverges smoothly to +infinity as g -> 0+, freezing existing relief without unphysical zero-gravity decay.
[[nodiscard]] inline double computeGravityScaledIsostaticRelaxationTimescaleSeconds(
    double surfaceGravityMetersPerSecondSquared,
    double referenceRelaxationTimescaleSeconds = isostaticRelaxationTimescaleSeconds) noexcept {
    if (!std::isfinite(referenceRelaxationTimescaleSeconds) || referenceRelaxationTimescaleSeconds <= 0.0) {
        return referenceRelaxationTimescaleSeconds;
    }
    if (!std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared <= 0.0) {
        return std::numeric_limits<double>::infinity();
    }
    return referenceRelaxationTimescaleSeconds *
           (gravity::standardGravityMetersPerSecondSquared / surfaceGravityMetersPerSecondSquared);
}

[[nodiscard]] inline double computeRelaxedElevationFromDimensionlessStepMeters(double previousElevationMeters,
                                                                               double equilibriumElevationMeters,
                                                                               double dimensionlessStep) noexcept {
    if (!std::isfinite(equilibriumElevationMeters)) {
        return 0.0;
    }
    if (!std::isfinite(previousElevationMeters)) {
        return equilibriumElevationMeters;
    }
    if (std::isnan(dimensionlessStep) || dimensionlessStep <= 0.0) {
        return previousElevationMeters;
    }
    if (dimensionlessStep >= isostaticRelaxationEquilibriumExponentCutoff) {
        return equilibriumElevationMeters;
    }
    const double adjustmentFraction = -std::expm1(-dimensionlessStep);
    return previousElevationMeters + (equilibriumElevationMeters - previousElevationMeters) * adjustmentFraction;
}

// Exact unconditional exponential relaxation step w_new = w_eq + (w_old - w_eq) * exp(-dt / tau_iso)
// written with -expm1(-dt / tau_iso) to preserve full binary64 precision across both 1 s and 5 Myr steps.
// A +infinity relaxation timescale freezes previousElevationMeters identically.
[[nodiscard]] inline double computeRelaxedIsostaticElevationMeters(double previousElevationMeters,
                                                                   double equilibriumElevationMeters,
                                                                   double stepDeltaSeconds,
                                                                   double relaxationTimescaleSeconds) noexcept {
    if (!std::isfinite(equilibriumElevationMeters)) {
        return 0.0;
    }
    if (!std::isfinite(previousElevationMeters)) {
        return equilibriumElevationMeters;
    }
    if (!std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0) {
        return previousElevationMeters;
    }
    if (std::isinf(relaxationTimescaleSeconds) && relaxationTimescaleSeconds > 0.0) {
        return previousElevationMeters;
    }
    if (!std::isfinite(relaxationTimescaleSeconds) || relaxationTimescaleSeconds <= 0.0) {
        return equilibriumElevationMeters;
    }
    return computeRelaxedElevationFromDimensionlessStepMeters(previousElevationMeters, equilibriumElevationMeters,
                                                              stepDeltaSeconds / relaxationTimescaleSeconds);
}

// Overflow-free gravity-scaled relaxation step evaluating (dt / tau_iso_n) * (g / g_n) directly so extremely small
// or large surface gravities remain smooth without intermediate timescale overflow.
[[nodiscard]] inline double computeGravityScaledRelaxedIsostaticElevationMeters(
    double previousElevationMeters, double equilibriumElevationMeters, double stepDeltaSeconds,
    double surfaceGravityMetersPerSecondSquared,
    double referenceRelaxationTimescaleSeconds = isostaticRelaxationTimescaleSeconds) noexcept {
    if (!std::isfinite(equilibriumElevationMeters)) {
        return 0.0;
    }
    if (!std::isfinite(previousElevationMeters)) {
        return equilibriumElevationMeters;
    }
    if (!std::isfinite(stepDeltaSeconds) || stepDeltaSeconds <= 0.0 ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared <= 0.0) {
        return previousElevationMeters;
    }
    if (std::isinf(referenceRelaxationTimescaleSeconds) && referenceRelaxationTimescaleSeconds > 0.0) {
        return previousElevationMeters;
    }
    if (!std::isfinite(referenceRelaxationTimescaleSeconds) || referenceRelaxationTimescaleSeconds <= 0.0) {
        return equilibriumElevationMeters;
    }
    const double dimensionlessStep =
        (stepDeltaSeconds / referenceRelaxationTimescaleSeconds) *
        (surfaceGravityMetersPerSecondSquared / gravity::standardGravityMetersPerSecondSquared);
    return computeRelaxedElevationFromDimensionlessStepMeters(previousElevationMeters, equilibriumElevationMeters,
                                                              dimensionlessStep);
}

} // namespace derivean::simulation::planetaryIsostasy
