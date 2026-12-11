#pragma once

#include "crust-evolution/fn/EvaluateCrustStratigraphy.hpp"
#include "crust-evolution/schema/CrustCellState.hpp"
#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyCellState.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cmath>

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

// Pure per-cell equilibrium Airy + Pratt + convective dynamic topography + trench flexure evaluator
// prior to global area-weighted zero-mean datum centering (Airy 1855; Pratt 1855; Parsons & Sclater 1977;
// Hager et al. 1985; Stein & Stein 1992; Conrad & Hager 1999; Turcotte & Schubert 2014 Ch. 2-4, 6).
[[nodiscard]] inline PlanetaryIsostasyCellState evaluateColumnEquilibriumIsostasy(
    const secularThermal::SecularThermalCellState& thermalCell, const crustEvolution::CrustCellState& crustCell,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double distributedTrenchSlabPullForceNewtons, double cellAreaSquareMeters, bool enableDynamicTopography,
    bool enableIsostaticRelief = true) noexcept {
    PlanetaryIsostasyCellState result{};
    const crustEvolution::CrustColumnStratigraphy stratigraphy = crustEvolution::evaluateCrustColumnStratigraphy(
        crustCell, thermalCell.mantlePotentialTemperatureKelvin, thermalCell.surfaceTemperatureKelvin,
        thermalCell.thermalLithosphereThicknessMeters, surfaceGravityMetersPerSecondSquared);
    result.mohoDepthMeters = stratigraphy.effectiveCrustThicknessMeters;

    if (!enableIsostaticRelief || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < minimumSurfaceGravityForIsostasyMetersPerSecondSquared) {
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

    // Mesh-conservative elastic subduction trench depression: integrated Winkler volume dV = V_0 * L / (rho_m * g)
    // distributed conservatively over the trench flexural width (Turcotte & Schubert 2014 §3.16; Conrad & Hager 1999).
    if (std::isfinite(distributedTrenchSlabPullForceNewtons) && distributedTrenchSlabPullForceNewtons > 0.0 &&
        std::isfinite(cellAreaSquareMeters) && cellAreaSquareMeters > 0.0) {
        const double verticalFlexuralForceNewtons =
            subductionTrenchFlexuralLoadMultiplier * distributedTrenchSlabPullForceNewtons;
        const double depressionMeters =
            verticalFlexuralForceNewtons /
            (referenceDensity * surfaceGravityMetersPerSecondSquared * cellAreaSquareMeters);
        result.trenchFlexureMeters = -std::min(depressionMeters, maximumTrenchFlexuralDepressionMeters);
    }

    result.equilibriumElevationMeters = result.airyCrustalBuoyancyMeters + result.thermalPrattSubsidenceMeters +
                                        result.dynamicTopographyMeters + result.trenchFlexureMeters;
    result.surfaceElevationMeters = result.equilibriumElevationMeters;
    return result;
}

// Exact unconditional exponential relaxation step w_new = w_eq + (w_old - w_eq) * exp(-dt / tau_iso)
// written with -expm1(-dt / tau_iso) to preserve full binary64 precision across both 1 s and 5 Myr steps.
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
    if (!std::isfinite(relaxationTimescaleSeconds) || relaxationTimescaleSeconds <= 0.0) {
        return equilibriumElevationMeters;
    }
    const double dimensionlessStep = stepDeltaSeconds / relaxationTimescaleSeconds;
    if (dimensionlessStep >= isostaticRelaxationEquilibriumExponentCutoff) {
        return equilibriumElevationMeters;
    }
    const double adjustmentFraction = -std::expm1(-dimensionlessStep);
    return previousElevationMeters + (equilibriumElevationMeters - previousElevationMeters) * adjustmentFraction;
}

} // namespace derivean::simulation::planetaryIsostasy
