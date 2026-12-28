#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedSpanStressSummary.hpp"

#include <cmath>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

// Computes exact analytical Timoshenko-Gere critical unsupported cantilever length in meters:
// L_crit = sqrt(h * sigma_t_eff / (3 * rho_bulk * g)).
[[nodiscard]] inline double computeAnalyticalCriticalCantileverLengthMeters(
    double thicknessMeters, double effectiveTensileStrengthMegapascals, double bulkDensityKilogramsPerCubicMeter,
    double gravityMetersPerSecondSquared) noexcept {
    const double denominator =
        cantileverFlexuralStressCoefficient * bulkDensityKilogramsPerCubicMeter * gravityMetersPerSecondSquared;
    if (thicknessMeters <= 0.0 || effectiveTensileStrengthMegapascals <= 0.0 || denominator <= 0.0) {
        return 0.0;
    }
    return std::sqrt((thicknessMeters * effectiveTensileStrengthMegapascals * pascalsPerMegapascal) / denominator);
}

// Computes exact analytical Timoshenko-Gere critical clamped flat-bridge clear span length in meters:
// L_crit = sqrt(2 * h * sigma_t_eff / (rho_bulk * g)).
[[nodiscard]] inline double computeAnalyticalCriticalFlatBridgeSpanMeters(
    double thicknessMeters, double effectiveTensileStrengthMegapascals, double bulkDensityKilogramsPerCubicMeter,
    double gravityMetersPerSecondSquared) noexcept {
    const double denominator =
        clampedBridgeFlexuralStressCoefficient * bulkDensityKilogramsPerCubicMeter * gravityMetersPerSecondSquared;
    if (thicknessMeters <= 0.0 || effectiveTensileStrengthMegapascals <= 0.0 || denominator <= 0.0) {
        return 0.0;
    }
    return std::sqrt((thicknessMeters * effectiveTensileStrengthMegapascals * pascalsPerMegapascal) / denominator);
}

// Evaluates vertical overburden, directional support distances, lateral load-arching transfer into
// grounded pillars, compressive arch-rib thrust, and cantilever/bridge flexural & shear demand
// across all spans in a StratifiedMatterVolume with bitwise 1T == NT determinism.
[[nodiscard]] std::vector<StratifiedSpanStressSummary> evaluateStratifiedStressField(
    StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
    const StratifiedEvolutionParameters& parameters);

} // namespace derivean::engine::stratifiedContinuum
