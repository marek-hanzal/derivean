#pragma once

#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalSurface {

struct PartialMeltDifferentiationEligibility {
    bool eligible = false;
    bool hasDenseRestite = false;
    std::uint32_t meltProductComponent = 0U;
    std::uint32_t restiteProductComponent = 0U;
    double liquidMassFraction = 0.0;
    double productMassFractionOfReacted = 0.0;
};

// Unified pure EOS partial-melt differentiation eligibility shared across 3D ApplyPetrologicReactions,
// 2D ApplyStratigraphicPetrology, and BuoyantMeltPetrologyHelpers (Rapp & Watson 1995; Beard & Lofgren 1991).
[[nodiscard]] inline PartialMeltDifferentiationEligibility evaluatePartialMeltDifferentiationEligibility(
    const thermodynamics::MaterialEquationOfState& sourceEquation,
    const thermodynamics::MaterialEquationOfState* restiteEquation, double pressurePascals, double temperatureKelvin,
    bool evaluateMeltWindow, bool suppressMagmaOceanPercolation, double hydrousSolidusDepressionKelvin = 0.0) noexcept {
    PartialMeltDifferentiationEligibility result{};
    if (sourceEquation.partialMeltProductComponent == 0U ||
        !(sourceEquation.partialMeltDifferentiationFraction > 0.0)) {
        return result;
    }
    const double clampedPressure = std::max(0.0, pressurePascals);
    if (clampedPressure < sourceEquation.minimumDifferentiationPressurePascals ||
        clampedPressure > sourceEquation.maximumDifferentiationPressurePascals) {
        return result;
    }

    const bool hasDenseRestite =
        restiteEquation != nullptr &&
        restiteEquation->conservedChemicalFamily == sourceEquation.conservedChemicalFamily &&
        restiteEquation->referenceDensityKilogramsPerCubicMeter > sourceEquation.referenceDensityKilogramsPerCubicMeter;

    double liquidFraction = 1.0;
    if (evaluateMeltWindow) {
        const auto [drySolidusKelvin, dryLiquidusKelvin] =
            thermodynamics::solidusAndLiquidusTemperaturesKelvin(sourceEquation, clampedPressure);
        const double appliedDepressionKelvin =
            (hydrousSolidusDepressionKelvin > 0.0 && std::isfinite(hydrousSolidusDepressionKelvin))
                ? std::min(hydrousSolidusDepressionKelvin, std::max(0.0, drySolidusKelvin - 1.0))
                : 0.0;
        const double effectiveSolidusKelvin = drySolidusKelvin - appliedDepressionKelvin;
        const double effectiveLiquidusKelvin = appliedDepressionKelvin > 0.0
                                                   ? std::max(dryLiquidusKelvin - appliedDepressionKelvin,
                                                              effectiveSolidusKelvin + sourceEquation.meltingBandKelvin)
                                                   : dryLiquidusKelvin;
        liquidFraction = thermodynamics::liquidMassFraction(std::max(0.0, temperatureKelvin), effectiveSolidusKelvin,
                                                            effectiveLiquidusKelvin);
        const double extractionThreshold = std::clamp(sourceEquation.porousMeltExtractionThreshold, 0.0, 0.85);
        if (!(liquidFraction > extractionThreshold)) {
            return result;
        }
        if (suppressMagmaOceanPercolation && !(liquidFraction < 0.85)) {
            return result;
        }
    }

    result.eligible = true;
    result.hasDenseRestite = hasDenseRestite;
    result.meltProductComponent = sourceEquation.partialMeltProductComponent;
    result.restiteProductComponent = hasDenseRestite ? sourceEquation.metamorphicProductComponent : 0U;
    result.liquidMassFraction = liquidFraction;
    result.productMassFractionOfReacted =
        hasDenseRestite ? std::clamp(sourceEquation.partialMeltDifferentiationFraction, 0.0, 1.0) : 1.0;
    return result;
}

// Exact dt-invariant exponential semigroup reacted parent fraction (zero per-step 0.45/0.35 clamps):
//   f_reacted(dt) = 1 - exp(-rate * dt),
// with rate scaling linearly in liquidMassFraction across both 3D petrology and 2D crustal anatexis.
[[nodiscard]] inline double computeDifferentiationReactedParentFraction(
    const PartialMeltDifferentiationEligibility& eligibility, double partialMeltDifferentiationFraction,
    double timescaleSeconds, double durationSeconds, double extractionGate = 1.0) noexcept {
    if (!eligibility.eligible || !(timescaleSeconds > 0.0) || !(durationSeconds > 0.0) || !(extractionGate > 0.0)) {
        return 0.0;
    }
    const double effectiveRateWeight =
        eligibility.hasDenseRestite
            ? eligibility.liquidMassFraction
            : (eligibility.liquidMassFraction * std::clamp(partialMeltDifferentiationFraction, 0.0, 1.0));
    const double ratePerSecond = (std::clamp(extractionGate, 0.0, 1.0) * effectiveRateWeight) / timescaleSeconds;
    if (!(ratePerSecond > 0.0)) {
        return 0.0;
    }
    return -std::expm1(-std::min(ratePerSecond * durationSeconds, 60.0));
}

} // namespace derivean::simulation::crustalSurface
