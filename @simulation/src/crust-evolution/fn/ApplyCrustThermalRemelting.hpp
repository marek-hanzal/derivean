#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyBasalCrustThermalRemelting.hpp"
#include "crust-evolution/fn/ApplySurfaceQuenchSolidification.hpp"
#include "crust-evolution/schema/CrustSubcycleRates.hpp"
#include "crust-evolution/schema/LocalCrustRemeltingSummary.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

// Local thermodynamic liquefaction and magma-ocean re-incorporation of crust above rheological lockup
// (phi_crust > 0.40, Solomatov 2000): vanishes continuously at phi_crust = 0.40+ and conserves mass, enthalpy,
// radiogenic HPE, and rock age.
[[nodiscard]] inline LocalCrustRemeltingSummary applyLocalCrustThermalRemelting(
    double crustMeanTemperatureKelvin, double subcycleDeltaSeconds, bool coupled, double& availableMantleMassKilograms,
    double& newBasaltKilograms, double& newContinentalKilograms, double& newSedimentKilograms,
    double& crustAgeMassKilogramSeconds, double& newCrustEnthalpyJoules, double& newBasaltRadiogenicKilograms,
    double& newContinentalRadiogenicKilograms, double& newSedimentRadiogenicKilograms,
    double& newUpperMantleMassKilograms, double& newUpperMantleEnthalpyJoules,
    double& newUpperMantleRadiogenicKilograms) noexcept {
    LocalCrustRemeltingSummary summary{};
    if (!std::isfinite(crustMeanTemperatureKelvin) || crustMeanTemperatureKelvin <= 0.0 ||
        !std::isfinite(subcycleDeltaSeconds) || subcycleDeltaSeconds <= 0.0) {
        return summary;
    }
    const double crustMeltFraction = secularThermal::computeMantleMeltFraction(crustMeanTemperatureKelvin);
    if (crustMeltFraction <= secularThermal::magmaOceanRheologicalLockupMeltFraction) {
        return summary;
    }
    const double totalCrustKilograms = newBasaltKilograms + newContinentalKilograms + newSedimentKilograms;
    if (totalCrustKilograms <= 0.0) {
        return summary;
    }

    constexpr double lockupMeltSpan = 1.0 - secularThermal::magmaOceanRheologicalLockupMeltFraction;
    const double excessMeltFraction = std::clamp(
        (crustMeltFraction - secularThermal::magmaOceanRheologicalLockupMeltFraction) / lockupMeltSpan, 0.0, 1.0);
    const double remeltExponent = (excessMeltFraction * subcycleDeltaSeconds) / moltenCrustAssimilationTimescaleSeconds;
    const double remeltFraction =
        (std::isinf(remeltExponent) || remeltExponent >= 40.0) ? 1.0 : -std::expm1(-remeltExponent);
    if (std::isnan(remeltExponent) || remeltFraction <= 0.0) {
        return summary;
    }

    summary.recycledBasaltKilograms = newBasaltKilograms * remeltFraction;
    summary.recycledContinentalKilograms = newContinentalKilograms * remeltFraction;
    summary.recycledSedimentKilograms = newSedimentKilograms * remeltFraction;
    const double totalRecycledKilograms =
        summary.recycledBasaltKilograms + summary.recycledContinentalKilograms + summary.recycledSedimentKilograms;
    newBasaltKilograms -= summary.recycledBasaltKilograms;
    newContinentalKilograms -= summary.recycledContinentalKilograms;
    newSedimentKilograms -= summary.recycledSedimentKilograms;
    crustAgeMassKilogramSeconds *= (1.0 - remeltFraction);
    availableMantleMassKilograms += totalRecycledKilograms;

    if (coupled) {
        const double returnedEnthalpyJoules = newCrustEnthalpyJoules * remeltFraction;
        const double returnedBasaltRadiogenic = newBasaltRadiogenicKilograms * remeltFraction;
        const double returnedContinentalRadiogenic = newContinentalRadiogenicKilograms * remeltFraction;
        const double returnedSedimentRadiogenic = newSedimentRadiogenicKilograms * remeltFraction;
        newCrustEnthalpyJoules -= returnedEnthalpyJoules;
        newBasaltRadiogenicKilograms -= returnedBasaltRadiogenic;
        newContinentalRadiogenicKilograms -= returnedContinentalRadiogenic;
        newSedimentRadiogenicKilograms -= returnedSedimentRadiogenic;
        newUpperMantleMassKilograms += totalRecycledKilograms;
        newUpperMantleEnthalpyJoules += returnedEnthalpyJoules;
        newUpperMantleRadiogenicKilograms +=
            returnedBasaltRadiogenic + returnedContinentalRadiogenic + returnedSedimentRadiogenic;
    }
    return summary;
}

// Dispatches local thermal remelting (phi_crust > 0.40) and Stefan surface quench solidification smoothly across the
// shared 100 m crust-cover scale (eliminating any 1e-6 kg/m^2 trace-film quench cliff while keeping thick molten lids
// >= 100 m strictly in remelting for that subcycle), and updates preQuenchCoverWeightOutput for plate-age telescoping.
[[nodiscard]] inline bool applyLocalCrustPhaseExchange(
    const secularThermal::SecularThermalCellState& thermal, bool hasPostTransportCrust,
    double postTransportCrustTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double cellAreaSquareMeters, double inverseAreaPerSquareMeter, double subcycleDeltaSeconds,
    double clampedElapsedEndSeconds, bool coupled, double& remainingUpperRadiogenicBudgetKilograms,
    double& availableMantleMassKilograms, double& newBasaltKilograms, double& newContinentalKilograms,
    double& clampedSedimentKilograms, double& crustAgeMassKilogramSeconds, double& newCrustEnthalpyJoules,
    double& newBasaltRadiogenicKilograms, double& newContinentalRadiogenicKilograms,
    double& newSedimentRadiogenicKilograms, double& newUpperMantleMassKilograms, double& newUpperMantleEnthalpyJoules,
    double& newUpperMantleRadiogenicKilograms, double& slabCoolingDeltaJoules, double& preQuenchCoverWeightOutput,
    CrustSubcycleRates& subcycleRates) noexcept {
    bool melted = false;
    const auto remeltBase = [&](double durationSeconds, int substepCount) noexcept {
        return applyBasalSuperLiquidusCrustRemelting(
            thermal, postTransportCrustTemperatureKelvin, surfaceGravityMetersPerSecondSquared, cellAreaSquareMeters,
            inverseAreaPerSquareMeter, durationSeconds, clampedElapsedEndSeconds, coupled, availableMantleMassKilograms,
            newBasaltKilograms, newContinentalKilograms, clampedSedimentKilograms, crustAgeMassKilogramSeconds,
            newCrustEnthalpyJoules, newBasaltRadiogenicKilograms, newUpperMantleMassKilograms,
            newUpperMantleEnthalpyJoules, newUpperMantleRadiogenicKilograms, slabCoolingDeltaJoules, subcycleRates,
            substepCount, &melted);
    };
    const auto coverWeight = [&]() noexcept {
        return computeCrustCoverWeight(newBasaltKilograms * inverseAreaPerSquareMeter,
                                       newContinentalKilograms * inverseAreaPerSquareMeter,
                                       clampedSedimentKilograms * inverseAreaPerSquareMeter);
    };
    const double preRemeltCoverWeight = coverWeight();
    const bool remeltingBulkCrust = hasPostTransportCrust && postTransportCrustTemperatureKelvin > 0.0 &&
                                    secularThermal::computeMantleMeltFraction(postTransportCrustTemperatureKelvin) >
                                        secularThermal::magmaOceanRheologicalLockupMeltFraction;
    if (remeltingBulkCrust) {
        const auto remelting = applyLocalCrustThermalRemelting(
            postTransportCrustTemperatureKelvin, subcycleDeltaSeconds, coupled, availableMantleMassKilograms,
            newBasaltKilograms, newContinentalKilograms, clampedSedimentKilograms, crustAgeMassKilogramSeconds,
            newCrustEnthalpyJoules, newBasaltRadiogenicKilograms, newContinentalRadiogenicKilograms,
            newSedimentRadiogenicKilograms, newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules,
            newUpperMantleRadiogenicKilograms);
        subcycleRates.basaltToMantleRecycledDeltaKilograms += remelting.recycledBasaltKilograms;
        subcycleRates.continentalToMantleRecycledDeltaKilograms += remelting.recycledContinentalKilograms;
        subcycleRates.sedimentToMantleRecycledDeltaKilograms += remelting.recycledSedimentKilograms;
        if (preRemeltCoverWeight >= 1.0) {
            preQuenchCoverWeightOutput = preRemeltCoverWeight;
            return remeltBase(subcycleDeltaSeconds, 4);
        }
    }
    preQuenchCoverWeightOutput = remeltingBulkCrust ? coverWeight() : preRemeltCoverWeight;
    if (thermal.mantleToCrustHeatFluxWattsPerSquareMeter <= 0.0 ||
        thermal.surfaceTemperatureKelvin >= secularThermal::mantleEffectiveSolidusTemperatureKelvin) {
        return remeltBase(subcycleDeltaSeconds, 4);
    }
    const double donorTemperatureKelvin = coupled ? secularThermal::invertMantleTemperatureFromEnthalpyKelvin(
                                                        newUpperMantleEnthalpyJoules / newUpperMantleMassKilograms, 1.0,
                                                        thermal.mantlePotentialTemperatureKelvin)
                                                  : thermal.mantlePotentialTemperatureKelvin;
    const double donorMeltFraction = secularThermal::computeMantleMeltFraction(donorTemperatureKelvin);
    if (donorMeltFraction <= 0.0) {
        return remeltBase(subcycleDeltaSeconds, 4);
    }

    // Center a Stefan exchange between each pair of basal Heun substeps (Strang 1968, docs/credits.md).
    // Both interfaces see the previous stage's mass and enthalpy. Only the complete interval advances the ages.
    double remainingMeltKilograms = computeQuenchDonorLimitKilograms(newUpperMantleMassKilograms, donorMeltFraction);
    for (int pairIndex = 0; pairIndex < 2; ++pairIndex) {
        if (!remeltBase(0.25 * subcycleDeltaSeconds, 1)) {
            return false;
        }
        const double crustKilograms = newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
        const double crustTemperatureKelvin =
            coupled ? computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(crustKilograms * inverseAreaPerSquareMeter,
                                                                           std::max(0.0, newCrustEnthalpyJoules) *
                                                                               inverseAreaPerSquareMeter,
                                                                           postTransportCrustTemperatureKelvin)
                    : postTransportCrustTemperatureKelvin;
        const double upperRadiogenicBeforeQuench = newUpperMantleRadiogenicKilograms;
        double availableKilograms =
            coupled ? std::min(availableMantleMassKilograms, remainingMeltKilograms) : availableMantleMassKilograms;
        const double quenchedBasaltKilograms = applyLocalSurfaceQuenchSolidificationWithCoverWeight(
            thermal, crustTemperatureKelvin, remeltingBulkCrust ? preRemeltCoverWeight : coverWeight(),
            surfaceGravityMetersPerSecondSquared, cellAreaSquareMeters, inverseAreaPerSquareMeter,
            0.5 * subcycleDeltaSeconds, coupled, availableKilograms, newBasaltKilograms, newContinentalKilograms,
            clampedSedimentKilograms, newCrustEnthalpyJoules, newBasaltRadiogenicKilograms, newUpperMantleMassKilograms,
            newUpperMantleEnthalpyJoules, newUpperMantleRadiogenicKilograms);
        // Both deterministic rates saw the same reservoirs and transferred
        // nothing. All remaining stages have identical inputs.
        if (!melted && quenchedBasaltKilograms == 0.0) {
            return true;
        }
        availableMantleMassKilograms -= quenchedBasaltKilograms;
        subcycleRates.mantleToBasaltDeltaKilograms += quenchedBasaltKilograms;
        if (coupled && quenchedBasaltKilograms > 0.0) {
            remainingMeltKilograms -= quenchedBasaltKilograms;
            remainingUpperRadiogenicBudgetKilograms =
                std::max(0.0, remainingUpperRadiogenicBudgetKilograms -
                                  std::max(0.0, upperRadiogenicBeforeQuench - newUpperMantleRadiogenicKilograms));
        }
        if (!remeltBase(0.25 * subcycleDeltaSeconds, 1)) {
            return false;
        }
    }
    return true;
}

// Preserve persistent plateThermalAgeSeconds across stationary subcycles (zero subcycle-count decay on < 100 m solid
// crust; cover weighting applies strictly once at lid consumers). Whenever cover weight changes (shrinkage via bulk
// remelting OR growth via fresh quench/hotspot), telescope by min(preCover, postCover) / max(preCover, postCover):
// exact 1.0 when unchanged or >= 100 m, semigroup-exact across subdivisions, and C^1-smooth to 0 without a 1e-6 cliff.
[[nodiscard]] inline double computeUpdatedPlateThermalAgeSeconds(double advectedPlateAgeSeconds, double basaltKilograms,
                                                                 double continentalKilograms, double sedimentKilograms,
                                                                 double cellAreaSquareMeters,
                                                                 double inverseAreaPerSquareMeter,
                                                                 double preCoverWeight,
                                                                 double& postCoverWeightOutput) noexcept {
    const double totalKilograms = basaltKilograms + continentalKilograms + sedimentKilograms;
    postCoverWeightOutput = computeCrustCoverWeight(basaltKilograms * inverseAreaPerSquareMeter,
                                                    continentalKilograms * inverseAreaPerSquareMeter,
                                                    sedimentKilograms * inverseAreaPerSquareMeter);
    if (totalKilograms <= 0.0 || postCoverWeightOutput <= 0.0) {
        return 0.0;
    }
    const double maximumCoverWeight = std::max(preCoverWeight, postCoverWeightOutput);
    const double minimumCoverWeight = std::min(preCoverWeight, postCoverWeightOutput);
    if (maximumCoverWeight <= 0.0 ||
        totalKilograms <= minimumCrustMassColumnKilogramsPerSquareMeter * cellAreaSquareMeters) {
        return advectedPlateAgeSeconds * std::clamp(postCoverWeightOutput, 0.0, 1.0);
    }
    return advectedPlateAgeSeconds * std::clamp(minimumCoverWeight / maximumCoverWeight, 0.0, 1.0);
}

} // namespace derivean::simulation::crustEvolution
