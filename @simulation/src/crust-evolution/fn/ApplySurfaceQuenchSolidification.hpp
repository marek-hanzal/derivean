#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateHotspotDecompressionOnset.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

// A subcycle may freeze at most the initial local melt, retaining the donor floor even across split exchanges.
[[nodiscard]] inline double computeQuenchDonorLimitKilograms(double mantleMassKilograms,
                                                             double donorMeltFraction) noexcept {
    return std::clamp(donorMeltFraction, 0.0, 0.5) * mantleMassKilograms;
}

// Local conductive Stefan quench solidification (Turcotte & Schubert 2014 Ch. 4 §4.18, Eqs. 4.138-4.141;
// Solomatov 2000): grows chilled solid basaltic crust strictly from local liquid mantle melt (donorMeltFraction > 0,
// vanishing continuously at phi_m -> 0+ and capped by local melt mass phi_m * M_upper) under subcooling below solidus
// (T_solidus - T_s) via DeRivean's closed-form quadratic relaxation d(H^2)/dt = 2 * D_stefan * (1 - H^2 / H_target^2).
// First- and second-law closure: newly frozen basalt receives strictly solid enthalpy c_p * T_quench (phi_crust = 0),
// leaving released latent + superheat (e_donor - e_solid) in the upper mantle capped strictly by actual upward
// mantle-to-crust interface heat flux q_mantle_to_crust * A * dt. Substrate coherence vanishes continuously at
// phi_crust -> 0.40-, meeting thermal remelting at 0.40+. Quench transfers unenriched 1x bulk mantle HPE composition
// (distinct from 3x-30x enriched partial-melt extraction subject to the 25% subcycle HPE cap); the 50% per-subcycle
// donor floor only guards synthetic thin upper-mantle columns against depletion.
[[nodiscard]] inline double applyLocalSurfaceQuenchSolidificationWithCoverWeight(
    const secularThermal::SecularThermalCellState& thermal, double existingCrustMeanTemperatureKelvin,
    double substrateCoverWeight, double surfaceGravityMetersPerSecondSquared, double cellAreaSquareMeters,
    double inverseAreaPerSquareMeter, double subcycleDeltaSeconds, bool coupled, double& availableMantleMassKilograms,
    double& newBasaltKilograms, double newContinentalKilograms, double clampedSedimentKilograms,
    double& newCrustEnthalpyJoules, double& newBasaltRadiogenicKilograms, double& newUpperMantleMassKilograms,
    double& newUpperMantleEnthalpyJoules, double& newUpperMantleRadiogenicKilograms) noexcept {
    if (!std::isfinite(subcycleDeltaSeconds) || subcycleDeltaSeconds <= 0.0 ||
        !std::isfinite(thermal.surfaceTemperatureKelvin) || !std::isfinite(thermal.mantlePotentialTemperatureKelvin) ||
        !std::isfinite(thermal.mantleMeltFraction) ||
        !std::isfinite(thermal.mantleToCrustHeatFluxWattsPerSquareMeter) ||
        thermal.mantleToCrustHeatFluxWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const double subcoolingKelvin =
        secularThermal::mantleEffectiveSolidusTemperatureKelvin - thermal.surfaceTemperatureKelvin;
    if (subcoolingKelvin <= 0.0) {
        return 0.0;
    }

    const double currentTotalThicknessMeters =
        ((newBasaltKilograms / oceanicBasaltDensityKilogramsPerCubicMeter) +
         (newContinentalKilograms / continentalFelsicDensityKilogramsPerCubicMeter) +
         (clampedSedimentKilograms / sedimentDensityKilogramsPerCubicMeter)) *
        inverseAreaPerSquareMeter;
    // The target cannot exceed this ceiling for any mantle temperature.
    if (currentTotalThicknessMeters >= modernMidOceanRidgeCrustThicknessMeters) {
        return 0.0;
    }

    double donorSpecificEnthalpyJoulesPerKilogram = 0.0;
    double donorSpecificRadiogenicRatio = 0.0;
    if (coupled) {
        if (!std::isfinite(newUpperMantleMassKilograms) || newUpperMantleMassKilograms <= 0.0 ||
            !std::isfinite(newUpperMantleEnthalpyJoules) || newUpperMantleEnthalpyJoules <= 0.0 ||
            !std::isfinite(newUpperMantleRadiogenicKilograms)) {
            return 0.0;
        }
        // Derive live donor specific enthalpy, phase, and HPE composition directly from post-transport upper mantle
        // reservoirs so cold return flows crossing below solidus cannot freeze basalt from stale pre-transport melt.
        donorSpecificEnthalpyJoulesPerKilogram = newUpperMantleEnthalpyJoules / newUpperMantleMassKilograms;
        donorSpecificRadiogenicRatio = std::max(0.0, newUpperMantleRadiogenicKilograms) / newUpperMantleMassKilograms;
    } else {
        donorSpecificEnthalpyJoulesPerKilogram = secularThermal::computeMantleColumnEnthalpyJoulesPerSquareMeter(
            thermal.mantlePotentialTemperatureKelvin, 1.0);
    }
    if (!std::isfinite(donorSpecificEnthalpyJoulesPerKilogram) || donorSpecificEnthalpyJoulesPerKilogram <= 0.0) {
        return 0.0;
    }
    const double donorTemperatureKelvin =
        coupled ? secularThermal::invertMantleTemperatureFromEnthalpyKelvin(donorSpecificEnthalpyJoulesPerKilogram, 1.0,
                                                                            thermal.mantlePotentialTemperatureKelvin)
                : thermal.mantlePotentialTemperatureKelvin;
    if (!std::isfinite(donorTemperatureKelvin) || donorTemperatureKelvin <= thermal.surfaceTemperatureKelvin) {
        return 0.0;
    }
    const double donorMeltFraction = secularThermal::computeMantleMeltFraction(donorTemperatureKelvin);
    if (donorMeltFraction <= 0.0) {
        return 0.0;
    }
    const double meltSupplyRateFraction =
        std::clamp(donorMeltFraction / secularThermal::magmaOceanRheologicalLockupMeltFraction, 0.0, 1.0);

    const double clampedCoverWeight = std::clamp(sanitizeNonNegativeFinite(substrateCoverWeight), 0.0, 1.0);
    double substrateSolidFraction = 1.0;
    if (clampedCoverWeight > 0.0 && std::isfinite(existingCrustMeanTemperatureKelvin) &&
        existingCrustMeanTemperatureKelvin > 0.0) {
        const double crustSolidFraction = secularThermal::computeSolidRheologicalFraction(
            secularThermal::computeMantleMeltFraction(existingCrustMeanTemperatureKelvin));
        substrateSolidFraction = std::lerp(1.0, crustSolidFraction, clampedCoverWeight);
        if (substrateSolidFraction <= 0.0) {
            return 0.0;
        }
    }

    const double bareMantleHeatFlux = secularThermal::computeMantleGeothermalHeatFluxWattsPerSquareMeter(
        donorTemperatureKelvin, thermal.surfaceTemperatureKelvin, donorMeltFraction,
        surfaceGravityMetersPerSecondSquared);
    if (!std::isfinite(bareMantleHeatFlux) || bareMantleHeatFlux <= 0.0) {
        return 0.0;
    }

    const double conductiveSolidSkinMeters =
        (oceanicBasaltThermalConductivityWattsPerMeterKelvin * subcoolingKelvin) / bareMantleHeatFlux;
    const double meltFractionationCeilingMeters = std::min(
        modernMidOceanRidgeCrustThicknessMeters, computeRidgeDecompressionCrustThicknessMeters(donorTemperatureKelvin));
    const double targetQuenchThicknessMeters = std::min(conductiveSolidSkinMeters, meltFractionationCeilingMeters);
    if (!std::isfinite(targetQuenchThicknessMeters) || targetQuenchThicknessMeters <= 0.0) {
        return 0.0;
    }

    if (targetQuenchThicknessMeters <= currentTotalThicknessMeters) {
        return 0.0;
    }

    const double quenchSolidusCeilingKelvin =
        std::min(donorTemperatureKelvin, secularThermal::mantleEffectiveSolidusTemperatureKelvin);
    const double meanQuenchedCrustTemperatureKelvin =
        std::max(secularThermal::minimumPhysicalTemperatureKelvin,
                 0.5 * (quenchSolidusCeilingKelvin + thermal.surfaceTemperatureKelvin));
    const double solidCrustSpecificEnthalpyJoulesPerKilogram =
        secularThermal::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * meanQuenchedCrustTemperatureKelvin;
    const double solidificationEnthalpyReleaseJoulesPerKilogram =
        donorSpecificEnthalpyJoulesPerKilogram - solidCrustSpecificEnthalpyJoulesPerKilogram;
    if (!std::isfinite(solidificationEnthalpyReleaseJoulesPerKilogram) ||
        solidificationEnthalpyReleaseJoulesPerKilogram <= 0.0) {
        return 0.0;
    }

    const double stefanDiffusivitySquareMetersPerSecond =
        substrateSolidFraction * meltSupplyRateFraction *
        (oceanicBasaltThermalConductivityWattsPerMeterKelvin * subcoolingKelvin) /
        (oceanicBasaltDensityKilogramsPerCubicMeter * solidificationEnthalpyReleaseJoulesPerKilogram);
    const double currentThicknessSquared = currentTotalThicknessMeters * currentTotalThicknessMeters;
    const double targetThicknessSquared = targetQuenchThicknessMeters * targetQuenchThicknessMeters;
    const double relaxationExponent =
        (2.0 * stefanDiffusivitySquareMetersPerSecond * subcycleDeltaSeconds) / targetThicknessSquared;
    if (std::isnan(relaxationExponent) || relaxationExponent <= 0.0) {
        return 0.0;
    }
    const double growthFraction =
        (std::isinf(relaxationExponent) || relaxationExponent >= 40.0) ? 1.0 : -std::expm1(-relaxationExponent);
    const double nextThicknessMeters =
        std::sqrt(currentThicknessSquared + (targetThicknessSquared - currentThicknessSquared) * growthFraction);
    const double addedThicknessMeters = std::max(0.0, nextThicknessMeters - currentTotalThicknessMeters);
    if (addedThicknessMeters <= 0.0) {
        return 0.0;
    }

    const double stefanRequestedMassKilograms =
        oceanicBasaltDensityKilogramsPerCubicMeter * addedThicknessMeters * cellAreaSquareMeters;
    const double extractedInterfaceEnergyJoules =
        thermal.mantleToCrustHeatFluxWattsPerSquareMeter * cellAreaSquareMeters * subcycleDeltaSeconds;
    const double energyBudgetMassKilograms =
        std::isinf(extractedInterfaceEnergyJoules)
            ? stefanRequestedMassKilograms
            : (extractedInterfaceEnergyJoules / solidificationEnthalpyReleaseJoulesPerKilogram);
    const double localMeltMassLimitKilograms =
        coupled ? computeQuenchDonorLimitKilograms(newUpperMantleMassKilograms, donorMeltFraction)
                : availableMantleMassKilograms;
    const double quenchedMassKilograms =
        std::min({std::max(0.0, availableMantleMassKilograms), localMeltMassLimitKilograms,
                  std::max(0.0, stefanRequestedMassKilograms), std::max(0.0, energyBudgetMassKilograms)});
    if (quenchedMassKilograms <= 0.0) {
        return 0.0;
    }

    newBasaltKilograms += quenchedMassKilograms;
    availableMantleMassKilograms -= quenchedMassKilograms;
    if (coupled) {
        // Product basalt carries solid enthalpy c_p * T_quench; released latent + superheat stays in the upper mantle
        // and is strictly <= extractedInterfaceEnergyJoules so 5-reservoir energy closes without overheating mantle.
        const double quenchedCrustEnthalpyJoules = quenchedMassKilograms * solidCrustSpecificEnthalpyJoulesPerKilogram;
        const double requestedRadiogenicKilograms = quenchedMassKilograms * donorSpecificRadiogenicRatio;
        const double quenchedRadiogenicKilograms =
            std::min(std::max(0.0, newUpperMantleRadiogenicKilograms), std::max(0.0, requestedRadiogenicKilograms));
        newUpperMantleMassKilograms -= quenchedMassKilograms;
        newUpperMantleEnthalpyJoules -= quenchedCrustEnthalpyJoules;
        newUpperMantleRadiogenicKilograms -= quenchedRadiogenicKilograms;
        newCrustEnthalpyJoules += quenchedCrustEnthalpyJoules;
        newBasaltRadiogenicKilograms += quenchedRadiogenicKilograms;
    }
    return quenchedMassKilograms;
}

[[nodiscard]] inline double applyLocalSurfaceQuenchSolidification(
    const secularThermal::SecularThermalCellState& thermal, double existingCrustMeanTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double cellAreaSquareMeters, double inverseAreaPerSquareMeter,
    double subcycleDeltaSeconds, bool coupled, double& availableMantleMassKilograms, double& newBasaltKilograms,
    double newContinentalKilograms, double clampedSedimentKilograms, double& newCrustEnthalpyJoules,
    double& newBasaltRadiogenicKilograms, double& newUpperMantleMassKilograms, double& newUpperMantleEnthalpyJoules,
    double& newUpperMantleRadiogenicKilograms) noexcept {
    const double currentCoverWeight = computeCrustCoverWeight(newBasaltKilograms * inverseAreaPerSquareMeter,
                                                              newContinentalKilograms * inverseAreaPerSquareMeter,
                                                              clampedSedimentKilograms * inverseAreaPerSquareMeter);
    return applyLocalSurfaceQuenchSolidificationWithCoverWeight(
        thermal, existingCrustMeanTemperatureKelvin, currentCoverWeight, surfaceGravityMetersPerSecondSquared,
        cellAreaSquareMeters, inverseAreaPerSquareMeter, subcycleDeltaSeconds, coupled, availableMantleMassKilograms,
        newBasaltKilograms, newContinentalKilograms, clampedSedimentKilograms, newCrustEnthalpyJoules,
        newBasaltRadiogenicKilograms, newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules,
        newUpperMantleRadiogenicKilograms);
}

} // namespace derivean::simulation::crustEvolution
