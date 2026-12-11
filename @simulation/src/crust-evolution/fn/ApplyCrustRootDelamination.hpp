#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/ApplyPressureGatedDelamination.hpp"
#include "crust-evolution/fn/EvaluateCrustRootAnatexis.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/schema/CrustSubcycleRates.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

// Partition solid buried mafic roots (> 1.0 GPa) into intracrustal anatectic felsic melt plus dense depleted eclogite
// restite returning to the upper mantle (Kay & Kay 1993; Lee & Anderson 2015; Shaw 1970). Integrates supersolidus
// pressure-liquidus feedback cleanly across 8 internal substeps (exact 1-step semigroup subsolidus).
inline double applyMaficRootAnatecticFelsicExtraction(
    double targetBasaltMassKilograms, double totalColumnMassKilograms, double cellAreaSquareMeters,
    double inverseCellAreaPerSquareMeter, double surfaceGravityMetersPerSecondSquared,
    double maficRootTemperatureKelvin, double subcycleDeltaSeconds, bool thermalCoupled,
    double upperSpecificEnthalpyJoulesPerKilogram, double& availableMantleMassKilograms,
    double& continentalMassKilograms, double& crustEnthalpyJoules, double& basaltRadiogenicMassKilograms,
    double& continentalRadiogenicMassKilograms, double& upperMantleMassKilograms, double& upperMantleEnthalpyJoules,
    double& upperMantleRadiogenicMassKilograms, double& slabCoolingDeltaJoules,
    double& anatecticFelsicAddedKilogramsOutput, double solidRheologicalFraction,
    int internalSubstepCount = 8) noexcept {
    anatecticFelsicAddedKilogramsOutput = 0.0;
    if (!std::isfinite(maficRootTemperatureKelvin) || maficRootTemperatureKelvin < 0.0 ||
        !areDelaminationColumnInputsValid(targetBasaltMassKilograms, totalColumnMassKilograms, totalColumnMassKilograms,
                                          cellAreaSquareMeters, inverseCellAreaPerSquareMeter,
                                          surfaceGravityMetersPerSecondSquared, subcycleDeltaSeconds,
                                          solidRheologicalFraction)) {
        return 0.0;
    }
    const double pressureScale = inverseCellAreaPerSquareMeter * surfaceGravityMetersPerSecondSquared;
    const double clampedCrustSolid = std::clamp(solidRheologicalFraction, 0.0, 1.0);
    const double initialPressure = totalColumnMassKilograms * pressureScale;
    if (!std::isfinite(initialPressure) || initialPressure <= arclogiteTransitionPressurePascals) {
        return 0.0;
    }
    const int substepCount = (maficRootTemperatureKelvin > maficRootDryAnatexisSolidusAtOneGigapascalKelvin)
                                 ? std::max(1, internalSubstepCount)
                                 : 1;
    const double substepSeconds = subcycleDeltaSeconds / static_cast<double>(substepCount);
    double remainingBasalt = targetBasaltMassKilograms;
    double currentTotal = totalColumnMassKilograms;
    double totalRemovedMafic = 0.0;
    for (int substepIndex = 0; substepIndex < substepCount; ++substepIndex) {
        const double basePressurePascals = currentTotal * pressureScale;
        if (remainingBasalt <= 0.0 || basePressurePascals <= arclogiteTransitionPressurePascals) {
            break;
        }
        const double excessPressurePascals = basePressurePascals - arclogiteTransitionPressurePascals;
        const double excessColumnMassKilograms =
            (excessPressurePascals / surfaceGravityMetersPerSecondSquared) * cellAreaSquareMeters;
        const double removableMassKilograms = std::min(remainingBasalt, excessColumnMassKilograms);
        double anatecticFelsicFraction = 0.0;
        const double removedMaficKilograms = computeSubstepMaficRootRemovedMassKilograms(
            basePressurePascals, excessPressurePascals, removableMassKilograms, removableMassKilograms * pressureScale,
            inverseCellAreaPerSquareMeter, surfaceGravityMetersPerSecondSquared, maficRootTemperatureKelvin,
            substepSeconds, clampedCrustSolid, anatecticFelsicFraction);
        if (removedMaficKilograms <= 0.0) {
            break;
        }
        const double anatecticFelsicKilograms = removedMaficKilograms * anatecticFelsicFraction;
        const double restiteToMantleKilograms = removedMaficKilograms - anatecticFelsicKilograms;
        continentalMassKilograms += anatecticFelsicKilograms;
        availableMantleMassKilograms += restiteToMantleKilograms;
        anatecticFelsicAddedKilogramsOutput += anatecticFelsicKilograms;
        if (thermalCoupled) {
            const double restiteEnthalpyJoules =
                std::max(0.0, crustEnthalpyJoules) * (restiteToMantleKilograms / currentTotal);
            const bool entireLayerFounders = (remainingBasalt - removedMaficKilograms) <=
                                             minimumCrustMassColumnKilogramsPerSquareMeter * cellAreaSquareMeters;
            const double availableBasaltRadiogenic = std::max(0.0, basaltRadiogenicMassKilograms);
            const double donorRadiogenicMassKilograms =
                entireLayerFounders ? availableBasaltRadiogenic
                                    : (availableBasaltRadiogenic * (removedMaficKilograms / remainingBasalt));
            const double felsicRadiogenicFraction =
                anatecticFelsicFraction > 0.0
                    ? -std::expm1(subductionArcFelsicRadiogenicEnrichmentFactor * std::log1p(-anatecticFelsicFraction))
                    : 0.0;
            const double anatecticRadiogenicMassKilograms =
                std::clamp(donorRadiogenicMassKilograms * felsicRadiogenicFraction, 0.0, donorRadiogenicMassKilograms);
            const double restiteRadiogenicMassKilograms =
                donorRadiogenicMassKilograms - anatecticRadiogenicMassKilograms;
            basaltRadiogenicMassKilograms -= donorRadiogenicMassKilograms;
            continentalRadiogenicMassKilograms += anatecticRadiogenicMassKilograms;
            crustEnthalpyJoules -= restiteEnthalpyJoules;
            upperMantleMassKilograms += restiteToMantleKilograms;
            upperMantleEnthalpyJoules += restiteEnthalpyJoules;
            upperMantleRadiogenicMassKilograms += restiteRadiogenicMassKilograms;
            slabCoolingDeltaJoules +=
                restiteEnthalpyJoules - restiteToMantleKilograms * upperSpecificEnthalpyJoulesPerKilogram;
        }
        remainingBasalt -= removedMaficKilograms;
        currentTotal -= restiteToMantleKilograms;
        totalRemovedMafic += removedMaficKilograms;
    }
    return totalRemovedMafic;
}

// Coupled symmetric Strang-split integration (8 substeps) of solid mafic arclogite delamination + dry anatexis (> 1.0
// GPa) and deep felsic root delamination (> 1.6 GPa) using live post-phase, post-hotspot temperatures and strict
// coupled reservoir validation (returns false on NaN or non-positive coupled upper-mantle reservoirs).
[[nodiscard]] inline bool applyLocalCrustRootDelaminationAndAnatexis(
    const secularThermal::SecularThermalCellState& thermal, double postTransportCrustTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, double cellAreaSquareMeters, double inverseAreaPerSquareMeter,
    double subcycleDeltaSeconds, double clampedElapsedEndSeconds, bool coupled,
    double preTransportUpperSpecificEnthalpyJoulesPerKilogram, double& availableMantleMassKilograms,
    double& newBasaltKilograms, double& newContinentalKilograms, double clampedSedimentKilograms, double& newAgeMass,
    double& newCrustEnthalpyJoules, double& newBasaltRadiogenicKilograms, double& newContinentalRadiogenicKilograms,
    double& newUpperMantleMassKilograms, double& newUpperMantleEnthalpyJoules,
    double& newUpperMantleRadiogenicKilograms, double& slabCoolingDeltaJoules,
    double& preDelaminationCrustTemperatureKelvinOutput, CrustSubcycleRates& subcycleRates) noexcept {
    preDelaminationCrustTemperatureKelvinOutput = postTransportCrustTemperatureKelvin;
    if (!areLocalRootThermalAndMantleInputsValid(thermal, surfaceGravityMetersPerSecondSquared, subcycleDeltaSeconds,
                                                 coupled, newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules,
                                                 newUpperMantleRadiogenicKilograms)) {
        return false;
    }
    if (surfaceGravityMetersPerSecondSquared == 0.0) {
        return true;
    }
    const double preDelaminationTotalKilograms =
        newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
    const double pressureScale = inverseAreaPerSquareMeter * surfaceGravityMetersPerSecondSquared;
    const bool maficRootActive = (preDelaminationTotalKilograms * pressureScale) > arclogiteTransitionPressurePascals &&
                                 newBasaltKilograms > 0.0;
    const bool deepFelsicActive = ((newContinentalKilograms + clampedSedimentKilograms) * pressureScale) >
                                      deepLowerCrustDelaminationPressurePascals &&
                                  newContinentalKilograms > 0.0;
    if (!maficRootActive && !deepFelsicActive) {
        return true;
    }
    if (coupled) {
        preDelaminationCrustTemperatureKelvinOutput = computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(
            preDelaminationTotalKilograms * inverseAreaPerSquareMeter,
            std::max(0.0, newCrustEnthalpyJoules) * inverseAreaPerSquareMeter, postTransportCrustTemperatureKelvin);
    }
    if (!std::isfinite(preDelaminationCrustTemperatureKelvinOutput) ||
        preDelaminationCrustTemperatureKelvinOutput < 0.0) {
        return false;
    }
    const double crustSolidRheologicalFraction =
        preDelaminationCrustTemperatureKelvinOutput > 0.0
            ? secularThermal::computeSolidRheologicalFraction(
                  secularThermal::computeMantleMeltFraction(preDelaminationCrustTemperatureKelvinOutput))
            : 1.0;
    if (crustSolidRheologicalFraction <= 0.0) {
        return true;
    }
    const double currentAgeForDelamination =
        preDelaminationTotalKilograms > 0.0
            ? std::clamp(newAgeMass / preDelaminationTotalKilograms, 0.0, clampedElapsedEndSeconds)
            : 0.0;
    double initialMohoKelvin = 0.0;
    bool maficRootSupersolidus = false;
    if (maficRootActive) {
        initialMohoKelvin = evaluateLiveColumnMohoTemperatureKelvin(
            thermal, preDelaminationCrustTemperatureKelvinOutput, surfaceGravityMetersPerSecondSquared,
            inverseAreaPerSquareMeter, coupled, newBasaltKilograms, newContinentalKilograms, clampedSedimentKilograms,
            newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules);
        if (!std::isfinite(initialMohoKelvin)) {
            return false;
        }
        maficRootSupersolidus = initialMohoKelvin > maficRootDryAnatexisSolidusAtOneGigapascalKelvin;
    }
    // Single-layer subsolidus columns are semigroup-exact in 1 Bernoulli step; supersolidus or simultaneously active
    // mafic + deep-felsic columns use 4-substep symmetric Strang splitting with midpoint Moho temperature evaluation.
    const int coupledSubstepCount = (maficRootActive && (deepFelsicActive || maficRootSupersolidus)) ? 4 : 1;
    const double substepSeconds = subcycleDeltaSeconds / static_cast<double>(coupledSubstepCount);
    const auto applyDeepFelsicSlice = [&](double sliceSeconds, double liveUpperSpecific) noexcept {
        const double delaminatedDeep = applyPressureGatedDelamination(
            newContinentalKilograms, newContinentalKilograms + clampedSedimentKilograms,
            newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms, cellAreaSquareMeters,
            inverseAreaPerSquareMeter, surfaceGravityMetersPerSecondSquared, deepLowerCrustDelaminationPressurePascals,
            deepLowerCrustExcessPressureScalePascals, deepLowerCrustDelaminationTimescaleSeconds, sliceSeconds,
            deepLowerCrustDelaminationRadiogenicRetentionFraction, coupled, liveUpperSpecific, newCrustEnthalpyJoules,
            newContinentalRadiogenicKilograms, newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules,
            newUpperMantleRadiogenicKilograms, slabCoolingDeltaJoules, crustSolidRheologicalFraction);
        newContinentalKilograms -= delaminatedDeep;
        newAgeMass -= delaminatedDeep * currentAgeForDelamination;
        subcycleRates.continentalToMantleRecycledDeltaKilograms += delaminatedDeep;
        availableMantleMassKilograms += delaminatedDeep;
    };
    for (int substepIndex = 0; substepIndex < coupledSubstepCount; ++substepIndex) {
        const double liveUpperSpecific = coupled ? (newUpperMantleEnthalpyJoules / newUpperMantleMassKilograms)
                                                 : preTransportUpperSpecificEnthalpyJoulesPerKilogram;
        if (deepFelsicActive) {
            applyDeepFelsicSlice(maficRootActive ? (0.5 * substepSeconds) : substepSeconds, liveUpperSpecific);
        }
        if (maficRootActive && newBasaltKilograms > 0.0) {
            const double liveTotal = newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms;
            const double liveUpperAfterDeep = coupled ? (newUpperMantleEnthalpyJoules / newUpperMantleMassKilograms)
                                                      : preTransportUpperSpecificEnthalpyJoulesPerKilogram;
            double effectiveMohoKelvin =
                (substepIndex == 0 && !deepFelsicActive)
                    ? initialMohoKelvin
                    : evaluateLiveColumnMohoTemperatureKelvin(
                          thermal, preDelaminationCrustTemperatureKelvinOutput, surfaceGravityMetersPerSecondSquared,
                          inverseAreaPerSquareMeter, coupled, newBasaltKilograms, newContinentalKilograms,
                          clampedSedimentKilograms, newUpperMantleMassKilograms, newUpperMantleEnthalpyJoules);
            if (!std::isfinite(effectiveMohoKelvin)) {
                return false;
            }
            if (coupledSubstepCount > 1) {
                effectiveMohoKelvin = predictMidpointMaficRootMohoTemperatureKelvin(
                    thermal, preDelaminationCrustTemperatureKelvinOutput, surfaceGravityMetersPerSecondSquared,
                    cellAreaSquareMeters, inverseAreaPerSquareMeter, coupled, effectiveMohoKelvin, substepSeconds,
                    crustSolidRheologicalFraction, newBasaltKilograms, newContinentalKilograms,
                    clampedSedimentKilograms, newCrustEnthalpyJoules, newUpperMantleMassKilograms,
                    newUpperMantleEnthalpyJoules);
                if (!std::isfinite(effectiveMohoKelvin)) {
                    return false;
                }
            }
            double anatecticFelsicAddedKilograms = 0.0;
            const double delaminatedMafic = applyMaficRootAnatecticFelsicExtraction(
                newBasaltKilograms, liveTotal, cellAreaSquareMeters, inverseAreaPerSquareMeter,
                surfaceGravityMetersPerSecondSquared, effectiveMohoKelvin, substepSeconds, coupled, liveUpperAfterDeep,
                availableMantleMassKilograms, newContinentalKilograms, newCrustEnthalpyJoules,
                newBasaltRadiogenicKilograms, newContinentalRadiogenicKilograms, newUpperMantleMassKilograms,
                newUpperMantleEnthalpyJoules, newUpperMantleRadiogenicKilograms, slabCoolingDeltaJoules,
                anatecticFelsicAddedKilograms, crustSolidRheologicalFraction, 1);
            const double restiteToMantle = delaminatedMafic - anatecticFelsicAddedKilograms;
            newBasaltKilograms -= delaminatedMafic;
            newAgeMass -= restiteToMantle * currentAgeForDelamination;
            subcycleRates.basaltToMantleRecycledDeltaKilograms += restiteToMantle;
        }
        if (deepFelsicActive && maficRootActive) {
            const double liveUpperAfterMafic = coupled ? (newUpperMantleEnthalpyJoules / newUpperMantleMassKilograms)
                                                       : preTransportUpperSpecificEnthalpyJoulesPerKilogram;
            applyDeepFelsicSlice(0.5 * substepSeconds, liveUpperAfterMafic);
        }
    }
    return true;
}

} // namespace derivean::simulation::crustEvolution
