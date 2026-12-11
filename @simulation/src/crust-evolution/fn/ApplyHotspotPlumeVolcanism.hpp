#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustStratigraphy.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/fn/EvaluateHotspotDecompressionOnset.hpp"
#include "crust-evolution/schema/CrustCellState.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::crustEvolution {

// Local intraplate / mantle-plume decompression volcanism (McKenzie & Bickle 1988; White & McKenzie 1995;
// Hirschmann 2000; Crisp 1984; Shaw 1970): driven by local upwelling velocity (zero at g = 0 in mantle convection;
// direct g = 0 calls represent P_lid = 0), compacted lid-base onset T_onset(P_lid) (EvaluateCrustStratigraphy),
// 8-substep harmonic-mean implicit lid-pressure integration (strictly monotone, equilibrium-bounded, zero saturation
// cliffs), single-consumer crust-cover weighting of plateThermalAgeSeconds, identical coupled/uncoupled bare-mantle lid
// geometry, mutually representable binary64 donor+receiver mass realization with cancellation-free small-transfer
// enthalpy, and exact Shaw (1970) Rayleigh HPE fractional depletion (which supersedes the legacy 25% per-subcycle HPE
// budget cap for hotspots while still decrementing that budget for downstream processes; full unification in #401).
[[nodiscard]] inline double applyHotspotPlumeVolcanism(
    const secularThermal::SecularThermalCellState& thermal, double postTransportCrustTemperatureKelvin,
    double postPhasePlateThermalAgeSeconds, double surfaceGravityMetersPerSecondSquared, double cellAreaSquareMeters,
    double inverseAreaPerSquareMeter, double subcycleDeltaSeconds, bool coupled,
    double& remainingUpperRadiogenicBudgetKilograms, double& availableMantleMassKilograms, double& newBasaltKilograms,
    double newContinentalKilograms, double clampedSedimentKilograms, double& newCrustEnthalpyJoules,
    double& newBasaltRadiogenicKilograms, double& newUpperMantleMassKilograms, double& newUpperMantleEnthalpyJoules,
    double& newUpperMantleRadiogenicKilograms) noexcept {
    if (!std::isfinite(thermal.mantleUpwellingVelocityMetersPerSecond) ||
        thermal.mantleUpwellingVelocityMetersPerSecond <= 0.0 || !std::isfinite(subcycleDeltaSeconds) ||
        subcycleDeltaSeconds <= 0.0 || !std::isfinite(surfaceGravityMetersPerSecondSquared) ||
        surfaceGravityMetersPerSecondSquared < 0.0 || !std::isfinite(cellAreaSquareMeters) ||
        cellAreaSquareMeters <= 0.0 || !std::isfinite(inverseAreaPerSquareMeter) || inverseAreaPerSquareMeter <= 0.0) {
        return 0.0;
    }

    double donorSpecificEnthalpyJoulesPerKilogram = 0.0;
    double donorTemperatureKelvin = thermal.mantlePotentialTemperatureKelvin;
    const double postPhaseCrustMassPerSquareMeter =
        std::max(0.0, newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms) *
        inverseAreaPerSquareMeter;
    double postPhaseCrustTemperatureKelvin = postTransportCrustTemperatureKelvin;
    if (coupled) {
        if (!std::isfinite(newUpperMantleMassKilograms) || newUpperMantleMassKilograms <= 0.0 ||
            !std::isfinite(newUpperMantleEnthalpyJoules) || newUpperMantleEnthalpyJoules <= 0.0 ||
            !std::isfinite(newUpperMantleRadiogenicKilograms)) {
            return 0.0;
        }
        donorSpecificEnthalpyJoulesPerKilogram = newUpperMantleEnthalpyJoules / newUpperMantleMassKilograms;
        donorTemperatureKelvin = secularThermal::invertMantleTemperatureFromEnthalpyKelvin(
            donorSpecificEnthalpyJoulesPerKilogram, 1.0, thermal.mantlePotentialTemperatureKelvin);
        postPhaseCrustTemperatureKelvin = computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(
            postPhaseCrustMassPerSquareMeter, std::max(0.0, newCrustEnthalpyJoules) * inverseAreaPerSquareMeter,
            postTransportCrustTemperatureKelvin);
    }
    if (!std::isfinite(donorTemperatureKelvin) || !std::isfinite(thermal.surfaceTemperatureKelvin) ||
        donorTemperatureKelvin <= decompressionMeltOnsetPotentialTemperatureKelvin) {
        return 0.0;
    }
    const double donorMeltFraction = secularThermal::computeMantleMeltFraction(donorTemperatureKelvin);
    const double donorSolidFraction = secularThermal::computeSolidRheologicalFraction(donorMeltFraction);
    if (donorSolidFraction <= 0.0) {
        return 0.0;
    }

    // Evaluate bare-mantle thermal lid identically in coupled and uncoupled modes for exact young-plate parity.
    const double bareMantleFlux = secularThermal::computeMantleGeothermalHeatFluxWattsPerSquareMeter(
        donorTemperatureKelvin, thermal.surfaceTemperatureKelvin, donorMeltFraction,
        surfaceGravityMetersPerSecondSquared);
    const double bareMantleLithosphereMeters = secularThermal::computeThermalLithosphereThicknessMeters(
        donorTemperatureKelvin, thermal.surfaceTemperatureKelvin, bareMantleFlux, surfaceGravityMetersPerSecondSquared);
    const double surfaceSolidFraction = secularThermal::computeSolidRheologicalFraction(
        secularThermal::computeMantleMeltFraction(thermal.surfaceTemperatureKelvin));
    const double continentalMassPerSquareMeter = std::max(0.0, newContinentalKilograms) * inverseAreaPerSquareMeter;
    const double sedimentMassPerSquareMeter = std::max(0.0, clampedSedimentKilograms) * inverseAreaPerSquareMeter;
    const double safePlateThermalAgeSeconds = sanitizeNonNegativeFinite(postPhasePlateThermalAgeSeconds);
    constexpr double thermalDriveScaleKelvin =
        modernMidOceanRidgePotentialTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin;
    const double baseFluxCoefficientKilogramsPerSecond =
        oceanicBasaltDensityKilogramsPerCubicMeter * hotspotVolcanicMeltExtractionEfficiency *
        thermal.mantleUpwellingVelocityMetersPerSecond * donorSolidFraction * cellAreaSquareMeters /
        thermalDriveScaleKelvin;

    const auto evaluatePlumeMassFluxKilogramsPerSecond = [&](double candidateBasaltKilograms,
                                                             double candidateCrustTemperatureKelvin) noexcept {
        const double basaltMassPerSquareMeter = std::max(0.0, candidateBasaltKilograms) * inverseAreaPerSquareMeter;
        const double crustCoverWeight = computeCrustCoverWeight(basaltMassPerSquareMeter, continentalMassPerSquareMeter,
                                                                sedimentMassPerSquareMeter);
        CrustCellState livePostPhaseCell{};
        livePostPhaseCell.oceanicBasaltMassPerSquareMeter = basaltMassPerSquareMeter;
        livePostPhaseCell.continentalFelsicMassPerSquareMeter = continentalMassPerSquareMeter;
        livePostPhaseCell.sedimentMassPerSquareMeter = sedimentMassPerSquareMeter;
        livePostPhaseCell.plateThermalAgeSeconds = crustCoverWeight * safePlateThermalAgeSeconds;
        const CrustColumnStratigraphy stratigraphy =
            evaluateCrustColumnStratigraphy(livePostPhaseCell, donorTemperatureKelvin, thermal.surfaceTemperatureKelvin,
                                            bareMantleLithosphereMeters, surfaceGravityMetersPerSecondSquared);
        const double crustSolidFraction =
            (std::isfinite(candidateCrustTemperatureKelvin) && candidateCrustTemperatureKelvin > 0.0)
                ? secularThermal::computeSolidRheologicalFraction(
                      secularThermal::computeMantleMeltFraction(candidateCrustTemperatureKelvin))
                : surfaceSolidFraction;
        const double substrateSolidFraction = std::lerp(surfaceSolidFraction, crustSolidFraction, crustCoverWeight);
        if (substrateSolidFraction <= 0.0) {
            return 0.0;
        }
        const double effectiveLidThicknessMeters =
            std::min(secularThermal::maximumThermalLithosphereThicknessMeters,
                     std::max({bareMantleLithosphereMeters, stratigraphy.totalLithosphereThicknessMeters,
                               stratigraphy.effectiveCrustThicknessMeters}));
        const double subCrustMantleLidMeters =
            std::max(0.0, effectiveLidThicknessMeters - stratigraphy.effectiveCrustThicknessMeters);
        const double lidBasePressurePascals =
            (stratigraphy.totalCrustMassPerSquareMeter +
             tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter * subCrustMantleLidMeters) *
            surfaceGravityMetersPerSecondSquared;
        const double superSolidusExcessKelvin =
            donorTemperatureKelvin -
            computeLidBaseDecompressionMeltOnsetPotentialTemperatureKelvin(lidBasePressurePascals);
        if (!std::isfinite(superSolidusExcessKelvin) || superSolidusExcessKelvin <= 0.0) {
            return 0.0;
        }
        const double massFluxKilogramsPerSecond =
            baseFluxCoefficientKilogramsPerSecond * superSolidusExcessKelvin * substrateSolidFraction;
        return (std::isfinite(massFluxKilogramsPerSecond) && massFluxKilogramsPerSecond > 0.0)
                   ? massFluxKilogramsPerSecond
                   : 0.0;
    };

    const double startFluxKilogramsPerSecond =
        evaluatePlumeMassFluxKilogramsPerSecond(newBasaltKilograms, postPhaseCrustTemperatureKelvin);
    if (startFluxKilogramsPerSecond <= 0.0) {
        return 0.0;
    }
    const double upperMantleRemainderFloorKilograms =
        coupled ? std::max(minimumCrustMassColumnKilogramsPerSquareMeter * cellAreaSquareMeters,
                           4.0 * std::numeric_limits<double>::epsilon() * newUpperMantleMassKilograms)
                : 0.0;
    const double localDonorAvailableKilograms =
        coupled ? std::max(0.0, newUpperMantleMassKilograms - upperMantleRemainderFloorKilograms)
                : availableMantleMassKilograms;
    const double maximumExtractableKilograms =
        std::min(std::max(0.0, availableMantleMassKilograms), localDonorAvailableKilograms);
    if (maximumExtractableKilograms <= 0.0) {
        return 0.0;
    }

    // Smooth harmonic-mean implicit integration updating compacted P_lid and crust temperature continuously across the
    // subcycle without RK2/bisection saturation cliffs or overshoot past the first self-limiting equilibrium.
    const auto temperatureAfterAddition = [&](double addedMassKilograms) noexcept {
        if (!coupled) {
            return postPhaseCrustTemperatureKelvin;
        }
        const double totalMassPerSquareMeter =
            (newBasaltKilograms + addedMassKilograms + newContinentalKilograms + clampedSedimentKilograms) *
            inverseAreaPerSquareMeter;
        const double totalEnthalpyPerSquareMeter =
            (std::max(0.0, newCrustEnthalpyJoules) + addedMassKilograms * donorSpecificEnthalpyJoulesPerKilogram) *
            inverseAreaPerSquareMeter;
        return computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(
            totalMassPerSquareMeter, totalEnthalpyPerSquareMeter, postPhaseCrustTemperatureKelvin);
    };
    const double currentNominalThicknessMeters =
        (std::max(0.0, newBasaltKilograms) * inverseAreaPerSquareMeter / oceanicBasaltDensityKilogramsPerCubicMeter) +
        (continentalMassPerSquareMeter / continentalFelsicDensityKilogramsPerCubicMeter) +
        (sedimentMassPerSquareMeter / sedimentDensityKilogramsPerCubicMeter);
    const double coverTransitionRemainingKilograms =
        std::max(0.0, secularThermal::crustVolatileSealingThicknessMeters - currentNominalThicknessMeters) *
        oceanicBasaltDensityKilogramsPerCubicMeter * cellAreaSquareMeters;
    const double requestedMassKilograms = integrateHotspotPlumeMassKilograms(
        maximumExtractableKilograms, subcycleDeltaSeconds, coverTransitionRemainingKilograms,
        [&](double addedMassKilograms) noexcept {
            return evaluatePlumeMassFluxKilogramsPerSecond(newBasaltKilograms + addedMassKilograms,
                                                           temperatureAfterAddition(addedMassKilograms));
        });

    const double targetPlumeKilograms = std::min(maximumExtractableKilograms, std::max(0.0, requestedMassKilograms));
    // Realize only a mutually representable binary64 mass delta across BOTH receiver (newBasaltKilograms) and donor
    // (newUpperMantleMassKilograms) so sub-ULP additions never vanish at the basalt receiver while deducting from the
    // upper mantle or crediting phantom enthalpy/HPE.
    const double candidateReceiverBasaltKilograms = newBasaltKilograms + targetPlumeKilograms;
    double plumeBasaltKilograms = std::max(0.0, candidateReceiverBasaltKilograms - newBasaltKilograms);
    double remainingUpperMassKilograms = 0.0;
    if (coupled && plumeBasaltKilograms > 0.0) {
        remainingUpperMassKilograms =
            std::max(upperMantleRemainderFloorKilograms, newUpperMantleMassKilograms - plumeBasaltKilograms);
        plumeBasaltKilograms = std::max(0.0, newUpperMantleMassKilograms - remainingUpperMassKilograms);
        if ((newBasaltKilograms + plumeBasaltKilograms) - newBasaltKilograms != plumeBasaltKilograms) {
            const double receiverAlignedDelta =
                std::max(0.0, (newBasaltKilograms + plumeBasaltKilograms) - newBasaltKilograms);
            remainingUpperMassKilograms =
                std::max(upperMantleRemainderFloorKilograms, newUpperMantleMassKilograms - receiverAlignedDelta);
            plumeBasaltKilograms = std::max(0.0, newUpperMantleMassKilograms - remainingUpperMassKilograms);
            if ((newBasaltKilograms + plumeBasaltKilograms) - newBasaltKilograms != plumeBasaltKilograms) {
                plumeBasaltKilograms = 0.0;
            }
        }
    }
    if (plumeBasaltKilograms <= 0.0) {
        return 0.0;
    }
    newBasaltKilograms += plumeBasaltKilograms;
    availableMantleMassKilograms -= plumeBasaltKilograms;
    if (coupled) {
        const double initialUpperMassKilograms = newUpperMantleMassKilograms;
        double remainingUpperEnthalpyJoules = 0.0;
        double plumeEnthalpyJoules = 0.0;
        if (plumeBasaltKilograms <= 0.5 * initialUpperMassKilograms) {
            plumeEnthalpyJoules =
                std::min(newUpperMantleEnthalpyJoules, plumeBasaltKilograms * donorSpecificEnthalpyJoulesPerKilogram);
            remainingUpperEnthalpyJoules = std::max(0.0, newUpperMantleEnthalpyJoules - plumeEnthalpyJoules);
        } else {
            remainingUpperEnthalpyJoules = remainingUpperMassKilograms * donorSpecificEnthalpyJoulesPerKilogram;
            plumeEnthalpyJoules = std::max(0.0, newUpperMantleEnthalpyJoules - remainingUpperEnthalpyJoules);
        }
        // Exact Shaw (1970) Rayleigh fractional depletion is strictly bounded in [0, availableUpperRadiogenic] for any
        // extraction fraction in [0, 1], superseding the legacy 25% per-subcycle HPE cap for hotspot volcanism while
        // still decrementing remainingUpperRadiogenicBudgetKilograms for downstream processes (#401).
        const double availableUpperRadiogenicKilograms = std::max(0.0, newUpperMantleRadiogenicKilograms);
        const double extractedMassFraction = std::clamp(plumeBasaltKilograms / initialUpperMassKilograms, 0.0, 1.0);
        const double logRemainingMassRatio = (extractedMassFraction < 0.5)
                                                 ? std::log1p(-extractedMassFraction)
                                                 : std::log(remainingUpperMassKilograms / initialUpperMassKilograms);
        const double extractedRadiogenicFraction =
            -std::expm1(basaltMeltingRadiogenicEnrichmentFactor * logRemainingMassRatio);
        const double plumeRadiogenicKilograms = std::clamp(
            availableUpperRadiogenicKilograms * extractedRadiogenicFraction, 0.0, availableUpperRadiogenicKilograms);
        remainingUpperRadiogenicBudgetKilograms =
            std::max(0.0, remainingUpperRadiogenicBudgetKilograms - plumeRadiogenicKilograms);
        newUpperMantleMassKilograms = remainingUpperMassKilograms;
        newUpperMantleEnthalpyJoules = remainingUpperEnthalpyJoules;
        newUpperMantleRadiogenicKilograms -= plumeRadiogenicKilograms;
        newCrustEnthalpyJoules += plumeEnthalpyJoules;
        newBasaltRadiogenicKilograms += plumeRadiogenicKilograms;
    }
    return plumeBasaltKilograms;
}

} // namespace derivean::simulation::crustEvolution
