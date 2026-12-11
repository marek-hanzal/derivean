#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustEvolution {

// Mantle plume / hotspot decompression volcanism (Sleep 1990; Richards et al. 1989; Crisp 1984):
// governed strictly by live post-transport, post-phase-exchange lithospheric coherence (>= 5 km load-bearing solid
// thickness, independent of global plate-area segmentation filtering) and live upper-mantle donor temperature,
// enthalpy, and HPE composition, extracting basalt up to the lithospheric-lid plateau ceiling while leaving
// plateThermalAgeSeconds un-rejuvenated.
[[nodiscard]] inline double applyHotspotPlumeVolcanism(
    const secularThermal::SecularThermalCellState& thermal, double postTransportCrustTemperatureKelvin,
    double meanMantlePotentialTemperatureKelvin, double surfaceGravityMetersPerSecondSquared,
    double cellAreaSquareMeters, double inverseAreaPerSquareMeter, double subcycleDeltaSeconds, bool coupled,
    double& remainingUpperRadiogenicBudgetKilograms, double& availableMantleMassKilograms, double& newBasaltKilograms,
    double newContinentalKilograms, double clampedSedimentKilograms, double& newCrustEnthalpyJoules,
    double& newBasaltRadiogenicKilograms, double& newUpperMantleMassKilograms, double& newUpperMantleEnthalpyJoules,
    double& newUpperMantleRadiogenicKilograms) noexcept {
    const double currentBasaltThicknessMeters =
        (newBasaltKilograms * inverseAreaPerSquareMeter) / oceanicBasaltDensityKilogramsPerCubicMeter;
    if (thermal.mantleUpwellingVelocityMetersPerSecond <= 0.0 ||
        currentBasaltThicknessMeters >= hotspotBasalticPlateauCeilingMeters) {
        return 0.0;
    }
    double donorSpecificEnthalpyJoulesPerKilogram = 0.0;
    double donorSpecificRadiogenicRatio = 0.0;
    double donorTemperatureKelvin = thermal.mantlePotentialTemperatureKelvin;
    double liveLithosphereThicknessMeters = thermal.thermalLithosphereThicknessMeters;
    if (coupled) {
        if (!std::isfinite(newUpperMantleMassKilograms) || newUpperMantleMassKilograms <= 0.0 ||
            !std::isfinite(newUpperMantleEnthalpyJoules) || newUpperMantleEnthalpyJoules <= 0.0 ||
            !std::isfinite(newUpperMantleRadiogenicKilograms)) {
            return 0.0;
        }
        donorSpecificEnthalpyJoulesPerKilogram = newUpperMantleEnthalpyJoules / newUpperMantleMassKilograms;
        donorSpecificRadiogenicRatio = std::max(0.0, newUpperMantleRadiogenicKilograms) / newUpperMantleMassKilograms;
        donorTemperatureKelvin = secularThermal::invertMantleTemperatureFromEnthalpyKelvin(
            donorSpecificEnthalpyJoulesPerKilogram, 1.0, thermal.mantlePotentialTemperatureKelvin);
        const double donorMeltFraction = secularThermal::computeMantleMeltFraction(donorTemperatureKelvin);
        const double bareMantleFlux = secularThermal::computeMantleGeothermalHeatFluxWattsPerSquareMeter(
            donorTemperatureKelvin, thermal.surfaceTemperatureKelvin, donorMeltFraction,
            surfaceGravityMetersPerSecondSquared);
        const double bareMantleLithosphereMeters = secularThermal::computeThermalLithosphereThicknessMeters(
            donorTemperatureKelvin, thermal.surfaceTemperatureKelvin, bareMantleFlux,
            surfaceGravityMetersPerSecondSquared);
        const double postPhaseCrustMassPerSquareMeter =
            (newBasaltKilograms + newContinentalKilograms + clampedSedimentKilograms) * inverseAreaPerSquareMeter;
        const double postPhaseCrustThicknessMeters =
            ((newBasaltKilograms / oceanicBasaltDensityKilogramsPerCubicMeter) +
             (newContinentalKilograms / continentalFelsicDensityKilogramsPerCubicMeter) +
             (clampedSedimentKilograms / sedimentDensityKilogramsPerCubicMeter)) *
            inverseAreaPerSquareMeter;
        const double postPhaseCrustTemperatureKelvin = computeCrustMeanTemperatureFromMassAndEnthalpyKelvin(
            postPhaseCrustMassPerSquareMeter, std::max(0.0, newCrustEnthalpyJoules) * inverseAreaPerSquareMeter,
            postTransportCrustTemperatureKelvin);
        const double liveSolidCrustMeters =
            (postPhaseCrustThicknessMeters > 0.0 && postPhaseCrustTemperatureKelvin > 0.0)
                ? (postPhaseCrustThicknessMeters *
                   secularThermal::computeSolidRheologicalFraction(
                       secularThermal::computeMantleMeltFraction(postPhaseCrustTemperatureKelvin)))
                : 0.0;
        liveLithosphereThicknessMeters = std::min(secularThermal::maximumThermalLithosphereThicknessMeters,
                                                  std::max(bareMantleLithosphereMeters, liveSolidCrustMeters));
    }
    if (!std::isfinite(liveLithosphereThicknessMeters) ||
        liveLithosphereThicknessMeters < tectonicPlates::minimumMechanicalLithosphereThicknessMeters ||
        !std::isfinite(donorTemperatureKelvin) ||
        donorTemperatureKelvin <= meanMantlePotentialTemperatureKelvin + hotspotPlumeExcessTemperatureOnsetKelvin ||
        donorTemperatureKelvin <= decompressionMeltOnsetPotentialTemperatureKelvin) {
        return 0.0;
    }
    const double lidSuppression =
        std::clamp(1.0 - currentBasaltThicknessMeters / hotspotBasalticPlateauCeilingMeters, 0.0, 1.0);
    const double thermalDrive =
        (donorTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin) /
        (modernMidOceanRidgePotentialTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin);
    const double requestedMass = oceanicBasaltDensityKilogramsPerCubicMeter * hotspotVolcanicMeltExtractionEfficiency *
                                 thermal.mantleUpwellingVelocityMetersPerSecond * thermalDrive * lidSuppression *
                                 cellAreaSquareMeters * subcycleDeltaSeconds;
    const double ceilingRoomMass = (hotspotBasalticPlateauCeilingMeters - currentBasaltThicknessMeters) *
                                   oceanicBasaltDensityKilogramsPerCubicMeter * cellAreaSquareMeters;
    const double localUpperLimit =
        coupled ? std::max(0.0, 0.5 * newUpperMantleMassKilograms) : availableMantleMassKilograms;
    const double plumeBasaltKilograms = std::min(
        {std::max(0.0, availableMantleMassKilograms), localUpperLimit, ceilingRoomMass, std::max(0.0, requestedMass)});
    newBasaltKilograms += plumeBasaltKilograms;
    availableMantleMassKilograms -= plumeBasaltKilograms;
    if (coupled && plumeBasaltKilograms > 0.0) {
        const double plumeEnthalpyJoules = plumeBasaltKilograms * donorSpecificEnthalpyJoulesPerKilogram;
        const double requestedRadiogenicKilograms =
            basaltMeltingRadiogenicEnrichmentFactor * plumeBasaltKilograms * donorSpecificRadiogenicRatio;
        const double plumeRadiogenicKilograms =
            std::min({std::max(0.0, remainingUpperRadiogenicBudgetKilograms),
                      std::max(0.0, newUpperMantleRadiogenicKilograms), std::max(0.0, requestedRadiogenicKilograms)});
        remainingUpperRadiogenicBudgetKilograms -= plumeRadiogenicKilograms;
        newUpperMantleMassKilograms -= plumeBasaltKilograms;
        newUpperMantleEnthalpyJoules -= plumeEnthalpyJoules;
        newUpperMantleRadiogenicKilograms -= plumeRadiogenicKilograms;
        newCrustEnthalpyJoules += plumeEnthalpyJoules;
        newBasaltRadiogenicKilograms += plumeRadiogenicKilograms;
    }
    return plumeBasaltKilograms;
}

} // namespace derivean::simulation::crustEvolution
