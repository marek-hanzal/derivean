#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::crustEvolution {

// Mantle plume / hotspot decompression volcanism (Sleep 1990; Richards et al. 1989; Crisp 1984):
// extracts basalt conservatively from the local upper mantle up to the lithospheric-lid plateau ceiling,
// leaving underlying plateThermalAgeSeconds un-rejuvenated while fresh basalt enters bulk rock age at 0.
[[nodiscard]] inline double applyHotspotPlumeVolcanism(
    std::uint32_t plateIdentifier, const secularThermal::SecularThermalCellState& thermal,
    double meanMantlePotentialTemperatureKelvin, double cellAreaSquareMeters, double inverseAreaPerSquareMeter,
    double subcycleDeltaSeconds, bool coupled, double upperSpecificEnthalpyJoulesPerKilogram,
    double upperSpecificRadiogenicRatio, double& remainingUpperRadiogenicBudgetKilograms,
    double& availableMantleMassKilograms, double& newBasaltKilograms, double& newCrustEnthalpyJoules,
    double& newBasaltRadiogenicKilograms, double& newUpperMantleMassKilograms, double& newUpperMantleEnthalpyJoules,
    double& newUpperMantleRadiogenicKilograms) noexcept {
    const double currentBasaltThicknessMeters =
        (newBasaltKilograms * inverseAreaPerSquareMeter) / oceanicBasaltDensityKilogramsPerCubicMeter;
    if (plateIdentifier == 0U || thermal.mantleUpwellingVelocityMetersPerSecond <= 0.0 ||
        thermal.mantlePotentialTemperatureKelvin <=
            meanMantlePotentialTemperatureKelvin + hotspotPlumeExcessTemperatureOnsetKelvin ||
        thermal.mantlePotentialTemperatureKelvin <= decompressionMeltOnsetPotentialTemperatureKelvin ||
        currentBasaltThicknessMeters >= hotspotBasalticPlateauCeilingMeters) {
        return 0.0;
    }
    const double lidSuppression =
        std::clamp(1.0 - currentBasaltThicknessMeters / hotspotBasalticPlateauCeilingMeters, 0.0, 1.0);
    const double thermalDrive =
        (thermal.mantlePotentialTemperatureKelvin - decompressionMeltOnsetPotentialTemperatureKelvin) /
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
        const double plumeEnthalpyJoules = plumeBasaltKilograms * upperSpecificEnthalpyJoulesPerKilogram;
        const double requestedRadiogenicKilograms =
            basaltMeltingRadiogenicEnrichmentFactor * plumeBasaltKilograms * upperSpecificRadiogenicRatio;
        const double plumeRadiogenicKilograms = std::min(std::max(0.0, remainingUpperRadiogenicBudgetKilograms),
                                                         std::max(0.0, requestedRadiogenicKilograms));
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
