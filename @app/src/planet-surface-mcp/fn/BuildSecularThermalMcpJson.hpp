#pragma once

#include "planet-generation-inspector/schema/SecularThermalDiagnosticsReading.hpp"

#include <nlohmann/json.hpp>

namespace derivean::application {

[[nodiscard]] inline nlohmann::json buildSecularThermalMcpJson(const SecularThermalDiagnosticsReading* reading) {
    if (reading == nullptr) {
        return nullptr;
    }
    return nlohmann::json{
        {"meanMantlePotentialTemperatureKelvin", reading->meanMantlePotentialTemperatureKelvin},
        {"meanLowerMantlePotentialTemperatureKelvin", reading->meanLowerMantlePotentialTemperatureKelvin},
        {"mantlePotentialTemperatureContrastKelvin", reading->mantlePotentialTemperatureContrastKelvin},
        {"minimumSurfaceTemperatureKelvin", reading->minimumSurfaceTemperatureKelvin},
        {"meanSurfaceTemperatureKelvin", reading->meanSurfaceTemperatureKelvin},
        {"maximumSurfaceTemperatureKelvin", reading->maximumSurfaceTemperatureKelvin},
        {"meanGeothermalHeatFluxWattsPerSquareMeter", reading->meanGeothermalHeatFluxWattsPerSquareMeter},
        {"totalGeothermalPowerWatts", reading->totalGeothermalPowerWatts},
        {"meanMantleMeltFraction", reading->meanMantleMeltFraction},
        {"radiogenicPowerWatts", reading->radiogenicPowerWatts},
        {"coreMantleBoundaryTemperatureKelvin", reading->coreMantleBoundaryTemperatureKelvin},
        {"coreMantleBoundaryTotalPowerWatts", reading->coreMantleBoundaryTotalPowerWatts},
        {"innerCoreRadiusMeters", reading->innerCoreRadiusMeters},
        {"solarConstantWattsPerSquareMeter", reading->solarConstantWattsPerSquareMeter},
        {"rootMeanSquareMantleSpeedMetersPerSecond", reading->rootMeanSquareMantleSpeedMetersPerSecond},
        {"maximumMantleSpeedMetersPerSecond", reading->maximumMantleSpeedMetersPerSecond},
        {"maximumMantleUpwellingVelocityMetersPerSecond", reading->maximumMantleUpwellingVelocityMetersPerSecond},
        {"maximumMantleDownwellingVelocityMetersPerSecond", reading->maximumMantleDownwellingVelocityMetersPerSecond},
        {"upwellingAreaFraction", reading->upwellingAreaFraction},
        {"activePlumeCount", reading->activePlumeCount},
        {"cumulativeRadiatedEnergyJoules", reading->cumulativeRadiatedEnergyJoules},
        {"cumulativeSolarAbsorbedEnergyJoules", reading->cumulativeSolarAbsorbedEnergyJoules},
        {"cumulativeRadiogenicEnergyJoules", reading->cumulativeRadiogenicEnergyJoules},
        {"storedEnergyLossJoules", reading->storedEnergyLossJoules},
        {"energyBalanceResidualJoules", reading->energyBalanceResidualJoules},
        {"relativeEnergyBalanceResidual", reading->relativeEnergyBalanceResidual},
        {"lastSubstepEnergyResidualJoules", reading->lastSubstepEnergyResidualJoules},
        {"lastSubstepRelativeEnergyResidual", reading->lastSubstepRelativeEnergyResidual},
        {"maximumSubstepAbsoluteEnergyResidualJoules", reading->maximumSubstepAbsoluteEnergyResidualJoules},
        {"maximumSubstepRelativeEnergyResidual", reading->maximumSubstepRelativeEnergyResidual},
        {"accumulatedAbsoluteSubstepEnergyResidualJoules", reading->accumulatedAbsoluteSubstepEnergyResidualJoules},
        {"accumulatedAbsoluteRelativeEnergyResidual", reading->accumulatedAbsoluteRelativeEnergyResidual},
        {"allSubstepsWithinEnergyTolerance", reading->allSubstepsWithinEnergyTolerance},
        {"energyBalanceWithinTolerance", reading->energyBalanceWithinTolerance},
        {"isMagmaOceanLockedUp", reading->isMagmaOceanLockedUp},
        {"magmaOceanLockupAgeYears", reading->magmaOceanLockupAgeYears
                                         ? nlohmann::json(*reading->magmaOceanLockupAgeYears)
                                         : nlohmann::json(nullptr)},
        {"innerCoreNucleationAgeYears", reading->innerCoreNucleationAgeYears
                                            ? nlohmann::json(*reading->innerCoreNucleationAgeYears)
                                            : nlohmann::json(nullptr)},
        {"probedSecularCellIndex",
         reading->probedSecularCellIndex ? nlohmann::json(*reading->probedSecularCellIndex) : nlohmann::json(nullptr)},
        {"secularTotalCellCount", reading->secularTotalCellCount},
        {"probedMantlePotentialTemperatureKelvin", reading->probedMantlePotentialTemperatureKelvin},
        {"probedLowerMantlePotentialTemperatureKelvin", reading->probedLowerMantlePotentialTemperatureKelvin},
        {"probedGeothermalHeatFluxWattsPerSquareMeter", reading->probedGeothermalHeatFluxWattsPerSquareMeter},
        {"probedMantleMeltFraction", reading->probedMantleMeltFraction},
        {"probedThermalLithosphereThicknessMeters", reading->probedThermalLithosphereThicknessMeters},
        {"probedMantleDynamicViscosityPascalSeconds", reading->probedMantleDynamicViscosityPascalSeconds},
        {"probedMantleHorizontalSpeedMetersPerSecond", reading->probedMantleHorizontalSpeedMetersPerSecond},
        {"probedMantleUpwellingVelocityMetersPerSecond", reading->probedMantleUpwellingVelocityMetersPerSecond},
        {"tectonicPlates",
         {
             {"activePlateCount", reading->activePlateCount},
             {"rootMeanSquarePlateSpeedMetersPerSecond", reading->rootMeanSquarePlateSpeedMetersPerSecond},
             {"maximumPlateSpeedMetersPerSecond", reading->maximumPlateSpeedMetersPerSecond},
             {"netLithosphereRotationRadiansPerSecond", reading->netLithosphereRotationRadiansPerSecond},
             {"divergentBoundaryLengthMeters", reading->divergentBoundaryLengthMeters},
             {"convergentBoundaryLengthMeters", reading->convergentBoundaryLengthMeters},
             {"transformBoundaryLengthMeters", reading->transformBoundaryLengthMeters},
             {"meanLithosphereStressPascals", reading->meanLithosphereStressPascals},
             {"maximumLithosphereStressPascals", reading->maximumLithosphereStressPascals},
             {"meanLithosphereDamage", reading->meanLithosphereDamage},
             {"rupturedEdgeFraction", reading->rupturedEdgeFraction},
             {"plateTectonicsOnsetAgeYears", reading->plateTectonicsOnsetAgeYears
                                                 ? nlohmann::json(*reading->plateTectonicsOnsetAgeYears)
                                                 : nlohmann::json(nullptr)},
             {"probedPlateIdentifier", reading->probedPlateIdentifier},
             {"probedPlateSpeedMetersPerSecond", reading->probedPlateSpeedMetersPerSecond},
             {"probedLithosphereStressPascals", reading->probedLithosphereStressPascals},
             {"probedLithosphereYieldStrengthPascals", reading->probedLithosphereYieldStrengthPascals},
             {"probedLithosphereDamage", reading->probedLithosphereDamage},
         }},
        {"crust",
         {
             {"continentalAreaFraction", reading->continentalAreaFraction},
             {"meanCrustThicknessMeters", reading->meanCrustThicknessMeters},
             {"meanOceanicCrustThicknessMeters", reading->meanOceanicCrustThicknessMeters},
             {"meanContinentalCrustThicknessMeters", reading->meanContinentalCrustThicknessMeters},
             {"maximumCrustThicknessMeters", reading->maximumCrustThicknessMeters},
             {"meanOceanicLithosphereAgeYears", reading->meanOceanicLithosphereAgeYears},
             {"maximumOceanicLithosphereAgeYears", reading->maximumOceanicLithosphereAgeYears},
             {"meanContinentalLithosphereAgeYears", reading->meanContinentalLithosphereAgeYears},
             {"divergentRidgeLengthMeters", reading->divergentRidgeLengthMeters},
             {"continentalRiftLengthMeters", reading->continentalRiftLengthMeters},
             {"oceanicSubductionLengthMeters", reading->oceanicSubductionLengthMeters},
             {"continentalCollisionLengthMeters", reading->continentalCollisionLengthMeters},
             {"meanSlabPullForcePerMeterNewtons", reading->meanSlabPullForcePerMeterNewtons},
             {"initialTotalSilicateMassKilograms", reading->crustInitialTotalSilicateMassKilograms},
             {"currentMantleMassKilograms", reading->crustCurrentMantleMassKilograms},
             {"totalOceanicBasaltMassKilograms", reading->crustTotalOceanicBasaltMassKilograms},
             {"totalContinentalFelsicMassKilograms", reading->crustTotalContinentalFelsicMassKilograms},
             {"totalSedimentMassKilograms", reading->crustTotalSedimentMassKilograms},
             {"massBalanceResidualKilograms", reading->crustMassBalanceResidualKilograms},
             {"relativeMassBalanceResidual", reading->crustRelativeMassBalanceResidual},
             {"maximumSubstepRelativeMassResidual", reading->crustMaximumSubstepRelativeMassResidual},
             {"accumulatedAbsoluteRelativeMassResidual", reading->crustAccumulatedAbsoluteRelativeMassResidual},
             {"massBalanceWithinTolerance", reading->crustMassBalanceWithinTolerance},
             {"continentalCrustOnsetAgeYears", reading->continentalCrustOnsetAgeYears
                                                   ? nlohmann::json(*reading->continentalCrustOnsetAgeYears)
                                                   : nlohmann::json(nullptr)},
             {"probedCrustThicknessMeters", reading->probedCrustThicknessMeters},
             {"probedContinentalCrustFraction", reading->probedContinentalCrustFraction},
             {"probedMeanCrustDensityKilogramsPerCubicMeter", reading->probedMeanCrustDensityKilogramsPerCubicMeter},
             {"probedLithosphereAgeYears", reading->probedLithosphereAgeYears},
             {"probedHotspotVolcanicFluxKilogramsPerSquareMeterSecond",
              reading->probedHotspotVolcanicFluxKilogramsPerSquareMeterSecond},
             {"probedArcMagmatismFluxKilogramsPerSquareMeterSecond",
              reading->probedArcMagmatismFluxKilogramsPerSquareMeterSecond},
         }},
    };
}

} // namespace derivean::application
