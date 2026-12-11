#pragma once

#include "planetary-isostasy/constant/PlanetaryIsostasyConstants.hpp"

#include <array>
#include <cstdint>
#include <optional>

namespace derivean::application {

struct SecularThermalDiagnosticsReading {
    double meanMantlePotentialTemperatureKelvin = 0.0;
    double meanLowerMantlePotentialTemperatureKelvin = 0.0;
    double mantlePotentialTemperatureContrastKelvin = 0.0;
    double minimumSurfaceTemperatureKelvin = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double maximumSurfaceTemperatureKelvin = 0.0;
    double meanGeothermalHeatFluxWattsPerSquareMeter = 0.0;
    double totalGeothermalPowerWatts = 0.0;
    double meanMantleMeltFraction = 0.0;
    double meanCrustTemperatureKelvin = 0.0;
    double meanMantleToCrustHeatFluxWattsPerSquareMeter = 0.0;
    double radiogenicPowerWatts = 0.0;
    double mantleRadiogenicPowerWatts = 0.0;
    double crustRadiogenicPowerWatts = 0.0;
    double radiogenicBalanceRelativeResidual = 0.0;
    double coreMantleBoundaryTemperatureKelvin = 0.0;
    double coreMantleBoundaryTotalPowerWatts = 0.0;
    double innerCoreRadiusMeters = 0.0;
    double solarConstantWattsPerSquareMeter = 0.0;
    double rootMeanSquareMantleSpeedMetersPerSecond = 0.0;
    double maximumMantleSpeedMetersPerSecond = 0.0;
    double maximumMantleUpwellingVelocityMetersPerSecond = 0.0;
    double maximumMantleDownwellingVelocityMetersPerSecond = 0.0;
    double upwellingAreaFraction = 0.0;
    std::uint32_t activePlumeCount = 0U;
    double cumulativeRadiatedEnergyJoules = 0.0;
    double cumulativeSolarAbsorbedEnergyJoules = 0.0;
    double cumulativeRadiogenicEnergyJoules = 0.0;
    double storedEnergyLossJoules = 0.0;
    double energyBalanceResidualJoules = 0.0;
    double relativeEnergyBalanceResidual = 0.0;
    double lastSubstepEnergyResidualJoules = 0.0;
    double lastSubstepRelativeEnergyResidual = 0.0;
    double maximumSubstepAbsoluteEnergyResidualJoules = 0.0;
    double maximumSubstepRelativeEnergyResidual = 0.0;
    double accumulatedAbsoluteSubstepEnergyResidualJoules = 0.0;
    double accumulatedAbsoluteRelativeEnergyResidual = 0.0;
    bool allSubstepsWithinEnergyTolerance = true;
    bool energyBalanceWithinTolerance = true;
    bool isMagmaOceanLockedUp = false;
    std::optional<double> magmaOceanLockupAgeYears = std::nullopt;
    std::optional<double> innerCoreNucleationAgeYears = std::nullopt;
    std::uint64_t completedSubstepCount = 0U;

    std::uint32_t activePlateCount = 0U;
    double rootMeanSquarePlateSpeedMetersPerSecond = 0.0;
    double maximumPlateSpeedMetersPerSecond = 0.0;
    double netLithosphereRotationRadiansPerSecond = 0.0;
    double divergentBoundaryLengthMeters = 0.0;
    double convergentBoundaryLengthMeters = 0.0;
    double transformBoundaryLengthMeters = 0.0;
    double meanLithosphereStressPascals = 0.0;
    double maximumLithosphereStressPascals = 0.0;
    double meanLithosphereDamage = 0.0;
    double rupturedEdgeFraction = 0.0;
    std::optional<double> plateTectonicsOnsetAgeYears = std::nullopt;

    double continentalAreaFraction = 0.0;
    double meanCrustThicknessMeters = 0.0;
    double meanOceanicCrustThicknessMeters = 0.0;
    double meanContinentalCrustThicknessMeters = 0.0;
    double maximumCrustThicknessMeters = 0.0;
    double meanOceanicLithosphereAgeYears = 0.0;
    double maximumOceanicLithosphereAgeYears = 0.0;
    double meanContinentalLithosphereAgeYears = 0.0;
    double divergentRidgeLengthMeters = 0.0;
    double continentalRiftLengthMeters = 0.0;
    double oceanicSubductionLengthMeters = 0.0;
    double continentalCollisionLengthMeters = 0.0;
    double meanSlabPullForcePerMeterNewtons = 0.0;
    double crustInitialTotalSilicateMassKilograms = 0.0;
    double crustCurrentMantleMassKilograms = 0.0;
    double crustTotalOceanicBasaltMassKilograms = 0.0;
    double crustTotalContinentalFelsicMassKilograms = 0.0;
    double crustTotalSedimentMassKilograms = 0.0;
    double crustTotalRadiogenicMassKilograms = 0.0;
    double crustRelativeRadiogenicBalanceResidual = 0.0;
    double crustMassBalanceResidualKilograms = 0.0;
    double crustRelativeMassBalanceResidual = 0.0;
    double crustMaximumSubstepRelativeMassResidual = 0.0;
    double crustAccumulatedAbsoluteRelativeMassResidual = 0.0;
    bool crustMassBalanceWithinTolerance = true;
    std::optional<double> continentalCrustOnsetAgeYears = std::nullopt;

    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double meanElevationMeters = 0.0;
    double meanOceanicElevationMeters = 0.0;
    double meanContinentalElevationMeters = 0.0;
    double meanMohoDepthMeters = 0.0;
    double maximumMohoDepthMeters = 0.0;
    double oceanicModalElevationMeters = 0.0;
    double continentalModalElevationMeters = 0.0;
    double hypsometricBimodalitySeparationMeters = 0.0;
    double maximumIsostaticDisequilibriumMeters = 0.0;
    std::array<double, simulation::planetaryIsostasy::hypsometricHistogramBinCount> hypsometricAreaFractions{};

    // Local values at the currently probed surface direction and their authoritative secular source cell identity.
    std::optional<std::uint32_t> probedSecularCellIndex = std::nullopt;
    std::uint32_t secularTotalCellCount = 0U;
    double probedMantlePotentialTemperatureKelvin = 0.0;
    double probedLowerMantlePotentialTemperatureKelvin = 0.0;
    double probedGeothermalHeatFluxWattsPerSquareMeter = 0.0;
    double probedMantleToCrustHeatFluxWattsPerSquareMeter = 0.0;
    double probedMantleMeltFraction = 0.0;
    double probedThermalLithosphereThicknessMeters = 0.0;
    double probedMantleDynamicViscosityPascalSeconds = 0.0;
    double probedMantleHorizontalSpeedMetersPerSecond = 0.0;
    double probedMantleUpwellingVelocityMetersPerSecond = 0.0;
    std::uint32_t probedPlateIdentifier = 0U;
    double probedPlateSpeedMetersPerSecond = 0.0;
    double probedLithosphereStressPascals = 0.0;
    double probedLithosphereYieldStrengthPascals = 0.0;
    double probedLithosphereDamage = 0.0;
    double probedCrustThicknessMeters = 0.0;
    double probedContinentalCrustFraction = 0.0;
    bool probedIsContinentalCrust = false;
    double probedMeanCrustDensityKilogramsPerCubicMeter = 0.0;
    double probedLithosphereAgeYears = 0.0;
    double probedHotspotVolcanicFluxKilogramsPerSquareMeterSecond = 0.0;
    double probedArcMagmatismFluxKilogramsPerSquareMeterSecond = 0.0;
    double probedCrustMeanTemperatureKelvin = 0.0;
    double probedCrustRadiogenicHeatFluxWattsPerSquareMeter = 0.0;
    double probedSlabCoolingHeatFluxWattsPerSquareMeter = 0.0;
    double probedSurfaceElevationMeters = 0.0;
    double probedEquilibriumElevationMeters = 0.0;
    double probedAiryCrustalBuoyancyMeters = 0.0;
    double probedThermalPrattSubsidenceMeters = 0.0;
    double probedDynamicTopographyMeters = 0.0;
    double probedTrenchFlexureMeters = 0.0;
    double probedMohoDepthMeters = 0.0;
    double probedIsostaticAdjustmentRateMetersPerSecond = 0.0;
};

} // namespace derivean::application
