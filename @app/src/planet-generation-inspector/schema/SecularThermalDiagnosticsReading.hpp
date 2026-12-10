#pragma once

#include <cstdint>
#include <optional>

namespace derivean::application {

struct SecularThermalDiagnosticsReading {
    double meanMantlePotentialTemperatureKelvin = 0.0;
    double meanLowerMantlePotentialTemperatureKelvin = 0.0;
    double mantlePotentialTemperatureContrastKelvin = 0.0;
    double meanSurfaceTemperatureKelvin = 0.0;
    double meanGeothermalHeatFluxWattsPerSquareMeter = 0.0;
    double totalGeothermalPowerWatts = 0.0;
    double meanMantleMeltFraction = 0.0;
    double radiogenicPowerWatts = 0.0;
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

    // Local values at the currently probed surface direction and their authoritative secular source cell identity.
    std::optional<std::uint32_t> probedSecularCellIndex = std::nullopt;
    std::uint32_t secularTotalCellCount = 0U;
    double probedMantlePotentialTemperatureKelvin = 0.0;
    double probedLowerMantlePotentialTemperatureKelvin = 0.0;
    double probedGeothermalHeatFluxWattsPerSquareMeter = 0.0;
    double probedMantleMeltFraction = 0.0;
    double probedThermalLithosphereThicknessMeters = 0.0;
    double probedMantleDynamicViscosityPascalSeconds = 0.0;
    double probedMantleHorizontalSpeedMetersPerSecond = 0.0;
    double probedMantleUpwellingVelocityMetersPerSecond = 0.0;
};

} // namespace derivean::application
