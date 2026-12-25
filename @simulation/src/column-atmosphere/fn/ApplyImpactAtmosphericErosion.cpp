#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereEscape.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::columnAtmosphere {

ImpactAtmosphericErosionResult applyImpactAtmosphericErosionKernel(
    planetColumns::PlanetColumns& columns, double projectileRadiusMeters, double impactSpeedMetersPerSecond,
    double escapeVelocityMetersPerSecond, double availableKineticEnergyJoules,
    double effectiveAtmosphereTemperatureKelvin, bool deferRadiativeRefresh, double projectileMassKilograms) noexcept {
    ImpactAtmosphericErosionResult result{};
    auto& atmosphere = columns.atmosphere;
    if (!columns.parameters.enableAtmosphere || !(projectileRadiusMeters > 0.0) ||
        !(impactSpeedMetersPerSecond > escapeVelocityMetersPerSecond) || !(escapeVelocityMetersPerSecond > 0.0) ||
        !(availableKineticEnergyJoules > 0.0)) {
        return result;
    }
    const double totalAtmosphericMass = atmosphere.totalAtmosphericGasMassKilograms();
    if (!(totalAtmosphericMass > 0.0)) {
        return result;
    }
    const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
    const double surfaceArea = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
    const double scaleHeightMeters = std::clamp(atmosphere.scaleHeightMeters, 1000.0, 250'000.0);
    const double tangentCapMass = totalAtmosphericMass * std::min(0.5, scaleHeightMeters / (2.0 * planetRadiusMeters));
    const double surfaceAirDensityKilogramsPerCubicMeter = totalAtmosphericMass / (surfaceArea * scaleHeightMeters);
    const double projectileVolumeCubicMeters =
        (4.0 / 3.0) * std::numbers::pi * projectileRadiusMeters * projectileRadiusMeters * projectileRadiusMeters;
    const double effectiveProjectileMassKilograms =
        projectileMassKilograms > 0.0
            ? projectileMassKilograms
            : (projectileVolumeCubicMeters * planetColumns::referenceMantleDensityKilogramsPerCubicMeter);
    const double projectileDensityKilogramsPerCubicMeter =
        effectiveProjectileMassKilograms / std::max(projectileVolumeCubicMeters, 1.0e-12);
    const double targetDensityKilogramsPerCubicMeter = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double speedRatioSquared = (impactSpeedMetersPerSecond * impactSpeedMetersPerSecond) /
                                     (escapeVelocityMetersPerSecond * escapeVelocityMetersPerSecond);
    const double excessKineticFactor = std::max(0.0, speedRatioSquared - 1.0);
    const double diameterToScaleHeight = (2.0 * projectileRadiusMeters) / scaleHeightMeters;
    const double reducedDensityRatio =
        (projectileDensityKilogramsPerCubicMeter * targetDensityKilogramsPerCubicMeter) /
        std::max(surfaceAirDensityKilogramsPerCubicMeter *
                     (projectileDensityKilogramsPerCubicMeter + targetDensityKilogramsPerCubicMeter),
                 1.0e-30);
    // Shuvalov (2009) dimensionless erosional power xi = (D/H)^3 * ((v/v_esc)^2 - 1) *
    // (rho_i*rho_t)/(rho_0*(rho_i+rho_t)).
    const double erosionalPower = diameterToScaleHeight * diameterToScaleHeight * diameterToScaleHeight *
                                  excessKineticFactor * reducedDensityRatio;
    double erosionalEfficiency = 0.0;
    if (erosionalPower > 1.0) {
        const double baseTenLogarithmErosionalPower = std::min(std::log10(erosionalPower), 6.0);
        const double baseTenLogarithmErosionalPowerSquared =
            baseTenLogarithmErosionalPower * baseTenLogarithmErosionalPower;
        const double baseTenLogarithmErosionalPowerCubed =
            baseTenLogarithmErosionalPowerSquared * baseTenLogarithmErosionalPower;
        const double baseTenLogarithmErosionalPowerFourthPower =
            baseTenLogarithmErosionalPowerSquared * baseTenLogarithmErosionalPowerSquared;
        const double baseTenLogarithmErosionalPowerFifthPower =
            baseTenLogarithmErosionalPowerFourthPower * baseTenLogarithmErosionalPower;
        const double baseTenLogarithmErosionalEfficiency =
            -6.375 + 5.239 * baseTenLogarithmErosionalPower - 2.121 * baseTenLogarithmErosionalPowerSquared +
            0.397 * baseTenLogarithmErosionalPowerCubed - 0.037 * baseTenLogarithmErosionalPowerFourthPower +
            0.0013 * baseTenLogarithmErosionalPowerFifthPower;
        erosionalEfficiency = std::pow(10.0, baseTenLogarithmErosionalEfficiency);
    } else if (erosionalPower > 0.0) {
        // Smooth C^0 tail below xi = 1 matching log10(chi_a(1)) = -6.375 without abrupt cutoff.
        constexpr double thresholdEfficiency = 4.216965034285822e-7; // 10^(-6.375)
        erosionalEfficiency = thresholdEfficiency * erosionalPower * erosionalPower;
    }
    const double rawErodedMass = effectiveProjectileMassKilograms * excessKineticFactor * erosionalEfficiency;
    const double specificEscapeEnergyJoulesPerKilogram =
        0.5 * escapeVelocityMetersPerSecond * escapeVelocityMetersPerSecond;
    const double energyLimitedErodedMass = availableKineticEnergyJoules / specificEscapeEnergyJoulesPerKilogram;
    const double erodedMass =
        std::min({tangentCapMass, rawErodedMass, 0.25 * totalAtmosphericMass, energyLimitedErodedMass});
    if (!(erodedMass > 0.0)) {
        return result;
    }

    const double removeFraction = std::clamp(erodedMass / totalAtmosphericMass, 0.0, 0.25);
    const double removedWater = atmosphere.atmosphericWaterVaporMassKilograms * removeFraction;
    const double removedCarbonDioxide = atmosphere.atmosphericCarbonDioxideMassKilograms * removeFraction;
    const double removedNitrogen = atmosphere.atmosphericNitrogenMassKilograms * removeFraction;
    const double removedOxygen = atmosphere.atmosphericOxygenMassKilograms * removeFraction;
    const double removedSilicate = atmosphere.atmosphericSilicateVaporMassKilograms * removeFraction;
    const double actualRemovedMass =
        removedWater + removedCarbonDioxide + removedNitrogen + removedOxygen + removedSilicate;
    if (!(actualRemovedMass > 0.0)) {
        return result;
    }

    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    const double derivedTemperature = effectiveAtmosphereTemperatureKelvin > 0.0
                                          ? effectiveAtmosphereTemperatureKelvin
                                          : ((scaleHeightMeters * atmosphere.meanMolarMassKilogramsPerMole * gravity) /
                                             material::universalGasConstantJoulesPerMoleKelvin);
    const double meanAtmosphereTemperature = std::clamp(derivedTemperature, 50.0, 6000.0);
    const double removedEnthalpy =
        removedWater * computeWaterVaporSpecificEnthalpyJoulesPerKilogram(meanAtmosphereTemperature) +
        removedCarbonDioxide * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin * meanAtmosphereTemperature +
        removedNitrogen * nitrogenGasSpecificHeatJoulesPerKilogramKelvin * meanAtmosphereTemperature +
        removedOxygen * oxygenGasSpecificHeatJoulesPerKilogramKelvin * meanAtmosphereTemperature +
        removedSilicate * computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(meanAtmosphereTemperature);
    const double clampedRemovedEnergy = std::min(removedEnthalpy, atmosphere.volatileAndAtmosphereInternalEnergyJoules);

    atmosphere.atmosphericWaterVaporMassKilograms -= removedWater;
    atmosphere.atmosphericCarbonDioxideMassKilograms -= removedCarbonDioxide;
    atmosphere.atmosphericNitrogenMassKilograms -= removedNitrogen;
    atmosphere.atmosphericOxygenMassKilograms -= removedOxygen;
    atmosphere.atmosphericSilicateVaporMassKilograms -= removedSilicate;
    atmosphere.volatileAndAtmosphereInternalEnergyJoules -= clampedRemovedEnergy;

    atmosphere.cumulativeEscapedWaterMassKilograms += removedWater;
    atmosphere.cumulativeEscapedCarbonDioxideMassKilograms += removedCarbonDioxide;
    atmosphere.cumulativeEscapedNitrogenMassKilograms += removedNitrogen;
    atmosphere.cumulativeEscapedOxygenMassKilograms += removedOxygen;
    atmosphere.cumulativeEscapedSilicateVaporMassKilograms += removedSilicate;
    atmosphere.cumulativeEscapedAtmosphericEnergyJoules += clampedRemovedEnergy;

    if (deferRadiativeRefresh) {
        refreshHydrostaticAtmosphereState(atmosphere, gravity, surfaceArea, meanAtmosphereTemperature);
    } else {
        const double spatialWaterMass = columnHydrosphere::sumSpatialSurfaceWaterMassKilograms(columns);
        refreshDerivedAtmosphereState(atmosphere, gravity, surfaceArea, meanAtmosphereTemperature, 0.09,
                                      spatialWaterMass);
    }

    result.erodedMassKilograms = actualRemovedMass;
    result.removedThermalEnthalpyJoules = clampedRemovedEnergy;
    result.mechanicalEscapeWorkJoules =
        std::min(availableKineticEnergyJoules, actualRemovedMass * specificEscapeEnergyJoulesPerKilogram);
    // Axisymmetric hemispherical tangent-plane cap: mean outward cosine = 0.5 -> |p_atm| = 0.5 * sqrt(2 * m * E).
    result.escapedLinearMomentumMagnitudeKilogramMetersPerSecond =
        0.5 * std::sqrt(std::max(0.0, 2.0 * actualRemovedMass * result.mechanicalEscapeWorkJoules));
    return result;
}

ImpactAtmosphericErosionResult applyImpactAtmosphericErosion(
    planetColumns::PlanetColumns& columns, double projectileRadiusMeters, double impactSpeedMetersPerSecond,
    double escapeVelocityMetersPerSecond, double availableKineticEnergyJoules,
    double effectiveAtmosphereTemperatureKelvin, bool deferRadiativeRefresh, double projectileMassKilograms) noexcept {
    return applyImpactAtmosphericErosionKernel(columns, projectileRadiusMeters, impactSpeedMetersPerSecond,
                                               escapeVelocityMetersPerSecond, availableKineticEnergyJoules,
                                               effectiveAtmosphereTemperatureKelvin, deferRadiativeRefresh,
                                               projectileMassKilograms);
}

} // namespace derivean::simulation::columnAtmosphere
