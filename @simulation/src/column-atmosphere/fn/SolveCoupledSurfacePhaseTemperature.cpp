#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/EquilibrateAtmosphericVaporPhases.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {
namespace {

struct HotSilicateColumnSample {
    double areaSquareMeters = 0.0;
    double initialTemperatureKelvin = 0.0;
    double basaltMassKilograms = 0.0;
};

} // namespace

double computeTargetVolatileWithPendingCarbonDioxideJoules(
    const PlanetAtmosphereState& atmosphere, double surfaceTemperatureKelvin, double mantleTemperatureKelvin,
    double spatialWaterMassKilograms, double spatialIceMassKilograms, double pendingCarbonDioxideKilograms,
    double spatialVegetationCarbonMassKilograms, double spatialCrustalPoreFluidMassKilograms,
    double spatialEvaporiteMassKilograms, double spatialPoreCarbonateSoluteMassKilograms,
    double spatialPoreSilicaSoluteMassKilograms, double spatialPoreHaliteSoluteMassKilograms) noexcept {
    return computeVolatileReservoirTargetEnergyJoules(
               atmosphere, surfaceTemperatureKelvin, mantleTemperatureKelvin, spatialWaterMassKilograms,
               spatialIceMassKilograms, spatialVegetationCarbonMassKilograms, spatialCrustalPoreFluidMassKilograms,
               spatialEvaporiteMassKilograms, spatialPoreCarbonateSoluteMassKilograms,
               spatialPoreSilicaSoluteMassKilograms, spatialPoreHaliteSoluteMassKilograms) +
           std::max(0.0, pendingCarbonDioxideKilograms) * carbonDioxideGasSpecificHeatJoulesPerKilogramKelvin *
               surfaceTemperatureKelvin;
}

double solveCoupledSurfacePhaseEquilibriumTemperatureKelvin(const planetColumns::PlanetColumns& columns,
                                                            const PlanetAtmosphereState& atmosphere,
                                                            const GlobalColumnSurfaceSummary& surface,
                                                            double gravityMetersPerSecondSquared,
                                                            double pendingAtmosphericCarbonDioxideKilograms) {
    const double initialSurfaceTemperature = std::clamp(surface.meanSurfaceTemperatureKelvin, 10.0, 6000.0);
    const double crustHeatCapacity = surface.totalCrustHeatCapacityJoulesPerKelvin;
    if (!(crustHeatCapacity > 0.0)) {
        return initialSurfaceTemperature;
    }

    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double meanMantleTemperature = std::max(surface.meanMantleTemperatureKelvin, 10.0);
    const double referenceCrustSpecificEnthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
        std::max(surface.meanCrustTemperatureKelvin, 10.0), 0.0, 0.0);
    const double clampedPendingCarbonDioxide = std::max(0.0, pendingAtmosphericCarbonDioxideKilograms);
    const double storedVolatileEnergy = atmosphere.volatileAndAtmosphereInternalEnergyJoules;

    // Collect local hot surface columns so silicate rock-vapor saturation responds to localized molten/impact patches
    // even when global mean surface temperature is below 1200 K.
    std::vector<HotSilicateColumnSample> hotSilicateColumns;
    if (columns.grid) {
        const auto& grid = *columns.grid;
        const std::uint32_t cellCount = columns.columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (columns.surfaceTemperatureKelvin[cellIndex] >= 1200.0) {
                hotSilicateColumns.push_back(HotSilicateColumnSample{
                    .areaSquareMeters = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0),
                    .initialTemperatureKelvin = columns.surfaceTemperatureKelvin[cellIndex],
                    .basaltMassKilograms = std::max(columns.basaltMassKilograms[cellIndex], 0.0),
                });
            }
        }
    }

    const auto evaluateCoupledEnergyResidualJoules = [&](double candidateTemperatureKelvin) noexcept {
        const double clampedCandidate = std::clamp(candidateTemperatureKelvin, 10.0, 6000.0);
        const double temperatureShift = clampedCandidate - initialSurfaceTemperature;
        PlanetAtmosphereState trialAtmosphere = atmosphere;

        const GasColumnInventory dryGasInventory = computeDryGasColumnInventory(
            trialAtmosphere.atmosphericCarbonDioxideMassKilograms, trialAtmosphere.atmosphericNitrogenMassKilograms,
            trialAtmosphere.atmosphericSilicateVaporMassKilograms, trialAtmosphere.atmosphericOxygenMassKilograms);
        const double totalInitialCondensedWater = std::max(0.0, trialAtmosphere.condensedSurfaceWaterMassKilograms) +
                                                  std::max(0.0, surface.totalSpatialSurfaceWaterMassKilograms);
        const WaterVaporEquilibriumResult waterEquilibrium = equilibrateDaltonWaterVaporPhase(
            trialAtmosphere.atmosphericWaterVaporMassKilograms, totalInitialCondensedWater, dryGasInventory,
            computeWaterSaturationVaporPressurePascals(clampedCandidate), surfaceArea, gravityMetersPerSecondSquared);
        trialAtmosphere.atmosphericWaterVaporMassKilograms = waterEquilibrium.atmosphericWaterVaporMassKilograms;
        trialAtmosphere.condensedSurfaceWaterMassKilograms = waterEquilibrium.condensedSurfaceWaterMassKilograms;

        double effectiveSilicateSaturationPressure = 0.0;
        double availableVaporizingBasaltMass = 0.0;
        bool hasHotVaporizingColumn = false;
        if (!hotSilicateColumns.empty()) {
            double areaWeightedPressure = 0.0;
            for (const auto& sample : hotSilicateColumns) {
                const double localTemperature =
                    std::clamp(sample.initialTemperatureKelvin + temperatureShift, 10.0, 6000.0);
                areaWeightedPressure +=
                    sample.areaSquareMeters * computeSilicateSaturationVaporPressurePascals(localTemperature);
                if (localTemperature > 2200.0 && sample.basaltMassKilograms > 0.0) {
                    availableVaporizingBasaltMass += sample.basaltMassKilograms;
                    hasHotVaporizingColumn = true;
                }
            }
            effectiveSilicateSaturationPressure = areaWeightedPressure / std::max(surfaceArea, 1.0);
        } else if (clampedCandidate >= 1200.0) {
            effectiveSilicateSaturationPressure = computeSilicateSaturationVaporPressurePascals(clampedCandidate);
            availableVaporizingBasaltMass = surface.totalBasaltMassKilograms;
            hasHotVaporizingColumn = (clampedCandidate > 2200.0 && availableVaporizingBasaltMass > 0.0);
        }

        const double currentSilicateVapor = std::max(0.0, trialAtmosphere.atmosphericSilicateVaporMassKilograms);
        const double desiredSilicateVapor = computeDaltonSaturatedSilicateVaporMassKilograms(
            trialAtmosphere.atmosphericWaterVaporMassKilograms, trialAtmosphere.atmosphericCarbonDioxideMassKilograms,
            trialAtmosphere.atmosphericNitrogenMassKilograms, effectiveSilicateSaturationPressure, surfaceArea,
            gravityMetersPerSecondSquared, trialAtmosphere.atmosphericOxygenMassKilograms);
        const double cappedTargetSilicateVapor =
            std::min(desiredSilicateVapor,
                     maximumSilicateVaporCrustMassFraction * (surface.totalBasaltMassKilograms + currentSilicateVapor));
        double signedBasaltMassDeltaKilograms = 0.0;
        if (currentSilicateVapor > cappedTargetSilicateVapor) {
            signedBasaltMassDeltaKilograms = currentSilicateVapor - cappedTargetSilicateVapor;
            trialAtmosphere.atmosphericSilicateVaporMassKilograms = cappedTargetSilicateVapor;
        } else if (cappedTargetSilicateVapor > currentSilicateVapor && hasHotVaporizingColumn) {
            const double actualVaporized =
                std::min(cappedTargetSilicateVapor - currentSilicateVapor,
                         maximumSilicateVaporCrustMassFraction * availableVaporizingBasaltMass);
            signedBasaltMassDeltaKilograms = -actualVaporized;
            trialAtmosphere.atmosphericSilicateVaporMassKilograms = currentSilicateVapor + actualVaporized;
        }

        const double trialIceMass =
            std::min(surface.totalSpatialSurfaceIceMassKilograms, trialAtmosphere.condensedSurfaceWaterMassKilograms);
        const double trialTargetVolatileEnergy = computeTargetVolatileWithPendingCarbonDioxideJoules(
            trialAtmosphere, clampedCandidate, meanMantleTemperature, 0.0, trialIceMass, clampedPendingCarbonDioxide,
            surface.totalSpatialVegetationCarbonMassKilograms, surface.totalCrustalPoreFluidMassKilograms,
            surface.totalSpatialEvaporiteMassKilograms, surface.totalCrustalPoreCarbonateSoluteMassKilograms,
            surface.totalCrustalPoreSilicaSoluteMassKilograms, surface.totalCrustalPoreHaliteSoluteMassKilograms);
        const double requiredCrustEnergyChange = crustHeatCapacity * (clampedCandidate - initialSurfaceTemperature) +
                                                 signedBasaltMassDeltaKilograms * referenceCrustSpecificEnthalpy;
        return requiredCrustEnergyChange + trialTargetVolatileEnergy - storedVolatileEnergy;
    };

    const double residualAtInitial = evaluateCoupledEnergyResidualJoules(initialSurfaceTemperature);
    if (std::abs(residualAtInitial) <= 1.0e-12 * std::max(storedVolatileEnergy, 1.0)) {
        return initialSurfaceTemperature;
    }

    double lowerTemperature = 10.0;
    double upperTemperature = 6000.0;
    if (residualAtInitial > 0.0) {
        upperTemperature = initialSurfaceTemperature;
        if (evaluateCoupledEnergyResidualJoules(lowerTemperature) >= 0.0) {
            return lowerTemperature;
        }
    } else {
        lowerTemperature = initialSurfaceTemperature;
        if (evaluateCoupledEnergyResidualJoules(upperTemperature) <= 0.0) {
            return upperTemperature;
        }
    }

    for (int iteration = 0; iteration < 44; ++iteration) {
        const double midpointTemperature = 0.5 * (lowerTemperature + upperTemperature);
        const double midpointResidual = evaluateCoupledEnergyResidualJoules(midpointTemperature);
        if (midpointResidual >= 0.0) {
            upperTemperature = midpointTemperature;
        } else {
            lowerTemperature = midpointTemperature;
        }
        if ((upperTemperature - lowerTemperature) < 1.0e-8) {
            break;
        }
    }
    return 0.5 * (lowerTemperature + upperTemperature);
}

} // namespace derivean::simulation::columnAtmosphere::detail
