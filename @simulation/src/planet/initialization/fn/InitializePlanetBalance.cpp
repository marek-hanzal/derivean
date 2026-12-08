#include "planet/initialization/fn/InitializePlanetBalance.hpp"

#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "material/type/MaterialProperties.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"

namespace derivean::simulation::planet {

void initializePlanetBalance(
    PlanetState& state,
    const PlanetConfiguration& configuration,
    const material::MaterialProperties& materialProperties,
    double totalSurfaceAreaSquareMeters,
    double totalVolumeCubicMeters,
    double totalDepthTemperatureVolume,
    double initialRadiatedPowerWatts,
    double initialGeothermalPowerWatts
) noexcept {
    const auto& interiorConfiguration = configuration.interiorConfiguration;
    const double mantleArealHeatCapacity =
        interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interiorConfiguration);
    state.lastInstantaneousRadiatedPowerWatts = initialRadiatedPowerWatts;
    state.lastInstantaneousGeothermalPowerWatts = initialGeothermalPowerWatts;
    const double initialPlanetaryAgeSeconds = configuration.astronomyConfiguration.initialEpochAgeSeconds;
    const double initialRadiogenicSpecificPower =
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfiguration, initialPlanetaryAgeSeconds);
    const double totalMantleMassKilograms =
        totalSurfaceAreaSquareMeters *
        interiorConfiguration.mantleReferenceDensityKilogramsPerCubicMeter *
        interiorConfiguration.mantleEffectiveThermalThicknessMeters;
    state.lastInstantaneousRadiogenicPowerWatts = totalMantleMassKilograms * initialRadiogenicSpecificPower;

    state.initialTotalFluidMassKilograms =
        totalVolumeCubicMeters * materialProperties.referenceDensityKilogramsPerCubicMeter;
    state.initialTotalThermalEnergyJoules =
        totalDepthTemperatureVolume *
        materialProperties.referenceDensityKilogramsPerCubicMeter *
        materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    state.initialTotalMantleEnergyJoules =
        totalSurfaceAreaSquareMeters *
        mantleArealHeatCapacity *
        interiorConfiguration.initialMantlePotentialTemperatureKelvin;
}

} // namespace derivean::simulation::planet
