#include "planet/fn/AdvancePlanetContinuum.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/fn/RadiativeTransfer.hpp"

#include <algorithm>

namespace derivean::simulation::planet {

void advancePlanetRadiativeJump(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    PlanetState& state,
    double jumpDurationSeconds
) noexcept {
    if (jumpDurationSeconds <= 0.0 || grid.totalCellCount == 0U) {
        return;
    }

    constexpr double kMinimumSafeDepthMeters = 1.0e-3;
    const material::MaterialProperties materialProperties =
        material::getMaterialProperties(state.primaryFluidMaterial);
    const double volumetricHeatCapacity =
        materialProperties.referenceDensityKilogramsPerCubicMeter *
        materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const bool applyRadiativeCooling =
        configuration.enableRadiativeCoolingToSpace && (materialProperties.thermalEmissivity > 0.0);

    double jumpRadiatedEnergyJoules = 0.0;
    double instantaneousPowerWatts = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double depth = std::max(state.fluidDepthMeters[cellIndex], kMinimumSafeDepthMeters);
        const double previousDepthEnthalpy = state.depthTemperatureProduct[cellIndex];
        const double previousSpecificEnthalpy = previousDepthEnthalpy / depth;
        const double previousTemperature = state.temperatureKelvin[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];

        double cooledSpecificEnthalpy = previousSpecificEnthalpy;
        if (applyRadiativeCooling) {
            cooledSpecificEnthalpy = material::advanceEnthalpyRadiativeCooling(
                previousSpecificEnthalpy,
                materialProperties,
                depth,
                configuration.spaceBackgroundTemperatureKelvin,
                jumpDurationSeconds
            );
            const double updatedDepthEnthalpy = depth * cooledSpecificEnthalpy;
            const double radiatedDepthEnthalpy = previousDepthEnthalpy - updatedDepthEnthalpy;

            state.depthTemperatureProduct[cellIndex] = updatedDepthEnthalpy;
            state.cumulativeRadiatedDepthTemperature[cellIndex] += radiatedDepthEnthalpy;
            jumpRadiatedEnergyJoules += radiatedDepthEnthalpy * cellArea * volumetricHeatCapacity;
        }

        // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
        const material::PhaseEquilibriumState equilibrium =
            material::equilibratePhaseFromEnthalpy(cooledSpecificEnthalpy, state.primaryFluidMaterial);
        state.temperatureKelvin[cellIndex] = equilibrium.temperatureKelvin;
        state.solidFraction[cellIndex] = equilibrium.solidFraction;
        state.cellMaterialIdentifiers[cellIndex] = equilibrium.effectiveMaterialIdentifier;
        state.temperatureRateKelvinPerSecond[cellIndex] =
            (equilibrium.temperatureKelvin - previousTemperature) / jumpDurationSeconds;

        if (equilibrium.isRheologicallyLocked) {
            state.momentumComponentX[cellIndex] = 0.0;
            state.momentumComponentY[cellIndex] = 0.0;
            state.momentumComponentZ[cellIndex] = 0.0;
        }

        if (applyRadiativeCooling) {
            const double cellOutgoingFlux = material::computeRadiativeHeatFluxWattsPerSquareMeter(
                materialProperties.thermalEmissivity,
                equilibrium.temperatureKelvin,
                configuration.spaceBackgroundTemperatureKelvin
            );
            state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = cellOutgoingFlux;
            instantaneousPowerWatts += cellArea * cellOutgoingFlux;
        }
    }

    state.cumulativeRadiatedEnergyJoules += jumpRadiatedEnergyJoules;
    state.lastInstantaneousRadiatedPowerWatts = instantaneousPowerWatts;
    state.elapsedTimeSeconds += jumpDurationSeconds;
    state.completedStepCount += 1ULL;
}

} // namespace derivean::simulation::planet
