#include "planet/fn/AdvancePlanetContinuum.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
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
    const material::PhaseEquilibriumState moltenSample =
        material::equilibratePhaseFromEnthalpy(
            material::computeSpecificEnthalpyEquivalentKelvin(
                std::max(materialProperties.liquidusTemperatureKelvin, 300.0) + 100.0,
                state.primaryFluidMaterial
            ),
            state.primaryFluidMaterial
        );
    const material::PhaseEquilibriumState lockedSample =
        material::equilibratePhaseFromEnthalpy(
            std::max(10.0, materialProperties.solidusTemperatureKelvin - 50.0),
            state.primaryFluidMaterial
        );
    const double liquidSurfaceAlbedo =
        material::computeSurfaceSolarAlbedo(material::getMaterialProperties(moltenSample.effectiveMaterialIdentifier));
    const double solidSurfaceAlbedo =
        material::computeSurfaceSolarAlbedo(material::getMaterialProperties(lockedSample.effectiveMaterialIdentifier));

    const double volumetricHeatCapacity =
        materialProperties.referenceDensityKilogramsPerCubicMeter *
        materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const bool applyRadiativeCooling =
        configuration.enableRadiativeCoolingToSpace && (materialProperties.thermalEmissivity > 0.0);
    const bool applySolarInsolation =
        applyRadiativeCooling && configuration.astronomyConfiguration.enableSolarInsolation;

    if (state.incomingShortwaveFluxWattsPerSquareMeter.size() < grid.totalCellCount) {
        state.incomingShortwaveFluxWattsPerSquareMeter.resize(grid.totalCellCount, 0.0);
    }
    if (state.cumulativeAbsorbedSolarDepthTemperature.size() < grid.totalCellCount) {
        state.cumulativeAbsorbedSolarDepthTemperature.resize(grid.totalCellCount, 0.0);
    }

    // Advance via canonical deterministic macro-step quanta (<= 1/12 year seasonal steps for deep time,
    // <= 6 h diurnal steps for <= 1 d) so 1x(+10y) == 10x(+1y) and orbital time-warp are bit-identical (#80, #83).
    double remainingSeconds = jumpDurationSeconds;
    while (remainingSeconds > 1.0e-9) {
        const double stepSeconds =
            astronomy::computeCanonicalMacroStepQuantumSeconds(configuration.astronomyConfiguration, remainingSeconds);
        const double stepStartSeconds = state.elapsedTimeSeconds;

        double stepRadiatedEnergyJoules = 0.0;
        double stepAbsorbedSolarEnergyJoules = 0.0;
        double instantaneousPowerWatts = 0.0;
        double instantaneousSolarPowerWatts = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double depth = std::max(state.fluidDepthMeters[cellIndex], kMinimumSafeDepthMeters);
            const double previousDepthEnthalpy = state.depthTemperatureProduct[cellIndex];
            const double previousSpecificEnthalpy = previousDepthEnthalpy / depth;
            const double previousTemperature = state.temperatureKelvin[cellIndex];
            const double cellArea = grid.cellAreasSquareMeters[cellIndex];

            double updatedSpecificEnthalpy = previousSpecificEnthalpy;
            double cellMeanAbsorbedFlux = 0.0;
            if (applyRadiativeCooling) {
                const double cellIncidentFlux = applySolarInsolation
                    ? astronomy::computeIntervalIncidentSolarFluxWattsPerSquareMeter(
                          configuration.astronomyConfiguration,
                          grid.cellDirections[cellIndex],
                          stepStartSeconds,
                          stepSeconds
                      )
                    : 0.0;
                const material::NetRadiativeBalanceResult balance =
                    material::advanceEnthalpyPhaseCoupledRadiativeBalance(
                        previousSpecificEnthalpy,
                        materialProperties,
                        depth,
                        cellIncidentFlux,
                        liquidSurfaceAlbedo,
                        solidSurfaceAlbedo,
                        configuration.spaceBackgroundTemperatureKelvin,
                        stepSeconds
                    );
                updatedSpecificEnthalpy = balance.updatedSpecificEnthalpyEquivalentKelvin;
                const double updatedDepthEnthalpy = depth * updatedSpecificEnthalpy;
                const double absorbedDepthEnthalpy = depth * balance.absorbedSolarEnthalpyEquivalentKelvin;
                const double radiatedDepthEnthalpy = depth * balance.radiatedEnthalpyEquivalentKelvin;

                state.depthTemperatureProduct[cellIndex] = updatedDepthEnthalpy;
                state.cumulativeAbsorbedSolarDepthTemperature[cellIndex] += absorbedDepthEnthalpy;
                state.cumulativeRadiatedDepthTemperature[cellIndex] += radiatedDepthEnthalpy;
                stepAbsorbedSolarEnergyJoules += absorbedDepthEnthalpy * cellArea * volumetricHeatCapacity;
                stepRadiatedEnergyJoules += radiatedDepthEnthalpy * cellArea * volumetricHeatCapacity;
                cellMeanAbsorbedFlux = (absorbedDepthEnthalpy * volumetricHeatCapacity) / std::max(stepSeconds, 1.0e-12);
                state.incomingShortwaveFluxWattsPerSquareMeter[cellIndex] = cellMeanAbsorbedFlux;
                instantaneousSolarPowerWatts += cellArea * cellMeanAbsorbedFlux;
            } else {
                state.incomingShortwaveFluxWattsPerSquareMeter[cellIndex] = 0.0;
            }

            // Mandatory Equilibration pass: derive true T, solidFraction, and material phase from conserved enthalpy.
            const material::PhaseEquilibriumState equilibrium =
                material::equilibratePhaseFromEnthalpy(updatedSpecificEnthalpy, state.primaryFluidMaterial);
            state.temperatureKelvin[cellIndex] = equilibrium.temperatureKelvin;
            state.solidFraction[cellIndex] = equilibrium.solidFraction;
            state.cellMaterialIdentifiers[cellIndex] = equilibrium.effectiveMaterialIdentifier;
            state.temperatureRateKelvinPerSecond[cellIndex] =
                (equilibrium.temperatureKelvin - previousTemperature) / std::max(stepSeconds, 1.0e-12);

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

        state.cumulativeRadiatedEnergyJoules += stepRadiatedEnergyJoules;
        state.lastInstantaneousRadiatedPowerWatts = instantaneousPowerWatts;
        state.cumulativeAbsorbedSolarEnergyJoules += stepAbsorbedSolarEnergyJoules;
        state.lastInstantaneousAbsorbedSolarPowerWatts = instantaneousSolarPowerWatts;
        state.elapsedTimeSeconds += stepSeconds;
        state.completedStepCount += 1ULL;
        remainingSeconds -= stepSeconds;
    }
}

} // namespace derivean::simulation::planet
