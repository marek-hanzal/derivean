// Cohesive canonical macro-step planetary radiative, continuous solar, lateral mantle diffusion, and plume/crust jump solver (271 lines).
#include "planet/fn/AdvancePlanetContinuum.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/fn/InteriorThermalEngine.hpp"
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
    const bool applyInteriorGeothermal = configuration.interiorConfiguration.enableInteriorGeothermalHeat;
    const auto& interiorConfig = configuration.interiorConfiguration;
    const double mantleArealHeatCapacity =
        interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interiorConfig);
    const double minimumSpecificEnthalpy = std::min(
        configuration.spaceBackgroundTemperatureKelvin,
        material::computeSpecificEnthalpyEquivalentKelvin(
            configuration.minimumTemperatureKelvin, state.primaryFluidMaterial
        )
    );
    const double maximumSpecificEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(
        configuration.maximumTemperatureKelvin, state.primaryFluidMaterial
    );

    if (state.incomingShortwaveFluxWattsPerSquareMeter.size() < grid.totalCellCount) {
        state.incomingShortwaveFluxWattsPerSquareMeter.resize(grid.totalCellCount, 0.0);
    }
    if (state.cumulativeAbsorbedSolarDepthTemperature.size() < grid.totalCellCount) {
        state.cumulativeAbsorbedSolarDepthTemperature.resize(grid.totalCellCount, 0.0);
    }
    if (state.mantleTemperatureDeltaKelvin.size() < grid.totalCellCount) {
        state.mantleTemperatureDeltaKelvin.resize(grid.totalCellCount, 0.0);
    }
    if (state.crustThicknessMeters.size() < grid.totalCellCount) {
        state.crustThicknessMeters.resize(grid.totalCellCount, 0.0);
    }
    if (state.basalGeothermalFluxWattsPerSquareMeter.size() < grid.totalCellCount) {
        state.basalGeothermalFluxWattsPerSquareMeter.resize(grid.totalCellCount, 0.0);
    }
    if (state.cumulativeRadiogenicMantleDeltaKelvin.size() < grid.totalCellCount) {
        state.cumulativeRadiogenicMantleDeltaKelvin.resize(grid.totalCellCount, 0.0);
    }
    if (state.cumulativeGeothermalDepthTemperature.size() < grid.totalCellCount) {
        state.cumulativeGeothermalDepthTemperature.resize(grid.totalCellCount, 0.0);
    }
    if (state.scratchMantleFluxAccumulator.size() < grid.totalCellCount) {
        state.scratchMantleFluxAccumulator.resize(grid.totalCellCount, 0.0);
    }
    const bool applyLateralMantleDiffusion =
        applyInteriorGeothermal &&
        interiorConfig.enableMantleConvectionAndPlumes &&
        (interiorConfig.mantleLateralConvectiveDiffusivitySquareMetersPerSecond > 0.0 ||
         interiorConfig.mantleConvectiveReturnDiffusivitySquareMetersPerSecond > 0.0);
    const bool hasConvectivePotentials =
        state.mantleConvectivePotentialKelvin.size() >= grid.totalCellCount;

    // Advance via canonical deterministic macro-step quanta (<= 1/12 year seasonal steps for deep time,
    // <= 6 h diurnal steps for <= 1 d) so 1x(+10y) == 10x(+1y) and orbital time-warp are bit-identical (#80, #83).
    double remainingSeconds = jumpDurationSeconds;
    while (remainingSeconds > 1.0e-9) {
        const double stepSeconds =
            astronomy::computeCanonicalMacroStepQuantumSeconds(configuration.astronomyConfiguration, remainingSeconds);
        const double stepStartSeconds = state.elapsedTimeSeconds;
        const double startPlanetaryAgeSeconds =
            configuration.astronomyConfiguration.initialEpochAgeSeconds + stepStartSeconds;
        const double stepRadiogenicMantleDeltaKelvin = applyInteriorGeothermal
            ? interior::computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
                  interiorConfig, startPlanetaryAgeSeconds, stepSeconds
              )
            : 0.0;

        if (applyLateralMantleDiffusion) {
            std::fill(state.scratchMantleFluxAccumulator.begin(), state.scratchMantleFluxAccumulator.end(), 0.0);
            for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
                const std::uint32_t firstIndex = edge.firstCellIndex;
                const std::uint32_t secondIndex = edge.secondCellIndex;
                const double minIncidentArea = std::min(
                    grid.cellAreasSquareMeters[firstIndex],
                    grid.cellAreasSquareMeters[secondIndex]
                );
                const double mantleHeatFlux = interior::computeLateralMantleEdgeHeatFlux(
                    interiorConfig,
                    state.mantleTemperatureDeltaKelvin[firstIndex],
                    state.mantleTemperatureDeltaKelvin[secondIndex],
                    hasConvectivePotentials ? state.mantleConvectivePotentialKelvin[firstIndex] : 0.0,
                    hasConvectivePotentials ? state.mantleConvectivePotentialKelvin[secondIndex] : 0.0,
                    edge.edgeLengthMeters,
                    edge.centerDistanceMeters,
                    minIncidentArea,
                    stepSeconds
                );
                state.scratchMantleFluxAccumulator[firstIndex] -= mantleHeatFlux;
                state.scratchMantleFluxAccumulator[secondIndex] += mantleHeatFlux;
            }
        }

        double stepRadiatedEnergyJoules = 0.0;
        double stepAbsorbedSolarEnergyJoules = 0.0;
        double stepRadiogenicEnergyJoules = 0.0;
        double instantaneousPowerWatts = 0.0;
        double instantaneousSolarPowerWatts = 0.0;
        double instantaneousGeothermalPowerWatts = 0.0;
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

            // Slice 4.1: Coupled mantle reservoir, 4-isotope radiogenic decay, geothermal exchange, and crust growth.
            if (applyInteriorGeothermal) {
                const double diffusedMantleDeltaKelvin =
                    state.mantleTemperatureDeltaKelvin[cellIndex] +
                    (applyLateralMantleDiffusion
                         ? (stepSeconds * state.scratchMantleFluxAccumulator[cellIndex] *
                            grid.cellInverseAreasPerSquareMeter[cellIndex])
                         : 0.0);
                const material::PhaseEquilibriumState preGeothermalEquilibrium =
                    material::equilibratePhaseFromEnthalpy(updatedSpecificEnthalpy, state.primaryFluidMaterial);
                const interior::InteriorThermalStepResult interiorStep = interior::advanceCellInteriorThermalExchange(
                    interiorConfig,
                    materialProperties,
                    depth,
                    updatedSpecificEnthalpy,
                    preGeothermalEquilibrium.temperatureKelvin,
                    preGeothermalEquilibrium.solidFraction,
                    diffusedMantleDeltaKelvin,
                    state.crustThicknessMeters[cellIndex],
                    stepRadiogenicMantleDeltaKelvin,
                    minimumSpecificEnthalpy,
                    maximumSpecificEnthalpy,
                    stepSeconds
                );
                updatedSpecificEnthalpy = interiorStep.updatedSurfaceSpecificEnthalpyEquivalentKelvin;
                state.depthTemperatureProduct[cellIndex] = depth * updatedSpecificEnthalpy;
                state.mantleTemperatureDeltaKelvin[cellIndex] = interiorStep.updatedMantleTemperatureDeltaKelvin;
                state.crustThicknessMeters[cellIndex] = interiorStep.updatedCrustThicknessMeters;
                state.basalGeothermalFluxWattsPerSquareMeter[cellIndex] = interiorStep.basalGeothermalFluxWattsPerSquareMeter;
                state.cumulativeRadiogenicMantleDeltaKelvin[cellIndex] +=
                    interiorStep.radiogenicMantleDeltaTemperatureKelvin;
                state.cumulativeGeothermalDepthTemperature[cellIndex] +=
                    depth * interiorStep.geothermalSurfaceDeltaEnthalpyEquivalentKelvin;
                stepRadiogenicEnergyJoules +=
                    cellArea * mantleArealHeatCapacity * interiorStep.radiogenicMantleDeltaTemperatureKelvin;
                instantaneousGeothermalPowerWatts += cellArea * interiorStep.basalGeothermalFluxWattsPerSquareMeter;
            } else {
                state.basalGeothermalFluxWattsPerSquareMeter[cellIndex] = 0.0;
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
        state.cumulativeRadiogenicEnergyJoules += stepRadiogenicEnergyJoules;
        state.lastInstantaneousGeothermalPowerWatts = instantaneousGeothermalPowerWatts;
        const double endPlanetaryAgeSeconds =
            configuration.astronomyConfiguration.initialEpochAgeSeconds + stepStartSeconds + stepSeconds;
        state.lastInstantaneousRadiogenicPowerWatts = applyInteriorGeothermal
            ? (grid.totalSurfaceAreaSquareMeters *
               interiorConfig.mantleReferenceDensityKilogramsPerCubicMeter *
               interiorConfig.mantleEffectiveThermalThicknessMeters *
               interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfig, endPlanetaryAgeSeconds))
            : 0.0;
        state.elapsedTimeSeconds += stepSeconds;
        state.completedStepCount += 1ULL;
        remainingSeconds -= stepSeconds;
    }
}

} // namespace derivean::simulation::planet
