// Cohesive canonical macro-step planetary radiative, continuous solar, 2-layer Rayleigh-Benard mantle convection, and Slice 4.3 differentiation/isostasy jump solver (376 lines).
#include "planet/fn/AdvancePlanetContinuum.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/fn/CrustalDifferentiationAndIsostasy.hpp"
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
    if (state.lowerMantleTemperatureDeltaKelvin.size() < grid.totalCellCount) {
        state.lowerMantleTemperatureDeltaKelvin.resize(grid.totalCellCount, 0.0);
    }
    if (state.broadUpperMantleDeltaKelvin.size() < grid.totalCellCount) {
        state.broadUpperMantleDeltaKelvin.resize(grid.totalCellCount, 0.0);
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
    if (state.scratchLowerMantleFluxAccumulator.size() < grid.totalCellCount) {
        state.scratchLowerMantleFluxAccumulator.resize(grid.totalCellCount, 0.0);
    }
    if (state.scratchBroadMantleFluxAccumulator.size() < grid.totalCellCount) {
        state.scratchBroadMantleFluxAccumulator.resize(grid.totalCellCount, 0.0);
    }
    const bool twoLayerMantleActive = interior::isTwoLayerMantleConvectionActive(interiorConfig);
    const bool applyLateralMantleDiffusion =
        twoLayerMantleActive &&
        (interiorConfig.upperMantleLateralDiffusivitySquareMetersPerSecond > 0.0 ||
         interiorConfig.lowerMantleLateralDiffusivitySquareMetersPerSecond > 0.0 ||
         interiorConfig.broadInhibitionDiffusivitySquareMetersPerSecond > 0.0);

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
            std::fill(
                state.scratchLowerMantleFluxAccumulator.begin(), state.scratchLowerMantleFluxAccumulator.end(), 0.0
            );
            std::fill(
                state.scratchBroadMantleFluxAccumulator.begin(), state.scratchBroadMantleFluxAccumulator.end(), 0.0
            );
            for (const sphere::VoronoiSphereEdge& edge : grid.edges) {
                const std::uint32_t firstIndex = edge.firstCellIndex;
                const std::uint32_t secondIndex = edge.secondCellIndex;
                const double minIncidentArea = std::min(
                    grid.cellAreasSquareMeters[firstIndex],
                    grid.cellAreasSquareMeters[secondIndex]
                );
                const double upperFlux = interior::computePassiveMantleEdgeDiffusiveFlux(
                    interiorConfig.upperMantleLateralDiffusivitySquareMetersPerSecond,
                    state.mantleTemperatureDeltaKelvin[firstIndex],
                    state.mantleTemperatureDeltaKelvin[secondIndex],
                    edge.edgeLengthMeters,
                    edge.centerDistanceMeters,
                    minIncidentArea,
                    stepSeconds
                );
                const double lowerFlux = interior::computePassiveMantleEdgeDiffusiveFlux(
                    interiorConfig.lowerMantleLateralDiffusivitySquareMetersPerSecond,
                    state.lowerMantleTemperatureDeltaKelvin[firstIndex],
                    state.lowerMantleTemperatureDeltaKelvin[secondIndex],
                    edge.edgeLengthMeters,
                    edge.centerDistanceMeters,
                    minIncidentArea,
                    stepSeconds
                );
                const double broadFlux = interior::computePassiveMantleEdgeDiffusiveFlux(
                    interiorConfig.broadInhibitionDiffusivitySquareMetersPerSecond,
                    state.broadUpperMantleDeltaKelvin[firstIndex],
                    state.broadUpperMantleDeltaKelvin[secondIndex],
                    edge.edgeLengthMeters,
                    edge.centerDistanceMeters,
                    minIncidentArea,
                    stepSeconds
                );
                state.scratchMantleFluxAccumulator[firstIndex] -= upperFlux;
                state.scratchMantleFluxAccumulator[secondIndex] += upperFlux;
                state.scratchLowerMantleFluxAccumulator[firstIndex] -= lowerFlux;
                state.scratchLowerMantleFluxAccumulator[secondIndex] += lowerFlux;
                state.scratchBroadMantleFluxAccumulator[firstIndex] -= broadFlux;
                state.scratchBroadMantleFluxAccumulator[secondIndex] += broadFlux;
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

            // Slice 4.1 + 4.2b: 2-layer emergent Rayleigh-Benard mantle convection, 4-isotope radiogenic decay,
            // geothermal / heat-pipe exchange, and Stefan crust growth.
            const double previousConductiveLidMeters = state.crustThicknessMeters[cellIndex];
            if (applyInteriorGeothermal) {
                const double inverseArea = grid.cellInverseAreasPerSquareMeter[cellIndex];
                double upperMantleDeltaKelvin =
                    state.mantleTemperatureDeltaKelvin[cellIndex] +
                    (applyLateralMantleDiffusion ? (stepSeconds * state.scratchMantleFluxAccumulator[cellIndex] * inverseArea) : 0.0);
                double lowerMantleDeltaKelvin =
                    state.lowerMantleTemperatureDeltaKelvin[cellIndex] +
                    (applyLateralMantleDiffusion ? (stepSeconds * state.scratchLowerMantleFluxAccumulator[cellIndex] * inverseArea) : 0.0);
                double broadMantleDeltaKelvin =
                    state.broadUpperMantleDeltaKelvin[cellIndex] +
                    (applyLateralMantleDiffusion ? (stepSeconds * state.scratchBroadMantleFluxAccumulator[cellIndex] * inverseArea) : 0.0);
                if (twoLayerMantleActive) {
                    broadMantleDeltaKelvin = interior::advanceBroadInhibitionRelaxationKelvin(
                        interiorConfig, broadMantleDeltaKelvin, upperMantleDeltaKelvin, stepSeconds
                    );
                    interior::advanceTwoLayerRayleighBenardVerticalExchange(
                        interiorConfig,
                        configuration.surfaceGravityMetersPerSecondSquared,
                        upperMantleDeltaKelvin,
                        lowerMantleDeltaKelvin,
                        broadMantleDeltaKelvin,
                        stepSeconds
                    );
                }
                const material::PhaseEquilibriumState preGeothermalEquilibrium =
                    material::equilibratePhaseFromEnthalpy(updatedSpecificEnthalpy, state.primaryFluidMaterial);
                const interior::InteriorThermalStepResult interiorStep = interior::advanceCellInteriorThermalExchange(
                    interiorConfig,
                    materialProperties,
                    depth,
                    updatedSpecificEnthalpy,
                    preGeothermalEquilibrium.temperatureKelvin,
                    preGeothermalEquilibrium.solidFraction,
                    upperMantleDeltaKelvin,
                    state.crustThicknessMeters[cellIndex],
                    stepRadiogenicMantleDeltaKelvin,
                    minimumSpecificEnthalpy,
                    maximumSpecificEnthalpy,
                    stepSeconds
                );
                updatedSpecificEnthalpy = interiorStep.updatedSurfaceSpecificEnthalpyEquivalentKelvin;
                state.depthTemperatureProduct[cellIndex] = depth * updatedSpecificEnthalpy;
                state.mantleTemperatureDeltaKelvin[cellIndex] = interiorStep.updatedMantleTemperatureDeltaKelvin;
                if (twoLayerMantleActive) {
                    state.lowerMantleTemperatureDeltaKelvin[cellIndex] =
                        lowerMantleDeltaKelvin + interiorStep.radiogenicMantleDeltaTemperatureKelvin;
                    state.broadUpperMantleDeltaKelvin[cellIndex] = broadMantleDeltaKelvin;
                }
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

            // Slice 4.3 (#95): 3-layer Crust / Lithosphere / Asthenosphere separation, emergent differentiation,
            // crust age, and Airy + thermal isostatic topography.
            if (cellIndex < state.chemicalCrustThicknessMeters.size()) {
                const double upperMantleTempKelvin = std::max(
                    interiorConfig.initialMantlePotentialTemperatureKelvin + state.mantleTemperatureDeltaKelvin[cellIndex],
                    interiorConfig.minimumMantleTemperatureKelvin
                );
                const double currentMantleMassDelta =
                    (cellIndex < state.mantleSourceMassDeltaKilogramsPerSquareMeter.size())
                        ? state.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex]
                        : 0.0;
                const double currentMantleFelsicDelta =
                    (cellIndex < state.mantleFelsicMassDeltaKilogramsPerSquareMeter.size())
                        ? state.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex]
                        : 0.0;
                const double currentCrustMass =
                    (cellIndex < state.chemicalCrustMassKilogramsPerSquareMeter.size())
                        ? state.chemicalCrustMassKilogramsPerSquareMeter[cellIndex]
                        : -1.0;
                const interior::CrustalIsostasyStepResult isostasyStep = interior::advanceCrustalDifferentiationAndIsostasy(
                    interiorConfig,
                    state.primaryFluidMaterial,
                    previousConductiveLidMeters,
                    state.crustThicknessMeters[cellIndex],
                    state.chemicalCrustThicknessMeters[cellIndex],
                    state.crustFelsicFraction[cellIndex],
                    state.crustAgeSeconds[cellIndex],
                    state.isostaticElevationMeters[cellIndex],
                    state.bedrockElevationMeters[cellIndex],
                    equilibrium.temperatureKelvin,
                    equilibrium.solidFraction,
                    upperMantleTempKelvin,
                    stepSeconds,
                    currentMantleMassDelta,
                    currentMantleFelsicDelta,
                    currentCrustMass
                );
                state.chemicalCrustThicknessMeters[cellIndex] = isostasyStep.updatedChemicalCrustThicknessMeters;
                if (cellIndex < state.chemicalCrustMassKilogramsPerSquareMeter.size()) {
                    state.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] =
                        isostasyStep.updatedChemicalCrustMassKilogramsPerSquareMeter;
                }
                if (cellIndex < state.mantleSourceMassDeltaKilogramsPerSquareMeter.size()) {
                    state.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex] =
                        isostasyStep.updatedMantleSourceMassDeltaKilogramsPerSquareMeter;
                }
                if (cellIndex < state.mantleFelsicMassDeltaKilogramsPerSquareMeter.size()) {
                    state.mantleFelsicMassDeltaKilogramsPerSquareMeter[cellIndex] =
                        isostasyStep.updatedMantleFelsicMassDeltaKilogramsPerSquareMeter;
                }
                state.crustFelsicFraction[cellIndex] = isostasyStep.updatedCrustFelsicFraction;
                state.crustAgeSeconds[cellIndex] = isostasyStep.updatedCrustAgeSeconds;
                state.lithosphereThicknessMeters[cellIndex] = isostasyStep.updatedLithosphereThicknessMeters;
                state.crustBulkDensityKilogramsPerCubicMeter[cellIndex] =
                    isostasyStep.updatedCrustBulkDensityKilogramsPerCubicMeter;
                state.asthenosphereLog10ViscosityPascalSeconds[cellIndex] =
                    isostasyStep.updatedAsthenosphereLog10ViscosityPascalSeconds;
                state.dynamicTopographyMeters[cellIndex] = isostasyStep.updatedDynamicTopographyMeters;
                state.isostaticElevationMeters[cellIndex] = isostasyStep.updatedIsostaticElevationMeters;
                state.bedrockElevationMeters[cellIndex] = isostasyStep.updatedBedrockElevationMeters;
                if (equilibrium.isRheologicallyLocked && interiorConfig.enableDifferentiationAndIsostasy) {
                    state.cellMaterialIdentifiers[cellIndex] = isostasyStep.resolvedSolidLithology;
                }
            }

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
