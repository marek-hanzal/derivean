// Cohesive reduction of one coherent planet snapshot into extrema, mass, energy, and astronomy telemetry (308 lines).
#include "planet/atmosphere/fn/AtmosphereDiagnosticsClosure.hpp"
#include "planet/diagnostics/fn/ComputePlanetAtmosphereDiagnostics.hpp"
#include "planet/diagnostics/type/CellMechanicalEnergy.hpp"
#include "planet/diagnostics/fn/ComputeCellMechanicalEnergy.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/type/PlanetaryAstronomyState.hpp"
#include "time/type/SimulationClock.hpp"
#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/ComputeElevationHistogram.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::simulation::planet {

PlanetDiagnostics computePlanetDiagnostics(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state
) noexcept {
    PlanetDiagnostics diagnostics{};
    const time::SimulationClock resolvedElapsedClock =
        time::resolveSynchronizedSimulationClock(state.elapsedSimulationClock, state.elapsedTimeSeconds);
    diagnostics.elapsedSimulationClock = resolvedElapsedClock;
    diagnostics.elapsedTimeSeconds = time::toTotalSeconds(resolvedElapsedClock);
    diagnostics.completedStepCount = state.completedStepCount;
    diagnostics.courantFriedrichsLewyNumber = state.lastCourantFriedrichsLewyNumber;

    diagnostics.minimumDepthMeters = std::numeric_limits<double>::max();
    diagnostics.maximumDepthMeters = std::numeric_limits<double>::lowest();
    diagnostics.minimumTemperatureKelvin = std::numeric_limits<double>::max();
    diagnostics.maximumTemperatureKelvin = std::numeric_limits<double>::lowest();

    const material::MaterialIdentifier thermodynamicMaterial =
        material::resolveThermodynamicMaterialIdentifier(state.primaryFluidMaterial);
    const material::MaterialProperties materialProperties =
        material::getMaterialProperties(thermodynamicMaterial);
    const double referenceDensity = materialProperties.referenceDensityKilogramsPerCubicMeter;
    const double specificHeat = materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double gravity = configuration.surfaceGravityMetersPerSecondSquared;
    const double referenceDepth = configuration.referenceFluidDepthMeters;

    double totalVolumeCubicMeters = 0.0;
    double totalDepthEnthalpyVolume = 0.0;
    double totalDepthTemperatureVolume = 0.0;
    double totalDepthSolidFractionVolume = 0.0;
    double totalPotentialEnergyJoules = 0.0;
    double totalKineticEnergyJoules = 0.0;
    double totalMantleDeltaTemperatureArea = 0.0;
    double totalRadiogenicDeltaTemperatureArea = 0.0;
    double totalCrustThicknessArea = 0.0;
    double minimumUpperMantleDeltaKelvin = std::numeric_limits<double>::max();
    double maximumUpperMantleDeltaKelvin = std::numeric_limits<double>::lowest();
    double minimumCrustThicknessMeters = std::numeric_limits<double>::max();
    double maximumCrustThicknessMeters = 0.0;
    double totalGeothermalPowerWatts = 0.0;
    double minimumBedrockMeters = std::numeric_limits<double>::max();
    double maximumBedrockMeters = std::numeric_limits<double>::lowest();
    double totalChemicalCrustArea = 0.0;
    double maximumChemicalCrustMeters = 0.0;
    double totalLithosphereArea = 0.0;
    double maximumLithosphereMeters = 0.0;
    double minimumCrustDensity = std::numeric_limits<double>::max();
    double maximumCrustDensity = std::numeric_limits<double>::lowest();
    double maximumFelsicFraction = 0.0;
    double totalCrustAgeArea = 0.0;
    double maximumCrustAgeSeconds = 0.0;
    double maximumBasalGeothermalFlux = grid.totalCellCount == 0U ? 0.0 : std::numeric_limits<double>::lowest();
    double totalCrustMantleMassResidualKilograms = 0.0;

    const auto& interiorConfig = configuration.interiorConfiguration;
    const bool twoLayerMantleActive =
        interior::isTwoLayerMantleConvectionActive(interiorConfig) &&
        state.lowerMantleTemperatureDeltaKelvin.size() >= grid.totalCellCount;
    const double upperFraction = interior::computeActiveUpperMantleHeatCapacityFraction(interiorConfig);
    const double lowerFraction = 1.0 - upperFraction;

    for (std::uint32_t cellIndex = 0; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double depth = state.fluidDepthMeters[cellIndex];
        const double bedrock = state.bedrockElevationMeters[cellIndex];
        const double temperature = state.temperatureKelvin[cellIndex];
        const double cellSolidFraction =
            (cellIndex < state.solidFraction.size()) ? state.solidFraction[cellIndex] : 0.0;
        const double inverseDepth = 1.0 / std::max(depth, 1.0e-6);

        const double velocityX = state.momentumComponentX[cellIndex] * inverseDepth;
        const double velocityY = state.momentumComponentY[cellIndex] * inverseDepth;
        const double velocityZ = state.momentumComponentZ[cellIndex] * inverseDepth;
        const double flowSpeedSquared = velocityX * velocityX + velocityY * velocityY + velocityZ * velocityZ;
        const double flowSpeed = std::sqrt(flowSpeedSquared);

        const CellMechanicalEnergy cellMechanicalEnergy = computeCellMechanicalEnergy(
            cellArea,
            referenceDensity,
            gravity,
            referenceDepth,
            depth,
            bedrock,
            state.momentumComponentX[cellIndex],
            state.momentumComponentY[cellIndex],
            state.momentumComponentZ[cellIndex]
        );
        totalVolumeCubicMeters += cellArea * depth;
        totalDepthEnthalpyVolume += cellArea * state.depthTemperatureProduct[cellIndex];
        totalDepthTemperatureVolume += cellArea * depth * temperature;
        totalDepthSolidFractionVolume += cellArea * depth * cellSolidFraction;
        totalPotentialEnergyJoules += cellMechanicalEnergy.availablePotentialEnergyJoules;
        totalKineticEnergyJoules += cellMechanicalEnergy.kineticEnergyJoules;

        const double cellUpperMantleDeltaKelvin =
            (cellIndex < state.mantleTemperatureDeltaKelvin.size()) ? state.mantleTemperatureDeltaKelvin[cellIndex] : 0.0;
        const double cellCombinedMantleDeltaKelvin = twoLayerMantleActive
            ? (upperFraction * cellUpperMantleDeltaKelvin +
               lowerFraction * state.lowerMantleTemperatureDeltaKelvin[cellIndex])
            : cellUpperMantleDeltaKelvin;
        const double cellRadiogenicDeltaKelvin =
            (cellIndex < state.cumulativeRadiogenicMantleDeltaKelvin.size())
                ? state.cumulativeRadiogenicMantleDeltaKelvin[cellIndex]
                : 0.0;
        const double cellCrustMeters =
            (cellIndex < state.crustThicknessMeters.size()) ? state.crustThicknessMeters[cellIndex] : 0.0;
        const double cellGeothermalFlux =
            (cellIndex < state.basalGeothermalFluxWattsPerSquareMeter.size())
                ? state.basalGeothermalFluxWattsPerSquareMeter[cellIndex]
                : 0.0;
        totalMantleDeltaTemperatureArea += cellArea * cellCombinedMantleDeltaKelvin;
        totalRadiogenicDeltaTemperatureArea += cellArea * cellRadiogenicDeltaKelvin;
        totalCrustThicknessArea += cellArea * cellCrustMeters;
        minimumUpperMantleDeltaKelvin = std::min(minimumUpperMantleDeltaKelvin, cellUpperMantleDeltaKelvin);
        maximumUpperMantleDeltaKelvin = std::max(maximumUpperMantleDeltaKelvin, cellUpperMantleDeltaKelvin);
        minimumCrustThicknessMeters = std::min(minimumCrustThicknessMeters, cellCrustMeters);
        maximumCrustThicknessMeters = std::max(maximumCrustThicknessMeters, cellCrustMeters);
        totalGeothermalPowerWatts += cellArea * cellGeothermalFlux;
        maximumBasalGeothermalFlux = std::max(maximumBasalGeothermalFlux, cellGeothermalFlux);

        minimumBedrockMeters = std::min(minimumBedrockMeters, bedrock);
        maximumBedrockMeters = std::max(maximumBedrockMeters, bedrock);
        const double cellChemCrust =
            (cellIndex < state.chemicalCrustThicknessMeters.size()) ? state.chemicalCrustThicknessMeters[cellIndex] : 0.0;
        const double cellLith =
            (cellIndex < state.lithosphereThicknessMeters.size()) ? state.lithosphereThicknessMeters[cellIndex] : cellCrustMeters;
        const double cellFelsic =
            (cellIndex < state.crustFelsicFraction.size()) ? state.crustFelsicFraction[cellIndex] : 0.0;
        const double cellAge =
            (cellIndex < state.crustAgeSeconds.size()) ? state.crustAgeSeconds[cellIndex] : 0.0;
        const double cellCrustDensity =
            (cellIndex < state.crustBulkDensityKilogramsPerCubicMeter.size())
                ? state.crustBulkDensityKilogramsPerCubicMeter[cellIndex]
                : interior::computeCrustBulkDensityKilogramsPerCubicMeter(interiorConfig, cellFelsic);
        const double cellCrustMass =
            (cellIndex < state.chemicalCrustMassKilogramsPerSquareMeter.size())
                ? state.chemicalCrustMassKilogramsPerSquareMeter[cellIndex]
                : (cellChemCrust * cellCrustDensity);
        const double cellMantleMassDelta =
            (cellIndex < state.mantleSourceMassDeltaKilogramsPerSquareMeter.size())
                ? state.mantleSourceMassDeltaKilogramsPerSquareMeter[cellIndex]
                : 0.0;
        totalChemicalCrustArea += cellArea * cellChemCrust;
        maximumChemicalCrustMeters = std::max(maximumChemicalCrustMeters, cellChemCrust);
        totalLithosphereArea += cellArea * cellLith;
        maximumLithosphereMeters = std::max(maximumLithosphereMeters, cellLith);
        minimumCrustDensity = std::min(minimumCrustDensity, cellCrustDensity);
        maximumCrustDensity = std::max(maximumCrustDensity, cellCrustDensity);
        maximumFelsicFraction = std::max(maximumFelsicFraction, cellFelsic);
        totalCrustAgeArea += cellArea * cellAge;
        maximumCrustAgeSeconds = std::max(maximumCrustAgeSeconds, cellAge);
        totalCrustMantleMassResidualKilograms += cellArea * (cellCrustMass + cellMantleMassDelta);

        diagnostics.minimumDepthMeters = std::min(diagnostics.minimumDepthMeters, depth);
        diagnostics.maximumDepthMeters = std::max(diagnostics.maximumDepthMeters, depth);
        diagnostics.minimumTemperatureKelvin = std::min(diagnostics.minimumTemperatureKelvin, temperature);
        diagnostics.maximumTemperatureKelvin = std::max(diagnostics.maximumTemperatureKelvin, temperature);
        diagnostics.maximumFlowSpeedMetersPerSecond = std::max(diagnostics.maximumFlowSpeedMetersPerSecond, flowSpeed);
    }

    const double mantleArealHeatCapacity =
        interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interiorConfig);
    const double totalMantleMassKilograms =
        grid.totalSurfaceAreaSquareMeters *
        interiorConfig.mantleReferenceDensityKilogramsPerCubicMeter *
        interiorConfig.mantleEffectiveThermalThicknessMeters;
    const double currentPlanetaryAgeSeconds =
        configuration.astronomyConfiguration.initialEpochAgeSeconds + state.elapsedTimeSeconds;

    diagnostics.totalFluidMassKilograms = totalVolumeCubicMeters * referenceDensity;
    diagnostics.totalThermalEnergyJoules = totalDepthEnthalpyVolume * referenceDensity * specificHeat;
    diagnostics.totalRadiatedEnergyJoules = state.cumulativeRadiatedEnergyJoules;
    diagnostics.instantaneousRadiatedPowerWatts = state.lastInstantaneousRadiatedPowerWatts;
    diagnostics.totalAbsorbedSolarEnergyJoules = state.cumulativeAbsorbedSolarEnergyJoules;
    diagnostics.instantaneousAbsorbedSolarPowerWatts = state.lastInstantaneousAbsorbedSolarPowerWatts;
    diagnostics.totalMantleEnergyDeltaJoules = mantleArealHeatCapacity * totalMantleDeltaTemperatureArea;
    diagnostics.totalMantleThermalEnergyJoules =
        state.initialTotalMantleEnergyJoules + diagnostics.totalMantleEnergyDeltaJoules;
    diagnostics.totalRadiogenicEnergyJoules = mantleArealHeatCapacity * totalRadiogenicDeltaTemperatureArea;
    diagnostics.instantaneousRadiogenicPowerWatts = totalMantleMassKilograms *
        interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(
            interiorConfig, currentPlanetaryAgeSeconds
        );
    diagnostics.instantaneousGeothermalPowerWatts = totalGeothermalPowerWatts;
    diagnostics.minimumUpperMantleTemperatureKelvin =
        interiorConfig.initialMantlePotentialTemperatureKelvin +
        ((grid.totalCellCount > 0U) ? minimumUpperMantleDeltaKelvin : 0.0);
    diagnostics.meanWholeMantleTemperatureKelvin =
        interiorConfig.initialMantlePotentialTemperatureKelvin +
        (grid.totalSurfaceAreaSquareMeters > 0.0
             ? (totalMantleDeltaTemperatureArea / grid.totalSurfaceAreaSquareMeters)
             : 0.0);
    diagnostics.maximumUpperMantleTemperatureKelvin =
        interiorConfig.initialMantlePotentialTemperatureKelvin +
        ((grid.totalCellCount > 0U) ? maximumUpperMantleDeltaKelvin : 0.0);
    diagnostics.minimumCrustThicknessMeters = (grid.totalCellCount > 0U) ? minimumCrustThicknessMeters : 0.0;
    diagnostics.meanCrustThicknessMeters =
        (grid.totalSurfaceAreaSquareMeters > 0.0) ? (totalCrustThicknessArea / grid.totalSurfaceAreaSquareMeters) : 0.0;
    diagnostics.maximumCrustThicknessMeters = maximumCrustThicknessMeters;
    diagnostics.meanBasalGeothermalFluxWattsPerSquareMeter =
        (grid.totalSurfaceAreaSquareMeters > 0.0) ? (totalGeothermalPowerWatts / grid.totalSurfaceAreaSquareMeters) : 0.0;
    diagnostics.minimumBedrockElevationMeters = (grid.totalCellCount > 0U) ? minimumBedrockMeters : 0.0;
    diagnostics.maximumBedrockElevationMeters = (grid.totalCellCount > 0U) ? maximumBedrockMeters : 0.0;
    diagnostics.meanChemicalCrustThicknessMeters =
        (grid.totalSurfaceAreaSquareMeters > 0.0) ? (totalChemicalCrustArea / grid.totalSurfaceAreaSquareMeters) : 0.0;
    diagnostics.maximumChemicalCrustThicknessMeters = maximumChemicalCrustMeters;
    diagnostics.meanLithosphereThicknessMeters =
        (grid.totalSurfaceAreaSquareMeters > 0.0) ? (totalLithosphereArea / grid.totalSurfaceAreaSquareMeters) : 0.0;
    diagnostics.maximumLithosphereThicknessMeters = maximumLithosphereMeters;
    diagnostics.minimumCrustBulkDensityKilogramsPerCubicMeter =
        (grid.totalCellCount > 0U) ? minimumCrustDensity : interiorConfig.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter;
    diagnostics.maximumCrustBulkDensityKilogramsPerCubicMeter =
        (grid.totalCellCount > 0U) ? maximumCrustDensity : interiorConfig.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter;
    diagnostics.maximumCrustFelsicFraction = maximumFelsicFraction;
    diagnostics.meanCrustAgeSeconds =
        (grid.totalSurfaceAreaSquareMeters > 0.0) ? (totalCrustAgeArea / grid.totalSurfaceAreaSquareMeters) : 0.0;
    diagnostics.maximumCrustAgeSeconds = maximumCrustAgeSeconds;
    diagnostics.maximumBasalGeothermalFluxWattsPerSquareMeter = maximumBasalGeothermalFlux;
    const double totalInitialUpperMantleSourceMassKg =
        grid.totalSurfaceAreaSquareMeters * interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(interiorConfig);
    diagnostics.relativeCrustMantleMassDrift = (totalInitialUpperMantleSourceMassKg > 0.0)
        ? (totalCrustMantleMassResidualKilograms / totalInitialUpperMantleSourceMassKg)
        : 0.0;
    diagnostics.elevationHistogram = computePlanetElevationHistogram(grid, configuration, state);
    diagnostics.totalMechanicalEnergyJoules = totalPotentialEnergyJoules + totalKineticEnergyJoules;
    populatePlanetAtmosphereDiagnostics(grid, configuration, state, referenceDensity * specificHeat, diagnostics);

    if (state.initialTotalFluidMassKilograms > 0.0) {
        diagnostics.relativeMassDrift =
            (diagnostics.totalFluidMassKilograms - state.initialTotalFluidMassKilograms) /
            state.initialTotalFluidMassKilograms;
    }
    if (state.initialTotalThermalEnergyJoules > 0.0) {
        diagnostics.relativeThermalEnergyDrift =
            (diagnostics.totalThermalEnergyJoules - state.initialTotalThermalEnergyJoules) /
            state.initialTotalThermalEnergyJoules;
    }
    const CoupledPlanetaryEnergyBudgetInput energyBudgetInput{
        configuration.physicsToggles.enablePlanetaryAtmosphere,
        interiorConfig.enableInteriorGeothermalHeat || interiorConfig.enableRadiogenicDecay,
        diagnostics.totalThermalEnergyJoules,
        state.initialTotalThermalEnergyJoules,
        diagnostics.totalLowerAtmosphereThermalEnergyJoules,
        state.initialTotalLowerAtmosphereThermalEnergyJoules,
        diagnostics.totalUpperAtmosphereThermalEnergyJoules,
        state.initialTotalUpperAtmosphereThermalEnergyJoules,
        diagnostics.totalMantleEnergyDeltaJoules,
        state.initialTotalMantleEnergyJoules,
        diagnostics.totalRadiatedEnergyJoules,
        diagnostics.totalAbsorbedSolarEnergyJoules,
        diagnostics.totalRadiogenicEnergyJoules,
        diagnostics.totalOutgassedAtmosphereEnergyJoules,
        diagnostics.totalAtmosphereKineticEnergyJoules,
        state.initialTotalAtmosphereKineticEnergyJoules,
        diagnostics.totalAtmosphereSurfaceGeopotentialEnergyJoules,
        state.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules,
        diagnostics.totalOutgassedAtmosphereSurfaceGeopotentialEnergyJoules,
        diagnostics.totalAtmosphereSurfaceGeopotentialWorkJoules,
    };
    diagnostics.relativeEnergyBudgetDrift = computeCoupledPlanetaryEnergyBudgetDrift(energyBudgetInput);

    const astronomy::PlanetaryAstronomyState astronomyState =
        astronomy::evaluatePlanetaryAstronomy(configuration.astronomyConfiguration, resolvedElapsedClock);
    diagnostics.solarConstantWattsPerSquareMeter = astronomyState.solarConstantWattsPerSquareMeter;
    diagnostics.solarDaySeconds = astronomyState.solarDaySeconds;
    diagnostics.earthMoonDistanceMeters = astronomyState.earthMoonDistanceMeters;
    diagnostics.solarDeclinationDegrees = astronomyState.solarDeclinationRadians * (180.0 / std::numbers::pi);
    diagnostics.sunDirectionUnit = astronomyState.sunDirectionUnit;

    diagnostics.meanDepthMeters = totalVolumeCubicMeters / grid.totalSurfaceAreaSquareMeters;
    diagnostics.meanTemperatureKelvin = totalDepthTemperatureVolume / std::max(totalVolumeCubicMeters, 1.0e-9);
    diagnostics.meanSolidFraction = totalDepthSolidFractionVolume / std::max(totalVolumeCubicMeters, 1.0e-9);
    return diagnostics;
}

} // namespace derivean::simulation::planet
