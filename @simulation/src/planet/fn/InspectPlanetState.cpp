// Planet readback diagnostics share field definitions across the global reduction, cell inspector, and continuous sampler (537 lines).
#include "planet/fn/InspectPlanetState.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/fn/InteriorProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/ComputeElevationHistogram.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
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

    if (state.initialTotalFluidMassKilograms > 0.0) {
        diagnostics.relativeMassDrift =
            (diagnostics.totalFluidMassKilograms - state.initialTotalFluidMassKilograms) /
            state.initialTotalFluidMassKilograms;
    }
    if (state.initialTotalThermalEnergyJoules > 0.0) {
        diagnostics.relativeThermalEnergyDrift =
            (diagnostics.totalThermalEnergyJoules - state.initialTotalThermalEnergyJoules) /
            state.initialTotalThermalEnergyJoules;
        const double surfaceAndRadiationDeltaJoules =
            (diagnostics.totalThermalEnergyJoules - state.initialTotalThermalEnergyJoules) +
            diagnostics.totalRadiatedEnergyJoules -
            diagnostics.totalAbsorbedSolarEnergyJoules;
        if ((interiorConfig.enableInteriorGeothermalHeat || interiorConfig.enableRadiogenicDecay) &&
            state.initialTotalMantleEnergyJoules > 0.0) {
            const double coupledResidualJoules =
                surfaceAndRadiationDeltaJoules +
                diagnostics.totalMantleEnergyDeltaJoules -
                diagnostics.totalRadiogenicEnergyJoules;
            diagnostics.relativeEnergyBudgetDrift =
                coupledResidualJoules / (state.initialTotalThermalEnergyJoules + state.initialTotalMantleEnergyJoules);
        } else {
            diagnostics.relativeEnergyBudgetDrift =
                surfaceAndRadiationDeltaJoules / state.initialTotalThermalEnergyJoules;
        }
    }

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

PlanetCellSample samplePlanetCellByIndex(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    std::uint32_t cellIndex
) noexcept {
    const std::uint32_t clampedIndex = std::min(cellIndex, grid.totalCellCount - 1U);
    const math::Vector3Double& unitDirection = grid.cellDirections[clampedIndex];
    const sphere::GeographicCoordinatesDegrees geographic =
        sphere::computeGeographicCoordinatesDegrees(unitDirection);

    const double depth = state.fluidDepthMeters[clampedIndex];
    const double bedrock = state.bedrockElevationMeters[clampedIndex];
    const double temperature = state.temperatureKelvin[clampedIndex];
    const double inverseDepth = 1.0 / std::max(depth, 1.0e-6);

    const math::Vector3Double velocityVector{
        state.momentumComponentX[clampedIndex] * inverseDepth,
        state.momentumComponentY[clampedIndex] * inverseDepth,
        state.momentumComponentZ[clampedIndex] * inverseDepth,
    };

    const double cellSolidFraction =
        (clampedIndex < state.solidFraction.size()) ? state.solidFraction[clampedIndex] : 0.0;
    const material::MaterialIdentifier cellMaterial =
        (clampedIndex < state.cellMaterialIdentifiers.size())
            ? state.cellMaterialIdentifiers[clampedIndex]
            : state.primaryFluidMaterial;

    PlanetCellSample sample{};
    sample.cellIndex = clampedIndex;
    sample.polygonVertexCount = grid.cellPolygonVertexCounts[clampedIndex];
    sample.materialIdentifier = cellMaterial;
    sample.latitudeDegrees = geographic.latitudeDegrees;
    sample.longitudeDegrees = geographic.longitudeDegrees;
    sample.unitDirection = unitDirection;
    sample.cellAreaSquareMeters = grid.cellAreasSquareMeters[clampedIndex];
    sample.fluidDepthMeters = depth;
    sample.bedrockElevationMeters = bedrock;
    sample.surfaceElevationOffsetMeters = (bedrock + depth) - configuration.referenceFluidDepthMeters;
    sample.temperatureKelvin = temperature;
    sample.solidFraction = cellSolidFraction;
    sample.densityKilogramsPerCubicMeter = material::computeMaterialDensityKilogramsPerCubicMeter(
        cellMaterial,
        temperature
    );
    sample.viscosityPascalSeconds = material::computeSuspensionDynamicViscosityPascalSeconds(
        state.primaryFluidMaterial,
        temperature,
        cellSolidFraction
    );
    sample.flowSpeedMetersPerSecond = math::computeVectorLength(velocityVector);
    sample.flowEastMetersPerSecond = math::computeDotProduct(velocityVector, grid.cellEastTangents[clampedIndex]);
    sample.flowNorthMetersPerSecond = math::computeDotProduct(velocityVector, grid.cellNorthTangents[clampedIndex]);
    sample.depthRateMetersPerSecond = state.depthRateMetersPerSecond[clampedIndex];
    sample.temperatureRateKelvinPerSecond = state.temperatureRateKelvinPerSecond[clampedIndex];
    sample.outgoingLongwaveFluxWattsPerSquareMeter =
        (clampedIndex < state.outgoingLongwaveFluxWattsPerSquareMeter.size())
            ? state.outgoingLongwaveFluxWattsPerSquareMeter[clampedIndex]
            : 0.0;
    sample.mantleTemperatureKelvin =
        configuration.interiorConfiguration.initialMantlePotentialTemperatureKelvin +
        ((clampedIndex < state.mantleTemperatureDeltaKelvin.size())
             ? state.mantleTemperatureDeltaKelvin[clampedIndex]
             : 0.0);
    sample.crustThicknessMeters =
        (clampedIndex < state.crustThicknessMeters.size()) ? state.crustThicknessMeters[clampedIndex] : 0.0;
    sample.basalGeothermalFluxWattsPerSquareMeter =
        (clampedIndex < state.basalGeothermalFluxWattsPerSquareMeter.size())
            ? state.basalGeothermalFluxWattsPerSquareMeter[clampedIndex]
            : 0.0;
    sample.chemicalCrustThicknessMeters =
        (clampedIndex < state.chemicalCrustThicknessMeters.size())
            ? state.chemicalCrustThicknessMeters[clampedIndex]
            : 0.0;
    sample.crustFelsicFraction =
        (clampedIndex < state.crustFelsicFraction.size()) ? state.crustFelsicFraction[clampedIndex] : 0.0;
    sample.crustAgeSeconds =
        (clampedIndex < state.crustAgeSeconds.size()) ? state.crustAgeSeconds[clampedIndex] : 0.0;
    sample.lithosphereThicknessMeters =
        (clampedIndex < state.lithosphereThicknessMeters.size())
            ? state.lithosphereThicknessMeters[clampedIndex]
            : sample.crustThicknessMeters;
    sample.crustBulkDensityKilogramsPerCubicMeter =
        (clampedIndex < state.crustBulkDensityKilogramsPerCubicMeter.size())
            ? state.crustBulkDensityKilogramsPerCubicMeter[clampedIndex]
            : configuration.interiorConfiguration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter;
    sample.asthenosphereLog10ViscosityPascalSeconds =
        (clampedIndex < state.asthenosphereLog10ViscosityPascalSeconds.size())
            ? state.asthenosphereLog10ViscosityPascalSeconds[clampedIndex]
            : 22.29;
    return sample;
}

PlanetCellSample samplePlanetAtDirection(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection
) noexcept {
    const std::uint32_t cellIndex = sphere::locateVoronoiCell(grid, math::normalizeVector(unitDirection));
    return samplePlanetCellByIndex(grid, configuration, state, cellIndex);
}

namespace {

material::MaterialIdentifier resolveSampledMaterial(
    material::MaterialIdentifier selectedMaterial,
    material::MaterialIdentifier primaryMaterial,
    const material::PhaseEquilibriumState& equilibrium
) noexcept {
    using material::MaterialIdentifier;
    const auto selectedBase = material::extractBaseMaterial(selectedMaterial);
    const auto primaryBase = material::extractBaseMaterial(primaryMaterial);
    if (selectedBase == primaryBase || primaryBase == MaterialIdentifier::Water || primaryBase == MaterialIdentifier::Ice) {
        return equilibrium.effectiveMaterialIdentifier;
    }
    if (!material::isMoltenMaterial(material::resolveThermodynamicMaterialIdentifier(primaryMaterial))) {
        return selectedMaterial;
    }
    if (equilibrium.isRheologicallyLocked) {
        if (selectedBase != MaterialIdentifier::Water && selectedBase != MaterialIdentifier::Ice &&
            selectedBase != MaterialIdentifier::SilicateMagma &&
            material::getMaterialProperties(selectedBase).rheologyModel == material::RheologyModel::RigidSolid) {
            return selectedBase;
        }
    } else if (material::isMoltenMaterial(material::resolveThermodynamicMaterialIdentifier(selectedBase))) {
        return material::makeMoltenMaterial(selectedBase);
    }
    return equilibrium.effectiveMaterialIdentifier;
}

PlanetContinuousSample interpolateFromDelaunayLocation(
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const sphere::DelaunayBarycentricLocation& location,
    const math::Vector3Double& unitDirection
) noexcept {
    const auto [firstCellIndex, secondCellIndex, thirdCellIndex] = location.vertexCellIndices;
    const auto [firstWeight, secondWeight, thirdWeight] = location.barycentricWeights;
    const auto interpolate = [&](const std::vector<double>& field) noexcept {
        return firstWeight * field[firstCellIndex] + secondWeight * field[secondCellIndex] +
               thirdWeight * field[thirdCellIndex];
    };
    const auto interpolateOptional = [&](const std::vector<double>& field, double fallback) noexcept {
        return (firstCellIndex < field.size() && secondCellIndex < field.size() && thirdCellIndex < field.size())
            ? interpolate(field)
            : fallback;
    };
    const auto interpolateRate = [&](const std::vector<double>& field) noexcept -> std::optional<double> {
        const double rate = interpolateOptional(field, std::numeric_limits<double>::quiet_NaN());
        return std::isfinite(rate) ? std::optional{rate} : std::nullopt;
    };

    // A material label comes from the dominant corner, with its GPU table slot breaking
    // ties, as in WorldSurfaceVertex.slang. Enthalpy continues to interpolate across the triangle.
    const auto readMaterial = [&state](std::uint32_t cellIndex) {
        return cellIndex < state.cellMaterialIdentifiers.size()
            ? state.cellMaterialIdentifiers[cellIndex] : state.primaryFluidMaterial;
    };
    auto materialIdentifier = readMaterial(firstCellIndex);
    double greatestWeight = firstWeight;
    for (std::size_t cornerIndex = 1; cornerIndex < location.vertexCellIndices.size(); ++cornerIndex) {
        const double weight = location.barycentricWeights[cornerIndex];
        if (weight < greatestWeight) {
            continue;
        }
        const auto candidate = readMaterial(location.vertexCellIndices[cornerIndex]);
        if (weight > greatestWeight ||
            material::computeGpuMaterialTableIndex(candidate) < material::computeGpuMaterialTableIndex(materialIdentifier)) {
            materialIdentifier = candidate;
            greatestWeight = weight;
        }
    }

    const double depth = interpolate(state.fluidDepthMeters);
    const double bedrock = interpolate(state.bedrockElevationMeters);

    // Interpolate conserved column enthalpy (h * theta) directly so phase boundaries and
    // isothermal latent-heat plateaus never lose or invent thermal energy across handoff (#78).
    // Sample the actual wet depth and use zero raw specific enthalpy on dry columns, as in the GPU landing patch.
    const double columnEnthalpyEquivalentKelvinMeters = interpolate(state.depthTemperatureProduct);
    const double specificEnthalpyEquivalentKelvin =
        depth > 0.0 ? columnEnthalpyEquivalentKelvinMeters / depth : 0.0;
    const material::PhaseEquilibriumState equilibrium =
        material::equilibratePhaseFromEnthalpy(specificEnthalpyEquivalentKelvin, state.primaryFluidMaterial);

    // Sample conserved column momentum in the common planet frame before projecting at the query direction.
    const math::Vector3Double columnMomentum{
        interpolate(state.momentumComponentX),
        interpolate(state.momentumComponentY),
        interpolate(state.momentumComponentZ),
    };
    math::Vector3Double eastTangent{};
    math::Vector3Double northTangent{};
    sphere::computeGeographicEastNorthTangents(unitDirection, eastTangent, northTangent);
    const double momentumDepthMeters = std::max(depth, 1.0e-6);
    const double flowEast = math::computeDotProduct(columnMomentum, eastTangent) / momentumDepthMeters;
    const double flowNorth = math::computeDotProduct(columnMomentum, northTangent) / momentumDepthMeters;
    const double crustThickness = interpolateOptional(state.crustThicknessMeters, 0.0);

    return PlanetContinuousSample{
        .materialIdentifier = resolveSampledMaterial(materialIdentifier, state.primaryFluidMaterial, equilibrium),
        .fluidDepthMeters = depth,
        .bedrockElevationMeters = bedrock,
        .surfaceElevationOffsetMeters = (bedrock + depth) - configuration.referenceFluidDepthMeters,
        .temperatureKelvin = equilibrium.temperatureKelvin,
        .specificEnthalpyEquivalentKelvin = specificEnthalpyEquivalentKelvin,
        .columnEnthalpyEquivalentKelvinMeters = columnEnthalpyEquivalentKelvinMeters,
        .solidFraction = equilibrium.solidFraction,
        .flowEastMetersPerSecond = flowEast,
        .flowNorthMetersPerSecond = flowNorth,
        .flowSpeedMetersPerSecond = std::hypot(flowEast, flowNorth),
        .depthRateMetersPerSecond = interpolateRate(state.depthRateMetersPerSecond),
        .temperatureRateKelvinPerSecond = interpolateRate(state.temperatureRateKelvinPerSecond),
        .mantleTemperatureDeltaKelvin = interpolateOptional(state.mantleTemperatureDeltaKelvin, 0.0),
        .crustThicknessMeters = crustThickness,
        .chemicalCrustThicknessMeters = interpolateOptional(state.chemicalCrustThicknessMeters, 0.0),
        .crustFelsicFraction = interpolateOptional(state.crustFelsicFraction, 0.0),
        .lithosphereThicknessMeters = interpolateOptional(state.lithosphereThicknessMeters, crustThickness),
        .crustAgeSeconds = interpolateOptional(state.crustAgeSeconds, 0.0),
    };
}

} // namespace

PlanetContinuousSample samplePlanetContinuousAtDirection(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection
) noexcept {
    const sphere::DelaunayBarycentricLocation location =
        sphere::locateDelaunayBarycentric(grid, unitDirection);
    return interpolateFromDelaunayLocation(configuration, state, location, unitDirection);
}

PlanetContinuousSample samplePlanetContinuousWithHint(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration,
    const PlanetState& state,
    const math::Vector3Double& unitDirection,
    std::uint32_t& hintTriangleIndex
) noexcept {
    const sphere::DelaunayBarycentricLocation location =
        sphere::locateDelaunayBarycentricWithHint(grid, unitDirection, hintTriangleIndex);
    return interpolateFromDelaunayLocation(configuration, state, location, unitDirection);
}

} // namespace derivean::simulation::planet
