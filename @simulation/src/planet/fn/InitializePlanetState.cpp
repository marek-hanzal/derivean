#include "planet/fn/InitializePlanetState.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/initialization/fn/InitializePlanetAtmosphere.hpp"
#include "planet/initialization/fn/InitializePlanetBalance.hpp"
#include "planet/initialization/fn/InitializePlanetCellInterior.hpp"
#include "planet/initialization/fn/SeedInitialMantleTemperature.hpp"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <numbers>

namespace derivean::simulation::planet {

namespace {

struct ImpactWaveMode {
    math::Vector3Double axisDirection;
    double waveNumber = 1.0;
    double phaseOffsetRadians = 0.0;
    double amplitudeWeight = 0.0;
};

std::array<ImpactWaveMode, 6> buildSeededWaveModes(std::uint64_t seedValue, std::uint64_t saltValue) noexcept {
    std::array<ImpactWaveMode, 6> modes{};
    constexpr std::array<double, 6> waveNumbers = {2.0, 3.0, 4.0, 5.0, 7.0, 9.0};
    constexpr std::array<double, 6> weights = {0.42, 0.28, 0.18, 0.14, 0.09, 0.06};

    for (std::uint64_t modeIndex = 0; modeIndex < modes.size(); ++modeIndex) {
        const std::uint64_t baseHashIndex = saltValue + modeIndex * 16ULL;
        const double rawX = math::sampleDeterministicSignedUnit(seedValue, baseHashIndex + 1ULL);
        const double rawY = math::sampleDeterministicSignedUnit(seedValue, baseHashIndex + 2ULL);
        const double rawZ = math::sampleDeterministicSignedUnit(seedValue, baseHashIndex + 3ULL);
        const double rawPhase = math::sampleDeterministicSignedUnit(seedValue, baseHashIndex + 4ULL);

        math::Vector3Double direction = math::normalizeVector(math::Vector3Double{rawX, rawY, rawZ});
        if (math::computeVectorLengthSquared(direction) < 0.5) {
            direction = math::Vector3Double{1.0, 0.0, 0.0};
        }
        modes[modeIndex] = ImpactWaveMode{
            direction,
            waveNumbers[modeIndex],
            rawPhase * std::numbers::pi,
            weights[modeIndex],
        };
    }
    return modes;
}

} // namespace

PlanetState initializePlanetState(
    const sphere::VoronoiSphereGrid& grid,
    const PlanetConfiguration& configuration
) {
    // Validate the configured production Pass DAG invariants on startup.
    const auto productionPlan = pipeline::compileProductionSimulationPlan(configuration);
    assert(productionPlan.isValid);
    (void)productionPlan;

    PlanetState state{};
    const std::uint32_t totalCellCount = grid.totalCellCount;
    state.primaryFluidMaterial = configuration.primaryFluidMaterial;

    state.fluidDepthMeters.resize(totalCellCount, configuration.referenceFluidDepthMeters);
    state.bedrockElevationMeters.resize(totalCellCount, 0.0);
    state.momentumComponentX.resize(totalCellCount, 0.0);
    state.momentumComponentY.resize(totalCellCount, 0.0);
    state.momentumComponentZ.resize(totalCellCount, 0.0);
    state.depthTemperatureProduct.resize(totalCellCount, 0.0);
    state.temperatureKelvin.resize(totalCellCount, configuration.initialMeanTemperatureKelvin);
    state.solidFraction.resize(totalCellCount, 0.0);
    state.cellMaterialIdentifiers.resize(totalCellCount, configuration.primaryFluidMaterial);
    state.depthRateMetersPerSecond.resize(totalCellCount, 0.0);
    state.temperatureRateKelvinPerSecond.resize(totalCellCount, 0.0);
    state.outgoingLongwaveFluxWattsPerSquareMeter.resize(totalCellCount, 0.0);
    state.cumulativeRadiatedDepthTemperature.resize(totalCellCount, 0.0);
    state.incomingShortwaveFluxWattsPerSquareMeter.resize(totalCellCount, 0.0);
    state.cumulativeAbsorbedSolarDepthTemperature.resize(totalCellCount, 0.0);
    state.mantleTemperatureDeltaKelvin.resize(totalCellCount, 0.0);
    state.lowerMantleTemperatureDeltaKelvin.resize(totalCellCount, 0.0);
    state.broadUpperMantleDeltaKelvin.resize(totalCellCount, 0.0);
    state.crustThicknessMeters.resize(totalCellCount, 0.0);
    state.basalGeothermalFluxWattsPerSquareMeter.resize(totalCellCount, 0.0);
    state.cumulativeRadiogenicMantleDeltaKelvin.resize(totalCellCount, 0.0);
    state.cumulativeGeothermalDepthTemperature.resize(totalCellCount, 0.0);
    state.chemicalCrustThicknessMeters.resize(totalCellCount, 0.0);
    state.chemicalCrustMassKilogramsPerSquareMeter.resize(totalCellCount, 0.0);
    state.mantleSourceMassDeltaKilogramsPerSquareMeter.resize(totalCellCount, 0.0);
    state.mantleFelsicMassDeltaKilogramsPerSquareMeter.resize(totalCellCount, 0.0);
    state.upperMantleDepletedMeltMassKilogramsPerSquareMeter.resize(totalCellCount, -1.0);
    state.upperMantleReplenishedFertileFraction.resize(totalCellCount, 0.0);
    state.upperMantleReplenishedDepletedMeltMassKilogramsPerSquareMeter.resize(totalCellCount, 0.0);
    state.crustFelsicFraction.resize(totalCellCount, 0.0);
    state.crustAgeSeconds.resize(totalCellCount, 0.0);
    state.lithosphereThicknessMeters.resize(totalCellCount, 0.0);
    state.crustBulkDensityKilogramsPerCubicMeter.resize(
        totalCellCount,
        configuration.interiorConfiguration.mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter
    );
    state.asthenosphereLog10ViscosityPascalSeconds.resize(totalCellCount, 22.29);
    state.dynamicTopographyMeters.resize(totalCellCount, 0.0);
    state.isostaticElevationMeters.resize(totalCellCount, 0.0);

    const auto elevationModes = buildSeededWaveModes(configuration.randomSeed, 100ULL);
    const auto temperatureModes = buildSeededWaveModes(configuration.randomSeed, 500ULL);

    const auto mantleTemperatureDeltas = seedInitialMantleTemperature(grid, configuration);

    double areaWeightedElevationSum = 0.0;
    std::vector<double> rawElevationPerturbations(totalCellCount, 0.0);

    for (std::uint32_t cellIndex = 0; cellIndex < totalCellCount; ++cellIndex) {
        const math::Vector3Double& direction = grid.cellDirections[cellIndex];
        double elevationSignal = 0.0;
        for (const ImpactWaveMode& mode : elevationModes) {
            const double projectedCoordinate = math::computeDotProduct(direction, mode.axisDirection);
            elevationSignal += mode.amplitudeWeight * std::cos(mode.waveNumber * projectedCoordinate + mode.phaseOffsetRadians);
        }
        rawElevationPerturbations[cellIndex] = elevationSignal * configuration.initialWaveAmplitudeMeters;
        areaWeightedElevationSum += rawElevationPerturbations[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
    }

    const double meanElevationPerturbation = areaWeightedElevationSum / grid.totalSurfaceAreaSquareMeters;
    const material::MaterialIdentifier thermodynamicMaterial =
        material::resolveThermodynamicMaterialIdentifier(configuration.primaryFluidMaterial);
    const material::MaterialProperties materialProperties =
        material::getMaterialProperties(thermodynamicMaterial);

    double totalVolumeCubicMeters = 0.0;
    double totalDepthTemperatureVolume = 0.0;
    double initialRadiatedPowerWatts = 0.0;
    double initialGeothermalPowerWatts = 0.0;
    const bool isMoltenSilicateRegime = material::isMoltenMaterial(configuration.primaryFluidMaterial);

    for (std::uint32_t cellIndex = 0; cellIndex < totalCellCount; ++cellIndex) {
        const math::Vector3Double& direction = grid.cellDirections[cellIndex];
        const double depthMeters = std::max(
            1.0,
            configuration.referenceFluidDepthMeters + rawElevationPerturbations[cellIndex] - meanElevationPerturbation
        );

        double temperatureSignal = 0.0;
        for (const ImpactWaveMode& mode : temperatureModes) {
            const double projectedCoordinate = math::computeDotProduct(direction, mode.axisDirection);
            temperatureSignal += mode.amplitudeWeight * std::sin(mode.waveNumber * projectedCoordinate + mode.phaseOffsetRadians);
        }
        const double temperatureKelvin = std::clamp(
            configuration.initialMeanTemperatureKelvin + temperatureSignal * configuration.initialTemperatureAnomalyKelvin,
            configuration.minimumTemperatureKelvin,
            configuration.maximumTemperatureKelvin
        );

        const double specificEnthalpyEquivalentKelvin =
            material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, configuration.primaryFluidMaterial);
        const material::PhaseEquilibriumState equilibrium =
            material::equilibratePhaseFromEnthalpy(specificEnthalpyEquivalentKelvin, configuration.primaryFluidMaterial);

        state.fluidDepthMeters[cellIndex] = depthMeters;
        state.depthTemperatureProduct[cellIndex] = depthMeters * specificEnthalpyEquivalentKelvin;
        state.temperatureKelvin[cellIndex] = equilibrium.temperatureKelvin;
        state.solidFraction[cellIndex] = equilibrium.solidFraction;
        state.cellMaterialIdentifiers[cellIndex] = equilibrium.effectiveMaterialIdentifier;

        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const material::MaterialProperties opticalMaterialProperties =
            material::getMaterialProperties(equilibrium.effectiveMaterialIdentifier);
        const double cellOutgoingFlux = configuration.enableRadiativeCoolingToSpace
            ? material::computeRadiativeHeatFluxWattsPerSquareMeter(
                  opticalMaterialProperties.thermalEmissivity,
                  equilibrium.temperatureKelvin,
                  configuration.spaceBackgroundTemperatureKelvin
              )
            : 0.0;
        state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = cellOutgoingFlux;
        initialRadiatedPowerWatts += cellArea * cellOutgoingFlux;

        const double initialGeothermalFlux = initializePlanetCellInterior(
            state,
            cellIndex,
            configuration.interiorConfiguration,
            mantleTemperatureDeltas,
            equilibrium,
            isMoltenSilicateRegime
        );
        initialGeothermalPowerWatts += cellArea * initialGeothermalFlux;

        totalVolumeCubicMeters += cellArea * depthMeters;
        totalDepthTemperatureVolume += cellArea * depthMeters * specificEnthalpyEquivalentKelvin;
    }

    initializePlanetAtmosphere(grid, configuration, state, initialRadiatedPowerWatts);

    initializePlanetBalance(
        state, configuration, materialProperties, grid.totalSurfaceAreaSquareMeters, totalVolumeCubicMeters,
        totalDepthTemperatureVolume, initialRadiatedPowerWatts, initialGeothermalPowerWatts
    );
    return state;
}

} // namespace derivean::simulation::planet
