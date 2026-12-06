// Cohesive deterministic SCVT planet initializer: seeded waves, surface temperatures, zero-mean mantle convection/plumes, and initial crust (280 lines).
#include "planet/fn/InitializePlanetState.hpp"

#include "interior/fn/InteriorThermalEngine.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/fn/RadiativeTransfer.hpp"
#include "math/fn/DeterministicHash.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"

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
    // Validate the canonical planet step and radiative-jump Pass DAG invariants on startup.
    const auto planetStepGraph = pipeline::buildCanonicalPlanetStepGraph();
    const auto radiativeJumpGraph = pipeline::buildCanonicalRadiativeJumpGraph();
    assert(planetStepGraph.isValid && radiativeJumpGraph.isValid);
    (void)planetStepGraph;
    (void)radiativeJumpGraph;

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
    state.mantleConvectivePotentialKelvin.resize(totalCellCount, 0.0);
    state.crustThicknessMeters.resize(totalCellCount, 0.0);
    state.basalGeothermalFluxWattsPerSquareMeter.resize(totalCellCount, 0.0);
    state.cumulativeRadiogenicMantleDeltaKelvin.resize(totalCellCount, 0.0);
    state.cumulativeGeothermalDepthTemperature.resize(totalCellCount, 0.0);

    state.scratchVelocityX.resize(totalCellCount, 0.0);
    state.scratchVelocityY.resize(totalCellCount, 0.0);
    state.scratchVelocityZ.resize(totalCellCount, 0.0);
    state.scratchWaveSpeedMetersPerSecond.resize(totalCellCount, 0.0);
    state.scratchHydrostaticPressure.resize(totalCellCount, 0.0);
    state.scratchDepthFluxAccumulator.resize(totalCellCount, 0.0);
    state.scratchEnthalpyFluxAccumulator.resize(totalCellCount, 0.0);
    state.scratchMomentumFluxX.resize(totalCellCount, 0.0);
    state.scratchMomentumFluxY.resize(totalCellCount, 0.0);
    state.scratchMomentumFluxZ.resize(totalCellCount, 0.0);
    state.scratchMantleFluxAccumulator.resize(totalCellCount, 0.0);

    const auto elevationModes = buildSeededWaveModes(configuration.randomSeed, 100ULL);
    const auto temperatureModes = buildSeededWaveModes(configuration.randomSeed, 500ULL);
    const auto mantleConvectionModes = buildSeededWaveModes(configuration.randomSeed, 900ULL);

    const auto& interiorConfig = configuration.interiorConfiguration;
    std::vector<double> rawMantleAnomalies(totalCellCount, 0.0);
    double areaWeightedMantleAnomalySum = 0.0;
    if (interiorConfig.enableInteriorGeothermalHeat && interiorConfig.enableMantleConvectionAndPlumes) {
        std::vector<math::Vector3Double> plumeAxes;
        plumeAxes.reserve(interiorConfig.initialMantlePlumeCount);
        for (std::uint32_t plumeIndex = 0U; plumeIndex < interiorConfig.initialMantlePlumeCount; ++plumeIndex) {
            const std::uint64_t baseHash = 1300ULL + static_cast<std::uint64_t>(plumeIndex) * 16ULL;
            math::Vector3Double axis = math::normalizeVector(math::Vector3Double{
                math::sampleDeterministicSignedUnit(configuration.randomSeed, baseHash + 1ULL),
                math::sampleDeterministicSignedUnit(configuration.randomSeed, baseHash + 2ULL),
                math::sampleDeterministicSignedUnit(configuration.randomSeed, baseHash + 3ULL),
            });
            if (math::computeVectorLengthSquared(axis) < 0.5) {
                axis = math::Vector3Double{0.0, 1.0, 0.0};
            }
            plumeAxes.push_back(axis);
        }

        const double inverseTwoSigmaSquared =
            1.0 / (2.0 * std::max(interiorConfig.plumeAngularRadiusRadians, 0.02) *
                   std::max(interiorConfig.plumeAngularRadiusRadians, 0.02));
        for (std::uint32_t cellIndex = 0U; cellIndex < totalCellCount; ++cellIndex) {
            const math::Vector3Double& direction = grid.cellDirections[cellIndex];
            double convectiveSignal = 0.0;
            for (const ImpactWaveMode& mode : mantleConvectionModes) {
                const double projected = math::computeDotProduct(direction, mode.axisDirection);
                convectiveSignal += mode.amplitudeWeight * std::cos(mode.waveNumber * projected + mode.phaseOffsetRadians);
            }
            double plumeExcess = 0.0;
            for (const math::Vector3Double& plumeAxis : plumeAxes) {
                const double cosineAngle = std::clamp(math::computeDotProduct(direction, plumeAxis), -1.0, 1.0);
                const double angularDistance = std::acos(cosineAngle);
                plumeExcess = std::max(
                    plumeExcess,
                    interiorConfig.plumeExcessTemperatureKelvin *
                        std::exp(-angularDistance * angularDistance * inverseTwoSigmaSquared)
                );
            }
            rawMantleAnomalies[cellIndex] =
                convectiveSignal * interiorConfig.initialMantleAnomalyAmplitudeKelvin + plumeExcess;
            areaWeightedMantleAnomalySum += rawMantleAnomalies[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
        }
    }
    const double meanMantleAnomaly = (grid.totalSurfaceAreaSquareMeters > 0.0)
        ? (areaWeightedMantleAnomalySum / grid.totalSurfaceAreaSquareMeters)
        : 0.0;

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
    const material::MaterialProperties materialProperties =
        material::getMaterialProperties(configuration.primaryFluidMaterial);

    double totalVolumeCubicMeters = 0.0;
    double totalDepthTemperatureVolume = 0.0;
    double initialRadiatedPowerWatts = 0.0;
    double initialGeothermalPowerWatts = 0.0;
    const bool isMoltenSilicateRegime = material::isMoltenMaterial(configuration.primaryFluidMaterial);
    const double mantleArealHeatCapacity =
        interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interiorConfig);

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
        const double cellOutgoingFlux = configuration.enableRadiativeCoolingToSpace
            ? material::computeRadiativeHeatFluxWattsPerSquareMeter(
                  materialProperties.thermalEmissivity,
                  equilibrium.temperatureKelvin,
                  configuration.spaceBackgroundTemperatureKelvin
              )
            : 0.0;
        state.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] = cellOutgoingFlux;
        initialRadiatedPowerWatts += cellArea * cellOutgoingFlux;

        const double cellMantleDeltaKelvin =
            (interiorConfig.enableInteriorGeothermalHeat && interiorConfig.enableMantleConvectionAndPlumes)
                ? (rawMantleAnomalies[cellIndex] - meanMantleAnomaly)
                : 0.0;
        const double cellMantleTemperatureKelvin = std::max(
            interiorConfig.initialMantlePotentialTemperatureKelvin + cellMantleDeltaKelvin,
            interiorConfig.minimumMantleTemperatureKelvin
        );
        const double initialCrustMeters = interior::resolveInitialCrustThicknessMeters(
            interiorConfig,
            cellMantleTemperatureKelvin,
            equilibrium.temperatureKelvin,
            equilibrium.solidFraction,
            isMoltenSilicateRegime
        );
        const double initialGeothermalFlux = interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
            interiorConfig,
            cellMantleTemperatureKelvin,
            equilibrium.temperatureKelvin,
            initialCrustMeters
        );
        state.mantleTemperatureDeltaKelvin[cellIndex] = cellMantleDeltaKelvin;
        state.mantleConvectivePotentialKelvin[cellIndex] = cellMantleDeltaKelvin;
        state.crustThicknessMeters[cellIndex] = initialCrustMeters;
        state.basalGeothermalFluxWattsPerSquareMeter[cellIndex] = initialGeothermalFlux;
        initialGeothermalPowerWatts += cellArea * initialGeothermalFlux;

        totalVolumeCubicMeters += cellArea * depthMeters;
        totalDepthTemperatureVolume += cellArea * depthMeters * specificEnthalpyEquivalentKelvin;
    }

    state.lastInstantaneousRadiatedPowerWatts = initialRadiatedPowerWatts;
    state.lastInstantaneousGeothermalPowerWatts = initialGeothermalPowerWatts;
    const double initialPlanetaryAgeSeconds = configuration.astronomyConfiguration.initialEpochAgeSeconds;
    const double initialRadiogenicSpecificPower =
        interiorConfig.enableInteriorGeothermalHeat
            ? interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfig, initialPlanetaryAgeSeconds)
            : 0.0;
    const double totalMantleMassKilograms =
        grid.totalSurfaceAreaSquareMeters *
        interiorConfig.mantleReferenceDensityKilogramsPerCubicMeter *
        interiorConfig.mantleEffectiveThermalThicknessMeters;
    state.lastInstantaneousRadiogenicPowerWatts = totalMantleMassKilograms * initialRadiogenicSpecificPower;

    state.initialTotalFluidMassKilograms =
        totalVolumeCubicMeters * materialProperties.referenceDensityKilogramsPerCubicMeter;
    state.initialTotalThermalEnergyJoules =
        totalDepthTemperatureVolume *
        materialProperties.referenceDensityKilogramsPerCubicMeter *
        materialProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    state.initialTotalMantleEnergyJoules =
        grid.totalSurfaceAreaSquareMeters *
        mantleArealHeatCapacity *
        interiorConfig.initialMantlePotentialTemperatureKelvin;

    return state;
}

} // namespace derivean::simulation::planet
