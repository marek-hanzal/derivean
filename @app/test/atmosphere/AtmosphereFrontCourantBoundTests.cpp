#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

struct FrontCourantCaseResult {
    bool succeeded = false;
    bool allFinitePositive = false;
    double stepOneCourantNumber = 0.0;
    double multiStepNoReadbackCourantNumber = 0.0;
    double maximumWindSpeedMetersPerSecond = 0.0;
    double relativeMassDrift = 0.0;
    double relativeEnergyDrift = 0.0;
};

struct FrontCourantSpecification {
    double northernLowerMass = 0.0;
    double northernUpperMass = 0.0;
    double northernTemperatureKelvin = 0.0;
    double southernLowerMass = 0.0;
    double southernUpperMass = 0.0;
    double southernTemperatureKelvin = 0.0;
    bool runMultiStepWithoutReadback = false;
};

engine::world::SimulationWorldState buildFrontCourantWorld(const FrontCourantSpecification& specification) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 38491ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.enableInteriorGeothermalHeat = false;
    options.enableRadiogenicDecay = false;
    const double minimumInitialTemperature =
        std::min(specification.northernTemperatureKelvin, specification.southernTemperatureKelvin);
    const double maximumInitialTemperature =
        std::max(specification.northernTemperatureKelvin, specification.southernTemperatureKelvin);
    options.initialMeanTemperatureKelvin = minimumInitialTemperature;
    options.referenceFluidDepthMeters = 10.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    options.atmosphereConfiguration.surfaceMomentumDragCoefficient = 0.0;
    options.atmosphereConfiguration.orographicDragCoefficient = 0.0;
    options.atmosphereConfiguration.upperLayerRayleighDampingTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.verticalMassExchangeTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.verticalMomentumMixingTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = minimumInitialTemperature;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = minimumInitialTemperature;
    options.atmosphereConfiguration.maximumAtmosphereTemperatureKelvin = std::max(3200.0, 2.0 * maximumInitialTemperature);

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    worldState.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    worldState.planetConfiguration.astronomyConfiguration.presentSiderealAngularVelocityRadiansPerSecond = 0.0;

    const auto& grid = worldState.planetGrid;
    const auto& configuration = worldState.planetConfiguration;
    const double specificHeatCapacity =
        configuration.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    const double surfaceGravity = configuration.surfaceGravityMetersPerSecondSquared;
    double totalLowerThermalJoules = 0.0;
    double totalUpperThermalJoules = 0.0;
    double totalSurfaceGeopotentialJoules = 0.0;
    double totalMassKilograms = 0.0;
    auto& initial = worldState.initialPlanetState;
    std::fill(initial.bedrockElevationMeters.begin(), initial.bedrockElevationMeters.end(), 0.0);
    std::fill(initial.fluidDepthMeters.begin(), initial.fluidDepthMeters.end(), 10.0);
    std::fill(initial.atmosphereLowerLayerMomentumComponentX.begin(), initial.atmosphereLowerLayerMomentumComponentX.end(), 0.0);
    std::fill(initial.atmosphereLowerLayerMomentumComponentY.begin(), initial.atmosphereLowerLayerMomentumComponentY.end(), 0.0);
    std::fill(initial.atmosphereLowerLayerMomentumComponentZ.begin(), initial.atmosphereLowerLayerMomentumComponentZ.end(), 0.0);
    std::fill(initial.atmosphereUpperLayerMomentumComponentX.begin(), initial.atmosphereUpperLayerMomentumComponentX.end(), 0.0);
    std::fill(initial.atmosphereUpperLayerMomentumComponentY.begin(), initial.atmosphereUpperLayerMomentumComponentY.end(), 0.0);
    std::fill(initial.atmosphereUpperLayerMomentumComponentZ.begin(), initial.atmosphereUpperLayerMomentumComponentZ.end(), 0.0);

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const bool isNorthernHemisphere = (grid.cellDirections[cellIndex].coordinateY >= 0.0);
        const double lowerMass = isNorthernHemisphere ? specification.northernLowerMass : specification.southernLowerMass;
        const double upperMass = isNorthernHemisphere ? specification.northernUpperMass : specification.southernUpperMass;
        const double temperature = isNorthernHemisphere ? specification.northernTemperatureKelvin : specification.southernTemperatureKelvin;
        const double lowerTemperature = (lowerMass > 0.0) ? temperature : 0.0;
        const double upperTemperature = (upperMass > 0.0) ? temperature : 0.0;
        const double lowerEnthalpy = lowerMass * specificHeatCapacity * lowerTemperature;
        const double upperEnthalpy = upperMass * specificHeatCapacity * upperTemperature;
        initial.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = lowerMass;
        initial.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = upperMass;
        initial.atmosphereLowerLayerTemperatureKelvin[cellIndex] = lowerTemperature;
        initial.atmosphereUpperLayerTemperatureKelvin[cellIndex] = upperTemperature;
        initial.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = lowerEnthalpy;
        initial.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] = upperEnthalpy;
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        totalMassKilograms += cellArea * (lowerMass + upperMass);
        totalLowerThermalJoules += cellArea * lowerEnthalpy;
        totalUpperThermalJoules += cellArea * upperEnthalpy;
        totalSurfaceGeopotentialJoules += cellArea * (lowerMass + upperMass) * surfaceGravity * 10.0;
    }

    initial.initialTotalAtmosphereMassKilograms = totalMassKilograms;
    initial.initialTotalLowerAtmosphereThermalEnergyJoules = totalLowerThermalJoules;
    initial.initialTotalUpperAtmosphereThermalEnergyJoules = totalUpperThermalJoules;
    initial.initialTotalAtmosphereKineticEnergyJoules = 0.0;
    initial.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules = totalSurfaceGeopotentialJoules;
    worldState.currentPlanetState = initial;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(grid, configuration, initial);
    return worldState;
}

bool areAllAtmosphereCellsFiniteAndNonNegative(const engine::world::SimulationWorldState& worldState) noexcept {
    const auto& state = worldState.currentPlanetState;
    for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        const double lowerMass = state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerTemperature = state.atmosphereLowerLayerTemperatureKelvin[cellIndex];
        const double upperTemperature = state.atmosphereUpperLayerTemperatureKelvin[cellIndex];
        if (!std::isfinite(lowerMass) || !std::isfinite(upperMass) || lowerMass < 0.0 || upperMass < 0.0 ||
            !std::isfinite(lowerTemperature) || !std::isfinite(upperTemperature) ||
            lowerTemperature < 0.0 || upperTemperature < 0.0) {
            return false;
        }
    }
    return true;
}

FrontCourantCaseResult runFrontCourantCase(
    const render::device::GraphicsDevice& graphicsDevice,
    const FrontCourantSpecification& specification
) {
    FrontCourantCaseResult result{};
    constexpr double stepDeltaSeconds = 1800.0;

    engine::world::SimulationWorldState stepOneWorld = buildFrontCourantWorld(specification);
    render::simulation::GpuSimulationEngine stepOneEngine;
    if (!stepOneEngine.initialize(graphicsDevice, stepOneWorld)) {
        return result;
    }
    const bool stepOneEvolved =
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, stepOneEngine, stepOneWorld, 1, stepDeltaSeconds);
    stepOneEngine.shutdown();
    if (!stepOneEvolved) {
        return result;
    }

    const auto& stepOneDiagnostics = stepOneWorld.latestPlanetDiagnostics;
    result.stepOneCourantNumber = stepOneDiagnostics.atmosphereCourantFriedrichsLewyNumber;
    result.multiStepNoReadbackCourantNumber = result.stepOneCourantNumber;
    result.maximumWindSpeedMetersPerSecond = std::max(
        stepOneDiagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond,
        stepOneDiagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond
    );
    result.relativeMassDrift = stepOneDiagnostics.relativeAtmosphereMassDrift;
    result.relativeEnergyDrift = stepOneDiagnostics.relativeEnergyBudgetDrift;
    result.allFinitePositive = areAllAtmosphereCellsFiniteAndNonNegative(stepOneWorld);

    if (specification.runMultiStepWithoutReadback) {
        engine::world::SimulationWorldState multiStepWorld = buildFrontCourantWorld(specification);
        render::simulation::GpuSimulationEngine multiStepEngine;
        if (!multiStepEngine.initialize(graphicsDevice, multiStepWorld)) {
            return result;
        }
        // Submit 3 consecutive 1800 s steps with zero intermediate blocking sync/readback.
        const bool multiStepEvolved =
            advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, multiStepEngine, multiStepWorld, 3, stepDeltaSeconds);
        multiStepEngine.shutdown();
        if (!multiStepEvolved) {
            return result;
        }
        const auto& multiDiagnostics = multiStepWorld.latestPlanetDiagnostics;
        result.multiStepNoReadbackCourantNumber = multiDiagnostics.atmosphereCourantFriedrichsLewyNumber;
        result.maximumWindSpeedMetersPerSecond = std::max({
            result.maximumWindSpeedMetersPerSecond,
            multiDiagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond,
            multiDiagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond,
        });
        result.relativeMassDrift =
            std::max(std::abs(result.relativeMassDrift), std::abs(multiDiagnostics.relativeAtmosphereMassDrift));
        result.relativeEnergyDrift =
            std::max(std::abs(result.relativeEnergyDrift), std::abs(multiDiagnostics.relativeEnergyBudgetDrift));
        result.allFinitePositive =
            result.allFinitePositive && areAllAtmosphereCellsFiniteAndNonNegative(multiStepWorld);
    }

    result.succeeded = true;
    return result;
}

} // namespace

bool verifyAtmospherePerLayerAndThermalFrontCourantBounds(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double courantLimit = 0.42;

    const auto layerSwapFront =
        runFrontCourantCase(graphicsDevice, {2500.0, 0.0, 600.0, 0.0, 2500.0, 600.0, true});
    const auto thermalFront =
        runFrontCourantCase(graphicsDevice, {5000.0, 5000.0, 3000.0, 5000.0, 5000.0, 100.0, true});
    const auto calmControl =
        runFrontCourantCase(graphicsDevice, {1250.0, 1250.0, 600.0, 1250.0, 1250.0, 600.0, false});

    const bool layerSwapPassed =
        layerSwapFront.succeeded && layerSwapFront.allFinitePositive &&
        layerSwapFront.stepOneCourantNumber > 0.0 && layerSwapFront.stepOneCourantNumber <= courantLimit + 1.0e-6 &&
        layerSwapFront.multiStepNoReadbackCourantNumber > 0.0 &&
        layerSwapFront.multiStepNoReadbackCourantNumber <= courantLimit + 1.0e-6 &&
        layerSwapFront.maximumWindSpeedMetersPerSecond > 100.0 &&
        std::abs(layerSwapFront.relativeMassDrift) < 1.0e-9 && std::abs(layerSwapFront.relativeEnergyDrift) < 1.0e-9;

    const bool thermalFrontPassed =
        thermalFront.succeeded && thermalFront.allFinitePositive &&
        thermalFront.stepOneCourantNumber > 0.0 && thermalFront.stepOneCourantNumber <= courantLimit + 1.0e-6 &&
        thermalFront.multiStepNoReadbackCourantNumber > 0.0 &&
        thermalFront.multiStepNoReadbackCourantNumber <= courantLimit + 1.0e-6 &&
        thermalFront.maximumWindSpeedMetersPerSecond > 300.0 &&
        std::abs(thermalFront.relativeMassDrift) < 1.0e-9 && std::abs(thermalFront.relativeEnergyDrift) < 1.0e-9;

    const bool calmControlPassed =
        calmControl.succeeded && calmControl.allFinitePositive &&
        calmControl.stepOneCourantNumber > 0.30 && calmControl.stepOneCourantNumber <= courantLimit + 1.0e-6 &&
        calmControl.maximumWindSpeedMetersPerSecond < 1.0e-5 &&
        std::abs(calmControl.relativeMassDrift) < 1.0e-12 && std::abs(calmControl.relativeEnergyDrift) < 1.0e-12;

    std::printf(
        "[test-atmosphere-dynamics] front CFL bounds (seed 38491): "
        "layerSwap(step1/3x)=%.3f/%.3f wind=%.1f dE=%.2e | thermal3000K(step1/3x)=%.3f/%.3f wind=%.1f dE=%.2e | calmControl=%.3f wind=%.2e\n",
        layerSwapFront.stepOneCourantNumber, layerSwapFront.multiStepNoReadbackCourantNumber,
        layerSwapFront.maximumWindSpeedMetersPerSecond, layerSwapFront.relativeEnergyDrift,
        thermalFront.stepOneCourantNumber, thermalFront.multiStepNoReadbackCourantNumber,
        thermalFront.maximumWindSpeedMetersPerSecond, thermalFront.relativeEnergyDrift,
        calmControl.stepOneCourantNumber, calmControl.maximumWindSpeedMetersPerSecond
    );
    if (!layerSwapPassed || !thermalFrontPassed || !calmControlPassed) {
        std::fprintf(stderr, "[test-atmosphere-dynamics] FAILED (front CFL bounds): layerSwap=%d thermal=%d calm=%d\n",
                     layerSwapPassed ? 1 : 0, thermalFrontPassed ? 1 : 0, calmControlPassed ? 1 : 0);
        return false;
    }
    return true;
}

} // namespace derivean::application::test::atmosphere
