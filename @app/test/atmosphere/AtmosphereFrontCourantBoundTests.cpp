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
    const char* caseLabel = "";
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
    const double minimumInitialTemperature = std::min(specification.northernTemperatureKelvin, specification.southernTemperatureKelvin);
    const double maximumInitialTemperature = std::max(specification.northernTemperatureKelvin, specification.southernTemperatureKelvin);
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
    options.atmosphereConfiguration.maximumAtmosphereTemperatureKelvin =
        std::max(3200.0, 2.0 * maximumInitialTemperature);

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

bool checkDynamicFrontCase(
    const render::device::GraphicsDevice& graphicsDevice,
    const FrontCourantSpecification& specification,
    double minimumExpectedWindMetersPerSecond
) {
    constexpr double courantLimit = 0.42;
    const auto result = runFrontCourantCase(graphicsDevice, specification);
    const bool passed =
        result.succeeded && result.allFinitePositive &&
        result.stepOneCourantNumber > 0.0 && result.stepOneCourantNumber <= courantLimit + 1.0e-6 &&
        result.multiStepNoReadbackCourantNumber > 0.0 && result.multiStepNoReadbackCourantNumber <= courantLimit + 1.0e-6 &&
        result.maximumWindSpeedMetersPerSecond >= minimumExpectedWindMetersPerSecond &&
        std::abs(result.relativeMassDrift) < 1.0e-9 && std::abs(result.relativeEnergyDrift) < 1.0e-9;
    std::printf(
        "[test-atmosphere-dynamics] front CFL %s: step1/3x=%.3f/%.3f (<=%.2f) wind=%.1f m/s dM=%.2e dE=%.2e\n",
        specification.caseLabel, result.stepOneCourantNumber, result.multiStepNoReadbackCourantNumber,
        courantLimit, result.maximumWindSpeedMetersPerSecond, result.relativeMassDrift, result.relativeEnergyDrift
    );
    if (!passed) {
        std::fprintf(stderr, "[test-atmosphere-dynamics] FAILED (front CFL %s)\n", specification.caseLabel);
    }
    return passed;
}

} // namespace

bool verifyAtmospherePerLayerAndThermalFrontCourantBounds(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double courantLimit = 0.42;
    const bool frontsPassed =
        checkDynamicFrontCase(graphicsDevice, {"emptySwap(2500,0)/(0,2500)@600K", 2500.0, 0.0, 600.0, 0.0, 2500.0, 600.0, true}, 100.0) &&
        checkDynamicFrontCase(graphicsDevice, {"thermal(5000,5000)@3000K/100K", 5000.0, 5000.0, 3000.0, 5000.0, 5000.0, 100.0, true}, 300.0) &&
        checkDynamicFrontCase(graphicsDevice, {"thinSwap(2499.9,0.1)/(0.1,2499.9)@600K", 2499.9, 0.1, 600.0, 0.1, 2499.9, 600.0, true}, 50.0) &&
        checkDynamicFrontCase(graphicsDevice, {"thinSwap(2499,1)/(1,2499)@600K", 2499.0, 1.0, 600.0, 1.0, 2499.0, 600.0, true}, 50.0) &&
        checkDynamicFrontCase(graphicsDevice, {"thinUpper(2500,0.1)/(2500,2500)@600K", 2500.0, 0.1, 600.0, 2500.0, 2500.0, 600.0, true}, 50.0) &&
        checkDynamicFrontCase(graphicsDevice, {"ratio3000K(2340,160)/(160,2340)@3000K", 2340.0, 160.0, 3000.0, 160.0, 2340.0, 3000.0, true}, 50.0);

    const auto calmControl = runFrontCourantCase(
        graphicsDevice, {"calmControl(1250,1250)@600K", 1250.0, 1250.0, 600.0, 1250.0, 1250.0, 600.0, false}
    );
    const bool calmControlPassed =
        calmControl.succeeded && calmControl.allFinitePositive &&
        calmControl.stepOneCourantNumber > 0.30 && calmControl.stepOneCourantNumber <= courantLimit + 1.0e-6 &&
        calmControl.maximumWindSpeedMetersPerSecond < 1.0e-5 &&
        std::abs(calmControl.relativeMassDrift) < 1.0e-12 && std::abs(calmControl.relativeEnergyDrift) < 1.0e-12;
    std::printf(
        "[test-atmosphere-dynamics] front CFL calmControl(1250,1250)@600K: step1=%.3f wind=%.2e m/s dE=%.2e\n",
        calmControl.stepOneCourantNumber, calmControl.maximumWindSpeedMetersPerSecond, calmControl.relativeEnergyDrift
    );
    if (!calmControlPassed) {
        std::fprintf(stderr, "[test-atmosphere-dynamics] FAILED (front CFL calmControl)\n");
    }
    return frontsPassed && calmControlPassed;
}

} // namespace derivean::application::test::atmosphere
