#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

struct CoriolisInertialSummary {
    bool succeeded = false;
    double bandLowerSpeedRatio = 0.0;
    double bandUpperSpeedRatio = 0.0;
    double globalKineticEnergyRatio = 0.0;
    double maximumBandAngleErrorRadians = 0.0;
    double maximumTemperatureDeviationKelvin = 0.0;
    double relativeMassDrift = 0.0;
    double relativeEnergyDrift = 0.0;
};

CoriolisInertialSummary runCoriolisInertialCase(
    const render::device::GraphicsDevice& graphicsDevice,
    double signedAngularVelocityRadiansPerSecond,
    int stepCount,
    double stepDeltaSeconds
) {
    constexpr double uniformTemperatureKelvin = 300.0;
    constexpr double initialZonalAmplitudeMetersPerSecond = 0.01;
    CoriolisInertialSummary summary{};

    AtmosphereWorldOptions options{};
    options.randomSeed = 38493ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.enableInteriorGeothermalHeat = false;
    options.enableRadiogenicDecay = false;
    options.initialMeanTemperatureKelvin = uniformTemperatureKelvin;
    options.referenceFluidDepthMeters = 10.0;
    auto& atmosphere = options.atmosphereConfiguration;
    atmosphere.enableAtmosphericDynamics = true;
    atmosphere.enableDryConvectiveAdjustment = false;
    atmosphere.sensibleHeatTransferCoefficient = 0.0;
    atmosphere.surfaceMomentumDragCoefficient = 0.0;
    atmosphere.orographicDragCoefficient = 0.0;
    atmosphere.upperLayerRayleighDampingTimescaleSeconds = 0.0;
    atmosphere.verticalMassExchangeTimescaleSeconds = 0.0;
    atmosphere.verticalMomentumMixingTimescaleSeconds = 0.0;
    atmosphere.initialLowerLayerTemperatureKelvin = uniformTemperatureKelvin;
    atmosphere.initialUpperLayerTemperatureKelvin = uniformTemperatureKelvin;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    worldState.planetConfiguration.astronomyConfiguration.enableCoriolisForce =
        (std::abs(signedAngularVelocityRadiansPerSecond) > 0.0);
    worldState.planetConfiguration.astronomyConfiguration.presentSiderealAngularVelocityRadiansPerSecond =
        signedAngularVelocityRadiansPerSecond;

    const auto& grid = worldState.planetGrid;
    const auto& configuration = worldState.planetConfiguration;
    auto& initial = worldState.initialPlanetState;
    std::fill(initial.bedrockElevationMeters.begin(), initial.bedrockElevationMeters.end(), 0.0);
    std::fill(initial.fluidDepthMeters.begin(), initial.fluidDepthMeters.end(), 10.0);
    simulation::planet::initializeHydrostaticAtmosphereOverOrography(
        grid, configuration, uniformTemperatureKelvin, initial
    );

    double initialKineticEnergyJoules = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const auto& eastTangent = grid.cellEastTangents[cellIndex];
        const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - direction.coordinateY * direction.coordinateY));
        const double eastwardSpeed = initialZonalAmplitudeMetersPerSecond * cosineLatitude;
        const double lowerMass = initial.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = initial.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        initial.atmosphereLowerLayerMomentumComponentX[cellIndex] = lowerMass * eastwardSpeed * eastTangent.coordinateX;
        initial.atmosphereLowerLayerMomentumComponentY[cellIndex] = lowerMass * eastwardSpeed * eastTangent.coordinateY;
        initial.atmosphereLowerLayerMomentumComponentZ[cellIndex] = lowerMass * eastwardSpeed * eastTangent.coordinateZ;
        initial.atmosphereUpperLayerMomentumComponentX[cellIndex] = upperMass * eastwardSpeed * eastTangent.coordinateX;
        initial.atmosphereUpperLayerMomentumComponentY[cellIndex] = upperMass * eastwardSpeed * eastTangent.coordinateY;
        initial.atmosphereUpperLayerMomentumComponentZ[cellIndex] = upperMass * eastwardSpeed * eastTangent.coordinateZ;
        initialKineticEnergyJoules +=
            0.5 * grid.cellAreasSquareMeters[cellIndex] * (lowerMass + upperMass) * eastwardSpeed * eastwardSpeed;
    }
    initial.initialTotalAtmosphereKineticEnergyJoules = initialKineticEnergyJoules;
    worldState.currentPlanetState = initial;
    worldState.latestPlanetDiagnostics =
        simulation::planet::computePlanetDiagnostics(grid, configuration, initial);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return summary;
    }
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, stepCount, stepDeltaSeconds
    );
    simulationEngine.shutdown();
    if (!evolved || initialKineticEnergyJoules <= 0.0) {
        return summary;
    }

    const auto& finalState = worldState.currentPlanetState;
    const double totalDurationSeconds = static_cast<double>(stepCount) * stepDeltaSeconds;
    double bandInitialSpeedArea = 0.0;
    double bandFinalLowerSpeedArea = 0.0;
    double bandFinalUpperSpeedArea = 0.0;
    double finalKineticEnergyJoules = 0.0;
    double maximumAngleErrorRadians = 0.0;
    double maximumTemperatureDeviationKelvin = 0.0;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const auto& eastTangent = grid.cellEastTangents[cellIndex];
        const auto& northTangent = grid.cellNorthTangents[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double lowerMass = finalState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = finalState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            lowerMass,
            finalState.atmosphereLowerLayerMomentumComponentX[cellIndex],
            finalState.atmosphereLowerLayerMomentumComponentY[cellIndex],
            finalState.atmosphereLowerLayerMomentumComponentZ[cellIndex]
        );
        const double upperKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            upperMass,
            finalState.atmosphereUpperLayerMomentumComponentX[cellIndex],
            finalState.atmosphereUpperLayerMomentumComponentY[cellIndex],
            finalState.atmosphereUpperLayerMomentumComponentZ[cellIndex]
        );
        finalKineticEnergyJoules += cellArea * (lowerKinetic + upperKinetic);
        maximumTemperatureDeviationKelvin = std::max({
            maximumTemperatureDeviationKelvin,
            std::abs(finalState.atmosphereLowerLayerTemperatureKelvin[cellIndex] - uniformTemperatureKelvin),
            std::abs(finalState.atmosphereUpperLayerTemperatureKelvin[cellIndex] - uniformTemperatureKelvin),
        });

        if (direction.coordinateY >= 0.49 && direction.coordinateY <= 0.51 && lowerMass > 0.0 && upperMass > 0.0) {
            const double initialSpeed = initialZonalAmplitudeMetersPerSecond *
                std::sqrt(std::max(0.0, 1.0 - direction.coordinateY * direction.coordinateY));
            const double lowerVelocityX = finalState.atmosphereLowerLayerMomentumComponentX[cellIndex] / lowerMass;
            const double lowerVelocityY = finalState.atmosphereLowerLayerMomentumComponentY[cellIndex] / lowerMass;
            const double lowerVelocityZ = finalState.atmosphereLowerLayerMomentumComponentZ[cellIndex] / lowerMass;
            const double upperVelocityX = finalState.atmosphereUpperLayerMomentumComponentX[cellIndex] / upperMass;
            const double upperVelocityY = finalState.atmosphereUpperLayerMomentumComponentY[cellIndex] / upperMass;
            const double upperVelocityZ = finalState.atmosphereUpperLayerMomentumComponentZ[cellIndex] / upperMass;

            bandInitialSpeedArea += cellArea * initialSpeed;
            bandFinalLowerSpeedArea += cellArea * std::hypot(lowerVelocityX, lowerVelocityY, lowerVelocityZ);
            bandFinalUpperSpeedArea += cellArea * std::hypot(upperVelocityX, upperVelocityY, upperVelocityZ);

            const double upperEast = upperVelocityX * eastTangent.coordinateX +
                upperVelocityY * eastTangent.coordinateY + upperVelocityZ * eastTangent.coordinateZ;
            const double upperNorth = upperVelocityX * northTangent.coordinateX +
                upperVelocityY * northTangent.coordinateY + upperVelocityZ * northTangent.coordinateZ;
            const double expectedAngle = 2.0 * signedAngularVelocityRadiansPerSecond * direction.coordinateY * totalDurationSeconds;
            const double measuredAngle = std::atan2(-upperNorth, upperEast);
            maximumAngleErrorRadians = std::max(maximumAngleErrorRadians, std::abs(measuredAngle - expectedAngle));
        }
    }

    if (bandInitialSpeedArea <= 0.0) {
        return summary;
    }
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    summary.succeeded = true;
    summary.bandLowerSpeedRatio = bandFinalLowerSpeedArea / bandInitialSpeedArea;
    summary.bandUpperSpeedRatio = bandFinalUpperSpeedArea / bandInitialSpeedArea;
    summary.globalKineticEnergyRatio = finalKineticEnergyJoules / initialKineticEnergyJoules;
    summary.maximumBandAngleErrorRadians = maximumAngleErrorRadians;
    summary.maximumTemperatureDeviationKelvin = maximumTemperatureDeviationKelvin;
    summary.relativeMassDrift = diagnostics.relativeAtmosphereMassDrift;
    summary.relativeEnergyDrift = diagnostics.relativeEnergyBudgetDrift;
    return summary;
}

bool checkCoriolisInertialCase(const char* label, const CoriolisInertialSummary& summary) {
    const bool passed =
        summary.succeeded &&
        std::abs(summary.bandLowerSpeedRatio - 1.0) < 1.0e-5 &&
        std::abs(summary.bandUpperSpeedRatio - 1.0) < 1.0e-5 &&
        std::abs(summary.globalKineticEnergyRatio - 1.0) < 1.0e-5 &&
        summary.maximumBandAngleErrorRadians < 1.0e-4 &&
        summary.maximumTemperatureDeviationKelvin < 1.0e-5 &&
        std::abs(summary.relativeMassDrift) < 1.0e-12 &&
        std::abs(summary.relativeEnergyDrift) < 1.0e-12;
    std::printf(
        "[test-atmosphere-dynamics] Coriolis inertial %s: speedRatio(L/U)=%.9f/%.9f kineticRatio=%.9f "
        "maxAngleErr=%.2e rad maxDeltaT=%.2e K dE=%+.2e\n",
        label, summary.bandLowerSpeedRatio, summary.bandUpperSpeedRatio, summary.globalKineticEnergyRatio,
        summary.maximumBandAngleErrorRadians, summary.maximumTemperatureDeviationKelvin, summary.relativeEnergyDrift
    );
    if (!passed) {
        std::fprintf(stderr, "[test-atmosphere-dynamics] FAILED (Coriolis inertial %s)\n", label);
    }
    return passed;
}

} // namespace

bool verifyAtmosphereCoriolisInertialConservation(const render::device::GraphicsDevice& graphicsDevice) {
    const auto zeroRotation = runCoriolisInertialCase(graphicsDevice, 0.0, 1, 60.0);
    const auto positiveSingle = runCoriolisInertialCase(graphicsDevice, 0.01, 1, 60.0);
    const auto negativeSingle = runCoriolisInertialCase(graphicsDevice, -0.01, 1, 60.0);
    const auto positiveSplit = runCoriolisInertialCase(graphicsDevice, 0.01, 10, 6.0);

    return checkCoriolisInertialCase("Omega=0 (1x60s)", zeroRotation) &&
           checkCoriolisInertialCase("Omega=+0.01 (1x60s)", positiveSingle) &&
           checkCoriolisInertialCase("Omega=-0.01 (1x60s)", negativeSingle) &&
           checkCoriolisInertialCase("Omega=+0.01 (10x6s)", positiveSplit);
}

} // namespace derivean::application::test::atmosphere
