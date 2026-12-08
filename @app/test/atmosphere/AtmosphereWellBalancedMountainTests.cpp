#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereWellBalancedMountain(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double uniformAtmosphereTemperatureKelvin = 288.0;
    AtmosphereWorldOptions options{};
    options.randomSeed = 3841ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = uniformAtmosphereTemperatureKelvin;
    options.referenceFluidDepthMeters = 10.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = uniformAtmosphereTemperatureKelvin;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = uniformAtmosphereTemperatureKelvin;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const auto& cellDirections = worldState.planetGrid.cellDirections;
    std::uint32_t peakCellIndex = 0U;
    double maximumReliefMeters = 0.0;

    // Seed smooth and steep orography spanning 0 .. 8,000 m across equatorial, mid-latitude, and polar cells.
    for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
        const auto& direction = cellDirections[cellIndex];
        const double gaussianPeakDistanceSquared =
            (direction.coordinateX - 1.0) * (direction.coordinateX - 1.0) +
            direction.coordinateY * direction.coordinateY +
            direction.coordinateZ * direction.coordinateZ;
        const double alpineMountainMeters = 8000.0 * std::exp(-gaussianPeakDistanceSquared / 0.06);
        const double continentalPlateauMeters =
            2600.0 * std::max(0.0, std::sin(3.0 * direction.coordinateX) * std::cos(2.0 * direction.coordinateZ));
        const double polarMassifMeters =
            4500.0 * std::exp(-((1.0 - direction.coordinateY) * (1.0 - direction.coordinateY)) / 0.02);
        const double elevationMeters =
            std::clamp(std::max({alpineMountainMeters, continentalPlateauMeters, polarMassifMeters}), 0.0, 8000.0);
        worldState.initialPlanetState.bedrockElevationMeters[cellIndex] = elevationMeters;
        if (elevationMeters > maximumReliefMeters) {
            maximumReliefMeters = elevationMeters;
            peakCellIndex = cellIndex;
        }
    }

    simulation::planet::initializeHydrostaticAtmosphereOverOrography(
        worldState.planetGrid,
        worldState.planetConfiguration,
        uniformAtmosphereTemperatureKelvin,
        worldState.initialPlanetState
    );
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid, worldState.planetConfiguration, worldState.initialPlanetState
    );

    const double initialPeakTotalMass =
        worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[peakCellIndex] +
        worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[peakCellIndex];

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    // Advance 30 live 60 Hz steps plus 1 full simulated day (4 x 6 h ~= 908 CFL substeps).
    const bool evolved =
        advanceLiveGpuStepsAndSync(graphicsDevice, simulationEngine, worldState, 30, 1.0 / 60.0) &&
        advanceAtmosphereDynamicsStepsAndSync(graphicsDevice, simulationEngine, worldState, 4, 21600.0);

    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> atmosphereStates;
    const bool downloaded = evolved && simulationEngine.downloadActivePlanetAtmosphereStates(atmosphereStates);
    simulationEngine.shutdown();
    if (!downloaded || atmosphereStates.size() != worldState.planetGrid.totalCellCount) {
        std::fprintf(stderr, "[test-atmosphere-dynamics] FAILED (mountain rest): execution or readback failed\n");
        return false;
    }

    double maximumRawLowerSpeed = 0.0;
    double maximumRawUpperSpeed = 0.0;
    double minimumColumnMass = std::numeric_limits<double>::max();
    for (const auto& cell : atmosphereStates) {
        const double lowerMass =
            static_cast<double>(cell.lowerLayerMassKilogramsPerSquareMeterHigh) +
            static_cast<double>(cell.lowerLayerMassKilogramsPerSquareMeterLow);
        const double upperMass =
            static_cast<double>(cell.upperLayerMassKilogramsPerSquareMeterHigh) +
            static_cast<double>(cell.upperLayerMassKilogramsPerSquareMeterLow);
        minimumColumnMass = std::min(minimumColumnMass, lowerMass + upperMass);
        if (lowerMass > 0.0) {
            const double lowerSpeed = std::hypot(
                static_cast<double>(cell.lowerLayerMomentumComponentX),
                static_cast<double>(cell.lowerLayerMomentumComponentY),
                static_cast<double>(cell.lowerLayerMomentumComponentZ)
            ) / lowerMass;
            maximumRawLowerSpeed = std::max(maximumRawLowerSpeed, lowerSpeed);
        }
        if (upperMass > 0.0) {
            const double upperSpeed = std::hypot(
                static_cast<double>(cell.upperLayerMomentumComponentX),
                static_cast<double>(cell.upperLayerMomentumComponentY),
                static_cast<double>(cell.upperLayerMomentumComponentZ)
            ) / upperMass;
            maximumRawUpperSpeed = std::max(maximumRawUpperSpeed, upperSpeed);
        }
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double finalPeakTotalMass =
        worldState.currentPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[peakCellIndex] +
        worldState.currentPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[peakCellIndex];
    const double peakMassRelativeDrift =
        std::abs(finalPeakTotalMass - initialPeakTotalMass) / std::max(initialPeakTotalMass, 1.0);
    const bool passed =
        maximumReliefMeters > 7900.0 &&
        minimumColumnMass > 3000.0 &&
        diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond < 1.0e-5 &&
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond < 1.0e-5 &&
        maximumRawLowerSpeed < 1.0e-5 &&
        maximumRawUpperSpeed < 1.0e-5 &&
        peakMassRelativeDrift < 1.0e-7 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-12 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-12;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (mountain rest 0..%.0f m): maxSpeed(lower/upper)=%.3e/%.3e m/s "
            "peakMassDrift=%.3e massDrift=%.3e energyDrift=%.3e\n",
            maximumReliefMeters,
            maximumRawLowerSpeed,
            maximumRawUpperSpeed,
            peakMassRelativeDrift,
            diagnostics.relativeAtmosphereMassDrift,
            diagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-dynamics] mountain rest (0..%.0f m, +1d): maxWind(lower/upper)=%.2e/%.2e m/s "
        "massDrift=%+.2e energyDrift=%+.2e\n",
        maximumReliefMeters,
        maximumRawLowerSpeed,
        maximumRawUpperSpeed,
        diagnostics.relativeAtmosphereMassDrift,
        diagnostics.relativeEnergyBudgetDrift
    );
    return verifyAtmosphereHorizontalInterfaceMountainRest(graphicsDevice);
}

} // namespace derivean::application::test::atmosphere
