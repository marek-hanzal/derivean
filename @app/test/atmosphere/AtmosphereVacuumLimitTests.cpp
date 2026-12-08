#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuPlanetCellState.hpp"
#include "gpu/type/GpuPlanetMantleLayerState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereVacuumLimit(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions disabledOptions{};
    disabledOptions.randomSeed = 3831ULL;
    disabledOptions.enablePlanetaryAtmosphere = false;
    disabledOptions.enableRadiativeCoolingToSpace = true;
    disabledOptions.enableSolarInsolation = true;
    disabledOptions.enableInteriorGeothermalHeat = true;
    disabledOptions.enableRadiogenicDecay = true;
    disabledOptions.enableMantleConvectionAndPlumes = true;
    disabledOptions.enableDifferentiationAndIsostasy = true;
    disabledOptions.initialMeanTemperatureKelvin = 2250.0;
    disabledOptions.referenceFluidDepthMeters = 2000.0;

    AtmosphereWorldOptions zeroMassOptions = disabledOptions;
    zeroMassOptions.enablePlanetaryAtmosphere = true;
    zeroMassOptions.atmosphereConfiguration.initialReferenceSurfacePressurePascals = 0.0;

    engine::world::SimulationWorldState disabledWorld = createAtmosphereContractWorld(disabledOptions);
    engine::world::SimulationWorldState zeroMassWorld = createAtmosphereContractWorld(zeroMassOptions);

    render::simulation::GpuSimulationEngine disabledEngine;
    render::simulation::GpuSimulationEngine zeroMassEngine;
    if (!disabledEngine.initialize(graphicsDevice, disabledWorld) ||
        !zeroMassEngine.initialize(graphicsDevice, zeroMassWorld)) {
        disabledEngine.shutdown();
        zeroMassEngine.shutdown();
        return false;
    }

    const bool evolved =
        advanceLiveGpuStepsAndSync(graphicsDevice, disabledEngine, disabledWorld, 30, 1.0 / 60.0) &&
        advanceLiveGpuStepsAndSync(graphicsDevice, zeroMassEngine, zeroMassWorld, 30, 1.0 / 60.0) &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, disabledEngine, disabledWorld, 1, 10.0 * julianYearSeconds) &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, zeroMassEngine, zeroMassWorld, 1, 10.0 * julianYearSeconds);

    std::vector<engine::gpu::GpuPlanetCellState> disabledCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> disabledMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> disabledAtmosphere;
    std::vector<engine::gpu::GpuPlanetCellState> zeroMassCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> zeroMassMantle;
    std::vector<engine::gpu::GpuPlanetAtmosphereCellState> zeroMassAtmosphere;
    const bool downloaded = evolved &&
        disabledEngine.downloadActivePlanetAndMantleStates(disabledCells, disabledMantle) &&
        disabledEngine.downloadActivePlanetAtmosphereStates(disabledAtmosphere) &&
        zeroMassEngine.downloadActivePlanetAndMantleStates(zeroMassCells, zeroMassMantle) &&
        zeroMassEngine.downloadActivePlanetAtmosphereStates(zeroMassAtmosphere);

    disabledEngine.shutdown();
    zeroMassEngine.shutdown();
    if (!downloaded || disabledCells.empty() || disabledAtmosphere.size() != disabledCells.size()) {
        std::fprintf(stderr, "[test-atmosphere] FAILED (vacuum limit): GPU execution or readback failed\n");
        return false;
    }

    const bool cellsBitIdentical =
        std::memcmp(
            disabledCells.data(),
            zeroMassCells.data(),
            disabledCells.size() * sizeof(engine::gpu::GpuPlanetCellState)
        ) == 0;
    const bool mantleBitIdentical =
        std::memcmp(
            disabledMantle.data(),
            zeroMassMantle.data(),
            disabledMantle.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState)
        ) == 0;

    double maximumAtmosphereMagnitude = 0.0;
    for (const auto& cell : zeroMassAtmosphere) {
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.lowerLayerMassKilogramsPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.upperLayerMassKilogramsPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.lowerLayerEnthalpyJoulesPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.upperLayerEnthalpyJoulesPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.cumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeterHigh))
        );
        maximumAtmosphereMagnitude = std::max(
            maximumAtmosphereMagnitude,
            std::abs(static_cast<double>(cell.cumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeterHigh))
        );
    }

    const auto& disabledDiagnostics = disabledWorld.latestPlanetDiagnostics;
    const auto& zeroMassDiagnostics = zeroMassWorld.latestPlanetDiagnostics;
    const double radiatedScale = std::max(1.0, std::abs(disabledDiagnostics.totalRadiatedEnergyJoules));
    const bool diagnosticsMatch =
        std::abs(disabledDiagnostics.meanTemperatureKelvin - zeroMassDiagnostics.meanTemperatureKelvin) < 1.0e-12 &&
        std::abs(disabledDiagnostics.totalRadiatedEnergyJoules - zeroMassDiagnostics.totalRadiatedEnergyJoules) <=
            1.0e-12 * radiatedScale &&
        std::abs(zeroMassDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        zeroMassDiagnostics.totalAtmosphereMassKilograms == 0.0;

    if (!cellsBitIdentical || !mantleBitIdentical || maximumAtmosphereMagnitude > 0.0 || !diagnosticsMatch) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (vacuum parity): cellsBitExact=%d mantleBitExact=%d "
            "maximumAtmosphereMagnitude=%.3e drift=%.3e\n",
            cellsBitIdentical ? 1 : 0,
            mantleBitIdentical ? 1 : 0,
            maximumAtmosphereMagnitude,
            zeroMassDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere] vacuum limit (+10y): toggleOff==zeroMass bitExact=1 meanTemperature=%.2f K drift=%+.2e\n",
        zeroMassDiagnostics.meanTemperatureKelvin,
        zeroMassDiagnostics.relativeEnergyBudgetDrift
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
