#include "atmosphere/AtmosphereRadiationContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuPlanetAtmosphereCellState.hpp"
#include "gpu/type/GpuSimulationResources.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifyPlanetaryAtmosphereRadiation383(const render::device::GraphicsDevice& graphicsDevice) {
    const auto suiteStartTime = std::chrono::steady_clock::now();

    if (!atmosphere::verifyAtmosphereVacuumLimit(graphicsDevice) ||
        !atmosphere::verifyAtmosphereSevenTermClosure(graphicsDevice) ||
        !atmosphere::verifyAtmosphereGreenhouseEquilibrium(graphicsDevice) ||
        !atmosphere::verifyAtmosphereColdStartEquilibrium(graphicsDevice) ||
        !atmosphere::verifyAtmosphereRestHoldAndSensibleHeat(graphicsDevice) ||
        !atmosphere::verifyAtmosphereSensiblePhaseCrossing(graphicsDevice) ||
        !atmosphere::verifyAtmosphereDryConvectiveAdjustment(graphicsDevice) ||
        !atmosphere::verifyAtmosphereOutgassingChannel(graphicsDevice)) {
        return false;
    }

    constexpr std::size_t defaultCellCount = 40962U;
    constexpr std::size_t tripleBufferBytes =
        defaultCellCount *
        sizeof(engine::gpu::GpuPlanetAtmosphereCellState) *
        render::simulation::GpuSimulationResources::kPlanetBufferSlotCount;
    const double tripleBufferMebibytes = static_cast<double>(tripleBufferBytes) / (1024.0 * 1024.0);
    const double elapsedSeconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - suiteStartTime).count();

    std::printf(
        "[test-atmosphere] PASS (#383 2-layer atmosphere radiation/closure/convection/outgassing in %.2f s, "
        "VRAM=%.2f MiB)\n",
        elapsedSeconds,
        tripleBufferMebibytes
    );
    return true;
}

bool verifyFastPlanetaryAtmosphereClosure383(const render::device::GraphicsDevice& graphicsDevice) {
    atmosphere::AtmosphereWorldOptions options{};
    options.randomSeed = 3830ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = true;
    options.enableSolarInsolation = true;
    options.enableInteriorGeothermalHeat = true;
    options.enableRadiogenicDecay = true;
    options.initialMeanTemperatureKelvin = 1800.0;
    options.referenceFluidDepthMeters = 2000.0;

    engine::world::SimulationWorldState worldState = atmosphere::createAtmosphereContractWorld(options);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved =
        atmosphere::advanceLiveGpuStepsAndSync(graphicsDevice, simulationEngine, worldState, 4, 1.0 / 60.0) &&
        atmosphere::advanceRadiativeTimeJumpsAndSync(
            graphicsDevice, simulationEngine, worldState, 1, 10.0 * atmosphere::julianYearSeconds
        );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double surfaceAtmosphereResidual =
        std::abs(atmosphere::computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));
    const bool passed =
        diagnostics.totalAtmosphereMassKilograms > 0.0 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-10 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        surfaceAtmosphereResidual < 1.0e-7 &&
        diagnostics.meanLowerAtmosphereTemperatureKelvin > 1.0 &&
        diagnostics.meanUpperAtmosphereTemperatureKelvin > 1.0;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-fast] FAILED (#383 atmosphere closure): massDrift=%.3e energyDrift=%.3e "
            "surfaceAtmosphereResidual=%.3e lowerKelvin=%.1f upperKelvin=%.1f\n",
            diagnostics.relativeAtmosphereMassDrift,
            diagnostics.relativeEnergyBudgetDrift,
            surfaceAtmosphereResidual,
            diagnostics.meanLowerAtmosphereTemperatureKelvin,
            diagnostics.meanUpperAtmosphereTemperatureKelvin
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test
