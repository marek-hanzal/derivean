#include "interior/convection/ConvectionChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/fn/InteriorProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::convection {

// 8. Regression (#106 review P1 & P2):
//    (P1) True Rayleigh-Benard buoyancy vanishes on GPU at g = 0 and amplifies small 3.5 K perturbations
//         into localized molten thin-crust hotspots on the full 40,962-cell sphere (+100y).
//    (P2) 48-bit double-single broadUpperMantleDelta accumulates sub-ULP increments across 240 live 60 Hz
//         steps after +100y (matching CPU >30,000 active cells instead of freezing at 0 on Metal).
bool verifyMantleConvectionSwitch(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    constexpr double kSecondsPerYear = 365.25 * 86400.0;
    // (P1a) Zero-gravity GPU check: Ra_loc == 0 <= Ra_c -> 0 hotspots, maxT < 400 K.
    engine::world::SimulationWorldState zeroGWorld = engine::world::createInitialSimulationWorld(42ULL);
    zeroGWorld.planetConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
    zeroGWorld.initialPlanetState =
        derivean::simulation::planet::initializePlanetState(zeroGWorld.planetGrid, zeroGWorld.planetConfiguration);
    zeroGWorld.currentPlanetState = zeroGWorld.initialPlanetState;
    zeroGWorld.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    render::simulation::GpuSimulationEngine zeroGEngine;
    if (!zeroGEngine.initialize(graphicsDevice, zeroGWorld)) {
        return false;
    }
    advancePlanetOnlyWarpYears(graphicsDevice, zeroGEngine, zeroGWorld, 100.0);
    if (!zeroGEngine.syncCurrentPlanetStateBlocking(zeroGWorld)) {
        zeroGEngine.shutdown();
        return false;
    }
    std::size_t zeroGHotspots = 0U;
    double zeroGMaxTemp = 0.0;
    for (std::size_t i = 0U; i < zeroGWorld.planetGrid.totalCellCount; ++i) {
        zeroGMaxTemp = std::max(zeroGMaxTemp, zeroGWorld.currentPlanetState.temperatureKelvin[i]);
        if (zeroGWorld.currentPlanetState.temperatureKelvin[i] > 1400.0) {
            ++zeroGHotspots;
        }
    }
    zeroGEngine.shutdown();

    // (P1b) Small sub-threshold perturbation (RMS = 3.5 K) on full 40,962-cell GPU planet (+100y).
    engine::world::SimulationWorldState smallPertWorld = engine::world::createInitialSimulationWorld(42ULL);
    smallPertWorld.planetConfiguration.interiorConfiguration.initialMantlePerturbationRmsKelvin = 3.5;
    smallPertWorld.initialPlanetState = derivean::simulation::planet::initializePlanetState(
        smallPertWorld.planetGrid, smallPertWorld.planetConfiguration
    );
    smallPertWorld.currentPlanetState = smallPertWorld.initialPlanetState;
    smallPertWorld.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    render::simulation::GpuSimulationEngine smallPertEngine;
    if (!smallPertEngine.initialize(graphicsDevice, smallPertWorld)) {
        return false;
    }
    advancePlanetOnlyWarpYears(graphicsDevice, smallPertEngine, smallPertWorld, 100.0);
    if (!smallPertEngine.syncCurrentPlanetStateBlocking(smallPertWorld)) {
        smallPertEngine.shutdown();
        return false;
    }
    std::size_t smallPertHotspots = 0U;
    double smallPertMaxTemp = 0.0;
    double smallPertMinCrust = 1.0e30;
    double smallPertMaxCrust = 0.0;
    for (std::size_t i = 0U; i < smallPertWorld.planetGrid.totalCellCount; ++i) {
        const double t = smallPertWorld.currentPlanetState.temperatureKelvin[i];
        const double d = smallPertWorld.currentPlanetState.crustThicknessMeters[i];
        smallPertMaxTemp = std::max(smallPertMaxTemp, t);
        smallPertMinCrust = std::min(smallPertMinCrust, d);
        smallPertMaxCrust = std::max(smallPertMaxCrust, d);
        if (t > 1400.0 && smallPertWorld.currentPlanetState.solidFraction[i] < 0.999 && d < 5.0) {
            ++smallPertHotspots;
        }
    }
    smallPertEngine.shutdown();

    // (P2) 240 live 60 Hz steps after +100y on full 40,962-cell GPU planet: verify 48-bit broad inhibition
    //      evolves smoothly (>30,000 active cells) without freezing at 0 ULP on Metal while conserving energy.
    engine::world::SimulationWorldState liveWorld = engine::world::createInitialSimulationWorld(42ULL);
    liveWorld.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    render::simulation::GpuSimulationEngine liveEngine;
    if (!liveEngine.initialize(graphicsDevice, liveWorld)) {
        return false;
    }
    advancePlanetOnlyWarpYears(graphicsDevice, liveEngine, liveWorld, 100.0);
    if (!liveEngine.syncCurrentPlanetStateBlocking(liveWorld)) {
        liveEngine.shutdown();
        return false;
    }
    const std::vector<double> broadBefore = liveWorld.currentPlanetState.broadUpperMantleDeltaKelvin;

    constexpr double kLiveStepSeconds = 1.0 / 60.0;
    constexpr int kLiveStepCount = 240;
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        for (int step = 0; step < kLiveStepCount; ++step) {
            liveWorld.elapsedSimulationSeconds += kLiveStepSeconds;
            liveWorld.completedSimulationSteps += 1ULL;
            liveEngine.dispatchFrameSimulation(
                cmd, liveWorld, kLiveStepSeconds,
                glm::vec3{0.0f, 10.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
        }
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    if (!liveEngine.syncCurrentPlanetStateBlocking(liveWorld)) {
        liveEngine.shutdown();
        return false;
    }
    liveEngine.shutdown();

    std::size_t gpuChangedBroadCells = 0U;
    double gpuMaxBroadDelta = 0.0;
    for (std::size_t i = 0U; i < liveWorld.planetGrid.totalCellCount; ++i) {
        const double gpuDiff =
            std::abs(liveWorld.currentPlanetState.broadUpperMantleDeltaKelvin[i] - broadBefore[i]);
        if (gpuDiff > 0.0) {
            ++gpuChangedBroadCells;
        }
        gpuMaxBroadDelta = std::max(gpuMaxBroadDelta, gpuDiff);
    }

    const bool p1Passed =
        (zeroGHotspots == 0U) &&
        (zeroGMaxTemp < 400.0) &&
        (smallPertHotspots >= 1U) &&
        (smallPertMaxTemp > 1400.0) &&
        (smallPertMinCrust < 5.0) &&
        (smallPertMaxCrust > 70.0);
    const bool p2Passed =
        (gpuChangedBroadCells > 30000U) &&
        (gpuMaxBroadDelta > 1.0e-10) &&
        (gpuMaxBroadDelta < 1.0) &&
        (std::abs(liveWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9);

    std::printf(
        "[test-gpu] #106 review P1&P2: zeroG(hot=%zu maxT=%.1f K) | rms3.5K(hot=%zu maxT=%.1f K crust=%.2f..%.2f m) | 240x60Hz broad(gpu=%zu max=%.2e K drift=%+.2e)\n",
        zeroGHotspots, zeroGMaxTemp,
        smallPertHotspots, smallPertMaxTemp, smallPertMinCrust, smallPertMaxCrust,
        gpuChangedBroadCells, gpuMaxBroadDelta, liveWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
    );
    if (!p1Passed || !p2Passed) {
        std::fprintf(stderr, "[test-gpu] FAILED (#106 review P1=%s P2=%s)\n", p1Passed ? "PASS" : "FAIL", p2Passed ? "PASS" : "FAIL");
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::convection
