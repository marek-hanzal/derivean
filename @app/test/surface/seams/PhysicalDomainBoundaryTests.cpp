#include "surface/seams/SurfaceSeamChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <initializer_list>
#include <vector>

namespace derivean::application::test::surface::seams {

bool verifyDomain3PhysicalBoundaryNoWrap90(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
    world.planetConfiguration.enableRadiativeCoolingToSpace = false;
    world.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    world.initialPlanetState =
        simulation::planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    world.currentPlanetState = world.initialPlanetState;

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> states;
    if (!engine.downloadActiveSurfaceStates(states)) {
        engine.shutdown();
        return false;
    }

    const double uniformTheta =
        static_cast<double>(states[flatSurfaceIndex(3U, 256U, 256U)].depthTemperatureProduct) /
        static_cast<double>(states[flatSurfaceIndex(3U, 256U, 256U)].fluidDepthMeters);
    for (std::uint32_t d = 0U; d < engine::gpu::gpuSurfaceDomainCount; ++d) {
        const float refDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
        for (std::uint32_t i = 0U; i < engine::gpu::gpuSurfaceCellsPerDomain; ++i) {
            auto& cell = states[static_cast<std::size_t>(d) * engine::gpu::gpuSurfaceCellsPerDomain + i];
            cell.fluidDepthMeters = refDepth;
            cell.momentumEastMetersSquaredPerSecond = 0.0f;
            cell.momentumNorthMetersSquaredPerSecond = 0.0f;
            cell.depthTemperatureProduct = static_cast<float>(refDepth * uniformTheta);
            cell.depthTemperatureProductLow = 0.0f;
            cell.depthRateMetersPerSecond = 0.0f;
        }
    }

    // Perturb Domain 3 easternmost column 511 (+1 m) / 510 (-1 m) for rows 252..259, and northernmost row 511 / 510.
    for (std::uint32_t row = 252U; row <= 259U; ++row) {
        auto& eastEdge = states[flatSurfaceIndex(3U, 511U, row)];
        auto& eastInner = states[flatSurfaceIndex(3U, 510U, row)];
        eastEdge.fluidDepthMeters += 1.0f;
        eastInner.fluidDepthMeters -= 1.0f;
        eastEdge.depthTemperatureProduct = static_cast<float>(eastEdge.fluidDepthMeters * uniformTheta);
        eastInner.depthTemperatureProduct = static_cast<float>(eastInner.fluidDepthMeters * uniformTheta);
    }
    for (std::uint32_t col = 252U; col <= 259U; ++col) {
        auto& northEdge = states[flatSurfaceIndex(3U, col, 511U)];
        auto& northInner = states[flatSurfaceIndex(3U, col, 510U)];
        northEdge.fluidDepthMeters += 1.0f;
        northInner.fluidDepthMeters -= 1.0f;
        northEdge.depthTemperatureProduct = static_cast<float>(northEdge.fluidDepthMeters * uniformTheta);
        northInner.depthTemperatureProduct = static_cast<float>(northInner.fluidDepthMeters * uniformTheta);
    }

    double initialD3DepthSum = 0.0;
    double initialD3EnthalpySum = 0.0;
    const std::size_t d3Start = 3U * engine::gpu::gpuSurfaceCellsPerDomain;
    for (std::size_t i = 0U; i < engine::gpu::gpuSurfaceCellsPerDomain; ++i) {
        initialD3DepthSum += static_cast<double>(states[d3Start + i].fluidDepthMeters);
        initialD3EnthalpySum += static_cast<double>(states[d3Start + i].depthTemperatureProduct);
    }

    if (!engine.uploadSurfaceStatesBlocking(states)) {
        engine.shutdown();
        return false;
    }

    {
        const double dt = engine::world::consumeFrameSimulationDeltaSeconds(world, 0.016);
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            cmd, world, dt, glm::vec3{0.0f, 20.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
        );
        SDL_SubmitGPUCommandBuffer(cmd);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }

    std::vector<engine::gpu::GpuSurfaceCellState> afterStates;
    const bool downloaded = engine.downloadActiveSurfaceStates(afterStates);
    engine.shutdown();
    if (!downloaded) {
        return false;
    }

    const auto& westOpposite = afterStates[flatSurfaceIndex(3U, 0U, 256U)];
    const auto& southOpposite = afterStates[flatSurfaceIndex(3U, 256U, 0U)];
    const auto& eastAdjacent = afterStates[flatSurfaceIndex(3U, 510U, 256U)];
    const auto& northAdjacent = afterStates[flatSurfaceIndex(3U, 256U, 510U)];

    double finalD3DepthSum = 0.0;
    double finalD3EnthalpySum = 0.0;
    for (std::size_t i = 0U; i < engine::gpu::gpuSurfaceCellsPerDomain; ++i) {
        finalD3DepthSum += static_cast<double>(afterStates[d3Start + i].fluidDepthMeters);
        finalD3EnthalpySum +=
            static_cast<double>(afterStates[d3Start + i].depthTemperatureProduct) +
            static_cast<double>(afterStates[d3Start + i].depthTemperatureProductLow);
    }
    const double relDepthDrift = std::abs(finalD3DepthSum - initialD3DepthSum) / std::max(initialD3DepthSum, 1.0);
    const double relEnthalpyDrift = std::abs(finalD3EnthalpySum - initialD3EnthalpySum) / std::max(initialD3EnthalpySum, 1.0);

    const bool oppositeUntouched =
        std::abs(westOpposite.fluidDepthMeters - 256.0f) < 1.0e-6f &&
        std::abs(westOpposite.depthRateMetersPerSecond) < 1.0e-6f &&
        std::abs(southOpposite.fluidDepthMeters - 256.0f) < 1.0e-6f &&
        std::abs(southOpposite.depthRateMetersPerSecond) < 1.0e-6f;
    const bool adjacentMoved =
        eastAdjacent.fluidDepthMeters > 255.001f && northAdjacent.fluidDepthMeters > 255.001f;

    if (!oppositeUntouched || !adjacentMoved || relDepthDrift > 1.0e-6 || relEnthalpyDrift > 1.0e-6) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#90 D3 boundary): west=(%.6f m, %.6f m/s) south=(%.6f m, %.6f m/s) adjE=%.6f adjN=%.6f volDrift=%.2e hDrift=%.2e\n",
            westOpposite.fluidDepthMeters, westOpposite.depthRateMetersPerSecond,
            southOpposite.fluidDepthMeters, southOpposite.depthRateMetersPerSecond,
            eastAdjacent.fluidDepthMeters, northAdjacent.fluidDepthMeters,
            relDepthDrift, relEnthalpyDrift
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::surface::seams
