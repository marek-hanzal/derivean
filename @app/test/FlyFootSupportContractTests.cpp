#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "player/locomotion/constant/PlayerLocomotionConstants.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace {

constexpr float temperatureKelvin = 290.0f;

struct FlyFootSupportObservation {
    float supportHeightMeters = 0.0f;
    float supportRateMetersPerSecond = 0.0f;
    float eastPerimeterHeightMeters = 0.0f;
    float riseMeters = 0.0f;
};

engine::gpu::GpuSurfaceCellState makeProbeColumn(
    std::uint32_t domainIndex,
    simulation::material::MaterialIdentifier material,
    float depthMeters,
    float surfaceHeightMeters,
    float depthRateMetersPerSecond
) {
    engine::gpu::GpuSurfaceCellState cell{};
    cell.fluidDepthMeters = depthMeters;
    cell.bedrockElevationMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex] +
        surfaceHeightMeters - std::max(depthMeters, 0.001f);
    cell.temperatureKelvin = temperatureKelvin;
    cell.solidFraction = depthMeters > 0.0f ? 0.0f : 1.0f;
    cell.depthTemperatureProduct = depthMeters * static_cast<float>(
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, material)
    );
    cell.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(material));
    cell.thermodynamicMaterialIndex = cell.gpuMaterialIndex;
    cell.depthRateMetersPerSecond = depthRateMetersPerSecond;
    return cell;
}

bool sampleFlyFootSupport(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& world,
    float cameraEastMeters,
    FlyFootSupportObservation& observation
) {
    constexpr float initialFeetMeters = 0.20f;
    const float initialEyeMeters = world.cameraState.eyeHeightAboveSurfaceMeters + initialFeetMeters;
    world.cameraState.surfacePositionMeters = {cameraEastMeters, initialEyeMeters, 0.0f};
    world.playerLocomotion = {};
    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commands == nullptr) {
        return false;
    }
    simulationEngine.beginFrameSubmission(commands, world);
    simulationEngine.dispatchFrameSimulation(
        commands, world, 0.0, world.cameraState.surfacePositionMeters, {0.0f, -1.0f, 0.0f}, false
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    const bool submitted = fence != nullptr && SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
    simulationEngine.trackSubmittedFence(fence, false, &world);
    if (!submitted) {
        return false;
    }
    simulationEngine.pollCompletedReadbacks(world, true);
    const auto& probe = world.latestSurfaceProbeResult;
    if (probe.patchValidFlag < 0.5f || std::abs(probe.patchCenterEastMeters - cameraEastMeters) > 0.001f) {
        return false;
    }
    observation.supportHeightMeters = probe.playerFootSurfaceHeightMeters;
    observation.supportRateMetersPerSecond = probe.footSurfaceRateMetersPerSecond;
    observation.eastPerimeterHeightMeters = probe.footEastSurfaceHeightMeters;
    engine::player::stepPlayerLocomotion(world, {}, 1.0 / 60.0);
    observation.riseMeters = world.cameraState.surfacePositionMeters.y - initialEyeMeters;
    return true;
}

bool checkFlyFootSupport(
    const char* label, const FlyFootSupportObservation& observation,
    float expectedHeightMeters, float expectedRateMetersPerSecond, float expectedRiseMeters
) {
    constexpr float tolerance = 0.001f;
    const bool passed = std::abs(observation.supportHeightMeters - expectedHeightMeters) < tolerance &&
        std::abs(observation.supportRateMetersPerSecond - expectedRateMetersPerSecond) < tolerance &&
        std::abs(observation.riseMeters - expectedRiseMeters) < tolerance;
    std::printf("[test-gpu] #228 %s: support=%.5f m, rate=%.5f m/s, rise=%.5f m (%s)\n",
        label, observation.supportHeightMeters, observation.supportRateMetersPerSecond, observation.riseMeters,
        passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifyFlyFootSupportRate228(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    using simulation::material::MaterialIdentifier;

    auto world = world::createInitialSimulationWorld(228ULL);
    world::switchActiveViewMode(world, camera::ViewMode::SurfaceVoxels);
    world.isSimulationPaused = true;
    world.cameraState.isWalkModeEnabled = false;
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world)) {
        return false;
    }

    std::vector<gpu::GpuSurfaceCellState> surface(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domainIndex = 0; domainIndex < gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const auto dryColumn = makeProbeColumn(domainIndex, MaterialIdentifier::Sandstone, 0.0f, 0.0f, 0.0f);
        std::fill_n(surface.begin() + flatSurfaceIndex(domainIndex, 0U, 0U), gpu::gpuSurfaceCellsPerDomain, dryColumn);
    }
    constexpr std::uint32_t wallFirstEastCell = gpu::gpuSurfaceDomainHalfDimension + 2U;
    constexpr float playerEastMeters = 0.0625f;
    constexpr float risingRateMetersPerSecond = 8.0f;
    const auto observeEastWall = [&](float wallHeightMeters, float filmDepthMeters, float rateMetersPerSecond,
                                    FlyFootSupportObservation& observation) {
        const auto film = makeProbeColumn(0U, MaterialIdentifier::Water, filmDepthMeters, wallHeightMeters, rateMetersPerSecond);
        for (std::uint32_t northCell = 0U; northCell < gpu::gpuSurfaceDomainDimension; ++northCell) {
            for (std::uint32_t eastCell = wallFirstEastCell; eastCell < gpu::gpuSurfaceDomainDimension; ++eastCell) {
                surface[flatSurfaceIndex(0U, eastCell, northCell)] = film;
            }
        }
        return simulationEngine.uploadSurfaceStatesBlocking(surface) &&
            sampleFlyFootSupport(graphicsDevice, simulationEngine, world, playerEastMeters, observation);
    };
    FlyFootSupportObservation stationaryWall;
    FlyFootSupportObservation risingWall;
    FlyFootSupportObservation lowerRisingSurface;
    if (!observeEastWall(10.02f, 0.02f, 0.0f, stationaryWall) ||
        !observeEastWall(10.02f, 0.02f, risingRateMetersPerSecond, risingWall) ||
        !observeEastWall(-0.08f, 0.10f, risingRateMetersPerSecond, lowerRisingSurface)) {
        return false;
    }
    const bool stationaryWallsPassed = checkFlyFootSupport("stationary wall", stationaryWall, 0.0f, 0.0f, 0.0f);
    const bool risingWallPassed = checkFlyFootSupport("rising wall", risingWall, 0.0f, 0.0f, 0.0f);
    const bool lowerRisingSurfacePassed = checkFlyFootSupport("lower accepted surface", lowerRisingSurface, 0.0f, 0.0f, 0.0f);
    const bool sampledWall = std::abs(stationaryWall.eastPerimeterHeightMeters - 10.02f) < 0.001f &&
        std::abs(risingWall.eastPerimeterHeightMeters - stationaryWall.eastPerimeterHeightMeters) < 0.001f;

    const auto waveColumn = makeProbeColumn(0U, MaterialIdentifier::Water, 1.0f, 0.10f, risingRateMetersPerSecond);
    std::fill_n(surface.begin(), gpu::gpuSurfaceCellsPerDomain, waveColumn);
    FlyFootSupportObservation risingWave;
    if (!simulationEngine.uploadSurfaceStatesBlocking(surface) ||
        !sampleFlyFootSupport(graphicsDevice, simulationEngine, world, playerEastMeters, risingWave)) {
        return false;
    }
    // The fly floor adds 0.18 m clearance and 55 ms of rise to the measured crest.
    const bool risingWavePassed = checkFlyFootSupport("rising wave", risingWave, 0.10f, risingRateMetersPerSecond, 0.52f);

    // This crest intersects the footprint patch between the discrete foot support taps.
    surface[flatSurfaceIndex(0U, gpu::gpuSurfaceDomainHalfDimension + 1U, gpu::gpuSurfaceDomainHalfDimension + 1U)] =
        makeProbeColumn(0U, MaterialIdentifier::Water, 1.0f, 0.70f, 0.0f);
    FlyFootSupportObservation offsetStaticCrest;
    if (!simulationEngine.uploadSurfaceStatesBlocking(surface) ||
        !sampleFlyFootSupport(graphicsDevice, simulationEngine, world, playerEastMeters, offsetStaticCrest)) {
        return false;
    }
    const bool offsetCrestPassed = checkFlyFootSupport(
        "rising support and offset static crest", offsetStaticCrest, 0.10f, risingRateMetersPerSecond, 0.68f
    );

    constexpr float coarseSampleEastMeters = 40.2f;
    constexpr float coarseHeightSlope = 0.10f;
    constexpr float coarseRateSlope = 0.50f;
    for (std::uint32_t eastCell = 294U; eastCell <= 298U; ++eastCell) {
        const float localEastMeters = (static_cast<float>(eastCell) + 0.5f - gpu::gpuSurfaceDomainHalfDimension) - 40.0f;
        const auto slopedColumn = makeProbeColumn(1U, MaterialIdentifier::Water, 1.0f,
            coarseHeightSlope * localEastMeters, 2.0f + coarseRateSlope * localEastMeters);
        for (std::uint32_t northCell = 0; northCell < gpu::gpuSurfaceDomainDimension; ++northCell) {
            surface[flatSurfaceIndex(1U, eastCell, northCell)] = slopedColumn;
        }
    }
    FlyFootSupportObservation coarseWave;
    if (!simulationEngine.uploadSurfaceStatesBlocking(surface) ||
        !sampleFlyFootSupport(graphicsDevice, simulationEngine, world, coarseSampleEastMeters, coarseWave)) {
        return false;
    }
    const float eastSupportOffsetMeters = coarseSampleEastMeters + player::kPlayerCapsuleRadiusMeters - 40.0f;
    const bool coarseWavePassed = std::abs(coarseWave.supportHeightMeters - coarseHeightSlope * eastSupportOffsetMeters) < 0.001f &&
        std::abs(coarseWave.supportRateMetersPerSecond - (2.0f + coarseRateSlope * eastSupportOffsetMeters)) < 0.001f;
    std::printf("[test-gpu] #228 interpolated support: height=%.5f m, rate=%.5f m/s (%s)\n",
        coarseWave.supportHeightMeters, coarseWave.supportRateMetersPerSecond, coarseWavePassed ? "PASS" : "FAIL");
    return sampledWall && stationaryWallsPassed && risingWallPassed && lowerRisingSurfacePassed &&
        risingWavePassed && offsetCrestPassed && coarseWavePassed;
}

} // namespace derivean::application::test
