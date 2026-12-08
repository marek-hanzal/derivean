#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

namespace {

bool dispatchPausedLandingFrame(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    const glm::vec3& rayOriginMeters
) {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#154 acquire paused landing frame): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.beginFrameSubmission(commandBuffer, worldState);
    simulationEngine.dispatchFrameSimulation(
        commandBuffer, worldState, 0.0, rayOriginMeters, {0.0f, -1.0f, 0.0f}, false
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence, false, &worldState);
    if (fence == nullptr) {
        std::fprintf(stderr, "[test-gpu] FAILED (#154 submit paused landing frame): %s\n", SDL_GetError());
        return false;
    }
    simulationEngine.pollCompletedReadbacks(worldState, true);
    return true;
}

bool verifyLandingWaitsForLiveShift(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState
) {
    using engine::camera::ViewMode;
    using namespace engine::world;
    const auto orbitalEpoch = worldState.orbitalMacroEpoch;
    moveSurfaceCameraAndReanchor(worldState, 4.0f, 0.0f, 0.0f);
    if (worldState.pendingGpuShiftEastMeters == 0.0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#154 fixture): walk did not queue a live GPU shift\n");
        return false;
    }
    queueOrbitalTimeWarpDuration(worldState, 86400.0);
    if (!hasActiveOrbitalTimeWarpWork(worldState)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#154 fixture): explicit orbital warp was not ready\n");
        return false;
    }
    landAtPlanetDirection(worldState, worldState.surfaceAnchor.anchorDirection);
    simulationEngine.preparePendingSurfaceTransition(worldState);
    if (worldState.activeViewMode != ViewMode::OrbitalGlobe || hasActiveOrbitalTimeWarpWork(worldState) ||
        !worldState.pendingSurfaceTransition.pendingRegionSwitch || worldState.pendingGpuShiftEastMeters == 0.0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#154 pending shift): landing exposed the surface or kept orbital warp\n");
        return false;
    }
    if (!dispatchPausedLandingFrame(graphicsDevice, simulationEngine, worldState, {0.0f, 20.0f, 0.0f})) {
        return false;
    }
    simulationEngine.preparePendingSurfaceTransition(worldState);
    if (worldState.activeViewMode != ViewMode::SurfaceVoxels || worldState.orbitalMacroEpoch != orbitalEpoch ||
        worldState.pendingGpuShiftEastMeters != 0.0 ||
        worldState.latestSurfaceProbeResult.probeAnchorGeneration != worldState.surfaceAnchorGeneration) {
        std::fprintf(stderr, "[test-gpu] FAILED (#154 completed shift): arrival did not use the committed surface\n");
        return false;
    }
    std::printf("[test-gpu] #154 live shift committed before the origin probe with orbital warp cleared\n");
    return true;
}

bool verifySameAnchorLandingScenario(const render::device::GraphicsDevice& graphicsDevice, bool hasLiquidAtOrigin) {
    constexpr float previousEastMeters = 3.0f;
    constexpr float arrivalHeightMeters = 5.0f;
    constexpr float liquidDepthMeters = 4.0f;
    constexpr float heightToleranceMeters = 0.001f;
    constexpr std::uint32_t plateauHalfWidthCells = 8U;
    constexpr std::uint32_t center = engine::gpu::gpuSurfaceDomainHalfDimension;

    auto worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.isSimulationPaused = true;
    worldState.cameraState.isWalkModeEnabled = true;
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    engine::gpu::GpuSurfaceCellState dryBasalt{};
    dryBasalt.fluidDepthMeters = 0.0f;
    dryBasalt.depthTemperatureProduct = 0.0f;
    dryBasalt.temperatureKelvin = 290.0f;
    dryBasalt.solidFraction = 1.0f;
    dryBasalt.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(
        simulation::material::MaterialIdentifier::Basalt
    ));
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceBefore(engine::gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domain = 0U; domain < engine::gpu::gpuSurfaceDomainCount; ++domain) {
        // The probe adds the clamped 1 mm dry depth and subtracts each domain's reference depth.
        dryBasalt.bedrockElevationMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domain] - 0.001f;
        std::fill_n(surfaceBefore.data() + flatSurfaceIndex(domain, 0U, 0U),
            engine::gpu::gpuSurfaceCellsPerDomain, dryBasalt);
    }
    auto arrivalColumn = surfaceBefore[flatSurfaceIndex(0U, center, center)];
    arrivalColumn.bedrockElevationMeters += arrivalHeightMeters;
    if (hasLiquidAtOrigin) {
        arrivalColumn.fluidDepthMeters = liquidDepthMeters;
        arrivalColumn.depthTemperatureProduct = liquidDepthMeters * arrivalColumn.temperatureKelvin;
        arrivalColumn.solidFraction = 0.0f;
        arrivalColumn.bedrockElevationMeters =
            arrivalHeightMeters + engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U] - liquidDepthMeters;
        arrivalColumn.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(
            simulation::material::MaterialIdentifier::Water
        ));
    }
    for (std::uint32_t north = center - plateauHalfWidthCells; north < center + plateauHalfWidthCells; ++north) {
        for (std::uint32_t east = center - plateauHalfWidthCells; east < center + plateauHalfWidthCells; ++east) {
            surfaceBefore[flatSurfaceIndex(0U, east, north)] = arrivalColumn;
        }
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceBefore)) {
        return false;
    }

    using engine::camera::ViewMode;
    engine::world::switchActiveViewMode(worldState, ViewMode::SurfaceVoxels);
    const float eyeHeightMeters = worldState.cameraState.eyeHeightAboveSurfaceMeters;
    worldState.cameraState.surfacePositionMeters = {previousEastMeters, eyeHeightMeters, 0.0f};
    if (!dispatchPausedLandingFrame(graphicsDevice, simulationEngine, worldState, {previousEastMeters, 20.0f, 0.0f})) {
        return false;
    }
    const auto& departureProbe = worldState.latestSurfaceProbeResult;
    if (departureProbe.patchValidFlag <= 0.5f || departureProbe.patchCenterEastMeters != previousEastMeters ||
        !(std::abs(departureProbe.playerFootSurfaceHeightMeters) <= heightToleranceMeters)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#154 fixture): previous probe east=%.3f support=%.3f\n",
            departureProbe.patchCenterEastMeters, departureProbe.playerFootSurfaceHeightMeters);
        return false;
    }

    const auto anchorDirection = worldState.surfaceAnchor.anchorDirection;
    const auto anchorGeneration = worldState.surfaceAnchorGeneration;
    engine::world::switchActiveViewMode(worldState, ViewMode::OrbitalGlobe);
    worldState.playerLocomotion.isGrounded = false;
    engine::world::landAtPlanetDirection(worldState, anchorDirection);
    // Tab and Escape use this same mode switch. A pending probe must still hold the orbit view.
    engine::world::switchActiveViewMode(worldState, ViewMode::SurfaceVoxels);
    const bool stayedInOrbitUntilMeasured = worldState.activeViewMode == ViewMode::OrbitalGlobe &&
        !worldState.playerLocomotion.isGrounded && worldState.cameraState.surfacePositionMeters.x == previousEastMeters;
    simulationEngine.preparePendingSurfaceTransition(worldState);

    const float expectedEyeElevationMeters = arrivalHeightMeters + eyeHeightMeters;
    const float expectedFluidDepthMeters = hasLiquidAtOrigin ? liquidDepthMeters : 0.0f;
    const bool expectedGrounded = !hasLiquidAtOrigin;
    const auto firstCameraPosition = engine::camera::computeActiveCameraPosition(
        worldState.cameraState, worldState.activeViewMode
    );
    const auto& arrivalProbe = worldState.latestSurfaceProbeResult;
    if (!stayedInOrbitUntilMeasured || worldState.activeViewMode != ViewMode::SurfaceVoxels ||
        worldState.surfaceAnchorGeneration != anchorGeneration ||
        worldState.playerLocomotion.isGrounded != expectedGrounded ||
        firstCameraPosition.x != 0.0f || firstCameraPosition.z != 0.0f ||
        !(std::abs(firstCameraPosition.y - expectedEyeElevationMeters) <= heightToleranceMeters) ||
        arrivalProbe.patchValidFlag <= 0.5f || arrivalProbe.patchCenterEastMeters != 0.0f ||
        arrivalProbe.patchCenterNorthMeters != 0.0f ||
        !(std::abs(arrivalProbe.footMobileFluidDepthMeters - expectedFluidDepthMeters) <= heightToleranceMeters)) {
        std::fprintf(stderr,
            "[test-gpu] FAILED (#154 arrival): orbit=%d eye=%.3f/%.3f m probe east=%.3f m "
            "grounded=%d/%d liquid=%.3f/%.3f m\n",
            stayedInOrbitUntilMeasured, firstCameraPosition.y, expectedEyeElevationMeters,
            arrivalProbe.patchCenterEastMeters, worldState.playerLocomotion.isGrounded, expectedGrounded,
            arrivalProbe.footMobileFluidDepthMeters, expectedFluidDepthMeters);
        return false;
    }

    engine::player::stepPlayerLocomotion(worldState, {}, engine::world::kCanonicalMicroStepSeconds);
    if (worldState.playerLocomotion.isGrounded != expectedGrounded ||
        (expectedGrounded &&
            !(std::abs(worldState.cameraState.surfacePositionMeters.y - expectedEyeElevationMeters) <=
                heightToleranceMeters))) {
        std::fprintf(stderr, "[test-gpu] FAILED (#154 locomotion): first step has incorrect support\n");
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> surfaceAfter;
    if (!simulationEngine.downloadActiveSurfaceStates(surfaceAfter) || surfaceAfter.size() != surfaceBefore.size() ||
        std::memcmp(surfaceBefore.data(), surfaceAfter.data(), surfaceBefore.size() * sizeof(dryBasalt)) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#154 preservation): same-anchor landing changed surface cells\n");
        return false;
    }
    std::printf("[test-gpu] #154 first surface camera %.3f m above datum, grounded=%d, liquid=%.3f m, cells unchanged\n",
        firstCameraPosition.y, expectedGrounded, expectedFluidDepthMeters);
    return hasLiquidAtOrigin || verifyLandingWaitsForLiveShift(graphicsDevice, simulationEngine, worldState);
}

} // namespace

bool verifySameAnchorLanding(const render::device::GraphicsDevice& graphicsDevice) {
    return verifySameAnchorLandingScenario(graphicsDevice, false) &&
        verifySameAnchorLandingScenario(graphicsDevice, true);
}

} // namespace derivean::application::test
