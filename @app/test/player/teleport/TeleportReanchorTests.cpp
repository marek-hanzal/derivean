#include "player/fixture/SolidPlayerFixture.hpp"

#include "gpu/type/GpuSurfaceCellState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/teleport/fn/CrosshairTeleport.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::teleport {

bool verifyTeleportReanchor(const SolidPlayerFixture& fixture) {
    using namespace derivean::engine;

    auto& gpuWorld = fixture.world;
    auto& simulationEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;

    // (f) Finding 2 (P2): Shift+Click at E=3.95 m + holding W across the 4 m reanchor threshold in the same frame
    //     must preserve and reproject pendingCrosshairTeleport instead of dropping the click.
    std::vector<engine::gpu::GpuSurfaceCellState> flatStates;
    if (!simulationEngine.downloadActiveSurfaceStates(flatStates)) {
        simulationEngine.shutdown();
        return false;
    }
    for (std::uint32_t d = 0U; d < 4U; ++d) {
        const float refD = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
        const std::size_t base = static_cast<std::size_t>(d) * 512U * 512U;
        for (std::size_t i = 0U; i < 512U * 512U; ++i) {
            auto& c = flatStates[base + i];
            c.fluidDepthMeters = refD;
            c.bedrockElevationMeters = 0.0f;
            c.temperatureKelvin = 320.0f;
            c.solidFraction = 1.0f;
            c.thermalColumnDepthMeters = static_cast<float>(gpuWorld.planetConfiguration.referenceFluidDepthMeters);
        }
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(flatStates)) {
        simulationEngine.shutdown();
        return false;
    }
    gpuWorld.cameraState.isWalkModeEnabled = true;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{3.95f, eyeHeightMeters, 0.0f};
    gpuWorld.cameraState.surfaceYawRadians = 0.0f;
    gpuWorld.cameraState.surfacePitchRadians = -0.15f;
    dispatchBlockingSolidProbe(fixture, glm::vec3{3.95f, eyeHeightMeters, 0.0f}, camera::computeSurfaceForwardDirection(gpuWorld.cameraState));

    // Turn East, Shift+Click (queues pending teleport), then walk East in the same frame across E=4.0 m.
    gpuWorld.cameraState.surfaceYawRadians = 1.5707963f; // East (+X)
    gpuWorld.cameraState.surfacePitchRadians = -0.10f;
    const auto preClickAnchor = gpuWorld.surfaceAnchor;
    const bool immediate = player::teleportPlayerToCrosshairTarget(gpuWorld);
    if (immediate || !gpuWorld.pendingCrosshairTeleport) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 P2 click+reanchor): expected pendingCrosshairTeleport=true\n");
        simulationEngine.shutdown();
        return false;
    }
    const std::uint64_t genBeforeStep = gpuWorld.surfaceAnchorGeneration;
    player::PlayerLocomotionCommand walkCmd{};
    walkCmd.forwardInput = 1.0f;
    walkCmd.sprintHeld = true;
    player::stepPlayerLocomotion(gpuWorld, walkCmd, 1.0 / 60.0);
    if (gpuWorld.surfaceAnchorGeneration == genBeforeStep || !gpuWorld.pendingCrosshairTeleport) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 P2 click+reanchor): gen=%llu->%llu pending=%d\n",
            static_cast<unsigned long long>(genBeforeStep),
            static_cast<unsigned long long>(gpuWorld.surfaceAnchorGeneration),
            gpuWorld.pendingCrosshairTeleport ? 1 : 0
        );
        simulationEngine.shutdown();
        return false;
    }
    const auto resolvedRay = player::resolveSurfaceProbeRayForFrame(gpuWorld, 16.0f / 10.0f);
    dispatchBlockingSolidProbe(fixture, resolvedRay.origin, resolvedRay.directionUnit);
    // Player should have teleported ~16 m East of preClickAnchor (well beyond the 4.08 m single step).
    const auto postDelta = simulation::math::subtractVectors(
        gpuWorld.surfaceAnchor.anchorDirection, preClickAnchor.anchorDirection
    );
    const double movedEast =
        simulation::math::computeDotProduct(postDelta, preClickAnchor.eastAxis) *
            gpuWorld.planetConfiguration.planetRadiusMeters +
        gpuWorld.cameraState.surfacePositionMeters.x;
    if (movedEast < 12.0 || gpuWorld.pendingCrosshairTeleport) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#110 P2 click+reanchor teleport): movedEast=%.2f m pending=%d\n",
            movedEast, gpuWorld.pendingCrosshairTeleport ? 1 : 0
        );
        simulationEngine.shutdown();
        return false;
    }
    return true;
}

} // namespace derivean::application::test::player_contract::teleport
