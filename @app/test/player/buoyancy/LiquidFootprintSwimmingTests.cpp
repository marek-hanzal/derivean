#include "player/fixture/PlayerFootprintScenarios.hpp"

#include "world/type/SimulationWorldState.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "gpu/type/GpuSurfaceProbeResult.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::buoyancy {

// 2c. #110 review Finding 3: Live 4 m liquid ocean buoyancy & 3D swimming/diving (C dive, Space swim up, idle float).
bool verifyLiquidFootprintSwimming(
    engine::world::SimulationWorldState& gpuWorld,
    render::simulation::GpuSimulationEngine& simulationEngine,
    const engine::gpu::GpuSurfaceProbeResult& probe
) {
    using namespace derivean::engine;

    if (probe.footSolidFraction > 0.05f || probe.footMobileFluidDepthMeters < 2.5f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 3 liquid probe): solid=%.3f mobDepth=%.3f\n",
                     probe.footSolidFraction, probe.footMobileFluidDepthMeters);
        simulationEngine.shutdown();
        return false;
    }
    const float surfaceY = probe.playerFootSurfaceHeightMeters;
    const float eyeH = gpuWorld.cameraState.eyeHeightAboveSurfaceMeters;
    gpuWorld.cameraState.isWalkModeEnabled = true;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, surfaceY + eyeH, 0.0f};
    gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    gpuWorld.playerLocomotion.isGrounded = false;
    gpuWorld.latestSurfaceProbeResult = probe;

    player::PlayerLocomotionCommand diveCmd{};
    diveCmd.ascendInput = -1.0f; // C dive
    for (int f = 0; f < 60; ++f) {
        player::stepPlayerLocomotion(gpuWorld, diveCmd, 1.0 / 60.0);
    }
    const float afterDiveFeetY = gpuWorld.cameraState.surfacePositionMeters.y - eyeH;
    const float divedDepth = surfaceY - afterDiveFeetY;
    if (divedDepth < 1.5f || afterDiveFeetY < surfaceY - probe.footMobileFluidDepthMeters - 0.05f ||
        gpuWorld.playerLocomotion.isGrounded) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 3 C dive): dived=%.3f m feetY=%.3f surfY=%.3f grounded=%d\n",
                     divedDepth, afterDiveFeetY, surfaceY, gpuWorld.playerLocomotion.isGrounded ? 1 : 0);
        simulationEngine.shutdown();
        return false;
    }

    // Release all input while deeply submerged: Archimedes buoyancy must lift the player back upward.
    gpuWorld.cameraState.surfacePositionMeters.y = (surfaceY - 3.0f) + eyeH;
    gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    player::PlayerLocomotionCommand idleCmd{};
    for (int f = 0; f < 60; ++f) {
        player::stepPlayerLocomotion(gpuWorld, idleCmd, 1.0 / 60.0);
    }
    const float afterBuoyancyFeetY = gpuWorld.cameraState.surfacePositionMeters.y - eyeH;
    if (afterBuoyancyFeetY <= (surfaceY - 3.0f) + 0.5f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 3 buoyancy float): feetY=%.3f (from %.3f)\n",
                     afterBuoyancyFeetY, surfaceY - 3.0f);
        simulationEngine.shutdown();
        return false;
    }

    // Swim up with Space (+1): must ascend cleanly back toward the surface.
    gpuWorld.cameraState.surfacePositionMeters.y = (surfaceY - 2.5f) + eyeH;
    gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    player::PlayerLocomotionCommand climbCmd{};
    climbCmd.ascendInput = 1.0f;
    for (int f = 0; f < 45; ++f) {
        player::stepPlayerLocomotion(gpuWorld, climbCmd, 1.0 / 60.0);
    }
    const float afterSwimUpFeetY = gpuWorld.cameraState.surfacePositionMeters.y - eyeH;
    if (afterSwimUpFeetY <= (surfaceY - 2.5f) + 1.2f) {
        std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 3 swim up): feetY=%.3f\n", afterSwimUpFeetY);
        simulationEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #110 Finding 3 liquid buoyancy/swim: C-dive=%.2f m | idleFloat=+%.2f m | Space-swim=+%.2f m\n",
        divedDepth, afterBuoyancyFeetY - (surfaceY - 3.0f), afterSwimUpFeetY - (surfaceY - 2.5f)
    );
    return true;
}

} // namespace derivean::application::test::player_contract::buoyancy
