#include "player/fixture/SolidPlayerFixture.hpp"

#include "gpu/type/GpuSurfaceCellState.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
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

namespace derivean::application::test::player_contract::contact {

bool verifyThinCliffSweep(const SolidPlayerFixture& fixture) {
    using namespace derivean::engine;

    auto& gpuWorld = fixture.world;
    auto& simulationEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;

    // (e) Finding 1 (P1): 1-voxel-wide (0.125 m, column 274: E in [2.25, 2.375) m) 30 m solid cliff in D0.
    //     141 m/s and 180 m/s Fly steps MUST be blocked cleanly before the thin cliff (never slip through coarse map).
    gpuWorld.pendingGpuShiftEastMeters = 0.0;
    gpuWorld.pendingGpuShiftNorthMeters = 0.0;
    std::vector<engine::gpu::GpuSurfaceCellState> thinCliffStates;
    if (!simulationEngine.downloadActiveSurfaceStates(thinCliffStates)) {
        simulationEngine.shutdown();
        return false;
    }
    for (std::uint32_t d = 0U; d < 4U; ++d) {
        const float refD = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[d];
        const std::size_t base = static_cast<std::size_t>(d) * 512U * 512U;
        for (std::uint32_t n = 0U; n < 512U; ++n) {
            for (std::uint32_t e = 0U; e < 512U; ++e) {
                auto& c = thinCliffStates[base + static_cast<std::size_t>(n) * 512U + e];
                const bool isThinWall = (d == 0U && e == 274U);
                c.fluidDepthMeters = refD;
                c.bedrockElevationMeters = isThinWall ? 30.0f : 0.0f;
                c.temperatureKelvin = 320.0f;
                c.solidFraction = 1.0f;
                c.thermalColumnDepthMeters = static_cast<float>(gpuWorld.planetConfiguration.referenceFluidDepthMeters);
            }
        }
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(thinCliffStates)) {
        simulationEngine.shutdown();
        return false;
    }
    gpuWorld.cameraState.isWalkModeEnabled = false;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 16.0f + eyeHeightMeters, 0.0f};
    gpuWorld.cameraState.surfaceYawRadians = 0.0f;
    gpuWorld.cameraState.surfacePitchRadians = 0.0f;
    dispatchBlockingSolidProbe(fixture, glm::vec3{0.0f, 16.0f + eyeHeightMeters, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f});

    for (const float testSpeed : {141.0f, 180.0f}) {
        gpuWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 16.0f + eyeHeightMeters, 0.0f};
        gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = testSpeed;
        player::PlayerLocomotionCommand flyRight{};
        flyRight.rightInput = 1.0f;
        player::stepPlayerLocomotion(gpuWorld, flyRight, 1.0 / 60.0);
        const float endEast = gpuWorld.cameraState.surfacePositionMeters.x;
        if (endEast >= 2.24f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#110 P1 1-voxel D0 cliff at %.0f m/s): endEast=%.3f m (expected < 2.24 m) | patchValid=%.1f patchCenter=(%.2f,%.2f) coarse[16..20]=(%.1f,%.1f,%.1f,%.1f,%.1f) fine[28..31]=(%.1f,%.1f,%.1f,%.1f)\n",
                testSpeed, endEast,
                gpuWorld.latestSurfaceProbeResult.patchValidFlag,
                gpuWorld.latestSurfaceProbeResult.patchCenterEastMeters,
                gpuWorld.latestSurfaceProbeResult.patchCenterNorthMeters,
                gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 16U],
                gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 17U],
                gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 18U],
                gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 19U],
                gpuWorld.latestSurfaceProbeResult.coarseSolidHeightPatch[16U * 32U + 20U],
                gpuWorld.latestSurfaceProbeResult.localSolidHeightPatch[16U * 32U + 28U],
                gpuWorld.latestSurfaceProbeResult.localSolidHeightPatch[16U * 32U + 29U],
                gpuWorld.latestSurfaceProbeResult.localSolidHeightPatch[16U * 32U + 30U],
                gpuWorld.latestSurfaceProbeResult.localSolidHeightPatch[16U * 32U + 31U]
            );
            simulationEngine.shutdown();
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test::player_contract::contact
