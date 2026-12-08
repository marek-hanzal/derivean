#include "player/fixture/SolidPlayerFixture.hpp"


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

bool verifyHighSpeedCliffContact(const SolidPlayerFixture& fixture) {
    using namespace derivean::engine;

    auto& gpuWorld = fixture.world;
    auto& simulationEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;

    // Follow-up Finding 1a exact repro: D0 flat 0 m + 30 m solid cliff at E >= +1.5 m, Fly start
    // E = -1.0 m, feet = 16.0 m (eye = 17.62 m), wheel speed = 180 m/s, 1 frame D at 60 Hz (3.0 m step).
    setFlatSolidDomainZero(fixture, [](float eastM, float /*northM*/) { return (eastM >= 1.5f) ? 30.0f : 0.0f; });
    gpuWorld.cameraState.isWalkModeEnabled = false;
    gpuWorld.cameraState.surfaceYawRadians = 0.0f;
    gpuWorld.cameraState.surfacePitchRadians = 0.0f;
    gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 180.0f;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-1.0f, 16.0f + eyeHeightMeters, 0.0f};
    dispatchBlockingSolidProbe(fixture);
    {
        player::PlayerLocomotionCommand fastFlyEast{};
        fastFlyEast.rightInput = 1.0f;
        player::stepPlayerLocomotion(gpuWorld, fastFlyEast, 1.0 / 60.0);
        const float afterE = gpuWorld.cameraState.surfacePositionMeters.x;
        dispatchBlockingSolidProbe(fixture);
        const float probeGroundAfter = gpuWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
        if (afterE >= 1.5f || probeGroundAfter > 1.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#110 follow-up Finding 1a 180m/s Fly 30m cliff): afterE=%.3f m (must < 1.5) probeGround=%.2f m\n",
                afterE, probeGroundAfter
            );
            simulationEngine.shutdown();
            return false;
        }
    }

    // Follow-up Finding 1b: 30 m cliff beyond coarse +/-16 m patch at E >= +20.0 m, 2400 m/s Fly (40 m/frame).
    // Unverified coverage past +/-16 m must block blind jump on frame 1, then stop cleanly before E = +20.0 m.
    setFlatSolidDomainZero(fixture, [](float eastM, float /*northM*/) { return (eastM >= 20.0f) ? 30.0f : 0.0f; });
    gpuWorld.cameraState.isWalkModeEnabled = false;
    gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 2400.0f;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-1.0f, 16.0f + eyeHeightMeters, 0.0f};
    for (int step = 0; step < 3; ++step) {
        dispatchBlockingSolidProbe(fixture);
        player::PlayerLocomotionCommand ultraFastEast{};
        ultraFastEast.rightInput = 1.0f;
        player::stepPlayerLocomotion(gpuWorld, ultraFastEast, 1.0 / 60.0);
        if (gpuWorld.cameraState.surfacePositionMeters.x >= 20.0f) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#110 follow-up Finding 1b unverified coverage cliff): step=%d E=%.3f >= 20.0\n",
                step, gpuWorld.cameraState.surfacePositionMeters.x
            );
            simulationEngine.shutdown();
            return false;
        }
    }
    gpuWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;
    return true;
}

} // namespace derivean::application::test::player_contract::contact
