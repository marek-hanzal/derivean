#include "player/fixture/PlayerWaveScenarios.hpp"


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

namespace derivean::application::test::player_contract::buoyancy {

// 3h. #127 P2 Finding 3 regression: unintentional 15 cm wave submersion without pressing C must NEVER
//     turn plain W (pitch = -0.75 rad) into a dive command; camera must immediately recover above surface.
bool verifyAccidentalSubmergence(const PlayerWaveFixture& fixture) {
    using namespace derivean::engine;

    auto& waveWorld = fixture.world;
    auto& waveEngine = fixture.simulation;

    waveWorld.cameraState.isWalkModeEnabled = true;
    waveWorld.cameraState.surfaceYawRadians = 0.0f;
    waveWorld.cameraState.surfacePitchRadians = -0.75f;
    waveWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    waveWorld.playerLocomotion.isGrounded = false;
    waveWorld.playerLocomotion.isIntentionallySubmerged = false;
    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 1.0f, 0.0f};
    dispatchBlockingWaveProbe(fixture, 0.0);
    const float surfaceMeters = waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, surfaceMeters - 0.15f, 0.0f};

    player::PlayerLocomotionCommand walkForwardLookingDown{};
    walkForwardLookingDown.forwardInput = 1.0f;
    player::stepPlayerLocomotion(waveWorld, walkForwardLookingDown, 1.0 / 60.0);
    const float recoveredEyeMeters = waveWorld.cameraState.surfacePositionMeters.y;
    const float recoveredVerticalVelocity = waveWorld.playerLocomotion.verticalVelocityMetersPerSecond;
    if (recoveredEyeMeters < surfaceMeters + 0.12f || recoveredVerticalVelocity < 0.0f ||
        waveWorld.playerLocomotion.isIntentionallySubmerged) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#127 P2 Finding 3 unintentional submerge + W): eye=%.4f m (surf=%.4f m) vy=%.4f sub=%d\n",
            recoveredEyeMeters, surfaceMeters, recoveredVerticalVelocity,
            waveWorld.playerLocomotion.isIntentionallySubmerged ? 1 : 0
        );
        waveEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #127 P2 Finding 3 unintentional -15cm submerge + W(pitch=-0.75): eye=%.3f m (+%.3f m above surf) vy=%.2f (PASS)\n",
        recoveredEyeMeters, recoveredEyeMeters - surfaceMeters, recoveredVerticalVelocity
    );
    return true;
}

} // namespace derivean::application::test::player_contract::buoyancy
