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

bool verifyCliffAndCornerContact(const SolidPlayerFixture& fixture) {
    using namespace derivean::engine;

    auto& gpuWorld = fixture.world;
    auto& simulationEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;

    // Finding 1a: 4 m solid cliff at E >= 0, 30 Hz Walk D+Shift+Ctrl from E = -0.38 m.
    setFlatSolidDomainZero(fixture, [](float eastM, float /*northM*/) { return (eastM >= 0.0f) ? 4.0f : 0.0f; });
    gpuWorld.cameraState.isWalkModeEnabled = true;
    gpuWorld.cameraState.surfaceYawRadians = 0.0f;
    gpuWorld.cameraState.surfacePitchRadians = 0.0f;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-0.38f, eyeHeightMeters, 0.0f};
    gpuWorld.playerLocomotion.isGrounded = true;
    gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    dispatchBlockingSolidProbe(fixture);
    {
        player::PlayerLocomotionCommand boostEast{};
        boostEast.rightInput = 1.0f;
        boostEast.sprintHeld = true;
        boostEast.boostHeld = true;
        player::stepPlayerLocomotion(gpuWorld, boostEast, 1.0 / 30.0);
        if (gpuWorld.cameraState.surfacePositionMeters.x >= -0.30f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 1a 30Hz Walk boost cliff): camX=%.4f (must stay < -0.30)\n",
                         gpuWorld.cameraState.surfacePositionMeters.x);
            simulationEngine.shutdown();
            return false;
        }
    }

    // Finding 1c: 60 Hz Fly D from E = -0.10 m, y = 1.80 m into 4 m cliff at E >= 0.
    gpuWorld.cameraState.isWalkModeEnabled = false;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-0.10f, 1.80f, 0.0f};
    dispatchBlockingSolidProbe(fixture);
    {
        player::PlayerLocomotionCommand flyEast{};
        flyEast.rightInput = 1.0f;
        player::stepPlayerLocomotion(gpuWorld, flyEast, 1.0 / 60.0);
        if (gpuWorld.cameraState.surfacePositionMeters.x >= -0.09f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 1c 60Hz Fly cliff): camX=%.4f (must stay <= -0.10)\n",
                         gpuWorld.cameraState.surfacePositionMeters.x);
            simulationEngine.shutdown();
            return false;
        }
    }

    // Finding 1b: 4 m solid corner E >= 0 && N >= 0, 60 Hz Walk diagonal W+D+Shift+Ctrl from (-0.25, -0.25).
    setFlatSolidDomainZero(fixture, [](float eastM, float northM) { return (eastM >= 0.0f && northM >= 0.0f) ? 4.0f : 0.0f; });
    gpuWorld.cameraState.isWalkModeEnabled = true;
    gpuWorld.cameraState.surfaceYawRadians = 0.0f;
    gpuWorld.cameraState.surfacePositionMeters = glm::vec3{-0.25f, eyeHeightMeters, 0.25f}; // E=-0.25, N=-0.25
    gpuWorld.playerLocomotion.isGrounded = true;
    gpuWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    for (int f = 0; f < 2; ++f) {
        dispatchBlockingSolidProbe(fixture);
        player::PlayerLocomotionCommand diagBoost{};
        diagBoost.forwardInput = 1.0f;
        diagBoost.rightInput = 1.0f;
        diagBoost.sprintHeld = true;
        diagBoost.boostHeld = true;
        player::stepPlayerLocomotion(gpuWorld, diagBoost, 1.0 / 60.0);
        const float curE = gpuWorld.cameraState.surfacePositionMeters.x;
        const float curN = -gpuWorld.cameraState.surfacePositionMeters.z;
        if (curE >= 0.0f && curN >= 0.0f) {
            std::fprintf(stderr, "[test-gpu] FAILED (#110 Finding 1b diagonal corner): E=%.4f N=%.4f inside cliff!\n",
                         curE, curN);
            simulationEngine.shutdown();
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test::player_contract::contact
