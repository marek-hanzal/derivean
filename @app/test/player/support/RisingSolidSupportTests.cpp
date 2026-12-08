#include "player/fixture/PlayerWaveScenarios.hpp"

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

namespace derivean::application::test::player_contract::support {

// 3d. Dynamic solid terrain rising > 0.28 m directly beneath the player capsule lifts player cleanly.
bool verifyRisingSolidSupport(const PlayerWaveFixture& fixture) {
    using namespace derivean::engine;

    auto& waveWorld = fixture.world;
    auto& waveEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;
    const float planetReferenceDepthMeters = fixture.planetReferenceDepthMeters;

    std::vector<gpu::GpuSurfaceCellState> upliftStates;
    if (!waveEngine.downloadActiveSurfaceStates(upliftStates)) {
        waveEngine.shutdown();
        return false;
    }
    for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
        const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
        for (std::size_t cellIndex = 0U; cellIndex < 512U * 512U; ++cellIndex) {
            auto& cell = upliftStates[domainBase + cellIndex];
            cell.fluidDepthMeters = referenceDepthMeters;
            cell.bedrockElevationMeters = 1.20f;
            cell.temperatureKelvin = 320.0f;
            cell.solidFraction = 1.0f;
            cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
        }
    }
    if (!waveEngine.uploadSurfaceStatesBlocking(upliftStates)) {
        waveEngine.shutdown();
        return false;
    }
    waveWorld.cameraState.isWalkModeEnabled = true;
    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, eyeHeightMeters, 0.0f};
    waveWorld.playerLocomotion.isGrounded = true;
    waveWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
    dispatchBlockingWaveProbe(fixture, 0.0);
    player::PlayerLocomotionCommand idleCommand{};
    player::stepPlayerLocomotion(waveWorld, idleCommand, 1.0 / 60.0);
    const float liftedFeetMeters = waveWorld.cameraState.surfacePositionMeters.y - eyeHeightMeters;
    if (liftedFeetMeters < 1.15f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#127 dynamic solid uplift > 0.28 m): liftedFeet=%.3f m (expected >= 1.15 m)\n",
            liftedFeetMeters
        );
        waveEngine.shutdown();
        return false;
    }
    std::printf("[test-gpu] #127 dynamic solid uplift (+1.20 m): liftedFeet=%.3f m (PASS)\n", liftedFeetMeters);
    return true;
}

} // namespace derivean::application::test::player_contract::support
