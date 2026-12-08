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

namespace derivean::application::test::player_contract::waves {

// 3f. #127 P2 Finding 1 regression: narrow 0.50 m wide +3.50 m liquid wave crest in E in [0.50, 1.00] m
//     over -4.0 m seabed crossed by a single boosted Fly frame (E = 0 -> 1.50 m, dt = 1/30 s, eye = 1.87 m).
//     Swept wave-height collision must lift the camera cleanly ABOVE the +3.50 m mid-step crest!
bool verifyNarrowWaveSweep(const PlayerWaveFixture& fixture) {
    using namespace derivean::engine;

    auto& waveWorld = fixture.world;
    auto& waveEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;
    const float planetReferenceDepthMeters = fixture.planetReferenceDepthMeters;
    const float magmaMaterialSlot = fixture.magmaMaterialSlot;

    waveWorld.pendingGpuShiftEastMeters = 0.0;
    waveWorld.pendingGpuShiftNorthMeters = 0.0;
    std::vector<gpu::GpuSurfaceCellState> narrowCrestStates;
    if (!waveEngine.downloadActiveSurfaceStates(narrowCrestStates)) {
        waveEngine.shutdown();
        return false;
    }
    for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
        const float spacingMeters = gpu::gpuSurfaceDomainSpacingMeters[domainIndex];
        const float halfSpanMeters = 256.0f * spacingMeters;
        const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
        for (std::uint32_t northCell = 0U; northCell < 512U; ++northCell) {
            for (std::uint32_t eastCell = 0U; eastCell < 512U; ++eastCell) {
                const float eastMeters = (static_cast<float>(eastCell) + 0.5f) * spacingMeters - halfSpanMeters;
                auto& cell = narrowCrestStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                const bool inNarrowCrest = (eastMeters >= 0.50f && eastMeters < 1.00f);
                cell.bedrockElevationMeters = 0.0f;
                cell.fluidDepthMeters = referenceDepthMeters + (inNarrowCrest ? 3.50f : 0.0f);
                cell.temperatureKelvin = 2250.0f;
                cell.depthTemperatureProduct = cell.fluidDepthMeters * (2250.0f + 400000.0f / 1200.0f);
                cell.depthTemperatureProductLow = 0.0f;
                cell.solidFraction = 0.0f;
                cell.gpuMaterialIndex = magmaMaterialSlot;
                cell.thermodynamicMaterialIndex = magmaMaterialSlot;
                cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                cell.momentumEastMetersSquaredPerSecond = 0.0f;
                cell.momentumNorthMetersSquaredPerSecond = 0.0f;
            }
        }
    }
    if (!waveEngine.uploadSurfaceStatesBlocking(narrowCrestStates)) {
        waveEngine.shutdown();
        return false;
    }
    waveWorld.cameraState.isWalkModeEnabled = false;
    waveWorld.cameraState.surfaceYawRadians = 0.0f;
    waveWorld.cameraState.surfacePitchRadians = 0.0f;
    waveWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;
    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 1.87f, 0.0f};
    dispatchBlockingWaveProbe(fixture, 0.0);

    player::PlayerLocomotionCommand singleBoostedFlyEast{};
    singleBoostedFlyEast.rightInput = 1.0f;
    singleBoostedFlyEast.boostHeld = true;
    player::stepPlayerLocomotion(waveWorld, singleBoostedFlyEast, 1.0 / 30.0);
    const float postStepEastMeters = waveWorld.cameraState.surfacePositionMeters.x;
    const float postStepEyeElevationMeters = waveWorld.cameraState.surfacePositionMeters.y;
    const float postStepFeetElevationMeters = postStepEyeElevationMeters - eyeHeightMeters;
    if (postStepEastMeters < 1.25f || postStepFeetElevationMeters < 3.60f ||
        postStepEyeElevationMeters < 3.50f + 0.08f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#127 P2 Finding 1 narrow 0.50m Fly wave crest): endEast=%.3f m endFeet=%.3f m endEye=%.3f m (expected feet>=3.60 m)\n",
            postStepEastMeters, postStepFeetElevationMeters, postStepEyeElevationMeters
        );
        waveEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #127 P2 Finding 1 narrow 0.50m +3.50m Fly crest (1 frame): endEast=%.2f m endFeet=%.2f m endEye=%.2f m (PASS)\n",
        postStepEastMeters, postStepFeetElevationMeters, postStepEyeElevationMeters
    );
    return true;
}

} // namespace derivean::application::test::player_contract::waves
