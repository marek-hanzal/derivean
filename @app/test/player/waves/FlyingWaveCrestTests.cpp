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

// 3b. Low-altitude Fly sweep directly into a steep +3.5 m liquid wave crest:
//     must ride smoothly over the wave crest while maintaining eyeY >= localWaveSurfaceY + 0.08 m.
bool verifyFlyingWaveCrest(const PlayerWaveFixture& fixture) {
    using namespace derivean::engine;

    auto& waveWorld = fixture.world;
    auto& waveEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;
    const float planetReferenceDepthMeters = fixture.planetReferenceDepthMeters;
    const float magmaMaterialSlot = fixture.magmaMaterialSlot;

    waveWorld.pendingGpuShiftEastMeters = 0.0;
    waveWorld.pendingGpuShiftNorthMeters = 0.0;
    std::vector<gpu::GpuSurfaceCellState> crestStates;
    if (!waveEngine.downloadActiveSurfaceStates(crestStates)) {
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
                auto& cell = crestStates[domainBase + static_cast<std::size_t>(northCell) * 512U + eastCell];
                const float crestAdditionMeters = (eastMeters >= 1.25f) ? 3.5f : 0.0f;
                cell.fluidDepthMeters = referenceDepthMeters + crestAdditionMeters;
                cell.bedrockElevationMeters = 0.0f;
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
    if (!waveEngine.uploadSurfaceStatesBlocking(crestStates)) {
        waveEngine.shutdown();
        return false;
    }

    waveWorld.cameraState.isWalkModeEnabled = false;
    waveWorld.cameraState.surfaceYawRadians = 0.0f;
    waveWorld.cameraState.surfacePitchRadians = 0.0f;
    waveWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 18.0f;
    waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, 0.25f + eyeHeightMeters, 0.0f};
    float minimumFlyEyeClearanceMeters = 1.0e9f;
    for (int stepIndex = 0; stepIndex < 12; ++stepIndex) {
        dispatchBlockingWaveProbe(fixture, 0.0);
        player::PlayerLocomotionCommand flyRightCommand{};
        flyRightCommand.rightInput = 1.0f;
        player::stepPlayerLocomotion(waveWorld, flyRightCommand, 1.0 / 60.0);
        dispatchBlockingWaveProbe(fixture, 0.0);
        const float eyeClearanceMeters =
            waveWorld.cameraState.surfacePositionMeters.y -
            waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;
        minimumFlyEyeClearanceMeters = std::min(minimumFlyEyeClearanceMeters, eyeClearanceMeters);
    }
    const float endEastMeters = waveWorld.cameraState.surfacePositionMeters.x;
    const float endFeetElevationMeters = waveWorld.cameraState.surfacePositionMeters.y - eyeHeightMeters;
    if (endEastMeters < 2.5f || endFeetElevationMeters < 3.60f || minimumFlyEyeClearanceMeters < 0.08f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#127 low-alt Fly wave crest): endEast=%.2f m endFeet=%.2f m minEyeClear=%.3f m\n",
            endEastMeters, endFeetElevationMeters, minimumFlyEyeClearanceMeters
        );
        waveEngine.shutdown();
        return false;
    }
    waveWorld.cameraState.surfaceMoveSpeedMetersPerSecond = 12.0f;
    std::printf(
        "[test-gpu] #127 low-alt Fly sweep over +3.5 m liquid crest: endEast=%.2f m endFeet=%.2f m minEyeClear=%.2f m\n",
        endEastMeters, endFeetElevationMeters, minimumFlyEyeClearanceMeters
    );
    return true;
}

} // namespace derivean::application::test::player_contract::waves
