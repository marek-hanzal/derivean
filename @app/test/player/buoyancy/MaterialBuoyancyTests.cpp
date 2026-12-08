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

namespace derivean::application::test::player_contract::buoyancy {

// 3c. Density-coupled Archimedes buoyancy equilibrium:
//     ~2900 kg/m^3 silicate magma floats dramatically higher than ~998 kg/m^3 water,
//     and shallow 0.70 m submergence in magma immediately lifts upward (no 1.0 m dead-zone).
bool verifyMaterialBuoyancy(const PlayerWaveFixture& fixture) {
    using namespace derivean::engine;

    auto& waveWorld = fixture.world;
    auto& waveEngine = fixture.simulation;
    const float eyeHeightMeters = fixture.eyeHeightMeters;
    const float planetReferenceDepthMeters = fixture.planetReferenceDepthMeters;
    const float magmaMaterialSlot = fixture.magmaMaterialSlot;
    const float waterMaterialSlot = fixture.waterMaterialSlot;

    auto measureEquilibriumDraft = [&](float materialSlot, float temperatureKelvin, float enthalpyKelvin,
                                       float& outShallowRiseMeters) -> float {
        std::vector<gpu::GpuSurfaceCellState> fluidStates;
        if (!waveEngine.downloadActiveSurfaceStates(fluidStates)) {
            return -1.0f;
        }
        for (std::uint32_t domainIndex = 0U; domainIndex < 4U; ++domainIndex) {
            const float referenceDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            const std::size_t domainBase = static_cast<std::size_t>(domainIndex) * 512U * 512U;
            for (std::size_t cellIndex = 0U; cellIndex < 512U * 512U; ++cellIndex) {
                auto& cell = fluidStates[domainBase + cellIndex];
                cell.fluidDepthMeters = referenceDepthMeters;
                cell.bedrockElevationMeters = 0.0f;
                cell.temperatureKelvin = temperatureKelvin;
                cell.depthTemperatureProduct = referenceDepthMeters * enthalpyKelvin;
                cell.depthTemperatureProductLow = 0.0f;
                // The hydrostatic fixture starts at rest after the moving-wave checks.
                cell.depthRateMetersPerSecond = 0.0f;
                cell.solidFraction = 0.0f;
                cell.gpuMaterialIndex = materialSlot;
                cell.thermodynamicMaterialIndex = materialSlot;
                cell.thermalColumnDepthMeters = planetReferenceDepthMeters;
                cell.momentumEastMetersSquaredPerSecond = 0.0f;
                cell.momentumNorthMetersSquaredPerSecond = 0.0f;
            }
        }
        if (!waveEngine.uploadSurfaceStatesBlocking(fluidStates)) {
            return -1.0f;
        }

        waveWorld.cameraState.isWalkModeEnabled = true;
        waveWorld.cameraState.surfacePositionMeters = glm::vec3{0.0f, eyeHeightMeters, 0.0f};
        dispatchBlockingWaveProbe(fixture, 0.0);
        const float surfaceMeters = waveWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters;

        // Test shallow 0.70 m submergence (inside old 1.0 m dead-zone).
        waveWorld.cameraState.surfacePositionMeters.y = (surfaceMeters - 0.70f) + eyeHeightMeters;
        waveWorld.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        waveWorld.playerLocomotion.isGrounded = false;
        player::PlayerLocomotionCommand idleCommand{};
        for (int frameIndex = 0; frameIndex < 30; ++frameIndex) {
            player::stepPlayerLocomotion(waveWorld, idleCommand, 1.0 / 60.0);
        }
        outShallowRiseMeters = (waveWorld.cameraState.surfacePositionMeters.y - eyeHeightMeters) - (surfaceMeters - 0.70f);

        // Settle to hydrostatic equilibrium over 3.0 seconds (180 frames @ 60 Hz).
        for (int frameIndex = 0; frameIndex < 150; ++frameIndex) {
            player::stepPlayerLocomotion(waveWorld, idleCommand, 1.0 / 60.0);
        }
        const float settledFeetMeters = waveWorld.cameraState.surfacePositionMeters.y - eyeHeightMeters;
        return surfaceMeters - settledFeetMeters;
    };

    float magmaShallowRiseMeters = 0.0f;
    float waterShallowRiseMeters = 0.0f;
    const float magmaEquilibriumDraftMeters = measureEquilibriumDraft(
        magmaMaterialSlot, 2250.0f, 2250.0f + 400000.0f / 1200.0f, magmaShallowRiseMeters
    );
    const float waterEquilibriumDraftMeters = measureEquilibriumDraft(
        waterMaterialSlot, 293.15f, 293.15f + 333500.0f / 4182.0f, waterShallowRiseMeters
    );
    if (magmaShallowRiseMeters <= 0.10f ||
        magmaEquilibriumDraftMeters < 0.25f || magmaEquilibriumDraftMeters > 0.60f ||
        waterEquilibriumDraftMeters < 1.00f || waterEquilibriumDraftMeters > 1.40f ||
        (waterEquilibriumDraftMeters - magmaEquilibriumDraftMeters) < 0.55f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#127 Archimedes density buoyancy): magmaDraft=%.3f m (shallowRise=%.3f m) waterDraft=%.3f m\n",
            magmaEquilibriumDraftMeters, magmaShallowRiseMeters, waterEquilibriumDraftMeters
        );
        waveEngine.shutdown();
        return false;
    }
    std::printf(
        "[test-gpu] #127 Archimedes density buoyancy: magmaDraft=%.3f m (shallowRise=+%.3f m) | waterDraft=%.3f m (delta=+%.3f m)\n",
        magmaEquilibriumDraftMeters, magmaShallowRiseMeters,
        waterEquilibriumDraftMeters, waterEquilibriumDraftMeters - magmaEquilibriumDraftMeters
    );
    return true;
}

} // namespace derivean::application::test::player_contract::buoyancy
