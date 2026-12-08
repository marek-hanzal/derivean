#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/PhaseEquilibrium.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyPlayerSupportBySurfaceMaterial(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    using simulation::material::MaterialIdentifier;

    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.isWalkModeEnabled = true;
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    struct LayerFixture {
        MaterialIdentifier material;
        const char* name;
        float temperatureKelvin;
        bool supportsPlayer;
    };
    constexpr std::array fixtures{
        LayerFixture{MaterialIdentifier::Sand, "sand", 290.0f, true},
        LayerFixture{MaterialIdentifier::Water, "water", 290.0f, false},
        LayerFixture{MaterialIdentifier::SilicateMagma, "silicate melt", 2250.0f, false},
    };
    constexpr float layerDepthMeters = 4.0f;
    constexpr float heightToleranceMeters = 0.001f;
    constexpr auto centerPatchSample = 16U * gpu::kGpuSurfaceProbePatchDimension + 16U;
    const float eyeHeightMeters = worldState.cameraState.eyeHeightAboveSurfaceMeters;
    std::vector<gpu::GpuSurfaceCellState> surfaceStates(gpu::gpuSurfaceTotalCellCount);

    bool passed = true;
    for (const auto& fixture : fixtures) {
        gpu::GpuSurfaceCellState cell{};
        cell.fluidDepthMeters = layerDepthMeters;
        cell.temperatureKelvin = fixture.temperatureKelvin;
        cell.depthTemperatureProduct = layerDepthMeters * static_cast<float>(
            simulation::material::computeSpecificEnthalpyEquivalentKelvin(fixture.temperatureKelvin, fixture.material)
        );
        // The granular solver also stores zero here so the sand can flow under Coulomb friction.
        cell.solidFraction = 0.0f;
        cell.gpuMaterialIndex = static_cast<float>(simulation::material::computeGpuMaterialTableIndex(fixture.material));
        cell.thermodynamicMaterialIndex = cell.gpuMaterialIndex;
        for (std::uint32_t domain = 0; domain < gpu::gpuSurfaceDomainCount; ++domain) {
            cell.bedrockElevationMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain] - layerDepthMeters;
            std::fill_n(surfaceStates.begin() + flatSurfaceIndex(domain, 0, 0), gpu::gpuSurfaceCellsPerDomain, cell);
        }
        if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
            return false;
        }

        // The offset position exercises the fine-patch fallback and the D1 coarse max-pool.
        for (const float eastMeters : {0.0f, 40.0f}) {
            worldState.playerLocomotion = {};
            worldState.cameraState.surfacePositionMeters = {eastMeters, eyeHeightMeters, 0.0f};
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                std::fprintf(stderr, "[test-gpu] FAILED (#201 probe command): %s\n", SDL_GetError());
                return false;
            }
            simulationEngine.dispatchFrameSimulation(
                commandBuffer, worldState, 0.0, {eastMeters, eyeHeightMeters, 0.0f}, {0.0f, -1.0f, 0.0f}, false
            );
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            if (fence == nullptr) {
                std::fprintf(stderr, "[test-gpu] FAILED (#201 probe submission): %s\n", SDL_GetError());
                return false;
            }
            simulationEngine.trackSubmittedFence(fence, false);
            simulationEngine.pollCompletedReadbacks(worldState, true);

            const auto& probe = worldState.latestSurfaceProbeResult;
            const float fineGapMeters =
                probe.localSurfaceHeightPatch[centerPatchSample] - probe.localSolidHeightPatch[centerPatchSample];
            const float coarseGapMeters =
                probe.coarseSurfaceHeightPatch[centerPatchSample] - probe.coarseSolidHeightPatch[centerPatchSample];
            const float expectedGapMeters = fixture.supportsPlayer ? 0.0f : layerDepthMeters;
            const bool probePassed = probe.patchValidFlag >= 0.5f && probe.patchCenterEastMeters == eastMeters &&
                probe.footGpuMaterialIndex == cell.gpuMaterialIndex && probe.footSolidFraction == 0.0f &&
                std::abs(probe.footMobileFluidDepthMeters - expectedGapMeters) < heightToleranceMeters &&
                std::abs(fineGapMeters - expectedGapMeters) < heightToleranceMeters &&
                std::abs(coarseGapMeters - expectedGapMeters) < heightToleranceMeters;

            const float startingFeetMeters = probe.footCenterSurfaceHeightMeters - (fixture.supportsPlayer ? 0.0f : 1.4f);
            worldState.cameraState.surfacePositionMeters.y = startingFeetMeters + eyeHeightMeters;
            for (int frameIndex = 0; frameIndex < 60; ++frameIndex) {
                player::stepPlayerLocomotion(worldState, {}, 1.0 / 60.0);
            }
            const float finalFeetMeters = worldState.cameraState.surfacePositionMeters.y - eyeHeightMeters;
            const bool locomotionPassed = fixture.supportsPlayer
                ? (worldState.playerLocomotion.isGrounded && std::abs(finalFeetMeters - startingFeetMeters) < heightToleranceMeters)
                : (!worldState.playerLocomotion.isGrounded && finalFeetMeters > startingFeetMeters + 0.05f &&
                   finalFeetMeters < probe.footCenterSurfaceHeightMeters);
            std::printf("[test-gpu] #201 %s E=%.0f m: foot liquid=%.3f m fine gap=%.3f m coarse gap=%.3f m "
                        "feet change=%+.3f m %s\n",
                fixture.name, eastMeters, probe.footMobileFluidDepthMeters, fineGapMeters, coarseGapMeters,
                finalFeetMeters - startingFeetMeters, (probePassed && locomotionPassed) ? "PASS" : "FAIL");
            passed = passed && probePassed && locomotionPassed;
        }
    }
    return passed;
}

} // namespace derivean::application::test
