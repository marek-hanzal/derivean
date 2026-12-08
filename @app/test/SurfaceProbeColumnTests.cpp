#include "GpuContractTests.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include "material/fn/PhaseEquilibrium.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifySurfaceProbeColumnMeasurements(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    namespace material = derivean::simulation::material;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    constexpr std::array depthsMeters{0.0f, 1.0e-9f, 1.0e-4f, 1.0e-3f, 2.0e-3f};
    constexpr float temperatureKelvin = 290.0f;
    constexpr float velocityEastMetersPerSecond = 2.0f;
    constexpr float velocityNorthMetersPerSecond = -1.25f;
    constexpr float velocityToleranceMetersPerSecond = 1.0e-5f;
    constexpr auto centerIndex = gpu::gpuSurfaceDomainHalfDimension;
    constexpr float cellSpacingMeters = gpu::gpuSurfaceDomainSpacingMeters[0];
    const float waterSlot = static_cast<float>(material::computeGpuMaterialTableIndex(material::MaterialIdentifier::Water));
    const double specificEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(
        temperatureKelvin, material::MaterialIdentifier::Water
    );
    std::vector<gpu::GpuSurfaceCellState> surfaceStates(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t caseIndex = 0; caseIndex < depthsMeters.size(); ++caseIndex) {
        const float depthMeters = depthsMeters[caseIndex];
        auto& cell = surfaceStates[flatSurfaceIndex(0, centerIndex + caseIndex, centerIndex)];
        cell.fluidDepthMeters = depthMeters;
        cell.momentumEastMetersSquaredPerSecond = depthMeters * velocityEastMetersPerSecond;
        cell.momentumNorthMetersSquaredPerSecond = depthMeters * velocityNorthMetersPerSecond;
        cell.temperatureKelvin = temperatureKelvin;
        cell.depthTemperatureProduct = static_cast<float>(depthMeters * specificEnthalpy);
        cell.gpuMaterialIndex = waterSlot;
        cell.thermodynamicMaterialIndex = waterSlot;
    }
    if (!simulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
        return false;
    }

    bool passed = true;
    for (std::uint32_t caseIndex = 0; caseIndex < depthsMeters.size(); ++caseIndex) {
        const float eastMeters = (static_cast<float>(caseIndex) + 0.5f) * cellSpacingMeters;
        const glm::vec3 originMeters{eastMeters, 2.0f, -0.5f * cellSpacingMeters};
        worldState.cameraState.surfacePositionMeters = originMeters;
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (#230 acquire probe): %s\n", SDL_GetError());
            return false;
        }
        simulationEngine.dispatchFrameSimulation(
            commandBuffer, worldState, 0.0, originMeters, {0.0f, -1.0f, 0.0f}, false
        );
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (#230 submit probe): %s\n", SDL_GetError());
            return false;
        }
        simulationEngine.trackSubmittedFence(fence, false);
        simulationEngine.pollCompletedReadbacks(worldState, true);

        const auto& probe = worldState.latestSurfaceProbeResult;
        const float expectedDepthMeters = depthsMeters[caseIndex];
        const float expectedEastVelocity = expectedDepthMeters > 0.0f ? velocityEastMetersPerSecond : 0.0f;
        const float expectedNorthVelocity = expectedDepthMeters > 0.0f ? velocityNorthMetersPerSecond : 0.0f;
        const bool casePassed = probe.hasRayMetadata && probe.hasCrosshairRaySample &&
            probe.hitFoundFlag > 0.5f && probe.patchValidFlag > 0.5f &&
            probe.hitDomainIndex == 0.0f && probe.hitEastMeters == eastMeters &&
            probe.fluidDepthMeters == expectedDepthMeters && probe.footMobileFluidDepthMeters == expectedDepthMeters &&
            std::abs(probe.velocityEastMetersPerSecond - expectedEastVelocity) < velocityToleranceMetersPerSecond &&
            std::abs(probe.velocityNorthMetersPerSecond - expectedNorthVelocity) < velocityToleranceMetersPerSecond &&
            std::abs(probe.footFlowVelocityEastMetersPerSecond - expectedEastVelocity) < velocityToleranceMetersPerSecond &&
            std::abs(probe.footFlowVelocityNorthMetersPerSecond - expectedNorthVelocity) < velocityToleranceMetersPerSecond;
        std::printf(
            "[test-gpu] #230 depth=%g m: hit=%g foot=%g m, hit velocity=(%.5f,%.5f) foot velocity=(%.5f,%.5f) m/s %s\n",
            expectedDepthMeters, probe.fluidDepthMeters, probe.footMobileFluidDepthMeters,
            probe.velocityEastMetersPerSecond, probe.velocityNorthMetersPerSecond,
            probe.footFlowVelocityEastMetersPerSecond, probe.footFlowVelocityNorthMetersPerSecond,
            casePassed ? "PASS" : "FAIL"
        );
        passed = passed && casePassed;
    }
    return passed;
}

} // namespace derivean::application::test
