#include "player/probe/ConservativeCrosshairChecks.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numbers>
#include <vector>

namespace derivean::application::test::player_contract::probe {

bool verifyConservativeCrosshairProbe172(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::engine;
    auto worldState = world::createInitialSimulationWorld(42ULL);
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    std::vector<gpu::GpuSurfaceCellState> surfaceStates(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domain = 0; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        gpu::GpuSurfaceCellState flatCell{};
        flatCell.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[domain];
        flatCell.temperatureKelvin = 300.0f;
        flatCell.depthTemperatureProduct = flatCell.fluidDepthMeters * flatCell.temperatureKelvin;
        flatCell.solidFraction = 1.0f;
        std::fill_n(surfaceStates.begin() + flatSurfaceIndex(domain, 0, 0), gpu::gpuSurfaceCellsPerDomain, flatCell);
    }
    // Isolated steps start at East 8.125 m, 34 m, and 264 m in the three fine domains.
    surfaceStates[flatSurfaceIndex(0, 321, 256)].bedrockElevationMeters = 2.0f;
    surfaceStates[flatSurfaceIndex(1, 290, 256)].bedrockElevationMeters = 10.0f;
    surfaceStates[flatSurfaceIndex(2, 289, 256)].bedrockElevationMeters = 40.0f;
    if (!gpuSimulationEngine.uploadSurfaceStatesBlocking(surfaceStates)) {
        return false;
    }

    auto verifyRay = [&](const glm::vec3& origin, const glm::vec3& direction, int expectedDomain, float expectedEast) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (#172 probe command): %s\n", SDL_GetError());
            return false;
        }
        gpuSimulationEngine.dispatchFrameSimulation(commandBuffer, worldState, 0.0, origin, direction, false);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (#172 probe submission): %s\n", SDL_GetError());
            return false;
        }
        gpuSimulationEngine.trackSubmittedFence(fence, false);
        gpuSimulationEngine.pollCompletedReadbacks(worldState, true);
        const auto& probe = gpuSimulationEngine.latestProbeResult();
        const bool passed = expectedDomain < 0
            ? probe.hitFoundFlag < 0.5f
            : probe.hitFoundFlag >= 0.5f && probe.hitDomainIndex == static_cast<float>(expectedDomain) &&
                std::abs(probe.hitEastMeters - expectedEast) < 0.0005f;
        if (!passed) {
            std::fprintf(stderr, "[test-gpu] FAILED (#172 crosshair): origin=(%.6f,%.3f,%.6f) "
                "expected domain=%d east=%.6f, hit=%.0f domain=%.0f east=%.6f\n",
                origin.x, origin.y, origin.z, expectedDomain, expectedEast,
                probe.hitFoundFlag, probe.hitDomainIndex, probe.hitEastMeters);
        }
        return passed;
    };

    int wallHits = 0;
    for (int originIndex = 0; originIndex < 12; ++originIndex) {
        wallHits += verifyRay({-0.01f * static_cast<float>(originIndex), 1.0f, -0.0625f}, {1, 0, 0}, 0, 8.125f);
    }
    const bool westwardFace = verifyRay({12, 1, -0.0625f}, {-1, 0, 0}, 0, 8.25f);
    const bool shortCorner = verifyRay({0, 1, 8.0005f}, glm::normalize(glm::vec3{1, 0, -1}), 0, 8.125f);
    const bool domainOneEntry = verifyRay({30, 1, -0.5f}, {1, 0, 0}, 1, 34.0f);
    const bool domainTwoEntry = verifyRay({252, 1, -0.5f}, {1, 0, 0}, 2, 264.0f);
    const glm::vec3 diagonal = glm::normalize(glm::vec3{1, 0, -1});
    const bool domainOneCorner = verifyRay({30, 1, 3.0005f}, diagonal, 1, 34.0f);
    const bool domainTwoCorner = verifyRay({252, 1, 4.0005f}, diagonal, 2, 264.0f);
    // Clearance crosses zero just inside D1. Leave a sub-millimeter margin for backend rounding.
    const bool closingFace = verifyRay(
        {1.031567931f, 989.09912109375f, 0}, {0.249616832f, -0.968344688f, 0}, 1, 256.0f
    );
    const float outerEastEdge = 256.0f * gpu::gpuSurfaceDomainSpacingMeters[3];
    const bool outerEastWall = verifyRay({outerEastEdge, 8000, 0}, {0, -1, 0}, 3, outerEastEdge);
    const bool outerWestWall = verifyRay({-outerEastEdge, 8000, 0}, {0, -1, 0}, 3, -outerEastEdge);
    const bool sky = verifyRay({0, 1, 0}, glm::normalize(glm::vec3{0.25f, 0.5f, -1}), -1, 0);
    const bool horizontalSky = verifyRay({0, 8000, 0}, diagonal, -1, 0);
    std::printf("[test-gpu] #172 wall hits=%d/12 west=%d corners(D0/D1/D2)=%d/%d/%d D1=%d D2=%d exit=%d outer=%d/%d sky=%d/%d\n",
        wallHits, westwardFace, shortCorner, domainOneCorner, domainTwoCorner, domainOneEntry, domainTwoEntry,
        closingFace, outerEastWall, outerWestWall, sky, horizontalSky);
    return wallHits == 12 && westwardFace && shortCorner && domainOneEntry && domainTwoEntry &&
        domainOneCorner && domainTwoCorner && closingFace && outerEastWall && outerWestWall && sky && horizontalSky;
}

} // namespace derivean::application::test::player_contract::probe
