#include "surface/persistence/DepartureLedgerFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "math/type/Vector3Double.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <cstdio>
#include <cstring>

namespace derivean::application::test::surface::persistence {

void submitCommandBufferAndWait(
    const render::device::GraphicsDevice& graphicsDevice, SDL_GPUCommandBuffer* commandBuffer
) noexcept {
    SDL_GPUFence* submissionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (submissionFence != nullptr) {
        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &submissionFence, 1U);
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), submissionFence);
    } else {
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
}

bool verifyAllDomainsBitIdentical(
    const char* branchLabel,
    const std::vector<engine::gpu::GpuSurfaceCellState>& expectedStates,
    const std::vector<engine::gpu::GpuSurfaceCellState>& recoveredStates,
    const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& expectedLedger,
    const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& recoveredLedger
) {
    const bool cellsBitIdentical =
        recoveredStates.size() == expectedStates.size() &&
        std::memcmp(
            expectedStates.data(),
            recoveredStates.data(),
            expectedStates.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;
    const bool ledgerBitIdentical =
        std::memcmp(
            expectedLedger.data(),
            recoveredLedger.data(),
            expectedLedger.size() * sizeof(render::simulation::SurfaceDomainLedgerEntry)
        ) == 0;
    if (!cellsBitIdentical || !ledgerBitIdentical) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 P2 %s): cellsBitIdentical=%d ledgerBitIdentical=%d\n",
            branchLabel,
            cellsBitIdentical ? 1 : 0,
            ledgerBitIdentical ? 1 : 0
        );
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            std::fprintf(
                stderr,
                "  D%u events=%.0f vs %.0f | volume=%.6e vs %.6e | enthalpy=%.6e vs %.6e | radiated=%.3f vs %.3f\n",
                domainIndex,
                recoveredLedger[domainIndex].accountingEventCount,
                expectedLedger[domainIndex].accountingEventCount,
                readSurfaceBoundaryVolumeCubicMeters(recoveredLedger[domainIndex]),
                readSurfaceBoundaryVolumeCubicMeters(expectedLedger[domainIndex]),
                readSurfaceBoundaryEnthalpyKelvinCubicMeters(recoveredLedger[domainIndex]),
                readSurfaceBoundaryEnthalpyKelvinCubicMeters(expectedLedger[domainIndex]),
                readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(recoveredLedger[domainIndex]),
                readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(expectedLedger[domainIndex])
            );
        }
        return false;
    }
    return true;
}

const std::array<derivean::simulation::math::Vector3Double, 5> distantEvictionDirections = {{
    derivean::simulation::math::normalizeVector({1.0, 0.0, 0.0}),
    derivean::simulation::math::normalizeVector({-1.0, 0.0, 0.0}),
    derivean::simulation::math::normalizeVector({0.0, 1.0, 0.0}),
    derivean::simulation::math::normalizeVector({0.0, -1.0, 0.0}),
    derivean::simulation::math::normalizeVector({0.0, 0.0, 1.0}),
}};

bool prepareEvictedPathBReturn(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& simulationWorld,
    std::vector<engine::gpu::GpuSurfaceCellState>& outDepartedSurfaceStates,
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outDepartedBoundaryLedger
) {
    simulationWorld = engine::world::createInitialSimulationWorld(42ULL);
    simulationWorld.isSimulationPaused = false;
    engine::world::switchActiveViewMode(simulationWorld, engine::camera::ViewMode::SurfaceVoxels);
    simulationWorld.cameraState.isWalkModeEnabled = false;
    simulationWorld.cameraState.surfacePositionMeters.y = 5000.0f;
    if (!simulationEngine.initialize(graphicsDevice, simulationWorld)) {
        return false;
    }

    {
        const double consumedStepDeltaSeconds =
            engine::world::consumeFrameSimulationDeltaSeconds(simulationWorld, 1.0 / 60.0);
        SDL_GPUCommandBuffer* stepCommandBuffer =
            SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            stepCommandBuffer,
            simulationWorld,
            consumedStepDeltaSeconds,
            simulationWorld.cameraState.surfacePositionMeters,
            glm::vec3{0.0f, -1.0f, 0.0f},
            false
        );
        SDL_GPUFence* stepFence = SDL_SubmitGPUCommandBufferAndAcquireFence(stepCommandBuffer);
        if (stepFence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &stepFence, 1U);
        }
        simulationEngine.trackSubmittedFence(stepFence, false);
    }
    if (simulationWorld.completedSimulationSteps != 1ULL) {
        return false;
    }
    simulationWorld.isSimulationPaused = true;

    const float stepMetersPerFrame = 25000.0f / 60.0f;
    for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
        engine::world::moveSurfaceCameraAndReanchor(simulationWorld, stepMetersPerFrame, 0.0f, 0.0f);
        SDL_GPUCommandBuffer* flightCommandBuffer =
            SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        simulationEngine.dispatchFrameSimulation(
            flightCommandBuffer,
            simulationWorld,
            0.0,
            simulationWorld.cameraState.surfacePositionMeters,
            glm::vec3{0.0f, -1.0f, 0.0f},
            false
        );
        SDL_GPUFence* flightFence = SDL_SubmitGPUCommandBufferAndAcquireFence(flightCommandBuffer);
        simulationEngine.trackSubmittedFence(flightFence, false);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    const auto flownEndpointDirection = simulationWorld.surfaceAnchor.anchorDirection;
    if (!simulationEngine.downloadActiveSurfaceStates(outDepartedSurfaceStates) ||
        !simulationEngine.downloadSurfaceBoundaryLedger(outDepartedBoundaryLedger)) {
        return false;
    }

    for (const auto& distantDirection : distantEvictionDirections) {
        engine::world::switchActiveViewMode(simulationWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(simulationWorld, distantDirection);
        simulationEngine.preparePendingSurfaceTransition(simulationWorld);
    }

    engine::world::switchActiveViewMode(simulationWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(simulationWorld, flownEndpointDirection);
    simulationEngine.preparePendingSurfaceTransition(simulationWorld);
    return simulationEngine.isSurfaceTransitionInProgress() &&
           simulationWorld.activeViewMode == engine::camera::ViewMode::OrbitalGlobe;
}

} // namespace derivean::application::test::surface::persistence
