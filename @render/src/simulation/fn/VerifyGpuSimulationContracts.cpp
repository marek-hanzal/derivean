#include "simulation/fn/VerifyGpuSimulationContracts.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::render::simulation {

namespace {

std::size_t flatSurfaceIndex(std::uint32_t domainIndex, std::uint32_t eastIndex, std::uint32_t northIndex) noexcept {
    return static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain +
           static_cast<std::size_t>(northIndex) * engine::gpu::gpuSurfaceDomainDimension +
           static_cast<std::size_t>(eastIndex);
}

void stepEngineFixedFrame(
    const device::GraphicsDevice& graphicsDevice,
    GpuSimulationEngine& engine,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) {
    engine.preparePendingSurfaceTransition(worldState);
    const double consumedSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, stepDeltaSeconds);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    engine.dispatchFrameSimulation(
        commandBuffer,
        worldState,
        consumedSeconds,
        glm::vec3{0.0f, 2.0f, 0.0f},
        glm::vec3{0.0f, -0.5f, -0.866f},
        false
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence != nullptr) {
        SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
    }
}

} // namespace

bool verifyDeterministicSurfaceCouplingOverlap(
    const device::GraphicsDevice& graphicsDevice,
    GpuSimulationEngine& gpuSimulationEngine
) {
    // Construct nonuniform overlap state matching issue #73:
    // Fine cell (15, 256) reads coarse cells (225..226, 255..256), while coarse cell (226, 256)
    // is written by Direction 1 (Fine -> Coarse 8x8 restriction).
    std::vector<engine::gpu::GpuSurfaceCellState> initialStates(engine::gpu::gpuSurfaceTotalCellCount);

    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const float referenceDepth = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
            for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                float depthMeters = referenceDepth;
                float temperatureKelvin = 2200.0f;

                if (domainIndex == 0U) {
                    const std::uint32_t edgeDistance = std::min(
                        std::min(east, 511U - east),
                        std::min(north, 511U - north)
                    );
                    if (edgeDistance < 16U) {
                        depthMeters = 3.0f;
                        temperatureKelvin = 2100.0f;
                    } else {
                        depthMeters = 5.5f;
                        temperatureKelvin = 2400.0f;
                    }
                } else if (domainIndex == 1U) {
                    const float eastGradient = 0.01f * static_cast<float>(static_cast<int>(east) - 224);
                    depthMeters = referenceDepth + eastGradient;
                    temperatureKelvin = 2200.0f + 0.5f * static_cast<float>(static_cast<int>(east) - 224);
                }

                initialStates[flatSurfaceIndex(domainIndex, east, north)] = engine::gpu::GpuSurfaceCellState{
                    depthMeters,
                    0.0f,
                    0.0f,
                    temperatureKelvin,
                    depthMeters * temperatureKelvin,
                    0.0f,
                    0.0f,
                    1.0f,
                };
            }
        }
    }

    std::vector<engine::gpu::GpuSurfaceCellState> firstRunOutput;
    std::vector<engine::gpu::GpuSurfaceCellState> repeatedRunOutput;

    constexpr int repetitionCount = 5;
    for (int runIndex = 0; runIndex < repetitionCount; ++runIndex) {
        if (!gpuSimulationEngine.uploadSurfaceStatesBlocking(initialStates)) {
            return false;
        }
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuSimulationEngine.dispatchTwoWaySurfaceCoupling(commandBuffer);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence != nullptr) {
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
        }

        auto& targetBuffer = (runIndex == 0) ? firstRunOutput : repeatedRunOutput;
        if (!gpuSimulationEngine.downloadActiveSurfaceStates(targetBuffer)) {
            return false;
        }
        if (runIndex > 0) {
            if (std::memcmp(
                    firstRunOutput.data(),
                    repeatedRunOutput.data(),
                    firstRunOutput.size() * sizeof(engine::gpu::GpuSurfaceCellState)
                ) != 0) {
                std::fprintf(stderr, "[verify-#73] FAILED: non-deterministic coupling output across repeated runs!\n");
                return false;
            }
        }
    }

    // Analytical check at fine (15, 256): Direction 0 must read the committed pre-restriction coarse state.
    const float haloRamp = 1.0f - (15.0f / 16.0f);
    const float blendFactor = haloRamp * haloRamp * 0.45f;
    const float expectedCoarseSampleDepth = 16.01f + 0.4375f * 0.01f;
    const float expectedTargetFineDepth = 4.0f + (expectedCoarseSampleDepth - 16.0f);
    const float expectedFineDepth = 3.0f + (expectedTargetFineDepth - 3.0f) * blendFactor;
    const float actualFineDepth = firstRunOutput[flatSurfaceIndex(0U, 15U, 256U)].fluidDepthMeters;

    // Analytical check at coarse (226, 256): Direction 1 restricts fine interior [16..23] x [256..263] (all 5.5 m).
    const float initialCoarse226Depth = 16.02f;
    const float expectedTargetCoarseDepth = 16.0f + (5.5f - 4.0f);
    const float expectedCoarseDepth = initialCoarse226Depth + (expectedTargetCoarseDepth - initialCoarse226Depth) * 0.35f;
    const float actualCoarseDepth = firstRunOutput[flatSurfaceIndex(1U, 226U, 256U)].fluidDepthMeters;

    const bool fineMatchesCommittedPreRestriction = std::abs(actualFineDepth - expectedFineDepth) < 1.0e-5f;
    const bool coarseMatchesRestriction = std::abs(actualCoarseDepth - expectedCoarseDepth) < 1.0e-5f;
    if (!fineMatchesCommittedPreRestriction || !coarseMatchesRestriction) {
        std::fprintf(
            stderr,
            "[verify-#73] FAILED: fine(15,256)=%.6f (expected %.6f), coarse(226,256)=%.6f (expected %.6f)\n",
            actualFineDepth,
            expectedFineDepth,
            actualCoarseDepth,
            expectedCoarseDepth
        );
        return false;
    }
    return true;
}

bool verifyLandingPersistenceAndWorldAccounting(const device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState referenceWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::SimulationWorldState detourWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::SurfaceVoxels);
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::SurfaceVoxels);

    // 1. Verify exact discrete zero-mean sub-grid accounting on initial surface domains.
    const auto initialZeroMeanCheck = engine::gpu::buildGpuInitialSurfaceDomains(
        referenceWorld.planetGrid,
        referenceWorld.planetConfiguration,
        referenceWorld.currentPlanetState,
        referenceWorld.surfaceAnchor,
        0.0,
        *referenceWorld.performanceThreadPool
    );
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        double depthSum = 0.0;
        const std::size_t domainOffset = static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
        for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
            depthSum += static_cast<double>(initialZeroMeanCheck[domainOffset + cellOffset].fluidDepthMeters);
        }
        const double meanDepth = depthSum / static_cast<double>(engine::gpu::gpuSurfaceCellsPerDomain);
        const double referenceDepth = static_cast<double>(engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex]);
        if (std::abs(meanDepth - referenceDepth) > 1.0e-4) {
            std::fprintf(stderr, "[verify-#72] FAILED: domain %u initial mean depth %.6f != %.6f\n", domainIndex, meanDepth, referenceDepth);
            return false;
        }
    }

    GpuSimulationEngine referenceEngine;
    GpuSimulationEngine detourEngine;
    if (!referenceEngine.initialize(graphicsDevice, referenceWorld) ||
        !detourEngine.initialize(graphicsDevice, detourWorld)) {
        return false;
    }

    const auto siteADirection = detourWorld.surfaceAnchor.anchorDirection;
    const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0); // Exact antipode

    // Advance both worlds 10 steps (0.16 s) at Site A.
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        stepEngineFixedFrame(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineFixedFrame(graphicsDevice, detourEngine, detourWorld, 0.016);
    }

    // 2. Verify same-site re-landing at committed instant preserves evolved state bit-identically.
    std::vector<engine::gpu::GpuSurfaceCellState> beforeSameSiteReland;
    std::vector<engine::gpu::GpuSurfaceCellState> afterSameSiteReland;
    if (!detourEngine.downloadActiveSurfaceStates(beforeSameSiteReland)) {
        return false;
    }
    const double clockBeforeReland = detourWorld.elapsedSimulationSeconds;
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    detourEngine.preparePendingSurfaceTransition(detourWorld);
    if (!detourEngine.downloadActiveSurfaceStates(afterSameSiteReland)) {
        return false;
    }
    if (detourWorld.elapsedSimulationSeconds != clockBeforeReland ||
        std::memcmp(
            beforeSameSiteReland.data(),
            afterSameSiteReland.data(),
            beforeSameSiteReland.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) != 0) {
        std::fprintf(stderr, "[verify-#72] FAILED: same-site re-landing altered live evolved surface state!\n");
        return false;
    }

    // 3. Detour to antipode Site B, advance 10 steps (0.16 s -> t = 0.32 s), then return to Site A.
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteBDirection);
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        stepEngineFixedFrame(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineFixedFrame(graphicsDevice, detourEngine, detourWorld, 0.016);
    }
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    detourEngine.preparePendingSurfaceTransition(detourWorld);

    // Compare Site A surface states and global planet mass/thermal budgets against no-detour reference.
    std::vector<engine::gpu::GpuSurfaceCellState> referenceSurfaceAtT2;
    std::vector<engine::gpu::GpuSurfaceCellState> returnedSurfaceAtT2;
    if (!referenceEngine.downloadActiveSurfaceStates(referenceSurfaceAtT2) ||
        !detourEngine.downloadActiveSurfaceStates(returnedSurfaceAtT2) ||
        !referenceEngine.syncCurrentPlanetStateBlocking(referenceWorld) ||
        !detourEngine.syncCurrentPlanetStateBlocking(detourWorld)) {
        return false;
    }

    const bool returnedSurfaceBitIdentical = (std::memcmp(
        referenceSurfaceAtT2.data(),
        returnedSurfaceAtT2.data(),
        referenceSurfaceAtT2.size() * sizeof(engine::gpu::GpuSurfaceCellState)
    ) == 0);

    const double massBudgetDelta =
        std::abs(detourWorld.latestPlanetDiagnostics.totalMagmaMassKilograms -
                 referenceWorld.latestPlanetDiagnostics.totalMagmaMassKilograms) /
        referenceWorld.latestPlanetDiagnostics.totalMagmaMassKilograms;
    const double thermalBudgetDelta =
        std::abs(detourWorld.latestPlanetDiagnostics.totalThermalEnergyJoules -
                 referenceWorld.latestPlanetDiagnostics.totalThermalEnergyJoules) /
        referenceWorld.latestPlanetDiagnostics.totalThermalEnergyJoules;

    if (!returnedSurfaceBitIdentical || massBudgetDelta > 1.0e-12 || thermalBudgetDelta > 1.0e-12) {
        std::fprintf(
            stderr,
            "[verify-#72] FAILED: detourMatch=%s | massBudgetDelta=%.3e | thermalBudgetDelta=%.3e\n",
            returnedSurfaceBitIdentical ? "true" : "false",
            massBudgetDelta,
            thermalBudgetDelta
        );
        return false;
    }

    referenceEngine.shutdown();
    detourEngine.shutdown();
    return true;
}

} // namespace derivean::render::simulation
