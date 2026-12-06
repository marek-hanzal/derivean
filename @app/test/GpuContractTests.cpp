// Cohesive GPU contract verification suite covering issues #72, #73, and Slice 1 radiative cooling (569 lines).
#include "GpuContractTests.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

namespace {

std::size_t flatSurfaceIndex(std::uint32_t domainIndex, std::uint32_t eastIndex, std::uint32_t northIndex) noexcept {
    return static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain +
           static_cast<std::size_t>(northIndex) * engine::gpu::gpuSurfaceDomainDimension +
           static_cast<std::size_t>(eastIndex);
}

struct DomainIntegratedBudgets {
    std::array<double, engine::gpu::gpuSurfaceDomainCount> volumeCubicMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> enthalpyKelvinCubicMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> radiatedEnthalpyKelvinCubicMeters{};
};

DomainIntegratedBudgets integrateSurfaceBudgets(
    const std::vector<engine::gpu::GpuSurfaceCellState>& surfaceStates
) noexcept {
    DomainIntegratedBudgets budgets{};
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double cellArea = spacing * spacing;
        const std::size_t offset = static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
        double volumeSum = 0.0;
        double enthalpySum = 0.0;
        double radiatedSum = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < engine::gpu::gpuSurfaceCellsPerDomain; ++cellIndex) {
            const auto& cell = surfaceStates[offset + cellIndex];
            volumeSum += static_cast<double>(cell.fluidDepthMeters) * cellArea;
            enthalpySum += static_cast<double>(cell.depthTemperatureProduct) * cellArea;
            radiatedSum += static_cast<double>(cell.cumulativeRadiatedDepthTemperature) * cellArea;
        }
        budgets.volumeCubicMeters[domainIndex] = volumeSum;
        budgets.enthalpyKelvinCubicMeters[domainIndex] = enthalpySum;
        budgets.radiatedEnthalpyKelvinCubicMeters[domainIndex] = radiatedSum;
    }
    return budgets;
}

bool verifyLedgerMatchesIntegratedChange(
    const char* stageLabel,
    const DomainIntegratedBudgets& initialBudgets,
    const DomainIntegratedBudgets& currentBudgets,
    const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger
) {
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double actualDeltaVolume = currentBudgets.volumeCubicMeters[domainIndex] - initialBudgets.volumeCubicMeters[domainIndex];
        const double actualDeltaEnthalpy = currentBudgets.enthalpyKelvinCubicMeters[domainIndex] - initialBudgets.enthalpyKelvinCubicMeters[domainIndex];
        const double actualDeltaRadiated = currentBudgets.radiatedEnthalpyKelvinCubicMeters[domainIndex] - initialBudgets.radiatedEnthalpyKelvinCubicMeters[domainIndex];
        const double ledgerVolume = static_cast<double>(ledger[domainIndex].cumulativeBoundaryVolumeCubicMeters);
        const double ledgerEnthalpy = static_cast<double>(ledger[domainIndex].cumulativeBoundaryEnthalpyKelvinCubicMeters);
        const double ledgerShiftedRadiated = static_cast<double>(ledger[domainIndex].cumulativeShiftedRadiatedEnthalpyKelvinCubicMeters);

        // Exact radiative + boundary conservation identity:
        //   (H(t) - H(0)) + (R(t) - R(0) - Phi_shift_R) == Phi_boundary_H
        const double totalAccountedEnthalpyChange = actualDeltaEnthalpy + (actualDeltaRadiated - ledgerShiftedRadiated);
        const double relativeVolumeResidual =
            std::abs(actualDeltaVolume - ledgerVolume) / std::max(initialBudgets.volumeCubicMeters[domainIndex], 1.0);
        const double relativeEnthalpyResidual =
            std::abs(totalAccountedEnthalpyChange - ledgerEnthalpy) / std::max(initialBudgets.enthalpyKelvinCubicMeters[domainIndex], 1.0);
        if (relativeVolumeResidual > 1.0e-5 || relativeEnthalpyResidual > 1.0e-5) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (%s): domain %u volume residual=%.3e (actual=%.4f vs ledger=%.4f), enthalpy+rad residual=%.3e (accounted=%.2f vs ledger=%.2f)\n",
                stageLabel,
                domainIndex,
                relativeVolumeResidual,
                actualDeltaVolume,
                ledgerVolume,
                relativeEnthalpyResidual,
                totalAccountedEnthalpyChange,
                ledgerEnthalpy
            );
            return false;
        }
    }
    return true;
}

void stepEngineDesktopOrder(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) {
    simulationEngine.preparePendingSurfaceTransition(worldState);
    const double consumedSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, stepDeltaSeconds);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    simulationEngine.dispatchFrameSimulation(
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
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& gpuSimulationEngine
) {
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
                    0.0f,
                    0.0f,
                    83.0f,
                    0.0f,
                    0.0f,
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
                std::fprintf(stderr, "[test-gpu] FAILED (#73): non-deterministic coupling output across repeated runs!\n");
                return false;
            }
        }
    }

    const float haloRamp = 1.0f - (15.0f / 16.0f);
    const float blendFactor = haloRamp * haloRamp * 0.45f;
    const float expectedCoarseSampleDepth = 16.01f + 0.4375f * 0.01f;
    const float expectedTargetFineDepth = 4.0f + (expectedCoarseSampleDepth - 16.0f);
    const float expectedFineDepth = 3.0f + (expectedTargetFineDepth - 3.0f) * blendFactor;
    const float actualFineDepth = firstRunOutput[flatSurfaceIndex(0U, 15U, 256U)].fluidDepthMeters;

    const float initialCoarse226Depth = 16.02f;
    const float expectedTargetCoarseDepth = 16.0f + (5.5f - 4.0f);
    const float expectedCoarseDepth = initialCoarse226Depth + (expectedTargetCoarseDepth - initialCoarse226Depth) * 0.35f;
    const float actualCoarseDepth = firstRunOutput[flatSurfaceIndex(1U, 226U, 256U)].fluidDepthMeters;

    if (std::abs(actualFineDepth - expectedFineDepth) >= 1.0e-5f ||
        std::abs(actualCoarseDepth - expectedCoarseDepth) >= 1.0e-5f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#73): fine(15,256)=%.6f (expected %.6f), coarse(226,256)=%.6f (expected %.6f)\n",
            actualFineDepth,
            expectedFineDepth,
            actualCoarseDepth,
            expectedCoarseDepth
        );
        return false;
    }
    return true;
}

bool verifyLandingPersistenceAndWorldAccounting(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState referenceWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::SimulationWorldState detourWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::SurfaceVoxels);
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine referenceEngine;
    render::simulation::GpuSimulationEngine detourEngine;
    if (!referenceEngine.initialize(graphicsDevice, referenceWorld) ||
        !detourEngine.initialize(graphicsDevice, detourWorld)) {
        return false;
    }

    // Snapshot t = 0 initial integrated budgets for live accounting verification.
    std::vector<engine::gpu::GpuSurfaceCellState> initialSurfaceStates;
    if (!detourEngine.downloadActiveSurfaceStates(initialSurfaceStates)) {
        return false;
    }
    const DomainIntegratedBudgets initialBudgets = integrateSurfaceBudgets(initialSurfaceStates);

    const auto siteADirection = detourWorld.surfaceAnchor.anchorDirection;
    const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);

    // 1. Evolve 10 live 16 ms frames at Site A and verify live GPU boundary ledger across all 4 domains.
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }

    std::vector<engine::gpu::GpuSurfaceCellState> evolvedSiteA;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> evolvedLedger{};
    if (!detourEngine.downloadActiveSurfaceStates(evolvedSiteA) ||
        !detourEngine.downloadSurfaceBoundaryLedger(evolvedLedger)) {
        return false;
    }
    if (!verifyLedgerMatchesIntegratedChange("after-10-live-steps", initialBudgets, integrateSurfaceBudgets(evolvedSiteA), evolvedLedger)) {
        return false;
    }

    // 2. Verify same-site re-landing at committed instant preserves evolved state bit-identically.
    const double clockBeforeReland = detourWorld.elapsedSimulationSeconds;
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    detourEngine.preparePendingSurfaceTransition(detourWorld);
    std::vector<engine::gpu::GpuSurfaceCellState> afterSameSiteReland;
    if (!detourEngine.downloadActiveSurfaceStates(afterSameSiteReland)) {
        return false;
    }
    if (detourWorld.elapsedSimulationSeconds != clockBeforeReland ||
        std::memcmp(evolvedSiteA.data(), afterSameSiteReland.data(), evolvedSiteA.size() * sizeof(engine::gpu::GpuSurfaceCellState)) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): same-site re-landing altered live evolved surface state!\n");
        return false;
    }

    // 3. Verify variable-dt detour (10 alternating 10 ms / 22 ms frames + 16 ms return frame) in desktop order.
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteBDirection);
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        const double variableDeltaSeconds = (stepIndex % 2 == 0) ? 0.010 : 0.022;
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, variableDeltaSeconds);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, variableDeltaSeconds);
    }
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);

    std::vector<engine::gpu::GpuSurfaceCellState> referenceAfterVariableDetour;
    std::vector<engine::gpu::GpuSurfaceCellState> detourAfterVariableDetour;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> postDetourLedger{};
    if (!referenceEngine.downloadActiveSurfaceStates(referenceAfterVariableDetour) ||
        !detourEngine.downloadActiveSurfaceStates(detourAfterVariableDetour) ||
        !detourEngine.downloadSurfaceBoundaryLedger(postDetourLedger)) {
        return false;
    }
    if (std::memcmp(
            referenceAfterVariableDetour.data(),
            detourAfterVariableDetour.data(),
            referenceAfterVariableDetour.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): alternating 10ms/22ms detour + return diverged from reference!\n");
        return false;
    }
    if (!verifyLedgerMatchesIntegratedChange("after-variable-dt-detour", initialBudgets, integrateSurfaceBudgets(detourAfterVariableDetour), postDetourLedger)) {
        return false;
    }

    // 4. Verify long detour (> 5 s: 320 x 16 ms = 5.12 s away at antipode + return) remains bit-identical.
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteBDirection);
    {
        // Batch-advance both worlds 320 x 16 ms on GPU without per-frame waits for fast verification (~250 ms).
        detourEngine.preparePendingSurfaceTransition(detourWorld);
        for (int batchIndex = 0; batchIndex < 5; ++batchIndex) {
            SDL_GPUCommandBuffer* refBatch = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            SDL_GPUCommandBuffer* detBatch = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int stepInBatch = 0; stepInBatch < 64; ++stepInBatch) {
                const double refDelta = engine::world::consumeFrameSimulationDeltaSeconds(referenceWorld, 0.016);
                const double detDelta = engine::world::consumeFrameSimulationDeltaSeconds(detourWorld, 0.016);
                referenceEngine.dispatchFrameSimulation(refBatch, referenceWorld, refDelta, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -0.5f, -0.866f}, false);
                detourEngine.dispatchFrameSimulation(detBatch, detourWorld, detDelta, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -0.5f, -0.866f}, false);
            }
            SDL_SubmitGPUCommandBuffer(refBatch);
            SDL_SubmitGPUCommandBuffer(detBatch);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);

    std::vector<engine::gpu::GpuSurfaceCellState> referenceAfterLongDetour;
    std::vector<engine::gpu::GpuSurfaceCellState> detourAfterLongDetour;
    if (!referenceEngine.downloadActiveSurfaceStates(referenceAfterLongDetour) ||
        !detourEngine.downloadActiveSurfaceStates(detourAfterLongDetour) ||
        !referenceEngine.syncCurrentPlanetStateBlocking(referenceWorld) ||
        !detourEngine.syncCurrentPlanetStateBlocking(detourWorld)) {
        return false;
    }
    if (std::memcmp(
            referenceAfterLongDetour.data(),
            detourAfterLongDetour.data(),
            referenceAfterLongDetour.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): 320-step (5.12 s) long detour diverged from reference!\n");
        return false;
    }

    const double massBudgetDelta =
        std::abs(detourWorld.latestPlanetDiagnostics.totalFluidMassKilograms -
                 referenceWorld.latestPlanetDiagnostics.totalFluidMassKilograms) /
        referenceWorld.latestPlanetDiagnostics.totalFluidMassKilograms;
    const double thermalBudgetDelta =
        std::abs(detourWorld.latestPlanetDiagnostics.totalThermalEnergyJoules -
                 referenceWorld.latestPlanetDiagnostics.totalThermalEnergyJoules) /
        referenceWorld.latestPlanetDiagnostics.totalThermalEnergyJoules;
    if (massBudgetDelta > 1.0e-12 || thermalBudgetDelta > 1.0e-12) {
        std::fprintf(stderr, "[test-gpu] FAILED (#72): planet budgets diverged mass=%.3e thermal=%.3e\n", massBudgetDelta, thermalBudgetDelta);
        return false;
    }

    // 5. Verify nearby landing (~80 m east, paused + shift): Domain 0 (64 m span) MUST NOT wrap departing
    //    cells, MUST sample live Domain 1 at physical [+48 m .. +112 m], and Domain 1 overlap MUST be exact.
    std::vector<engine::gpu::GpuSurfaceCellState> preShiftStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> preShiftLedger{};
    if (!detourEngine.downloadActiveSurfaceStates(preShiftStates) ||
        !detourEngine.downloadSurfaceBoundaryLedger(preShiftLedger)) {
        return false;
    }
    const auto oldAnchor = detourWorld.surfaceAnchor;
    const double eastOffsetRadians = 80.0 / detourWorld.planetConfiguration.planetRadiusMeters;
    const auto nearbyEastDirection = derivean::simulation::math::normalizeVector(
        derivean::simulation::math::addVectors(
            oldAnchor.anchorDirection,
            derivean::simulation::math::scaleVector(oldAnchor.eastAxis, eastOffsetRadians)
        )
    );
    detourWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, nearbyEastDirection);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016); // Paused -> executes shift only (stepDelta=0)

    std::vector<engine::gpu::GpuSurfaceCellState> postShiftStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> postShiftLedger{};
    if (!detourEngine.downloadActiveSurfaceStates(postShiftStates) ||
        !detourEngine.downloadSurfaceBoundaryLedger(postShiftLedger)) {
        return false;
    }

    // Check Domain 1 physical overlap: destination east [0..431] == pre-shift east [80..511] bit-identically!
    for (std::uint32_t north = 0U; north < 512U; north += 16U) {
        for (std::uint32_t east = 0U; east < 432U; east += 16U) {
            const auto& shiftedCell = postShiftStates[flatSurfaceIndex(1U, east, north)];
            const auto& originalCell = preShiftStates[flatSurfaceIndex(1U, east + 80U, north)];
            if (shiftedCell.fluidDepthMeters != originalCell.fluidDepthMeters ||
                shiftedCell.temperatureKelvin != originalCell.temperatureKelvin) {
                std::fprintf(stderr, "[test-gpu] FAILED (#72): nearby 80 m shift corrupted Domain 1 overlap at (%u,%u)!\n", east, north);
                return false;
            }
        }
    }

    // Check Domain 0 center (256, 256) (~80 m east of old anchor): must match pre-shift Domain 1 at (256+80, 256),
    // NOT wrapped old Domain 0!
    const float shiftedFineCenterDepth = postShiftStates[flatSurfaceIndex(0U, 256U, 256U)].fluidDepthMeters;
    const float preShiftParentAt80mDepth = preShiftStates[flatSurfaceIndex(1U, 336U, 256U)].fluidDepthMeters;
    const float expectedFineDepthFromParent = 4.0f + (preShiftParentAt80mDepth - 16.0f);
    if (std::abs(shiftedFineCenterDepth - expectedFineDepthFromParent) > 0.05f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#72): nearby 80 m shift Domain 0 center %.4f m != parent-sampled %.4f m!\n",
            shiftedFineCenterDepth,
            expectedFineDepthFromParent
        );
        return false;
    }

    // Check accounting ledger stayed consistent across the 80 m kinematic shift as well!
    if (!verifyLedgerMatchesIntegratedChange("after-80m-nearby-shift", initialBudgets, integrateSurfaceBudgets(postShiftStates), postShiftLedger)) {
        return false;
    }

    referenceEngine.shutdown();
    detourEngine.shutdown();
    return true;
}

bool verifyRadiativeCoolingAndDeepTimeJump(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState referenceWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::SimulationWorldState detourWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::SurfaceVoxels);
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine referenceEngine;
    render::simulation::GpuSimulationEngine detourEngine;
    if (!referenceEngine.initialize(graphicsDevice, referenceWorld) ||
        !detourEngine.initialize(graphicsDevice, detourWorld)) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> initialSurfaceStates;
    if (!referenceEngine.downloadActiveSurfaceStates(initialSurfaceStates)) {
        return false;
    }
    const DomainIntegratedBudgets initialBudgets = integrateSurfaceBudgets(initialSurfaceStates);
    const double initialMeanTemperatureKelvin = referenceWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const auto siteADirection = detourWorld.surfaceAnchor.anchorDirection;
    const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);

    // 1. Run 5 live frames, detour to antipode, apply +100d (8.64e6 s) deep-time jump, run 5 live frames,
    //    then return to Site A and confirm exact bit-identical replay across the 100-day jump.
    for (int stepIndex = 0; stepIndex < 5; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }

    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteBDirection);

    constexpr double hundredDaysSeconds = 100.0 * 86400.0;
    referenceWorld.pendingRadiativeTimeJumpSeconds += hundredDaysSeconds;
    detourWorld.pendingRadiativeTimeJumpSeconds += hundredDaysSeconds;
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);

    for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }

    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);

    std::vector<engine::gpu::GpuSurfaceCellState> referenceSurfaceAfterJump;
    std::vector<engine::gpu::GpuSurfaceCellState> detourSurfaceAfterJump;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> referenceLedger{};
    if (!referenceEngine.downloadActiveSurfaceStates(referenceSurfaceAfterJump) ||
        !detourEngine.downloadActiveSurfaceStates(detourSurfaceAfterJump) ||
        !referenceEngine.downloadSurfaceBoundaryLedger(referenceLedger) ||
        !referenceEngine.syncCurrentPlanetStateBlocking(referenceWorld)) {
        return false;
    }

    if (std::memcmp(
            referenceSurfaceAfterJump.data(),
            detourSurfaceAfterJump.data(),
            referenceSurfaceAfterJump.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (Slice 1): detour replay across +100d deep-time jump diverged!\n");
        return false;
    }

    const auto& postJumpDiagnostics = referenceWorld.latestPlanetDiagnostics;
    const double temperatureDropKelvin = initialMeanTemperatureKelvin - postJumpDiagnostics.meanTemperatureKelvin;
    if (temperatureDropKelvin < 600.0 ||
        postJumpDiagnostics.totalRadiatedEnergyJoules <= 1.0e27 ||
        postJumpDiagnostics.instantaneousRadiatedPowerWatts <= 0.0 ||
        std::abs(postJumpDiagnostics.relativeMassDrift) > 1.0e-5 ||
        std::abs(postJumpDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (Slice 1 planet +100d): drop=%.2f K, E_rad=%.3e J, P=%.3e W, massDrift=%+.3e, budgetDrift=%+.3e\n",
            temperatureDropKelvin,
            postJumpDiagnostics.totalRadiatedEnergyJoules,
            postJumpDiagnostics.instantaneousRadiatedPowerWatts,
            postJumpDiagnostics.relativeMassDrift,
            postJumpDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    const DomainIntegratedBudgets postJumpSurfaceBudgets = integrateSurfaceBudgets(referenceSurfaceAfterJump);
    if (!verifyLedgerMatchesIntegratedChange("slice1-after-100d-jump", initialBudgets, postJumpSurfaceBudgets, referenceLedger)) {
        return false;
    }

    // Verify all 4 surface domains cooled coherently with the underlying planet ocean (~1509 K after +100d).
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double domainMeanTemp =
            postJumpSurfaceBudgets.enthalpyKelvinCubicMeters[domainIndex] /
            std::max(postJumpSurfaceBudgets.volumeCubicMeters[domainIndex], 1.0);
        if (domainMeanTemp >= 1700.0 || domainMeanTemp <= 1200.0 ||
            postJumpSurfaceBudgets.radiatedEnthalpyKelvinCubicMeters[domainIndex] <= 0.0) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (Slice 1 surface +100d): domain %u meanT=%.2f K, radiated=%.3e\n",
                domainIndex,
                domainMeanTemp,
                postJumpSurfaceBudgets.radiatedEnthalpyKelvinCubicMeters[domainIndex]
            );
            return false;
        }
    }

    // 2. Apply an additional +1y jump and confirm deeper cooling (< 1150 K) with strict conservation.
    referenceWorld.pendingRadiativeTimeJumpSeconds += 365.25 * 86400.0;
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    if (!referenceEngine.syncCurrentPlanetStateBlocking(referenceWorld)) {
        return false;
    }
    if (referenceWorld.latestPlanetDiagnostics.meanTemperatureKelvin >= 1150.0 ||
        std::abs(referenceWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (Slice 1 planet +1y): meanT=%.2f K, budgetDrift=%+.3e\n",
            referenceWorld.latestPlanetDiagnostics.meanTemperatureKelvin,
            referenceWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    referenceEngine.shutdown();
    detourEngine.shutdown();
    return true;
}

} // namespace derivean::application::test
