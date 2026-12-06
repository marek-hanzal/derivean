#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

inline std::size_t flatSurfaceIndex(std::uint32_t domainIndex, std::uint32_t eastIndex, std::uint32_t northIndex) noexcept {
    return static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain +
           static_cast<std::size_t>(northIndex) * engine::gpu::gpuSurfaceDomainDimension +
           static_cast<std::size_t>(eastIndex);
}

struct DomainIntegratedBudgets {
    std::array<double, engine::gpu::gpuSurfaceDomainCount> volumeCubicMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> enthalpyKelvinCubicMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> radiatedEnthalpyKelvinCubicMeters{};
};

struct CompositePhysicalBudget {
    double volumeCubicMeters = 0.0;
    double enthalpyKelvinCubicMeters = 0.0;
};

inline DomainIntegratedBudgets integrateSurfaceBudgets(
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

inline CompositePhysicalBudget integrateCompositeNonOverlappingBudget(
    const std::vector<engine::gpu::GpuSurfaceCellState>& surfaceStates
) noexcept {
    CompositePhysicalBudget budget{};
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double cellArea = spacing * spacing;
        for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
            for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                if (domainIndex > 0U && east >= 224U && east < 288U && north >= 224U && north < 288U) {
                    continue;
                }
                const auto& cell = surfaceStates[flatSurfaceIndex(domainIndex, east, north)];
                budget.volumeCubicMeters += static_cast<double>(cell.fluidDepthMeters) * cellArea;
                budget.enthalpyKelvinCubicMeters += static_cast<double>(cell.depthTemperatureProduct) * cellArea;
            }
        }
    }
    return budget;
}

inline bool verifyLedgerMatchesIntegratedChange(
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

inline void stepEngineDesktopOrder(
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

} // namespace derivean::application::test
