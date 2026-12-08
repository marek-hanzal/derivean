#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "simulation/fn/ReadSurfaceDomainLedger.hpp"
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

inline double readSurfaceGeothermalDepthEnthalpy(const engine::gpu::GpuSurfaceCellState& cell) noexcept {
    return static_cast<double>(cell.cumulativeGeothermalDepthEnthalpyHigh) + cell.cumulativeGeothermalDepthEnthalpyLow;
}

struct DomainIntegratedBudgets {
    std::array<double, engine::gpu::gpuSurfaceDomainCount> volumeCubicMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> enthalpyKelvinCubicMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> radiatedEnthalpyKelvinCubicMeters{};
    std::array<double, engine::gpu::gpuSurfaceDomainCount> geothermalEnthalpyKelvinCubicMeters{};
};

struct CompositePhysicalBudget {
    double volumeCubicMeters = 0.0;
    double enthalpyKelvinCubicMeters = 0.0;
    double radiatedEnthalpyKelvinCubicMeters = 0.0;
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
        double geothermalSum = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < engine::gpu::gpuSurfaceCellsPerDomain; ++cellIndex) {
            const auto& cell = surfaceStates[offset + cellIndex];
            volumeSum += static_cast<double>(cell.fluidDepthMeters) * cellArea;
            enthalpySum += (static_cast<double>(cell.depthTemperatureProduct) +
                            static_cast<double>(cell.depthTemperatureProductLow)) * cellArea;
            radiatedSum += (static_cast<double>(cell.cumulativeRadiatedDepthTemperature) +
                            static_cast<double>(cell.cumulativeRadiatedDepthTemperatureLow)) * cellArea;
            geothermalSum += readSurfaceGeothermalDepthEnthalpy(cell) * cellArea;
        }
        budgets.volumeCubicMeters[domainIndex] = volumeSum;
        budgets.enthalpyKelvinCubicMeters[domainIndex] = enthalpySum;
        budgets.radiatedEnthalpyKelvinCubicMeters[domainIndex] = radiatedSum;
        budgets.geothermalEnthalpyKelvinCubicMeters[domainIndex] = geothermalSum;
    }
    return budgets;
}

inline CompositePhysicalBudget integrateCompositeNonOverlappingBudget(
    const std::vector<engine::gpu::GpuSurfaceCellState>& surfaceStates,
    const glm::vec4& domainRemainderEastMeters = glm::vec4{0.0f, 0.0f, 0.0f, 0.0f},
    const glm::vec4& domainRemainderNorthMeters = glm::vec4{0.0f, 0.0f, 0.0f, 0.0f}
) noexcept {
    CompositePhysicalBudget budget{};
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double cellArea = spacing * spacing;
        const double coarseRemEast = static_cast<double>(domainRemainderEastMeters[static_cast<int>(domainIndex)]);
        const double coarseRemNorth = static_cast<double>(domainRemainderNorthMeters[static_cast<int>(domainIndex)]);

        double fineMinEast = 0.0, fineMaxEast = 0.0, fineMinNorth = 0.0, fineMaxNorth = 0.0;
        if (domainIndex > 0U) {
            const double fineSpacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex - 1U]);
            const double fineHalfSpan = 256.0 * fineSpacing;
            const double fineRemEast = static_cast<double>(domainRemainderEastMeters[static_cast<int>(domainIndex - 1U)]);
            const double fineRemNorth = static_cast<double>(domainRemainderNorthMeters[static_cast<int>(domainIndex - 1U)]);
            fineMinEast = -fineHalfSpan - fineRemEast;
            fineMaxEast = fineHalfSpan - fineRemEast;
            fineMinNorth = -fineHalfSpan - fineRemNorth;
            fineMaxNorth = fineHalfSpan - fineRemNorth;
        }

        for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
            const double cellMinNorth = (static_cast<double>(north) - 256.0) * spacing - coarseRemNorth;
            const double cellMaxNorth = cellMinNorth + spacing;
            const double overlapNorth = (domainIndex > 0U)
                ? std::max(0.0, std::min(cellMaxNorth, fineMaxNorth) - std::max(cellMinNorth, fineMinNorth))
                : 0.0;

            for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                double exposedAreaSquareMeters = cellArea;
                if (overlapNorth > 0.0) {
                    const double cellMinEast = (static_cast<double>(east) - 256.0) * spacing - coarseRemEast;
                    const double cellMaxEast = cellMinEast + spacing;
                    const double overlapEast =
                        std::max(0.0, std::min(cellMaxEast, fineMaxEast) - std::max(cellMinEast, fineMinEast));
                    exposedAreaSquareMeters = std::max(0.0, cellArea - overlapEast * overlapNorth);
                }
                if (exposedAreaSquareMeters <= 0.0) {
                    continue;
                }
                const auto& cell = surfaceStates[flatSurfaceIndex(domainIndex, east, north)];
                budget.volumeCubicMeters += static_cast<double>(cell.fluidDepthMeters) * exposedAreaSquareMeters;
                budget.enthalpyKelvinCubicMeters +=
                    (static_cast<double>(cell.depthTemperatureProduct) +
                     static_cast<double>(cell.depthTemperatureProductLow)) * exposedAreaSquareMeters;
                budget.radiatedEnthalpyKelvinCubicMeters +=
                    (static_cast<double>(cell.cumulativeRadiatedDepthTemperature) +
                     static_cast<double>(cell.cumulativeRadiatedDepthTemperatureLow)) * exposedAreaSquareMeters;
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
        const double actualDeltaGeothermal = currentBudgets.geothermalEnthalpyKelvinCubicMeters[domainIndex] -
            initialBudgets.geothermalEnthalpyKelvinCubicMeters[domainIndex];
        const double ledgerVolume = readSurfaceBoundaryVolumeCubicMeters(ledger[domainIndex]);
        const double ledgerEnthalpy = readSurfaceBoundaryEnthalpyKelvinCubicMeters(ledger[domainIndex]);
        const double ledgerShiftedRadiated = readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(ledger[domainIndex]);

        const double ledgerShiftedGeothermal = readSurfaceShiftedGeothermalEnthalpyKelvinCubicMeters(ledger[domainIndex]);

        const double totalAccountedEnthalpyChange = actualDeltaEnthalpy +
            (actualDeltaRadiated - ledgerShiftedRadiated) - (actualDeltaGeothermal - ledgerShiftedGeothermal);
        const double relativeVolumeResidual =
            std::abs(actualDeltaVolume - ledgerVolume) / std::max(initialBudgets.volumeCubicMeters[domainIndex], 1.0);
        const double relativeEnthalpyResidual =
            std::abs(totalAccountedEnthalpyChange - ledgerEnthalpy) / std::max(initialBudgets.enthalpyKelvinCubicMeters[domainIndex], 1.0);
        if (relativeVolumeResidual > 1.0e-5 || relativeEnthalpyResidual > 1.0e-5) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (%s): domain %u volume residual=%.3e (actual=%.4f vs ledger=%.4f), thermal balance residual=%.3e (accounted=%.2f vs ledger=%.2f)\n",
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
    simulationEngine.pollCompletedReadbacks(worldState, false);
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
    }
    simulationEngine.trackSubmittedFence(fence, false);
}

} // namespace derivean::application::test
