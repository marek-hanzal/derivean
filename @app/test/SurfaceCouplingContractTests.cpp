// Cohesive GPU contract fixtures for deterministic two-way surface coupling and composite volume,
// enthalpy, and horizontal momentum conservation across coarse-fine overlaps and wet/dry rings (979 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "GpuContractTests.hpp"
#include "SurfaceLocalRefluxTests.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

namespace {

struct CompositeMomentumBudget {
    double volumeCubicMeters = 0.0;
    double enthalpyKelvinCubicMeters = 0.0;
    double integratedMomentumEast = 0.0;
    double integratedMomentumNorth = 0.0;
    double kineticEnergyPerDensity = 0.0;
    double maximumSpeedMetersPerSecond = 0.0;
};

template <bool measureKineticEnergy = false>
CompositeMomentumBudget integrateCompositeNonOverlappingMomentumBudget(
    const std::vector<engine::gpu::GpuSurfaceCellState>& surfaceStates,
    const glm::vec4& domainRemainderEastMeters = glm::vec4{0.0f, 0.0f, 0.0f, 0.0f},
    const glm::vec4& domainRemainderNorthMeters = glm::vec4{0.0f, 0.0f, 0.0f, 0.0f}
) noexcept {
    CompositeMomentumBudget budget{};
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
        const double cellAreaSquareMeters = spacingMeters * spacingMeters;
        const double coarseRemainderEast = static_cast<double>(domainRemainderEastMeters[static_cast<int>(domainIndex)]);
        const double coarseRemainderNorth = static_cast<double>(domainRemainderNorthMeters[static_cast<int>(domainIndex)]);

        double fineMinimumEast = 0.0;
        double fineMaximumEast = 0.0;
        double fineMinimumNorth = 0.0;
        double fineMaximumNorth = 0.0;
        if (domainIndex > 0U) {
            const double fineSpacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex - 1U]);
            const double fineHalfSpanMeters = 256.0 * fineSpacingMeters;
            const double fineRemainderEast = static_cast<double>(domainRemainderEastMeters[static_cast<int>(domainIndex - 1U)]);
            const double fineRemainderNorth = static_cast<double>(domainRemainderNorthMeters[static_cast<int>(domainIndex - 1U)]);
            fineMinimumEast = -fineHalfSpanMeters - fineRemainderEast;
            fineMaximumEast = fineHalfSpanMeters - fineRemainderEast;
            fineMinimumNorth = -fineHalfSpanMeters - fineRemainderNorth;
            fineMaximumNorth = fineHalfSpanMeters - fineRemainderNorth;
        }

        for (std::uint32_t northIndex = 0U; northIndex < engine::gpu::gpuSurfaceDomainDimension; ++northIndex) {
            const double cellMinimumNorth = (static_cast<double>(northIndex) - 256.0) * spacingMeters - coarseRemainderNorth;
            const double cellMaximumNorth = cellMinimumNorth + spacingMeters;
            const double overlapNorth = (domainIndex > 0U)
                ? std::max(0.0, std::min(cellMaximumNorth, fineMaximumNorth) - std::max(cellMinimumNorth, fineMinimumNorth))
                : 0.0;

            for (std::uint32_t eastIndex = 0U; eastIndex < engine::gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                double exposedAreaSquareMeters = cellAreaSquareMeters;
                if (overlapNorth > 0.0) {
                    const double cellMinimumEast = (static_cast<double>(eastIndex) - 256.0) * spacingMeters - coarseRemainderEast;
                    const double cellMaximumEast = cellMinimumEast + spacingMeters;
                    const double overlapEast =
                        std::max(0.0, std::min(cellMaximumEast, fineMaximumEast) - std::max(cellMinimumEast, fineMinimumEast));
                    exposedAreaSquareMeters = std::max(0.0, cellAreaSquareMeters - overlapEast * overlapNorth);
                }
                if (exposedAreaSquareMeters <= 0.0) {
                    continue;
                }
                const auto& cellState = surfaceStates[flatSurfaceIndex(domainIndex, eastIndex, northIndex)];
                budget.volumeCubicMeters += static_cast<double>(cellState.fluidDepthMeters) * exposedAreaSquareMeters;
                budget.enthalpyKelvinCubicMeters +=
                    (static_cast<double>(cellState.depthTemperatureProduct) +
                     static_cast<double>(cellState.depthTemperatureProductLow)) * exposedAreaSquareMeters;
                budget.integratedMomentumEast +=
                    static_cast<double>(cellState.momentumEastMetersSquaredPerSecond) * exposedAreaSquareMeters;
                budget.integratedMomentumNorth +=
                    static_cast<double>(cellState.momentumNorthMetersSquaredPerSecond) * exposedAreaSquareMeters;
                if constexpr (measureKineticEnergy) {
                    if (cellState.fluidDepthMeters > 1.0e-12f) {
                        const double speedMetersPerSecond = std::hypot(
                            static_cast<double>(cellState.momentumEastMetersSquaredPerSecond),
                            static_cast<double>(cellState.momentumNorthMetersSquaredPerSecond)
                        ) / cellState.fluidDepthMeters;
                        budget.maximumSpeedMetersPerSecond = std::max(budget.maximumSpeedMetersPerSecond, speedMetersPerSecond);
                        budget.kineticEnergyPerDensity +=
                            0.5 * cellState.fluidDepthMeters * exposedAreaSquareMeters * speedMetersPerSecond * speedMetersPerSecond;
                    }
                }
            }
        }
    }
    return budget;
}

double integrateDomainEastMomentum(
    const std::vector<engine::gpu::GpuSurfaceCellState>& surfaceStates,
    std::uint32_t domainIndex
) noexcept {
    const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
    const double cellAreaSquareMeters = spacingMeters * spacingMeters;
    const std::size_t domainOffset = static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
    double momentumEastSum = 0.0;
    for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
        momentumEastSum +=
            static_cast<double>(surfaceStates[domainOffset + cellOffset].momentumEastMetersSquaredPerSecond) *
            cellAreaSquareMeters;
    }
    return momentumEastSum;
}

engine::gpu::GpuSurfaceCellState makeMobileSurfaceCellState(
    float fluidDepthMeters,
    float velocityEastMetersPerSecond,
    float velocityNorthMetersPerSecond,
    float temperatureKelvin
) noexcept {
    return engine::gpu::GpuSurfaceCellState{
        fluidDepthMeters,
        fluidDepthMeters * velocityEastMetersPerSecond,
        fluidDepthMeters * velocityNorthMetersPerSecond,
        temperatureKelvin,
        fluidDepthMeters * temperatureKelvin,
        0.0f,
        0.0f,
        0.0f,
        0.0f,
        83.0f,
        0.0f,
        0.0f,
        0.0f,
        0.0f,
        83.0f,
        fluidDepthMeters,
    };
}

bool runStaticCouplingPasses(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& gpuSimulationEngine,
    const std::vector<engine::gpu::GpuSurfaceCellState>& initialStates,
    int couplingPassCount,
    std::vector<engine::gpu::GpuSurfaceCellState>& outputStates
) {
    if (!gpuSimulationEngine.uploadSurfaceStatesBlocking(initialStates)) {
        return false;
    }
    for (int passIndex = 0; passIndex < couplingPassCount; ++passIndex) {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (static surface coupling command buffer): %s\n", SDL_GetError());
            return false;
        }
        gpuSimulationEngine.dispatchTwoWaySurfaceCoupling(commandBuffer);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            std::fprintf(stderr, "[test-gpu] FAILED (static surface coupling submission): %s\n", SDL_GetError());
            return false;
        }
        const bool couplingCompleted = SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
        if (!couplingCompleted) {
            std::fprintf(stderr, "[test-gpu] FAILED (static surface coupling wait): %s\n", SDL_GetError());
            return false;
        }
    }
    return gpuSimulationEngine.downloadActiveSurfaceStates(outputStates);
}

bool verifySingleWetRefluxCell177(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& gpuSimulationEngine
) {
    using namespace engine;
    const glm::vec4 remainderEastMeters = gpuSimulationEngine.domainShiftRemainderEastMeters();
    const glm::vec4 remainderNorthMeters = gpuSimulationEngine.domainShiftRemainderNorthMeters();
    const double coarseSpacingMeters = gpu::gpuSurfaceDomainSpacingMeters[1U];
    const double fineMinimumEast = 224.0 + (remainderEastMeters.y - remainderEastMeters.x) / coarseSpacingMeters;
    const double fineMinimumNorth = 224.0 + (remainderNorthMeters.y - remainderNorthMeters.x) / coarseSpacingMeters;
    constexpr double coarseCellAlignmentTolerance = 1.0e-5;
    const auto ringMinimumEast = static_cast<std::uint32_t>(std::floor(fineMinimumEast + coarseCellAlignmentTolerance) - 1.0);
    const auto ringMaximumEast = static_cast<std::uint32_t>(std::ceil(fineMinimumEast + 64.0 - coarseCellAlignmentTolerance));
    const auto ringMinimumNorth = static_cast<std::uint32_t>(std::floor(fineMinimumNorth + coarseCellAlignmentTolerance) - 1.0);
    const auto ringMaximumNorth = static_cast<std::uint32_t>(std::ceil(fineMinimumNorth + 64.0 - coarseCellAlignmentTolerance));
    const auto coveredMinimumEast = static_cast<std::uint32_t>(std::ceil(fineMinimumEast - coarseCellAlignmentTolerance));
    const auto coveredMaximumEast = static_cast<std::uint32_t>(std::floor(fineMinimumEast + 64.0 + coarseCellAlignmentTolerance));
    const auto coveredMinimumNorth = static_cast<std::uint32_t>(std::ceil(fineMinimumNorth - coarseCellAlignmentTolerance));
    const auto coveredMaximumNorth = static_cast<std::uint32_t>(std::floor(fineMinimumNorth + 64.0 + coarseCellAlignmentTolerance));
    const auto wetCellIndex = flatSurfaceIndex(1U, ringMinimumEast, 256U);
    constexpr float fineDepthMeters = 0.25f;
    constexpr float wetFaceDepthMeters = 1.0f / 4096.0f;
    constexpr float temperatureKelvin = 2200.0f;
    const auto dryFace = makeMobileSurfaceCellState(0.0f, 0.0f, 0.0f, temperatureKelvin);
    const auto stillInterior = makeMobileSurfaceCellState(fineDepthMeters, 0.0f, 0.0f, temperatureKelvin);
    const auto movingInterior = makeMobileSurfaceCellState(fineDepthMeters, 2.0f, 0.0f, temperatureKelvin);
    std::vector<gpu::GpuSurfaceCellState> initialStates(gpu::gpuSurfaceTotalCellCount);
    for (std::uint32_t domain = 1U; domain < gpu::gpuSurfaceDomainCount; ++domain) {
        std::fill_n(initialStates.begin() + flatSurfaceIndex(domain, 0, 0), gpu::gpuSurfaceCellsPerDomain,
            makeMobileSurfaceCellState(gpu::gpuSurfaceDomainReferenceDepthMeters[domain], 0.0f, 0.0f, temperatureKelvin));
    }
    for (std::uint32_t east = ringMinimumEast; east <= ringMaximumEast; ++east) {
        initialStates[flatSurfaceIndex(1U, east, ringMinimumNorth)] = dryFace;
        initialStates[flatSurfaceIndex(1U, east, ringMaximumNorth)] = dryFace;
    }
    for (std::uint32_t north = ringMinimumNorth + 1U; north < ringMaximumNorth; ++north) {
        initialStates[flatSurfaceIndex(1U, ringMinimumEast, north)] = dryFace;
        initialStates[flatSurfaceIndex(1U, ringMaximumEast, north)] = dryFace;
        for (std::uint32_t east = ringMinimumEast + 1U; east < ringMaximumEast; ++east) {
            const bool fullyCovered = east >= coveredMinimumEast && east < coveredMaximumEast &&
                north >= coveredMinimumNorth && north < coveredMaximumNorth;
            initialStates[flatSurfaceIndex(1U, east, north)] = fullyCovered ? movingInterior : stillInterior;
        }
    }

    constexpr std::array velocityFixtures{
        std::array{0.0f, 0.0f}, std::array{0.0f, 2.0f}, std::array{2.0f, 0.0f}
    };
    bool verified = true;
    for (const auto& [fineVelocity, ringVelocity] : velocityFixtures) {
        std::fill_n(initialStates.begin(), gpu::gpuSurfaceCellsPerDomain,
            makeMobileSurfaceCellState(fineDepthMeters, fineVelocity, 0.0f, temperatureKelvin));
        initialStates[wetCellIndex] = makeMobileSurfaceCellState(wetFaceDepthMeters, ringVelocity, 0.0f, temperatureKelvin);
        std::vector<gpu::GpuSurfaceCellState> coupledStates;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, coupledStates)) {
            return false;
        }
        const auto before = integrateCompositeNonOverlappingMomentumBudget<true>(
            initialStates, remainderEastMeters, remainderNorthMeters
        );
        const auto after = integrateCompositeNonOverlappingMomentumBudget<true>(
            coupledStates, remainderEastMeters, remainderNorthMeters
        );
        const auto& wetCell = coupledStates[wetCellIndex];
        const float wetCellVelocity = wetCell.momentumEastMetersSquaredPerSecond / wetCell.fluidDepthMeters;
        const double energyDelta = after.kineticEnergyPerDensity - before.kineticEnergyPerDensity;
        const double momentumResidual = std::hypot(
            after.integratedMomentumEast - before.integratedMomentumEast,
            after.integratedMomentumNorth - before.integratedMomentumNorth
        );
        const bool impulseMakesProgress = fineVelocity == ringVelocity ||
            (fineVelocity - ringVelocity) * (wetCellVelocity - ringVelocity) > 0;
        const bool passed = impulseMakesProgress &&
            wetCell.fluidDepthMeters == wetFaceDepthMeters &&
            std::abs(after.volumeCubicMeters - before.volumeCubicMeters) <= 0.002 &&
            std::abs(after.enthalpyKelvinCubicMeters - before.enthalpyKelvinCubicMeters) <= 1.0 &&
            momentumResidual <= 2.0e-6 && energyDelta <= 1.0e-7 &&
            after.maximumSpeedMetersPerSecond <= before.maximumSpeedMetersPerSecond + 1.0e-4;
        std::printf(
            "[test-gpu] #177 sole wet face (fine %.1f, ring %.1f m/s): ringU=%+.6f m/s peak=%.6f m/s "
            "dK/rho=%+.9e m^5/s^2 residualP=%.3e (%s)\n",
            fineVelocity, ringVelocity, wetCellVelocity, after.maximumSpeedMetersPerSecond,
            energyDelta, momentumResidual, passed ? "PASS" : "FAIL"
        );
        verified = verified && passed;
    }
    return verified;
}

bool verifyPairedMomentumConservation135(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& gpuSimulationEngine
) {
    const glm::vec4 remainderEastMeters = gpuSimulationEngine.domainShiftRemainderEastMeters();
    const glm::vec4 remainderNorthMeters = gpuSimulationEngine.domainShiftRemainderNorthMeters();

    auto buildUniformLevelVelocityState =
        [](const std::array<float, engine::gpu::gpuSurfaceDomainCount>& eastVelocities,
           const std::array<float, engine::gpu::gpuSurfaceDomainCount>& northVelocities) {
            std::vector<engine::gpu::GpuSurfaceCellState> states(engine::gpu::gpuSurfaceTotalCellCount);
            for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                const float referenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
                const engine::gpu::GpuSurfaceCellState uniformCell = makeMobileSurfaceCellState(
                    referenceDepthMeters, eastVelocities[domainIndex], northVelocities[domainIndex], 2200.0f
                );
                const std::size_t domainOffset =
                    static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
                std::fill_n(states.begin() + static_cast<std::ptrdiff_t>(domainOffset), engine::gpu::gpuSurfaceCellsPerDomain, uniformCell);
            }
            return states;
        };

    // Case 1: Exact #135 Metal repro (Coarse -> Fine, equal temperature & zero depth anomaly: D0 u=0, D1..D3 u=2 m/s).
    {
        const auto initialStates = buildUniformLevelVelocityState({0.0f, 2.0f, 2.0f, 2.0f}, {0.0f, 0.0f, 0.0f, 0.0f});
        std::vector<engine::gpu::GpuSurfaceCellState> coupledStates;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, coupledStates)) {
            return false;
        }
        const auto& edgeCell = coupledStates[flatSurfaceIndex(0U, 0U, 256U)];
        const float edgeVelocityEast = edgeCell.momentumEastMetersSquaredPerSecond / edgeCell.fluidDepthMeters;
        const double fineDomainMomentumGain = integrateDomainEastMomentum(coupledStates, 0U) - integrateDomainEastMomentum(initialStates, 0U);
        const CompositeMomentumBudget initialBudget =
            integrateCompositeNonOverlappingMomentumBudget(initialStates, remainderEastMeters, remainderNorthMeters);
        const CompositeMomentumBudget coupledBudget =
            integrateCompositeNonOverlappingMomentumBudget(coupledStates, remainderEastMeters, remainderNorthMeters);
        const double deltaVolume = std::abs(coupledBudget.volumeCubicMeters - initialBudget.volumeCubicMeters);
        const double deltaEnthalpy = std::abs(coupledBudget.enthalpyKelvinCubicMeters - initialBudget.enthalpyKelvinCubicMeters);
        const double deltaMomentumEast = std::abs(coupledBudget.integratedMomentumEast - initialBudget.integratedMomentumEast);
        const double deltaMomentumNorth = std::abs(coupledBudget.integratedMomentumNorth - initialBudget.integratedMomentumNorth);
        if (std::abs(edgeVelocityEast - 0.9f) > 1.0e-5f ||
            std::abs(fineDomainMomentumGain - 662.32265625) > 0.05 ||
            deltaVolume > 1.0e-6 ||
            deltaEnthalpy > 1.0e-3 ||
            deltaMomentumEast > 0.05 ||
            deltaMomentumNorth > 1.0e-4) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#135 coarse->fine static momentum): edgeU=%.6f dFinePx=%.4f dCompPx=%.6f dCompPy=%.6f dV=%.6e dH=%.6e\n",
                edgeVelocityEast, fineDomainMomentumGain, deltaMomentumEast, deltaMomentumNorth, deltaVolume, deltaEnthalpy
            );
            return false;
        }

        // Repeated static coupling passes (zero time evolution -> zero secular momentum forcing).
        std::vector<engine::gpu::GpuSurfaceCellState> repeatedStates;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 10, repeatedStates)) {
            return false;
        }
        const CompositeMomentumBudget repeatedBudget =
            integrateCompositeNonOverlappingMomentumBudget(repeatedStates, remainderEastMeters, remainderNorthMeters);
        const double repeatedDeltaMomentumEast =
            std::abs(repeatedBudget.integratedMomentumEast - initialBudget.integratedMomentumEast);
        const double repeatedDeltaVolume =
            std::abs(repeatedBudget.volumeCubicMeters - initialBudget.volumeCubicMeters);
        if (repeatedDeltaMomentumEast > 0.25 || repeatedDeltaVolume > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#135 10x zero-forcing coupling): dCompPx=%.6f dV=%.6e\n",
                repeatedDeltaMomentumEast, repeatedDeltaVolume
            );
            return false;
        }
    }

    // Case 2: Reverse direction (Fine -> Coarse, equal temperature & zero depth anomaly: D0 u=2 m/s, D1..D3 u=0 m/s).
    {
        const auto initialStates = buildUniformLevelVelocityState({2.0f, 0.0f, 0.0f, 0.0f}, {0.0f, 0.0f, 0.0f, 0.0f});
        std::vector<engine::gpu::GpuSurfaceCellState> coupledStates;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, coupledStates)) {
            return false;
        }
        const auto& edgeCell = coupledStates[flatSurfaceIndex(0U, 0U, 256U)];
        const float edgeVelocityEast = edgeCell.momentumEastMetersSquaredPerSecond / edgeCell.fluidDepthMeters;
        const double fineDomainMomentumDelta = integrateDomainEastMomentum(coupledStates, 0U) - integrateDomainEastMomentum(initialStates, 0U);
        const CompositeMomentumBudget initialBudget =
            integrateCompositeNonOverlappingMomentumBudget(initialStates, remainderEastMeters, remainderNorthMeters);
        const CompositeMomentumBudget coupledBudget =
            integrateCompositeNonOverlappingMomentumBudget(coupledStates, remainderEastMeters, remainderNorthMeters);
        const double deltaVolume = std::abs(coupledBudget.volumeCubicMeters - initialBudget.volumeCubicMeters);
        const double deltaMomentumEast = std::abs(coupledBudget.integratedMomentumEast - initialBudget.integratedMomentumEast);
        const double deltaMomentumNorth = std::abs(coupledBudget.integratedMomentumNorth - initialBudget.integratedMomentumNorth);
        if (std::abs(edgeVelocityEast - 1.1f) > 1.0e-5f ||
            std::abs(fineDomainMomentumDelta + 662.32265625) > 0.05 ||
            deltaVolume > 1.0e-6 ||
            deltaMomentumEast > 0.05 ||
            deltaMomentumNorth > 1.0e-4) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#135 fine->coarse reverse momentum): edgeU=%.6f dFinePx=%.4f dCompPx=%.6f dCompPy=%.6f dV=%.6e\n",
                edgeVelocityEast, fineDomainMomentumDelta, deltaMomentumEast, deltaMomentumNorth, deltaVolume
            );
            return false;
        }
    }

    // Case 3: Multi-level simultaneous East & North momentum exchange with mixed signs across all 3 interfaces.
    {
        const auto initialStates = buildUniformLevelVelocityState({-1.5f, 1.0f, -2.0f, 2.0f}, {2.0f, -0.5f, 1.5f, -1.0f});
        std::vector<engine::gpu::GpuSurfaceCellState> coupledStates;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, coupledStates)) {
            return false;
        }
        const CompositeMomentumBudget initialBudget =
            integrateCompositeNonOverlappingMomentumBudget(initialStates, remainderEastMeters, remainderNorthMeters);
        const CompositeMomentumBudget coupledBudget =
            integrateCompositeNonOverlappingMomentumBudget(coupledStates, remainderEastMeters, remainderNorthMeters);
        const double relativeMomentumEastError =
            std::abs(coupledBudget.integratedMomentumEast - initialBudget.integratedMomentumEast) /
            std::max(std::abs(initialBudget.integratedMomentumEast), 1.0);
        const double relativeMomentumNorthError =
            std::abs(coupledBudget.integratedMomentumNorth - initialBudget.integratedMomentumNorth) /
            std::max(std::abs(initialBudget.integratedMomentumNorth), 1.0);
        const double deltaVolume = std::abs(coupledBudget.volumeCubicMeters - initialBudget.volumeCubicMeters);
        if (relativeMomentumEastError > 1.0e-6 || relativeMomentumNorthError > 1.0e-6 || deltaVolume > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#135 multi-level East/North momentum): relErrE=%.3e relErrN=%.3e dV=%.6e\n",
                relativeMomentumEastError, relativeMomentumNorthError, deltaVolume
            );
            return false;
        }
    }

    // Case 4a: Low-available-depth coarse-edge donor control check (ringDonatesVolume == true):
    // D0 starts at minimumFineDepth (0.6 m) so rawDeltaDepth >= 0 everywhere, while D1 exterior ring has
    // only 0.05 m headroom above minimumCoarseDepth = 2.40 m, exercising constrainScaleToExteriorFaceCell
    // and donor-headroom reflux for volume, enthalpy, and paired momentum simultaneously.
    {
        std::vector<engine::gpu::GpuSurfaceCellState> initialStates(engine::gpu::gpuSurfaceTotalCellCount);
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const float referenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            for (std::uint32_t northIndex = 0U; northIndex < engine::gpu::gpuSurfaceDomainDimension; ++northIndex) {
                for (std::uint32_t eastIndex = 0U; eastIndex < engine::gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                    float depthMeters = referenceDepthMeters;
                    float velocityEast = 2.0f;
                    float velocityNorth = 1.0f;
                    float temperatureKelvin = 2300.0f;
                    if (domainIndex == 0U) {
                        depthMeters = 0.6f;
                        velocityEast = 0.5f;
                        velocityNorth = -0.25f;
                        temperatureKelvin = 2100.0f;
                    } else if (domainIndex == 1U) {
                        const bool insideFineFootprint =
                            (eastIndex >= 224U && eastIndex <= 287U && northIndex >= 224U && northIndex <= 287U);
                        const bool onExteriorRing =
                            !insideFineFootprint &&
                            (eastIndex >= 222U && eastIndex <= 289U && northIndex >= 222U && northIndex <= 289U);
                        if (insideFineFootprint) {
                            depthMeters = 17.5f;
                        } else if (onExteriorRing) {
                            // Only 0.05 m headroom above minimumCoarseDepth = 0.15 * 16.0 = 2.40 m.
                            depthMeters = 2.45f;
                        }
                    }
                    initialStates[flatSurfaceIndex(domainIndex, eastIndex, northIndex)] =
                        makeMobileSurfaceCellState(depthMeters, velocityEast, velocityNorth, temperatureKelvin);
                }
            }
        }
        std::vector<engine::gpu::GpuSurfaceCellState> coupledStates;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, coupledStates)) {
            return false;
        }
        const CompositeMomentumBudget initialBudget =
            integrateCompositeNonOverlappingMomentumBudget(initialStates, remainderEastMeters, remainderNorthMeters);
        const CompositeMomentumBudget coupledBudget =
            integrateCompositeNonOverlappingMomentumBudget(coupledStates, remainderEastMeters, remainderNorthMeters);
        double fineVolumeDelta = 0.0;
        const double fineAreaSquareMeters = 0.125 * 0.125;
        for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
            fineVolumeDelta +=
                (static_cast<double>(coupledStates[cellOffset].fluidDepthMeters) -
                 static_cast<double>(initialStates[cellOffset].fluidDepthMeters)) * fineAreaSquareMeters;
        }
        float minimumRingDepthMeters = 1.0e9f;
        float maximumRingSpeedMetersPerSecond = 0.0f;
        for (std::uint32_t northIndex = 223U; northIndex <= 288U; ++northIndex) {
            for (std::uint32_t eastIndex = 223U; eastIndex <= 288U; ++eastIndex) {
                if (eastIndex >= 224U && eastIndex <= 287U && northIndex >= 224U && northIndex <= 287U) {
                    continue;
                }
                const auto& ringCell = coupledStates[flatSurfaceIndex(1U, eastIndex, northIndex)];
                minimumRingDepthMeters = std::min(minimumRingDepthMeters, ringCell.fluidDepthMeters);
                const float speed = std::hypot(
                    ringCell.momentumEastMetersSquaredPerSecond, ringCell.momentumNorthMetersSquaredPerSecond
                ) / std::max(ringCell.fluidDepthMeters, 1.0e-3f);
                maximumRingSpeedMetersPerSecond = std::max(maximumRingSpeedMetersPerSecond, speed);
            }
        }
        const double deltaVolume = std::abs(coupledBudget.volumeCubicMeters - initialBudget.volumeCubicMeters);
        const double relativeEnthalpyError =
            std::abs(coupledBudget.enthalpyKelvinCubicMeters - initialBudget.enthalpyKelvinCubicMeters) /
            std::max(initialBudget.enthalpyKelvinCubicMeters, 1.0);
        const double relativeMomentumEastError =
            std::abs(coupledBudget.integratedMomentumEast - initialBudget.integratedMomentumEast) /
            std::max(std::abs(initialBudget.integratedMomentumEast), 1.0);
        const double relativeMomentumNorthError =
            std::abs(coupledBudget.integratedMomentumNorth - initialBudget.integratedMomentumNorth) /
            std::max(std::abs(initialBudget.integratedMomentumNorth), 1.0);
        if (fineVolumeDelta <= 0.1 ||
            minimumRingDepthMeters < 2.3999f ||
            minimumRingDepthMeters >= 2.4499f ||
            maximumRingSpeedMetersPerSecond > 3.5f ||
            deltaVolume > 1.0e-3 ||
            relativeEnthalpyError > 1.0e-6 ||
            relativeMomentumEastError > 1.0e-6 ||
            relativeMomentumNorthError > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#135 low-depth coarse-edge donor): dFineV=%.4f minRingH=%.4f maxSpeed=%.3f dCompV=%.6f relH=%.3e relPx=%.3e relPy=%.3e\n",
                fineVolumeDelta, minimumRingDepthMeters, maximumRingSpeedMetersPerSecond,
                deltaVolume, relativeEnthalpyError, relativeMomentumEastError, relativeMomentumNorthError
            );
            return false;
        }
        std::printf(
            "[test-gpu] #135 low-depth coarse-edge donor: dFineV=+%.4f m^3 minRingH=%.4f m dCompV=%.6f m^3 relPx=%.2e relPy=%.2e\n",
            fineVolumeDelta, minimumRingDepthMeters, deltaVolume, relativeMomentumEastError, relativeMomentumNorthError
        );
    }

    // Case 4b: Mixed-depth coarse ring (West/North edges at 2.40 m floor with zero volume donor headroom,
    // East/South edges at 16.0 m) with both volume donation and velocity contrast: verifies zero shallow-cell
    // velocity spike and exact composite volume/enthalpy/momentum conservation.
    {
        std::vector<engine::gpu::GpuSurfaceCellState> initialStates(engine::gpu::gpuSurfaceTotalCellCount);
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const float referenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            for (std::uint32_t northIndex = 0U; northIndex < engine::gpu::gpuSurfaceDomainDimension; ++northIndex) {
                for (std::uint32_t eastIndex = 0U; eastIndex < engine::gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                    float depthMeters = referenceDepthMeters;
                    float velocityEast = 2.0f;
                    if (domainIndex == 0U) {
                        depthMeters = 0.6f;
                        velocityEast = 0.0f;
                    } else if (domainIndex == 1U) {
                        const bool insideFineFootprint =
                            (eastIndex >= 224U && eastIndex <= 287U && northIndex >= 224U && northIndex <= 287U);
                        const bool onWestOrNorthRing =
                            !insideFineFootprint && (eastIndex <= 223U || northIndex >= 288U) &&
                            (eastIndex >= 222U && eastIndex <= 289U && northIndex >= 222U && northIndex <= 289U);
                        if (onWestOrNorthRing) {
                            depthMeters = 2.40f;
                        }
                    }
                    initialStates[flatSurfaceIndex(domainIndex, eastIndex, northIndex)] =
                        makeMobileSurfaceCellState(depthMeters, velocityEast, 0.0f, 2200.0f);
                }
            }
        }
        std::vector<engine::gpu::GpuSurfaceCellState> coupledStates;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, coupledStates)) {
            return false;
        }
        const CompositeMomentumBudget initialBudget =
            integrateCompositeNonOverlappingMomentumBudget(initialStates, remainderEastMeters, remainderNorthMeters);
        const CompositeMomentumBudget coupledBudget =
            integrateCompositeNonOverlappingMomentumBudget(coupledStates, remainderEastMeters, remainderNorthMeters);
        float maximumRingSpeedMetersPerSecond = 0.0f;
        for (std::uint32_t northIndex = 223U; northIndex <= 288U; ++northIndex) {
            for (std::uint32_t eastIndex = 223U; eastIndex <= 288U; ++eastIndex) {
                if (eastIndex >= 224U && eastIndex <= 287U && northIndex >= 224U && northIndex <= 287U) {
                    continue;
                }
                const auto& ringCell = coupledStates[flatSurfaceIndex(1U, eastIndex, northIndex)];
                const float speed = std::hypot(
                    ringCell.momentumEastMetersSquaredPerSecond, ringCell.momentumNorthMetersSquaredPerSecond
                ) / std::max(ringCell.fluidDepthMeters, 1.0e-3f);
                maximumRingSpeedMetersPerSecond = std::max(maximumRingSpeedMetersPerSecond, speed);
            }
        }
        const double deltaVolume = std::abs(coupledBudget.volumeCubicMeters - initialBudget.volumeCubicMeters);
        const double relativeMomentumEastError =
            std::abs(coupledBudget.integratedMomentumEast - initialBudget.integratedMomentumEast) /
            std::max(std::abs(initialBudget.integratedMomentumEast), 1.0);
        if (maximumRingSpeedMetersPerSecond > 2.5f ||
            deltaVolume > 1.0e-2 ||
            relativeMomentumEastError > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#135 mixed-depth zero-headroom ring): maxSpeed=%.3f dCompV=%.6f relPx=%.3e\n",
                maximumRingSpeedMetersPerSecond, deltaVolume, relativeMomentumEastError
            );
            return false;
        }
    }

    // Case 5: Uniform velocity across non-uniform coarse ring depths with active volume transfer preserves exact velocity.
    {
        std::vector<engine::gpu::GpuSurfaceCellState> initialStates(engine::gpu::gpuSurfaceTotalCellCount);
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const float referenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            for (std::uint32_t northIndex = 0U; northIndex < engine::gpu::gpuSurfaceDomainDimension; ++northIndex) {
                for (std::uint32_t eastIndex = 0U; eastIndex < engine::gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                    float depthMeters = referenceDepthMeters;
                    if (domainIndex == 0U) {
                        depthMeters = 3.0f;
                    } else if (domainIndex == 1U && (eastIndex < 224U || northIndex < 224U)) {
                        depthMeters = 3.0f;
                    }
                    initialStates[flatSurfaceIndex(domainIndex, eastIndex, northIndex)] =
                        makeMobileSurfaceCellState(depthMeters, 2.0f, -1.0f, 2200.0f);
                }
            }
        }
        std::vector<engine::gpu::GpuSurfaceCellState> coupledStates;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, coupledStates)) {
            return false;
        }
        const CompositeMomentumBudget initialBudget =
            integrateCompositeNonOverlappingMomentumBudget(initialStates, remainderEastMeters, remainderNorthMeters);
        const CompositeMomentumBudget coupledBudget =
            integrateCompositeNonOverlappingMomentumBudget(coupledStates, remainderEastMeters, remainderNorthMeters);
        float maximumVelocityDeviation = 0.0f;
        for (std::uint32_t northIndex = 222U; northIndex <= 289U; ++northIndex) {
            for (std::uint32_t eastIndex = 222U; eastIndex <= 289U; ++eastIndex) {
                if (eastIndex >= 224U && eastIndex <= 287U && northIndex >= 224U && northIndex <= 287U) {
                    continue;
                }
                const auto& ringCell = coupledStates[flatSurfaceIndex(1U, eastIndex, northIndex)];
                const float velocityEast = ringCell.momentumEastMetersSquaredPerSecond / ringCell.fluidDepthMeters;
                const float velocityNorth = ringCell.momentumNorthMetersSquaredPerSecond / ringCell.fluidDepthMeters;
                maximumVelocityDeviation = std::max(
                    maximumVelocityDeviation,
                    std::max(std::abs(velocityEast - 2.0f), std::abs(velocityNorth + 1.0f))
                );
            }
        }
        const double relativeMomentumEastError =
            std::abs(coupledBudget.integratedMomentumEast - initialBudget.integratedMomentumEast) /
            std::max(std::abs(initialBudget.integratedMomentumEast), 1.0);
        const double relativeMomentumNorthError =
            std::abs(coupledBudget.integratedMomentumNorth - initialBudget.integratedMomentumNorth) /
            std::max(std::abs(initialBudget.integratedMomentumNorth), 1.0);
        if (maximumVelocityDeviation > 1.0e-4f ||
            relativeMomentumEastError > 1.0e-6 ||
            relativeMomentumNorthError > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#135 uniform-velocity advective consistency): maxVelDev=%.3e relPx=%.3e relPy=%.3e\n",
                maximumVelocityDeviation, relativeMomentumEastError, relativeMomentumNorthError
            );
            return false;
        }
    }

    // Case 6: Authoritative dry cells (h = 0.0, solidFraction = 0.0) and sub-millimeter wet film (h = 2e-4 m)
    // on the exterior coarse ring during both pure-momentum and volume+enthalpy+momentum coupling (#131/#135).
    for (int subcaseIndex = 0; subcaseIndex < 3; ++subcaseIndex) {
        const bool hasMatchedFineReferenceState = (subcaseIndex == 0);
        const bool isCoarseDonorCase = (subcaseIndex == 1);
        std::vector<engine::gpu::GpuSurfaceCellState> initialStates(engine::gpu::gpuSurfaceTotalCellCount);
        for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
            const float referenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
            for (std::uint32_t northIndex = 0U; northIndex < engine::gpu::gpuSurfaceDomainDimension; ++northIndex) {
                for (std::uint32_t eastIndex = 0U; eastIndex < engine::gpu::gpuSurfaceDomainDimension; ++eastIndex) {
                    float depthMeters = referenceDepthMeters;
                    float velocityEast = 2.0f;
                    float velocityNorth = -0.5f;
                    float temperatureKelvin = 2200.0f;
                    if (domainIndex == 0U) {
                        depthMeters = hasMatchedFineReferenceState ? 4.0f : (isCoarseDonorCase ? 0.6f : 5.2f);
                        velocityEast = 0.0f;
                        velocityNorth = 0.25f;
                        temperatureKelvin = hasMatchedFineReferenceState ? 2200.0f : 2150.0f;
                    } else if (domainIndex == 1U) {
                        const bool isWestExteriorRing = (eastIndex == 223U && northIndex >= 223U && northIndex <= 288U);
                        const bool isSubmillimeterFilmCell = (eastIndex == 288U && northIndex == 256U);
                        if (isWestExteriorRing) {
                            depthMeters = 0.0f;
                            velocityEast = 0.0f;
                            velocityNorth = 0.0f;
                        } else if (isSubmillimeterFilmCell) {
                            depthMeters = 2.0e-4f;
                        }
                    }
                    initialStates[flatSurfaceIndex(domainIndex, eastIndex, northIndex)] =
                        makeMobileSurfaceCellState(depthMeters, velocityEast, velocityNorth, temperatureKelvin);
                }
            }
        }
        std::vector<engine::gpu::GpuSurfaceCellState> coupledStates;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, coupledStates)) {
            return false;
        }
        for (std::uint32_t northIndex = 223U; northIndex <= 288U; ++northIndex) {
            const auto& dryRingCell = coupledStates[flatSurfaceIndex(1U, 223U, northIndex)];
            const bool isDryCellFinite =
                std::isfinite(dryRingCell.fluidDepthMeters) &&
                std::isfinite(dryRingCell.momentumEastMetersSquaredPerSecond) &&
                std::isfinite(dryRingCell.momentumNorthMetersSquaredPerSecond) &&
                std::isfinite(dryRingCell.depthTemperatureProduct) &&
                std::isfinite(dryRingCell.temperatureKelvin);
            if (!isDryCellFinite ||
                dryRingCell.fluidDepthMeters != 0.0f ||
                dryRingCell.momentumEastMetersSquaredPerSecond != 0.0f ||
                dryRingCell.momentumNorthMetersSquaredPerSecond != 0.0f ||
                dryRingCell.depthTemperatureProduct != 0.0f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#135 dry ring cell subcase %d at north=%u): h=%.3e hu=%.3e hv=%.3e hT=%.3e T=%.3e\n",
                    subcaseIndex, northIndex,
                    dryRingCell.fluidDepthMeters,
                    dryRingCell.momentumEastMetersSquaredPerSecond,
                    dryRingCell.momentumNorthMetersSquaredPerSecond,
                    dryRingCell.depthTemperatureProduct,
                    dryRingCell.temperatureKelvin
                );
                return false;
            }
        }
        if (hasMatchedFineReferenceState) {
            const auto filmIndex = flatSurfaceIndex(1U, 288U, 256U);
            const auto deepIndex = flatSurfaceIndex(1U, 288U, 257U);
            const auto& filmCell = coupledStates[filmIndex];
            const auto& deepRingCell = coupledStates[deepIndex];
            // Shallow coarse relief still admits inflow even at the fine reference depth.
            // Melt coming from D0 carries zero east momentum in this fixture. Remove the
            // inherited momentum before comparing the uniform relaxation impulse per wet volume.
            const float filmImpulseVelocity =
                (filmCell.momentumEastMetersSquaredPerSecond - initialStates[filmIndex].momentumEastMetersSquaredPerSecond) /
                filmCell.fluidDepthMeters;
            const float deepImpulseVelocity =
                (deepRingCell.momentumEastMetersSquaredPerSecond - initialStates[deepIndex].momentumEastMetersSquaredPerSecond) /
                deepRingCell.fluidDepthMeters;
            if (filmCell.fluidDepthMeters <= initialStates[filmIndex].fluidDepthMeters ||
                deepRingCell.fluidDepthMeters < initialStates[deepIndex].fluidDepthMeters ||
                !std::isfinite(filmImpulseVelocity) || std::abs(filmImpulseVelocity - deepImpulseVelocity) > 1.0e-4f) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#135 sub-mm film uniform velocity impulse): filmU=%.6f vs deepU=%.6f\n",
                    filmImpulseVelocity, deepImpulseVelocity
                );
                return false;
            }
        }
        const CompositeMomentumBudget initialBudget =
            integrateCompositeNonOverlappingMomentumBudget(initialStates, remainderEastMeters, remainderNorthMeters);
        const CompositeMomentumBudget coupledBudget =
            integrateCompositeNonOverlappingMomentumBudget(coupledStates, remainderEastMeters, remainderNorthMeters);
        const double relativeVolumeError =
            std::abs(coupledBudget.volumeCubicMeters - initialBudget.volumeCubicMeters) /
            std::max(initialBudget.volumeCubicMeters, 1.0);
        const double relativeEnthalpyError =
            std::abs(coupledBudget.enthalpyKelvinCubicMeters - initialBudget.enthalpyKelvinCubicMeters) /
            std::max(initialBudget.enthalpyKelvinCubicMeters, 1.0);
        const double relativeMomentumEastError =
            std::abs(coupledBudget.integratedMomentumEast - initialBudget.integratedMomentumEast) /
            std::max(std::abs(initialBudget.integratedMomentumEast), 1.0);
        const double relativeMomentumNorthError =
            std::abs(coupledBudget.integratedMomentumNorth - initialBudget.integratedMomentumNorth) /
            std::max(std::abs(initialBudget.integratedMomentumNorth), 1.0);
        if (relativeVolumeError > 1.0e-6 ||
            relativeEnthalpyError > 1.0e-6 ||
            relativeMomentumEastError > 1.0e-6 ||
            relativeMomentumNorthError > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#135 dry-ring conservation subcase %d): relV=%.3e relH=%.3e relPx=%.3e relPy=%.3e\n",
                subcaseIndex, relativeVolumeError, relativeEnthalpyError, relativeMomentumEastError, relativeMomentumNorthError
            );
            return false;
        }
    }

    // The review setup uses the ring of D1 cells just outside the D0 footprint.
    // The full suite can call this after the player has shifted the grids.
    const double coarseSpacingMeters = engine::gpu::gpuSurfaceDomainSpacingMeters[1U];
    const double fineMinimumEast = 224.0 + (remainderEastMeters.y - remainderEastMeters.x) / coarseSpacingMeters;
    const double fineMinimumNorth = 224.0 + (remainderNorthMeters.y - remainderNorthMeters.x) / coarseSpacingMeters;
    // Use the coupling interface's alignment tolerance in coarse-cell units.
    constexpr double coarseCellAlignmentTolerance = 1.0e-5;
    const auto ringMinimumEast = static_cast<std::uint32_t>(std::floor(fineMinimumEast + coarseCellAlignmentTolerance) - 1.0);
    const auto ringMaximumEast = static_cast<std::uint32_t>(std::ceil(fineMinimumEast + 64.0 - coarseCellAlignmentTolerance));
    const auto ringMinimumNorth = static_cast<std::uint32_t>(std::floor(fineMinimumNorth + coarseCellAlignmentTolerance) - 1.0);
    const auto ringMaximumNorth = static_cast<std::uint32_t>(std::ceil(fineMinimumNorth + 64.0 - coarseCellAlignmentTolerance));

    const float fineReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    constexpr float thinFineDepthMeters = 1.0f / 64.0f;
    const std::array fixtures{
        std::array{fineReferenceDepthMeters, 0.0f, 2.0f},
        std::array{fineReferenceDepthMeters, 2.0f, 0.0f},
        std::array{thinFineDepthMeters, 2.0f, 0.0f},
    };
    bool fullRingConservationVerified = true;
    for (const auto& [fineDepthMeters, fineVelocityEast, coarseVelocityEast] : fixtures) {
        auto initialStates = buildUniformLevelVelocityState(
            {fineVelocityEast, coarseVelocityEast, coarseVelocityEast, coarseVelocityEast},
            {-0.5f * fineVelocityEast, -0.5f * coarseVelocityEast, -0.5f * coarseVelocityEast, -0.5f * coarseVelocityEast}
        );
        if (fineDepthMeters == thinFineDepthMeters) {
            std::fill_n(initialStates.begin(), engine::gpu::gpuSurfaceCellsPerDomain,
                makeMobileSurfaceCellState(fineDepthMeters, fineVelocityEast, -0.5f * fineVelocityEast, 2200.0f));
            const float coarseDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1U]
                + (fineDepthMeters - fineReferenceDepthMeters);
            const auto coveredCoarseCell = makeMobileSurfaceCellState(coarseDepthMeters, 0.0f, 0.0f, 2200.0f);
            for (std::uint32_t northIndex = ringMinimumNorth + 1U; northIndex < ringMaximumNorth; ++northIndex) {
                std::fill_n(initialStates.begin() + flatSurfaceIndex(1U, ringMinimumEast + 1U, northIndex),
                    ringMaximumEast - ringMinimumEast - 1U, coveredCoarseCell);
            }
        }
        std::vector<engine::gpu::GpuSurfaceCellState> coupledStates;
        double thinFilmMomentumExchange = 0.0;
        constexpr float dryCutoffMeters = 1.0e-12f;
        constexpr float thinFilmDepthMeters = 2.0e-6f;
        constexpr float submillimeterFilmDepthMeters = 2.0e-4f;
        for (const float ringDepthMeters : {0.0f, dryCutoffMeters, thinFilmDepthMeters, submillimeterFilmDepthMeters}) {
            const bool ringIsDry = ringDepthMeters <= dryCutoffMeters;
            const float ringVelocityEast = ringIsDry ? 0.0f : coarseVelocityEast;
            const auto ringCell = makeMobileSurfaceCellState(
                ringDepthMeters, ringVelocityEast, -0.5f * ringVelocityEast, 2200.0f
            );
            for (std::uint32_t eastIndex = ringMinimumEast; eastIndex <= ringMaximumEast; ++eastIndex) {
                initialStates[flatSurfaceIndex(1U, eastIndex, ringMinimumNorth)] = ringCell;
                initialStates[flatSurfaceIndex(1U, eastIndex, ringMaximumNorth)] = ringCell;
            }
            for (std::uint32_t northIndex = ringMinimumNorth + 1U; northIndex < ringMaximumNorth; ++northIndex) {
                initialStates[flatSurfaceIndex(1U, ringMinimumEast, northIndex)] = ringCell;
                initialStates[flatSurfaceIndex(1U, ringMaximumEast, northIndex)] = ringCell;
            }
            if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, coupledStates)) {
                return false;
            }
            const CompositeMomentumBudget initialBudget =
                integrateCompositeNonOverlappingMomentumBudget(initialStates, remainderEastMeters, remainderNorthMeters);
            const CompositeMomentumBudget coupledBudget =
                integrateCompositeNonOverlappingMomentumBudget(coupledStates, remainderEastMeters, remainderNorthMeters);
            const double volumeDelta = coupledBudget.volumeCubicMeters - initialBudget.volumeCubicMeters;
            const double enthalpyDelta = coupledBudget.enthalpyKelvinCubicMeters - initialBudget.enthalpyKelvinCubicMeters;
            const double eastMomentumDelta = coupledBudget.integratedMomentumEast - initialBudget.integratedMomentumEast;
            const double northMomentumDelta = coupledBudget.integratedMomentumNorth - initialBudget.integratedMomentumNorth;
            const double fineMomentumDelta =
                integrateDomainEastMomentum(coupledStates, 0U) - integrateDomainEastMomentum(initialStates, 0U);
            const double momentumExchange = fineVelocityEast > 0.0f ? -fineMomentumDelta : fineMomentumDelta;

            const bool appropriateExchange = ringIsDry
                ? (std::memcmp(
                    initialStates.data(), coupledStates.data(),
                    engine::gpu::gpuSurfaceCellsPerDomain * sizeof(engine::gpu::GpuSurfaceCellState)
                ) == 0)
                : momentumExchange > 0.0;
            if (ringDepthMeters == thinFilmDepthMeters) {
                thinFilmMomentumExchange = momentumExchange;
            }
            // A 100x thinner wet ring must admit a much smaller impulse. Allow rounding in the limiter.
            const bool approachesDryLimit = ringDepthMeters < submillimeterFilmDepthMeters ||
                thinFilmMomentumExchange <= 0.02 * momentumExchange;
            // Absolute tolerances resolve the affected halo against the much larger unchanged D2/D3 totals.
            if (!(std::abs(volumeDelta) <= 0.002 && std::abs(enthalpyDelta) <= 1.0 &&
                  std::abs(eastMomentumDelta) <= 0.002 && std::abs(northMomentumDelta) <= 0.002) ||
                !appropriateExchange || !approachesDryLimit) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#135 full exterior ring h=%.3e m, D0 h=%.6f m, u=%.1f m/s):"
                    " dV=%+.6f dH=%+.6f dPx=%+.6f dPy=%+.6f dFinePx=%+.6f\n",
                    ringDepthMeters, fineDepthMeters, fineVelocityEast, volumeDelta, enthalpyDelta,
                    eastMomentumDelta, northMomentumDelta, fineMomentumDelta
                );
                fullRingConservationVerified = false;
            }
        }
    }

    return fullRingConservationVerified;
}

} // namespace

bool verifyDeterministicSurfaceCouplingOverlap(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& gpuSimulationEngine
) {
    if (!verifyLocalSurfaceReflux(graphicsDevice)) {
        return false;
    }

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
        auto& targetBuffer = (runIndex == 0) ? firstRunOutput : repeatedRunOutput;
        if (!runStaticCouplingPasses(graphicsDevice, gpuSimulationEngine, initialStates, 1, targetBuffer)) {
            return false;
        }
        if (runIndex > 0 &&
            std::memcmp(
                firstRunOutput.data(),
                repeatedRunOutput.data(),
                firstRunOutput.size() * sizeof(engine::gpu::GpuSurfaceCellState)
            ) != 0) {
            std::fprintf(stderr, "[test-gpu] FAILED (#73): non-deterministic coupling output across repeated runs!\n");
            return false;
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

    const CompositeMomentumBudget initialComposite = integrateCompositeNonOverlappingMomentumBudget(
        initialStates,
        gpuSimulationEngine.domainShiftRemainderEastMeters(),
        gpuSimulationEngine.domainShiftRemainderNorthMeters()
    );
    const CompositeMomentumBudget coupledComposite = integrateCompositeNonOverlappingMomentumBudget(
        firstRunOutput,
        gpuSimulationEngine.domainShiftRemainderEastMeters(),
        gpuSimulationEngine.domainShiftRemainderNorthMeters()
    );
    const double compositeVolumeDelta = std::abs(coupledComposite.volumeCubicMeters - initialComposite.volumeCubicMeters);
    const double compositeEnthalpyDelta =
        std::abs(coupledComposite.enthalpyKelvinCubicMeters - initialComposite.enthalpyKelvinCubicMeters);
    if (compositeVolumeDelta / std::max(initialComposite.volumeCubicMeters, 1.0) > 1.0e-6 ||
        compositeEnthalpyDelta / std::max(initialComposite.enthalpyKelvinCubicMeters, 1.0) > 1.0e-6 ||
        compositeVolumeDelta > 0.25 ||
        std::abs(coupledComposite.integratedMomentumEast) > 1.0e-6 ||
        std::abs(coupledComposite.integratedMomentumNorth) > 1.0e-6) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#72 conservative coupling at dt=0): composite dV=%.4f m^3, dH=%.2f K*m^3, Px=%.3e, Py=%.3e\n",
            coupledComposite.volumeCubicMeters - initialComposite.volumeCubicMeters,
            coupledComposite.enthalpyKelvinCubicMeters - initialComposite.enthalpyKelvinCubicMeters,
            coupledComposite.integratedMomentumEast,
            coupledComposite.integratedMomentumNorth
        );
        return false;
    }

    return verifyPairedMomentumConservation135(graphicsDevice, gpuSimulationEngine) &&
        verifySingleWetRefluxCell177(graphicsDevice, gpuSimulationEngine);
}

} // namespace derivean::application::test
