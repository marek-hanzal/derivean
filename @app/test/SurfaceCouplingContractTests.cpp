#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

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

    const CompositePhysicalBudget initialComposite = integrateCompositeNonOverlappingBudget(initialStates);
    const CompositePhysicalBudget coupledComposite = integrateCompositeNonOverlappingBudget(firstRunOutput);
    const double compositeVolumeDelta = std::abs(coupledComposite.volumeCubicMeters - initialComposite.volumeCubicMeters);
    const double compositeEnthalpyDelta =
        std::abs(coupledComposite.enthalpyKelvinCubicMeters - initialComposite.enthalpyKelvinCubicMeters);
    if (compositeVolumeDelta / std::max(initialComposite.volumeCubicMeters, 1.0) > 1.0e-6 ||
        compositeEnthalpyDelta / std::max(initialComposite.enthalpyKelvinCubicMeters, 1.0) > 1.0e-6 ||
        compositeVolumeDelta > 0.25) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#72 conservative coupling at dt=0): composite dV=%.4f m^3, dH=%.2f K*m^3\n",
            coupledComposite.volumeCubicMeters - initialComposite.volumeCubicMeters,
            coupledComposite.enthalpyKelvinCubicMeters - initialComposite.enthalpyKelvinCubicMeters
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test
