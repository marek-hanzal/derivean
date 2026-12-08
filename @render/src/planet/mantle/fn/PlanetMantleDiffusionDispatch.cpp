#include "planet/mantle/fn/PlanetMantleDiffusionDispatch.hpp"

#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "planet/mantle/fn/PlanetMantleDiffusionSchedule.hpp"
#include "planet/mantle/type/PlanetMantleDiffusionInitializeUniforms.hpp"
#include "planet/mantle/type/PlanetMantleDiffusionStepUniforms.hpp"

#include <algorithm>

namespace derivean::render::simulation {

// Schedules the GPU Chebyshev matrix-exponential mantle diffusion solver whenever the dimensionless
// spectral diffusion step exceeds 1e-3 (preserving exact physical diffusivity without any cap across
// arbitrary geological step lengths and SCVT resolutions; Tal-Ezer & Kosloff 1984; Bergamaschi & Vianello 2000).
std::uint32_t preparePlanetMantleDiffusionStages(
    GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double stepDeltaSeconds
) noexcept {
    constexpr double kInlineExplicitSpectralStepThreshold = 1.0e-3;
    const auto& interior = planetConfiguration.interiorConfiguration;
    const bool twoLayerActive =
        interior.enableInteriorGeothermalHeat &&
        derivean::simulation::interior::isTwoLayerMantleConvectionActive(interior);
    if (!twoLayerActive || stepDeltaSeconds <= 0.0 ||
        resources.planetCellCount == 0U ||
        resources.planetLaplacianSpectralBoundPerSquareMeter <= 0.0 ||
        resources.planetMantleDiffusionInitializePipeline == nullptr ||
        resources.planetMantleDiffusionStepPipeline == nullptr) {
        return 0U;
    }

    const double upperDiffusivity = std::max(interior.upperMantleLateralDiffusivitySquareMetersPerSecond, 0.0);
    const double lowerDiffusivity = std::max(interior.lowerMantleLateralDiffusivitySquareMetersPerSecond, 0.0);
    const double broadDiffusivity = std::max(interior.broadInhibitionDiffusivitySquareMetersPerSecond, 0.0);
    const double maximumDiffusivity = std::max({upperDiffusivity, lowerDiffusivity, broadDiffusivity});
    if (maximumDiffusivity <= 0.0) {
        return 0U;
    }

    const double maximumSpectralStep =
        maximumDiffusivity * resources.planetLaplacianSpectralBoundPerSquareMeter * stepDeltaSeconds;
    if (maximumSpectralStep <= kInlineExplicitSpectralStepThreshold) {
        return 0U;
    }

    updatePlanetMantleDiffusionChebyshevCache(
        resources.planetMantleDiffusionChebyshevCache,
        stepDeltaSeconds,
        upperDiffusivity,
        lowerDiffusivity,
        broadDiffusivity,
        interior.broadInhibitionLengthMeters,
        resources.planetLaplacianSpectralBoundPerSquareMeter
    );
    return resources.planetMantleDiffusionChebyshevCache.maximumStageDegree;
}

bool dispatchPlanetMantleDiffusionChebyshevIfNeeded(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double stepDeltaSeconds
) noexcept {
    if (preparePlanetMantleDiffusionStages(resources, planetConfiguration, stepDeltaSeconds) == 0U) {
        return false;
    }
    const PlanetMantleDiffusionChebyshevCache& cache = resources.planetMantleDiffusionChebyshevCache;

    const std::uint32_t workgroupCount = (resources.planetCellCount + 63U) / 64U;

    // Stage 0/1: initialize q_1 = (A_i / A_ref) * Delta_1 and initial accumulation.
    {
        SDL_GPUStorageBufferReadWriteBinding initializeWriteBindings[3] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionFirstTermBuffer, false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionTermBuffers[1], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionAccumulationBuffer, false},
        };
        SDL_GPUComputePass* initializePass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, initializeWriteBindings, 3U);
        SDL_BindGPUComputePipeline(initializePass, resources.planetMantleDiffusionInitializePipeline);
        SDL_GPUBuffer* initializeReadOnlyBuffers[3] = {
            resources.planetMantleDiffusionStencilBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex],
        };
        SDL_BindGPUComputeStorageBuffers(initializePass, 0U, initializeReadOnlyBuffers, 3U);

        PlanetMantleDiffusionInitializeUniforms initializeUniforms{};
        initializeUniforms.cellCount = resources.planetCellCount;
        initializeUniforms.activeChannelMask = cache.stageActiveChannelMasks[1];
        initializeUniforms.isFinalStage = (cache.maximumStageDegree == 1U) ? 1U : 0U;
        initializeUniforms.broadRelaxationFactor = static_cast<float>(cache.broadRelaxationFactor);
        initializeUniforms.upperFirstStageCoefficient = cache.upperStageCoefficients[1];
        initializeUniforms.lowerFirstStageCoefficient = cache.lowerStageCoefficients[1];
        initializeUniforms.broadFirstStageCoefficient = cache.broadStageCoefficients[1];
        initializeUniforms.broadFromUpperFirstStageCoefficient = cache.broadFromUpperStageCoefficients[1];
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &initializeUniforms, sizeof(initializeUniforms));
        SDL_DispatchGPUCompute(initializePass, workgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(initializePass);
    }

    // Stages k = 2 .. maximumStageDegree: 3-term Chebyshev recurrence in conservative q-form.
    for (std::uint32_t stageIndex = 2U; stageIndex <= cache.maximumStageDegree; ++stageIndex) {
        const std::uint32_t previousSlot = (stageIndex - 2U) % 3U;
        const std::uint32_t currentSlot = (stageIndex - 1U) % 3U;
        const std::uint32_t nextSlot = stageIndex % 3U;

        SDL_GPUStorageBufferReadWriteBinding stepWriteBindings[2] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionTermBuffers[nextSlot], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleDiffusionAccumulationBuffer, false},
        };
        SDL_GPUComputePass* stepPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, stepWriteBindings, 2U);
        SDL_BindGPUComputePipeline(stepPass, resources.planetMantleDiffusionStepPipeline);
        SDL_GPUBuffer* stepReadOnlyBuffers[4] = {
            resources.planetMantleDiffusionStencilBuffer,
            resources.planetMantleDiffusionFirstTermBuffer,
            resources.planetMantleDiffusionTermBuffers[previousSlot],
            resources.planetMantleDiffusionTermBuffers[currentSlot],
        };
        SDL_BindGPUComputeStorageBuffers(stepPass, 0U, stepReadOnlyBuffers, 4U);

        PlanetMantleDiffusionStepUniforms stepUniforms{};
        stepUniforms.cellCount = resources.planetCellCount;
        stepUniforms.stageIndex = stageIndex;
        stepUniforms.activeChannelMask = cache.stageActiveChannelMasks[stageIndex];
        stepUniforms.isFinalStage = (stageIndex == cache.maximumStageDegree) ? 1U : 0U;
        stepUniforms.upperStageCoefficient = cache.upperStageCoefficients[stageIndex];
        stepUniforms.lowerStageCoefficient = cache.lowerStageCoefficients[stageIndex];
        stepUniforms.broadStageCoefficient = cache.broadStageCoefficients[stageIndex];
        stepUniforms.broadFromUpperStageCoefficient = cache.broadFromUpperStageCoefficients[stageIndex];
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stepUniforms, sizeof(stepUniforms));
        SDL_DispatchGPUCompute(stepPass, workgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(stepPass);
    }
    return true;
}

} // namespace derivean::render::simulation
