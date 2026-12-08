#include "world/service/WorldRenderer.hpp"
#include "shadow/type/ShadowCascadeDrawPlan.hpp"
#include "surface/visibility/type/SurfaceVertexUniforms.hpp"
#include "surface/visibility/constant/SurfaceQuadCapacity.hpp"

namespace derivean::render::world {

bool WorldRenderer::recordWorldShadows(
    SDL_GPUCommandBuffer* commandBuffer,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const ShadowCascadeDrawPlan& shadowPlan
) const {
    if (shadowPlan.shadowsActive && surfaceShadowPipeline_ != nullptr) {
        SDL_GPUBuffer* shadowVertexBuffers[3] = {
            gpuSimulationEngine.activeSurfaceCellStateBuffer(),
            horizonSeamPatchBuffer_,
            gpuSimulationEngine.activePlanetCellStateBuffer(),
        };
        for (std::uint32_t cascadeIndex = 0U; cascadeIndex < kShadowCascadeCount; ++cascadeIndex) {
            SDL_GPUDepthStencilTargetInfo shadowDepthTarget{};
            shadowDepthTarget.texture = shadowMapTextures_[cascadeIndex];
            shadowDepthTarget.clear_depth = 1.0f;
            shadowDepthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
            shadowDepthTarget.store_op = SDL_GPU_STOREOP_STORE;

            SDL_GPURenderPass* shadowPass = SDL_BeginGPURenderPass(commandBuffer, nullptr, 0U, &shadowDepthTarget);
            if (shadowPass == nullptr) {
                return false;
            }
            if (cascadeIndex == 0U) {
                const SurfaceVertexUniforms surfaceUniforms{
                    .viewProjectionMatrix = shadowPlan.fragmentUniforms.lightViewProjectionMatrices[cascadeIndex],
                    .maximumQuadCapacity = kMaximumVisibleQuadCapacity,
                };
                SDL_BindGPUGraphicsPipeline(shadowPass, surfaceQuadShadowPipeline_);
                SDL_BindGPUVertexStorageBuffers(shadowPass, 0U, &visibleQuadsBuffer_, 1U);
                SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
                SDL_DrawGPUPrimitivesIndirect(shadowPass, indirectDrawCommandBuffer_, 0U, 1U);
            } else {
                SDL_BindGPUGraphicsPipeline(shadowPass, surfaceShadowPipeline_);
                SDL_BindGPUVertexStorageBuffers(shadowPass, 0U, shadowVertexBuffers, 3U);
                for (std::uint32_t drawIndex = 0U; drawIndex < shadowPlan.cascadeDrawCounts[cascadeIndex]; ++drawIndex) {
                    const auto& drawCommand = shadowPlan.cascadeDraws[cascadeIndex][drawIndex];
                    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &drawCommand.uniforms, sizeof(drawCommand.uniforms));
                    SDL_DrawGPUPrimitives(shadowPass, drawCommand.vertexCount, 1U, 0U, 0U);
                }
            }
            SDL_EndGPURenderPass(shadowPass);
        }
    }
    return true;
}

} // namespace derivean::render::world
