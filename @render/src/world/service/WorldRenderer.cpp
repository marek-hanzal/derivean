#include "world/service/WorldRenderer.hpp"
#include "lighting/fn/EvaluateWorldFrameLighting.hpp"
#include "world/type/WorldRenderView.hpp"

namespace derivean::render::world {

bool WorldRenderer::drawWorld(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUTexture* colorTargetTexture,
    SDL_GPUTexture* depthTargetTexture,
    const glm::uvec2& viewportSizePixels,
    const simulation::GpuSimulationEngine& gpuSimulationEngine,
    const engine::world::SimulationWorldState& worldState,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPositionMeters,
    const glm::vec3& shadingDirectionUnit,
    float displayPixelScale
) const {
    orbitalGlobeDepthRecorded_ = false;
    if (commandBuffer == nullptr || colorTargetTexture == nullptr) {
        return false;
    }

    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = colorTargetTexture;
    colorTarget.clear_color = {0.015f, 0.014f, 0.022f, 1.0f};
    colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;
    const auto clearColorTarget = [&] {
        // SDL submits an acquired swapchain target for presentation. Initialize its color even if
        // the depth attachment was unavailable so a HUD pass may safely load this background.
        SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, nullptr);
        if (clearPass == nullptr) {
            return false;
        }
        SDL_EndGPURenderPass(clearPass);
        return true;
    };
    if (depthTargetTexture == nullptr) {
        return clearColorTarget();
    }
    const WorldRenderView view{
        viewProjectionMatrix, cameraPositionMeters, shadingDirectionUnit, displayPixelScale
    };
    return recordWorldColor(
        commandBuffer, gpuSimulationEngine, worldState, colorTarget, depthTargetTexture,
        view, evaluateWorldFrameLighting(worldState)
    );
}

} // namespace derivean::render::world
