#pragma once

#include <SDL3/SDL_gpu.h>

namespace derivean::application::ui {

[[nodiscard]] inline bool clearInspectorBackground(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* target) noexcept {
    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = target;
    colorTarget.clear_color = {0.018f, 0.027f, 0.044f, 1.0f};
    colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;
    auto* clearPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1, nullptr);
    if (clearPass == nullptr) {
        return false;
    }
    SDL_EndGPURenderPass(clearPass);
    return true;
}

} // namespace derivean::application::ui
