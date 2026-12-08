#include "surface/visibility/fn/RecordSurfaceQuadDrawFinalization.hpp"

#include <array>

namespace derivean::render::world {

bool recordSurfaceQuadDrawFinalization(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUComputePipeline* pipeline,
    SDL_GPUBuffer* indirectDrawCommandBuffer,
    std::uint32_t maximumQuadCapacity
) noexcept {
    // The completed emitter's atomic reservations become available at the pass boundary.
    const SDL_GPUStorageBufferReadWriteBinding output{indirectDrawCommandBuffer, false};
    SDL_GPUComputePass* pass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &output, 1U);
    if (pass == nullptr) {
        return false;
    }

    const std::array<std::uint32_t, 4> uniforms{maximumQuadCapacity, 0U, 0U, 0U};
    SDL_BindGPUComputePipeline(pass, pipeline);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, uniforms.data(), sizeof(uniforms));
    SDL_DispatchGPUCompute(pass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(pass);
    return true;
}

} // namespace derivean::render::world
