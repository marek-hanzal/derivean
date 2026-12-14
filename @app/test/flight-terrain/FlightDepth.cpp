#include "flight-terrain/FlightControls.hpp"
#include <bit>
#include <cstdio>

namespace derivean::application::test::flightTerrain {
void measureDepth(GraphicsDevice& graphics, const FlightView& view, unsigned column, unsigned row) {
    // Copy complete D32 subresources with the same aligned pitch as the desktop readback.
    const auto& flight = graphics.voxelTerrainResources().flight();
    const std::array targets{graphics.depthTexture(), flight.nextBoundary(), flight.nativeDepth()};
    auto* device = graphics.deviceHandle();
    const auto width = view.viewport.widthPixels;
    const auto height = view.viewport.heightPixels;
    const unsigned stride = ((width + 63) / 64) * 64;
    const unsigned plane = stride * ((height + 1) / 2 * 2);
    const SDL_GPUTransferBufferCreateInfo info{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                                               static_cast<unsigned>(targets.size() * plane * sizeof(float)), 0};
    const auto release = [device](SDL_GPUTransferBuffer* transfer) {
        SDL_ReleaseGPUTransferBuffer(device, transfer);
    };
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(release)> transfer(SDL_CreateGPUTransferBuffer(device, &info),
                                                                       release);
    require(transfer != nullptr, SDL_GetError());
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    require(commands != nullptr, SDL_GetError());
    auto* pass = SDL_BeginGPUCopyPass(commands);
    if (!pass) {
        SDL_CancelGPUCommandBuffer(commands);
        throw std::runtime_error(SDL_GetError());
    }
    for (unsigned index = 0; index < targets.size(); ++index) {
        SDL_GPUTextureRegion source{};
        source.texture = targets[index];
        source.w = width;
        source.h = height;
        source.d = 1;
        const SDL_GPUTextureTransferInfo destination{
            transfer.get(), static_cast<unsigned>(plane * index * sizeof(float)), stride, height};
        SDL_DownloadFromGPUTexture(pass, &source, &destination);
    }
    SDL_EndGPUCopyPass(pass);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    require(fence != nullptr, SDL_GetError());
    const bool ready = SDL_WaitForGPUFences(device, true, &fence, 1);
    SDL_ReleaseGPUFence(device, fence);
    require(ready, SDL_GetError());
    const auto* values = static_cast<const float*>(SDL_MapGPUTransferBuffer(device, transfer.get(), false));
    require(values != nullptr, SDL_GetError());
    const auto offset = row * stride + column;
    const auto first = values[offset];
    const auto second = values[plane + offset];
    const auto native = values[2 * plane + offset];
    SDL_UnmapGPUTransferBuffer(device, transfer.get());
    std::printf("[flight-terrain] D32 %u,%u | first %.10g %08x second %.10g %08x native %.10g %08x\n", column, row,
                first, std::bit_cast<unsigned>(first), second, std::bit_cast<unsigned>(second), native,
                std::bit_cast<unsigned>(native));
}
} // namespace derivean::application::test::flightTerrain
