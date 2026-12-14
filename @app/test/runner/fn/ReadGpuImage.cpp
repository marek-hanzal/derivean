#include "runner/fn/ReadGpuImage.hpp"

#include <format>
#include <stdexcept>

namespace derivean::application::test {

PresentedFrame::Surface readGpuImage(render::device::GraphicsDevice& graphics, std::uint32_t width,
                                     std::uint32_t height, SDL_FColor background, const RecordGpuImage& record) {
    PresentedFrame frame;
    auto* device = graphics.deviceHandle();
    auto* target = frame.prepare(device, graphics.swapchainFormat(), width, height);
    std::unique_ptr<SDL_GPUCommandBuffer, decltype(&SDL_CancelGPUCommandBuffer)> commands(
        target ? SDL_AcquireGPUCommandBuffer(device) : nullptr, SDL_CancelGPUCommandBuffer);
    if (!commands) {
        throw std::runtime_error(std::format("could not prepare GPU test image: {}", SDL_GetError()));
    }
    SDL_GPUColorTargetInfo color{};
    color.texture = target;
    color.clear_color = background;
    color.load_op = SDL_GPU_LOADOP_CLEAR;
    color.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = SDL_BeginGPURenderPass(commands.get(), &color, 1, nullptr);
    if (pass) {
        SDL_EndGPURenderPass(pass);
    }
    if (!pass || !record(commands.get(), target)) {
        throw std::runtime_error(std::format("could not record GPU test image: {}", SDL_GetError()));
    }
    if (!SDL_SubmitGPUCommandBuffer(commands.release())) {
        throw std::runtime_error(std::format("could not submit GPU test image: {}", SDL_GetError()));
    }
    frame.publish({});
    auto image = frame.download();
    if (!image || image->format != SDL_PIXELFORMAT_RGB24) {
        throw std::runtime_error(std::format("GPU test image readback failed: {}", SDL_GetError()));
    }
    return image;
}

} // namespace derivean::application::test
