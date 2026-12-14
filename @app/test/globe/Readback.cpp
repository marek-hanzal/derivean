#include "globe/Readback.hpp"
#include <cstring>
#include <format>

namespace derivean::application::test::globe {
Image draw(Graphics& graphics, const render::OpaqueSurface& surface) {
    PresentedFrame frame;
    auto* device = graphics.deviceHandle();
    const auto& viewport = surface.viewport;
    const auto width = static_cast<unsigned>(viewport.x + viewport.w + 13);
    const auto height = static_cast<unsigned>(viewport.y + viewport.h + 17);
    auto* target = frame.prepare(device, graphics.swapchainFormat(), width, height);
    auto* commands = target ? SDL_AcquireGPUCommandBuffer(device) : nullptr;
    if (!commands) {
        throw std::runtime_error(SDL_GetError());
    }
    SDL_GPUColorTargetInfo color{};
    color.texture = target;
    color.clear_color = {0, 0, 0, 1};
    color.load_op = SDL_GPU_LOADOP_CLEAR;
    color.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = SDL_BeginGPURenderPass(commands, &color, 1, nullptr);
    if (pass) {
        SDL_EndGPURenderPass(pass);
    }
    if (!pass || !render::drawGlobe(graphics, commands, target, width, height, surface)) {
        const std::string reason = SDL_GetError();
        SDL_CancelGPUCommandBuffer(commands);
        throw std::runtime_error(reason);
    }
    if (!SDL_SubmitGPUCommandBuffer(commands)) {
        throw std::runtime_error(SDL_GetError());
    }
    frame.publish({});
    auto image = frame.download();
    if (!image || image->format != SDL_PIXELFORMAT_RGB24) {
        throw std::runtime_error(std::format("globe readback failed: {}", SDL_GetError()));
    }
    return image;
}

Color pixel(const Image& image, int column, int row) {
    require(column >= 0 && column < image->w && row >= 0 && row < image->h, "globe probe outside target");
    const auto* start = static_cast<const std::uint8_t*>(image->pixels) + row * image->pitch + 3 * column;
    return {start[0], start[1], start[2]};
}

void comparePixel(const Image& image, int column, int row, Color expected) {
    const auto actual = pixel(image, column, row);
    for (std::size_t channel = 0; channel < expected.size(); ++channel) {
        if (std::abs(actual[channel] - expected[channel]) > 1) {
            throw std::runtime_error(std::format("pixel ({}, {}) channel {} is {}, expected {} ±1 UNORM step", column,
                                                 row, channel, actual[channel], expected[channel]));
        }
    }
}

void compareImages(const Image& first, const Image& second) {
    require(first->w == second->w && first->h == second->h, "image dimensions changed");
    for (int row = 0; row < first->h; ++row) {
        const auto* left = static_cast<const std::uint8_t*>(first->pixels) + row * first->pitch;
        const auto* right = static_cast<const std::uint8_t*>(second->pixels) + row * second->pitch;
        require(std::memcmp(left, right, 3 * first->w) == 0, std::format("image differs at row {}", row));
    }
}
} // namespace derivean::application::test::globe
