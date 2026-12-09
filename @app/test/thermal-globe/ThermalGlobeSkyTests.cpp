#include "GpuContractTests.hpp"

#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"

#include <chrono>
#include <cstdio>
#include <memory>

namespace derivean::application::test {

bool verifyThermalGlobeSky(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr std::uint32_t width = 1440U;
    constexpr std::uint32_t height = 900U;
    auto* const device = graphicsDevice.deviceHandle();
    auto* const pipeline = render::world::acquireThermalGlobePipeline(graphicsDevice);
    render::world::SpaceSkyTextures textures;
    if (pipeline == nullptr || !textures.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[thermal-globe-sky] Initialization failed: %s\n", SDL_GetError());
        return false;
    }
    const SDL_GPUTextureCreateInfo colorInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = width,
        .height = height,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    const auto releaseTexture = [device](SDL_GPUTexture* texture) { SDL_ReleaseGPUTexture(device, texture); };
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(SDL_CreateGPUTexture(device, &colorInformation), releaseTexture);
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, width * height * 4U, 0U};
    const auto releaseBuffer = [device](SDL_GPUTransferBuffer* transfer) { SDL_ReleaseGPUTransferBuffer(device, transfer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseBuffer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseBuffer);
    if (!color || !download) {
        return false;
    }

    auto* drawCommands = SDL_AcquireGPUCommandBuffer(device);
    if (drawCommands == nullptr) {
        return false;
    }
    const engine::camera::CameraState camera{};
    if (!render::world::drawThermalGlobe(drawCommands, color.get(), pipeline, textures, camera,
            static_cast<float>(width) / height, 181.0f, 1.0f)) {
        SDL_CancelGPUCommandBuffer(drawCommands);
        return false;
    }
    const auto started = std::chrono::steady_clock::now();
    auto* drawFence = SDL_SubmitGPUCommandBufferAndAcquireFence(drawCommands);
    if (drawFence == nullptr) {
        return false;
    }
    const bool drawn = SDL_WaitForGPUFences(device, true, &drawFence, 1U);
    const auto elapsed = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started);
    SDL_ReleaseGPUFence(device, drawFence);
    if (!drawn) {
        return false;
    }

    auto* copyCommands = SDL_AcquireGPUCommandBuffer(device);
    auto* copyPass = copyCommands == nullptr ? nullptr : SDL_BeginGPUCopyPass(copyCommands);
    if (copyPass == nullptr) {
        if (copyCommands != nullptr) {
            SDL_CancelGPUCommandBuffer(copyCommands);
        }
        return false;
    }
    const SDL_GPUTextureRegion source{.texture = color.get(), .w = width, .h = height, .d = 1U};
    const SDL_GPUTextureTransferInfo destination{.transfer_buffer = download.get(), .pixels_per_row = width, .rows_per_layer = height};
    SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    auto* copyFence = SDL_SubmitGPUCommandBufferAndAcquireFence(copyCommands);
    if (copyFence == nullptr) {
        return false;
    }
    const bool copied = SDL_WaitForGPUFences(device, true, &copyFence, 1U);
    SDL_ReleaseGPUFence(device, copyFence);
    const auto* pixels = copied ? static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, download.get(), false)) : nullptr;
    if (pixels == nullptr) {
        return false;
    }
    const auto brightness = [&](float horizontal, float vertical, std::uint32_t radius = 4U) {
        const auto centerX = static_cast<std::uint32_t>(horizontal * width);
        const auto centerY = static_cast<std::uint32_t>(vertical * height);
        double total = 0.0;
        for (auto row = centerY - radius; row <= centerY + radius; ++row) {
            for (auto column = centerX - radius; column <= centerX + radius; ++column) {
                const auto* pixel = pixels + (row * width + column) * 4U;
                total += pixel[0] + pixel[1] + pixel[2];
            }
        }
        const auto patchWidth = 2U * radius + 1U;
        return total / (3.0 * patchWidth * patchWidth);
    };
    // These patches are inside the corresponding regions of the reference camera's layout.
    const double daySide = brightness(0.39f, 0.49f);
    const double nightSide = brightness(0.65f, 0.49f);
    const double sun = brightness(0.123f, 0.28f);
    const double moon = brightness(0.86f, 0.185f);
    const double ribbon = brightness(0.84f, 0.69f, 14U);
    const double darkSky = brightness(0.70f, 0.095f, 14U);
    SDL_UnmapGPUTransferBuffer(device, download.get());

    const bool passed = daySide > nightSide + 45.0 && nightSide > darkSky + 6.0 &&
        sun > 220.0 && moon > darkSky + 45.0 && ribbon > darkSky + 14.0;
    std::printf("[thermal-globe-sky] Day %.1f, night %.1f, Sun %.1f, Moon %.1f, Milky Way %.1f, dark sky %.1f | "
        "1440x900 submit-to-fence %.2f ms (%s).\n",
        daySide, nightSide, sun, moon, ribbon, darkSky, elapsed.count(), passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
