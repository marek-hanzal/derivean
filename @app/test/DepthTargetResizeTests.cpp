#include "DepthTargetResizeTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "world/service/WorldRenderer.hpp"

#include <array>
#include <cstdio>
#include <memory>

namespace derivean::application::test {
namespace {

struct CapturedColorSummary {
    std::uint32_t sentinelPixels = 0;
    std::uint32_t differentPixels = 0;
    bool firstPixelIsDarkAndOpaque = false;
};

bool captureWorldFrame(
    const render::device::GraphicsDevice& graphicsDevice,
    const render::world::WorldRenderer& renderer,
    const render::simulation::GpuSimulationEngine& simulation,
    const engine::world::SimulationWorldState& world,
    std::uint32_t width,
    std::uint32_t height,
    SDL_GPUTexture* depthTexture,
    CapturedColorSummary& summary
) {
    const auto device = graphicsDevice.deviceHandle();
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
    const std::unique_ptr<SDL_GPUTexture, decltype(releaseTexture)> color(
        SDL_CreateGPUTexture(device, &colorInformation), releaseTexture
    );
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, width * height * 4U, 0U,
    };
    const auto releaseBuffer = [device](SDL_GPUTransferBuffer* transfer) { SDL_ReleaseGPUTransferBuffer(device, transfer); };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(releaseBuffer)> download(
        SDL_CreateGPUTransferBuffer(device, &transferInformation), releaseBuffer
    );
    if (!color || !download) {
        return false;
    }

    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (commands == nullptr) {
        return false;
    }
    const SDL_GPUColorTargetInfo sentinelTarget{
        .texture = color.get(),
        .clear_color = {1.0f, 0.0f, 1.0f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    auto* sentinelPass = SDL_BeginGPURenderPass(commands, &sentinelTarget, 1U, nullptr);
    if (sentinelPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    SDL_EndGPURenderPass(sentinelPass);

    const auto projection = engine::camera::computeReversedZProjectionMatrix(
        world.cameraState.verticalFieldOfViewRadians, static_cast<float>(width) / height, 0.08f, 400000.0f
    );
    const auto view = engine::camera::computeCameraViewMatrix(world.cameraState, world.activeViewMode);
    const auto observer = engine::camera::computeActiveCameraPosition(world.cameraState, world.activeViewMode);
    if (!renderer.drawWorld(
            commands, color.get(), depthTexture, {width, height}, simulation, world, projection * view, observer, {0.0f, 1.0f, 0.0f}
        )) {
        SDL_CancelGPUCommandBuffer(commands);
        renderer.resolveHorizonSubmission(commands, false);
        return false;
    }

    auto* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commands);
        renderer.resolveHorizonSubmission(commands, false);
        return false;
    }
    const SDL_GPUTextureRegion source{.texture = color.get(), .w = width, .h = height, .d = 1U};
    const SDL_GPUTextureTransferInfo destination{
        .transfer_buffer = download.get(), .pixels_per_row = width, .rows_per_layer = height,
    };
    SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    renderer.resolveHorizonSubmission(commands, fence != nullptr);
    if (fence == nullptr) {
        return false;
    }
    const bool finished = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    if (!finished) {
        return false;
    }

    using Pixel = std::array<std::uint8_t, 4>;
    const auto* pixels = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, download.get(), false));
    if (pixels == nullptr) {
        return false;
    }
    const auto pixelAt = [pixels](std::uint32_t index) {
        const auto* bytes = pixels + static_cast<std::size_t>(index) * 4U;
        return Pixel{bytes[0], bytes[1], bytes[2], bytes[3]};
    };
    const Pixel firstPixel = pixelAt(0);
    summary.firstPixelIsDarkAndOpaque = firstPixel[0] < 64U && firstPixel[1] < 64U &&
        firstPixel[2] < 64U && firstPixel[3] == 255U;
    for (std::uint32_t index = 0; index < width * height; ++index) {
        // Magenta has the same byte order in RGBA and BGRA.
        const Pixel pixel = pixelAt(index);
        summary.sentinelPixels += pixel == Pixel{255U, 0U, 255U, 255U};
        summary.differentPixels += pixel != firstPixel;
    }
    SDL_UnmapGPUTransferBuffer(device, download.get());
    return true;
}

SDL_GPUTexture* SDLCALL rejectDepthAllocation(SDL_GPUDevice*, const SDL_GPUTextureCreateInfo*) {
    return nullptr;
}

} // namespace

bool verifyDepthTargetResize(render::device::GraphicsDevice& graphicsDevice) {
    auto world = engine::world::createInitialSimulationWorld(42ULL);
    world.isSimulationPaused = true;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    render::simulation::GpuSimulationEngine simulation;
    render::world::WorldRenderer renderer;
    if (!simulation.initialize(graphicsDevice, world) || !renderer.initialize(graphicsDevice)) {
        return false;
    }
    const auto originalWidth = graphicsDevice.depthWidthPixels();
    const auto originalHeight = graphicsDevice.depthHeightPixels();
    const auto verifyResize = [&](std::uint32_t width, std::uint32_t height, std::uint32_t failures) {
        bool fallbackPassed = true;
        for (std::uint32_t attempt = 0; attempt < failures; ++attempt) {
            auto* depth = graphicsDevice.prepareDepthTarget(width, height, rejectDepthAllocation);
            CapturedColorSummary frame{};
            const bool captured = captureWorldFrame(graphicsDevice, renderer, simulation, world, width, height, depth, frame);
            const bool passed = depth == nullptr && graphicsDevice.depthTexture() == nullptr &&
                graphicsDevice.depthWidthPixels() == 0U && graphicsDevice.depthHeightPixels() == 0U &&
                captured && frame.sentinelPixels == 0U && frame.differentPixels == 0U && frame.firstPixelIsDarkAndOpaque;
            std::printf(
                "[test-gpu] #296 resize %ux%u allocation failure %u: sentinel=%u varying=%u (%s)\n",
                width, height, attempt + 1U, frame.sentinelPixels, frame.differentPixels, passed ? "PASS" : "FAIL"
            );
            fallbackPassed &= passed;
        }

        auto* recoveredDepth = graphicsDevice.prepareDepthTarget(width, height);
        CapturedColorSummary recoveredFrame{};
        const bool recovered = recoveredDepth != nullptr &&
            graphicsDevice.prepareDepthTarget(width, height, rejectDepthAllocation) == recoveredDepth &&
            captureWorldFrame(graphicsDevice, renderer, simulation, world, width, height, recoveredDepth, recoveredFrame) &&
            recoveredFrame.sentinelPixels == 0U && recoveredFrame.differentPixels > width * height / 10U;
        std::printf(
            "[test-gpu] #296 resize %ux%u first recovered frame: sentinel=%u varying=%u (%s)\n",
            width, height, recoveredFrame.sentinelPixels, recoveredFrame.differentPixels, recovered ? "PASS" : "FAIL"
        );
        return fallbackPassed && recovered;
    };

    const bool singleFailureRecovered = verifyResize(256U, 192U, 1U);
    const bool repeatedFailuresRecovered = verifyResize(320U, 240U, 3U);
    const bool originalDepthRestored = graphicsDevice.prepareDepthTarget(originalWidth, originalHeight) != nullptr;
    return singleFailureRecovered && repeatedFailuresRecovered && originalDepthRestored;
}

} // namespace derivean::application::test
