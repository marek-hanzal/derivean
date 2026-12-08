#include "OrbitalFrameCapture.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "world/service/WorldRenderer.hpp"

#include <algorithm>

namespace derivean::application::test {

OrbitalFrameCapture::OrbitalFrameCapture(
    const render::device::GraphicsDevice& graphicsDevice,
    std::uint32_t width,
    std::uint32_t height
) : device_(graphicsDevice.deviceHandle()), width_(width), height_(height) {
    SDL_GPUTextureCreateInfo colorInformation{};
    colorInformation.type = SDL_GPU_TEXTURETYPE_2D;
    colorInformation.format = graphicsDevice.swapchainFormat();
    colorInformation.usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    colorInformation.width = width_;
    colorInformation.height = height_;
    colorInformation.layer_count_or_depth = 1U;
    colorInformation.num_levels = 1U;
    colorInformation.sample_count = SDL_GPU_SAMPLECOUNT_1;
    auto depthInformation = colorInformation;
    depthInformation.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthInformation.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    colorTexture_ = SDL_CreateGPUTexture(device_, &colorInformation);
    depthTexture_ = SDL_CreateGPUTexture(device_, &depthInformation);

    SDL_GPUTransferBufferCreateInfo transferInformation{};
    transferInformation.usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD;
    transferInformation.size = width_ * height_ * 4U;
    downloadBuffer_ = SDL_CreateGPUTransferBuffer(device_, &transferInformation);
}

OrbitalFrameCapture::~OrbitalFrameCapture() {
    SDL_ReleaseGPUTransferBuffer(device_, downloadBuffer_);
    SDL_ReleaseGPUTexture(device_, depthTexture_);
    SDL_ReleaseGPUTexture(device_, colorTexture_);
}

bool OrbitalFrameCapture::isReady() const noexcept {
    return colorTexture_ != nullptr && depthTexture_ != nullptr && downloadBuffer_ != nullptr;
}

bool OrbitalFrameCapture::capture(
    const render::world::WorldRenderer& renderer,
    const render::simulation::GpuSimulationEngine& simulation,
    const engine::world::SimulationWorldState& world,
    const glm::vec3& shadingDirection,
    float displayPixelScale,
    std::vector<std::uint8_t>& image
) const {
    const auto viewProjection = engine::camera::computeReversedZProjectionMatrix(
        world.cameraState.verticalFieldOfViewRadians, static_cast<float>(width_) / height_, 0.08f, 400000.0f
    ) * engine::camera::computeCameraViewMatrix(world.cameraState, world.activeViewMode);
    const auto cameraPosition = engine::camera::computeActiveCameraPosition(world.cameraState, world.activeViewMode);
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device_);
    if (commandBuffer == nullptr) {
        return false;
    }
    renderer.drawWorld(
        commandBuffer, colorTexture_, depthTexture_, {width_, height_}, simulation, world, viewProjection, cameraPosition,
        shadingDirection, displayPixelScale
    );
    auto* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        renderer.resolveHorizonSubmission(commandBuffer, false);
        return false;
    }
    SDL_GPUTextureRegion source{};
    source.texture = colorTexture_;
    source.w = width_;
    source.h = height_;
    source.d = 1U;
    SDL_GPUTextureTransferInfo destination{};
    destination.transfer_buffer = downloadBuffer_;
    destination.pixels_per_row = width_;
    destination.rows_per_layer = height_;
    SDL_DownloadFromGPUTexture(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    renderer.resolveHorizonSubmission(commandBuffer, fence != nullptr);
    if (fence == nullptr) {
        return false;
    }
    const bool finished = SDL_WaitForGPUFences(device_, true, &fence, 1U);
    SDL_ReleaseGPUFence(device_, fence);
    if (!finished) {
        return false;
    }
    auto* pixels = static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device_, downloadBuffer_, false));
    if (pixels == nullptr) {
        return false;
    }
    image.resize(static_cast<std::size_t>(width_) * height_ * 4U);
    std::copy_n(pixels, image.size(), image.begin());
    SDL_UnmapGPUTransferBuffer(device_, downloadBuffer_);
    return true;
}

} // namespace derivean::application::test
