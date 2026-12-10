#include "world/service/OrbitalGlobePicker.hpp"

#include "device/service/GraphicsDevice.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <glm/common.hpp>
#include <glm/vec4.hpp>
#include <utility>

namespace derivean::render::world {

OrbitalGlobePicker::~OrbitalGlobePicker() {
    shutdown();
}

bool OrbitalGlobePicker::initialize(const device::GraphicsDevice& graphicsDevice) {
    device_ = graphicsDevice.deviceHandle();
    pipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/world/OrbitalGlobeDepthSample.comp",
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 1U,
        .samplerCount = 1U,
    });
    if (pipeline_ == nullptr) {
        return false;
    }

    SDL_GPUSamplerCreateInfo samplerInformation{};
    samplerInformation.min_filter = SDL_GPU_FILTER_NEAREST;
    samplerInformation.mag_filter = SDL_GPU_FILTER_NEAREST;
    samplerInformation.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampler_ = SDL_CreateGPUSampler(device_, &samplerInformation);
    const SDL_GPUBufferCreateInfo sampleInformation{SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, sizeof(float), 0U};
    sampleBuffer_ = SDL_CreateGPUBuffer(device_, &sampleInformation);
    const SDL_GPUTransferBufferCreateInfo downloadInformation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, sizeof(float), 0U};
    downloadBuffer_ = SDL_CreateGPUTransferBuffer(device_, &downloadInformation);
    if (sampler_ == nullptr || sampleBuffer_ == nullptr || downloadBuffer_ == nullptr) {
        std::fprintf(stderr, "[render] Could not allocate orbital depth sampling resources: %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    return true;
}

void OrbitalGlobePicker::shutdown() noexcept {
    if (device_ == nullptr) {
        return;
    }
    if (fence_ != nullptr) {
        SDL_ReleaseGPUFence(device_, std::exchange(fence_, nullptr));
    }
    SDL_ReleaseGPUTransferBuffer(device_, std::exchange(downloadBuffer_, nullptr));
    SDL_ReleaseGPUBuffer(device_, std::exchange(sampleBuffer_, nullptr));
    SDL_ReleaseGPUSampler(device_, std::exchange(sampler_, nullptr));
    pipeline_ = nullptr;
    device_ = nullptr;
}

bool OrbitalGlobePicker::submit(const OrbitalGlobeDepthFrame& frame, glm::vec2 normalizedPointer) {
    if (fence_ != nullptr || pipeline_ == nullptr || frame.texture == nullptr || frame.sizePixels.x == 0U ||
        frame.sizePixels.y == 0U ||
        !(normalizedPointer.x >= 0.0f && normalizedPointer.x < 1.0f && normalizedPointer.y >= 0.0f &&
          normalizedPointer.y < 1.0f)) {
        return false;
    }
    const glm::dvec2 size(frame.sizePixels);
    const auto pixelCenter = (glm::floor(glm::dvec2(normalizedPointer) * size) + 0.5) / size;
    const glm::vec4 sampleCoordinates{glm::vec2(pixelCenter), 0.0f, 0.0f};
    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device_);
    if (commands == nullptr) {
        std::fprintf(stderr, "[render] Could not acquire orbital depth commands: %s\n", SDL_GetError());
        return false;
    }
    const SDL_GPUStorageBufferReadWriteBinding sampleBinding{sampleBuffer_, false, 0, 0, 0};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commands, nullptr, 0U, &sampleBinding, 1U);
    if (computePass == nullptr) {
        std::fprintf(stderr, "[render] Could not record orbital depth sampling: %s\n", SDL_GetError());
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    SDL_BindGPUComputePipeline(computePass, pipeline_);
    const SDL_GPUTextureSamplerBinding depthBinding{frame.texture, sampler_};
    SDL_BindGPUComputeSamplers(computePass, 0U, &depthBinding, 1U);
    SDL_PushGPUComputeUniformData(commands, 0U, &sampleCoordinates, sizeof(sampleCoordinates));
    SDL_DispatchGPUCompute(computePass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(computePass);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commands);
    if (copyPass == nullptr) {
        std::fprintf(stderr, "[render] Could not record orbital depth download: %s\n", SDL_GetError());
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    const SDL_GPUBufferRegion source{sampleBuffer_, 0U, sizeof(float)};
    const SDL_GPUTransferBufferLocation destination{downloadBuffer_, 0U};
    SDL_DownloadFromGPUBuffer(copyPass, &source, &destination);
    SDL_EndGPUCopyPass(copyPass);
    fence_ = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    if (fence_ == nullptr) {
        std::fprintf(stderr, "[render] Could not submit orbital depth sampling: %s\n", SDL_GetError());
        return false;
    }
    normalizedPixelCenter_ = pixelCenter;
    inverseViewProjection_ = frame.inverseViewProjection;
    return true;
}

std::optional<OrbitalGlobePickResult> OrbitalGlobePicker::poll() {
    if (fence_ == nullptr || !SDL_QueryGPUFence(device_, fence_)) {
        return std::nullopt;
    }
    SDL_ReleaseGPUFence(device_, std::exchange(fence_, nullptr));
    const void* mappedDepth = SDL_MapGPUTransferBuffer(device_, downloadBuffer_, false);
    if (mappedDepth == nullptr) {
        std::fprintf(stderr, "[render] Could not read orbital depth sample: %s\n", SDL_GetError());
        return OrbitalGlobePickResult{};
    }
    float depth;
    std::memcpy(&depth, mappedDepth, sizeof(depth));
    SDL_UnmapGPUTransferBuffer(device_, downloadBuffer_);
    // Reversed depth clears to 0. The sky leaves this attachment untouched.
    if (!(depth > 0.0f && depth <= 1.0f)) {
        return OrbitalGlobePickResult{};
    }
    const glm::dvec4 position = inverseViewProjection_ * glm::dvec4{normalizedPixelCenter_.x * 2.0 - 1.0,
                                                                    1.0 - normalizedPixelCenter_.y * 2.0, depth, 1.0};
    if (position.w <= 0.0 || !std::isfinite(position.w)) {
        return OrbitalGlobePickResult{};
    }
    return OrbitalGlobePickResult{glm::dvec3(position) / position.w};
}

} // namespace derivean::render::world
