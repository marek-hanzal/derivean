#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"

#include "device/fn/UploadDeviceResources.hpp"
#include "planet-surface/fn/BuildVolumetricCloudNoiseData.hpp"

#include <span>
#include <vector>

namespace derivean::render::world {

namespace {

[[nodiscard]] std::vector<std::span<const std::uint8_t>> buildMipSpanList(
    const std::vector<std::vector<std::uint8_t>>& mipLevels) {
    std::vector<std::span<const std::uint8_t>> spans;
    spans.reserve(mipLevels.size());
    for (const auto& mipBytes : mipLevels) {
        spans.emplace_back(mipBytes);
    }
    return spans;
}

} // namespace

VolumetricCloudNoiseTextures::~VolumetricCloudNoiseTextures() {
    release();
}

bool VolumetricCloudNoiseTextures::initialize(SDL_GPUDevice* gpuDevice, core::WorkQueue* workQueue) {
    if (volumeSampler_ != nullptr) {
        return true;
    }
    if (gpuDevice == nullptr) {
        return SDL_SetError("VolumetricCloudNoiseTextures requires a valid GPU device");
    }

    const VolumetricCloudNoiseData noiseData = buildVolumetricCloudNoiseData(workQueue);
    const auto shapeMipSpans = buildMipSpanList(noiseData.shapeMipLevels);
    const auto detailMipSpans = buildMipSpanList(noiseData.detailMipLevels);

    gpuDevice_ = gpuDevice;
    shapeVolume_ =
        device::uploadTexture3dRgba8Mipmapped(gpuDevice_, shapeMipSpans, noiseData.shapeDimensionTexels,
                                              noiseData.shapeDimensionTexels, noiseData.shapeDimensionTexels);
    if (shapeVolume_ != nullptr) {
        detailVolume_ =
            device::uploadTexture3dRgba8Mipmapped(gpuDevice_, detailMipSpans, noiseData.detailDimensionTexels,
                                                  noiseData.detailDimensionTexels, noiseData.detailDimensionTexels);
    }
    if (detailVolume_ != nullptr) {
        SDL_GPUSamplerCreateInfo samplerInformation{};
        samplerInformation.min_filter = SDL_GPU_FILTER_LINEAR;
        samplerInformation.mag_filter = SDL_GPU_FILTER_LINEAR;
        samplerInformation.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_LINEAR;
        samplerInformation.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
        samplerInformation.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
        samplerInformation.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
        samplerInformation.min_lod = 0.0f;
        samplerInformation.max_lod = 16.0f;
        volumeSampler_ = SDL_CreateGPUSampler(gpuDevice_, &samplerInformation);
    }
    if (volumeSampler_ == nullptr) {
        release();
        return false;
    }
    std::size_t totalTextureBytes = 0U;
    for (const auto& mipBytes : noiseData.shapeMipLevels) {
        totalTextureBytes += mipBytes.size();
    }
    for (const auto& mipBytes : noiseData.detailMipLevels) {
        totalTextureBytes += mipBytes.size();
    }
    allocatedGpuBytes_ = totalTextureBytes;
    return true;
}

void VolumetricCloudNoiseTextures::bind(SDL_GPURenderPass* renderPass, std::uint32_t firstSlot) const noexcept {
    const SDL_GPUTextureSamplerBinding bindings[]{
        {shapeVolume_, volumeSampler_},
        {detailVolume_, volumeSampler_},
    };
    SDL_BindGPUFragmentSamplers(renderPass, firstSlot, bindings, 2U);
}

void VolumetricCloudNoiseTextures::bindCompute(SDL_GPUComputePass* computePass,
                                               std::uint32_t firstSlot) const noexcept {
    const SDL_GPUTextureSamplerBinding bindings[]{
        {shapeVolume_, volumeSampler_},
        {detailVolume_, volumeSampler_},
    };
    SDL_BindGPUComputeSamplers(computePass, firstSlot, bindings, 2U);
}

void VolumetricCloudNoiseTextures::bindComputeShapeOnly(SDL_GPUComputePass* computePass,
                                                        std::uint32_t slot) const noexcept {
    const SDL_GPUTextureSamplerBinding binding{shapeVolume_, volumeSampler_};
    SDL_BindGPUComputeSamplers(computePass, slot, &binding, 1U);
}

void VolumetricCloudNoiseTextures::release() noexcept {
    if (volumeSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, volumeSampler_);
        volumeSampler_ = nullptr;
    }
    if (detailVolume_ != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, detailVolume_);
        detailVolume_ = nullptr;
    }
    if (shapeVolume_ != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, shapeVolume_);
        shapeVolume_ = nullptr;
    }
    gpuDevice_ = nullptr;
    allocatedGpuBytes_ = 0U;
}

} // namespace derivean::render::world
