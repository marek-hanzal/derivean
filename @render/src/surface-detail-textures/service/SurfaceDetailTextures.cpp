#include "surface-detail-textures/service/SurfaceDetailTextures.hpp"

#include "device/fn/UploadTexture2dArrayResources.hpp"
#include "surface-detail-textures/fn/BuildSurfaceDetailTextureData.hpp"

#include <span>
#include <vector>

namespace derivean::render::world {
namespace {

[[nodiscard]] std::vector<std::span<const std::uint8_t>> collectLayerMipSliceViews(
    const std::vector<std::vector<std::uint8_t>>& slicePayloads) {
    std::vector<std::span<const std::uint8_t>> sliceViews;
    sliceViews.reserve(slicePayloads.size());
    for (const std::vector<std::uint8_t>& payload : slicePayloads) {
        sliceViews.emplace_back(payload);
    }
    return sliceViews;
}

[[nodiscard]] SDL_GPUSampler* createAnisotropicRepeatSampler(SDL_GPUDevice* gpuDevice) noexcept {
    SDL_GPUSamplerCreateInfo samplerSettings{};
    samplerSettings.min_filter = SDL_GPU_FILTER_LINEAR;
    samplerSettings.mag_filter = SDL_GPU_FILTER_LINEAR;
    samplerSettings.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_LINEAR;
    samplerSettings.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerSettings.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerSettings.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerSettings.min_lod = 0.0f;
    samplerSettings.max_lod = 16.0f;
    samplerSettings.max_anisotropy = surfaceDetailSamplerMaximumAnisotropy;
    samplerSettings.enable_anisotropy = true;
    return SDL_CreateGPUSampler(gpuDevice, &samplerSettings);
}

} // namespace

SurfaceDetailTextures::~SurfaceDetailTextures() {
    release();
}

bool SurfaceDetailTextures::initialize(SDL_GPUDevice* gpuDevice, core::WorkQueue* workQueue) {
    if (detailSampler_ != nullptr) {
        return true;
    }
    if (gpuDevice == nullptr) {
        return SDL_SetError("SurfaceDetailTextures requires a valid GPU device");
    }

    const SurfaceDetailTextureData& detailData = acquireSharedSurfaceDetailTextureData(workQueue);
    const std::vector<std::span<const std::uint8_t>> normalHeightSlices =
        collectLayerMipSliceViews(detailData.normalHeightCavityLayerMipBytes);
    const std::vector<std::span<const std::uint8_t>> materialDetailSlices =
        collectLayerMipSliceViews(detailData.materialDetailLayerMipBytes);

    gpuDevice_ = gpuDevice;
    normalHeightCavityTexture_ = device::uploadTexture2dArrayRgba8Mipmapped(
        gpuDevice_, normalHeightSlices, detailData.widthTexels, detailData.heightTexels, detailData.layerCount);
    if (normalHeightCavityTexture_ == nullptr) {
        release();
        return false;
    }

    materialDetailTexture_ = device::uploadTexture2dArrayRgba8Mipmapped(
        gpuDevice_, materialDetailSlices, detailData.widthTexels, detailData.heightTexels, detailData.layerCount);
    if (materialDetailTexture_ == nullptr) {
        release();
        return false;
    }

    detailSampler_ = createAnisotropicRepeatSampler(gpuDevice_);
    if (detailSampler_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void SurfaceDetailTextures::bind(SDL_GPURenderPass* renderPass, std::uint32_t firstSlot) const noexcept {
    if (renderPass == nullptr || detailSampler_ == nullptr) {
        return;
    }
    const SDL_GPUTextureSamplerBinding textureBindings[]{
        {normalHeightCavityTexture_, detailSampler_},
        {materialDetailTexture_, detailSampler_},
    };
    SDL_BindGPUFragmentSamplers(renderPass, firstSlot, textureBindings, 2U);
}

void SurfaceDetailTextures::release() noexcept {
    if (gpuDevice_ != nullptr) {
        if (detailSampler_ != nullptr) {
            SDL_ReleaseGPUSampler(gpuDevice_, detailSampler_);
            detailSampler_ = nullptr;
        }
        if (materialDetailTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, materialDetailTexture_);
            materialDetailTexture_ = nullptr;
        }
        if (normalHeightCavityTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, normalHeightCavityTexture_);
            normalHeightCavityTexture_ = nullptr;
        }
    }
    gpuDevice_ = nullptr;
}

} // namespace derivean::render::world
