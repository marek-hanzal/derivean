#include "space-sky/service/SpaceSkyTextures.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "space-sky/fn/BakeComputedMilkyWayTexture.hpp"
#include "space-sky/fn/LoadEmbeddedSkyTexture.hpp"

namespace derivean::render::world {

SpaceSkyTextures::~SpaceSkyTextures() {
    release();
}

bool SpaceSkyTextures::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (gpuDevice_ != nullptr) {
        return SDL_SetError("Space sky textures were already initialized");
    }
    gpuDevice_ = graphicsDevice.deviceHandle();
    if (gpuDevice_ == nullptr) {
        return SDL_SetError("Space sky textures require a graphics device");
    }

    std::size_t moonAllocatedBytes = 0U;
    computedMilkyWay_ = bakeComputedMilkyWayTexture(graphicsDevice);
    if (computedMilkyWay_ != nullptr) {
        moon_ = loadEmbeddedSkyTexture(graphicsDevice, "image/space/moon.webp", 2048, &moonAllocatedBytes);
    }
    if (moon_ != nullptr) {
        SDL_GPUSamplerCreateInfo samplerInformation{};
        samplerInformation.min_filter = SDL_GPU_FILTER_LINEAR;
        samplerInformation.mag_filter = SDL_GPU_FILTER_LINEAR;
        samplerInformation.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
        samplerInformation.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        samplerInformation.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        sampler_ = SDL_CreateGPUSampler(gpuDevice_, &samplerInformation);
    }
    if (sampler_ == nullptr) {
        release();
        return false;
    }
    constexpr std::size_t milkyWayBytes = 2048ULL * 1024ULL * 4ULL;
    allocatedGpuBytes_ = milkyWayBytes + moonAllocatedBytes;
    return true;
}

void SpaceSkyTextures::bind(SDL_GPURenderPass* renderPass) const noexcept {
    const SDL_GPUTextureSamplerBinding bindings[]{
        {computedMilkyWay_, sampler_},
        {moon_, sampler_},
    };
    SDL_BindGPUFragmentSamplers(renderPass, 0U, bindings, 2U);
}

void SpaceSkyTextures::release() noexcept {
    if (sampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, sampler_);
        sampler_ = nullptr;
    }
    if (moon_ != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, moon_);
        moon_ = nullptr;
    }
    if (computedMilkyWay_ != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, computedMilkyWay_);
        computedMilkyWay_ = nullptr;
    }
    gpuDevice_ = nullptr;
    allocatedGpuBytes_ = 0U;
}

} // namespace derivean::render::world
