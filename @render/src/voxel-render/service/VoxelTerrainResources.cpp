#include "voxel-render/service/VoxelTerrainResources.hpp"

#include "device/fn/UploadDeviceResources.hpp"
#include "voxel-render/constant/VoxelTextureLayout.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"

namespace derivean::render {
VoxelTerrainResources::~VoxelTerrainResources() {
    clear();
}

void VoxelTerrainResources::clear() noexcept {
    flightResources.clear();
    clearNative();
}

void VoxelTerrainResources::clearNative() noexcept {
    if (owner) {
        if (faceBuffer) {
            SDL_ReleaseGPUBuffer(owner, faceBuffer);
        }
        if (materialTexture) {
            SDL_ReleaseGPUTexture(owner, materialTexture);
        }
        if (nearestSampler) {
            SDL_ReleaseGPUSampler(owner, nearestSampler);
        }
        owner = nullptr;
        faceBuffer = nullptr;
        materialTexture = nullptr;
        nearestSampler = nullptr;
    }
    cached.reset();
}

bool VoxelTerrainResources::update(SDL_GPUDevice* device, const std::shared_ptr<const VoxelTerrain>& terrain) {
    flightResources.clear();
    return updateNative(device, terrain);
}

bool VoxelTerrainResources::updateNative(SDL_GPUDevice* device, const std::shared_ptr<const VoxelTerrain>& terrain) {
    if (device == owner && terrain && cached.lock() == terrain) {
        return true;
    }
    clearNative();
    if (!terrain || terrain->faces.empty()) {
        return true;
    }
    if (!device || !terrain->materialTextureHeight || terrain->materialTextureHeight > VoxelTextureMaximumHeight) {
        return SDL_SetError("Native voxel terrain requires a GPU device and a complete material atlas");
    }

    owner = device;
    faceBuffer = device::uploadVertexBuffer(device, std::as_bytes(std::span(terrain->faces)));
    if (faceBuffer) {
        materialTexture = device::uploadFourChannelFloatTexture(device, terrain->materialTexels, VoxelTextureWidth,
                                                                terrain->materialTextureHeight);
    }
    if (materialTexture) {
        SDL_GPUSamplerCreateInfo sampler{};
        sampler.min_filter = SDL_GPU_FILTER_NEAREST;
        sampler.mag_filter = SDL_GPU_FILTER_NEAREST;
        sampler.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
        sampler.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        sampler.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        sampler.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        nearestSampler = SDL_CreateGPUSampler(device, &sampler);
    }
    if (!nearestSampler) {
        clearNative();
        return false;
    }
    cached = terrain;
    return true;
}
} // namespace derivean::render
