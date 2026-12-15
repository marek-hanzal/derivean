#include "voxel-render/service/VoxelBuffers.hpp"

#include "device/fn/UploadDeviceResources.hpp"
#include "voxel-render/constant/VoxelTextureLayout.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"

namespace derivean::render {
VoxelBuffers::~VoxelBuffers() {
    clear();
}

void VoxelBuffers::clear() noexcept {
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

bool VoxelBuffers::update(SDL_GPUDevice* device, const std::shared_ptr<const VoxelTerrain>& terrain) {
    if (device == owner && terrain && cached.lock() == terrain) {
        return true;
    }
    clear();
    if (!terrain || !faceCount(*terrain)) {
        return true;
    }
    if (!terrain->faces.empty() && !terrain->pageFaces.empty()) {
        return SDL_SetError("Repeated native face storage in flight buffer");
    }
    if (!device || !terrain->materialTextureWidth || terrain->materialTextureWidth > VoxelTextureWidth ||
        !terrain->materialTextureHeight || terrain->materialTextureHeight > VoxelTextureMaximumHeight ||
        terrain->materialTexels.size() !=
            terrain->materialTextureWidth * terrain->materialTextureHeight * ChannelsPerVoxelTexel) {
        return SDL_SetError("Native voxel terrain requires a GPU device and a complete material atlas");
    }

    owner = device;
    faceBuffer = device::uploadVertexBuffer(device, faceStorage(*terrain));
    if (faceBuffer) {
        materialTexture = device::uploadFourChannelFloatTexture(
            device, terrain->materialTexels, terrain->materialTextureWidth, terrain->materialTextureHeight);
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
        clear();
        return false;
    }
    cached = terrain;
    return true;
}
} // namespace derivean::render
