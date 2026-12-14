#include "voxel-render/service/FlightResources.hpp"
#include "device/fn/UploadDeviceResources.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <span>

namespace derivean::render {
namespace {
// Bound one visible publication including the optional second D32 attachment and native atlas.
constexpr std::size_t budgetBytes = 256 * 1024 * 1024;
constexpr std::size_t maximumBuffers = 16384;

std::shared_ptr<SDL_GPUTexture> allocateNativeDepth(SDL_GPUDevice* device, unsigned width, unsigned height) {
    SDL_GPUTextureCreateInfo description{};
    description.type = SDL_GPU_TEXTURETYPE_2D;
    description.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    description.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    description.width = width;
    description.height = height;
    description.layer_count_or_depth = 1;
    description.num_levels = 1;
    description.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return {SDL_CreateGPUTexture(device, &description), [device](SDL_GPUTexture* texture) {
                if (texture) {
                    SDL_ReleaseGPUTexture(device, texture);
                }
            }};
}
} // namespace

void FlightResources::clear() noexcept {
    buffers.clear();
    depth.reset();
    comparison.reset();
    lastTransfer = {};
}

bool FlightResources::update(SDL_GPUDevice* device, const FlightTerrain& terrain, unsigned width, unsigned height) {
    FlightTransfer transfer{};
    const bool native = terrain.native && !terrain.native->faces.empty();
    if (native) {
        if (!height || !width || width > budgetBytes / sizeof(float) / height) {
            return SDL_SetError("Native flight depth exceeds the terrain budget");
        }
        transfer.residentBytes = width * height * sizeof(float) +
                                 terrain.native->faces.size() * sizeof(VoxelFaceInstance) +
                                 terrain.native->materialTexels.size() * sizeof(float);
    }
    if (terrain.regions.size() > maximumBuffers || transfer.residentBytes > budgetBytes) {
        return SDL_SetError("Flight terrain exceeds the device budget");
    }
    for (const auto& region : terrain.regions) {
        if (!region || region->triangles.empty() ||
            region->triangles.size() > (budgetBytes - transfer.residentBytes) / sizeof(FlightTriangle)) {
            return SDL_SetError("Empty or oversized flight terrain region");
        }
        transfer.residentBytes += region->triangles.size() * sizeof(FlightTriangle);
    }

    // Only a complete publication replaces the resident set. No age or camera key proves material equality.
    Buffers next;
    next.reserve(terrain.regions.size());
    for (const auto& region : terrain.regions) {
        if (const auto found = buffers.find(region); found != buffers.end()) {
            next.emplace(region, found->second);
            ++transfer.reusedRegions;
            continue;
        }
        const auto bytes = std::as_bytes(std::span(region->triangles));
        auto* uploaded = device::uploadVertexBuffer(device, bytes);
        if (!uploaded) {
            return false;
        }
        next.emplace(region, std::shared_ptr<SDL_GPUBuffer>(uploaded, [device](SDL_GPUBuffer* buffer) {
                         SDL_ReleaseGPUBuffer(device, buffer);
                     }));
        transfer.uploadedBytes += bytes.size();
        ++transfer.uploadedRegions;
    }
    if (native && !comparison) {
        SDL_GPUSamplerCreateInfo sampler{};
        sampler.enable_compare = true;
        sampler.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL;
        sampler.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        sampler.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
        auto* created = SDL_CreateGPUSampler(device, &sampler);
        if (!created) {
            return false;
        }
        comparison = {created, [device](SDL_GPUSampler* handle) {
                          SDL_ReleaseGPUSampler(device, handle);
                      }};
    }
    if (native && (!depth || depthWidth != width || depthHeight != height)) {
        auto replacement = allocateNativeDepth(device, width, height);
        if (!replacement) {
            return false;
        }
        depth = std::move(replacement);
        depthWidth = width;
        depthHeight = height;
    } else if (!native) {
        depth.reset();
    }
    transfer.releasedRegions = buffers.size() - transfer.reusedRegions;
    buffers.swap(next);
    lastTransfer = transfer;
    return true;
}
} // namespace derivean::render
