#include "voxel-render/service/FlightResources.hpp"
#include "device/fn/UploadDeviceResources.hpp"
#include "voxel-render/fn/ClipFlightRegion.hpp"
#include "voxel-render/fn/FlightCoverageAtlas.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-render/service/VoxelBuffers.hpp"
#include <span>

namespace derivean::render {
namespace {
// Bound one visible publication including both optional D32 attachments, R32 provenance and native atlas.
constexpr std::size_t budgetBytes = 256 * 1024 * 1024;
constexpr std::size_t maximumBuffers = 16384;

std::shared_ptr<SDL_GPUTexture> allocateAttachment(SDL_GPUDevice* device, unsigned width, unsigned height, bool sampled,
                                                   bool owner = false) {
    SDL_GPUTextureCreateInfo description{};
    description.type = SDL_GPU_TEXTURETYPE_2D;
    description.format = owner ? SDL_GPU_TEXTUREFORMAT_R32_FLOAT : SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    description.usage = owner ? SDL_GPU_TEXTUREUSAGE_COLOR_TARGET : SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    if (sampled) {
        description.usage |= SDL_GPU_TEXTUREUSAGE_SAMPLER;
    }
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

std::shared_ptr<SDL_GPUSampler> makeSampler(SDL_GPUDevice* device, SDL_GPUCompareOp operation) {
    SDL_GPUSamplerCreateInfo sampler{};
    sampler.enable_compare = operation != SDL_GPU_COMPAREOP_INVALID;
    sampler.compare_op = operation;
    sampler.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampler.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    return {SDL_CreateGPUSampler(device, &sampler), [device](SDL_GPUSampler* handle) {
                if (handle) {
                    SDL_ReleaseGPUSampler(device, handle);
                }
            }};
}
} // namespace

void FlightResources::clear() noexcept {
    buffers.clear();
    nativeBuffers.clear();
    previousView.reset();
    depth.reset();
    boundary.reset();
    interfaceTexture.reset();
    nearest.reset();
    comparison.reset();
    strictComparison.reset();
    lastTransfer = {};
    atlas = {};
}

bool FlightResources::update(SDL_GPUDevice* device, const FlightTerrain& terrain,
                             const engine::camera::FlightView& view, unsigned width, unsigned height,
                             SDL_GPUTextureFormat format) {
    FlightTransfer transfer{};
    NativeBuffers nextNative;
    const auto addNative = [&](const std::shared_ptr<const VoxelTerrain>& appearance) {
        if (!appearance || !faceCount(*appearance)) {
            return true;
        }
        const auto bytes = faceStorage(*appearance).size() + appearance->materialTexels.size() * sizeof(float);
        if (bytes > budgetBytes - transfer.residentBytes || nextNative.size() == maximumBuffers ||
            nextNative.contains(appearance)) {
            return SDL_SetError("Repeated or oversized native flight page");
        }
        transfer.residentBytes += bytes;
        if (const auto found = nativeBuffers.find(appearance); found != nativeBuffers.end()) {
            nextNative.emplace(appearance, found->second);
            ++transfer.reusedPages;
            return true;
        }
        auto uploaded = std::make_shared<VoxelBuffers>();
        if (!uploaded->update(device, appearance)) {
            return false;
        }
        nextNative.emplace(appearance, std::move(uploaded));
        transfer.uploadedBytes += bytes;
        ++transfer.uploadedPages;
        return true;
    };
    if (!addNative(terrain.native)) {
        return false;
    }
    for (const auto& page : terrain.pages) {
        if (!addNative(page.appearance)) {
            return false;
        }
    }
    const bool native = !nextNative.empty();
    if (native) {
        constexpr std::size_t attachmentBytesPerPixel = 3 * sizeof(float);
        if (!height || !width || width > (budgetBytes - transfer.residentBytes) / attachmentBytesPerPixel / height) {
            return SDL_SetError("Native flight depth exceeds the terrain budget");
        }
        transfer.residentBytes += width * height * attachmentBytesPerPixel;
    }
    if (terrain.regions.size() > maximumBuffers || transfer.residentBytes > budgetBytes) {
        return SDL_SetError("Flight terrain exceeds the device budget");
    }
    const bool sameView =
        previousView && previousView->eyeMeters == view.eyeMeters && previousView->forward == view.forward &&
        previousView->right == view.right && previousView->up == view.up &&
        previousView->tangentHalfVertical == view.tangentHalfVertical && previousView->viewport == view.viewport &&
        previousView->nearMeters == view.nearMeters && previousView->farMeters == view.farMeters;
    // Only a complete publication replaces the resident set. No age or camera key proves material equality.
    Buffers next;
    next.reserve(terrain.regions.size());
    for (const auto& region : terrain.regions) {
        if (!region || !region->source || region->triangles.empty() || next.contains(region)) {
            return SDL_SetError("Invalid flight terrain region");
        }
        const auto found = buffers.find(region);
        const bool relative = sameView && found != buffers.end() ? found->second.eyeRelative
                                                                 : requiresEyeCoordinates(view, *region->source);
        const auto remaining = (budgetBytes - transfer.residentBytes) / sizeof(FlightTriangle);
        if (found != buffers.end() && (sameView || (!relative && !found->second.eyeRelative))) {
            if (found->second.count > remaining) {
                return SDL_SetError("Flight terrain exceeds the device budget");
            }
            next.emplace(region, found->second);
            transfer.residentBytes += found->second.count * sizeof(FlightTriangle);
            ++transfer.reusedRegions;
            continue;
        }
        const auto clipped = relative ? clipFlightRegion(view, *region) : std::vector<FlightTriangle>{};
        const auto& triangles = relative ? clipped : region->triangles;
        if (triangles.size() > remaining) {
            return SDL_SetError("Flight terrain exceeds the device budget");
        }
        FlightBuffer buffer{{}, static_cast<std::uint32_t>(triangles.size()), relative};
        if (!triangles.empty()) {
            const auto bytes = std::as_bytes(std::span(triangles));
            auto* uploaded = device::uploadVertexBuffer(device, bytes);
            if (!uploaded) {
                return false;
            }
            buffer.handle = {uploaded, [device](SDL_GPUBuffer* handle) {
                                 SDL_ReleaseGPUBuffer(device, handle);
                             }};
            transfer.uploadedBytes += bytes.size();
            transfer.residentBytes += bytes.size();
            ++transfer.uploadedRegions;
        }
        next.emplace(region, std::move(buffer));
    }
    if (native && (!comparison || !strictComparison || !nearest)) {
        nearest = makeSampler(device, SDL_GPU_COMPAREOP_INVALID);
        comparison = makeSampler(device, SDL_GPU_COMPAREOP_GREATER_OR_EQUAL);
        strictComparison = makeSampler(device, SDL_GPU_COMPAREOP_GREATER);
        if (!comparison || !strictComparison || !nearest) {
            return false;
        }
    }
    if (native && (!depth || !boundary || !interfaceTexture || depthWidth != width || depthHeight != height)) {
        auto replacement = allocateAttachment(device, width, height, false);
        auto nextBoundaryDepth = allocateAttachment(device, width, height, true);
        auto first = allocateAttachment(device, width, height, true, true);
        if (!replacement || !nextBoundaryDepth || !first) {
            return false;
        }
        interfaceTexture = std::move(first);
        depth = std::move(replacement);
        boundary = std::move(nextBoundaryDepth);
        depthWidth = width;
        depthHeight = height;
    } else if (!native) {
        interfaceTexture.reset();
        depth.reset();
        boundary.reset();
    }
    // Buffer-only preparation has no destination image to refine.
    if (format == SDL_GPU_TEXTUREFORMAT_INVALID) {
        atlas = {};
    } else if (!prepareFlightCoverageAtlas(atlas, device, format, view, terrain, transfer,
                                           budgetBytes - transfer.residentBytes)) {
        return false;
    }
    transfer.releasedRegions = buffers.size() - transfer.reusedRegions;
    if (!sameView) {
        previousView = std::make_shared<const engine::camera::FlightView>(view);
    }
    nativeBuffers.swap(nextNative);
    buffers.swap(next);
    lastTransfer = transfer;
    return true;
}
} // namespace derivean::render
