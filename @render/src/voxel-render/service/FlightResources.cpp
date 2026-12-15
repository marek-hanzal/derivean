#include "voxel-render/service/FlightResources.hpp"
#include "device/fn/UploadDeviceResources.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "flight-coverage/schema/FlightCoverageBudget.hpp"
#include "voxel-render/constant/FlightBudget.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-render/service/VoxelBuffers.hpp"
#include <memory>
#include <span>

namespace derivean::render {
namespace {
std::shared_ptr<SDL_GPUTexture> allocateAttachment(SDL_GPUDevice* device, unsigned width, unsigned height,
                                                   SDL_GPUTextureFormat format,
                                                   decltype(&SDL_CreateGPUTexture) createTexture,
                                                   SDL_GPUTextureUsageFlags usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET |
                                                                                    SDL_GPU_TEXTUREUSAGE_SAMPLER) {
    SDL_GPUTextureCreateInfo description{};
    description.type = SDL_GPU_TEXTURETYPE_2D;
    description.format = format;
    description.usage = usage;
    description.width = width;
    description.height = height;
    description.layer_count_or_depth = 1;
    description.num_levels = 1;
    description.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return {createTexture(device, &description), [device](SDL_GPUTexture* texture) {
                if (texture) {
                    SDL_ReleaseGPUTexture(device, texture);
                }
            }};
}

std::shared_ptr<SDL_GPUSampler> makeSampler(SDL_GPUDevice* device, bool nearer = false) {
    SDL_GPUSamplerCreateInfo sampler{};
    sampler.enable_compare = nearer;
    sampler.compare_op = SDL_GPU_COMPAREOP_GREATER;
    sampler.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    sampler.address_mode_v = sampler.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    return {SDL_CreateGPUSampler(device, &sampler), [device](SDL_GPUSampler* handle) {
                if (handle) {
                    SDL_ReleaseGPUSampler(device, handle);
                }
            }};
}
} // namespace

void FlightResources::publishCoverage(bool visible) noexcept {
    if (visible) {
        publishedFootprint = std::move(preparedFootprint);
    } else {
        // A map submission cancels a pending proposal. It cannot change the
        // last flight projection, whose run and revision the planner checks.
        preparedFootprint.reset();
    }
}

void FlightResources::clear() noexcept {
    preparedFootprint.reset();
    buffers.clear();
    nativeBuffers.clear();
    previousView.reset();
    depth.reset();
    color.reset();
    interfaceTexture.reset();
    nearest.reset();
    depthWidth = depthHeight = 0;
    lastTransfer = {};
    atlas.reset();
}

bool FlightResources::allocate(SDL_GPUDevice* device, const ClippedRegions& clipped, SDL_GPUTextureFormat format,
                               decltype(&SDL_CreateGPUTexture) createTexture) {
    const bool native = !nativeBuffers.empty();
    if (native && !depth) {
        const auto target = [&](SDL_GPUTextureFormat storage) {
            return allocateAttachment(device, depthWidth, depthHeight, storage, createTexture);
        };
        depth = allocateAttachment(device, depthWidth, depthHeight, SDL_GPU_TEXTUREFORMAT_D32_FLOAT, createTexture,
                                   SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER);
        color = target(SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM);
        interfaceTexture = target(SDL_GPU_TEXTUREFORMAT_R32_FLOAT);
        if (!depth || !color || !interfaceTexture) {
            return false;
        }
    }
    if ((native || !atlas->plan.rectangles.empty()) && !nearest) {
        nearest = atlas->sampler ? atlas->sampler : makeSampler(device);
        if (!nearest) {
            return false;
        }
    }
    if (native && !atlas->plan.rectangles.empty() && !atlas->nearer) {
        atlas->nearer = makeSampler(device, true);
        if (!atlas->nearer) {
            return false;
        }
    }
    if (!atlas->plan.rectangles.empty() && !atlas->samples) {
        constexpr FlightCoverageBudget budget{};
        constexpr auto width = budget.atlasWidthPixels;
        constexpr auto height = budget.atlasHeightPixels;
        constexpr auto scale = FlightCoverageBudget::samplesPerAxis;
        atlas->samples =
            allocateAttachment(device, width, height, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, createTexture);
        atlas->depth = allocateAttachment(device, width, height, SDL_GPU_TEXTUREFORMAT_D32_FLOAT, createTexture,
                                          SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET);
        atlas->background = allocateAttachment(device, width / scale, height / scale, format, createTexture,
                                               SDL_GPU_TEXTUREUSAGE_SAMPLER);
        atlas->sampler = nearest;
        atlas->format = format;
        if (!atlas->samples || !atlas->depth || !atlas->background) {
            return false;
        }
    }
    if (!lastTransfer.uploadedPages && !lastTransfer.uploadedRegions) {
        return true;
    }
    // A failed allocation ends the pass and cancels all copies before the unpublished set is destroyed.
    std::unique_ptr<SDL_GPUCommandBuffer, decltype(&SDL_CancelGPUCommandBuffer)> commands(
        SDL_AcquireGPUCommandBuffer(device), SDL_CancelGPUCommandBuffer);
    std::unique_ptr<SDL_GPUCopyPass, decltype(&SDL_EndGPUCopyPass)> copies(
        commands ? SDL_BeginGPUCopyPass(commands.get()) : nullptr, SDL_EndGPUCopyPass);
    if (!copies) {
        return false;
    }
    for (auto& [appearance, buffer] : nativeBuffers) {
        if (!buffer) {
            auto uploaded = std::make_shared<VoxelBuffers>();
            if (!uploaded->update(device, appearance, copies.get())) {
                return false;
            }
            buffer = std::move(uploaded);
        }
    }
    for (auto& [region, buffer] : buffers) {
        if (!buffer.handle && buffer.count) {
            const auto& triangles = buffer.eyeRelative ? clipped.at(region.get()) : region->triangles;
            auto* uploaded = device::uploadVertexBuffer(device, std::as_bytes(std::span(triangles)), copies.get());
            if (!uploaded) {
                return false;
            }
            buffer.handle = {uploaded, [device](SDL_GPUBuffer* handle) {
                                 SDL_ReleaseGPUBuffer(device, handle);
                             }};
        }
    }
    copies.reset();
    return SDL_SubmitGPUCommandBuffer(commands.release());
}

bool FlightResources::reservePayload(SDL_GPUDevice* device, FlightTransfer& transfer, bool resize) {
    const auto incoming = transfer.residentBytes - transfer.retainedBytes;
    if (resize || allocationFailed || incoming > flightBudgetBytes - chargedBytes) {
        // Both SDL backends drain pending destruction after the last submitted command buffer
        // (see the SDL references in docs/credits.md). Never rely on a dropped reference alone.
        if (!SDL_WaitForGPUIdle(device)) {
            allocationFailed = true;
            return false;
        }
        chargedBytes = transfer.retainedBytes;
        transfer.waitedForRetirement = true;
    }
    chargedBytes += incoming;
    transfer.chargedBytes = chargedBytes;
    return true;
}

bool FlightResources::prepareLocal(SDL_GPUDevice* device, VoxelBuffers& standalone,
                                   const std::shared_ptr<const VoxelTerrain>& terrain) {
    if (!device || !terrain || !completeVoxelStorage(*terrain)) {
        return SDL_SetError("Invalid local terrain storage");
    }
    FlightTransfer transfer{};
    transfer.residentBytes = voxelStorageBytes(*terrain);
    if (transfer.residentBytes > flightBudgetBytes) {
        return SDL_SetError("Local terrain exceeds the device budget");
    }
    clear();
    if (standalone.retains(device, terrain)) {
        transfer.retainedBytes = transfer.residentBytes;
    } else {
        standalone.clear();
    }
    if (!reservePayload(device, transfer, false) || !standalone.update(device, terrain)) {
        allocationFailed = true;
        return false;
    }
    allocationFailed = false;
    return true;
}

bool FlightResources::update(SDL_GPUDevice* device, const FlightTerrain& terrain,
                             const engine::camera::FlightView& view, unsigned width, unsigned height,
                             SDL_GPUTextureFormat format, decltype(&SDL_CreateGPUTexture) createTexture,
                             device::GraphicsDevice* graphics) {
    FlightResources next;
    ClippedRegions clipped;
    if (!device || !next.select(*this, terrain, view, width, height, format, clipped)) {
        return false;
    }
    auto& transfer = next.lastTransfer;
    bool resize = depth && (width != depthWidth || height != depthHeight);
    if (graphics) {
        resize |= graphics->depthTexture() &&
                  (graphics->depthWidthPixels() != width || graphics->depthHeightPixels() != height);
        graphics->voxelTerrainResources().local().clear();
        graphics->releaseMismatchedDepth(width, height);
    }
    // Keep reused handles alive in next and retire only the previous publication's surplus.
    // The last submitted image has separate storage. No current draw can reference this set yet.
    clear();
    if (!reservePayload(device, transfer, resize)) {
        return false;
    }
    next.chargedBytes = chargedBytes;
    if (!next.allocate(device, clipped, format, createTexture)) {
        allocationFailed = true;
        return false;
    }
    next.publishedFootprint = std::move(publishedFootprint);
    *this = std::move(next);
    return true;
}
} // namespace derivean::render
