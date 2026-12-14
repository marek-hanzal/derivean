#include "opaque/fn/DrawOpaqueSurfaces.hpp"
#include "opaque/fn/OpaquePass.hpp"
#include <cstring>
#include <limits>
#include <memory>

namespace derivean::render {
namespace {
SDL_GPUGraphicsPipeline* createPipeline(const device::GraphicsDevice& graphics) {
    const SDL_GPUVertexBufferDescription layout{0, sizeof(OpaqueVertex), SDL_GPU_VERTEXINPUTRATE_VERTEX, 0};
    const SDL_GPUVertexAttribute attributes[]{
        {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(OpaqueVertex, clipPosition)},
        {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4, offsetof(OpaqueVertex, displayColor)}};
    return createOpaquePipeline(graphics, {"shader/matter/OpaqueSurface.vert", SDL_GPU_SHADERSTAGE_VERTEX},
                                {"shader/matter/OpaqueSurface.frag", SDL_GPU_SHADERSTAGE_FRAGMENT},
                                {&layout, 1, attributes, 2});
}

bool uploadVertices(SDL_GPUDevice* handle, SDL_GPUCommandBuffer* commands, SDL_GPUBuffer* destination, Uint32 bytes,
                    std::span<const OpaqueSurface> surfaces) {
    const SDL_GPUTransferBufferCreateInfo allocation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, bytes, 0};
    const auto release = [handle](SDL_GPUTransferBuffer* transfer) {
        SDL_ReleaseGPUTransferBuffer(handle, transfer);
    };
    const std::unique_ptr<SDL_GPUTransferBuffer, decltype(release)> transfer(
        SDL_CreateGPUTransferBuffer(handle, &allocation), release);
    if (!transfer) {
        return false;
    }
    auto* mapped = static_cast<std::byte*>(SDL_MapGPUTransferBuffer(handle, transfer.get(), false));
    if (!mapped) {
        return false;
    }
    for (const auto& surface : surfaces) {
        const auto vertices = std::as_bytes(std::span(surface.triangles));
        if (!vertices.empty()) {
            std::memcpy(mapped, vertices.data(), vertices.size());
            mapped += vertices.size();
        }
    }
    SDL_UnmapGPUTransferBuffer(handle, transfer.get());
    auto* copy = SDL_BeginGPUCopyPass(commands);
    if (!copy) {
        return false;
    }
    const SDL_GPUTransferBufferLocation source{transfer.get(), 0};
    const SDL_GPUBufferRegion region{destination, 0, bytes};
    SDL_UploadToGPUBuffer(copy, &source, &region, false);
    SDL_EndGPUCopyPass(copy);
    return true;
}
} // namespace

bool drawOpaqueSurfaces(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                        unsigned widthPixels, unsigned heightPixels, std::span<const OpaqueSurface> surfaces) {
    auto* handle = graphics.deviceHandle();
    if (!handle || !commands || !image || !widthPixels || !heightPixels) {
        return SDL_SetError("Opaque drawing needs a device, commands and an initialized target");
    }
    Uint32 bytes = 0;
    for (const auto& surface : surfaces) {
        const auto& rectangle = surface.viewport;
        if (rectangle.x < 0 || rectangle.y < 0 || rectangle.w <= 0 || rectangle.h <= 0 ||
            static_cast<unsigned>(rectangle.x) + rectangle.w > widthPixels ||
            static_cast<unsigned>(rectangle.y) + rectangle.h > heightPixels) {
            return SDL_SetError("Opaque viewport outside the target");
        }
        if (surface.triangles.size() % 3 ||
            surface.triangles.size() > (std::numeric_limits<Uint32>::max() - bytes) / sizeof(OpaqueVertex)) {
            return SDL_SetError("Incomplete triangles or opaque vertex upload over the SDL limit");
        }
        bytes += static_cast<Uint32>(surface.triangles.size() * sizeof(OpaqueVertex));
    }
    if (!bytes) {
        return true;
    }

    auto* depthTarget = graphics.prepareDepthTarget(widthPixels, heightPixels);
    auto* pipeline =
        graphics.acquireCachedGraphicsPipeline("matter/opaque", graphics.swapchainFormat(), [&](SDL_GPUDevice*) {
            return createPipeline(graphics);
        });
    if (!depthTarget || !pipeline) {
        return false;
    }

    const SDL_GPUBufferCreateInfo allocation{SDL_GPU_BUFFERUSAGE_VERTEX, bytes, 0};
    const auto release = [handle](SDL_GPUBuffer* buffer) {
        SDL_ReleaseGPUBuffer(handle, buffer);
    };
    const std::unique_ptr<SDL_GPUBuffer, decltype(release)> buffer(SDL_CreateGPUBuffer(handle, &allocation), release);
    if (!buffer || !uploadVertices(handle, commands, buffer.get(), bytes, surfaces)) {
        return false;
    }

    auto* pass = beginOpaquePass(commands, image, depthTarget);
    if (!pass) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    const SDL_GPUBufferBinding binding{buffer.get(), 0};
    SDL_BindGPUVertexBuffers(pass, 0, &binding, 1);
    Uint32 first = 0;
    for (const auto& surface : surfaces) {
        if (surface.triangles.empty()) {
            continue;
        }
        setOpaqueViewport(pass, surface.viewport);
        const auto count = static_cast<Uint32>(surface.triangles.size());
        SDL_DrawGPUPrimitives(pass, count, 1, first, 0);
        first += count;
    }
    SDL_EndGPURenderPass(pass);
    return true;
}
} // namespace derivean::render
