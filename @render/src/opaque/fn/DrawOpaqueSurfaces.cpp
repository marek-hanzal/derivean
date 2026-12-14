#include "opaque/fn/DrawOpaqueSurfaces.hpp"
#include <cstring>
#include <limits>
#include <memory>

namespace derivean::render {
namespace {
SDL_GPUGraphicsPipeline* createPipeline(const device::GraphicsDevice& graphics, SDL_GPUDevice* handle) {
    const auto release = [handle](SDL_GPUShader* shader) {
        SDL_ReleaseGPUShader(handle, shader);
    };
    using Shader = std::unique_ptr<SDL_GPUShader, decltype(release)>;
    const Shader vertex(graphics.createEmbeddedShader({"shader/matter/OpaqueSurface.vert", SDL_GPU_SHADERSTAGE_VERTEX}),
                        release);
    const Shader fragment(
        graphics.createEmbeddedShader({"shader/matter/OpaqueSurface.frag", SDL_GPU_SHADERSTAGE_FRAGMENT}), release);
    if (!vertex || !fragment) {
        return nullptr;
    }
    const SDL_GPUVertexBufferDescription layout{0, sizeof(OpaqueVertex), SDL_GPU_VERTEXINPUTRATE_VERTEX, 0};
    const SDL_GPUVertexAttribute attributes[]{
        {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(OpaqueVertex, clipPosition)},
        {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4, offsetof(OpaqueVertex, displayColor)}};
    SDL_GPUColorTargetDescription color{};
    color.format = graphics.swapchainFormat();
    SDL_GPUGraphicsPipelineCreateInfo description{};
    description.vertex_shader = vertex.get();
    description.fragment_shader = fragment.get();
    description.vertex_input_state = {&layout, 1, attributes, 2};
    description.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    description.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    description.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    description.rasterizer_state.enable_depth_clip = true;
    description.depth_stencil_state.enable_depth_test = true;
    description.depth_stencil_state.enable_depth_write = true;
    description.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_LESS_OR_EQUAL;
    description.target_info.color_target_descriptions = &color;
    description.target_info.num_color_targets = 1;
    description.target_info.has_depth_stencil_target = true;
    description.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    return SDL_CreateGPUGraphicsPipeline(handle, &description);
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
    auto* pipeline = graphics.acquireCachedGraphicsPipeline("matter/opaque", graphics.swapchainFormat(),
                                                            [&](SDL_GPUDevice* deviceHandle) {
                                                                return createPipeline(graphics, deviceHandle);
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

    SDL_GPUColorTargetInfo color{};
    color.texture = image;
    color.load_op = SDL_GPU_LOADOP_LOAD;
    color.store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPUDepthStencilTargetInfo depth{};
    depth.texture = depthTarget;
    depth.clear_depth = 1;
    depth.load_op = SDL_GPU_LOADOP_CLEAR;
    depth.store_op = SDL_GPU_STOREOP_DONT_CARE;
    auto* pass = SDL_BeginGPURenderPass(commands, &color, 1, &depth);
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
        const auto& rectangle = surface.viewport;
        const SDL_GPUViewport viewport{static_cast<float>(rectangle.x),
                                       static_cast<float>(rectangle.y),
                                       static_cast<float>(rectangle.w),
                                       static_cast<float>(rectangle.h),
                                       0,
                                       1};
        SDL_SetGPUViewport(pass, &viewport);
        SDL_SetGPUScissor(pass, &rectangle);
        const auto count = static_cast<Uint32>(surface.triangles.size());
        SDL_DrawGPUPrimitives(pass, count, 1, first, 0);
        first += count;
    }
    SDL_EndGPURenderPass(pass);
    return true;
}
} // namespace derivean::render
