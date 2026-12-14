#include "voxel-render/fn/DrawVoxelTerrain.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/constant/VoxelTextureLayout.hpp"
#include "voxel-render/schema/VoxelPassCamera.hpp"
#include "voxel-render/schema/VoxelPassLighting.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include "voxel-view/schema/Projection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <limits>
#include <optional>

namespace derivean::render {
namespace {
SDL_GPUGraphicsPipeline* createPipeline(const device::GraphicsDevice& graphics, SDL_GPUDevice* handle) {
    const auto release = [handle](SDL_GPUShader* shader) {
        SDL_ReleaseGPUShader(handle, shader);
    };
    using Shader = std::unique_ptr<SDL_GPUShader, decltype(release)>;
    const Shader vertex(
        graphics.createEmbeddedShader({"shader/voxel-render/VoxelTerrain.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1}),
        release);
    const Shader fragment(
        graphics.createEmbeddedShader({"shader/voxel-render/VoxelTerrain.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1}),
        release);
    if (!vertex || !fragment) {
        return nullptr;
    }
    const SDL_GPUVertexBufferDescription layout{0, sizeof(VoxelFaceInstance), SDL_GPU_VERTEXINPUTRATE_INSTANCE, 0};
    const SDL_GPUVertexAttribute attributes[]{
        {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(VoxelFaceInstance, lowerCornerMeters)},
        {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_UINT, offsetof(VoxelFaceInstance, faceAndMaterial)}};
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

std::array<float, 4> components(world::Vector3Double vector, double scalar) {
    return {static_cast<float>(vector.coordinateX), static_cast<float>(vector.coordinateY),
            static_cast<float>(vector.coordinateZ), static_cast<float>(scalar)};
}

bool finite(std::array<float, 4> vector) {
    return std::ranges::all_of(vector, [](float channel) {
        return std::isfinite(channel);
    });
}

std::optional<VoxelPassCamera> makeCamera(const engine::voxelView::Projection& projection,
                                          engine::voxelGrid::VoxelIndex origin) {
    if (!(projection.widthMeters > 0) || !(projection.heightMeters > 0) || !(projection.depthMeters > 0) ||
        !std::isfinite(projection.widthMeters) || !std::isfinite(projection.heightMeters) ||
        !std::isfinite(projection.depthMeters)) {
        return std::nullopt;
    }
    const auto anchor = engine::voxelGrid::voxelCornerMeters(origin);
    const auto focusOffset =
        world::addVectors(world::subtractVectors(projection.originMeters, anchor), projection.centerRelativeMeters);
    // Keep the convention of voxelView::clipRelativePosition, with translation completed in binary64.
    VoxelPassCamera camera{components(focusOffset, engine::voxelGrid::VoxelEdgeMeters),
                           components(world::scaleVector(projection.right, 2 / projection.widthMeters), 0),
                           components(world::scaleVector(projection.up, 2 / projection.heightMeters), 0),
                           components(world::scaleVector(projection.towardCamera, -1 / projection.depthMeters), 0.5)};
    if (!finite(camera.focusOffsetAndVoxelEdge) || !finite(camera.horizontalClip) || !finite(camera.verticalClip) ||
        !finite(camera.depthClip)) {
        return std::nullopt;
    }
    return camera;
}

std::optional<VoxelPassLighting> makeLighting(const VoxelLighting& light, world::Vector3Double towardCamera,
                                              std::uint32_t textureHeight) {
    const double lightLength = world::computeVectorLength(light.towardLight);
    // Leave room for the narrowest normalized specular lobe and the independent signed S04 emission.
    if (!(lightLength > 0) || !std::isfinite(lightLength) || !(light.irradianceWattsPerSquareMeter >= 0) ||
        light.irradianceWattsPerSquareMeter > std::numeric_limits<float>::max() / 64 ||
        !(light.halfResponseWattsPerSquareMeterSteradian >= std::numeric_limits<float>::min()) ||
        light.halfResponseWattsPerSquareMeterSteradian > std::numeric_limits<float>::max() || !textureHeight) {
        return std::nullopt;
    }
    VoxelPassLighting lighting{
        components(world::scaleVector(light.towardLight, 1 / lightLength), light.irradianceWattsPerSquareMeter),
        {static_cast<float>(light.halfResponseWattsPerSquareMeterSteradian), static_cast<float>(VoxelTextureWidth),
         1.0f / static_cast<float>(textureHeight), 0},
        components(towardCamera, 0)};
    if (!finite(lighting.towardCamera)) {
        return std::nullopt;
    }
    return lighting;
}

bool validViewport(SDL_Rect viewport, unsigned widthPixels, unsigned heightPixels,
                   const engine::voxelView::Projection& projection) {
    return viewport.x >= 0 && viewport.y >= 0 && viewport.w > 0 && viewport.h > 0 &&
           static_cast<unsigned>(viewport.x) + viewport.w <= widthPixels &&
           static_cast<unsigned>(viewport.y) + viewport.h <= heightPixels &&
           static_cast<unsigned>(viewport.w) == projection.widthPixels &&
           static_cast<unsigned>(viewport.h) == projection.heightPixels;
}
} // namespace

bool drawVoxelTerrain(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                      unsigned widthPixels, unsigned heightPixels, SDL_Rect viewport,
                      const std::shared_ptr<const VoxelTerrain>& terrain,
                      const engine::voxelView::Projection& projection, const VoxelLighting& lighting) {
    auto* handle = graphics.deviceHandle();
    if (!handle || !commands || !image || !terrain || !validViewport(viewport, widthPixels, heightPixels, projection)) {
        return SDL_SetError(
            "Native voxel drawing requires ready geometry, a target and the projection's exact viewport");
    }
    auto& resources = graphics.voxelTerrainResources();
    if (terrain->faces.empty()) {
        resources.clear();
        return true;
    }

    const auto camera = makeCamera(projection, terrain->origin);
    const auto light = makeLighting(lighting, projection.towardCamera, terrain->materialTextureHeight);
    if (!camera || !light) {
        return SDL_SetError("Native voxel drawing requires a finite projection and valid lighting");
    }

    auto* depthTarget = graphics.prepareDepthTarget(widthPixels, heightPixels);
    auto* pipeline = graphics.acquireCachedGraphicsPipeline("voxel/terrain", graphics.swapchainFormat(),
                                                            [&](SDL_GPUDevice* deviceHandle) {
                                                                return createPipeline(graphics, deviceHandle);
                                                            });
    if (!depthTarget || !pipeline || !resources.update(handle, terrain)) {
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
    const SDL_GPUBufferBinding faceBinding{resources.faces(), 0};
    const auto materialBinding = resources.materials();
    SDL_BindGPUVertexBuffers(pass, 0, &faceBinding, 1);
    SDL_BindGPUFragmentSamplers(pass, 0, &materialBinding, 1);
    SDL_PushGPUVertexUniformData(commands, 0, &*camera, sizeof(*camera));
    SDL_PushGPUFragmentUniformData(commands, 0, &*light, sizeof(*light));
    const SDL_GPUViewport targetViewport{static_cast<float>(viewport.x),
                                         static_cast<float>(viewport.y),
                                         static_cast<float>(viewport.w),
                                         static_cast<float>(viewport.h),
                                         0,
                                         1};
    SDL_SetGPUViewport(pass, &targetViewport);
    SDL_SetGPUScissor(pass, &viewport);
    SDL_DrawGPUPrimitives(pass, 6, static_cast<std::uint32_t>(terrain->faces.size()), 0, 0);
    SDL_EndGPURenderPass(pass);
    return true;
}
} // namespace derivean::render
