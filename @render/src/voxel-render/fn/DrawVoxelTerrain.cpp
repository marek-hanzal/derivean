#include "voxel-render/fn/DrawVoxelTerrain.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "opaque/fn/OpaquePass.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/CompositeFlightVoxels.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include "voxel-render/fn/MakeVoxelLighting.hpp"
#include "voxel-render/schema/VoxelPassCamera.hpp"
#include "voxel-render/schema/VoxelTerrain.hpp"
#include "voxel-view/schema/Projection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <optional>

namespace derivean::render {
namespace {
SDL_GPUGraphicsPipeline* createPipeline(const device::GraphicsDevice& graphics, DepthOrder order, bool composite) {
    const SDL_GPUVertexBufferDescription layout{0, sizeof(VoxelFaceInstance), SDL_GPU_VERTEXINPUTRATE_INSTANCE, 0};
    const SDL_GPUVertexAttribute attributes[]{
        {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(VoxelFaceInstance, lowerCornerMeters)},
        {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_UINT, offsetof(VoxelFaceInstance, faceAndMaterial)}};
    // The clipping plane can start inside matter. Keep the two-sided boundary used by the Jolt picking ray.
    if (composite) {
        return createOpaquePipeline(
            graphics, {"shader/voxel-render/FlightVoxel.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
            {"shader/voxel-render/CompositeFlightVoxel.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 2},
            {&layout, 1, attributes, 2}, order);
    }
    if (order == DepthOrder::nearAtOne) {
        return createOpaquePipeline(graphics,
                                    {"shader/voxel-render/FlightVoxel.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
                                    {"shader/voxel-render/FlightVoxel.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1},
                                    {&layout, 1, attributes, 2}, order);
    }
    return createOpaquePipeline(
        graphics, {"shader/voxel-render/VoxelTerrain.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
        {"shader/voxel-render/VoxelTerrain.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1}, {&layout, 1, attributes, 2});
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
    VoxelPassCamera camera{
        passComponents(focusOffset, engine::voxelGrid::VoxelEdgeMeters),
        passComponents(world::scaleVector(projection.right, 2 / projection.widthMeters), 0),
        passComponents(world::scaleVector(projection.up, 2 / projection.heightMeters), 0),
        passComponents(world::scaleVector(projection.towardCamera, -1 / projection.depthMeters), 0.5)};
    if (!finiteComponents(camera.focusOffsetAndVoxelEdge) || !finiteComponents(camera.horizontalClip) ||
        !finiteComponents(camera.verticalClip) || !finiteComponents(camera.depthClip)) {
        return std::nullopt;
    }
    return camera;
}

bool validViewport(SDL_Rect viewport, unsigned widthPixels, unsigned heightPixels,
                   const engine::voxelView::Projection& projection) {
    return viewport.x >= 0 && viewport.y >= 0 && viewport.w > 0 && viewport.h > 0 &&
           static_cast<unsigned>(viewport.x) + viewport.w <= widthPixels &&
           static_cast<unsigned>(viewport.y) + viewport.h <= heightPixels &&
           static_cast<unsigned>(viewport.w) == projection.widthPixels &&
           static_cast<unsigned>(viewport.h) == projection.heightPixels;
}

template <class Camera>
bool drawNative(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                unsigned widthPixels, unsigned heightPixels, SDL_Rect viewport,
                const std::shared_ptr<const VoxelTerrain>& terrain, const Camera& camera,
                const VoxelPassLighting& light, DepthOrder order, const std::array<float, 4>* comparison = nullptr) {
    auto& resources = graphics.voxelTerrainResources();
    auto* depthTarget =
        comparison ? resources.flight().nativeDepth() : graphics.prepareDepthTarget(widthPixels, heightPixels);
    const auto name = comparison                       ? "voxel/composite"
                      : order == DepthOrder::nearAtOne ? "voxel/flight"
                                                       : "voxel/terrain";
    auto* pipeline = graphics.acquireCachedGraphicsPipeline(name, graphics.swapchainFormat(), [&](SDL_GPUDevice*) {
        return createPipeline(graphics, order, comparison != nullptr);
    });
    if (!depthTarget || !pipeline ||
        !(comparison ? resources.updateNative(graphics.deviceHandle(), terrain)
                     : resources.update(graphics.deviceHandle(), terrain))) {
        return false;
    }

    auto* pass = beginOpaquePass(commands, image, depthTarget, order);
    if (!pass) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    const SDL_GPUBufferBinding faceBinding{resources.faces(), 0};
    const auto materialBinding = resources.materials();
    SDL_BindGPUVertexBuffers(pass, 0, &faceBinding, 1);
    SDL_BindGPUFragmentSamplers(pass, 0, &materialBinding, 1);
    if (comparison) {
        const SDL_GPUTextureSamplerBinding exterior{graphics.depthTexture(), resources.flight().comparisonSampler()};
        SDL_BindGPUFragmentSamplers(pass, 1, &exterior, 1);
        SDL_PushGPUFragmentUniformData(commands, 1, comparison, sizeof(*comparison));
    }
    SDL_PushGPUVertexUniformData(commands, 0, &camera, sizeof(camera));
    SDL_PushGPUFragmentUniformData(commands, 0, &light, sizeof(light));
    setOpaqueViewport(pass, viewport);
    SDL_DrawGPUPrimitives(pass, 6, static_cast<std::uint32_t>(terrain->faces.size()), 0, 0);
    SDL_EndGPURenderPass(pass);
    return true;
}

bool drawPerspective(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                     unsigned widthPixels, unsigned heightPixels, const engine::camera::FlightView& view,
                     const std::shared_ptr<const VoxelTerrain>& terrain, const VoxelLighting& lighting,
                     bool composite) {
    const auto viewport = flightViewport(view, widthPixels, heightPixels);
    if (!graphics.deviceHandle() || !commands || !image || !terrain || !viewport) {
        return SDL_SetError("Native flight requires ready geometry and a valid drawable viewport");
    }
    if (terrain->faces.empty()) {
        graphics.voxelTerrainResources().clear();
        return true;
    }
    const auto camera = flightPassCamera(view, engine::voxelGrid::voxelCornerMeters(terrain->origin));
    auto light = makeVoxelLighting(lighting, world::scaleVector(view.forward, -1), terrain->materialTextureHeight);
    if (!camera || !light) {
        return SDL_SetError("Native flight requires a finite perspective projection and valid lighting");
    }
    if (composite) {
        light->towardCamera[3] = static_cast<float>(std::sqrt(3.) * engine::voxelGrid::VoxelEdgeMeters);
        const std::array comparison{1.f / widthPixels, 1.f / heightPixels, camera->horizontalAndDepthSlope[3],
                                    camera->verticalAndDepthOffset[3]};
        return drawNative(graphics, commands, image, widthPixels, heightPixels, *viewport, terrain, *camera, *light,
                          DepthOrder::nearAtOne, &comparison);
    }
    return drawNative(graphics, commands, image, widthPixels, heightPixels, *viewport, terrain, *camera, *light,
                      DepthOrder::nearAtOne);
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
    const auto light = makeVoxelLighting(lighting, projection.towardCamera, terrain->materialTextureHeight);
    if (!camera || !light) {
        return SDL_SetError("Native voxel drawing requires a finite projection and valid lighting");
    }

    return drawNative(graphics, commands, image, widthPixels, heightPixels, viewport, terrain, *camera, *light,
                      DepthOrder::nearAtZero);
}

bool drawFlightVoxels(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                      unsigned widthPixels, unsigned heightPixels, const engine::camera::FlightView& view,
                      const std::shared_ptr<const VoxelTerrain>& terrain, const VoxelLighting& lighting) {
    return drawPerspective(graphics, commands, image, widthPixels, heightPixels, view, terrain, lighting, false);
}

bool compositeFlightVoxels(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                           unsigned widthPixels, unsigned heightPixels, const engine::camera::FlightView& view,
                           const std::shared_ptr<const VoxelTerrain>& terrain, const VoxelLighting& lighting) {
    return drawPerspective(graphics, commands, image, widthPixels, heightPixels, view, terrain, lighting, true);
}
} // namespace derivean::render
