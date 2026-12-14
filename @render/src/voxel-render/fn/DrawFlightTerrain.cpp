#include "voxel-render/fn/DrawFlightTerrain.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "opaque/fn/OpaquePass.hpp"
#include "terrain-detail/schema/Region.hpp"
#include "voxel-render/fn/CompositeFlightVoxels.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include "voxel-render/fn/MakeVoxelLighting.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::render {
namespace {
SDL_GPUGraphicsPipeline* createPipeline(const device::GraphicsDevice& graphics) {
    const SDL_GPUVertexBufferDescription layout{0, sizeof(FlightTriangle), SDL_GPU_VERTEXINPUTRATE_INSTANCE, 0};
    constexpr unsigned cornerBytes = sizeof(std::array<float, 3>);
    const SDL_GPUVertexAttribute attributes[]{
        {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(FlightTriangle, cornersMeters)},
        {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(FlightTriangle, cornersMeters) + cornerBytes},
        {2, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(FlightTriangle, cornersMeters) + 2 * cornerBytes},
        {3, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(FlightTriangle, outward)},
        {4, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4, offsetof(FlightTriangle, material)},
        {5, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4,
         offsetof(FlightTriangle, material) + offsetof(VoxelMaterialTexture, emissionAndGloss)}};
    return createOpaquePipeline(graphics,
                                {"shader/voxel-render/FlightSurface.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
                                {"shader/voxel-render/FlightSurface.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 1},
                                {&layout, 1, attributes, 6}, DepthOrder::nearAtOne);
}
} // namespace

bool drawFlightTerrain(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                       unsigned widthPixels, unsigned heightPixels, const engine::camera::FlightView& view,
                       const FlightTerrain& terrain, const VoxelLighting& lighting) {
    const auto viewport = flightViewport(view, widthPixels, heightPixels);
    const auto light = makeVoxelLighting(lighting, world::scaleVector(view.forward, -1), 1);
    auto* handle = graphics.deviceHandle();
    if (!handle || !commands || !image || !viewport || !light || view.revision != terrain.revision ||
        !flightPassCamera(view, view.eyeMeters)) {
        return SDL_SetError("Flight draw requires a valid projection, viewport and matching committed revision");
    }
    auto& resources = graphics.voxelTerrainResources();
    const bool native = terrain.native && !terrain.native->faces.empty();
    auto* depthTarget = graphics.prepareDepthTarget(widthPixels, heightPixels);
    auto* pipeline =
        graphics.acquireCachedGraphicsPipeline("flight/exterior", graphics.swapchainFormat(), [&](SDL_GPUDevice*) {
            return createPipeline(graphics);
        });
    if (!depthTarget || !pipeline || !resources.flight().update(handle, terrain, view, widthPixels, heightPixels) ||
        !resources.updateNative(handle, terrain.native)) {
        return false;
    }
    auto* pass = beginOpaquePass(commands, image, depthTarget, DepthOrder::nearAtOne);
    if (!pass) {
        return false;
    }
    setOpaqueViewport(pass, *viewport);
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    SDL_PushGPUFragmentUniformData(commands, 0, &*light, sizeof(*light));
    for (const auto& region : terrain.regions) {
        const auto& buffer = resources.flight().buffer(region);
        if (!buffer.count) {
            continue;
        }
        const auto camera = flightPassCamera(view, buffer.eyeRelative ? view.eyeMeters : region->source->originMeters);
        if (!camera) {
            SDL_EndGPURenderPass(pass);
            return SDL_SetError("Flight region origin exceeds the current projection");
        }
        const SDL_GPUBufferBinding binding{buffer.handle.get(), 0};
        SDL_BindGPUVertexBuffers(pass, 0, &binding, 1);
        SDL_PushGPUVertexUniformData(commands, 0, &*camera, sizeof(*camera));
        SDL_DrawGPUPrimitives(pass, 3, buffer.count, 0, 0);
    }
    SDL_EndGPURenderPass(pass);
    return !native ||
           compositeFlightVoxels(graphics, commands, image, widthPixels, heightPixels, view, terrain.native, lighting);
}
} // namespace derivean::render
