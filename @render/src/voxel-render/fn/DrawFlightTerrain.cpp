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
SDL_GPUGraphicsPipeline* createPipeline(const device::GraphicsDevice& graphics, OpaqueOutput output) {
    const SDL_GPUVertexBufferDescription layout{0, sizeof(FlightTriangle), SDL_GPU_VERTEXINPUTRATE_INSTANCE, 0};
    constexpr unsigned cornerBytes = sizeof(std::array<float, 3>);
    const SDL_GPUVertexAttribute attributes[]{
        {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(FlightTriangle, cornersMeters)},
        {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(FlightTriangle, cornersMeters) + cornerBytes},
        {2, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(FlightTriangle, cornersMeters) + 2 * cornerBytes},
        {3, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, offsetof(FlightTriangle, outward)},
        {4, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4, offsetof(FlightTriangle, material)},
        {5, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT4,
         offsetof(FlightTriangle, material) + offsetof(VoxelMaterialTexture, emissionAndGloss)},
        {6, 0, SDL_GPU_VERTEXELEMENTFORMAT_UINT, offsetof(FlightTriangle, sourcePoint)}};
    if (output == OpaqueOutput::depthOnly) {
        return createOpaquePipeline(graphics,
                                    {"shader/voxel-render/FlightSurface.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
                                    {"shader/voxel-render/FlightBoundary.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1},
                                    {&layout, 1, attributes, 7}, DepthOrder::nearAtOne, output);
    }
    const auto* fragment = output == OpaqueOutput::colorWithOwner ? "shader/voxel-render/FlightInterface.frag"
                                                                  : "shader/voxel-render/FlightSurface.frag";
    return createOpaquePipeline(
        graphics, {"shader/voxel-render/FlightSurface.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
        {fragment, SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 1}, {&layout, 1, attributes, 7}, DepthOrder::nearAtOne, output);
}

bool drawRegions(SDL_GPUCommandBuffer* commands, SDL_GPURenderPass* pass, const engine::camera::FlightView& view,
                 const FlightTerrain& terrain, const FlightResources& resources) {
    for (const auto& region : terrain.regions) {
        const auto& buffer = resources.buffer(region);
        if (!buffer.count) {
            continue;
        }
        const auto camera = flightPassCamera(view, buffer.eyeRelative ? view.eyeMeters : region->source->originMeters);
        if (!camera) {
            return SDL_SetError("Flight region origin exceeds the current projection");
        }
        const SDL_GPUBufferBinding binding{buffer.handle.get(), 0};
        SDL_BindGPUVertexBuffers(pass, 0, &binding, 1);
        SDL_PushGPUVertexUniformData(commands, 0, &*camera, sizeof(*camera));
        SDL_DrawGPUPrimitives(pass, 3, buffer.count, 0, 0);
    }
    return true;
}
} // namespace

bool drawFlightTerrain(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                       unsigned widthPixels, unsigned heightPixels, const engine::camera::FlightView& view,
                       const FlightTerrain& terrain, const VoxelLighting& lighting) {
    const auto viewport = flightViewport(view, widthPixels, heightPixels);
    const auto light = makeVoxelLighting(lighting, world::scaleVector(view.forward, -1), 1, LightReceiver::exterior);
    auto* handle = graphics.deviceHandle();
    if (!handle || !commands || !image || !viewport || !light || view.revision != terrain.revision ||
        !flightPassCamera(view, view.eyeMeters)) {
        return SDL_SetError("Flight draw requires a valid projection, viewport and matching committed revision");
    }
    auto& resources = graphics.voxelTerrainResources();
    resources.local().clear();
    auto* depthTarget = graphics.prepareDepthTarget(widthPixels, heightPixels);
    if (!depthTarget || !resources.flight().update(handle, terrain, view, widthPixels, heightPixels)) {
        return false;
    }
    const auto first = resources.flight().firstInterface();
    auto* pipeline = graphics.acquireCachedGraphicsPipeline(
        first.texture ? "flight/interface" : "flight/exterior", graphics.swapchainFormat(), [&](SDL_GPUDevice*) {
            return createPipeline(graphics, first.texture ? OpaqueOutput::colorWithOwner : OpaqueOutput::colorAndDepth);
        });
    if (!pipeline) {
        return false;
    }
    auto* pass = beginOpaquePass(commands, image, depthTarget, DepthOrder::nearAtOne, first.texture);
    if (!pass) {
        return false;
    }
    setOpaqueViewport(pass, *viewport);
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    SDL_PushGPUFragmentUniformData(commands, 0, &*light, sizeof(*light));
    if (!drawRegions(commands, pass, view, terrain, resources.flight())) {
        SDL_EndGPURenderPass(pass);
        return false;
    }
    SDL_EndGPURenderPass(pass);
    if (auto* boundary = resources.flight().nextBoundary()) {
        auto* peel =
            graphics.acquireCachedGraphicsPipeline("flight/boundary", graphics.swapchainFormat(), [&](SDL_GPUDevice*) {
                return createPipeline(graphics, OpaqueOutput::depthOnly);
            });
        if (!peel) {
            return false;
        }
        auto* depthPass = beginOpaquePass(commands, nullptr, boundary, DepthOrder::nearAtOne);
        if (!depthPass) {
            return false;
        }
        setOpaqueViewport(depthPass, *viewport);
        SDL_BindGPUGraphicsPipeline(depthPass, peel);
        SDL_BindGPUFragmentSamplers(depthPass, 0, &first, 1);
        const std::array dimensions{1.f / widthPixels, 1.f / heightPixels, 0.f, 0.f};
        SDL_PushGPUFragmentUniformData(commands, 0, dimensions.data(), sizeof(dimensions));
        const bool recorded = drawRegions(commands, depthPass, view, terrain, resources.flight());
        SDL_EndGPURenderPass(depthPass);
        if (!recorded) {
            return false;
        }
    }
    return compositeFlightVoxels(graphics, commands, image, widthPixels, heightPixels, view, terrain, lighting);
}
} // namespace derivean::render
