#include "voxel-render/fn/DrawFlightTerrain.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "opaque/fn/OpaquePass.hpp"
#include "terrain-detail/schema/Region.hpp"
#include "voxel-render/fn/CompositeFlightVoxels.hpp"
#include "voxel-render/fn/FlightCoverageAtlas.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include "voxel-render/fn/MakeVoxelLighting.hpp"
#include "voxel-render/fn/ResolveFlightCoverage.hpp"
#include "voxel-render/fn/VoxelPipeline.hpp"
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
        {6, 0, SDL_GPU_VERTEXELEMENTFORMAT_UINT, offsetof(FlightTriangle, sourcePair)}};
    if (output == OpaqueOutput::depthOnly) {
        return createOpaquePipeline(graphics,
                                    {"shader/voxel-render/FlightSurface.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
                                    {"shader/voxel-render/FlightBoundary.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1},
                                    {&layout, 1, attributes, 7}, DepthOrder::nearAtOne, output);
    }
    const auto* fragment = output == OpaqueOutput::colorWithOwner   ? "shader/voxel-render/FlightInterface.frag"
                           : output == OpaqueOutput::linearCoverage ? "shader/voxel-render/FlightCoverage.frag"
                                                                    : "shader/voxel-render/FlightSurface.frag";
    return createOpaquePipeline(
        graphics, {"shader/voxel-render/FlightSurface.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
        {fragment, SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 1}, {&layout, 1, attributes, 7}, DepthOrder::nearAtOne, output);
}

bool drawRegion(SDL_GPUCommandBuffer* commands, SDL_GPURenderPass* pass, const engine::camera::FlightView& view,
                const std::shared_ptr<const FlightRegion>& region, const FlightResources& resources,
                const engine::camera::FlightViewport* crop = nullptr) {
    const auto& buffer = resources.buffer(region);
    if (!buffer.count) {
        return true;
    }
    auto camera = flightPassCamera(view, buffer.eyeRelative ? view.eyeMeters : region->source->originMeters);
    if (!camera) {
        return SDL_SetError("Flight region origin exceeds the current projection");
    }
    if (crop) {
        // Only X/Y change. The same Z/W and the same clipped vertex buffer
        // supply the first interface for every subsample in this rectangle.
        const auto& area = view.viewport;
        const double left = crop->leftPixels - area.leftPixels;
        const double top = crop->topPixels - area.topPixels;
        const double horizontalScale = static_cast<double>(area.widthPixels) / crop->widthPixels;
        const double verticalScale = static_cast<double>(area.heightPixels) / crop->heightPixels;
        const double horizontalOffset = (area.widthPixels - 2 * left) / crop->widthPixels - 1;
        const double verticalOffset = 1 - (area.heightPixels - 2 * top) / crop->heightPixels;
        for (unsigned axis = 0; axis < 3; ++axis) {
            camera->horizontalAndDepthSlope[axis] = static_cast<float>(
                horizontalScale * camera->horizontalAndDepthSlope[axis] + horizontalOffset * camera->forward[axis]);
            camera->verticalAndDepthOffset[axis] = static_cast<float>(
                verticalScale * camera->verticalAndDepthOffset[axis] + verticalOffset * camera->forward[axis]);
        }
    }
    const SDL_GPUBufferBinding binding{buffer.handle.get(), 0};
    SDL_BindGPUVertexBuffers(pass, 0, &binding, 1);
    SDL_PushGPUVertexUniformData(commands, 0, &*camera, sizeof(*camera));
    SDL_DrawGPUPrimitives(pass, 3, buffer.count, 0, 0);
    return true;
}

bool drawRegions(SDL_GPUCommandBuffer* commands, SDL_GPURenderPass* pass, const engine::camera::FlightView& view,
                 const FlightTerrain& terrain, const FlightResources& resources) {
    for (const auto& region : terrain.regions) {
        if (!drawRegion(commands, pass, view, region, resources)) {
            return false;
        }
    }
    return true;
}

bool drawCoverage(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                  const FlightTerrain& terrain, const VoxelPassLighting& lighting) {
    const auto& resources = graphics.voxelTerrainResources().flight();
    const auto& atlas = resources.coverage();
    if (atlas.plan.rectangles.empty()) {
        return true;
    }
    auto* pipeline = graphics.acquireCachedGraphicsPipeline(
        "flight/coverage", SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, [&](SDL_GPUDevice*) {
            return createPipeline(graphics, OpaqueOutput::linearCoverage);
        });
    if (!pipeline) {
        return false;
    }
    SDL_GPUColorTargetInfo color{};
    color.texture = atlas.samples.get();
    color.load_op = SDL_GPU_LOADOP_CLEAR;
    color.store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPUDepthStencilTargetInfo depth{};
    depth.texture = atlas.depth.get();
    depth.load_op = SDL_GPU_LOADOP_CLEAR;
    depth.store_op = SDL_GPU_STOREOP_DONT_CARE;
    auto* pass = SDL_BeginGPURenderPass(commands, &color, 1, &depth);
    if (!pass) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    SDL_PushGPUFragmentUniformData(commands, 0, &lighting, sizeof(lighting));
    for (const auto& rectangle : atlas.plan.rectangles) {
        const auto [left, top, width, height] = rectangle.atlas;
        setOpaqueViewport(
            pass, {static_cast<int>(left), static_cast<int>(top), static_cast<int>(width), static_cast<int>(height)});
        for (const auto index : rectangle.regionIndices) {
            if (!drawRegion(commands, pass, atlas.plan.view, terrain.regions[index], resources, &rectangle.drawable)) {
                SDL_EndGPURenderPass(pass);
                return false;
            }
        }
    }
    SDL_EndGPURenderPass(pass);
    return resolveFlightCoverage(graphics, commands, image, atlas);
}
} // namespace

bool prepareFlightDraw(device::GraphicsDevice& graphics, unsigned widthPixels, unsigned heightPixels,
                       const engine::camera::FlightView& view, const FlightTerrain& terrain,
                       decltype(&SDL_CreateGPUTexture) createTexture) {
    auto* handle = graphics.deviceHandle();
    if (!handle || !flightViewport(view, widthPixels, heightPixels) || view.revision != terrain.revision ||
        !flightPassCamera(view, view.eyeMeters)) {
        return SDL_SetError("Flight draw requires a valid projection, viewport and matching committed revision");
    }
    auto& resources = graphics.voxelTerrainResources();
    return resources.flight().update(handle, terrain, view, widthPixels, heightPixels, graphics.swapchainFormat(),
                                     createTexture, &graphics) &&
           graphics.prepareDepthTarget(widthPixels, heightPixels, createTexture);
}

bool drawFlightTerrain(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                       unsigned widthPixels, unsigned heightPixels, const engine::camera::FlightView& view,
                       const FlightTerrain& terrain, const VoxelLighting& lighting) {
    return prepareFlightDraw(graphics, widthPixels, heightPixels, view, terrain) &&
           recordFlightDraw(graphics, commands, image, widthPixels, heightPixels, view, terrain, lighting);
}

bool recordFlightDraw(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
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
    auto* depthTarget = graphics.depthTexture();
    if (!depthTarget || graphics.depthWidthPixels() != widthPixels || graphics.depthHeightPixels() != heightPixels ||
        !captureFlightBackground(commands, image, resources.flight().coverage())) {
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
        const bool recorded = drawRegions(commands, depthPass, view, terrain, resources.flight()) &&
                              recordFlightVoxels(graphics, commands, depthPass, FlightVoxelPass::boundary, widthPixels,
                                                 heightPixels, view, terrain, lighting);
        SDL_EndGPURenderPass(depthPass);
        if (!recorded) {
            return false;
        }
        auto* nativePass = beginOpaquePass(commands, image, resources.flight().nativeDepth(), DepthOrder::nearAtOne);
        if (!nativePass) {
            return false;
        }
        setOpaqueViewport(nativePass, *viewport);
        const bool composited = recordFlightVoxels(graphics, commands, nativePass, FlightVoxelPass::composite,
                                                   widthPixels, heightPixels, view, terrain, lighting);
        SDL_EndGPURenderPass(nativePass);
        if (!composited) {
            return false;
        }
    }
    return drawCoverage(graphics, commands, image, terrain, *light);
}
} // namespace derivean::render
