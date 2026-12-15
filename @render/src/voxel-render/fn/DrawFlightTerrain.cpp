#include "voxel-render/fn/DrawFlightTerrain.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "opaque/fn/OpaquePass.hpp"
#include "terrain-detail/schema/Region.hpp"
#include "terrain-light/fn/SelectLightTriangles.hpp"
#include "voxel-render/fn/CompositeFlightVoxels.hpp"
#include "voxel-render/fn/FlightCoverageAtlas.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include "voxel-render/fn/MakeVoxelLighting.hpp"
#include "voxel-render/fn/ResolveFlightCoverage.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::render {
namespace {
SDL_GPUGraphicsPipeline* createPipeline(const device::GraphicsDevice& graphics,
                                        const device::ShaderLoadSpecification& fragment, OpaqueOutput output) {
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
    return createOpaquePipeline(graphics,
                                {"shader/voxel-render/FlightSurface.vert", SDL_GPU_SHADERSTAGE_VERTEX, 0, 0, 1},
                                fragment, {&layout, 1, attributes, 7}, DepthOrder::nearAtOne, output);
}

bool drawRegion(SDL_GPUCommandBuffer* commands, SDL_GPURenderPass* pass, const engine::camera::FlightView& view,
                const std::shared_ptr<const FlightRegion>& region, const FlightResources& resources,
                VoxelPassLighting* lighting, std::span<const LightSurface> surfaces,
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
    if (lighting && !surfaces.empty()) {
        selectLightTriangles(*lighting, surfaces, view.eyeMeters, region->source->bounds);
        SDL_PushGPUFragmentUniformData(commands, 0, lighting, sizeof(*lighting));
    }
    const SDL_GPUBufferBinding binding{buffer.handle.get(), 0};
    SDL_BindGPUVertexBuffers(pass, 0, &binding, 1);
    SDL_PushGPUVertexUniformData(commands, 0, &*camera, sizeof(*camera));
    SDL_DrawGPUPrimitives(pass, 3, buffer.count, 0, 0);
    return true;
}

bool drawRegions(SDL_GPUCommandBuffer* commands, SDL_GPURenderPass* pass, const engine::camera::FlightView& view,
                 const FlightTerrain& terrain, const FlightResources& resources, VoxelPassLighting* lighting = nullptr,
                 std::span<const LightSurface> surfaces = {}) {
    for (const auto& region : terrain.regions) {
        if (!drawRegion(commands, pass, view, region, resources, lighting, surfaces)) {
            return false;
        }
    }
    return true;
}

bool drawCoverage(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                  const FlightTerrain& terrain, VoxelPassLighting& lighting, std::span<const LightSurface> surfaces) {
    const auto& resources = graphics.voxelTerrainResources().flight();
    const auto& atlas = resources.coverage();
    if (atlas.plan.rectangles.empty()) {
        return true;
    }
    const auto first = resources.firstInterface();
    const device::ShaderLoadSpecification fragment =
        first.texture ? device::ShaderLoadSpecification{"shader/voxel-render/FlightNativeCoverage.frag",
                                                        SDL_GPU_SHADERSTAGE_FRAGMENT, 2, 0, 2}
                      : device::ShaderLoadSpecification{"shader/voxel-render/FlightCoverage.frag",
                                                        SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 1};
    auto* pipeline = graphics.acquireCachedGraphicsPipeline(
        fragment.resourcePath, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, [&](SDL_GPUDevice*) {
            return createPipeline(graphics, fragment, OpaqueOutput::linearCoverage);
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
    if (first.texture) {
        const SDL_GPUTextureSamplerBinding bindings[]{first, {resources.nativeDepth(), atlas.nearer.get()}};
        SDL_BindGPUFragmentSamplers(pass, 0, bindings, 2);
    }
    for (const auto& rectangle : atlas.plan.rectangles) {
        const auto [left, top, width, height] = rectangle.atlas;
        if (first.texture) {
            const std::array mapping{rectangle.drawable.leftPixels - left * 0.25f,
                                     rectangle.drawable.topPixels - top * 0.25f, 1.f / graphics.depthWidthPixels(),
                                     1.f / graphics.depthHeightPixels()};
            SDL_PushGPUFragmentUniformData(commands, 1, mapping.data(), sizeof(mapping));
        }
        setOpaqueViewport(
            pass, {static_cast<int>(left), static_cast<int>(top), static_cast<int>(width), static_cast<int>(height)});
        for (const auto index : rectangle.regionIndices) {
            if (!drawRegion(commands, pass, atlas.plan.view, terrain.regions[index], resources, &lighting, surfaces,
                            &rectangle.drawable)) {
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
    auto light = makeVoxelLighting(lighting, world::scaleVector(view.forward, -1), 1, LightReceiver::exterior);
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
    const auto& flight = resources.flight();
    const auto first = flight.firstInterface();
    const auto pipeline = [&](const device::ShaderLoadSpecification& shader, OpaqueOutput output) {
        return graphics.acquireCachedGraphicsPipeline(shader.resourcePath, graphics.swapchainFormat(),
                                                      [&](SDL_GPUDevice*) {
                                                          return createPipeline(graphics, shader, output);
                                                      });
    };
    auto* exterior =
        pipeline({first.texture ? "shader/voxel-render/FlightInterface.frag" : "shader/voxel-render/FlightSurface.frag",
                  SDL_GPU_SHADERSTAGE_FRAGMENT, 0, 0, 1},
                 first.texture ? OpaqueOutput::colorWithOwner : OpaqueOutput::colorAndDepth);
    if (!exterior) {
        return false;
    }
    auto* pass = beginOpaquePass(commands, image, depthTarget, DepthOrder::nearAtOne, first.texture);
    if (!pass) {
        return false;
    }
    setOpaqueViewport(pass, *viewport);
    SDL_BindGPUGraphicsPipeline(pass, exterior);
    SDL_PushGPUFragmentUniformData(commands, 0, &*light, sizeof(*light));
    const auto surfaces = !lighting.emissionOnly && terrain.lightSurfaces
                              ? std::span<const LightSurface>(*terrain.lightSurfaces)
                              : std::span<const LightSurface>{};
    const bool shaded = drawRegions(commands, pass, view, terrain, flight, &*light, surfaces);
    SDL_EndGPURenderPass(pass);
    if (!shaded || !first.texture) {
        return shaded && drawCoverage(graphics, commands, image, terrain, *light, surfaces);
    }

    // One depth competition. Start at the second physical crossing, then let
    // the nearest wall of the first layer decide whether native color wins.
    auto* boundary = pipeline({"shader/voxel-render/FlightBoundary.frag", SDL_GPU_SHADERSTAGE_FRAGMENT, 1, 0, 1},
                              OpaqueOutput::nativeColor);
    if (!boundary) {
        return false;
    }
    pass = beginOpaquePass(commands, flight.nativeColor(), flight.nativeDepth(), DepthOrder::nearAtOne, nullptr,
                           SDL_GPU_LOADOP_CLEAR);
    if (!pass) {
        return false;
    }
    const std::array dimensions{1.f / widthPixels, 1.f / heightPixels, 0.f, 0.f};
    setOpaqueViewport(pass, *viewport);
    SDL_BindGPUGraphicsPipeline(pass, boundary);
    SDL_BindGPUFragmentSamplers(pass, 0, &first, 1);
    SDL_PushGPUFragmentUniformData(commands, 0, dimensions.data(), sizeof(dimensions));
    const bool combined =
        drawRegions(commands, pass, view, terrain, flight) &&
        recordFlightVoxels(graphics, commands, pass, widthPixels, heightPixels, view, terrain, lighting);
    SDL_EndGPURenderPass(pass);
    return combined &&
           resolveFlightVoxels(graphics, commands, image, *viewport, {flight.nativeColor(), first.sampler},
                               dimensions) &&
           drawCoverage(graphics, commands, image, terrain, *light, surfaces);
}
} // namespace derivean::render
