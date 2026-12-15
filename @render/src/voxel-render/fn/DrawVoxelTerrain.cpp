#include "voxel-render/fn/DrawVoxelTerrain.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "opaque/fn/OpaquePass.hpp"
#include "terrain-light/fn/SelectLightTriangles.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/CompositeFlightVoxels.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include "voxel-render/fn/MakeVoxelLighting.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/fn/VoxelPipeline.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-render/schema/VoxelPassCamera.hpp"
#include "voxel-view/schema/Projection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <optional>

namespace derivean::render {
namespace {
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

std::optional<FlightPassCamera> voxelCamera(const engine::camera::FlightView& view,
                                            engine::voxelGrid::VoxelIndex origin) {
    const auto anchor = engine::voxelGrid::voxelCornerMeters(origin);
    auto camera = flightPassCamera(view, anchor);
    if (!camera) {
        return std::nullopt;
    }
    // The eye remainder is common to every page. Anchor and corner are exact on this lattice,
    // even for the last vertex of an 8 m page within millimetres of the near plane.
    constexpr auto edge = engine::voxelGrid::VoxelEdgeMeters;
    const auto& eye = view.eyeMeters;
    const world::Vector3Double remainder{std::remainder(eye.coordinateX, edge), std::remainder(eye.coordinateY, edge),
                                         std::remainder(eye.coordinateZ, edge)};
    const auto lattice = world::subtractVectors(eye, remainder);
    camera->originFromEyeAndEdge = passComponents(world::subtractVectors(anchor, lattice), edge);
    camera->eyeFromLattice = passComponents(remainder, 0);
    return camera;
}

template <class Camera>
void drawFaces(SDL_GPUCommandBuffer* commands, SDL_GPURenderPass* pass, const VoxelBuffers& resources,
               const VoxelTerrain& terrain, const Camera& camera, const VoxelPassLighting& light,
               std::uint32_t offsetBytes = 0) {
    const SDL_GPUBufferBinding faceBinding{resources.faces(), offsetBytes};
    const auto materialBinding = resources.materials();
    SDL_BindGPUVertexBuffers(pass, 0, &faceBinding, 1);
    SDL_BindGPUFragmentSamplers(pass, 0, &materialBinding, 1);
    SDL_PushGPUVertexUniformData(commands, 0, &camera, sizeof(camera));
    SDL_PushGPUFragmentUniformData(commands, 0, &light, sizeof(light));
    SDL_DrawGPUPrimitives(pass, 6, static_cast<std::uint32_t>(faceCount(terrain)), 0, 0);
}

template <class Camera>
bool drawNative(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                unsigned widthPixels, unsigned heightPixels, SDL_Rect viewport,
                const std::shared_ptr<const VoxelTerrain>& terrain, const Camera& camera,
                const VoxelPassLighting& light, DepthOrder order) {
    if (!terrain->pageFaces.empty()) {
        return SDL_SetError("A packed flight page requires the composite pipeline");
    }
    auto& resources = graphics.voxelTerrainResources();
    auto* depthTarget = graphics.prepareDepthTarget(widthPixels, heightPixels);
    const auto name = order == DepthOrder::nearAtOne ? "voxel/flight" : "voxel/terrain";
    auto* pipeline = graphics.acquireCachedGraphicsPipeline(name, graphics.swapchainFormat(), [&](SDL_GPUDevice*) {
        return createVoxelPipeline(graphics, order);
    });
    if (!depthTarget || !pipeline ||
        !resources.flight().prepareLocal(graphics.deviceHandle(), resources.local(), terrain)) {
        return false;
    }
    auto* pass = beginOpaquePass(commands, image, depthTarget, order);
    if (!pass) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(pass, pipeline);
    setOpaqueViewport(pass, viewport);
    drawFaces(commands, pass, resources.local(), *terrain, camera, light);
    SDL_EndGPURenderPass(pass);
    return true;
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
    if (!faceCount(*terrain)) {
        resources.clear();
        return true;
    }

    const auto camera = makeCamera(projection, terrain->origin);
    auto light =
        makeVoxelLighting(lighting, projection.towardCamera, terrain->materialTextureHeight, LightReceiver::local);
    if (!camera || !light) {
        return SDL_SetError("Native voxel drawing requires a finite projection and valid lighting");
    }

    if (!lighting.emissionOnly) {
        selectLightTriangles(*light, terrain->lightSurfaces, engine::voxelGrid::voxelCornerMeters(terrain->origin),
                             engine::voxelGrid::voxelSpaceBox(terrain->receiverBounds));
    }
    return drawNative(graphics, commands, image, widthPixels, heightPixels, viewport, terrain, *camera, *light,
                      DepthOrder::nearAtZero);
}

bool drawFlightVoxels(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* image,
                      unsigned widthPixels, unsigned heightPixels, const engine::camera::FlightView& view,
                      const std::shared_ptr<const VoxelTerrain>& terrain, const VoxelLighting& lighting) {
    const auto viewport = flightViewport(view, widthPixels, heightPixels);
    if (!graphics.deviceHandle() || !commands || !image || !terrain || !viewport) {
        return SDL_SetError("Native flight requires ready geometry and a valid drawable viewport");
    }
    if (!faceCount(*terrain)) {
        graphics.voxelTerrainResources().clear();
        return true;
    }
    const auto camera = voxelCamera(view, terrain->origin);
    auto light = makeVoxelLighting(lighting, world::scaleVector(view.forward, -1), terrain->materialTextureHeight,
                                   LightReceiver::local);
    if (!camera || !light) {
        return SDL_SetError("Native flight requires a finite perspective projection and valid lighting");
    }
    if (!lighting.emissionOnly) {
        selectLightTriangles(*light, terrain->lightSurfaces, view.eyeMeters,
                             engine::voxelGrid::voxelSpaceBox(terrain->receiverBounds));
    }
    return drawNative(graphics, commands, image, widthPixels, heightPixels, *viewport, terrain, *camera, *light,
                      DepthOrder::nearAtOne);
}

bool recordFlightVoxels(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPURenderPass* pass,
                        unsigned widthPixels, unsigned heightPixels, const engine::camera::FlightView& view,
                        const FlightTerrain& terrain, const VoxelLighting& lighting) {
    auto& resources = graphics.voxelTerrainResources().flight();
    SDL_GPUGraphicsPipeline* full = nullptr;
    SDL_GPUGraphicsPipeline* compact = nullptr;
    SDL_GPUGraphicsPipeline* active = nullptr;
    const std::array inverseTargetSize{1.f / widthPixels, 1.f / heightPixels, 0.f, 0.f};
    const auto first = resources.firstInterface();
    SDL_PushGPUFragmentUniformData(commands, 1, inverseTargetSize.data(), sizeof(inverseTargetSize));
    const auto record = [&](const std::shared_ptr<const VoxelTerrain>& geometry) {
        if (!geometry || !faceCount(*geometry)) {
            return true;
        }
        const bool packed = !geometry->pageFaces.empty();
        auto*& pipeline = packed ? compact : full;
        if (!pipeline) {
            pipeline = graphics.acquireCachedGraphicsPipeline(packed ? "voxel/page" : "voxel/composite",
                                                              graphics.swapchainFormat(), [&](SDL_GPUDevice*) {
                                                                  return createFlightVoxelPipeline(graphics, packed);
                                                              });
            if (!pipeline) {
                return false;
            }
        }
        if (active != pipeline) {
            SDL_BindGPUGraphicsPipeline(pass, pipeline);
            SDL_BindGPUFragmentSamplers(pass, 1, &first, 1);
            active = pipeline;
        }
        const auto local = voxelCamera(view, geometry->origin);
        const auto receiver = geometry == terrain.native ? LightReceiver::local : LightReceiver::exterior;
        auto light = makeVoxelLighting(lighting, world::scaleVector(view.forward, -1), geometry->materialTextureHeight,
                                       receiver, geometry->materialTextureWidth);
        if (!local || !light) {
            return SDL_SetError("Invalid native flight page camera or material");
        }
        if (!lighting.emissionOnly && terrain.lightSurfaces) {
            selectLightTriangles(*light, *terrain.lightSurfaces, view.eyeMeters,
                                 engine::voxelGrid::voxelSpaceBox(geometry->receiverBounds));
        }
        const auto& binding = resources.pageBinding(geometry);
        drawFaces(commands, pass, *binding.buffers, *geometry, *local, *light, binding.offsetBytes);
        return true;
    };
    return record(terrain.native) && std::ranges::all_of(terrain.pages, record, &FlightPage::appearance);
}
} // namespace derivean::render
