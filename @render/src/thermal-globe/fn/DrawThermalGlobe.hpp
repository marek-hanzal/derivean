#pragma once

#include "camera/schema/CameraState.hpp"
#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"

#include <optional>

namespace derivean::render::world {

class SpaceSkyTextures;
class ThermalGlobeStorageBuffers;
struct PlanetSurfaceMap;
struct SpaceSkyLayout;

SDL_GPUGraphicsPipeline* acquireThermalGlobePipeline(const device::GraphicsDevice& graphicsDevice);

bool drawThermalGlobe(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget, SDL_GPUGraphicsPipeline* pipeline,
    const SpaceSkyTextures& skyTextures, ThermalGlobeStorageBuffers& storageBuffers,
    const engine::camera::CameraState& camera, float viewportAspectRatio, double planetRadiusMeters,
    const SpaceSkyLayout& spaceSky, std::optional<SurfaceLocationMarker> playerMarker = std::nullopt,
    const PlanetSurfaceMap* regionalMap = nullptr,
    engine::camera::OrbitalDiagnosticOverlayMode mapMode = engine::camera::OrbitalDiagnosticOverlayMode::CellArea,
    bool showRegionGrid = false);

} // namespace derivean::render::world
