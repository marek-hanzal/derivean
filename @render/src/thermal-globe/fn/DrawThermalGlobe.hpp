#pragma once

#include "camera/type/CameraState.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"

#include <optional>

namespace derivean::render::world {

class SpaceSkyTextures;
struct PlanetTemperatureMap;

SDL_GPUGraphicsPipeline* acquireThermalGlobePipeline(const device::GraphicsDevice& graphicsDevice);

bool drawThermalGlobe(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUTexture* colorTarget,
    SDL_GPUGraphicsPipeline* pipeline,
    const SpaceSkyTextures& skyTextures,
    const engine::camera::CameraState& camera,
    float viewportAspectRatio,
    float temperatureKelvin,
    float emissivity,
    std::optional<SurfaceLocationMarker> playerMarker = std::nullopt,
    const PlanetTemperatureMap* regionalMap = nullptr, bool showSurfaceTemperature = false, bool showRegionGrid = false
);

} // namespace derivean::render::world
