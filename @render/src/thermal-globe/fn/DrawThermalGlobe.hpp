#pragma once

#include "camera/schema/CameraState.hpp"
#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <optional>

namespace derivean::render::world {

// Acquires or compiles the cached ThermalGlobe + SpaceSky fullscreen graphics pipeline for targetFormat.
[[nodiscard]] SDL_GPUGraphicsPipeline* acquireThermalGlobePipeline(const device::GraphicsDevice& graphicsDevice,
                                                                   SDL_GPUTextureFormat targetFormat);

// Renders either the full orbital Voronoi globe + Space Sky, 2:1 equirectangular flat map, or pure Space Sky
// (when regionalMap == nullptr) into colorTarget within viewport (or full target if viewport is nullopt).
[[nodiscard]] bool drawThermalGlobe(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                                    SDL_GPUGraphicsPipeline* pipeline, const SpaceSkyTextures& skyTextures,
                                    ThermalGlobeStorageBuffers& storageBuffers,
                                    const engine::camera::CameraState& camera, float viewportAspectRatio,
                                    float temperatureKelvin, float emissivity, const SpaceSkyLayout& spaceSky,
                                    const std::optional<SurfaceLocationMarker>& marker,
                                    const PlanetSurfaceMap* regionalMap,
                                    engine::camera::OrbitalDiagnosticOverlayMode mapMode, bool showRegionGrid,
                                    bool showVectorOverlay = false, bool showEdgeOverlay = false,
                                    std::optional<SDL_Rect> viewport = std::nullopt, bool outputLinearHdr = false);

} // namespace derivean::render::world
