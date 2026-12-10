#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "thermal-globe/fn/DrawThermalGlobe.hpp"

namespace derivean::render::world {

bool PlanetSurfaceRenderer::drawNavigationGlobe(
    SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget, const engine::camera::CameraState& camera,
    float aspectRatio, float temperatureKelvin, float emissivity, std::optional<SurfaceLocationMarker> playerMarker,
    const PlanetSurfaceMap& map, engine::camera::OrbitalDiagnosticOverlayMode mapMode, bool showRegionGrid,
    const SpaceSkyLayout& skyLayout, bool showVectorOverlay, bool showEdgeOverlay) {
    return drawThermalGlobe(commands, colorTarget, globePipeline_, sky_, globeStorageBuffers_, camera, aspectRatio,
                            temperatureKelvin, emissivity, skyLayout, playerMarker, &map, mapMode, showRegionGrid,
                            showVectorOverlay, showEdgeOverlay);
}

} // namespace derivean::render::world
