#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "thermal-globe/fn/DrawThermalGlobe.hpp"

namespace derivean::render::world {

bool PlanetSurfaceRenderer::drawNavigationGlobe(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
    const engine::camera::CameraState& camera, float aspectRatio, float temperatureKelvin,
    float emissivity, const SurfaceLocationMarker& playerMarker, const PlanetSurfaceMap& map,
    engine::camera::OrbitalDiagnosticOverlayMode mapMode, bool showRegionGrid) {
    return drawThermalGlobe(commands, colorTarget, globePipeline_, sky_, camera, aspectRatio,
                            temperatureKelvin, emissivity, playerMarker, &map, mapMode, showRegionGrid);
}

} // namespace derivean::render::world
