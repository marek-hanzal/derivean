#include "planet-surface/service/PlanetSurfaceRenderer.hpp"

#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"

namespace derivean::render::world {

bool PlanetSurfaceRenderer::drawNavigationGlobe(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget,
                                                const engine::camera::CameraState& camera, float aspectRatio,
                                                std::optional<SurfaceLocationMarker> playerMarker,
                                                const PlanetSurfaceMap& map,
                                                engine::camera::OrbitalDiagnosticOverlayMode mapMode,
                                                bool showRegionGrid, const SpaceSkyLayout& skyLayout) {
    if (!map.grid) {
        return SDL_SetError("The navigation globe requires a planet grid");
    }
    return drawThermalGlobe(commands, colorTarget, globePipeline_, sky_, globeStorageBuffers_, camera, aspectRatio,
                            map.grid->planetRadiusMeters, skyLayout, playerMarker, &map, mapMode, showRegionGrid);
}

} // namespace derivean::render::world
