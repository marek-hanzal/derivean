#pragma once

#include <SDL3/SDL_video.h>

namespace derivean::engine::surfaceExplorer { struct SurfaceExplorer; struct SurfaceChunkStream; }
namespace derivean::render::device { class GraphicsDevice; }
namespace derivean::render::world { class PlanetSurfaceRenderer; struct SurfaceHeatingPatch; struct PlanetSurfaceMap; struct SpaceSkyLayout; }
namespace derivean::application::ui { class DiagnosticHud; }

namespace derivean::application {

struct PlanetSurfaceInput;
struct SurfaceNavigation;
class SurfaceTeleport;

[[nodiscard]] bool renderSurfaceFrame(SDL_Window* window, render::device::GraphicsDevice& graphicsDevice,
    render::world::PlanetSurfaceRenderer& renderer, ui::DiagnosticHud& inspector,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceChunkStream& stream,
    const SurfaceNavigation& navigation, float temperatureKelvin, const render::world::SurfaceHeatingPatch& heatingPatch,
    const render::world::PlanetSurfaceMap& surfaceMap, const PlanetSurfaceInput& controls, SurfaceTeleport& teleport,
    const render::world::SpaceSkyLayout& skyLayout);

} // namespace derivean::application
