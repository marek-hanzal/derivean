#pragma once

#include "frame-capture/service/PresentedFrame.hpp"
#include <SDL3/SDL_video.h>

namespace derivean::engine::surfaceExplorer {
struct SurfaceExplorer;
struct SurfaceChunkStream;
struct SurfaceRelief;
} // namespace derivean::engine::surfaceExplorer

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::world {
class PlanetSurfaceRenderer;
struct PlanetSurfaceMap;
struct SpaceSkyLayout;
} // namespace derivean::render::world

namespace derivean::application::ui {
class DiagnosticHud;
}

namespace derivean::application {

struct PlanetSurfaceInput;
struct SurfaceNavigation;
class SurfaceTeleport;

[[nodiscard]] bool renderSurfaceFrame(SDL_Window* window, PresentedFrame* capture, FrameIdentity identity,
                       std::uint32_t width, std::uint32_t height, render::device::GraphicsDevice& graphicsDevice,
                                      render::world::PlanetSurfaceRenderer& renderer, ui::DiagnosticHud& inspector,
                                      const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                      const engine::surfaceExplorer::SurfaceChunkStream& stream,
                                      const SurfaceNavigation& navigation, float temperatureKelvin,
                                      const engine::surfaceExplorer::SurfaceRelief& relief,
                                      const render::world::PlanetSurfaceMap& surfaceMap,
                                      const PlanetSurfaceInput& controls, SurfaceTeleport& teleport,
                                      const render::world::SpaceSkyLayout& skyLayout);

} // namespace derivean::application
