#include "planet-surface-frame/fn/RenderPlanetSurfaceFrame.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-surface-input/schema/PlanetSurfaceInput.hpp"
#include "planet-surface-navigation/schema/SurfaceNavigation.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL.h>
#include <cmath>
#include <glm/geometric.hpp>
#include <optional>

namespace derivean::application {

using namespace engine::surfaceExplorer;

namespace {

[[nodiscard]] render::world::SurfaceLocationMarker buildNorthHeadingMarker(const glm::dvec3& unitDirection) noexcept {
    const glm::dvec3 normalizedDirection = glm::normalize(unitDirection);
    const glm::dvec3 poleReference =
        std::abs(normalizedDirection.y) < 0.999 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 localNorth =
        glm::normalize(poleReference - normalizedDirection * glm::dot(poleReference, normalizedDirection));
    return render::world::SurfaceLocationMarker{normalizedDirection, localNorth};
}

} // namespace

bool renderSurfaceFrame(SDL_Window* window, render::device::GraphicsDevice& graphicsDevice,
                        render::world::PlanetSurfaceRenderer& renderer, ui::DiagnosticHud& inspector,
                        const SurfaceExplorer& explorer, const SurfaceChunkStream& stream,
                        const SurfaceNavigation& navigation, float temperatureKelvin, const SurfaceRelief& relief,
                        const render::world::PlanetSurfaceMap& surfaceMap, const PlanetSurfaceInput& controls,
                        SurfaceTeleport& teleport, const render::world::SpaceSkyLayout& skyLayout) {
    constexpr double radiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
    auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commands == nullptr) {
        return false;
    }
    SDL_GPUTexture* screen = nullptr;
    std::uint32_t width = 0;
    std::uint32_t height = 0;
    if (!SDL_WaitAndAcquireGPUSwapchainTexture(commands, window, &screen, &width, &height)) {
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    bool drawn = true;
    SDL_GPUTexture* pickableDepth = nullptr;
    render::world::SurfaceDepthProjection depthProjection;
    if (screen != nullptr) {
        const float aspectRatio = input::computeDrawableAspectRatio(width, height);
        if (navigation.opened) {
            std::optional<render::world::SurfaceLocationMarker> marker;
            if (navigation.sessionStage == PlanetSessionStage::Generating) {
                marker = std::nullopt;
            } else if (navigation.pickedSurfaceDirection) {
                marker = buildNorthHeadingMarker(*navigation.pickedSurfaceDirection);
            } else {
                const auto view = readSurfaceExplorerView(explorer, radiusMeters);
                marker = render::world::SurfaceLocationMarker{
                    surfaceDirectionToWorld(explorer, view.radialUp),
                    surfaceDirectionToWorld(explorer, glm::cross(view.radialUp, view.right)),
                };
            }
            drawn = renderer.drawNavigationGlobe(commands, screen, navigation.camera, aspectRatio, temperatureKelvin,
                                                 static_cast<float>(simulation::secularThermal::bareSilicateEmissivity),
                                                 marker, surfaceMap, navigation.mapMode, navigation.showRegionGrid,
                                                 skyLayout, navigation.showVectorOverlay, navigation.showEdgeOverlay);
        } else {
            auto* depth = graphicsDevice.prepareDepthTarget(width, height);
            drawn = depth != nullptr &&
                    renderer.draw(commands, screen, depth, explorer, stream, radiusMeters, temperatureKelvin,
                                  aspectRatio, skyLayout, &relief, controls.lookCaptured ? &depthProjection : nullptr,
                                  controls.showVoxelGrid);
            if (controls.lookCaptured) {
                pickableDepth = depth;
            }
        }
        if (drawn) {
            inspector.renderOverlay(commands, screen);
        }
    } else {
        SDL_Delay(16U);
    }
    // A command buffer with a swapchain attachment must be submitted even on draw failure.
    const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
    renderer.finishFrameSubmission(submitted);
    inspector.finishFrameSubmission(submitted);
    if (drawn && submitted && pickableDepth) {
        teleport.rememberPresentedDepth(pickableDepth, {width, height}, depthProjection, explorer, radiusMeters,
                                        surfaceMap.worldRunIdentifier, relief.revision);
    }
    return drawn && submitted;
}

} // namespace derivean::application
