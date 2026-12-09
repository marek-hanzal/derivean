#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"

#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "input/orbit/fn/OrbitalPointerControls.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::application {

bool handleSurfaceNavigation(const SDL_Event& event, SDL_Window* window, const input::DesktopViewport& viewport,
    ui::DiagnosticHud& inspector, SurfaceNavigation& navigation, PlanetSurfaceInput& controls,
    engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters) {
    using namespace engine::surfaceExplorer;
    const float aspectRatio = input::computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight);
    const auto centerOnPlayer = [&] {
        const auto direction = surfaceExplorerDirection(explorer, radiusMeters);
        navigation.camera.orbitalAzimuthRadians = static_cast<float>(std::atan2(direction.z, direction.x));
        navigation.camera.orbitalElevationRadians = std::clamp(static_cast<float>(std::asin(direction.y)), -1.48f, 1.48f);
        navigation.camera.orbitalFlatCenterLonRadians = -navigation.camera.orbitalAzimuthRadians;
        const float mapScale = engine::globe::computeOrbitalFlatMapScale(aspectRatio, navigation.camera.orbitalFlatZoom).y;
        navigation.camera.orbitalFlatCenterLatRadians = engine::globe::clampOrbitalFlatMapCenterLatitude(
            static_cast<float>(std::asin(direction.y)), mapScale);
    };

    if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat) {
        if (event.key.key == SDLK_TAB) {
            navigation.opened = !navigation.opened;
            navigation.pressedAt.reset();
            controls.jump = false;
            controls.lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
            controls.lookCaptured = false;
            SDL_SetWindowRelativeMouseMode(window, false);
            if (navigation.opened) centerOnPlayer();
            return true;
        }
        if (navigation.opened && event.key.key == SDLK_ESCAPE) {
            navigation.opened = false;
            navigation.pressedAt.reset();
            return true;
        }
        if (navigation.opened && event.key.key == SDLK_U) {
            navigation.camera.orbitalUnlitEnabled = !navigation.camera.orbitalUnlitEnabled;
            return true;
        }
        if (navigation.opened && event.key.key == SDLK_P) {
            navigation.camera.orbitalFlatMapEnabled = !navigation.camera.orbitalFlatMapEnabled;
            return true;
        }
        if (navigation.opened && event.key.key == SDLK_G) {
            navigation.showRegionGrid = !navigation.showRegionGrid;
            return true;
        }
    }

    if (!navigation.opened) return false;
    const auto windowWidth = static_cast<float>(viewport.windowWidth);
    const auto windowHeight = static_cast<float>(viewport.windowHeight);
    if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN && event.button.button == SDL_BUTTON_LEFT) {
        if (inspector.processMouseButtonDown(event.button.x, event.button.y, 0)) {
            return true; // The release goes through the HUD time-control path.
        }
        navigation.pressedAt = glm::vec2{event.button.x, event.button.y};
        navigation.dragged = false;
        return true;
    }
    if (event.type == SDL_EVENT_MOUSE_MOTION && navigation.pressedAt) {
        constexpr float dragThresholdPixels = 4.0f;
        const glm::vec2 travel = glm::vec2{event.motion.x, event.motion.y} - *navigation.pressedAt;
        navigation.dragged = navigation.dragged || glm::dot(travel, travel) > dragThresholdPixels * dragThresholdPixels;
        if (navigation.dragged) {
            input::applyOrbitalPointerDrag(navigation.camera, event.motion, windowWidth, windowHeight, aspectRatio);
        }
        return true;
    }
    if (event.type == SDL_EVENT_MOUSE_BUTTON_UP && event.button.button == SDL_BUTTON_LEFT) {
        if (!std::exchange(navigation.pressedAt, std::nullopt)) {
            return false;
        }
        const bool overControl = inspector.processMouseButtonUp(event.button.x, event.button.y, 0);
        if (!navigation.dragged && !overControl) {
            const auto destination = pickSurfaceDestination(navigation.camera,
                {event.button.x / windowWidth, event.button.y / windowHeight}, aspectRatio);
            if (destination) {
                explorer = relocateSurfaceExplorer(explorer, *destination, radiusMeters);
                navigation.opened = false;
                controls.lookCaptured = SDL_SetWindowRelativeMouseMode(window, true);
            }
        }
        return true;
    }
    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        input::applyOrbitalScroll(navigation.camera, event.wheel.y, aspectRatio);
        return true;
    }
    if (event.type == SDL_EVENT_WINDOW_FOCUS_LOST) navigation.pressedAt.reset();
    return false;
}

} // namespace derivean::application
