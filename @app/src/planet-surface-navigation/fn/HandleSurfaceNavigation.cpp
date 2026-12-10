#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"

#include "planet-surface-navigation/fn/CenterSurfaceNavigation.hpp"
#include "input/orbit/fn/OrbitalPointerControls.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::application {

bool handleSurfaceNavigation(const SDL_Event& event, SDL_Window* window, const input::DesktopViewport& viewport,
    ui::DiagnosticHud& inspector, SurfaceNavigation& navigation, PlanetSurfaceInput& controls,
    engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters) {
    using namespace engine::surfaceExplorer;
    const float aspectRatio = input::computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight);
    const bool globeExitLocked = navigation.opened &&
        (navigation.sessionStage == PlanetSessionStage::Generating ||
         navigation.sessionStage == PlanetSessionStage::ChooseLanding);

    if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat) {
        if (event.key.key == SDLK_TAB) {
            if (globeExitLocked) {
                return true;
            }
            navigation.opened = !navigation.opened;
            navigation.pressedAt.reset();
            if (!navigation.opened) {
                navigation.pickedSurfaceDirection.reset();
            }
            controls.jump = false;
            controls.lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
            controls.lookCaptured = false;
            controls.recaptureAfterInspection = false;
            SDL_SetWindowRelativeMouseMode(window, false);
            if (navigation.opened) centerSurfaceNavigationOn(navigation.camera,
                surfaceExplorerDirection(explorer, radiusMeters), aspectRatio);
            return true;
        }
        if (navigation.opened && event.key.key == SDLK_ESCAPE) {
            if (globeExitLocked) {
                return true;
            }
            navigation.opened = false;
            navigation.pressedAt.reset();
            navigation.pickedSurfaceDirection.reset();
            return true;
        }
        if (navigation.opened && navigation.sessionStage == PlanetSessionStage::ChooseLanding &&
            (event.key.key == SDLK_RETURN || event.key.key == SDLK_KP_ENTER)) {
            navigation.landingConfirmedByKeyboard = true;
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
        if (!navigation.dragged && !overControl && navigation.sessionStage != PlanetSessionStage::Generating) {
            const auto destination = pickSurfaceDestination(navigation.camera,
                {event.button.x / windowWidth, event.button.y / windowHeight}, aspectRatio);
            if (destination) {
                if (navigation.sessionStage == PlanetSessionStage::ChooseLanding ||
                    navigation.sessionStage == PlanetSessionStage::GenerationInspector) {
                    navigation.pickedSurfaceDirection = *destination;
                } else {
                    explorer = relocateSurfaceExplorer(explorer, *destination, radiusMeters);
                    navigation.opened = false;
                    navigation.pickedSurfaceDirection.reset();
                    controls.lookCaptured = SDL_SetWindowRelativeMouseMode(window, true);
                }
            }
        }
        return true;
    }
    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        const float wheel = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (!inspector.processPlanetSurfaceHudWheel(event.wheel.mouse_x, event.wheel.mouse_y, wheel)) {
            input::applyOrbitalScroll(navigation.camera, wheel, aspectRatio);
        }
        return true;
    }
    if (event.type == SDL_EVENT_WINDOW_FOCUS_LOST) navigation.pressedAt.reset();
    return false;
}

} // namespace derivean::application
