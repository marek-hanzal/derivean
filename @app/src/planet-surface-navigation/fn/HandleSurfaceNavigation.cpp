#include "planet-surface-navigation/fn/HandleSurfaceNavigation.hpp"

#include "input/orbit/fn/OrbitalPointerControls.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-surface-navigation/fn/CenterSurfaceNavigation.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_timer.h>
#include <glm/geometric.hpp>
#include <limits>
#include <utility>

namespace derivean::application {

namespace {

constexpr std::uint64_t doubleClickWindowNanoseconds = 400'000'000U;
constexpr float doubleClickDistancePixels = 8.0f;

[[nodiscard]] bool matchesPendingDoubleClick(const SurfaceNavigation& navigation, const glm::vec2& clickPositionPixels,
                                             std::uint64_t clickTimestampNanoseconds,
                                             std::uint8_t buttonClickCount) noexcept {
    if (buttonClickCount >= 2U) {
        return true;
    }
    if (!navigation.lastClickPositionPixels) {
        return false;
    }
    const glm::vec2 offsetPixels = clickPositionPixels - *navigation.lastClickPositionPixels;
    if (glm::dot(offsetPixels, offsetPixels) > doubleClickDistancePixels * doubleClickDistancePixels) {
        return false;
    }
    return clickTimestampNanoseconds >= navigation.lastClickTimestampNanoseconds &&
           clickTimestampNanoseconds - navigation.lastClickTimestampNanoseconds <= doubleClickWindowNanoseconds;
}

} // namespace

void setSurfaceNavigationOpen(bool opened, SDL_Window* window, SurfaceNavigation& navigation,
                              PlanetSurfaceInput& controls, const engine::surfaceExplorer::SurfaceExplorer& explorer,
                              double radiusMeters, float aspectRatio) {
    using namespace engine::surfaceExplorer;
            navigation.opened = opened;
            navigation.pressedAt.reset();
            navigation.lastClickPositionPixels.reset();
            if (!navigation.opened) {
                navigation.pickedSurfaceDirection.reset();
            }
            controls.jump = false;
            controls.lastSpaceAtNanoseconds = std::numeric_limits<std::uint64_t>::max();
            controls.lookCaptured = false;
            controls.recaptureAfterInspection = false;
            if (window) { SDL_SetWindowRelativeMouseMode(window, false); }
            if (navigation.opened) {
                centerSurfaceNavigationOn(navigation.camera, surfaceExplorerDirection(explorer, radiusMeters),
                                          aspectRatio);
            }
}

bool handleSurfaceNavigation(const SDL_Event& event, SDL_Window* window, const input::DesktopViewport& viewport,
                             ui::DiagnosticHud& inspector, SurfaceNavigation& navigation, PlanetSurfaceInput& controls,
                             engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                             bool allowRelocation) {
    using namespace engine::surfaceExplorer;
    const float aspectRatio = input::computeDrawableAspectRatio(viewport.pixelWidth, viewport.pixelHeight);
    const bool globeExitLocked = navigation.opened && isGlobeExitLocked(navigation.sessionStage);

    if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat) {
        if (event.key.key == SDLK_TAB) {
            if (globeExitLocked) {
                return true;
            }
            setSurfaceNavigationOpen(!navigation.opened, window, navigation, controls, explorer, radiusMeters, aspectRatio);
            return true;
        }
        if (navigation.opened && event.key.key == SDLK_ESCAPE) {
            if (globeExitLocked) {
                return true;
            }
            navigation.opened = false;
            navigation.pressedAt.reset();
            navigation.lastClickPositionPixels.reset();
            navigation.pickedSurfaceDirection.reset();
            return true;
        }
        if (allowRelocation && navigation.opened && navigation.sessionStage == PlanetSessionStage::ChooseLanding &&
            (event.key.key == SDLK_RETURN || event.key.key == SDLK_KP_ENTER)) {
            navigation.landingConfirmedByAction = true;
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
        if (navigation.opened && navigation.sessionStage == PlanetSessionStage::GenerationInspector &&
            event.key.key == SDLK_V) {
            navigation.showVectorOverlay = !navigation.showVectorOverlay;
            return true;
        }
        if (navigation.opened && navigation.sessionStage == PlanetSessionStage::GenerationInspector &&
            event.key.key == SDLK_B) {
            navigation.showEdgeOverlay = !navigation.showEdgeOverlay;
            return true;
        }
    }

    if (!navigation.opened) {
        return false;
    }
    const auto windowWidth = static_cast<float>(viewport.windowWidth);
    const auto windowHeight = static_cast<float>(viewport.windowHeight);
    if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN && event.button.button == SDL_BUTTON_LEFT) {
        if (inspector.processMouseButtonDown(event.button.x, event.button.y, 0)) {
            navigation.lastClickPositionPixels.reset();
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
            navigation.lastClickPositionPixels.reset();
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
            const glm::vec2 clickPositionPixels{event.button.x, event.button.y};
            const auto destination = pickSurfaceDestination(
                navigation.camera, {clickPositionPixels.x / windowWidth, clickPositionPixels.y / windowHeight},
                aspectRatio);
            if (destination) {
                const std::uint64_t clickTimestampNanoseconds =
                    event.button.timestamp == 0U ? SDL_GetTicksNS() : event.button.timestamp;
                const bool doubleClicked = matchesPendingDoubleClick(navigation, clickPositionPixels,
                                                                     clickTimestampNanoseconds, event.button.clicks);
                if (!doubleClicked || !allowRelocation) {
                    navigation.pickedSurfaceDirection = *destination;
                    navigation.lastClickPositionPixels = clickPositionPixels;
                    navigation.lastClickTimestampNanoseconds = clickTimestampNanoseconds;
                } else {
                    navigation.lastClickPositionPixels.reset();
                    if (navigation.sessionStage == PlanetSessionStage::ChooseLanding ||
                        navigation.sessionStage == PlanetSessionStage::GenerationInspector) {
                        navigation.pickedSurfaceDirection = *destination;
                        navigation.landingConfirmedByAction = true;
                    } else {
                        explorer = relocateSurfaceExplorer(explorer, *destination, radiusMeters);
                        navigation.opened = false;
                        navigation.pickedSurfaceDirection.reset();
                        if (inspector.planetSurfaceInspectorVisible()) {
                            inspector.togglePlanetSurfaceInspector();
                            static_cast<void>(inspector.takePlanetSurfaceInspectorVisibilityChange());
                        }
                        controls.recaptureAfterInspection = false;
                        controls.lookCaptured = SDL_SetWindowRelativeMouseMode(window, true);
                    }
                }
            } else {
                navigation.lastClickPositionPixels.reset();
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
    if (event.type == SDL_EVENT_WINDOW_FOCUS_LOST) {
        navigation.pressedAt.reset();
        navigation.lastClickPositionPixels.reset();
    }
    return false;
}

} // namespace derivean::application
