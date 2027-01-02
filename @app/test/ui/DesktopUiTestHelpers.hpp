#pragma once

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <SDL3/SDL.h>
#include <chrono>
#include <string>
#include <thread>

namespace derivean::application::test {

struct ElementBounds {
    float left = 0.0f;
    float top = 0.0f;
    float width = 0.0f;
    float height = 0.0f;
};

[[nodiscard]] inline ElementBounds readElementBoundsLogical(ui::DiagnosticHud& desktop, const std::string& identifier) {
    auto* found = desktop.document()->GetElementById(identifier);
    if (!found) {
        return {};
    }
    const float density = desktop.displayDensityScale();
    const auto offset = found->GetAbsoluteOffset(Rml::BoxArea::Border);
    const auto size = found->GetBox().GetSize(Rml::BoxArea::Border);
    return {offset.x / density, offset.y / density, size.x / density, size.y / density};
}

inline void sendMouseMotion(ui::DiagnosticHud& desktop, float horizontal, float vertical, float relativeX = 0.0f,
                            float relativeY = 0.0f) {
    SDL_Event event{};
    event.type = SDL_EVENT_MOUSE_MOTION;
    event.motion.x = horizontal;
    event.motion.y = vertical;
    event.motion.xrel = relativeX;
    event.motion.yrel = relativeY;
    desktop.handleEvent(event);
}

inline void sendMouseWheel(ui::DiagnosticHud& desktop, float mouseX, float mouseY, float wheelY) {
    SDL_Event event{};
    event.type = SDL_EVENT_MOUSE_WHEEL;
    event.wheel.mouse_x = mouseX;
    event.wheel.mouse_y = mouseY;
    event.wheel.y = wheelY;
    event.wheel.direction = SDL_MOUSEWHEEL_NORMAL;
    desktop.handleEvent(event);
}

inline void sendMouseButton(ui::DiagnosticHud& desktop, Uint32 type, Uint8 button, float horizontal, float vertical,
                            Uint8 clicks = 1U, std::uint64_t timestampNanoseconds = 0U) {
    SDL_Event event{};
    event.type = type;
    event.button.button = button;
    event.button.x = horizontal;
    event.button.y = vertical;
    event.button.clicks = clicks;
    event.button.timestamp = timestampNanoseconds;
    desktop.handleEvent(event);
}

inline void sendKeyDown(ui::DiagnosticHud& desktop, SDL_Keycode key, SDL_Keymod modifiers = SDL_KMOD_NONE,
                        SDL_Scancode scancode = SDL_SCANCODE_UNKNOWN, std::uint64_t timestampNanoseconds = 0U,
                        bool repeat = false) {
    SDL_Event event{};
    event.type = SDL_EVENT_KEY_DOWN;
    event.key.key = key;
    event.key.scancode = scancode;
    event.key.mod = modifiers;
    event.key.timestamp = timestampNanoseconds;
    event.key.repeat = repeat;
    desktop.handleEvent(event);
}

inline void sendKeyUp(ui::DiagnosticHud& desktop, SDL_Keycode key, SDL_Scancode scancode = SDL_SCANCODE_UNKNOWN,
                      std::uint64_t timestampNanoseconds = 0U) {
    SDL_Event event{};
    event.type = SDL_EVENT_KEY_UP;
    event.key.key = key;
    event.key.scancode = scancode;
    event.key.timestamp = timestampNanoseconds;
    desktop.handleEvent(event);
}

inline void sendTextInput(ui::DiagnosticHud& desktop, const char* text) {
    SDL_Event event{};
    event.type = SDL_EVENT_TEXT_INPUT;
    event.text.text = text;
    desktop.handleEvent(event);
}

inline void replaceFieldText(ui::DiagnosticHud& desktop, const std::string& identifier, const char* text) {
    auto* input = desktop.document()->GetElementById(identifier);
    if (!input) {
        return;
    }
    input->Focus();
    sendKeyDown(desktop, SDLK_A, SDL_KMOD_CTRL);
    sendKeyDown(desktop, SDLK_BACKSPACE);
    if (text && *text != '\0') {
        sendTextInput(desktop, text);
    }
}

[[nodiscard]] inline bool waitPlanetReady(PlanetControl& planet) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(150);
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pollBackgroundState());
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return false;
}

[[nodiscard]] inline bool drawTestFrame(render::device::GraphicsDevice& graphics, ui::DiagnosticHud& desktop,
                                        DesktopScene& scene) {
    PresentedFrame frame;
    if (drawDesktop(graphics, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
        return false;
    }
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(15);
    while ((scene.planet.hasMapPreparationInFlight() || scene.planet.hasCompletedMapPreparation()) &&
           std::chrono::steady_clock::now() < deadline) {
        if (scene.planet.hasCompletedMapPreparation()) {
            if (drawDesktop(graphics, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                return false;
            }
        } else {
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    }
    while (scene.planet.surfaceActive() && !scene.planet.surfaceMapOverlayOpen() &&
           scene.surfaceRenderer.sparseSignedDistanceRenderer().hasPendingCollisionReadback() &&
           std::chrono::steady_clock::now() < deadline) {
        scene.surfaceRenderer.pollCompletedReadbacks();
        if (!scene.surfaceRenderer.sparseSignedDistanceRenderer().hasPendingCollisionReadback()) {
            scene.planet.updateLocalSignedDistanceCollisionField(scene.surfaceRenderer.latestCollisionField());
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    return !scene.planet.hasMapPreparationInFlight() && !scene.planet.hasCompletedMapPreparation();
}

[[nodiscard]] inline engine::planetRun::Configuration makeFastSandboxTestConfiguration(
    unsigned surfaceRefinements = 2U, std::uint64_t seed = 597U, std::uint64_t stepCount = 10U) noexcept {
    engine::planetRun::Configuration configuration{};
    configuration.seed = seed;
    configuration.surfaceRefinements = surfaceRefinements;
    configuration.stepCount = stepCount;
    configuration.targetStep = stepCount;
    configuration.potentialTemperatureKelvin = 1620.0;
    configuration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
    return configuration;
}

[[nodiscard]] bool verifyDisabledStatesAndNotices(render::device::GraphicsDevice& graphicsDevice);
[[nodiscard]] bool verifySurfaceControlsAndMapInteractions(render::device::GraphicsDevice& graphicsDevice);
[[nodiscard]] bool verifyTimelineLayoutInvariance(render::device::GraphicsDevice& graphicsDevice);
[[nodiscard]] bool verifyMapPointOfInterestAndOverlayControls(render::device::GraphicsDevice& graphicsDevice);
[[nodiscard]] bool verifyArchetypeMapPanelAndSmartPins(render::device::GraphicsDevice& graphicsDevice);
[[nodiscard]] bool verifyPlanetaryClockHudAndPrimeMeridian(render::device::GraphicsDevice& graphicsDevice);
[[nodiscard]] bool verifyPerformanceOverlayAndTelemetry(render::device::GraphicsDevice& graphicsDevice);
[[nodiscard]] bool verifyFastGenerationDecoupling();

} // namespace derivean::application::test
