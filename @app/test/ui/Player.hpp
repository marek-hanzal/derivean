#pragma once
#include "input/service/DesktopEventQueue.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <RmlUi/Core/Core.h>
#include <format>
#include <stdexcept>

namespace derivean::application::test {
inline void require(bool condition, const std::string& reason) {
    if (!condition) {
        throw std::runtime_error(reason);
    }
}

struct Player {
    ui::DiagnosticHud& desktop;
    PlanetControl& planet;
    Rml::ElementDocument& document;
    const input::DesktopEventQueue& events;
    SDL_WindowID window;
    float density = 1;

    void dispatch(SDL_Event event) const {
        require(SDL_PushEvent(&event), "could not queue input");
        SDL_WaitEventTimeout(nullptr, 1);
        while (events.poll(event)) {
            desktop.handleEvent(event);
        }
    }

    void refocus() const {
        SDL_Event event{};
        event.window.windowID = window;
        event.type = SDL_EVENT_WINDOW_FOCUS_LOST;
        dispatch(event);
        event.type = SDL_EVENT_WINDOW_FOCUS_GAINED;
        dispatch(event);
    }

    // Keep the submitted handle when a check spans another update or a camera transition.
    PlanetControl::Frame submit() const {
        planet.resizeViewport(desktop.widthPixels(), desktop.heightPixels(), density, desktop.helpVisible());
        auto prepared = planet.prepare();
        require(prepared.has_value(), prepared ? "" : prepared.error());
        desktop.updatePlanet(**prepared);
        require(document.GetContext()->Update(), "layout failed");
        require(planet.publish(*prepared, !desktop.setupVisible()).has_value(), "desktop rejected its prepared frame");
        desktop.synchronizeFlightInput();
        return *prepared;
    }

    // PlanetControl retains the submitted frame even while setup hides it. Another submission can release it.
    const PlanetFrame& update() const {
        return *submit();
    }

    void size(unsigned width, unsigned height, unsigned scale) {
        density = input::computeWindowPixelDensity(
            {static_cast<int>(width), static_cast<int>(height), width * scale, height * scale});
        desktop.resizeViewport(width * scale, height * scale, density);
        update();
    }

    void key(SDL_Keycode code, bool repeat = false, SDL_Keymod modifiers = SDL_KMOD_NONE) const {
        SDL_Event event{};
        event.type = SDL_EVENT_KEY_DOWN;
        event.key.key = code;
        event.key.mod = modifiers;
        event.key.repeat = repeat;
        desktop.handleEvent(event);
    }

    void click(float horizontal, float vertical, Uint8 clicks = 1) const {
        SDL_Event event{};
        event.type = SDL_EVENT_MOUSE_MOTION;
        event.motion.windowID = window;
        event.motion.x = horizontal / density;
        event.motion.y = vertical / density;
        dispatch(event);
        event = {};
        event.button.windowID = window;
        event.button.x = horizontal / density;
        event.button.y = vertical / density;
        event.button.button = SDL_BUTTON_LEFT;
        event.button.clicks = clicks;
        event.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
        event.button.down = true;
        dispatch(event);
        require(document.GetContext()->Update(), "layout during press failed");
        event.type = SDL_EVENT_MOUSE_BUTTON_UP;
        event.button.down = false;
        dispatch(event);
    }

    void press(const char* identifier, Uint8 clicks = 1) const {
        auto& button = ui::element(document, identifier);
        const auto offset = button.GetAbsoluteOffset(Rml::BoxArea::Border);
        require(button.IsVisible(true) && offset.x >= 0 && offset.y >= 0 &&
                    offset.x + button.GetOffsetWidth() <= desktop.widthPixels() &&
                    offset.y + button.GetOffsetHeight() <= desktop.heightPixels(),
                std::format("{} is outside the viewport", identifier));
        click(offset.x + button.GetOffsetWidth() / 2, offset.y + button.GetOffsetHeight() / 2, clicks);
    }

    void edit(const char* identifier, const char* text, SDL_Keymod modifier = SDL_KMOD_GUI) const {
        press(identifier);
        key(SDLK_A, false, modifier);
        SDL_Event event{};
        event.type = SDL_EVENT_TEXT_INPUT;
        event.text.text = text;
        desktop.handleEvent(event);
        require(ui::field(document, identifier).GetValue() == text,
                std::format("could not enter {} in {}", text, identifier));
        update();
    }

    const PlanetFrame& waitFor(std::uint64_t step) const {
        const auto deadline = SDL_GetTicks() + 30000;
        while (SDL_GetTicks() < deadline) {
            const auto status = planet.read();
            require(status.phase != engine::planetRun::Phase::failed, status.error);
            if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
                const auto actual = status.snapshot->sample->time.step;
                require(step == actual, std::format("expected step {}, got {}", step, actual));
                return update();
            }
            SDL_Delay(2);
        }
        throw std::runtime_error(std::format("timed out waiting for step {}", step));
    }
};

template <typename Check>
void withDesktopPlayer(render::device::GraphicsDevice& graphics, const input::DesktopEventQueue& events, Check check) {
    PlanetControl planet;
    ui::DiagnosticHud desktop;
    constexpr unsigned width = 1440, height = 900, scale = 2;
    require(desktop.initialize(graphics, width * scale, height * scale, scale, false, true), "desktop initialization");
    desktop.bindPlanet(planet);
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    require(context && context->GetDocument(0), "missing RmlUi document");
    Player player{desktop, planet, *context->GetDocument(0), events, SDL_GetWindowID(graphics.windowHandle())};
    player.size(width, height, scale);
    check(player);
}

} // namespace derivean::application::test
