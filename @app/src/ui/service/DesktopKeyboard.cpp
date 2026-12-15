#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/map/fn/ReleasePointer.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <algorithm>
#include <numbers>

namespace derivean::application::ui {
void DiagnosticHud::handleKeyboard(const SDL_KeyboardEvent& event) {
    const auto key = event.key;
    const bool enter = key == SDLK_RETURN || key == SDLK_KP_ENTER;
    const bool inField = input::editing(*context_);
    if (event.repeat && (!inField || enter || key == SDLK_ESCAPE || key == SDLK_TAB)) {
        return;
    }
    if (planet_ && planet_->playPending() && !setupVisible_) {
        const bool guideControl =
            helpVisible_ && (enter || key == SDLK_TAB || key == SDLK_PAGEUP || key == SDLK_PAGEDOWN);
        if (key != SDLK_ESCAPE && key != SDLK_F1 && !guideControl) {
            return;
        }
    }
    const auto switchView = [&](const char* action) {
        releasePointer(*context_);
        activate(action);
    };
    if (key == SDLK_ESCAPE) {
        if (inField) {
            document_->Focus();
        } else if (helpVisible_) {
            showHelp(false);
        } else if (setupVisible_ && displayedRun_) {
            showSetup(false);
        } else if (setupVisible_ && customSetup_) {
            activate("cancel");
        } else if (planet_ && planet_->flightActive() && planet_->inspectorVisible()) {
            releasePointer(*context_);
            showInspector(false);
        } else if (planet_ && (planet_->localTerrainActive() || planet_->mapActive())) {
            switchView("localTerrain");
        } else {
            requestQuit();
        }
    } else if (key == SDLK_TAB) {
        if (event.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT)) {
            return;
        }
        if (helpVisible_) {
            element(*document_, "closeHelp").Focus(true);
        } else if (!inField && !setupVisible_ && planet_ &&
                   (planet_->flightActive() || planet_->mapActive() ||
                    (planet_->localTerrainActive() && !(event.mod & (SDL_KMOD_SHIFT | SDL_KMOD_CTRL))))) {
            switchView("toggleMap");
        } else {
            context_->ProcessKeyDown(Rml::Input::KI_TAB, input::modifiers(event.mod));
        }
    } else if (key == SDLK_F1) {
        showHelp(!helpVisible_);
    } else if (key == SDLK_PAGEUP || key == SDLK_PAGEDOWN) {
        auto& panel = element(*document_, helpVisible_ ? "guide" : setupVisible_ ? "setup" : "details");
        const float amount = (key == SDLK_PAGEUP ? -0.8f : 0.8f) * panel.GetClientHeight();
        panel.SetScrollTop(panel.GetScrollTop() + amount);
    } else if (inField) {
        if (enter) {
            const auto& identifier = context_->GetFocusElement()->GetId();
            activate(setupVisible_ ? "start" : identifier == "depth" ? "applyDepth" : "runTo");
        } else if (const auto identifier = input::editingKey(key); identifier != Rml::Input::KI_UNKNOWN) {
            context_->ProcessKeyDown(identifier, input::modifiers(event.mod));
        }
    } else if (event.mod & (SDL_KMOD_CTRL | SDL_KMOD_GUI | SDL_KMOD_ALT)) {
        return;
    } else if (key == SDLK_F5 || key == SDLK_F9) {
        activate(key == SDLK_F5 ? "savePlanet" : "loadPlanet");
    } else if (enter) {
        auto* focus = context_->GetFocusElement();
        if (focus && focus->GetTagName() == "button" && focus->IsVisible(true)) {
            context_->ProcessKeyDown(Rml::Input::KI_RETURN, 0);
        } else if (setupVisible_ && !helpVisible_) {
            activate("start");
        }
    } else if (key == SDLK_I && (!setupVisible_ || !displayedRun_)) {
        releasePointer(*context_);
        showInspector(!inspectorVisible());
    } else if (!setupVisible_ && !helpVisible_ && planet_) {
        // Number row positions also work on layouts with shifted digits.
        const auto shortcut = event.scancode == SDL_SCANCODE_1   ? SDLK_1
                              : event.scancode == SDL_SCANCODE_2 ? SDLK_2
                              : event.scancode == SDL_SCANCODE_5 ? SDLK_5
                                                                 : key;
        switch (shortcut) {
        case SDLK_N:
            showSetup(true);
            return;
        case SDLK_1:
        case SDLK_KP_1:
            activate("one");
            return;
        case SDLK_2:
        case SDLK_KP_2:
            activate("two");
            return;
        case SDLK_5:
        case SDLK_KP_5:
            activate("five");
            return;
        case SDLK_G: {
            auto& target = field(*document_, "destination");
            if (target.IsVisible(true) && target.Focus(true)) {
                target.Select();
            }
            return;
        }
        case SDLK_V:
            switchView("localTerrain");
            return;
        default:
            break;
        }
        if (planet_->flightActive()) {
            return;
        }
        constexpr double turn = std::numbers::pi / 12;
        const bool localTerrain = planet_->localTerrainActive();
        const auto moveCamera = [&](double horizontal, double vertical) {
            if (localTerrain && (event.mod & SDL_KMOD_SHIFT)) {
                const auto viewport = planetViewport();
                const double panPixels = std::min(viewport.w, viewport.h) / 8.0;
                panLocalTerrain(horizontal * panPixels, vertical * panPixels);
            } else {
                rotate(horizontal * turn, vertical * turn);
            }
        };
        switch (shortcut) {
        case SDLK_SPACE:
            activate("playback");
            break;
        case SDLK_S:
            if (!localTerrain) {
                activate(planet_->view().section ? "surface" : "section");
            }
            break;
        case SDLK_L:
            if (!localTerrain) {
                activate("nextLayer");
            }
            break;
        case SDLK_R:
            if (!localTerrain) {
                activate("resetView");
            }
            break;
        case SDLK_D:
            activate("daylight");
            break;
        case SDLK_LEFT:
            moveCamera(-1, 0);
            break;
        case SDLK_RIGHT:
            moveCamera(1, 0);
            break;
        case SDLK_UP:
            moveCamera(0, 1);
            break;
        case SDLK_DOWN:
            moveCamera(0, -1);
            break;
        case SDLK_PLUS:
        case SDLK_EQUALS:
        case SDLK_KP_PLUS:
            zoom(1.25);
            break;
        case SDLK_MINUS:
        case SDLK_KP_MINUS:
            zoom(0.8);
            break;
        default:
            break;
        }
    }
}

} // namespace derivean::application::ui
