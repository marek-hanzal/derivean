#include "input/keyboard/fn/DesktopKeys.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Element.h>
#include <numbers>

namespace derivean::application::ui {

void DiagnosticHud::handleSurfaceKeyboard(const SDL_KeyboardEvent& event) {
    if (!planet_) {
        return;
    }
    const auto reportIfFailed = [this](const PlanetControl::Result& result) {
        if (!result) {
            setFeedback(result.error());
        }
    };
    const SDL_Keycode key = event.key;
    constexpr double arrowTurnRadians = 0.08;
    if (key == SDLK_SPACE) {
        if (event.repeat) {
            return;
        }
        constexpr std::uint64_t doublePressWindowNanoseconds = 380'000'000U;
        const std::uint64_t now = event.timestamp == 0U ? SDL_GetTicksNS() : event.timestamp;
        if (lastSurfaceSpaceNanoseconds_ > 0U && now >= lastSurfaceSpaceNanoseconds_ &&
            now - lastSurfaceSpaceNanoseconds_ <= doublePressWindowNanoseconds) {
            reportIfFailed(planet_->toggleSurfaceFlight());
            lastSurfaceSpaceNanoseconds_ = 0U;
            pendingSurfaceJump_ = false;
        } else {
            lastSurfaceSpaceNanoseconds_ = now;
            if (!planet_->surfaceState().explorer.flying) {
                pendingSurfaceJump_ = true;
            }
        }
        return;
    }
    if (event.repeat && key != SDLK_LEFT && key != SDLK_RIGHT && key != SDLK_UP && key != SDLK_DOWN &&
        key != SDLK_LEFTBRACKET && key != SDLK_RIGHTBRACKET) {
        return;
    }
    switch (key) {
    case SDLK_F:
        reportIfFailed(planet_->cycleSurfaceFlashlightMode());
        break;
    case SDLK_G:
        activate("grid");
        break;
    case SDLK_P:
        reportIfFailed(planet_->toggleSurfaceLiveTime());
        break;
    case SDLK_LEFTBRACKET:
        reportIfFailed(planet_->adjustSurfaceCruiseSpeed(-1.0));
        break;
    case SDLK_RIGHTBRACKET:
        reportIfFailed(planet_->adjustSurfaceCruiseSpeed(1.0));
        break;
    case SDLK_LEFT:
        reportIfFailed(planet_->turnSurface(-arrowTurnRadians, 0.0));
        break;
    case SDLK_RIGHT:
        reportIfFailed(planet_->turnSurface(arrowTurnRadians, 0.0));
        break;
    case SDLK_UP:
        reportIfFailed(planet_->turnSurface(0.0, arrowTurnRadians));
        break;
    case SDLK_DOWN:
        reportIfFailed(planet_->turnSurface(0.0, -arrowTurnRadians));
        break;
    default:
        break;
    }
}

void DiagnosticHud::handleKeyboard(const SDL_KeyboardEvent& event) {
    if (!interactive_ || !context_ || !document_) {
        return;
    }
    const SDL_Keycode key = event.key;
    const bool inField = input::editing(*context_);
    const bool enter = key == SDLK_RETURN || key == SDLK_KP_ENTER;

    if (key == SDLK_ESCAPE) {
        if (event.repeat) {
            return;
        }
        if (helpVisible_) {
            showHelp(false);
        } else if (setupVisible_) {
            if (displayedRun_ != 0U) {
                showSetup(false);
            } else if (customSetup_) {
                customSetup_ = false;
                updateLayout();
            }
        } else if (homeMenuVisible_) {
            showHomeMenu(false);
        } else if (inField) {
            document_->Focus();
        } else if (inspectorVisible() && !surfaceModeActive_) {
            showInspector(false);
        } else if (displayedRun_ != 0U) {
            releaseSurfacePointerLock();
            showHomeMenu(true);
        }
        return;
    }
    if (key == SDLK_TAB) {
        if (event.repeat) {
            return;
        }
        if (!inField && !setupVisible_ && !helpVisible_ && !homeMenuVisible_ && globeAvailable_) {
            releaseSurfacePointerLock();
            activate("flatMap");
        } else {
            context_->ProcessKeyDown(Rml::Input::KI_TAB, input::modifiers(event.mod));
        }
        return;
    }
    if (key == SDLK_F1) {
        if (!event.repeat) {
            showHelp(!helpVisible_);
        }
        return;
    }
    if (key == SDLK_PAGEUP || key == SDLK_PAGEDOWN) {
        auto& panel = element(*document_, helpVisible_ ? "guide" : setupVisible_ ? "setup" : "details");
        const float amount = (key == SDLK_PAGEUP ? -0.8f : 0.8f) * panel.GetClientHeight();
        panel.SetScrollTop(panel.GetScrollTop() + amount);
        return;
    }
    if (inField) {
        if (enter) {
            if (!event.repeat) {
                const auto& identifier = context_->GetFocusElement()->GetId();
                activate(setupVisible_ ? "start" : identifier == "depth" ? "applyDepth" : "runTo");
            }
        } else if (const auto identifier = input::editingKey(key); identifier != Rml::Input::KI_UNKNOWN) {
            context_->ProcessKeyDown(identifier, input::modifiers(event.mod));
        }
        return;
    }
    if (event.mod & (SDL_KMOD_GUI | SDL_KMOD_ALT)) {
        return;
    }
    if (key == SDLK_F5 || key == SDLK_F9) {
        if (!event.repeat && !(event.mod & SDL_KMOD_CTRL)) {
            activate(key == SDLK_F5 ? "savePlanet" : "loadPlanet");
        }
        return;
    }
    if (enter) {
        if (event.repeat) {
            return;
        }
        auto* focus = context_->GetFocusElement();
        if (focus && focus->GetTagName() == "button" && focus->IsVisible(true)) {
            context_->ProcessKeyDown(Rml::Input::KI_RETURN, 0);
        } else if (setupVisible_ && !helpVisible_) {
            activate(customSetup_ ? "start" : "play");
        }
        return;
    }
    if (key == SDLK_I && !homeMenuVisible_ && !setupVisible_ && globeAvailable_) {
        if (!event.repeat) {
            showInspector(!inspectorVisible());
        }
        return;
    }
    if (setupVisible_ || helpVisible_ || homeMenuVisible_ || !planet_) {
        return;
    }
    if (surfaceModeActive_ && !surfaceFlatMap_) {
        handleSurfaceKeyboard(event);
        return;
    }
    if (event.mod & SDL_KMOD_CTRL) {
        return;
    }

    const SDL_Keycode shortcut = event.scancode == SDL_SCANCODE_1   ? SDLK_1
                                 : event.scancode == SDL_SCANCODE_2 ? SDLK_2
                                 : event.scancode == SDL_SCANCODE_5 ? SDLK_5
                                                                    : key;
    constexpr double turnRadians = std::numbers::pi / 12.0;
    switch (shortcut) {
    case SDLK_N:
        showSetup(true);
        break;
    case SDLK_1:
    case SDLK_KP_1:
        activate("one");
        break;
    case SDLK_2:
    case SDLK_KP_2:
        activate("two");
        break;
    case SDLK_5:
    case SDLK_KP_5:
        activate("five");
        break;
    case SDLK_SPACE:
        activate("playback");
        break;
    case SDLK_T:
        activate("timeMode");
        break;
    case SDLK_G:
        activate("grid");
        break;
    case SDLK_M:
        activate("nextLayer");
        break;
    case SDLK_R:
        activate("resetView");
        break;
    case SDLK_D:
        activate("daylight");
        break;
    case SDLK_LEFT:
        rotate(-turnRadians, 0.0);
        break;
    case SDLK_RIGHT:
        rotate(turnRadians, 0.0);
        break;
    case SDLK_UP:
        rotate(0.0, turnRadians);
        break;
    case SDLK_DOWN:
        rotate(0.0, -turnRadians);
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

} // namespace derivean::application::ui
