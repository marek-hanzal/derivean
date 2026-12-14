#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <RmlUi/Core/Input.h>
#include <cmath>
#include <numbers>

namespace derivean::application::ui {
namespace {
Rml::Input::KeyIdentifier editingKey(SDL_Keycode key) {
    using namespace Rml::Input;
    switch (key) {
    case SDLK_LEFT:
        return KI_LEFT;
    case SDLK_RIGHT:
        return KI_RIGHT;
    case SDLK_HOME:
        return KI_HOME;
    case SDLK_END:
        return KI_END;
    case SDLK_BACKSPACE:
        return KI_BACK;
    case SDLK_DELETE:
        return KI_DELETE;
    case SDLK_A:
        return KI_A;
    case SDLK_C:
        return KI_C;
    case SDLK_X:
        return KI_X;
    case SDLK_V:
        return KI_V;
    default:
        return KI_UNKNOWN;
    }
}

int modifiers(SDL_Keymod keys) {
    return ((keys & SDL_KMOD_SHIFT) ? Rml::Input::KM_SHIFT : 0) |
           ((keys & (SDL_KMOD_CTRL | SDL_KMOD_GUI)) ? Rml::Input::KM_CTRL : 0);
}

bool editing(Rml::Context& context) {
    const auto* focus = context.GetFocusElement();
    return focus && focus->GetTagName() == "input" && focus->IsVisible(true);
}
} // namespace

void DiagnosticHud::handleKeyboard(const SDL_KeyboardEvent& event) {
    const auto key = event.key;
    const bool enter = key == SDLK_RETURN || key == SDLK_KP_ENTER;
    const bool inField = editing(*context_);
    if (event.repeat && (!inField || enter || key == SDLK_ESCAPE || key == SDLK_TAB)) {
        return;
    }
    if (key == SDLK_ESCAPE) {
        if (inField) {
            document_->Focus();
        } else if (helpVisible_) {
            showHelp(false);
        } else if (setupVisible_ && displayedRun_) {
            showSetup(false);
        } else {
            running_ = false;
        }
    } else if (key == SDLK_TAB) {
        context_->ProcessKeyDown(Rml::Input::KI_TAB, modifiers(event.mod));
    } else if (key == SDLK_F1) {
        showHelp(!helpVisible_);
    } else if (inField) {
        if (enter) {
            const auto& identifier = context_->GetFocusElement()->GetId();
            activate(setupVisible_ ? "start" : identifier == "depth" ? "applyDepth" : "runTo");
        } else if (const auto identifier = editingKey(key); identifier != Rml::Input::KI_UNKNOWN) {
            context_->ProcessKeyDown(identifier, modifiers(event.mod));
        }
    } else if (event.mod & (SDL_KMOD_CTRL | SDL_KMOD_GUI | SDL_KMOD_ALT)) {
        return;
    } else if (enter) {
        auto* focus = context_->GetFocusElement();
        if (focus && focus->GetTagName() == "button" && focus->IsVisible(true)) {
            context_->ProcessKeyDown(Rml::Input::KI_RETURN, 0);
        } else if (setupVisible_ && !helpVisible_) {
            activate("start");
        }
    } else if (key == SDLK_I && (!setupVisible_ || !displayedRun_)) {
        showInspector(!inspectorVisible_);
    } else if (!setupVisible_ && !helpVisible_ && planet_) {
        constexpr double turn = std::numbers::pi / 12;
        switch (key) {
        case SDLK_N:
            showSetup(true);
            break;
        case SDLK_SPACE:
            activate("playback");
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
        case SDLK_G: {
            auto& target = field(*document_, "destination");
            target.Focus(true);
            target.Select();
            break;
        }
        case SDLK_S:
            activate(planet_->view().section ? "surface" : "section");
            break;
        case SDLK_L:
            activate("nextLayer");
            break;
        case SDLK_R:
            activate("resetView");
            break;
        case SDLK_D:
            activate("daylight");
            break;
        case SDLK_LEFT:
            rotate(-turn, 0);
            break;
        case SDLK_RIGHT:
            rotate(turn, 0);
            break;
        case SDLK_UP:
            rotate(0, turn);
            break;
        case SDLK_DOWN:
            rotate(0, -turn);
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

void DiagnosticHud::movePointer(float horizontal, float vertical) {
    context_->ProcessMouseMove(static_cast<int>(std::lround(horizontal * displayDensityScale_)),
                               static_cast<int>(std::lround(vertical * displayDensityScale_)),
                               modifiers(SDL_GetModState()));
}

void DiagnosticHud::handlePointer(const SDL_Event& event) {
    const auto overPlanet = [&] {
        const auto* hover = context_->GetHoverElement();
        return globeAvailable_ && !setupVisible_ && !helpVisible_ && hover && hover->GetId() == "stage";
    };
    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        movePointer(event.wheel.mouse_x, event.wheel.mouse_y);
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (overPlanet()) {
            zoom(std::pow(1.16, amount));
        } else {
            context_->ProcessMouseWheel(-amount, 0);
        }
    } else if (event.type == SDL_EVENT_MOUSE_MOTION) {
        const SDL_FPoint point{event.motion.x, event.motion.y};
        movePointer(point.x, point.y);
        if (dragOrigin_) {
            if (std::hypot(point.x - dragOrigin_->x, point.y - dragOrigin_->y) > 3) {
                rotating_ = true;
            }
            if (rotating_) {
                const auto viewport = planetViewport();
                const double radians = std::numbers::pi * displayDensityScale_ / std::min(viewport.w, viewport.h);
                rotate((lastPosition_.x - point.x) * radians, (point.y - lastPosition_.y) * radians);
                lastPosition_ = point;
            }
        }
    } else if (event.button.button == SDL_BUTTON_LEFT) {
        const SDL_FPoint point{event.button.x, event.button.y};
        movePointer(point.x, point.y);
        if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
            if (overPlanet()) {
                document_->Focus();
                dragOrigin_ = lastPosition_ = point;
                rotating_ = false;
            } else if (event.button.clicks <= 1 || !context_->GetHoverElement() ||
                       context_->GetHoverElement()->GetTagName() != "button") {
                context_->ProcessMouseButtonDown(0, modifiers(SDL_GetModState()));
            }
        } else if (dragOrigin_) {
            dragOrigin_.reset();
            if (!rotating_ && overPlanet()) {
                selectPlace(point.x, point.y);
            }
        } else {
            context_->ProcessMouseButtonUp(0, modifiers(SDL_GetModState()));
        }
    }
}

void DiagnosticHud::handleEvent(const SDL_Event& event) {
    switch (event.type) {
    case SDL_EVENT_QUIT:
    case SDL_EVENT_WINDOW_CLOSE_REQUESTED:
        running_ = false;
        break;
    case SDL_EVENT_KEY_DOWN:
        handleKeyboard(event.key);
        break;
    case SDL_EVENT_TEXT_INPUT:
        if (event.text.text && editing(*context_)) {
            context_->ProcessTextInput(Rml::String(event.text.text));
        }
        break;
    case SDL_EVENT_MOUSE_MOTION:
    case SDL_EVENT_MOUSE_BUTTON_DOWN:
    case SDL_EVENT_MOUSE_BUTTON_UP:
    case SDL_EVENT_MOUSE_WHEEL:
        handlePointer(event);
        break;
    case SDL_EVENT_WINDOW_MOUSE_LEAVE:
        context_->ProcessMouseLeave();
        break;
    case SDL_EVENT_WINDOW_FOCUS_LOST:
        dragOrigin_.reset();
        context_->ProcessMouseMove(-1, -1, 0);
        context_->ProcessMouseButtonUp(0, 0);
        context_->ProcessMouseLeave();
        document_->Focus();
        break;
    default:
        break;
    }
}
} // namespace derivean::application::ui
