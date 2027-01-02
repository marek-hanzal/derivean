#include "input/keyboard/fn/DesktopKeys.hpp"
#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Element.h>

namespace derivean::application::input {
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
    const unsigned shift = keys & SDL_KMOD_SHIFT ? Rml::Input::KM_SHIFT : 0u;
    const unsigned control = keys & (SDL_KMOD_CTRL | SDL_KMOD_GUI) ? Rml::Input::KM_CTRL : 0u;
    return static_cast<int>(shift | control);
}

bool editing(Rml::Context& context) {
    const auto* focus = context.GetFocusElement();
    return focus && focus->GetTagName() == "input" && focus->IsVisible(true);
}
} // namespace derivean::application::input
