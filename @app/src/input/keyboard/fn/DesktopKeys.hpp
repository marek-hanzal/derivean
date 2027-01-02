#pragma once

#include <RmlUi/Core/Input.h>
#include <SDL3/SDL_keycode.h>

namespace Rml {
class Context;
} // namespace Rml

namespace derivean::application::input {
[[nodiscard]] Rml::Input::KeyIdentifier editingKey(SDL_Keycode key);
[[nodiscard]] int modifiers(SDL_Keymod keys);
[[nodiscard]] bool editing(Rml::Context& context);
} // namespace derivean::application::input
