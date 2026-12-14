#pragma once
#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Input.h>
#include <SDL3/SDL.h>

namespace derivean::application::input {
[[nodiscard]] Rml::Input::KeyIdentifier editingKey(SDL_Keycode key);
[[nodiscard]] int modifiers(SDL_Keymod keys);
[[nodiscard]] bool editing(Rml::Context& context);
} // namespace derivean::application::input
