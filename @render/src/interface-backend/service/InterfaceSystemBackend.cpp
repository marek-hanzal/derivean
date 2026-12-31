#include "interface-backend/service/InterfaceSystemBackend.hpp"

#include <SDL3/SDL.h>
#include <cstdio>

namespace derivean::render::interfaceBackend {

double InterfaceSystemBackend::GetElapsedTime() {
    return static_cast<double>(SDL_GetTicksNS()) * 1.0e-9;
}

bool InterfaceSystemBackend::LogMessage(Rml::Log::Type messageType, const Rml::String& message) {
    if (messageType == Rml::Log::LT_WARNING || messageType == Rml::Log::LT_ERROR ||
        messageType == Rml::Log::LT_ASSERT) {
        std::fprintf(stderr, "[rmlui] %s\n", message.c_str());
    }
    return true;
}

void InterfaceSystemBackend::SetClipboardText(const Rml::String& text) {
    if (!SDL_SetClipboardText(text.c_str())) {
        std::fprintf(stderr, "[interface] Clipboard write failed: %s\n", SDL_GetError());
    }
}

void InterfaceSystemBackend::GetClipboardText(Rml::String& text) {
    std::unique_ptr<char, decltype(&SDL_free)> content(SDL_GetClipboardText(), SDL_free);
    text = content ? content.get() : "";
}

void InterfaceSystemBackend::SetMouseCursor(const Rml::String& name) {
    if (window_ == nullptr) {
        return;
    }
    const auto getCursor = [](Cursor& cursor, SDL_SystemCursor shape) {
        if (!cursor) {
            cursor.reset(SDL_CreateSystemCursor(shape));
        }
        return cursor.get();
    };
    SDL_Cursor* cursor = name == "pointer" ? getCursor(pointer_, SDL_SYSTEM_CURSOR_POINTER)
                         : name == "text"  ? getCursor(text_, SDL_SYSTEM_CURSOR_TEXT)
                                           : SDL_GetDefaultCursor();
    if (cursor == nullptr || !SDL_SetCursor(cursor)) {
        std::fprintf(stderr, "[interface] Could not change cursor: %s\n", SDL_GetError());
    }
}

void InterfaceSystemBackend::ActivateKeyboard(Rml::Vector2f, float) {
    if (window_ != nullptr && !SDL_TextInputActive(window_) && !SDL_StartTextInput(window_)) {
        std::fprintf(stderr, "[interface] Text input unavailable: %s\n", SDL_GetError());
    }
}

void InterfaceSystemBackend::DeactivateKeyboard() {
    if (window_ != nullptr && SDL_TextInputActive(window_) && !SDL_StopTextInput(window_)) {
        std::fprintf(stderr, "[interface] Could not deactivate text input: %s\n", SDL_GetError());
    }
}

} // namespace derivean::render::interfaceBackend
