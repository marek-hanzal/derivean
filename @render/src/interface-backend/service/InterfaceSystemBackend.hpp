#pragma once

#include <RmlUi/Core/SystemInterface.h>
#include <SDL3/SDL_mouse.h>
#include <memory>

struct SDL_Window;

namespace derivean::render::interfaceBackend {

class InterfaceSystemBackend final : public Rml::SystemInterface {
  public:
    void setWindow(SDL_Window* window) noexcept {
        window_ = window;
    }

    double GetElapsedTime() override;
    bool LogMessage(Rml::Log::Type messageType, const Rml::String& message) override;
    void SetClipboardText(const Rml::String& text) override;
    void GetClipboardText(Rml::String& text) override;
    void SetMouseCursor(const Rml::String& name) override;
    void ActivateKeyboard(Rml::Vector2f caretPosition, float lineHeight) override;
    void DeactivateKeyboard() override;

  private:
    SDL_Window* window_ = nullptr;
    using Cursor = std::unique_ptr<SDL_Cursor, decltype(&SDL_DestroyCursor)>;
    Cursor pointer_{nullptr, SDL_DestroyCursor};
    Cursor text_{nullptr, SDL_DestroyCursor};
};

} // namespace derivean::render::interfaceBackend
