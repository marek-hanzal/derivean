#include "ui/service/InterfaceSystemBackend.hpp"

#include <SDL3/SDL.h>
#include <cstdio>

namespace derivean::application::ui {

double InterfaceSystemBackend::GetElapsedTime() {
    return static_cast<double>(SDL_GetTicksNS()) * 1.0e-9;
}

bool InterfaceSystemBackend::LogMessage(Rml::Log::Type messageType, const Rml::String& message) {
    if (messageType == Rml::Log::LT_ERROR || messageType == Rml::Log::LT_ASSERT) {
        std::fprintf(stderr, "[rmlui] %s\n", message.c_str());
    }
    return true;
}

} // namespace derivean::application::ui
