#pragma once

#include "planet-session/schema/PlanetSessionStage.hpp"

#include <SDL3/SDL_events.h>

namespace derivean::application {

[[nodiscard]] inline bool isKeyBlockedByGlobeLock(const SDL_Event& event, PlanetSessionStage sessionStage,
                                                  bool navigationOpened, bool generationFailed) noexcept {
    if (!navigationOpened || event.type != SDL_EVENT_KEY_DOWN) {
        return false;
    }
    if (sessionStage == PlanetSessionStage::Generating) {
        return !(generationFailed && event.key.key == SDLK_R);
    }
    if (sessionStage == PlanetSessionStage::ChooseLanding) {
        return event.key.key != SDLK_I;
    }
    return false;
}

} // namespace derivean::application
