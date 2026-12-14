#pragma once
#include <SDL3/SDL_events.h>

namespace derivean::application::test {
struct Player;
[[nodiscard]] SDL_Event mapButtonDown(const Player& player, const char* identifier);
void verifyQueuedNavigation(const Player& player);
void verifyDepthReset(const Player& player);
} // namespace derivean::application::test
