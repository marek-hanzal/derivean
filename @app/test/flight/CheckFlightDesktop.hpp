#pragma once

namespace derivean::application::test {
struct Player;
void shift(const Player& player, bool down);
void checkFlightDesktop(const Player& player);
void checkSurfaceFlight(const Player& player);
} // namespace derivean::application::test
