#pragma once

namespace derivean::application::test {
struct Player;

void verifyDesktopZeroAmplitude(const Player& player);
void verifyPlanetBoundaries(const Player& player);
void createDesktopPlanet(const Player& player);
} // namespace derivean::application::test
