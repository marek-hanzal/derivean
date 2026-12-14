#pragma once

namespace derivean::application {
struct PlanetFrame;

namespace test {
struct Player;

void verifyDesktopNeighborhoods(const Player& player, const PlanetFrame& frame);
} // namespace test
} // namespace derivean::application
