#pragma once
#include <span>

namespace derivean::engine::test {
bool checkPlanetControls();
bool checkPlanetHistory();
bool queryPlanet(std::span<char*> arguments);
} // namespace derivean::engine::test
