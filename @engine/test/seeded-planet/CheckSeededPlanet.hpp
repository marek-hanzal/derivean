#pragma once
#include <span>

namespace derivean::engine::test {
// --seeded-planet <shells> <refinements> <workers>
// --seeded-gravity <shells> <refinements> <workers> <seed> [amplitude [lengthMeters]]
// --seeded-reference <shells> <refinements> <workers> <seed> [amplitude [lengthMeters]]
[[nodiscard]] bool checkSeededPlanet(std::span<char*> arguments);
void checkSeededControls();
} // namespace derivean::engine::test
