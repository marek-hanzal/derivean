#pragma once

#include <cstdint>
#include <functional>
#include <vector>

namespace derivean::engine::world {
struct SimulationWorldState;
}

namespace derivean::application::test {

bool verifyOrbitalPlayerArrow(
    engine::world::SimulationWorldState& worldState,
    std::uint32_t imageWidth,
    std::uint32_t imageHeight,
    const std::function<bool(std::vector<std::uint8_t>&)>& capture
);

} // namespace derivean::application::test
