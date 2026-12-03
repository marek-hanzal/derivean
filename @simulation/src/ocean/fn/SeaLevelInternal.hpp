#pragma once

#include "planet/type/Planet.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace derivean::ocean {

using HeapNode = std::pair<double, int32_t>;

struct MarineFill {
    double level{};
    size_t wetEnd{};
    double overflowExcess{};
    size_t overflowEnd{};
};

void distributeMarineOverflow(planet::Planet& planet, const std::vector<HeapNode>& spillOrder,
                              std::span<const double> baseFloor, std::span<const uint8_t> isSeed,
                              const MarineFill& fill);

} // namespace derivean::ocean
