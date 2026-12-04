#pragma once

#include "ocean/type/OceanState.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace derivean::grid { struct IcoGrid; }

namespace derivean::ocean {

using HeapNode = std::pair<double, int32_t>;

struct MarineFill {
    double level{};
    size_t wetEnd{};
    double overflowExcess{};
    size_t overflowEnd{};
};

void distributeMarineOverflow(const grid::IcoGrid& grid, OceanState& ocean,
                              const std::vector<HeapNode>& spillOrder,
                              std::span<const double> baseFloor, std::span<const uint8_t> isSeed,
                              const MarineFill& fill);

} // namespace derivean::ocean
