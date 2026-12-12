#pragma once

#include "world-material/schema/MaterialPortion.hpp"
#include "world-material/schema/MaterialRange.hpp"

#include <variant>
#include <vector>

namespace derivean::world {

// One panel or Cartesian plane at one root depth. Only occupied planes allocate storage.
// Local codes start at one. Widening a palette changes only this block's code stream.
struct MaterialBlock {
    std::vector<MaterialRange> ranges;
    std::vector<MaterialPortion> portions;
    std::vector<std::size_t> palette;
    std::variant<std::vector<std::uint8_t>, std::vector<std::size_t>> codes;
};

} // namespace derivean::world
