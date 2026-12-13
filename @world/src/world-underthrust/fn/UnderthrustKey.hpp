#pragma once

#include "world-underthrust/schema/Underthrust.hpp"

#include <utility>

namespace derivean::world {

[[nodiscard]] inline auto underthrustKey(const Underthrust& part) noexcept {
    return std::pair{part.hostCellIndex, part.hostSide};
}

} // namespace derivean::world
