#pragma once

#include "world-underthrust/schema/UnderthrustSpan.hpp"

#include <optional>

namespace derivean::world {

// From the exterior inwards. A second span exists only where the marked
// rock continues below a void. Both spans belong to the same host stock.
struct UnderthrustColumn {
    UnderthrustSpan outer;
    std::optional<UnderthrustSpan> inner{};
};

} // namespace derivean::world
