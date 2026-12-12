#pragma once

#include "world-balance/schema/PortionAddress.hpp"

namespace derivean::world {

struct TransferRoute {
    PortionAddress source;
    PortionAddress recipient;
    auto operator<=>(const TransferRoute&) const = default;
};

} // namespace derivean::world
