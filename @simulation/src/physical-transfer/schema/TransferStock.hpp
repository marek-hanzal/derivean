#pragma once
#include "physical-transfer/schema/TransferAmount.hpp"
#include <cstdint>
#include <limits>

namespace derivean::simulation::transfer {
inline constexpr auto externalArea = std::numeric_limits<std::uint64_t>::max();

// A working inventory may become empty. Only occupied points belong in a committed MatterView.
struct TransferStock {
    std::uint64_t area;
    TransferAmount amount;
    bool operator==(const TransferStock&) const = default;
};
} // namespace derivean::simulation::transfer
