#pragma once
#include "interval/schema/IntervalPosition.hpp"
#include "physical-transfer/schema/TransferAmount.hpp"
#include <cstdint>

namespace derivean::simulation::transfer {
struct ApprovedTransfer {
    std::uint64_t identity;
    interval::IntervalPosition position;
    std::uint64_t source;
    std::uint64_t recipient;
    TransferAmount amount;
};
} // namespace derivean::simulation::transfer
