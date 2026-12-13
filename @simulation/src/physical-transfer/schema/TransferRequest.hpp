#pragma once
#include "interval/schema/IntervalPosition.hpp"
#include "physical-transfer/schema/TransferAmount.hpp"
#include <cstdint>

namespace derivean::simulation::transfer {
struct TransferRequest {
    // Stable across retries and unique at this physical position, including equivalent interval boundaries.
    std::uint64_t identity;
    interval::IntervalPosition position;
    std::uint64_t source;
    std::uint64_t recipient;
    TransferAmount amount;
};
} // namespace derivean::simulation::transfer
