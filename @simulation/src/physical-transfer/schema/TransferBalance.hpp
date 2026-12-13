#pragma once
#include "physical-transfer/schema/TransferTotals.hpp"

namespace derivean::simulation::transfer {
struct TransferBalance {
    TransferTotals before;
    TransferTotals incoming;
    TransferTotals outgoing;
    TransferTotals after;
    bool operator==(const TransferBalance&) const = default;
};
} // namespace derivean::simulation::transfer
