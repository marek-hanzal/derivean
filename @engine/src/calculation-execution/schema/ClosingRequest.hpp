#pragma once
#include "interval/schema/PositionIdentity.hpp"
#include "physical-transfer/schema/TransferRequest.hpp"

namespace derivean::engine::execution::detail {
// Held for the adjacent interval only. Remember the submitted amount even when the allocator granted less.
struct ClosingRequest {
    std::uint32_t stock;
    simulation::interval::PositionIdentity position;
    simulation::transfer::TransferRequest request;
};
} // namespace derivean::engine::execution::detail
