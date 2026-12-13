#pragma once
#include "interval/schema/PositionIdentity.hpp"
#include "physical-transfer/schema/TransferRequest.hpp"

namespace derivean::engine::execution::detail {
// Held for the adjacent interval only. Remember the submitted amount even when the allocator granted less.
struct ClosingRequest {
    std::uint32_t stock;
    simulation::interval::PositionIdentity position;
    simulation::transfer::TransferRequest request;
    // A repeat or split starts a new generation. All ports in the current pass share one replay.
    std::uint64_t replayGeneration = 0;
};
} // namespace derivean::engine::execution::detail
