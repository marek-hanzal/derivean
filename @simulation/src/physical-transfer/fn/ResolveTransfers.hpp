#pragma once
#include "physical-transfer/schema/TransferRequest.hpp"
#include "physical-transfer/schema/TransferSettlement.hpp"
#include <expected>
#include <functional>
#include <span>
#include <string>

namespace derivean::simulation::transfer {
// One fraction per request, in stable identity order at a shared position. The law reads the whole pre-transfer state.
using AllocateTransfers = std::function<std::expected<std::vector<double>, std::string>(
    std::span<const TransferStock>, std::span<const TransferRequest>)>;

// A law may set the lower bound in the S01 energy reference for the remaining mixture after
// withdrawals. Without a bound, only standalone energy debits use a zero-based spending budget.
// Energy carried with components is signed and has no universal zero (docs/matter.md).
using MinimumInternalEnergy = std::function<std::expected<double, std::string>(
    std::uint64_t area, std::span<const world::ComponentMass> remainingComponents)>;

// An empty allocator asks for every transfer in full. An overdraw rejects the complete operation.
[[nodiscard]] std::expected<TransferSettlement, std::string> resolveTransfers(
    std::span<const TransferStock> stocks, std::span<const TransferRequest> requests,
    const AllocateTransfers& allocate = {}, const MinimumInternalEnergy& minimumEnergy = {});
} // namespace derivean::simulation::transfer
