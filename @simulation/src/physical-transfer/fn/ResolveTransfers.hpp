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

// An empty allocator asks for every transfer in full. An overdraw rejects the complete operation.
[[nodiscard]] std::expected<TransferSettlement, std::string> resolveTransfers(std::span<const TransferStock> stocks,
                                                                              std::span<const TransferRequest> requests,
                                                                              const AllocateTransfers& allocate = {});
} // namespace derivean::simulation::transfer
