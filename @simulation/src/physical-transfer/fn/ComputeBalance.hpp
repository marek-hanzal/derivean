#pragma once
#include "physical-transfer/schema/TransferSettlement.hpp"
#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::expected<TransferBalance, std::string> computeBalance(std::span<const TransferStock> before,
                                                                         std::span<const TransferStock> after,
                                                                         std::span<const ApprovedTransfer> approved);
} // namespace derivean::simulation::transfer::detail
