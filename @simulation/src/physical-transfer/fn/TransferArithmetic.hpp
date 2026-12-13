#pragma once
#include "physical-transfer/schema/TransferAmount.hpp"
#include "physical-transfer/schema/TransferSums.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] std::string prepareAmount(TransferAmount& amount, bool isRequest);
[[nodiscard]] std::expected<TransferAmount, std::string> scaledAmount(const TransferAmount& amount, double fraction);
[[nodiscard]] double kineticEnergyJoules(const TransferAmount& amount);
void addAmount(TransferSums& sums, const TransferAmount& amount, double direction);
[[nodiscard]] std::expected<TransferAmount, std::string> changedAmount(const TransferAmount& initial,
                                                                       const TransferSums& change);
} // namespace derivean::simulation::transfer::detail
