#pragma once
#include "physical-transfer/schema/ApprovedTransfer.hpp"
#include "physical-transfer/schema/TransferBalance.hpp"
#include "physical-transfer/schema/TransferStock.hpp"

namespace derivean::simulation::transfer {
struct TransferSettlement {
    std::vector<TransferStock> stocks;
    std::vector<ApprovedTransfer> approved;
    TransferBalance balance;
};
} // namespace derivean::simulation::transfer
