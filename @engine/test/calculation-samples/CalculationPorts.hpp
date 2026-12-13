#pragma once
#include "calculation-graph/fn/CompileGraph.hpp"
#include "calculation-graph/schema/CalculationContext.hpp"
#include "interval/fn/Intervals.hpp"
#include "physical-transfer/fn/ResolveTransfers.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <stdexcept>

namespace derivean::engine::test::samples {
using namespace simulation::graph;
namespace interval = simulation::interval;
namespace transfer = simulation::transfer;
namespace clock = simulation::time;

using Context = Field<"context", Quantity::context, Scope::interval, Origin::committed>;
using Stocks = Field<"stocks", Quantity::transferStocks, Scope::region, Origin::committed>;
using Settlement = Field<"settlement", Quantity::settlement, Scope::region>;
template <Name name> using Decision = Field<name, Quantity::decision, Scope::interval>;
template <Name name> using Changes = Field<name, Quantity::changes, Scope::region>;
template <Name name, Origin origin = Origin::intermediate>
using Energy = Field<name, Quantity::internalEnergy, Scope::region, origin>;

inline Settlement resolve(const Stocks& stocks, const std::vector<transfer::TransferRequest>& requests,
                          const transfer::AllocateTransfers& allocate = {}) {
    auto result = transfer::resolveTransfers(stocks.value, requests, allocate);
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return {std::move(*result)};
}

inline const transfer::TransferAmount& amountAt(std::span<const transfer::TransferStock> stocks, std::uint64_t area) {
    const auto found = std::ranges::find(stocks, area, &transfer::TransferStock::area);
    if (found == stocks.end()) {
        throw std::runtime_error("missing area in transfer stocks");
    }
    return found->amount;
}
} // namespace derivean::engine::test::samples
