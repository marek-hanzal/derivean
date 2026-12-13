#pragma once
#include "calculation-samples/ShortEvent.hpp"

namespace derivean::engine::test::wakes {
using namespace samples;
using namespace simulation::graph;
using interval::Interval;
using interval::IntervalPosition;
using interval::LocalCoordinate;
using First = Field<"firstSignal", Quantity::changes, Scope::region, Origin::committed>;
using Second = Field<"secondSignal", Quantity::changes, Scope::region, Origin::committed>;
using Arrivals = Field<"arrivals", Quantity::changes, Scope::region, Origin::committed>;
using Withdrawal = Request<"withdrawal", Stocks>;

inline Settlement accept(const Stocks& stocks, const Withdrawal& request) {
    return resolve(stocks, request.value);
}

struct WakeBindings : EventBindings {
    First left;
    Second right;
    std::vector<IntervalPosition>& delivered;

    using EventBindings::read;

    std::expected<First, std::string> read(std::type_identity<First>, const EventState&,
                                           const execution::Occurrence&) const {
        return left;
    }

    std::expected<Second, std::string> read(std::type_identity<Second>, const EventState&,
                                            const execution::Occurrence&) const {
        return right;
    }

    std::expected<Arrivals, std::string> read(std::type_identity<Arrivals>, const EventState&,
                                              const execution::Occurrence& occurrence) const {
        Arrivals signals;
        for (const auto& position : occurrence.arrivals) {
            signals.value.push_back({occurrence.area, position});
        }
        return signals;
    }

    void observe(const Withdrawal& withdrawal, const execution::Occurrence&) const {
        for (const auto& request : withdrawal.value) {
            delivered.push_back(request.position);
        }
    }
};
} // namespace derivean::engine::test::wakes
