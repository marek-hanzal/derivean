#pragma once
#include "Expect.hpp"
#include "calculation-execution/schema/Occurrence.hpp"
#include "calculation-execution/schema/WorkingState.hpp"
#include "calculation-samples/CalculationPorts.hpp"
#include "matter/ControlVolumes.hpp"
#include "matter/fn/MaterialTotals.hpp"

namespace derivean::engine::test::contacts {
using namespace samples;
using namespace simulation::graph;

enum class Case { symmetric, simultaneous, sequential };
using Left = Request<"left", Stocks>;
using Right = Request<"right", Stocks>;

template <Case control, std::uint64_t recipient> auto propose(const Stocks& stocks, const Context& context) {
    constexpr bool left = recipient == 0;
    const auto position =
        interval::bindPosition(context.value.interval, control == Case::sequential
                                                           ? interval::LocalCoordinate{left ? 1U : 4U, 5}
                                                           : interval::LocalCoordinate{1, 2})
            .value();
    transfer::TransferAmount amount;
    if constexpr (control == Case::symmetric) {
        const auto center = amountAt(stocks.value, 1).internalEnergyJoules;
        const auto edge = amountAt(stocks.value, recipient).internalEnergyJoules;
        amount.internalEnergyJoules = (center - edge) / 4;
    } else {
        constexpr double kilograms = left ? 400 : 300;
        amount = {{{0, kilograms}}, 10 * kilograms, {2 * kilograms, 0, 0}};
    }
    return std::conditional_t<left, Left, Right>{{{recipient + 1, position, 1, recipient, amount}}};
}

inline std::expected<std::vector<double>, std::string> allocate(std::span<const transfer::TransferStock> stocks,
                                                                std::span<const transfer::TransferRequest> requests) {
    const auto available = world::componentMassKilograms(amountAt(stocks, 1).components);
    double demand = 0;
    for (const auto& request : requests) {
        demand += world::componentMassKilograms(request.amount.components);
    }
    // This control shares a simultaneous shortage equally. A lone request gets up to all available mass.
    const auto shortage = std::max(0.0, demand - available) / requests.size();
    std::vector<double> fractions;
    for (const auto& request : requests) {
        const auto kilograms = world::componentMassKilograms(request.amount.components);
        fractions.push_back(kilograms == 0 ? 1 : (kilograms - shortage) / kilograms);
    }
    return fractions;
}

template <bool reversed> Settlement distribute(const Stocks& stocks, const Left& left, const Right& right) {
    auto requests = left.value;
    requests.append_range(right.value);
    if constexpr (reversed) {
        std::ranges::reverse(requests);
    }
    return resolve(stocks, requests, allocate);
}

template <Case control, bool reversed>
using ContactGraph = Graph<Source<Context>, Source<Stocks>,
                           std::conditional_t<reversed, Node<"right", "contacts", propose<control, 2>>,
                                              Node<"left", "contacts", propose<control, 0>>>,
                           std::conditional_t<reversed, Node<"left", "contacts", propose<control, 0>>,
                                              Node<"right", "contacts", propose<control, 2>>>,
                           Balance<"distribute", "contacts", distribute<reversed>, Stocks>>;

static_assert(ContactGraph<Case::symmetric, true>::plan == ContactGraph<Case::symmetric, false>::plan);

using State = execution::WorkingState<std::size_t>;

struct ContactBindings {
    std::array<world::MaterialVolume, 3> extents;
    transfer::TransferSettlement& approved;

    std::expected<Context, std::string> read(std::type_identity<Context>, const State&,
                                             const execution::Occurrence& occurrence) const {
        return Context{{occurrence.area, occurrence.interval, {0, 1}, 0}};
    }

    std::expected<Stocks, std::string> read(std::type_identity<Stocks>, const State& state,
                                            const execution::Occurrence&) const {
        Stocks stocks;
        for (std::size_t index = 0; index < extents.size(); ++index) {
            transfer::TransferAmount amount;
            for (const auto& point : state.points) {
                if (point.extent.cornersMeters == extents[index].cornersMeters) {
                    amount = {point.components, point.internalEnergyJoules, point.momentumKilogramMetersPerSecond};
                }
            }
            stocks.value.push_back({index, std::move(amount)});
        }
        return stocks;
    }

    std::expected<void, std::string> apply(const auto& field, State& state, const execution::Occurrence&) const {
        if constexpr (std::same_as<std::remove_cvref_t<decltype(field)>, Settlement>) {
            approved = field.value;
            state.points.clear();
            for (const auto& stock : approved.stocks) {
                const auto& amount = stock.amount;
                if (world::componentMassKilograms(amount.components) > 0) {
                    state.points.push_back({extents.at(stock.area), amount.components, amount.internalEnergyJoules,
                                            amount.momentumKilogramMetersPerSecond});
                }
            }
            state.continuation += approved.approved.size();
        }
        return {};
    }

    std::expected<void, std::string> validate(const State& before, const State& after) const {
        if (after.continuation != before.continuation + 2 || approved.balance.before != approved.balance.after) {
            return std::unexpected("expected two conservative approvals");
        }
        return {};
    }
};
} // namespace derivean::engine::test::contacts
