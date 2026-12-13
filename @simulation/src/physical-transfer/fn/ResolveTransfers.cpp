#include "physical-transfer/fn/ResolveTransfers.hpp"
#include "interval/fn/Intervals.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "physical-transfer/fn/ComputeBalance.hpp"
#include "physical-transfer/fn/TransferArithmetic.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>

namespace derivean::simulation::transfer {
namespace {
using StockIndices = std::map<std::uint64_t, std::size_t>;
using PositionIndex = std::pair<interval::PositionIdentity, std::size_t>;

std::expected<std::vector<PositionIndex>, std::string> orderedPositions(std::span<const TransferRequest> requests,
                                                                        const StockIndices& indices) {
    std::vector<PositionIndex> order;
    order.reserve(requests.size());
    for (const auto& request : requests) {
        const auto known = [&](std::uint64_t area) {
            return area == externalArea || indices.contains(area);
        };
        if (request.source == request.recipient || !known(request.source) || !known(request.recipient)) {
            return std::unexpected("invalid endpoints for transfer " + std::to_string(request.identity));
        }
        const auto position = interval::positionIdentity(request.position);
        if (!position || (!order.empty() && position->rootIdentity != order.front().first.rootIdentity)) {
            return std::unexpected("invalid or unrelated position for transfer " + std::to_string(request.identity));
        }
        order.emplace_back(*position, order.size());
    }
    std::ranges::sort(order, [&](const PositionIndex& left, const PositionIndex& right) {
        const auto comparison = left.first <=> right.first;
        return comparison == 0 ? requests[left.second].identity < requests[right.second].identity : comparison < 0;
    });
    return order;
}

std::expected<void, std::string> approve(TransferSettlement& settlement, std::span<const TransferRequest> requests,
                                         const AllocateTransfers& allocate) {
    std::vector<double> fractions;
    if (allocate) {
        auto result = allocate(settlement.stocks, requests);
        if (!result) {
            return std::unexpected(result.error());
        }
        if (result->size() != requests.size()) {
            return std::unexpected("one allocation fraction required per simultaneous request");
        }
        fractions = std::move(*result);
    }
    for (std::size_t index = 0; index < requests.size(); ++index) {
        const auto& request = requests[index];
        const double fraction = allocate ? fractions[index] : 1;
        if (!(fraction >= 0 && fraction <= 1)) {
            return std::unexpected("invalid allocation fraction for transfer " + std::to_string(request.identity));
        }
        if (fraction == 0) {
            continue;
        }
        auto amount = detail::scaledAmount(request.amount, fraction);
        if (!amount) {
            return std::unexpected(amount.error());
        }
        settlement.approved.push_back(
            {request.identity, request.position, request.source, request.recipient, std::move(*amount)});
    }
    return {};
}

std::expected<void, std::string> applySimultaneous(std::span<TransferStock> stocks, const StockIndices& indices,
                                                   std::span<const ApprovedTransfer> approved,
                                                   const MinimumInternalEnergy& minimumEnergy) {
    std::map<std::size_t, detail::StockChange> changes;
    for (const auto& flow : approved) {
        if (flow.source != externalArea) {
            const auto index = indices.at(flow.source);
            detail::addChange(changes[index], stocks[index].amount, flow.amount, -1);
        }
    }
    // Incoming parcels cannot finance a simultaneous withdrawal. Check every source against
    // the same pre-boundary stock, then include all credits without rounding a transient state.
    for (const auto& [index, change] : changes) {
        const auto& stock = stocks[index];
        const auto remainder = detail::changedAmount(stock.amount, change);
        if (!remainder) {
            return std::unexpected("source " + std::to_string(stock.area) + ": " + remainder.error());
        }
        if (minimumEnergy || change.withdrawsStandaloneEnergy) {
            const auto lowerBound = minimumEnergy ? minimumEnergy(stock.area, remainder->components)
                                                  : std::expected<double, std::string>{0};
            if (!lowerBound) {
                return std::unexpected(lowerBound.error());
            }
            if (!std::isfinite(*lowerBound) || remainder->internalEnergyJoules < *lowerBound) {
                return std::unexpected("internal energy overdrawn or invalid limit at source " +
                                       std::to_string(stock.area));
            }
        }
    }
    // An empty stock has no rest frame. Choose the most massive arriving parcel before summing
    // kinetic terms. A light frame can turn a small mixing energy into a difference of two bulk
    // energies. Break equal-mass ties with physical momentum, independently of request identity.
    for (const auto& flow : approved) {
        if (flow.recipient == externalArea || flow.amount.components.empty()) {
            continue;
        }
        const auto index = indices.at(flow.recipient);
        if (world::componentMassKilograms(stocks[index].amount.components) > 0) {
            continue;
        }
        auto& change = changes[index];
        const auto mass = world::componentMassKilograms(flow.amount.components);
        const auto momentum = flow.amount.momentumKilogramMetersPerSecond;
        const auto frame = change.frameMomentum;
        if (std::tie(mass, momentum.coordinateX, momentum.coordinateY, momentum.coordinateZ) >
            std::tie(change.frameKilograms, frame.coordinateX, frame.coordinateY, frame.coordinateZ)) {
            change.frameKilograms = mass;
            change.frameMomentum = momentum;
        }
    }
    for (const auto& flow : approved) {
        if (flow.recipient != externalArea) {
            const auto index = indices.at(flow.recipient);
            detail::addChange(changes[index], stocks[index].amount, flow.amount, 1);
        }
    }
    for (const auto& [index, change] : changes) {
        auto& stock = stocks[index];
        auto updated = detail::changedAmount(stock.amount, change);
        if (!updated) {
            return std::unexpected("stock " + std::to_string(stock.area) + ": " + updated.error());
        }
        stock.amount = std::move(*updated);
    }
    return {};
}
} // namespace

std::expected<TransferSettlement, std::string> resolveTransfers(std::span<const TransferStock> stocks,
                                                                std::span<const TransferRequest> requests,
                                                                const AllocateTransfers& allocate,
                                                                const MinimumInternalEnergy& minimumEnergy) {
    TransferSettlement settlement;
    settlement.stocks.assign(stocks.begin(), stocks.end());
    settlement.approved.reserve(requests.size());
    StockIndices indices;
    for (auto& stock : settlement.stocks) {
        if (stock.area == externalArea || !indices.emplace(stock.area, indices.size()).second) {
            return std::unexpected("invalid or duplicate stock area " + std::to_string(stock.area));
        }
        if (auto reason = detail::prepareAmount(stock.amount, false); !reason.empty()) {
            return std::unexpected("stock " + std::to_string(stock.area) + ": " + reason);
        }
    }
    auto ordered = orderedPositions(requests, indices);
    if (!ordered) {
        return std::unexpected(ordered.error());
    }
    std::vector<TransferRequest> simultaneous;
    for (std::size_t index = 0; index < ordered->size();) {
        const auto& position = (*ordered)[index].first;
        simultaneous.clear();
        do {
            const auto& request = requests[(*ordered)[index].second];
            if (!simultaneous.empty() && simultaneous.back().identity == request.identity) {
                return std::unexpected("duplicate transfer at shared position " + std::to_string(request.identity));
            }
            auto& copy = simultaneous.emplace_back(request);
            if (auto reason = detail::prepareAmount(copy.amount, true); !reason.empty()) {
                return std::unexpected("transfer " + std::to_string(request.identity) + ": " + reason);
            }
            ++index;
        } while (index < ordered->size() && (*ordered)[index].first == position);
        const auto first = settlement.approved.size();
        if (auto result = approve(settlement, simultaneous, allocate); !result) {
            return std::unexpected(result.error());
        }
        const auto approved = std::span(settlement.approved).subspan(first);
        if (auto result = applySimultaneous(settlement.stocks, indices, approved, minimumEnergy); !result) {
            return std::unexpected(result.error());
        }
    }
    auto balance = detail::computeBalance(stocks, settlement.stocks, settlement.approved);
    if (!balance) {
        return std::unexpected(balance.error());
    }
    settlement.balance = std::move(*balance);
    return settlement;
}
} // namespace derivean::simulation::transfer
