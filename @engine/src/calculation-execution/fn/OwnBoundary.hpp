#pragma once
#include "calculation-execution/fn/RouteChanges.hpp"
#include "physical-transfer/fn/OrderComponents.hpp"
#include "physical-transfer/schema/TransferStock.hpp"

namespace derivean::engine::execution::detail {
// Compare exact positions across independently nested frames. An equal number in another interval
// is not sufficient. A changed proposal at a closed boundary cannot be financed from the new stock.
template <class Graph>
Evaluation ownRequests(ExecutionGroup<Graph>& group, const Occurrence& occurrence, std::uint32_t field,
                       std::vector<simulation::transfer::TransferRequest>& requests) {
    const auto stock = Graph::plan.fields[field].stock;
    auto destination = requests.begin();
    for (auto current = requests.begin(); current != requests.end(); ++current) {
        const auto local = interval::transferPosition(current->position, occurrence.interval);
        if (!local) {
            return reject(occurrence, "transfer outside originating interval or unrepresentable");
        }
        const bool replay = local->coordinate == interval::LocalCoordinate{0, 1} && group.closed;
        const bool closing = local->coordinate == interval::LocalCoordinate{1, 1} && !group.pending.empty();
        if (replay || closing) {
            if (auto reason = simulation::transfer::orderComponents(current->amount.components); !reason.empty()) {
                return reject(occurrence, std::move(reason));
            }
        }
        if (replay) {
            const auto position = interval::positionIdentity(current->position).value();
            auto previous = std::ranges::find_if(*group.closed, [&](const auto& earlier) {
                return earlier.stock == stock && earlier.request.identity == current->identity &&
                       earlier.position == position;
            });
            if (previous == group.closed->end()) {
                return reject(occurrence, "late transfer requires joint allocation in the ending interval");
            }
            if (previous->replayGeneration == group.generation) {
                return reject(occurrence, "duplicate transfer at shared position " + std::to_string(current->identity));
            }
            const auto& original = previous->request;
            if (original.source != current->source || original.recipient != current->recipient ||
                original.amount != current->amount) {
                return reject(occurrence, "conflicting transfer at an accepted boundary");
            }
            previous->replayGeneration = group.generation;
            continue;
        }
        if (closing) {
            group.closing.push_back({stock, interval::positionIdentity(current->position).value(), *current});
        }
        if (destination != current) {
            *destination = std::move(*current);
        }
        ++destination;
    }
    requests.erase(destination, requests.end());
    return {};
}

inline bool claimArea(auto& owners, std::uint64_t area, std::uint64_t group) {
    return owners.try_emplace(area, group).first->second == group;
}

inline Evaluation claimTransfers(auto& owners, const Occurrence& occurrence,
                                 const simulation::transfer::TransferSettlement& settlement) {
    for (const auto& approved : settlement.approved) {
        for (auto area : {approved.source, approved.recipient}) {
            if (area != simulation::transfer::externalArea && !claimArea(owners, area, occurrence.group)) {
                return reject(occurrence, "shared transfer stock requires a common group");
            }
        }
    }
    return {};
}
} // namespace derivean::engine::execution::detail
