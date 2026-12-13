#include "world-flux/fn/FaceCoverage.hpp"

#include "world-body/fn/Ownership.hpp"
#include "world-flux/fn/Proportion.hpp"

#include <algorithm>

namespace derivean::world {
namespace {

bool combine(MaterialBalance& total, const MaterialBalance& addition) {
    for (unsigned axis = 0; axis < 3; ++axis) {
        if (__builtin_add_overflow(total.momentum[axis], addition.momentum[axis], &total.momentum[axis])) {
            return false;
        }
    }
    return addition.mass == 0 &&
           !__builtin_add_overflow(total.internalEnergy, addition.internalEnergy, &total.internalEnergy);
}

bool includes(const DirectedFace& outer, const DirectedFace& inner) {
    if (outer.source != inner.source || outer.recipient != inner.recipient || outer.root != inner.root ||
        outer.side != inner.side) {
        return false;
    }
    for (unsigned axis = 0; axis < 2; ++axis) {
        if (outer.lower[axis] > inner.lower[axis] || outer.upper[axis] < inner.upper[axis]) {
            return false;
        }
    }
    return true;
}

bool contact(FaceContinuation& continuation, const DirectedFace& face, FaceProposal& request) {
    // At coarsening, collect tails wholly inside the accepted rectangle. At refinement
    // retain unsplittable history at its original extent until that extent is covered again.
    auto& pending = continuation.remainders;
    const DirectedFace first{face.source, face.recipient, face.root, face.side};
    auto entry = pending.lower_bound(first);
    while (entry != pending.end() && entry->first.source == face.source && entry->first.recipient == face.recipient) {
        if (includes(face, entry->first)) {
            if (!combine(request.amount, entry->second)) {
                return false;
            }
            entry = pending.erase(entry);
        } else {
            ++entry;
        }
    }
    const auto quantum = static_cast<QuantityCount>(UnsignedCount{1} << request.withheldBits);
    const auto release = [quantum](QuantityCount& value) {
        const auto residual = value % quantum;
        value -= residual;
        return residual;
    };
    MaterialBalance residual{0, release(request.amount.internalEnergy)};
    for (unsigned axis = 0; axis < 3; ++axis) {
        residual.momentum[axis] = release(request.amount.momentum[axis]);
    }
    if (residual != MaterialBalance{}) {
        pending.emplace(face, residual);
    }
    return true;
}

// Rounding cumulative shares makes the last nonzero result absorb precisely
// the unspent counts. Rotate the first outlet in canonical order on subsequent
// competitions so that an indivisible quantum does not always go to one face.
bool apportion(FaceContinuation& continuation, const MaterialPortion& source, std::span<FaceProposal*> requests) {
    UnsignedCount total{};
    for (const auto* request : requests) {
        if (__builtin_add_overflow(total, static_cast<UnsignedCount>(request->amount.mass), &total)) {
            return false;
        }
    }
    const auto& balance = source.balance;
    if (balance.mass <= 0 || !total) {
        return false;
    }
    if (requests.size() > 1) {
        auto& next = continuation.nextOutlet[source.identifier];
        const auto first = next % requests.size();
        std::ranges::rotate(requests, requests.begin() + first);
        next = (first + 1) % requests.size();
    }
    UnsignedCount demand{};
    MaterialBalance previous{};
    for (auto* request : requests) {
        demand += static_cast<UnsignedCount>(request->amount.mass);
        MaterialBalance cumulative;
        cumulative.mass = total > static_cast<UnsignedCount>(balance.mass)
                              ? flux::proportion(balance.mass, demand, total)
                              : static_cast<QuantityCount>(demand);
        const auto fraction = [&](QuantityCount value) {
            return flux::proportion(value, cumulative.mass, balance.mass);
        };
        cumulative.internalEnergy = fraction(balance.internalEnergy);
        auto& accepted = request->amount;
        accepted.mass = cumulative.mass - previous.mass;
        accepted.internalEnergy = cumulative.internalEnergy - previous.internalEnergy;
        for (unsigned axis = 0; axis < 3; ++axis) {
            cumulative.momentum[axis] = fraction(balance.momentum[axis]);
            accepted.momentum[axis] = cumulative.momentum[axis] - previous.momentum[axis];
        }
        previous = cumulative;
    }
    return true;
}

} // namespace

std::optional<FaceSettlement> reconcileFaces(const MaterialInventory& inventory, const FaceContinuation& continuation,
                                             std::span<const FaceProposal> proposals) {
    auto leaves = flux::disjointFaces(inventory, proposals);
    if (!leaves) {
        return {};
    }
    FaceSettlement result{{}, continuation};
    std::map<PortionAddress, std::vector<FaceProposal*>> outgoing;
    for (auto& [face, proposal] : *leaves) {
        if (proposal.channel == FaceChannel::Contact) {
            if (!contact(result.continuation, face, proposal)) {
                return {};
            }
        } else if (proposal.amount.mass) {
            outgoing[proposal.route.source].push_back(&proposal);
        }
    }
    for (auto& [source, requests] : outgoing) {
        if (!apportion(result.continuation, portionAt(inventory, source), requests)) {
            return {};
        }
    }
    for (const auto& entry : *leaves) {
        if (entry.second.amount != MaterialBalance{}) {
            result.accepted.push_back(entry.second);
        }
    }
    return result;
}

} // namespace derivean::world
