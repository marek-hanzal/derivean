#include "world-flux/fn/FaceCoverage.hpp"

#include "world-face/fn/Connectivity.hpp"
#include "world-material/fn/Inventory.hpp"

#include <tuple>

namespace derivean::world::flux {
namespace {

std::optional<DirectedFace> resolveInterface(const MaterialInventory& inventory, FaceProposal& request) {
    const auto& grid = *inventory.grid;
    if (request.sourceSide >= 6 || request.begin >= request.end || !validAddress(grid, request.sourceCell) ||
        !validAddress(grid, request.recipientCell) || request.withheldBits > 126) {
        return {};
    }
    const auto& amount = request.amount;
    if (request.channel == FaceChannel::Advection) {
        if (amount.mass < 0 || request.withheldBits || amount != MaterialBalance{amount.mass}) {
            return {};
        }
    } else if (request.channel != FaceChannel::Contact || amount.mass) {
        return {};
    }
    const auto source = materialAt(inventory, request.sourceCell);
    const auto recipient = materialAt(inventory, request.recipientCell);
    const auto uniform = [&](const MaterialView& view, const PortionAddress& address) {
        return address.owner == MaterialOwner{view.owner} && address.ordinal < view.portions.size() &&
               (view.state == MaterialState::Single || view.state == MaterialState::Mixture) &&
               !inventory.layouts.contains(view.owner) && !inventory.partIndex.contains(view.owner);
    };
    if (source.owner == recipient.owner || !uniform(source, request.route.source) ||
        !uniform(recipient, request.route.recipient)) {
        return {};
    }
    const auto sourceIdentity = source.portions[request.route.source.ordinal].identifier;
    const auto recipientIdentity = recipient.portions[request.route.recipient.ordinal].identifier;
    if (!sourceIdentity || !recipientIdentity || sourceIdentity == recipientIdentity) {
        return {};
    }

    // Only the two roots own stock. A proposed descendant rectangle has to
    // touch the same root boundary, including across reversed panel axes.
    const auto surface = faceRegion(request.sourceCell, request.sourceSide);
    const auto neighbor = acrossFace(grid, surface);
    if (!neighbor || touchingRoot(*neighbor) != recipient.owner) {
        return {};
    }
    // A signed contact is one physical exchange, even when both solvers
    // report it. Recompute the rectangle in a stable frame across panel seams.
    // Advected constituents in opposing streams remain independent.
    if (request.channel == FaceChannel::Contact && sourceIdentity > recipientIdentity) {
        const auto negate = [](QuantityCount& value) {
            return !__builtin_sub_overflow(QuantityCount{}, value, &value);
        };
        if (!negate(request.amount.internalEnergy)) {
            return {};
        }
        for (auto& component : request.amount.momentum) {
            if (!negate(component)) {
                return {};
            }
        }
        std::swap(request.sourceCell, request.recipientCell);
        std::swap(request.route.source, request.route.recipient);
        request.sourceSide = neighbor->side;
        return resolveInterface(inventory, request);
    }
    const auto reverse = acrossFace(grid, faceRegion(request.recipientCell, neighbor->side));
    if (!reverse || reverse->block != surface.block || reverse->side != surface.side) {
        return {};
    }
    DirectedFace face{sourceIdentity, recipientIdentity, source.owner, request.sourceSide};
    unsigned index = 0;
    for (unsigned axis = 0; axis < 3; ++axis) {
        const auto lower = std::max(surface.bounds.lower[axis], reverse->bounds.lower[axis]);
        const auto upper = std::min(surface.bounds.upper[axis], reverse->bounds.upper[axis]);
        if (axis == request.sourceSide / 2) {
            if (lower != upper) {
                return {};
            }
            continue;
        }
        if (lower >= upper) {
            return {};
        }
        const auto offset = source.owner.root[axis];
        face.lower[index] = static_cast<std::uint32_t>(std::ldexp(lower - offset, maximumRefinements));
        face.upper[index++] = static_cast<std::uint32_t>(std::ldexp(upper - offset, maximumRefinements));
    }
    return face;
}

using Contribution = ResolvedFaces::value_type;

auto direction(const Contribution& entry) {
    // A material parcel becomes a separate portion. Picking another ambient
    // constituent at its destination does not authorize a second posting.
    const auto recipient = entry.second.channel == FaceChannel::Contact ? entry.first.recipient : 0;
    return std::tuple{entry.first.source, recipient, entry.second.channel, entry.second.sourceSide};
}

// Only a coverage check. Parametric area times solver subdivisions fits in
// 48 + 64 bits. All physical quantities have already been integrated in SI.
UnsignedCount extent(const Contribution& entry) {
    static_assert(2 * maximumRefinements + 64 <= 128);
    const auto& face = entry.first;
    return UnsignedCount{entry.second.end - entry.second.begin} * (face.upper[0] - face.lower[0]) *
           (face.upper[1] - face.lower[1]);
}

UnsignedCount intersectionSize(const Contribution& first, const Contribution& second) {
    const auto earlier = std::max(first.second.begin, second.second.begin);
    const auto later = std::min(first.second.end, second.second.end);
    if (earlier >= later) {
        return 0;
    }
    UnsignedCount result = later - earlier;
    for (unsigned axis = 0; axis < 2; ++axis) {
        const auto lower = std::max(first.first.lower[axis], second.first.lower[axis]);
        const auto upper = std::min(first.first.upper[axis], second.first.upper[axis]);
        if (lower >= upper) {
            return 0;
        }
        result *= upper - lower;
    }
    return result;
}

} // namespace

std::optional<ResolvedFaces> disjointFaces(const MaterialInventory& inventory,
                                           std::span<const FaceProposal> proposals) {
    if (!inventory.grid) {
        return {};
    }
    ResolvedFaces ordered;
    for (auto proposal : proposals) {
        const auto face = resolveInterface(inventory, proposal);
        if (!face) {
            return {};
        }
        ordered.emplace_back(*face, proposal);
    }
    std::ranges::sort(ordered, {}, [](const Contribution& entry) {
        return std::tuple{direction(entry), extent(entry), entry.first.lower, entry.first.upper, entry.second.begin};
    });

    // Berger & Colella (1989), §3, pp. 69–70. Replace a parent only on
    // complete fine coverage. Missing pieces and repeated postings are errors.
    ResolvedFaces leaves;
    std::size_t group = 0;
    const Contribution* previous = nullptr;
    for (const auto& candidate : ordered) {
        if (!previous || direction(*previous) != direction(candidate)) {
            group = leaves.size();
        } else if (previous->first.lower == candidate.first.lower && previous->first.upper == candidate.first.upper &&
                   previous->second.begin == candidate.second.begin && previous->second.end == candidate.second.end) {
            return {};
        }
        previous = &candidate;
        UnsignedCount covered{};
        for (auto index = group; index < leaves.size(); ++index) {
            const auto overlap = intersectionSize(candidate, leaves[index]);
            if (overlap && overlap != extent(leaves[index])) {
                return {};
            }
            covered += overlap;
        }
        if (!covered) {
            leaves.push_back(candidate);
        } else if (covered != extent(candidate)) {
            return {};
        }
    }
    // Coverage uses smallest supports first, but signed tails must be settled
    // in physical order even if a later interval happens to be shorter.
    std::ranges::sort(leaves, {}, [](const Contribution& entry) {
        return std::tuple{entry.second.begin, entry.second.end, entry.first, entry.second.channel};
    });
    return leaves;
}
} // namespace derivean::world::flux
