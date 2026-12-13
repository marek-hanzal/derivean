#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-layout/fn/MaterialWindow.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-transfer/fn/Parcel.hpp"
#include "world-volume/fn/Coordinates.hpp"

namespace derivean::world::transfer {
namespace {
bool capturedInterface(const MaterialInventory& inventory, Parcel& parcel) {
    const auto& cube = parcel.move.source;
    if (parcel.move.sourcePart) {
        const auto found = inventory.movingParts.find(*parcel.move.sourcePart);
        if (found == inventory.movingParts.end()) {
            return false;
        }
        const auto& layout = found->second.layout;
        if (layout.patches.size() != 1) {
            return false;
        }
        const auto& patch = layout.patches.front();
        if (!sameSite(cube, {planetPosition({layout.originMeters, layout.axes}, patch.centerInFrameMeters), layout.axes,
                             patch.edgeMeters})) {
            return false;
        }
        parcel.cut = patch.cut;
        parcel.spin = found->second.angularMomentum;
        return true;
    }
    for (const auto& part : parcel.sourceRoots) {
        const auto layout = inventory.layouts.find(part.address);
        if (layout == inventory.layouts.end()) {
            continue;
        }
        for (const auto& insert : layout->second.inserts) {
            if (sameSite(insert.cube, cube)) {
                if (insert.cut) {
                    parcel.cut = insert.cut;
                }
            } else if (overlaps(cube, insert.cube)) {
                return false;
            }
        }
    }
    if (parcel.sourceRoots.size() == 1) {
        return true;
    }
    if (parcel.sourceRoots.size() != 2) {
        return false;
    }
    const auto& first = parcel.sourceRoots.front().address;
    const auto& second = parcel.sourceRoots.back().address;
    if (first.block != second.block || first.block == centerBlock || first.root[0] != second.root[0] ||
        first.root[1] != second.root[1] || first.root[2] + 1 != second.root[2] ||
        second.root[2] < inventory.grid->transitionIntervals) {
        return false;
    }
    const auto radius =
        radialCoefficients(*inventory.grid, second.root[2])[1] + radialDisplacementMeters(inventory, second, false);
    const auto wall = sphericalCut(cube, radius, true);
    // A round trip retains the same polynomial in the same local axes.
    // Accept that one wall exactly once. A distinct second cut needs
    // multiple interfaces and cannot be represented by this parcel.
    if (parcel.cut) {
        return parcel.cut->inside == wall.inside && parcel.cut->residual == wall.residual &&
               computeVectorLengthSquared(subtractVectors(parcel.cut->center, wall.center)) == 0.;
    }
    parcel.cut = wall;
    return true;
}

bool otherSide(const MaterialInventory& inventory, const Parcel& parcel, const PortionAddress& address) {
    if (!parcel.cut) {
        return false;
    }
    if (const auto* part = std::get_if<PartIdentity>(&address.owner)) {
        const auto& fill = inventory.movingParts.at(*part).layout.patches.front().other;
        return std::ranges::find(fill.ordinals, address.ordinal) != fill.ordinals.end();
    }
    const auto& root = std::get<VolumeAddress>(address.owner);
    if (parcel.sourceRoots.size() == 2) {
        return root == parcel.sourceRoots.back().address;
    }
    for (const auto& insert : inventory.layouts.at(root).inserts) {
        if (sameSite(insert.cube, parcel.move.source)) {
            return std::ranges::find(insert.other.ordinals, address.ordinal) != insert.other.ordinals.end();
        }
    }
    return false;
}

} // namespace

std::optional<Parcel> select(const MaterialInventory& inventory, const MaterialMove& move) {
    const auto rightHanded = [](const MetricCube& box) {
        return computeDotProduct(computeCrossProduct(box.axes[0], box.axes[1]), box.axes[2]) > 0.;
    };
    if ((move.sourcePart && !inventory.movingParts.contains(*move.sourcePart)) ||
        move.source.edgeMeters != move.recipient.edgeMeters || !rightHanded(move.source) ||
        !rightHanded(move.recipient)) {
        return {};
    }
    // A pressure pulse belongs to its surrounding stock. Until a transfer
    // can split it conservatively, protect the envelope of all six faces.
    for (const auto& [root, layout] : inventory.layouts) {
        for (const auto& insert : layout.inserts) {
            if (insert.outgoing.empty()) {
                continue;
            }
            auto envelope = insert.cube;
            for (const auto& pulse : insert.outgoing) {
                envelope.edgeMeters = std::max(envelope.edgeMeters, 2. * pulse.outerMeters);
            }
            if (overlaps(move.source, envelope) || overlaps(move.recipient, envelope)) {
                return {};
            }
        }
    }
    auto source = sampleMaterial(inventory, {}, move.source);
    const auto target = intersectCube(*inventory.grid, inventory.partition, move.recipient);
    const auto leaves = intersectCube(*inventory.grid, inventory.partition, move.source);
    if (!source || !target || !leaves || source->geometry.outsideCubicMeters || target->outsideCubicMeters ||
        source->shares.empty()) {
        return {};
    }
    const auto recipient = intersectCube(*inventory.grid, {}, move.recipient);
    if (!recipient) {
        return {};
    }
    auto outgoing = materialParts(inventory, move.source, source->geometry.parts);
    auto incoming = materialParts(inventory, move.recipient, recipient->parts);
    if (!outgoing || !incoming || outgoing->empty() || incoming->empty()) {
        return {};
    }
    Parcel parcel{move};
    parcel.sourceRoots = std::move(*outgoing);
    parcel.recipientRoots = std::move(*incoming);
    if (!capturedInterface(inventory, parcel) || source->shares.size() != (parcel.cut ? 2u : 1u)) {
        return {};
    }
    for (const auto& share : source->shares) {
        if (share.region.owners.empty() || share.region.poreHost) {
            return {};
        }
        const bool other = otherSide(inventory, parcel, share.region.owners.front());
        for (const auto& address : share.region.owners) {
            const auto* part = std::get_if<PartIdentity>(&address.owner);
            if (part ? move.sourcePart != *part : move.sourcePart.has_value()) {
                return {};
            }
            const auto& portion = portionAt(inventory, address);
            const auto support = portionSupportCubicMeters(inventory, address);
            const double volume = share.volumeCubicMeters;
            if (!(volume > 0. && volume <= support * (1. + 1.e-9))) {
                return {};
            }
            MaterialBalance amount = portion.balance;
            // Entire inserts retain exact counts on a return journey.
            bool whole = part != nullptr;
            if (!part) {
                const auto layout = inventory.layouts.find(std::get<VolumeAddress>(address.owner));
                whole = layout != inventory.layouts.end() &&
                        std::ranges::any_of(layout->second.inserts, [&](const MaterialInsert& insert) {
                            return sameSite(insert.cube, move.source);
                        });
            }
            if (whole && std::abs(volume - support) > support * 1.e-9) {
                return {};
            }
            if (!whole) {
                const auto measured = makeBalance(massKilograms(amount) * (volume / support), 0.);
                if (!measured || measured->mass <= 0 || measured->mass >= amount.mass) {
                    return {};
                }
                amount = apportion(amount, measured->mass);
            }
            auto& piece = parcel.components.emplace_back();
            piece.volumeCubicMeters = volume;
            piece.other = other;
            piece.contribution = {identityAt(inventory, address), portion};
            piece.contribution.portion.balance = amount;
            if (!validContribution(inventory, piece.contribution)) {
                return {};
            }
            auto& event = piece.receipt;
            event.sourceIdentifier = portion.identifier;
            event.route.source = address;
            event.material = piece.contribution.identity;
            event.recipientMaterial = event.material;
            event.recipientComposition = portion.composition;
            event.origin = portion.origin;
            event.composition = portion.composition;
            event.originEvent = portion.originEvent;
            event.amount = amount;
            event.sourceCenterMeters = move.source.centerMeters;
            event.recipientCenterMeters = move.recipient.centerMeters;
            if (parcel.cut) {
                auto cut = *parcel.cut;
                if (other) {
                    cut.inside = !cut.inside;
                }
                const auto moments = cutMoments(cut, move.source.edgeMeters);
                if (!moments || std::abs(moments->volumeCubicMeters - volume) > 1.e-9 * volume) {
                    return {};
                }
                event.sourceCenterMeters =
                    planetPosition({move.source.centerMeters, move.source.axes}, moments->centerMeters);
                event.recipientCenterMeters =
                    planetPosition({move.recipient.centerMeters, move.recipient.axes}, moments->centerMeters);
            }
            event.source = move.source;
            event.recipient = move.recipient;
            for (const auto& leaf : leaves->parts) {
                event.sourceCells.push_back(leaf.address);
            }
            for (const auto& leaf : target->parts) {
                event.recipientCells.push_back(leaf.address);
            }
        }
    }
    if (!prepareMotion(inventory, parcel)) {
        return {};
    }
    return parcel;
}
} // namespace derivean::world::transfer
