#include "world-layout/fn/PatchGeometry.hpp"
#include "world-transfer/fn/CarryPulse.hpp"
#include "world-transfer/fn/FixedStock.hpp"

namespace derivean::world::transfer {
namespace {

bool eraseOrdinal(MaterialLayout& layout, std::size_t index) {
    const auto compact = [=](MaterialFill& fill) {
        if (fill.poreHost) {
            if (*fill.poreHost == index) {
                return false;
            }
            if (*fill.poreHost > index) {
                --*fill.poreHost;
            }
        }
        std::erase(fill.ordinals, index);
        for (auto& ordinal : fill.ordinals) {
            if (ordinal > index) {
                --ordinal;
            }
        }
        return true;
    };
    if (!compact(layout.background)) {
        return false;
    }
    for (auto& patch : layout.patches) {
        if (!compact(patch.fill) || !compact(patch.other)) {
            return false;
        }
    }
    for (auto& insert : layout.inserts) {
        if (!compact(insert.fill) || !compact(insert.other)) {
            return false;
        }
    }
    layout.supportCubicMeters.erase(layout.supportCubicMeters.begin() + index);
    return true;
}

bool withdrawRoot(MaterialInventory& candidate, Parcel& parcel, VolumeAddress root) {
    const auto view = materialAt(candidate, root);
    auto stock = fixedStock(view);
    auto& layout = editLayout(candidate, view);
    auto* hole = insertAt(layout, parcel.move.source);
    if (!hole || !withdrawPulses(layout, root, parcel)) {
        return false;
    }
    hole->fill = {};
    hole->other = {};
    hole->cut.reset();
    for (auto& component : parcel.components) {
        auto& outgoing = component.contribution.portion;
        if (component.receipt.route.source.owner != MaterialOwner{root}) {
            continue;
        }
        if (!carryPulses(component)) {
            return false;
        }
        const auto found = std::ranges::find_if(stock, [&](const auto& entry) {
            return entry.portion.identifier == component.receipt.sourceIdentifier;
        });
        if (found == stock.end()) {
            return false;
        }
        const auto index = static_cast<std::size_t>(found - stock.begin());
        auto& retained = found->portion.balance;
        const auto& amount = component.receipt.amount;
        if (retained.mass < amount.mass) {
            return false;
        }
        if (retained.mass == amount.mass) {
            if (retained != amount || !eraseOrdinal(layout, index)) {
                return false;
            }
            stock.erase(found);
        } else {
            if (candidate.nextIdentifier == std::numeric_limits<std::uint64_t>::max()) {
                return false;
            }
            outgoing.identifier = candidate.nextIdentifier++;
            subtract(retained, amount);
            layout.supportCubicMeters[index] -= component.volumeCubicMeters;
            if (!(layout.supportCubicMeters[index] > 0.)) {
                return false;
            }
        }
    }
    return replaceMaterial(candidate, root, stock);
}
} // namespace

bool withdraw(MaterialInventory& candidate, Parcel& parcel) {
    if (const auto& part = parcel.move.sourcePart) {
        const auto found = candidate.movingParts.find(*part);
        if (found == candidate.movingParts.end() || found->second.portions.size() != parcel.components.size()) {
            return false;
        }
        for (const auto& [route, amount] : candidate.remainders) {
            if (route.source.owner == MaterialOwner{*part} || route.recipient.owner == MaterialOwner{*part}) {
                return false;
            }
        }
        for (auto root : found->second.indexedRoots) {
            auto& references = candidate.partIndex.at(root);
            std::erase_if(references, [&](const auto& key) {
                return key.part == *part;
            });
            if (references.empty()) {
                candidate.partIndex.erase(root);
            }
        }
        candidate.movingParts.erase(found);
        return true;
    }
    for (const auto& part : parcel.sourceRoots) {
        if (!withdrawRoot(candidate, parcel, part.address)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::world::transfer
