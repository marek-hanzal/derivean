#include "world-balance/fn/Quantities.hpp"
#include "world-contact/fn/Window.hpp"
#include "world-cut/fn/CarriedCut.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-transfer/fn/FixedStock.hpp"

namespace derivean::world::transfer {
namespace {

double occupied(const MaterialInventory& inventory, const Parcel& parcel, const VoxelPart& root, bool other) {
    if (!parcel.cut) {
        return root.volumeCubicMeters;
    }
    const auto& box = parcel.move.recipient;
    auto window = intersection::cellWindow(*inventory.grid, box, root.address);
    auto cut = *parcel.cut;
    if (other) {
        cut.inside = !cut.inside;
    }
    window.cuts.push_back(positionedCut(cut, {box.centerMeters, box.axes}, box.centerMeters));
    return intersection::windowVolume(window, box);
}

bool placeComponent(MaterialInventory& inventory, const Parcel& parcel, const ParcelComponent& component,
                    const std::vector<VoxelPart>& roots) {
    auto balance = component.contribution.portion.balance;
    auto remainingReceipt = component.receipt.amount;
    double remaining = 0.;
    std::vector<VoxelPart> fragments;
    for (const auto& root : roots) {
        const double volume = occupied(inventory, parcel, root, component.other);
        if (!(volume >= 0.)) {
            return false;
        }
        if (volume > 0.) {
            fragments.push_back({root.address, volume});
        }
        remaining += volume;
    }
    if (fragments.empty() || std::abs(remaining - component.volumeCubicMeters) > component.volumeCubicMeters * 1.e-9) {
        return false;
    }
    const bool split = fragments.size() > 1;
    for (const auto& root : fragments) {
        const double volume = root.volumeCubicMeters;
        const auto view = materialAt(inventory, root.address);
        auto stock = fixedStock(view);
        auto& layout = editLayout(inventory, view);
        auto* insert = insertAt(layout, parcel.move.recipient);
        if (!insert) {
            return false;
        }
        insert->cut = parcel.cut;
        auto& fill = component.other ? insert->other : insert->fill;
        fill.ordinals.push_back(stock.size());
        layout.supportCubicMeters.push_back(volume);
        auto entry = component.contribution;
        if (&root != &fragments.back()) {
            const auto part = makeBalance(massKilograms(balance) * (volume / remaining), 0.);
            if (!part || part->mass <= 0 || part->mass >= balance.mass) {
                return false;
            }
            entry.portion.balance = apportion(balance, part->mass);

        } else {
            entry.portion.balance = balance;
        }
        if (split) {
            if (inventory.nextIdentifier == std::numeric_limits<std::uint64_t>::max()) {
                return false;
            }
            entry.portion.identifier = inventory.nextIdentifier++;
        }
        auto event = component.receipt;
        event.route.recipient = {root.address, stock.size()};
        event.recipientIdentifier = entry.portion.identifier;
        if (split) {
            const auto share =
                massKilograms(entry.portion.balance) / massKilograms(component.contribution.portion.balance);
            event.amount = apportion(remainingReceipt, entry.portion.balance.mass);
            event.kineticEnergyChangeJoules *= share;
            event.impulseKilogramMetersPerSecond = scaleVector(event.impulseKilogramMetersPerSecond, share);
            event.angularImpulseKilogramSquareMetersPerSecond =
                scaleVector(event.angularImpulseKilogramSquareMetersPerSecond, share);
        }
        subtract(remainingReceipt, event.amount);
        inventory.history.push_back(std::move(event));
        stock.push_back(entry);
        if (!replaceMaterial(inventory, root.address, stock)) {
            return false;
        }
        subtract(balance, entry.portion.balance);
        remaining -= volume;
    }
    return remainingReceipt == MaterialBalance{} && balance == MaterialBalance{} &&
           std::abs(remaining) <= component.volumeCubicMeters * 1.e-9;
}
} // namespace

bool deposit(MaterialInventory& inventory, Parcel& parcel) {
    const auto& box = parcel.move.recipient;
    const auto space = sampleMaterial(inventory, {}, box);
    if (!space || space->geometry.outsideCubicMeters || space->shares.empty() ||
        !std::ranges::all_of(space->shares, [](const auto& share) {
            return share.region.state == MaterialState::Empty;
        })) {
        return false;
    }
    if (parcel.move.recipientPart) {
        return deliverPart(inventory, parcel);
    }
    for (const auto& component : parcel.components) {
        if (!placeComponent(inventory, parcel, component, space->geometry.parts)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::world::transfer
