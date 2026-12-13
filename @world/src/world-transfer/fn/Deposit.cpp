#include "world-balance/fn/Quantities.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-transfer/fn/CarryPulse.hpp"
#include "world-transfer/fn/FixedStock.hpp"
#include "world-transfer/fn/InsertSupport.hpp"
#include "world-volume/fn/Coordinates.hpp"

namespace derivean::world::transfer {
namespace {

bool placeComponent(MaterialInventory& inventory, const Parcel& parcel, ParcelComponent& component) {
    auto balance = component.contribution.portion.balance;
    auto remainingReceipt = component.receipt.amount;
    double remaining = 0.;
    std::vector<VoxelPart> fragments;
    for (const auto& root : parcel.recipientRoots) {
        const double volume =
            insertVolumeCubicMeters(inventory, parcel.move.recipient, root, parcel.cut, component.other);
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
        std::optional<double> upper;
        if (!component.pulses.empty() && &root != &fragments.back()) {
            const auto& second = fragments.back().address;
            if (fragments.size() != 2 || root.address.block != second.block || root.address.root[0] != second.root[0] ||
                root.address.root[1] != second.root[1] || root.address.root[2] + 1 != second.root[2] ||
                second.root[2] < inventory.grid->transitionIntervals) {
                return false;
            }
            upper = radialCoefficients(*inventory.grid, second.root[2])[1] +
                    radialDisplacementMeters(inventory, second, false);
        }
        if (!depositPulses(*insert, event, component.pulses, upper)) {
            return false;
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
    for (auto& component : parcel.components) {
        if (!placeComponent(inventory, parcel, component)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::world::transfer
