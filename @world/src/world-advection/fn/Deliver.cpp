#include "world-advection/fn/Deliver.hpp"
#include "world-advection/fn/SweepBands.hpp"
#include "world-balance/fn/PostChange.hpp"
#include "world-flux/fn/Proportion.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include <algorithm>
#include <limits>

namespace derivean::world {
namespace {

MaterialBalance split(const MaterialBalance& source, QuantityCount mass) {
    if (mass == source.mass) {
        return source;
    }
    const auto share = [&](QuantityCount quantity) {
        return flux::proportion(quantity, mass, source.mass);
    };
    return {mass,
            share(source.internalEnergy),
            {share(source.momentum[0]), share(source.momentum[1]), share(source.momentum[2])}};
}

bool attach(MaterialInventory& inventory, std::vector<MaterialPortion>& stock, std::size_t start,
            MaterialPortion parcel) {
    // Only the adjacent stratum can coalesce. Never jump across another origin.
    for (auto index = stock.size(); index > start; --index) {
        auto& surface = stock[index - 1];
        const bool host = index == start + 1;
        if ((!host && surface.entrySide != parcel.entrySide) ||
            ((!host || surface.throughSide == parcel.entrySide) &&
             (surface.entryRadialIndex != parcel.entryRadialIndex ||
              surface.donorRadialIndex != parcel.donorRadialIndex))) {
            continue;
        }
        if (surface.origin == parcel.origin && surface.originEvent == parcel.originEvent &&
            surface.composition == parcel.composition) {
            return postChange(surface.balance, parcel.balance);
        }
        break;
    }
    if (inventory.nextIdentifier == std::numeric_limits<std::uint64_t>::max()) {
        return false;
    }
    parcel.identifier = inventory.nextIdentifier++;
    stock.push_back(parcel);
    return true;
}

void becomeHost(MaterialPortion& portion) {
    portion.throughSide = portion.entrySide < 4 ? portion.entrySide : 6;
    portion.entrySide = 6;
    portion.transportedVolumeCubicMeters = 0.;
}

bool remapInserts(MaterialLayout& layout, std::span<const MaterialPortion> previous, std::size_t promoted,
                  std::size_t count) {
    if (layout.supportCubicMeters.size() != previous.size() || !layout.patches.empty()) {
        return false;
    }
    auto& support = layout.supportCubicMeters;
    const auto compact = [&](MaterialFill& fill) {
        for (auto& ordinal : fill.ordinals) {
            if (!ordinal || ordinal >= previous.size() || isAdvected(previous[ordinal])) {
                return false;
            }
            const auto prior = previous.subspan(1, ordinal - 1);
            ordinal -= std::ranges::count_if(prior,
                                             [](const auto& portion) {
                                                 return !portion.balance.mass;
                                             }) +
                       (promoted > 0 && promoted < ordinal);
        }
        return true;
    };
    for (auto& insert : layout.inserts) {
        if (!compact(insert.fill) || !compact(insert.other)) {
            return false;
        }
    }
    // The host entry holds the shared support even if a new stock now owns it.
    std::size_t next = 1;
    for (std::size_t index = 1; index < previous.size(); ++index) {
        if (previous[index].balance.mass && index != promoted) {
            support[next++] = support[index];
        }
    }
    support.resize(next);
    support.resize(count, support.front());
    return true;
}
} // namespace

bool dispatch(std::span<MaterialPortion> source, const VolumeAddress& donor, const VolumeAddress& receiver,
              unsigned exitSide, unsigned entrySide, QuantityCount mass, std::vector<Delivery>& deliveries,
              std::size_t& first, MaterialBalance& moved) {
    if (source.empty() || exitSide >= 6 || entrySide >= 6 || mass <= 0) {
        return false;
    }
    const auto previous = first;
    const auto start = deliveries.size();
    const auto take = [&](MaterialPortion& portion, QuantityCount request, std::uint32_t band) {
        const auto amount = std::min(request, portion.balance.mass);
        if (!amount) {
            return true;
        }
        auto parcel = portion;
        parcel.entrySide = static_cast<std::uint8_t>(entrySide);
        parcel.throughSide = 6;
        parcel.donorRadialIndex = entrySide < 4 ? donor.root[2] : 0;
        parcel.entryRadialIndex = entrySide < 4 ? band : 0;
        parcel.balance = split(portion.balance, amount);
        if (!postChange(portion.balance, parcel.balance, true) || !postChange(moved, parcel.balance)) {
            return false;
        }
        // The first material across travels furthest from the receiving face.
        if (deliveries.size() == start) {
            first = start + 1;
        } else {
            deliveries.back().next = deliveries.size() + 1;
        }
        deliveries.push_back({parcel, previous});
        mass -= amount;
        return true;
    };
    const auto opposite = exitSide ^ 1U;
    const auto through = source.front().throughSide;
    if (exitSide < 4 && !sweepBands(source, exitSide, donor.root[2], receiver.root[2], mass, true, take)) {
        return false;
    }
    if (exitSide >= 4) {
        for (auto index = source.size(); index > 1 && mass; --index) {
            auto& portion = source[index - 1];
            if (portion.entrySide == exitSide && !take(portion, mass, donor.root[2])) {
                return false;
            }
        }
    }
    if (mass && through != opposite && !take(source.front(), mass, donor.root[2])) {
        return false;
    }
    if (mass && opposite < 4 && !sweepBands(source, opposite, donor.root[2], receiver.root[2], mass, false, take)) {
        return false;
    }
    for (const bool axial : {true, false}) {
        if (!mass) {
            break;
        }
        for (auto& portion : source.subspan(1)) {
            if (isAdvected(portion) && ((portion.entrySide == opposite) == axial) &&
                !take(portion, mass, donor.root[2])) {
                return false;
            }
            if (!mass) {
                break;
            }
        }
    }
    return mass == 0;
}

bool receiveStock(MaterialInventory& inventory, const VolumeAddress& owner, std::span<const MaterialPortion> previous,
                  std::initializer_list<DeliveryList> deliveries, std::vector<MaterialPortion>& destination) {
    if (previous.empty()) {
        return false;
    }
    const auto start = destination.size();
    destination.push_back(previous.front());
    std::size_t promoted = 0;
    for (std::size_t index = 1; index < previous.size(); ++index) {
        const auto& portion = previous[index];
        if (!portion.balance.mass) {
            if (portion.balance != MaterialBalance{} || !isAdvected(portion)) {
                return false;
            }
        } else if (!destination[start].balance.mass && isAdvected(portion)) {
            promoted = index;
            destination[start] = portion;
            becomeHost(destination[start]);
        } else {
            destination.push_back(portion);
        }
    }
    for (const auto& list : deliveries) {
        for (auto next = list.first; next; next = list.entries[next - 1].next) {
            const auto& arrival = list.entries[next - 1].portion;
            if (!destination[start].balance.mass) {
                if (inventory.nextIdentifier == std::numeric_limits<std::uint64_t>::max()) {
                    return false;
                }
                destination[start] = arrival;
                destination[start].identifier = inventory.nextIdentifier++;
                becomeHost(destination[start]);
            } else if (!attach(inventory, destination, start, arrival)) {
                return false;
            }
        }
    }
    if (destination[start].balance.mass <= 0) {
        return false;
    }
    const auto layout = inventory.layouts.find(owner);
    return layout == inventory.layouts.end() ||
           remapInserts(layout->second, previous, promoted, destination.size() - start);
}
} // namespace derivean::world
