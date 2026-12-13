#include "world-advection/fn/Deliver.hpp"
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
        if (index != start + 1 && surface.entrySide != parcel.entrySide) {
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

bool remapInserts(MaterialLayout& layout, std::span<const MaterialPortion> previous, std::size_t count) {
    if (layout.supportCubicMeters.size() != previous.size() || !layout.patches.empty()) {
        return false;
    }
    auto& support = layout.supportCubicMeters;
    const auto compact = [&](MaterialFill& fill) {
        for (auto& ordinal : fill.ordinals) {
            ordinal -= std::ranges::count_if(previous.first(ordinal), [](const auto& portion) {
                return !portion.balance.mass;
            });
        }
    };
    for (auto& insert : layout.inserts) {
        compact(insert.fill);
        compact(insert.other);
    }
    std::size_t next = 0;
    for (std::size_t index = 0; index < previous.size(); ++index) {
        if (previous[index].balance.mass) {
            support[next++] = support[index];
        }
    }
    // The host entry holds the shared support. Individual volumes follow the live mass split.
    support.resize(next);
    support.resize(count, support.front());
    return true;
}
} // namespace

bool dispatch(std::span<MaterialPortion> source, unsigned exitSide, unsigned entrySide, QuantityCount mass,
              std::vector<Delivery>& deliveries, std::size_t& first, MaterialBalance& moved) {
    if (source.empty() || exitSide >= 6 || entrySide >= 6 || mass <= 0) {
        return false;
    }
    const auto previous = first;
    const auto start = deliveries.size();
    const auto take = [&](MaterialPortion& portion) {
        const auto amount = std::min(mass, portion.balance.mass);
        if (!amount) {
            return true;
        }
        auto parcel = portion;
        parcel.entrySide = static_cast<std::uint8_t>(entrySide);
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
    for (auto index = source.size(); index > 1 && mass; --index) {
        auto& portion = source[index - 1];
        if (portion.entrySide == exitSide && !take(portion)) {
            return false;
        }
    }
    return !mass || (take(source.front()) && !mass);
}

bool receiveStock(MaterialInventory& inventory, const VolumeAddress& owner, std::span<const MaterialPortion> previous,
                  std::initializer_list<DeliveryList> deliveries, std::vector<MaterialPortion>& destination) {
    if (previous.empty() || previous.front().balance.mass <= 0) {
        return false;
    }
    const auto start = destination.size();
    for (const auto& portion : previous) {
        if (portion.balance.mass > 0) {
            destination.push_back(portion);
        } else if (portion.balance != MaterialBalance{} || !isAdvected(portion)) {
            return false;
        }
    }
    for (const auto& list : deliveries) {
        for (auto next = list.first; next; next = list.entries[next - 1].next) {
            if (!attach(inventory, destination, start, list.entries[next - 1].portion)) {
                return false;
            }
        }
    }
    const auto layout = inventory.layouts.find(owner);
    return layout == inventory.layouts.end() || remapInserts(layout->second, previous, destination.size() - start);
}
} // namespace derivean::world
