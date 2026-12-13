#pragma once

#include "world-flux/fn/Proportion.hpp"
#include "world-material/schema/MaterialPortion.hpp"
#include <algorithm>
#include <map>
#include <span>

namespace derivean::world {

// A lateral inlet can occupy several parallel bands all the way to the
// opposite wall. Each band advances by the same fraction of its mass.
// Within it, forward motion consumes the oldest stock, reversal the newest.
template <class Take>
bool sweepBands(std::span<MaterialPortion> source, unsigned side, std::uint32_t donor, std::uint32_t neighbor,
                QuantityCount request, bool reverse, const Take& take) {
    const auto included = [&](const MaterialPortion& portion) {
        return (portion.entrySide == side || portion.throughSide == side) && portion.balance.mass &&
               (!reverse || portion.donorRadialIndex == neighbor);
    };
    const auto withdraw = [&](std::uint32_t band, QuantityCount quota, std::uint32_t outgoing) {
        for (std::size_t offset = 0; offset < source.size() && quota; ++offset) {
            auto& portion = source[reverse ? source.size() - 1 - offset : offset];
            if (portion.entryRadialIndex != band || !included(portion)) {
                continue;
            }
            const auto debit = std::min(quota, portion.balance.mass);
            if (!take(portion, debit, outgoing)) {
                return false;
            }
            quota -= debit;
        }
        return true;
    };
    const auto first = std::ranges::find_if(source, included);
    if (first == source.end()) {
        return true;
    }
    const auto band = first->entryRadialIndex;
    if (std::none_of(first + 1, source.end(), [&](const auto& portion) {
            return included(portion) && portion.entryRadialIndex != band;
        })) {
        return withdraw(band, request, donor);
    }
    std::map<std::uint32_t, QuantityCount> bands;
    QuantityCount total = 0;
    for (const auto& portion : source) {
        if (included(portion)) {
            if (__builtin_add_overflow(total, portion.balance.mass, &total)) {
                return false;
            }
            bands[portion.entryRadialIndex] += portion.balance.mass;
        }
    }
    auto remaining = std::min(request, total);
    for (const auto& [index, mass] : bands) {
        const auto quota = flux::proportion(remaining, mass, total);
        if (!withdraw(index, quota, index)) {
            return false;
        }
        remaining -= quota;
        total -= mass;
    }
    return remaining == 0;
}

} // namespace derivean::world
