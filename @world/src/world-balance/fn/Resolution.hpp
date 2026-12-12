#pragma once

#include "world-balance/fn/Quantities.hpp"
#include "world-material/schema/MaterialView.hpp"

#include <cmath>
#include <ranges>
#include <stdexcept>

namespace derivean::world {

// Gap to the next smaller binary64 mass. It depends on the selected stock, not the zoom.
[[nodiscard]] inline double massProjectionStepKilograms(const MaterialBalance& balance) noexcept {
    const auto mass = massKilograms(balance);
    return mass - std::nextafter(mass, 0.);
}

[[nodiscard]] inline auto localRemainders(const MaterialView& view) {
    if (!view.inventory) {
        throw std::invalid_argument("Remainders require a resolved volume address");
    }
    return view.inventory->remainders | std::views::filter([owner = view.owner](const auto& entry) {
               return entry.first.source.owner == MaterialOwner{owner} ||
                      entry.first.recipient.owner == MaterialOwner{owner};
           });
}

} // namespace derivean::world
