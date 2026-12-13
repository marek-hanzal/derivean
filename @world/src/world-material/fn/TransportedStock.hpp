#pragma once

#include "world-balance/fn/Quantities.hpp"
#include "world-material/schema/MaterialView.hpp"

namespace derivean::world {

inline bool isAdvected(const MaterialPortion& portion) noexcept {
    return portion.entrySide < 6;
}

inline bool transportedStock(const MaterialView& view, const MaterialPortion& portion) noexcept {
    return isAdvected(portion) || (&portion == view.portions.data() && portion.origin != view.owner);
}

inline double advectedMassFraction(const MaterialView& view) noexcept {
    double transported = 0.;
    double total = 0.;
    for (const auto& portion : view.portions) {
        const double mass = massKilograms(portion.balance);
        total += mass;
        if (transportedStock(view, portion)) {
            transported += mass;
        }
    }
    return total > 0. ? transported / total : 0.;
}

} // namespace derivean::world
