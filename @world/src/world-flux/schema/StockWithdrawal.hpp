#pragma once

#include "world-flux/schema/PreparedProportion.hpp"

namespace derivean::world::flux {

// One cumulative allocation per donor, private to this interval.
struct StockWithdrawal {
    MaterialBalance sent{};
    PreparedProportion divisor{};
};

} // namespace derivean::world::flux
