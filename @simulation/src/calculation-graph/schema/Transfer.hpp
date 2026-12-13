#pragma once
#include <cstdint>

namespace derivean::simulation::graph {
// Keep runtime endpoints and all carried quantities in one proposal throughout the balance.
template <typename Amount> struct Transfer {
    std::uint64_t source;
    std::uint64_t recipient;
    Amount amount;
};
} // namespace derivean::simulation::graph
