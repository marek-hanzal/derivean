#pragma once

#include <cstdint>

namespace derivean::core::graph {

// Keep runtime endpoints and all carried quantities in one proposal throughout the balance.
template <typename Amount> struct Transfer {
    std::uint64_t source;
    std::uint64_t recipient;
    Amount amount;
};

} // namespace derivean::core::graph
