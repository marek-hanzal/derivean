#pragma once

#include "mantle-solve/schema/Stencil.hpp"
#include "mantle-solve/service/ColumnTeam.hpp"

namespace derivean::simulation::mantle {

// The caller owns disjoint output ranges. No partial sums cross a split.
template <typename Operation> void distribute(const Stencil& matrix, std::size_t count, const Operation& operation) {
    static_assert(std::is_nothrow_invocable_v<const Operation&, std::size_t, std::size_t>);
    if (!matrix.team) {
        operation(0, count);
        return;
    }
    matrix.team->run([&](std::size_t worker, std::size_t participants) noexcept {
        operation(count * worker / participants, count * (worker + 1) / participants);
    });
}

} // namespace derivean::simulation::mantle
