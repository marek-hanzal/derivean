#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <array>

namespace derivean::engine::planetDiagnostics::detail {

template <typename Sum> using VectorSum = std::array<Sum, 3>;

template <typename Sum> void accumulateVector(VectorSum<Sum>& sum, core::Vector3Double amount, double sign) {
    world::accumulate(sum[0], sign * amount.coordinateX);
    world::accumulate(sum[1], sign * amount.coordinateY);
    world::accumulate(sum[2], sign * amount.coordinateZ);
}

template <typename Sum> [[nodiscard]] core::Vector3Double combinedVector(const VectorSum<Sum>& sum) {
    return {world::combined(sum[0]), world::combined(sum[1]), world::combined(sum[2])};
}

} // namespace derivean::engine::planetDiagnostics::detail
