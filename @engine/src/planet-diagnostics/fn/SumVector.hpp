#pragma once
#include "matter/fn/MaterialTotals.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::engine::planetDiagnostics::detail {
using VectorSum = std::array<world::CompensatedSum, 3>;

inline void accumulateVector(VectorSum& sum, world::Vector3Double amount, double sign) {
    world::accumulate(sum[0], sign * amount.coordinateX);
    world::accumulate(sum[1], sign * amount.coordinateY);
    world::accumulate(sum[2], sign * amount.coordinateZ);
}

[[nodiscard]] inline world::Vector3Double combinedVector(const VectorSum& sum) {
    return {world::combined(sum[0]), world::combined(sum[1]), world::combined(sum[2])};
}
} // namespace derivean::engine::planetDiagnostics::detail
