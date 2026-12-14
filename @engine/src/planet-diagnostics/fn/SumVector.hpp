#pragma once
#include "matter/fn/MaterialTotals.hpp"
#include "planet-diagnostics/fn/EndpointSum.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::engine::planetDiagnostics::detail {
template <typename Sum> using VectorSum = std::array<Sum, 3>;

template <typename Sum> void accumulateVector(VectorSum<Sum>& sum, world::Vector3Double amount, double sign) {
    using world::accumulate;
    accumulate(sum[0], sign * amount.coordinateX);
    accumulate(sum[1], sign * amount.coordinateY);
    accumulate(sum[2], sign * amount.coordinateZ);
}

template <typename Sum> [[nodiscard]] world::Vector3Double combinedVector(const VectorSum<Sum>& sum) {
    using world::combined;
    return {combined(sum[0]), combined(sum[1]), combined(sum[2])};
}
} // namespace derivean::engine::planetDiagnostics::detail
