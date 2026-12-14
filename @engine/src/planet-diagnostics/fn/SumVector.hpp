#pragma once
#include "planet-diagnostics/fn/AccumulateDifference.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>

namespace derivean::engine::planetDiagnostics::detail {
using VectorSum = std::array<world::CompensatedSum, 3>;

inline void accumulateVectorDifference(VectorSum& sum, world::Vector3Double before, world::Vector3Double after) {
    accumulateDifference(sum[0], before.coordinateX, after.coordinateX);
    accumulateDifference(sum[1], before.coordinateY, after.coordinateY);
    accumulateDifference(sum[2], before.coordinateZ, after.coordinateZ);
}

[[nodiscard]] inline world::Vector3Double combinedVector(const VectorSum& sum) {
    return {world::combined(sum[0]), world::combined(sum[1]), world::combined(sum[2])};
}
} // namespace derivean::engine::planetDiagnostics::detail
