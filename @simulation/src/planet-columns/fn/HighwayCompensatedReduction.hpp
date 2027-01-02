#pragma once

#include "matter/fn/MaterialTotals.hpp"

#include <hwy/highway.h>

#include <cstddef>

namespace derivean::simulation::planetColumns {

// Register-resident Highway SIMD Neumaier compensated accumulator eliminating per-iteration stack spills
// (highway::Store + scalar loop) while preserving deterministic fixed-lane reduction order (1T == NT bitwise parity).
template <typename DoubleTag> struct HighwayCompensatedAccumulator {
    using VectorType = hwy::HWY_NAMESPACE::Vec<DoubleTag>;

    DoubleTag tag{};
    VectorType sum;
    VectorType compensation;

    explicit HighwayCompensatedAccumulator(DoubleTag doubleTag) noexcept
        : tag(doubleTag), sum(hwy::HWY_NAMESPACE::Zero(doubleTag)), compensation(hwy::HWY_NAMESPACE::Zero(doubleTag)) {
    }

    void accumulate(VectorType value) noexcept {
        namespace highway = hwy::HWY_NAMESPACE;
        const VectorType nextSum = highway::Add(sum, value);
        const auto sumHasLargerMagnitude = highway::Ge(highway::Abs(sum), highway::Abs(value));
        const VectorType residual =
            highway::IfThenElse(sumHasLargerMagnitude, highway::Add(highway::Sub(sum, nextSum), value),
                                highway::Add(highway::Sub(value, nextSum), sum));
        compensation = highway::Add(compensation, residual);
        sum = nextSum;
    }

    void flushInto(world::CompensatedSum& scalarTarget) const noexcept {
        namespace highway = hwy::HWY_NAMESPACE;
        const std::size_t laneCount = highway::Lanes(tag);
        alignas(64) double laneSums[16]{};
        alignas(64) double laneCompensations[16]{};
        highway::Store(sum, tag, laneSums);
        highway::Store(compensation, tag, laneCompensations);
        for (std::size_t lane = 0U; lane < laneCount; ++lane) {
            world::accumulate(scalarTarget, laneSums[lane]);
            world::accumulate(scalarTarget, laneCompensations[lane]);
        }
    }
};

} // namespace derivean::simulation::planetColumns
