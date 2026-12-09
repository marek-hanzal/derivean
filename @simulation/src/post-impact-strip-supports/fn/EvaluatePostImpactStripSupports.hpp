#pragma once

#include "parallel-brittle-bonds/schema/ParallelBondReading.hpp"
#include "post-impact-lid-bond/schema/LidBondGeometry.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] parallelBrittleBonds::ParallelBondReading evaluatePostImpactStripSupports(
    const std::optional<parallelBrittleBonds::ParallelBondReading>& previous, LidBondGeometry geometry,
    double tractionPascals, double ageSeconds, double fractionOfStep = 1.0) noexcept;

[[nodiscard]] parallelBrittleBonds::ParallelBondReading sampleIntactPostImpactStripSupports(
    LidBondGeometry geometry, double tractionPascals, double ageSeconds) noexcept;

} // namespace derivean::simulation::postImpact
