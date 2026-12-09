#pragma once

#include "parallel-brittle-bonds/schema/ParallelBondLoading.hpp"
#include "parallel-brittle-bonds/schema/ParallelBondReading.hpp"

namespace derivean::simulation::parallelBrittleBonds {

// Two parallel contacts in series with a compliant driver. Sampling assumes a linear displacement history within a step.
[[nodiscard]] ParallelBondReading evaluateParallelBondLoading(const std::optional<ParallelBondReading>& previous,
    const ParallelBondLoading& loading, double imposedDisplacementMeters, double ageSeconds) noexcept;

[[nodiscard]] ParallelBondReading sampleParallelBondLoading(ParallelBondReading previous,
    const ParallelBondLoading& loading, double imposedDisplacementMeters, double ageSeconds) noexcept;

[[nodiscard]] ParallelBondReading sampleIntactParallelBondLoading(
    const ParallelBondLoading& loading, double imposedDisplacementMeters, double ageSeconds) noexcept;

} // namespace derivean::simulation::parallelBrittleBonds
