#pragma once

#include "relief-potential/schema/ReliefWorkspace.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <span>

namespace derivean::simulation::planet {

// Own a copy of the exact transform so the same grid can share it across advances.
[[nodiscard]] std::shared_ptr<const ReliefFactors> prepareReliefFactors(const BuoyancyOperator& transform);

// Solve -R² Δs potential = input minus its area mean for both fields on the supplied grid.
// The potential has zero area mean and the units of the input. Failure preserves the last result.
[[nodiscard]] bool reliefPotential(const world::WorldGrid& grid, const BuoyancyOperator& transform,
                                   std::span<const std::array<double, 2>> input, ReliefWorkspace& workspace);

} // namespace derivean::simulation::planet
