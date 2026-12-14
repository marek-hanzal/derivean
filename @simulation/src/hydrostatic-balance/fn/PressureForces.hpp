#pragma once
#include "gravity/schema/GravityField.hpp"
#include "hydrostatic-balance/schema/BalanceError.hpp"
#include "hydrostatic-balance/schema/OccupiedShell.hpp"
#include <span>

namespace derivean::simulation::hydrostatic::balance {
[[nodiscard]] std::expected<std::vector<OccupiedShell>, BalanceError> measureShells(
    const gravity::GravityField& source, std::span<const std::size_t> layerByPoint);
[[nodiscard]] std::expected<std::vector<world::Vector3Double>, BalanceError> pressureForces(
    const gravity::GravityField& source, std::span<const OccupiedShell> shells,
    std::span<const double> recoveredPressurePascals);
} // namespace derivean::simulation::hydrostatic::balance
