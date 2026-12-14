#pragma once
#include "gravity-tree/schema/GravityTotals.hpp"
#include "gravity/schema/GravityMechanicsError.hpp"
#include <expected>

namespace derivean::simulation::gravity::tree {
using Status = std::expected<void, GravityMechanicsError>;

void addContribution(VectorSum& total, world::Vector3Double contribution);
world::Vector3Double resultant(const VectorSum& total);
Status directInteraction(GravityTotals& totals, std::size_t first, std::size_t second);
Status traverse(GravityTotals& totals);
} // namespace derivean::simulation::gravity::tree
