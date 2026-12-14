#pragma once
#include "gravity-tree/fn/Traversal.hpp"
#include "gravity-tree/schema/GravityNode.hpp"

namespace derivean::simulation::gravity::tree {
// Signed modes of each degree occupy one contiguous row.
constexpr int middle(int degree) {
    return degree * (degree + 1);
}

void prepareNode(GravityNode& node, std::span<const GravityBody> bodies);
bool interactIfSeparated(GravityNode& first, GravityNode& second);
Status applyField(const GravityNode& node, GravityTotals& totals);
} // namespace derivean::simulation::gravity::tree
