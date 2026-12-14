#pragma once
#include "interaction-transfer/schema/ExactContactBounds.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include <span>
#include <vector>

namespace derivean::simulation::transfer::detail {
[[nodiscard]] ExactContactBounds exactContactBounds(std::span<const world::ExactPosition> polygon);
[[nodiscard]] bool contactFootprintsOverlap(const world::ContactPolygon& polygon, const ExactContactBounds& bounds,
                                            const ExactContactBounds& otherBounds);
void subtractContactFootprint(world::ContactPolygon polygon, const ExactContactBounds& cover,
                              std::vector<world::ContactPolygon>& uncovered);
} // namespace derivean::simulation::transfer::detail
