#pragma once

#include "mantle-flow/schema/MantleEdge.hpp"
#include "plate-contact/schema/PlateContactGeometry.hpp"
#include "plate-contact/schema/PlateContactMotion.hpp"
#include "world-grid/schema/WorldGrid.hpp"

#include <optional>

namespace derivean::simulation::planet {

// Accept either ordering of a reciprocal pair of surface sides.
[[nodiscard]] std::optional<PlateContactGeometry> plateContactGeometry(const world::WorldGrid& grid,
                                                                       const MantleEdge& edge) noexcept;

// Use the angular velocities about the planet centre, in planetary axes.
// Throws std::invalid_argument for invalid inputs and std::overflow_error for unrepresentable velocities.
[[nodiscard]] PlateContactMotion plateContactMotion(const PlateContactGeometry& geometry,
                                                    world::Vector3Double firstAngularVelocityRadiansPerSecond,
                                                    world::Vector3Double secondAngularVelocityRadiansPerSecond,
                                                    double radiusMeters);

} // namespace derivean::simulation::planet
