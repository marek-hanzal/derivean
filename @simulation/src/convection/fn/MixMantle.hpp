#pragma once

#include "magma/schema/MagmaOcean.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

namespace derivean::simulation::convection {

// Only mutate the unpublished candidate. Zero duration evaluates the initial fluxes.
[[nodiscard]] bool mixMantle(magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid, double startAgeSeconds,
                             double durationSeconds);

} // namespace derivean::simulation::convection
