#pragma once

#include "magma/schema/MagmaOcean.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

namespace derivean::simulation::magma {

// Rebuild the local thermodynamic state and its reductions from the reservoirs.
[[nodiscard]] bool refreshMagmaOcean(MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid);

} // namespace derivean::simulation::magma
