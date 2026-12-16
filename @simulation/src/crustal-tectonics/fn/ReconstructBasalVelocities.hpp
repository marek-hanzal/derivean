#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::crustalTectonics {

struct BasalVelocityReconstruction {
    std::vector<core::Vector3Double> basalVelocitiesMetersPerSecond;
    std::vector<double> horizontalDivergencesPerSecond;
    std::vector<double> upperMantleRadiiMeters;
};

// Reconstructs upper-mantle (layer K-2) tangent velocity vectors and horizontal divergence via Perot (2000)
// Voronoi-dual face flux integration.
[[nodiscard]] BasalVelocityReconstruction reconstructUpperMantleBasalVelocities(
    const world::MaterialFields& fields, std::span<const double> upperMantleEdgeVelocitiesMetersPerSecond);

} // namespace derivean::simulation::crustalTectonics
