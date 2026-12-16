#pragma once

#include "mantle-convection/schema/ConvectionNetwork.hpp"
#include "mantle-convection/schema/MantleConvectionConfiguration.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::mantleConvection {

// Applies the strictly symmetric positive-definite Brinkman-Stokes lateral viscous-shear coupling operator
// (I - L_visc^2 * laplacian_S) b_eff = b_raw on every spherical Voronoi radial shell (Brinkman 1947; Bunge et al.
// 1996; Zhong et al. 2000), weighting lateral edge coupling by symmetric compositional continuity so chemical
// core-mantle boundaries never leak phase buoyancy into adjacent mantle columns.
[[nodiscard]] std::expected<void, std::string> applyHorizontalViscousShearFilter(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, std::span<const double> centroidRadiiMeters,
    double meanSurfaceRadiusMeters, const MantleConvectionConfiguration& configuration, ConvectionNetwork& network,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::mantleConvection
