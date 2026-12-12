#pragma once

#include "magma/schema/MagmaOcean.hpp"
#include "mantle-flow/schema/FlowState.hpp"

namespace derivean::simulation::mantle {

[[nodiscard]] bool project(FlowState& state, const magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid,
                           double seconds);
[[nodiscard]] bool transport(FlowState& state, magma::MagmaOcean& ocean, double seconds);
[[nodiscard]] bool storeMotion(const FlowState& state, magma::MagmaOcean& ocean, const sphere::VoronoiSphereGrid& grid);
[[nodiscard]] bool balanceFluxes(FlowState& state);

} // namespace derivean::simulation::mantle
