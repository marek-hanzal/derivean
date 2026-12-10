#pragma once

#include "crust-evolution/schema/CrustEdgeTransportPlan.hpp"
#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "math/type/Vector3Double.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <span>
#include <vector>

namespace derivean::simulation::crustEvolution {

// Plan exact spherical Stokes plate-velocity fluxes, boundary opening/subduction areas, and
// positivity-preserving per-cell donor outflow scale factors for one crustal advection subcycle.
void planCrustEdgeTransport(const sphere::VoronoiSphereGrid& grid,
                            const tectonicPlates::TectonicPlatePlanetState& plateState,
                            const CrustPlanetState& crustState,
                            std::span<const math::Vector3Double> cellAngularVelocities, double subcycleDeltaSeconds,
                            std::vector<CrustEdgeTransportPlan>& edgePlans, std::vector<double>& donorScales);

} // namespace derivean::simulation::crustEvolution
