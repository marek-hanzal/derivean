#pragma once

#include "planet-conservation/schema/PlanetConservationLedger.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::planetConservation {

[[nodiscard]] PlanetConservationLedger computePlanetConservationLedger(
    const postImpact::PostImpactPlanetCooling& cooling,
    const sphere::VoronoiSphereGrid& sphereGrid
) noexcept;

} // namespace derivean::simulation::planetConservation
