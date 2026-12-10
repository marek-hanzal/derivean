#pragma once

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "post-impact-planet/schema/PostImpactPlanetSession.hpp"

#include <cstddef>

namespace derivean::simulation::postImpact {

[[nodiscard]] PostImpactSurfaceContraction measurePostImpactRegionalContraction(PostImpactPlanetSession& session,
                                                                                const RegionalCoolingFrame& frame,
                                                                                std::size_t region);

[[nodiscard]] PostImpactPlanetCooling measurePostImpactPlanetCooling(PostImpactPlanetSession& session,
                                                                     const RegionalCoolingFrame& frame,
                                                                     double ageSeconds);

} // namespace derivean::simulation::postImpact
