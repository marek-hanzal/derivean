#pragma once

#include <nlohmann/json_fwd.hpp>

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::postImpact {
struct PostImpactPlanetCooling;
}

namespace derivean::engine::surfaceExplorer {
struct RegionalSurfaceRelief;
}

namespace derivean::application {

nlohmann::json readPlanetSurfaceMcp(const simulation::postImpact::PostImpactPlanetCooling& planet, std::uint64_t seed,
                                    std::size_t regionIndex, double groundElevationMeters, double altitudeMeters,
                                    const engine::surfaceExplorer::RegionalSurfaceRelief& relief, double radiusMeters);

} // namespace derivean::application
