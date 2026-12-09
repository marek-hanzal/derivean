#pragma once

#include <nlohmann/json_fwd.hpp>

#include <cstddef>
#include <cstdint>

namespace derivean::simulation::postImpact { struct PostImpactPlanetCooling; }

namespace derivean::application {

nlohmann::json readPlanetSurfaceMcp(const simulation::postImpact::PostImpactPlanetCooling& planet, std::uint64_t seed,
    std::size_t regionIndex, double groundElevationMeters, double altitudeMeters);

} // namespace derivean::application
