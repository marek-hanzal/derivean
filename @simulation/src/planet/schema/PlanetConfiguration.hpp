#pragma once

#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <cstdint>

namespace derivean::simulation::planet {

struct PlanetConfiguration {
    std::uint64_t seed = 42U;
    std::uint32_t subdivisionLevel = sphere::highDetailPlanetarySubdivisionLevel;
};

} // namespace derivean::simulation::planet
