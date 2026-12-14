#pragma once
#include "planet-run/service/PlanetRun.hpp"

namespace derivean::engine::planetRestoration {
struct RestoredPlanet {
    planetRun::Status status;
    std::uint64_t originRunIdentity;
};
} // namespace derivean::engine::planetRestoration
