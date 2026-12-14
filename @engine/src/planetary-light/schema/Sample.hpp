#pragma once
#include "planet-run/schema/Revision.hpp"
#include "planetary-light/schema/PlanetaryLight.hpp"

namespace derivean::engine::planetaryLight {
struct Sample {
    planetRun::Revision revision;
    PlanetaryLight light;

    bool operator==(const Sample&) const = default;
};
} // namespace derivean::engine::planetaryLight
