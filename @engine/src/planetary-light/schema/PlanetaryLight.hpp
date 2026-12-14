#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::engine::planetaryLight {
// Planet-fixed XYZ at the mass center. Flux is normal to the beam, before incidence and occlusion.
struct PlanetaryLight {
    world::Vector3Double towardStar;
    double distanceMeters;
    double irradianceWattsPerSquareMeter;

    bool operator==(const PlanetaryLight&) const = default;
};
} // namespace derivean::engine::planetaryLight
