#pragma once
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::planetaryLight {
// Planet-fixed XYZ at the mass center. Flux is normal to the beam, before incidence and occlusion.
struct PlanetaryLight {
    core::Vector3Double towardStar;
    double distanceMeters;
    double irradianceWattsPerSquareMeter;

    bool operator==(const PlanetaryLight&) const = default;
};
} // namespace derivean::engine::planetaryLight
