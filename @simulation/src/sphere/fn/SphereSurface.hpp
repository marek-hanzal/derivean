#pragma once

#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

void updateSphereElevation(SpherePlanet& planet);
void erodeSphereSurface(SpherePlanet& planet, double dtYears);
void finalizeSphereClimate(SpherePlanet& planet);

} // namespace derivean::sim
