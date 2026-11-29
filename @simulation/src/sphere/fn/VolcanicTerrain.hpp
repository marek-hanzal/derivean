#pragma once

#include "sphere/type/SpherePlanet.hpp"

namespace derivean::sim {

void locateVolcanicVents(SpherePlanet& planet);
VolcanicRelief volcanicReliefAt(const SpherePlanet& planet, const TriangleSample& tri, Vec3 unitDir, double filterMeters);

} // namespace derivean::sim
