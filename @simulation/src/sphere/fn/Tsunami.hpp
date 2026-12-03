#pragma once

#include "sphere/type/SphereWorld.hpp"

namespace derivean::sim {

TsunamiRoute routeTsunami(const planet::Planet& planet, int32_t source);
void updateTsunamis(SphereWorld& world, bool bathymetryChanged = false);

// Samples a wet position or the water immediately offshore of a coastal triangle.
// The caller owns sub-grid hydraulic connectivity and actual local water depth.
std::vector<TsunamiSignal> tsunamiSignals(const SphereWorld& world, geometry::Vec3 unitDir, double calendarSeconds, double marginMeters = 0.0);
TsunamiSample sampleTsunami(const SphereWorld& world, geometry::Vec3 unitDir, double depth, double calendarSeconds);

} // namespace derivean::sim
