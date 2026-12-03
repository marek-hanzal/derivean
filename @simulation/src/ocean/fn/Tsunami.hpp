#pragma once

#include "geometry/type/Vec3.hpp"
#include "ocean/type/Tsunami.hpp"
#include "planet/type/Planet.hpp"
#include "sphere/type/SphereWorld.hpp"

#include <cstdint>
#include <vector>

namespace derivean::ocean {

TsunamiRoute routeTsunami(const planet::Planet& planet, int32_t source);
void updateTsunamis(sim::SphereWorld& world, bool bathymetryChanged = false);

// Samples a wet position or the water immediately offshore of a coastal triangle.
// The caller owns sub-grid hydraulic connectivity and actual local water depth.
std::vector<TsunamiSignal> tsunamiSignals(const sim::SphereWorld& world, geometry::Vec3 unitDir,
                                          double calendarSeconds, double marginMeters = 0.0);
TsunamiSample sampleTsunami(const sim::SphereWorld& world, geometry::Vec3 unitDir,
                            double depth, double calendarSeconds);

} // namespace derivean::ocean
