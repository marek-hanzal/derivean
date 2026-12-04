#pragma once

#include "geometry/type/Vec3.hpp"
#include "ocean/type/Tsunami.hpp"
#include "planet/type/Planet.hpp"
#include "planet/type/World.hpp"

#include <cstdint>
#include <vector>

namespace derivean::ocean {

TsunamiRoute routeTsunami(const planet::Planet& planet, int32_t source);
void updateTsunamis(planet::World& world, bool bathymetryChanged = false);

// Samples a wet position or the water immediately offshore of a coastal triangle.
// The caller owns sub-grid hydraulic connectivity and actual local water depth.
std::vector<TsunamiSignal> tsunamiSignals(const planet::World& world, geometry::Vec3 unitDir,
                                          double calendarSeconds, double marginMeters = 0.0);
TsunamiSample sampleTsunami(const planet::World& world, geometry::Vec3 unitDir,
                            double depth, double calendarSeconds);

} // namespace derivean::ocean
