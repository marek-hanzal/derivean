#pragma once

#include "astronomy/type/Instant.hpp"
#include "astronomy/type/NightSky.hpp"
#include "astronomy/type/Sky.hpp"
#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::astronomy {

// Computes the full night-sky astronomical state (J2000 orientation in ECEF with S2 sidereal rotation & precession,
// Standish JPL planets with Mallama & Hilton 2018 magnitudes, periodic + statistical long-period comets,
// active IMO meteor showers, S2 Moon illumination/eclipse geometry, and OVATION Prime geomagnetic aurora)
// at `instant` for `observerEcef`.
NightSkyState nightSkyAt(const Instant& instant, const Sky& sky, geometry::Vec3 observerEcef, double planetRadius,
                         uint64_t seed = 42, double magneticFieldMicroT = 30.0, int magneticPolarity = 1,
                         double reversalFactor = 0.0);

} // namespace derivean::astronomy
