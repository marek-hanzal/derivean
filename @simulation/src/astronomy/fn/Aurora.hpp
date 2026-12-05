#pragma once

#include "astronomy/type/Aurora.hpp"
#include "astronomy/type/Instant.hpp"
#include "astronomy/type/Sky.hpp"
#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::astronomy {

// Computes deterministic solar wind, Newell et al. (2009) OVATION Prime coupling, geomagnetic oval
// geometry scaled by planetary dipole strength (colat ∝ B^(-1/6)) and polarity/reversal state,
// deep-time atmospheric emission shares (O2/N2), and local overhead intensity at `observerEcef`.
AuroraState auroraAt(uint64_t seed, const Instant& instant, const Sky& sky, geometry::Vec3 observerEcef,
                     double magneticFieldMicroT = 30.0, int magneticPolarity = 1, double reversalFactor = 0.0);

} // namespace derivean::astronomy
