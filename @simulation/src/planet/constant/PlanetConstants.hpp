#pragma once

#include "world-balance/schema/MaterialBalance.hpp"

#include <array>

namespace derivean::simulation::planet {

// Rounded JPL Earth scales (docs/credits.md). Keep whole kilograms exact before
// projecting to binary64 for the orbit. A planet cannot fit in one local balance.
inline constexpr double planetReferenceRadiusMeters = 6'371'000.0;
inline constexpr auto planetMassKilograms = world::QuantityCount{5'972'200} * 1'000'000'000'000'000'000;

// Wang et al. (2018), section 4.1. The first sphere separates the two effective mixtures.
// The cuts on either side of the surface allow 24 depth subdivisions to reach voxel scale.
inline constexpr double metalBoundaryRadiusMeters = 3'480'000.0;
inline constexpr std::array referenceRadiiMeters{metalBoundaryRadiusMeters,
                                                 0.75 * planetReferenceRadiusMeters,
                                                 planetReferenceRadiusMeters * (15. / 16.),
                                                 planetReferenceRadiusMeters * (63. / 64.),
                                                 planetReferenceRadiusMeters,
                                                 1.25 * planetReferenceRadiusMeters};

} // namespace derivean::simulation::planet
