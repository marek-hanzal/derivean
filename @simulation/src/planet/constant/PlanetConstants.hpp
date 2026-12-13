#pragma once

#include <array>

namespace derivean::simulation::planet {

// Mean reference sphere, rounded to the nearest kilometre (see docs/credits.md).
inline constexpr double planetReferenceRadiusMeters = 6'371'000.0;

// One geometric interval on either side of the reference surface. A quarter radius
// fits within 24 depth cuts at the 0.125 m voxel scale. These are not material interfaces.
inline constexpr std::array referenceRadiiMeters{0.75 * planetReferenceRadiusMeters, planetReferenceRadiusMeters,
                                                 1.25 * planetReferenceRadiusMeters};

} // namespace derivean::simulation::planet
