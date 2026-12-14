#pragma once
#include "gravity/schema/GravitySample.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include <expected>
#include <string>

namespace derivean::simulation::gravity {
// One uniform S01 source, including interior and boundary limits. Report unresolved precision as an error.
[[nodiscard]] std::expected<GravitySample, std::string> tetrahedronGravity(const world::MaterialVolume& volume,
                                                                           double massKilograms,
                                                                           world::Vector3Double positionMeters);
} // namespace derivean::simulation::gravity
