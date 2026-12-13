#pragma once
#include "planet-probe/schema/PointMotion.hpp"
#include "planet/schema/PlanetMaterials.hpp"

namespace derivean::simulation::planet {
[[nodiscard]] std::optional<PointMotion> pointMotion(const PlanetMaterials& materials,
                                                     world::Vector3Double positionMeters);
}
